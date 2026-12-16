#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <span>
#include <utility>
#include <variant>
#include <queue>
#include <vector>

#include <geom/brep/detail/nurbs_chord_sampling.hpp>
#include <geom/brep/face_uv.hpp>
#include <geom/brep/topology.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/brep/trimmed_cdt.hpp>
#include <geom/brep/trimmed_domain.hpp>
#include <geom/core/result.hpp>
#include <geom/cgeom/triangulate2.hpp>
#include <geom/curves/analytic_curve.hpp>
#include <geom/primitives/point.hpp>
#include <geom/primitives/vec.hpp>
#include <geom/surfaces/analytic.hpp>
#include <geom/surfaces/plane.hpp>

namespace geom {
inline namespace v1 {

// Triangulated view of a B-rep. `positions` is the welded vertex pool, every
// `triangles` entry indexes it, and `triangle_face[i]` names the face that
// produced `triangles[i]`. The weld guarantees that two coedges of the same edge
// emit the same position indices, so a mesh built from a closed solid has no
// cracks along shared edges.
struct TriMesh {
  std::vector<Point3d> positions;
  std::vector<std::array<std::uint32_t, 3>> triangles;
  std::vector<std::uint32_t> triangle_face;
};

struct TessellationOptions {
  // Maximum distance between a chord and the true curve; a lower value emits more
  // circle edge segments.
  double deflection = 1e-3;
  // Validated by tessellate() but not used for sampling: every face samples at
  // the deflection-derived step, and the adaptive refinement splits on the chord
  // sag only.
  double angle_tolerance = 0.35;
};

namespace detail {

constexpr double kPi = 3.14159265358979323846;

// Upper bound on the triangles a single tessellation may produce. The trimmed uv
// path checks it after triangulating the (already bounded) boundary rings, before
// appending anything to the mesh; the analytic patch builders check it before
// they emit their grids.
constexpr std::size_t kTrimmedMaxTriangles = 2000000u;

inline bool tessellate_point_finite(const Point3d& point) noexcept {
  return std::isfinite(point[0]) && std::isfinite(point[1]) && std::isfinite(point[2]);
}

inline bool tessellate_vec_finite(const Vec3d& value) noexcept {
  return std::isfinite(value[0]) && std::isfinite(value[1]) && std::isfinite(value[2]);
}

// Endpoint agreement between a sampled curve and the edge's vertices. The mesh
// is welded through the vertex pool, so a curve that does not meet its vertices
// cannot contribute a consistent boundary ring.
inline bool tessellate_point_close(const Point3d& a, const Point3d& b) noexcept {
  const double scale = std::max({1.0, std::fabs(a[0]), std::fabs(a[1]), std::fabs(a[2]),
                                 std::fabs(b[0]), std::fabs(b[1]), std::fabs(b[2])});
  return std::fabs(a[0] - b[0]) <= 1e-9 * scale && std::fabs(a[1] - b[1]) <= 1e-9 * scale &&
         std::fabs(a[2] - b[2]) <= 1e-9 * scale;
}

// Samples of one edge in edge-parameter order. The cache is keyed by the edge slot
// so a coedge and its twin on the neighbouring face share the exact same
// positions instead of sampling the curve twice.
struct TessellateEdgeSamples {
  std::vector<std::uint32_t> positions;
  bool sampled = false;
};

// One loop of a planar face after projection into the face frame.
struct TessellateRing {
  std::vector<Point2d> points;
  std::vector<std::uint32_t> positions;
  bool outer = false;
};

// Point layout of the concatenated boundary rings of a face.
struct TessellateTrimmedRingLayout {
  std::vector<std::uint32_t> ring_of;
  std::vector<std::uint32_t> ring_begin;
  std::vector<std::uint32_t> ring_count;
};

// Per-call buffers of the planar face builder. These used to be locals of
// `tessellate_planar_face`, so a six-faced solid allocated and freed a fresh set
// for every face even though the shape of the next face is usually identical.
// Keeping them in the state lets the capacities survive from face to face.
struct TessellatePlanarScratch {
  std::vector<TessellateRing> rings;
  std::vector<Point2d> projected;
  std::vector<std::uint32_t> projected_positions;
  Polygon2d polygon;
  TessellateTrimmedRingLayout layout;
  std::vector<std::uint32_t> polygon_positions;
};

struct TessellateState {
  TriMesh mesh;
  std::vector<TessellateEdgeSamples> edges;
  std::vector<std::uint32_t> vertices;
  std::vector<char> vertex_sampled;
  TessellatePlanarScratch planar;
  // Per-edge deflection override, set when the planar repair re-samples an edge;
  // zero means the caller's deflection.
  std::vector<double> edge_deflection;
  // True when a planar ring was rebuilt from repaired samples, so the mesh holds
  // samples that no triangle references any more.
  bool planar_repair = false;
  // The faces on either side of each edge, in ascending index order; a side an
  // edge does not have stays kNoGeometry. Built once per call, on the first edge
  // whose chord has to be densified.
  std::vector<std::array<FaceId, 2>> edge_faces;
  bool edge_faces_built = false;
};

inline Result<std::uint32_t> tessellate_append_point(TessellateState& state,
                                                     const Point3d& point) {
  if (!tessellate_point_finite(point)) {
    return Error{Errc::non_finite, "tessellate: sample position is not finite", 0u, 0u};
  }
  state.mesh.positions.push_back(point);
  return static_cast<std::uint32_t>(state.mesh.positions.size() - 1u);
}

// Position index of a topological vertex. All edges incident to the vertex reuse
// this one index, which is what welds endpoint samples across faces.
inline Result<std::uint32_t> tessellate_vertex_position(TessellateState& state, const Brep& brep,
                                                        VertexId id) {
  if (id.index() >= state.vertices.size()) {
    return Error{Errc::index_out_of_range, "tessellate: vertex index is out of range", id.index(),
                 0u};
  }
  if (state.vertex_sampled[id.index()] == 0) {
    const Result<std::uint32_t> index = tessellate_append_point(state, brep.vertex(id).point);
    if (!index.has_value()) return index.error();
    state.vertices[id.index()] = index.value();
    state.vertex_sampled[id.index()] = 1;
  }
  return state.vertices[id.index()];
}

// Number of chord segments needed to keep the sagitta of a circle edge within
// `deflection`. The sagitta of a step `theta` is radius * (1 - cos(theta / 2)), so
// the largest admissible step is 2 * acos(1 - deflection / radius). The clamp
// keeps acos defined when deflection >= 2 * radius, where a half turn already
// meets the tolerance; a closed edge still needs three samples so the resulting
// disk remains a valid triangle, while an open arc only needs its two segments.
inline Result<std::uint32_t> tessellate_circle_segments(const CircleCurve3& circle, double t0,
                                                        double t1, double deflection,
                                                        bool closed) {
  if (!tessellate_point_finite(circle.center) || !tessellate_vec_finite(circle.x_axis) ||
      !tessellate_vec_finite(circle.y_axis) || !std::isfinite(circle.radius)) {
    return Error{Errc::non_finite, "tessellate: circle edge geometry is not finite", 0u, 0u};
  }
  if (!(circle.radius > 0.0)) {
    return Error{Errc::degenerate, "tessellate: circle edge radius must be positive", 0u, 0u};
  }
  const double span = t1 - t0;
  if (!std::isfinite(span) || !(span > 0.0)) {
    return Error{Errc::degenerate, "tessellate: circle edge interval must be positive", 0u, 0u};
  }
  const double cosine = 1.0 - deflection / circle.radius;
  const double clamped = cosine < -1.0 ? -1.0 : cosine;
  const double step = 2.0 * std::acos(clamped);
  double count = std::ceil(span / step);
  const double minimum = closed ? 3.0 : 2.0;
  if (!(count >= minimum)) count = minimum;
  constexpr double kMaximumCount =
      static_cast<double>(std::numeric_limits<std::uint32_t>::max());
  if (!(count <= kMaximumCount)) {
    return Error{Errc::numeric_failure, "tessellate: circle segmentation count is too large", 0u,
                 0u};
  }
  return static_cast<std::uint32_t>(count);
}

// A degree-1 NURBS edge whose control polygon starts and ends exactly on the edge
// vertices is the polyline the curved boolean writes for a split: it can be
// sampled and welded. This gate stays degree-1-only, so the trimmed-path
// fallback keeps rejecting shapes the analytic builders deliberately rejected.
inline bool tessellate_polyline_edge_supported(const Brep& brep, const Edge& edge) {
  if (edge.curve == kNoGeometry || edge.curve >= brep.geometry().curves.size()) return false;
  const CurveGeometry& curve = brep.geometry().curves[edge.curve];
  const NurbsCurve* nurbs = std::get_if<NurbsCurve>(&curve);
  if (nurbs == nullptr || nurbs->degree() != 1 || !nurbs->is_valid() ||
      !std::isfinite(edge.t0) || !std::isfinite(edge.t1) || !(edge.t1 > edge.t0)) {
    return false;
  }
  return tessellate_point_close(nurbs->eval(edge.t0), brep.vertex(edge.v0).point) &&
         tessellate_point_close(nurbs->eval(edge.t1), brep.vertex(edge.v1).point);
}

// A NURBS edge the chord sampler can sample: a valid curve of degree two or more
// with a non-degenerate parameter range whose endpoints weld to the edge
// vertices. Degree 1 keeps its control-polygon branch (bit-for-bit, because the
// curved boolean relies on it); degree 2 and above take the shared chord sampler
// at the requested deflection.
inline bool tessellate_nurbs_edge_supported(const Brep& brep, const Edge& edge) {
  if (edge.curve == kNoGeometry || edge.curve >= brep.geometry().curves.size()) return false;
  const CurveGeometry& curve = brep.geometry().curves[edge.curve];
  const NurbsCurve* nurbs = std::get_if<NurbsCurve>(&curve);
  if (nurbs == nullptr || nurbs->degree() < 2 || !nurbs->is_valid() ||
      !std::isfinite(edge.t0) || !std::isfinite(edge.t1) || !(edge.t1 > edge.t0)) {
    return false;
  }
  return tessellate_point_close(nurbs->eval(edge.t0), brep.vertex(edge.v0).point) &&
         tessellate_point_close(nurbs->eval(edge.t1), brep.vertex(edge.v1).point);
}

// Samples an edge in edge-parameter order. A line or an edge without curve
// geometry contributes its two bounding vertex positions; a circle contributes
// its endpoint plus the interior chord samples. A closed circle edge (both
// bounding vertices are the same) stops at the last interior sample so the seam
// vertex is not repeated.
inline Result<std::vector<Point3d>> tessellate_sample_edge(const Brep& brep, EdgeId id,
                                                           double deflection) {
  const Edge& edge = brep.edge(id);
  const Point3d start = brep.vertex(edge.v0).point;
  const Point3d end = brep.vertex(edge.v1).point;
  const bool closed = edge.v0 == edge.v1;

  std::vector<Point3d> samples;
  if (edge.curve == kNoGeometry || edge.curve >= brep.geometry().curves.size()) {
    samples.push_back(start);
    samples.push_back(end);
    return samples;
  }

  const CurveGeometry& curve = brep.geometry().curves[edge.curve];
  if (std::holds_alternative<LineCurve3>(curve)) {
    samples.push_back(start);
    samples.push_back(end);
    return samples;
  }
  const CircleCurve3* circle = std::get_if<CircleCurve3>(&curve);
  if (circle == nullptr) {
    // The curved boolean stores every split as a degree-1 polyline, so sampling
    // at the uniform control parameters reproduces the control polygon exactly.
    // This branch is unchanged bit-for-bit: split solids depend on it.
    if (tessellate_polyline_edge_supported(brep, edge)) {
      const NurbsCurve* nurbs = std::get_if<NurbsCurve>(&curve);
      const std::size_t count = std::max<std::size_t>(2, nurbs->control_count());
      const std::size_t sample_count = closed ? count - 1 : count;
      samples.reserve(sample_count);
      for (std::size_t k = 0; k < sample_count; ++k) {
        if (k == 0) {
          samples.push_back(start);
          continue;
        }
        if (!closed && k + 1 == count) {
          samples.push_back(end);
          continue;
        }
        const double fraction = static_cast<double>(k) / static_cast<double>(count - 1);
        samples.push_back(nurbs->eval(edge.t0 + (edge.t1 - edge.t0) * fraction));
      }
      return samples;
    }
    // A degree-2-or-higher NURBS edge is sampled by the shared chord bisection at
    // the requested deflection; its endpoints are the exact vertex positions so
    // neighboring faces weld, and a closed edge drops the repeated seam sample.
    if (!tessellate_nurbs_edge_supported(brep, edge)) {
      return Error{Errc::unsupported, "tessellate: only line and circle edges are supported",
                   id.index(), 0u};
    }
    const NurbsCurve* nurbs = std::get_if<NurbsCurve>(&curve);
    constexpr std::size_t kMaxSamples = 4096u;
    std::vector<double> parameters =
        detail::nurbs_chord_parameters(*nurbs, edge.t0, edge.t1, deflection, kMaxSamples);
    if (closed) {
      // The seam sample is dropped below, so a closed ring needs at least four
      // parameters to keep three ring vertices: a two- or three-parameter loop
      // would collapse into a line, which the mass path would integrate as zero
      // area. Fall back to an even seed set when the tolerance was coarse enough
      // that the sampler returned fewer.
      constexpr std::size_t kClosedMinimum = 4u;
      if (parameters.size() < kClosedMinimum) {
        parameters.clear();
        for (std::size_t k = 0; k < kClosedMinimum; ++k) {
          const double fraction =
              static_cast<double>(k) / static_cast<double>(kClosedMinimum - 1u);
          parameters.push_back(edge.t0 + (edge.t1 - edge.t0) * fraction);
        }
      }
    }
    const std::size_t count = parameters.size();
    samples.reserve(closed ? count - 1u : count);
    samples.push_back(start);
    for (std::size_t k = 1; k + 1u < count; ++k) samples.push_back(nurbs->eval(parameters[k]));
    if (!closed) samples.push_back(end);
    return samples;
  }

  const Result<std::uint32_t> segments =
      tessellate_circle_segments(*circle, edge.t0, edge.t1, deflection, closed);
  if (!segments.has_value()) return segments.error();
  const std::uint32_t count = segments.value();
  const double step = (edge.t1 - edge.t0) / static_cast<double>(count);
  if (!std::isfinite(step)) {
    return Error{Errc::degenerate, "tessellate: circle edge step is not finite", id.index(), 0u};
  }
  samples.reserve(closed ? count : count + 1u);
  samples.push_back(start);
  for (std::uint32_t k = 1; k < count; ++k) {
    samples.push_back(circle->eval(edge.t0 + step * static_cast<double>(k)));
  }
  if (!closed) samples.push_back(end);
  return samples;
}

// The two faces an edge bounds, in ascending index order; a side the edge does not
// have stays kNoGeometry. A boolean's cut edge bounds exactly two faces, and its
// samples have to sit on both of them at once, so the densifier below needs the
// pair before it can place a point.
inline std::array<FaceId, 2> tessellate_edge_face_pair(TessellateState& state, const Brep& brep,
                                                      EdgeId id) {
  if (!state.edge_faces_built) {
    state.edge_faces.assign(brep.edges().size(),
                            std::array<FaceId, 2>{FaceId{}, FaceId{}});
    for (const CoedgeId coedge_id : brep.coedge_ids()) {
      const Coedge& coedge = brep.coedge(coedge_id);
      if (coedge.edge.index() >= state.edge_faces.size()) continue;
      std::array<FaceId, 2>& sides = state.edge_faces[coedge.edge.index()];
      if (sides[0].is_null() || sides[0] == coedge.face) {
        sides[0] = coedge.face;
      } else if (sides[1].is_null() || sides[1] == coedge.face) {
        sides[1] = coedge.face;
      }
    }
    state.edge_faces_built = true;
  }
  if (id.index() >= state.edge_faces.size()) return std::array<FaceId, 2>{FaceId{}, FaceId{}};
  std::array<FaceId, 2> sides = state.edge_faces[id.index()];
  if (!sides[1].is_null() && sides[1].index() < sides[0].index()) std::swap(sides[0], sides[1]);
  return sides;
}

// Three-by-three solve with partial pivoting. The section refinement solves the
// normal equations of a minimum-norm step every iteration, so the pivots are the
// only place a near-tangent pair of charts can turn into a division by zero.
inline bool tessellate_solve3(const double matrix[3][3], const Vec3d& rhs, Vec3d& solution) {
  double rows[3][4] = {{matrix[0][0], matrix[0][1], matrix[0][2], rhs[0]},
                       {matrix[1][0], matrix[1][1], matrix[1][2], rhs[1]},
                       {matrix[2][0], matrix[2][1], matrix[2][2], rhs[2]}};
  double magnitude = 0.0;
  for (const auto& row : rows) {
    for (int column = 0; column < 3; ++column) magnitude = std::max(magnitude, std::fabs(row[column]));
  }
  if (!(magnitude > 0.0) || !std::isfinite(magnitude)) return false;
  for (int column = 0; column < 3; ++column) {
    int pivot = column;
    for (int row = column + 1; row < 3; ++row) {
      if (std::fabs(rows[row][column]) > std::fabs(rows[pivot][column])) pivot = row;
    }
    if (!(std::fabs(rows[pivot][column]) > 1e-12 * magnitude)) return false;
    if (pivot != column) {
      for (int entry = column; entry < 4; ++entry) std::swap(rows[column][entry], rows[pivot][entry]);
    }
    for (int row = column + 1; row < 3; ++row) {
      const double factor = rows[row][column] / rows[column][column];
      for (int entry = column; entry < 4; ++entry) rows[row][entry] -= factor * rows[column][entry];
    }
  }
  double back[3] = {0.0, 0.0, 0.0};
  for (int row = 2; row >= 0; --row) {
    double accumulated = rows[row][3];
    for (int column = row + 1; column < 3; ++column) accumulated -= rows[row][column] * back[column];
    back[row] = accumulated / rows[row][row];
  }
  solution = Vec3d{back[0], back[1], back[2]};
  return std::isfinite(back[0]) && std::isfinite(back[1]) && std::isfinite(back[2]);
}

// Central-difference tangent of one chart along one parameter axis.
inline Vec3d tessellate_chart_derivative(const FaceUvProjection& projection, const Point2d& uv,
                                         int axis, double step) {
  Point2d forward = uv;
  Point2d backward = uv;
  forward[axis] += step;
  backward[axis] -= step;
  const Point3d plus = face_uv_eval(projection, forward);
  const Point3d minus = face_uv_eval(projection, backward);
  const double scale = 0.5 / step;
  return Vec3d{(plus[0] - minus[0]) * scale, (plus[1] - minus[1]) * scale,
               (plus[2] - minus[2]) * scale};
}

// Projects a point of the carrier chart through both faces and returns how far the
// two charts drift apart there.
inline double tessellate_chart_gap(const FaceUvProjection& carrier, const FaceUvProjection& other,
                                   const Point2d& uv) {
  const Point3d position = face_uv_eval(carrier, uv);
  const Result<Point2d> projected = face_uv_project(other, position, 0.0, false);
  if (!projected.has_value()) return std::numeric_limits<double>::infinity();
  const Vec3d offset = position - face_uv_eval(other, projected.value());
  return std::sqrt(dot(offset, offset));
}

// Moves a point of the carrier chart onto the cut. The two charts cross at a shallow
// angle along a pinch, so a solve for the four chart parameters only has a usable
// first-order direction across the cut: the step along the cut is nearly free (the
// minimum-norm step is huge and the line search then has to shrink it to nothing) and
// the residual falls by fractions of a percent per iteration. Minimising the gap in
// the two carrier parameters instead descends the second-order valley and lands on
// the cut in a dozen steps.
inline Point2d tessellate_section_parameter(const FaceUvProjection& carrier,
                                            const FaceUvProjection& other, const Point2d& seed,
                                            double limit) {
  constexpr double kStep = 1e-6;
  Point2d current = seed;
  double value = tessellate_chart_gap(carrier, other, current);
  for (int iteration = 0; iteration < 40; ++iteration) {
    if (value <= limit) break;
    const Point2d up{current[0] + kStep, current[1]};
    const Point2d down{current[0] - kStep, current[1]};
    const Point2d right{current[0], current[1] + kStep};
    const Point2d left{current[0], current[1] - kStep};
    const Point2d diagonal{current[0] + kStep, current[1] + kStep};
    const double up_value = tessellate_chart_gap(carrier, other, up);
    const double down_value = tessellate_chart_gap(carrier, other, down);
    const double right_value = tessellate_chart_gap(carrier, other, right);
    const double left_value = tessellate_chart_gap(carrier, other, left);
    const double diagonal_value = tessellate_chart_gap(carrier, other, diagonal);
    const double gradient[2] = {(up_value - down_value) / (2.0 * kStep),
                                (right_value - left_value) / (2.0 * kStep)};
    const double inverse_step = 1.0 / (kStep * kStep);
    double hessian[3] = {(up_value - 2.0 * value + down_value) * inverse_step,
                         (right_value - 2.0 * value + left_value) * inverse_step,
                         (up_value + right_value - value - diagonal_value) * inverse_step};
    if (hessian[0] < 1e-9) hessian[0] = 1e-9;
    if (hessian[1] < 1e-9) hessian[1] = 1e-9;
    const double determinant = hessian[0] * hessian[1] - hessian[2] * hessian[2];
    double move[2];
    if (determinant > 1e-12 * hessian[0] * hessian[1]) {
      const double inverse = 1.0 / determinant;
      move[0] = -(hessian[1] * gradient[0] - hessian[2] * gradient[1]) * inverse;
      move[1] = -(hessian[0] * gradient[1] - hessian[2] * gradient[0]) * inverse;
    } else {
      const double norm = std::sqrt(gradient[0] * gradient[0] + gradient[1] * gradient[1]);
      if (!(norm > 0.0)) break;
      move[0] = -gradient[0] / norm * 1e-3;
      move[1] = -gradient[1] / norm * 1e-3;
    }
    double norm = std::sqrt(move[0] * move[0] + move[1] * move[1]);
    if (norm > 0.05) {
      move[0] *= 0.05 / norm;
      move[1] *= 0.05 / norm;
      norm = 0.05;
    }
    if (!(norm > 0.0)) break;
    double lambda = 1.0;
    bool moved = false;
    for (int attempt = 0; attempt < 14; ++attempt) {
      const Point2d trial{current[0] + lambda * move[0], current[1] + lambda * move[1]};
      const double trial_value = tessellate_chart_gap(carrier, other, trial);
      if (trial_value < value) {
        current = trial;
        value = trial_value;
        moved = true;
        break;
      }
      lambda *= 0.5;
    }
    if (!moved) break;
  }
  return current;
}

// Densifies one polyline edge by splitting every chord that either leaves the
// neighbouring surface by more than a fraction of the deflection or leaves its own
// surface by more than the deflection itself. The boolean
// stores the cut as straight two-point segments wherever its healing could not
// reattach the traced payload (the cone lateral ring is twenty-one such chords,
// 0.09 long with a 2.6e-3 sag), and the trimmed mesher never splits a boundary
// chord because the neighbouring face has to weld to the same vertices. Splitting
// here, inside the shared per-edge sample cache, keeps the weld: both faces read
// the same positions and only the count of ring samples grows.
//
// The split point is taken on the chart of the carrier, the face whose projection
// gate is strict - a NURBS patch only inverts a point that really lies on it, while
// every analytic inverse accepts any point - so a point of the carrier chart is
// accepted by both faces when the ring is built. It is then slid onto the cut so the
// neighbouring surface is no further away than the sag allowance, because the surface
// check measures the centroids of the triangles on both sides.
inline std::vector<Point3d> tessellate_densify_polyline(TessellateState& state, const Brep& brep,
                                                        EdgeId id,
                                                        const std::vector<Point3d>& points,
                                                        double deflection) {
  const std::array<FaceId, 2> sides = tessellate_edge_face_pair(state, brep, id);
  if (sides[0].is_null() || sides[1].is_null()) return points;
  // The boundary ring must stay rectilinear in uv to 1e-9 for the strip path, so
  // the projection is solved much tighter than the deflection, as in
  // sample_curved_face().
  const double projection_tolerance = std::min(deflection, 1e-10);
  FaceUvProjection projections[2];
  for (int side = 0; side < 2; ++side) {
    const Result<FaceUvProjection> projection =
        face_uv_projection(brep, brep.face(sides[side]), projection_tolerance);
    if (!projection.has_value()) return points;
    projections[side] = projection.value();
  }
  int carrier = 0;
  if (projections[0].is_nurbs != projections[1].is_nurbs) carrier = projections[0].is_nurbs ? 0 : 1;
  const int other = 1 - carrier;
  std::vector<Point2d> parameters(points.size());
  double scale = 0.0;
  for (std::size_t index = 0; index < points.size(); ++index) {
    for (int axis = 0; axis < 3; ++axis) scale = std::max(scale, std::fabs(points[index][axis]));
    const Result<Point2d> projected = face_uv_project(projections[carrier], points[index], 0.0, false);
    if (!projected.has_value()) return points;
    parameters[index] = projected.value();
  }
  const double sag_limit = 0.35 * deflection;
  const double shortest_squared = 0.25 * deflection * deflection;
  struct Sample {
    Point3d position;
    Point2d parameters;
  };
  std::vector<Sample> chain;
  chain.reserve(points.size() * 2u + 2u);
  const auto refine = [&](auto&& self, const Sample& a, const Sample& b, int depth) -> void {
    const Vec3d chord = b.position - a.position;
    const double length_squared = dot(chord, chord);
    if (!(length_squared > shortest_squared) || depth >= 8) return;
    Point2d seed{};
    for (int axis = 0; axis < 2; ++axis) seed[axis] = 0.5 * (a.parameters[axis] + b.parameters[axis]);
    // The split is decided on the straight chord: the section is what the ring has
    // to follow, and the chord's own midpoint is where it leaves the surface. That
    // is two distances, not one. The gap above measures how far the chart point at
    // the parameter midpoint sits from the OTHER surface, which is the weld; the
    // chord also has to stay within the deflection of its OWN surface, because the
    // surface check measures where the triangle centroids lie. On a near-tangent
    // pair the two disagree by two orders of magnitude: the cone's cut chords at a
    // 1e-4 deflection read a 1.1e-5 gap to the wall while the chord itself leaves
    // the cone by 5.6e-4, and the ring is then the one thing refinement cannot
    // repair, because a boundary chord is never split.
    const double seed_gap = tessellate_chart_gap(projections[carrier], projections[other], seed);
    Point3d chord_middle{};
    for (int axis = 0; axis < 3; ++axis) {
      chord_middle[axis] = 0.5 * (a.position[axis] + b.position[axis]);
    }
    const Vec3d chord_offset = chord_middle - face_uv_eval(projections[carrier], seed);
    const bool chord_far = dot(chord_offset, chord_offset) > deflection * deflection;
    if (!(seed_gap > sag_limit) && !chord_far) return;
    const Point2d solved = tessellate_section_parameter(projections[carrier], projections[other], seed,
                                                        sag_limit);
    const Point3d position = face_uv_eval(projections[carrier], solved);
    // The split has to stay strictly inside the chord and near its midpoint, or it
    // would fold the ring over itself instead of following the cut.
    if (!(dot(position - a.position, chord) > 0.0)) return;
    if (!(dot(position - b.position, chord) < 0.0)) return;
    Point3d middle{};
    for (int axis = 0; axis < 3; ++axis) middle[axis] = 0.5 * (a.position[axis] + b.position[axis]);
    const Vec3d offset = position - middle;
    if (!(dot(offset, offset) <= 0.25 * length_squared)) return;
    const Sample split{position, solved};
    self(self, a, split, depth + 1);
    chain.push_back(split);
    self(self, split, b, depth + 1);
  };
  chain.push_back(Sample{points.front(), parameters.front()});
  for (std::size_t index = 1; index < points.size(); ++index) {
    const Sample start = chain.back();
    const Sample end{points[index], parameters[index]};
    refine(refine, start, end, 0);
    chain.push_back(end);
  }
  std::vector<Point3d> densified;
  densified.reserve(chain.size());
  for (const Sample& sample : chain) densified.push_back(sample.position);
  return densified;
}
// Position indices of one edge in edge-parameter order, sampled at most once per
// edge. Endpoints are welded by vertex, interior samples by (edge slot, index).
// The samples live in the per-edge cache for the rest of the call, so this
// returns a view of them instead of copying the vector for every coedge.
inline Result<std::span<const std::uint32_t>> tessellate_edge_positions(TessellateState& state,
                                                                       const Brep& brep, EdgeId id,
                                                                       double deflection) {
  if (id.index() >= state.edges.size()) {
    return Error{Errc::index_out_of_range, "tessellate: edge index is out of range", id.index(),
                 0u};
  }
  TessellateEdgeSamples& slot = state.edges[id.index()];
  if (!slot.sampled) {
    Result<std::vector<Point3d>> samples = tessellate_sample_edge(brep, id, deflection);
    if (!samples.has_value()) return samples.error();
    const Edge& edge = brep.edge(id);
    if (tessellate_polyline_edge_supported(brep, edge)) {
      std::vector<Point3d> densified =
          tessellate_densify_polyline(state, brep, id, samples.value(), deflection);
      samples.value() = std::move(densified);
    }
    const std::vector<Point3d>& points = samples.value();
    const bool closed = edge.v0 == edge.v1;

    const Result<std::uint32_t> first = tessellate_vertex_position(state, brep, edge.v0);
    if (!first.has_value()) return first.error();
    slot.positions.push_back(first.value());
    for (std::size_t k = 1; k + 1 < points.size(); ++k) {
      const Result<std::uint32_t> index = tessellate_append_point(state, points[k]);
      if (!index.has_value()) return index.error();
      slot.positions.push_back(index.value());
    }
    if (closed) {
      if (!points.empty()) {
        const Result<std::uint32_t> index = tessellate_append_point(state, points.back());
        if (!index.has_value()) return index.error();
        slot.positions.push_back(index.value());
      }
    } else {
      const Result<std::uint32_t> last = tessellate_vertex_position(state, brep, edge.v1);
      if (!last.has_value()) return last.error();
      slot.positions.push_back(last.value());
    }
    slot.sampled = true;
  }
  return std::span<const std::uint32_t>(slot.positions);
}

// Returns the ring points strictly between `from` and `to` when every one of
// them is exactly collinear with the chord and strictly inside it. `std::nullopt`
// means the ring path is not a straight run. The ear clipper removes exactly
// collinear uv vertices, so this recovers the boundary samples it merged.
inline std::optional<std::vector<std::uint32_t>> tessellate_trimmed_run(
    const std::vector<Point2d>& points, std::uint32_t begin, std::uint32_t count,
    std::uint32_t from, std::uint32_t to) {
  const Point2d& a = points[from];
  const Point2d& b = points[to];
  const double dx = b[0] - a[0];
  const double dy = b[1] - a[1];
  const double length2 = dx * dx + dy * dy;
  if (!(length2 > 1e-30)) return std::nullopt;
  std::vector<std::uint32_t> run;
  std::uint32_t offset = (from - begin + 1u) % count;
  for (std::uint32_t step = 0; step + 1u < count; ++step) {
    if (begin + offset == to) return run;
    const std::uint32_t index = begin + offset;
    const Point2d& point = points[index];
    if (sign_orient2d(a[0], a[1], b[0], b[1], point[0], point[1]) != 0) {
      return std::nullopt;
    }
    const double t = ((point[0] - a[0]) * dx + (point[1] - a[1]) * dy) / length2;
    if (!(t > 0.0 && t < 1.0)) return std::nullopt;
    run.push_back(index);
    offset = (offset + 1u) % count;
  }
  return std::nullopt;
}

// The ear clipper merges exactly collinear uv boundary runs into one chord. The
// neighbouring faces keep every sample of a shared trim curve, so each chord that
// spans a straight boundary run is fanned back into the individual sub-segments.
inline Result<std::vector<std::array<std::uint32_t, 3>>> tessellate_expand_trimmed_runs(
    const std::vector<Point2d>& points, const TessellateTrimmedRingLayout& layout,
    const std::vector<std::array<std::uint32_t, 3>>& triangles, FaceId id) {
  std::vector<std::array<std::uint32_t, 3>> expanded;
  std::vector<std::array<std::uint32_t, 3>> pending;
  pending.reserve(triangles.size());
  for (auto it = triangles.rbegin(); it != triangles.rend(); ++it) pending.push_back(*it);
  while (!pending.empty()) {
    const std::array<std::uint32_t, 3> triangle = pending.back();
    pending.pop_back();
    bool split = false;
    for (std::uint32_t edge = 0; edge < 3u && !split; ++edge) {
      const std::uint32_t a = triangle[edge];
      const std::uint32_t b = triangle[(edge + 1u) % 3u];
      const std::uint32_t c = triangle[(edge + 2u) % 3u];
      if (layout.ring_of[a] != layout.ring_of[b]) continue;
      const std::uint32_t ring = layout.ring_of[a];
      // An interior Steiner point carries the sentinel ring, so an edge that ends
      // at one spans no boundary run and is left as it is.
      if (ring >= layout.ring_begin.size()) continue;
      const std::uint32_t begin = layout.ring_begin[ring];
      const std::uint32_t ring_count = layout.ring_count[ring];
      std::optional<std::vector<std::uint32_t>> run =
          tessellate_trimmed_run(points, begin, ring_count, a, b);
      if (run.has_value() && run->empty()) run.reset();
      if (!run.has_value()) {
        run = tessellate_trimmed_run(points, begin, ring_count, b, a);
      }
      if (!run.has_value() || run->empty()) continue;
      const Point2d& pa = points[a];
      const Point2d& pb = points[b];
      const double dx = pb[0] - pa[0];
      const double dy = pb[1] - pa[1];
      std::sort(run->begin(), run->end(), [&](std::uint32_t lhs, std::uint32_t rhs) {
        const Point2d& pl = points[lhs];
        const Point2d& pr = points[rhs];
        return ((pl[0] - pa[0]) * dx + (pl[1] - pa[1]) * dy) <
               ((pr[0] - pa[0]) * dx + (pr[1] - pa[1]) * dy);
      });
      std::vector<std::array<std::uint32_t, 3>> fan;
      fan.reserve(run->size() + 1u);
      std::uint32_t previous = a;
      for (const std::uint32_t point : *run) {
        // The run points lie on the chord, so every fan triangle keeps the
        // winding of the triangle it replaces.
        if (sign_orient2d(points[previous][0], points[previous][1], points[point][0],
                          points[point][1], points[c][0], points[c][1]) <= 0) {
          return Error{Errc::degenerate, "tessellate: boundary fan is not convex", id.index(), 0u};
        }
        fan.push_back({previous, point, c});
        previous = point;
      }
      fan.push_back({previous, b, c});
      // The worklist is a stack, so push the fan back to front to keep the
      // original triangle order (the canonical output must not be reordered).
      for (auto it = fan.rbegin(); it != fan.rend(); ++it) pending.push_back(*it);
      split = true;
    }
    if (!split) expanded.push_back(triangle);
  }
  return expanded;
}

// A planar face is triangulated from the welded samples of its boundary wires. A
// coarse sample step can make that ring cross itself - a long chord of a curved
// trim curve dips under a finer neighbouring curve - and no triangulator meshes a
// non-simple polygon. The crossing cannot be repaired by inserting a point,
// because the neighbouring face welds to the same samples; the repair is to
// sample the edges that own the crossing segments finer and rebuild the ring from
// the shared cache, so every face that uses those samples stays watertight.
//
// `0.0625` quarters the chord step in one round, and a quarter step carries a
// sixteenth of the sag, so two rounds cover a step that is a few times too coarse.
constexpr double kTessellatePlanarRepairShrink = 0.0625;
constexpr std::uint32_t kTessellatePlanarRepairRounds = 2u;
constexpr std::uint32_t kTessellatePlanarRepairPairs = 16u;

// Proper crossings between the segments of a projected ring, as {ring, i, j}
// triples of segment indices.
inline std::vector<std::array<std::uint32_t, 3>> tessellate_planar_crossings(
    const Polygon2d& polygon) {
  std::vector<std::array<std::uint32_t, 3>> crossings;
  const std::uint32_t rings = static_cast<std::uint32_t>(polygon.ring_starts.size()) - 1u;
  for (std::uint32_t ring = 0; ring < rings; ++ring) {
    const std::uint32_t begin = polygon.ring_starts[ring];
    const std::uint32_t count = polygon.ring_starts[ring + 1u] - begin;
    if (count < 4u) continue;
    for (std::uint32_t i = 0; i < count; ++i) {
      const Point2d& a = polygon.vertices[begin + i];
      const Point2d& b = polygon.vertices[begin + (i + 1u) % count];
      for (std::uint32_t j = i + 2u; j < count; ++j) {
        // The closing segment is adjacent to the first one.
        if (i == 0u && j + 1u == count) continue;
        const Point2d& c = polygon.vertices[begin + j];
        const Point2d& d = polygon.vertices[begin + (j + 1u) % count];
        if (!properly_cross(a, b, c, d)) continue;
        crossings.push_back({ring, i, j});
        if (crossings.size() >= kTessellatePlanarRepairPairs) return crossings;
      }
    }
  }
  return crossings;
}

// The edge whose shared sample list holds `from, to` consecutively, in either
// direction: a projected ring segment always comes from one edge's samples.
inline std::optional<std::uint32_t> tessellate_planar_segment_edge(
    const TessellateState& state, const Brep& brep, std::uint32_t from, std::uint32_t to) {
  const auto edges = brep.edges();
  for (std::size_t e = 0; e < edges.size(); ++e) {
    const TessellateEdgeSamples& slot = state.edges[e];
    if (!slot.sampled) continue;
    for (std::size_t k = 0; k + 1u < slot.positions.size(); ++k) {
      const std::uint32_t p = slot.positions[k];
      const std::uint32_t q = slot.positions[k + 1u];
      if ((p == from && q == to) || (p == to && q == from)) {
        return static_cast<std::uint32_t>(e);
      }
    }
  }
  return std::nullopt;
}

// True when a triangle already in the mesh welds to an interior sample of the
// edge. Re-sampling then would leave that triangle on the old samples while the
// rebuilt ring skips them, which would open the seam the weld exists to close.
inline bool tessellate_edge_committed(const TessellateState& state, std::uint32_t edge,
                                      const std::vector<char>& used) {
  const TessellateEdgeSamples& slot = state.edges[edge];
  if (slot.positions.size() <= 2u) return false;
  for (std::size_t k = 1; k + 1u < slot.positions.size(); ++k) {
    if (used[slot.positions[k]] != 0) return true;
  }
  return false;
}

// Drops the samples no triangle references. Called only after a repair, so every
// other mesh keeps its indices bit for bit.
inline void tessellate_drop_unreferenced_positions(TriMesh& mesh) {
  std::vector<char> used(mesh.positions.size(), 0);
  for (const std::array<std::uint32_t, 3>& triangle : mesh.triangles) {
    used[triangle[0]] = 1;
    used[triangle[1]] = 1;
    used[triangle[2]] = 1;
  }
  std::vector<std::uint32_t> remap(mesh.positions.size(), 0u);
  std::vector<Point3d> positions;
  positions.reserve(mesh.positions.size());
  for (std::size_t i = 0; i < mesh.positions.size(); ++i) {
    if (used[i] == 0) continue;
    remap[i] = static_cast<std::uint32_t>(positions.size());
    positions.push_back(mesh.positions[i]);
  }
  if (positions.size() == mesh.positions.size()) return;
  for (std::array<std::uint32_t, 3>& triangle : mesh.triangles) {
    triangle[0] = remap[triangle[0]];
    triangle[1] = remap[triangle[1]];
    triangle[2] = remap[triangle[2]];
  }
  mesh.positions = std::move(positions);
}

// Re-samples the given edges at a finer deflection; the caller rebuilds the ring.
// Returns true when at least one edge was re-sampled.
inline bool tessellate_planar_resample(TessellateState& state,
                                       const std::vector<std::uint32_t>& edges,
                                       double deflection) {
  std::vector<char> used(state.mesh.positions.size(), 0);
  for (const std::array<std::uint32_t, 3>& triangle : state.mesh.triangles) {
    used[triangle[0]] = 1;
    used[triangle[1]] = 1;
    used[triangle[2]] = 1;
  }
  std::vector<std::uint32_t> done;
  bool repaired = false;
  for (const std::uint32_t edge : edges) {
    if (std::find(done.begin(), done.end(), edge) != done.end()) continue;
    done.push_back(edge);
    if (tessellate_edge_committed(state, edge, used)) continue;
    TessellateEdgeSamples& slot = state.edges[edge];
    if (slot.positions.size() <= 2u) continue;
    slot.positions.clear();
    slot.sampled = false;
    const double previous = state.edge_deflection[edge];
    const double base = previous > 0.0 ? previous : deflection;
    state.edge_deflection[edge] = kTessellatePlanarRepairShrink * base;
    repaired = true;
  }
  if (repaired) state.planar_repair = true;
  return repaired;
}

inline Result<void> tessellate_planar_face(TessellateState& state, const Brep& brep, FaceId id,
                                       const TessellationOptions& options,
                                       std::uint32_t repair = 0u) {
  const Face& face = brep.face(id);
  if (face.surface >= brep.geometry().surfaces.size()) {
    return Error{Errc::unsupported, "tessellate: only planar faces are supported", id.index(), 0u};
  }
  const Plane3* plane = std::get_if<Plane3>(&brep.geometry().surfaces[face.surface]);
  if (plane == nullptr) {
    return Error{Errc::unsupported, "tessellate: only planar faces are supported", id.index(), 0u};
  }
  if (!std::isfinite(plane->offset)) {
    return Error{Errc::non_finite, "tessellate: plane offset is not finite", id.index(), 0u};
  }
  if (!tessellate_vec_finite(plane->normal)) {
    return Error{Errc::non_finite, "tessellate: plane normal is not finite", id.index(), 0u};
  }
  const double normal_length = std::hypot(plane->normal[0], plane->normal[1], plane->normal[2]);
  if (!(normal_length > 0.0)) {
    return Error{Errc::degenerate, "tessellate: plane normal is zero", id.index(), 0u};
  }
  const Vec3d unit{plane->normal[0] / normal_length, plane->normal[1] / normal_length,
                   plane->normal[2] / normal_length};

  // Orthonormal frame with cross(u_axis, v_axis) == unit: a ring that is CCW in
  // (u, v) has world normal +unit. The final swap mirrors that direction for a
  // face that is stored reversed.
  const Vec3d reference =
      std::fabs(unit[0]) < 0.9 ? Vec3d{1.0, 0.0, 0.0} : Vec3d{0.0, 1.0, 0.0};
  const Vec3d raw_u = cross(reference, unit);
  const double u_length = std::hypot(raw_u[0], raw_u[1], raw_u[2]);
  if (!(u_length > 0.0)) {
    return Error{Errc::degenerate, "tessellate: plane frame is degenerate", id.index(), 0u};
  }
  const Vec3d u_axis{raw_u[0] / u_length, raw_u[1] / u_length, raw_u[2] / u_length};
  const Vec3d v_axis = cross(unit, u_axis);
  const double offset = plane->offset / normal_length;
  const Point3d origin{unit[0] * offset, unit[1] * offset, unit[2] * offset};

  std::vector<TessellateRing>& rings = state.planar.rings;
  std::size_t ring_total = 0;
  const std::size_t loop_limit = brep.loops().size();
  const std::size_t coedge_limit = brep.coedges().size();
  LoopId loop_id = face.first_loop;
  std::size_t loop_count = 0;
  while (!loop_id.is_null()) {
    if (loop_count++ > loop_limit) {
      return Error{Errc::invalid_topology, "tessellate: loop chain is cyclic", id.index(), 0u};
    }
    const Loop& loop = brep.loop(loop_id);

    if (ring_total == rings.size()) rings.emplace_back();
    TessellateRing& ring = rings[ring_total];
    ring.points.clear();
    ring.positions.clear();
    ring.outer = loop.outer;
    CoedgeId coedge_id = loop.start;
    std::size_t coedge_count = 0;
    if (coedge_id.is_null()) {
      return Error{Errc::degenerate, "tessellate: loop has no coedges", id.index(), 0u};
    }
    do {
      if (coedge_count++ > coedge_limit) {
        return Error{Errc::invalid_topology, "tessellate: coedge cycle is cyclic", id.index(), 0u};
      }
      const Coedge& coedge = brep.coedge(coedge_id);
      const std::uint32_t edge_index = coedge.edge.index();
      const double edge_deflection =
          state.edge_deflection.empty() || !(state.edge_deflection[edge_index] > 0.0)
              ? options.deflection
              : state.edge_deflection[edge_index];
      const Result<std::span<const std::uint32_t>> samples =
          tessellate_edge_positions(state, brep, coedge.edge, edge_deflection);
      if (!samples.has_value()) return samples.error();
      const std::span<const std::uint32_t> order = samples.value();
      if (coedge.reversed) {
        for (std::size_t k = order.size(); k > 0; --k) {
          const std::uint32_t index = order[k - 1];
          if (ring.positions.empty() || ring.positions.back() != index) {
            ring.positions.push_back(index);
          }
        }
      } else {
        for (const std::uint32_t index : order) {
          if (ring.positions.empty() || ring.positions.back() != index) {
            ring.positions.push_back(index);
          }
        }
      }
      coedge_id = coedge.next;
    } while (!coedge_id.is_null() && coedge_id != loop.start);
    if (coedge_id.is_null()) {
      return Error{Errc::invalid_topology, "tessellate: loop is not closed", id.index(), 0u};
    }
    if (!ring.positions.empty() && ring.positions.front() == ring.positions.back()) {
      ring.positions.pop_back();
    }
    if (ring.positions.size() < 3) {
      return Error{Errc::degenerate, "tessellate: loop has fewer than three samples",
                   id.index(), 0u};
    }
    ++ring_total;
    loop_id = loop.next;
  }
  rings.resize(ring_total);

  const TessellateRing* outer_ring = nullptr;
  for (const TessellateRing& ring : rings) {
    if (!ring.outer) continue;
    if (outer_ring != nullptr) {
      return Error{Errc::invalid_topology, "tessellate: face has more than one outer loop",
                   id.index(), 0u};
    }
    outer_ring = &ring;
  }
  if (outer_ring == nullptr) {
    return Error{Errc::degenerate, "tessellate: face has no outer loop", id.index(), 0u};
  }

  Polygon2d& polygon = state.planar.polygon;
  polygon.vertices.clear();
  polygon.ring_starts.clear();
  polygon.ring_starts.push_back(0u);
  TessellateTrimmedRingLayout& layout = state.planar.layout;
  layout.ring_of.clear();
  layout.ring_begin.clear();
  layout.ring_count.clear();
  std::vector<std::uint32_t>& polygon_positions = state.planar.polygon_positions;
  polygon_positions.clear();
  const auto append_ring = [&](const TessellateRing& ring, bool want_outer) -> Errc {
    std::vector<Point2d>& points = state.planar.projected;
    std::vector<std::uint32_t>& positions = state.planar.projected_positions;
    points.clear();
    positions.assign(ring.positions.begin(), ring.positions.end());
    points.reserve(positions.size());
    for (const std::uint32_t index : positions) {
      const Vec3d relative = state.mesh.positions[index] - origin;
      const Point2d projected{dot(relative, u_axis), dot(relative, v_axis)};
      if (!(std::isfinite(projected[0]) && std::isfinite(projected[1]))) {
        return Errc::non_finite;
      }
      points.push_back(projected);
    }
    const int orientation = ring_orientation2(points);
    if (orientation == 0) return Errc::degenerate;
    if ((orientation > 0) != want_outer) {
      std::reverse(points.begin(), points.end());
      std::reverse(positions.begin(), positions.end());
    }
    layout.ring_begin.push_back(static_cast<std::uint32_t>(polygon.vertices.size()));
    layout.ring_count.push_back(static_cast<std::uint32_t>(points.size()));
    for (std::size_t k = 0; k < points.size(); ++k) {
      polygon.vertices.push_back(points[k]);
      polygon_positions.push_back(positions[k]);
    }
    polygon.ring_starts.push_back(static_cast<std::uint32_t>(polygon.vertices.size()));
    return Errc::none;
  };

  Errc status = append_ring(*outer_ring, true);
  if (status != Errc::none) {
    return Error{status, "tessellate: outer loop cannot be projected", id.index(), 0u};
  }
  for (const TessellateRing& ring : rings) {
    if (&ring == outer_ring) continue;
    status = append_ring(ring, false);
    if (status != Errc::none) {
      return Error{status, "tessellate: hole loop cannot be projected", id.index(), 0u};
    }
  }

  const double area = polygon_area2(polygon);
  if (!std::isfinite(area) || !(area > 0.0)) {
    return Error{Errc::degenerate, "tessellate: planar face has no area", id.index(), 0u};
  }

  const Triangulation2 triangulation = triangulate_polygon2(polygon);
  if (!triangulation.ok) {
    if (repair < kTessellatePlanarRepairRounds) {
      const std::vector<std::array<std::uint32_t, 3>> crossings =
          tessellate_planar_crossings(polygon);
      std::vector<std::uint32_t> targets;
      for (const std::array<std::uint32_t, 3>& crossing : crossings) {
        const std::uint32_t begin = layout.ring_begin[crossing[0]];
        const std::uint32_t count = layout.ring_count[crossing[0]];
        for (const std::uint32_t k : {crossing[1], crossing[2]}) {
          const std::uint32_t p = polygon_positions[begin + k];
          const std::uint32_t q = polygon_positions[begin + (k + 1u) % count];
          const std::optional<std::uint32_t> edge =
              tessellate_planar_segment_edge(state, brep, p, q);
          if (edge.has_value()) targets.push_back(edge.value());
        }
      }
      if (!targets.empty() &&
          tessellate_planar_resample(state, targets, options.deflection)) {
        return tessellate_planar_face(state, brep, id, options, repair + 1u);
      }
    }
    return Error{Errc::degenerate, "tessellate: planar face triangulation failed", id.index(), 0u};
  }
  layout.ring_of.resize(polygon.vertices.size());
  for (std::uint32_t ring = 0; ring < layout.ring_begin.size(); ++ring) {
    for (std::uint32_t sample = 0; sample < layout.ring_count[ring]; ++sample) {
      layout.ring_of[layout.ring_begin[ring] + sample] = ring;
    }
  }
  const Result<std::vector<std::array<std::uint32_t, 3>>> expanded = tessellate_expand_trimmed_runs(
      polygon.vertices, layout, triangulation.triangles, id);
  if (!expanded.has_value()) return expanded.error();
  for (const std::array<std::uint32_t, 3>& triangle : expanded.value()) {
    std::array<std::uint32_t, 3> mapped{polygon_positions[triangle[0]],
                                        polygon_positions[triangle[1]],
                                        polygon_positions[triangle[2]]};
    if (face.reversed) std::swap(mapped[1], mapped[2]);
    state.mesh.triangles.push_back(mapped);
    state.mesh.triangle_face.push_back(id.index());
  }
  return {};
}

// One boundary edge of a face with the welded position indices of its samples in
// edge-parameter order. Curved faces derive their grids from these samples, so a
// seam column or a cap ring is the same sequence of vertices the adjacent face
// sees and the mesh stays watertight.
struct TessellateBoundaryEdge {
  EdgeId edge{};
  std::vector<std::uint32_t> positions;
};

// Collects every distinct boundary edge of a face once, in loop order.
inline Result<std::vector<TessellateBoundaryEdge>> tessellate_boundary_edges(
    TessellateState& state, const Brep& brep, FaceId id, double deflection) {
  const Face& face = brep.face(id);
  std::vector<TessellateBoundaryEdge> edges;
  const std::size_t loop_limit = brep.loops().size();
  const std::size_t coedge_limit = brep.coedges().size();
  LoopId loop_id = face.first_loop;
  std::size_t loop_count = 0;
  if (loop_id.is_null()) {
    return Error{Errc::degenerate, "tessellate: face has no loop", id.index(), 0u};
  }
  while (!loop_id.is_null()) {
    if (loop_count++ > loop_limit) {
      return Error{Errc::invalid_topology, "tessellate: loop chain is cyclic", id.index(), 0u};
    }
    const Loop& loop = brep.loop(loop_id);
    CoedgeId coedge_id = loop.start;
    std::size_t coedge_count = 0;
    if (coedge_id.is_null()) {
      return Error{Errc::degenerate, "tessellate: loop has no coedges", id.index(), 0u};
    }
    do {
      if (coedge_count++ > coedge_limit) {
        return Error{Errc::invalid_topology, "tessellate: coedge cycle is cyclic", id.index(), 0u};
      }
      const Coedge& coedge = brep.coedge(coedge_id);
      bool known = false;
      for (const TessellateBoundaryEdge& edge : edges) {
        if (edge.edge == coedge.edge) {
          known = true;
          break;
        }
      }
      if (!known) {
        const Result<std::span<const std::uint32_t>> samples =
            tessellate_edge_positions(state, brep, coedge.edge, deflection);
        if (!samples.has_value()) return samples.error();
        TessellateBoundaryEdge boundary;
        boundary.edge = coedge.edge;
        boundary.positions.assign(samples.value().begin(), samples.value().end());
        edges.push_back(std::move(boundary));
      }
      coedge_id = coedge.next;
    } while (!coedge_id.is_null() && coedge_id != loop.start);
    if (coedge_id.is_null()) {
      return Error{Errc::invalid_topology, "tessellate: loop is not closed", id.index(), 0u};
    }
    loop_id = loop.next;
  }
  return edges;
}

inline const CircleCurve3* tessellate_circle_curve(const Brep& brep, EdgeId id) {
  const Edge& edge = brep.edge(id);
  if (edge.curve == kNoGeometry || edge.curve >= brep.geometry().curves.size()) return nullptr;
  return std::get_if<CircleCurve3>(&brep.geometry().curves[edge.curve]);
}

// True when the face is a single loop of exactly three non-closed circle arcs --
// the spherical octant shape handled by tessellate_sphere_face. A sphere face
// with straight or missing edges is not a patch and must keep the generic
// "untrimmed full rectangle" rejection in mass_properties.
inline bool tessellate_face_is_sphere_patch(const Brep& brep, FaceId id) {
  const Face& face = brep.face(id);
  if (face.first_loop.is_null() || !brep.loop(face.first_loop).next.is_null()) return false;
  const Loop& loop = brep.loop(face.first_loop);
  if (loop.start.is_null()) return false;
  std::size_t count = 0;
  CoedgeId coedge = loop.start;
  do {
    const EdgeId edge_id = brep.coedge(coedge).edge;
    const Edge& edge = brep.edge(edge_id);
    if (edge.v0 == edge.v1) return false;
    if (tessellate_circle_curve(brep, edge_id) == nullptr) return false;
    if (++count > 3u) return false;
    coedge = brep.coedge(coedge).next;
  } while (!coedge.is_null() && coedge != loop.start);
  return count == 3u && coedge == loop.start;
}

inline void tessellate_push_triangle(TessellateState& state, FaceId id, bool reversed,
                                     std::uint32_t a, std::uint32_t b, std::uint32_t c) {
  std::array<std::uint32_t, 3> triangle{a, b, c};
  if (reversed) std::swap(triangle[1], triangle[2]);
  state.mesh.triangles.push_back(triangle);
  state.mesh.triangle_face.push_back(id.index());
}

// Cylinder lateral face: the two cap circles supply the sample count and the
// welded rings, so the caps and the lateral band share their boundary vertices.
// The lateral grid is the same edge in edge-parameter order, and the seam column
// is the seam line's own samples rather than new positions.
inline Result<void> tessellate_cylinder_face(TessellateState& state, const Brep& brep, FaceId id,
                                             const Cylinder3& cylinder, double deflection) {
  if (!tessellate_point_finite(cylinder.origin) || !tessellate_vec_finite(cylinder.axis) ||
      !std::isfinite(cylinder.radius)) {
    return Error{Errc::non_finite, "tessellate: cylinder surface is not finite", id.index(), 0u};
  }
  if (!(cylinder.radius > 0.0)) {
    return Error{Errc::degenerate, "tessellate: cylinder radius must be positive", id.index(), 0u};
  }
  const Result<std::vector<TessellateBoundaryEdge>> collected =
      tessellate_boundary_edges(state, brep, id, deflection);
  if (!collected.has_value()) return collected.error();
  const TessellateBoundaryEdge* first_circle = nullptr;
  const TessellateBoundaryEdge* second_circle = nullptr;
  for (const TessellateBoundaryEdge& boundary : collected.value()) {
    if (tessellate_circle_curve(brep, boundary.edge) == nullptr) continue;
    const Edge& edge = brep.edge(boundary.edge);
    if (!(edge.v0 == edge.v1)) continue;
    if (first_circle == nullptr) {
      first_circle = &boundary;
    } else if (second_circle == nullptr) {
      second_circle = &boundary;
    } else {
      return Error{Errc::invalid_topology, "tessellate: cylinder face has too many circles",
                   id.index(), 0u};
    }
  }
  if (first_circle == nullptr || second_circle == nullptr) {
    return Error{Errc::invalid_topology, "tessellate: cylinder face is missing a cap circle",
                 id.index(), 0u};
  }
  // The full-band grid only covers a face whose boundary is the two closed cap
  // circles plus straight seam lines. A trimmed band carries the window rim as
  // open arcs or polyline trim edges and must not be tessellated as if the
  // window were still there.
  for (const TessellateBoundaryEdge& boundary : collected.value()) {
    if (&boundary == first_circle || &boundary == second_circle) continue;
    const Edge& edge = brep.edge(boundary.edge);
    const bool line = edge.curve < brep.geometry().curves.size() &&
                      std::holds_alternative<LineCurve3>(brep.geometry().curves[edge.curve]);
    if (!line) {
      return Error{Errc::invalid_topology, "tessellate: cylinder face is not a full band",
                   id.index(), 0u};
    }
  }
  const auto axial = [&](const TessellateBoundaryEdge& boundary) {
    const Point3d& point = state.mesh.positions[boundary.positions.front()];
    return dot(point - cylinder.origin, cylinder.axis);
  };
  const TessellateBoundaryEdge* base = first_circle;
  const TessellateBoundaryEdge* top = second_circle;
  if (axial(*base) > axial(*top)) std::swap(base, top);
  const std::size_t count = base->positions.size();
  if (count < 3 || top->positions.size() != count) {
    return Error{Errc::degenerate, "tessellate: cylinder cap circles disagree", id.index(), 0u};
  }
  const bool reversed = brep.face(id).reversed;
  for (std::size_t k = 0; k < count; ++k) {
    const std::size_t next = (k + 1) % count;
    tessellate_push_triangle(state, id, reversed, base->positions[k], base->positions[next],
                             top->positions[next]);
    tessellate_push_triangle(state, id, reversed, base->positions[k], top->positions[next],
                             top->positions[k]);
  }
  return {};
}

// Cone lateral face: the base circle is used unchanged and every base sample is
// joined to the single apex vertex, which also makes the apex a fan pole rather
// than a ring copy.
inline Result<void> tessellate_cone_face(TessellateState& state, const Brep& brep, FaceId id,
                                         const Cone3& cone, double deflection) {
  if (!tessellate_point_finite(cone.origin) || !tessellate_vec_finite(cone.axis) ||
      !std::isfinite(cone.radius) || !std::isfinite(cone.half_angle)) {
    return Error{Errc::non_finite, "tessellate: cone surface is not finite", id.index(), 0u};
  }
  if (!(cone.radius > 0.0) || !(cone.half_angle > 0.0) || !(cone.half_angle < 0.5 * kPi)) {
    return Error{Errc::degenerate, "tessellate: cone surface is degenerate", id.index(), 0u};
  }
  const Result<std::vector<TessellateBoundaryEdge>> collected =
      tessellate_boundary_edges(state, brep, id, deflection);
  if (!collected.has_value()) return collected.error();
  const TessellateBoundaryEdge* base = nullptr;
  const TessellateBoundaryEdge* seam = nullptr;
  for (const TessellateBoundaryEdge& boundary : collected.value()) {
    const Edge& edge = brep.edge(boundary.edge);
    if (tessellate_circle_curve(brep, boundary.edge) != nullptr && edge.v0 == edge.v1) {
      if (base != nullptr) {
        return Error{Errc::invalid_topology, "tessellate: cone face has too many circles",
                     id.index(), 0u};
      }
      base = &boundary;
    } else {
      if (seam != nullptr) {
        return Error{Errc::invalid_topology, "tessellate: cone face has too many seam edges",
                     id.index(), 0u};
      }
      seam = &boundary;
    }
  }
  if (base == nullptr || seam == nullptr || seam->positions.size() != 2) {
    return Error{Errc::invalid_topology, "tessellate: cone face is missing its seam", id.index(),
                 0u};
  }
  if (base->positions.size() < 3) {
    return Error{Errc::degenerate, "tessellate: cone base circle is too coarse", id.index(), 0u};
  }
  const std::uint32_t first_index = seam->positions.front();
  const std::uint32_t last_index = seam->positions.back();
  const Point3d& first_point = state.mesh.positions[first_index];
  const Point3d& last_point = state.mesh.positions[last_index];
  const double first_axial = dot(first_point - cone.origin, cone.axis);
  const double last_axial = dot(last_point - cone.origin, cone.axis);
  const std::uint32_t apex = last_axial > first_axial ? last_index : first_index;
  const double dx = state.mesh.positions[apex][0] - state.mesh.positions[base->positions[0]][0];
  const double dy = state.mesh.positions[apex][1] - state.mesh.positions[base->positions[0]][1];
  const double dz = state.mesh.positions[apex][2] - state.mesh.positions[base->positions[0]][2];
  if (!(dx * dx + dy * dy + dz * dz > 0.0)) {
    return Error{Errc::degenerate, "tessellate: cone apex coincides with its base ring",
                 id.index(), 0u};
  }
  const bool reversed = brep.face(id).reversed;
  const std::size_t count = base->positions.size();
  for (std::size_t k = 0; k < count; ++k) {
    const std::size_t next = (k + 1) % count;
    tessellate_push_triangle(state, id, reversed, base->positions[k], base->positions[next], apex);
  }
  return {};
}

// Spherical octant patch: an eighth-sphere face is bounded by three quarter arcs
// (two meridians from the chart pole and the equator arc between them). The
// boundary samples supply the whole grid - the meridians give the latitude rows
// and the equator gives the longitude columns - so the patch reuses exactly the
// vertices of the adjacent cylinder bands. Every interior row is a constant
// latitude arc; the last row collapses to the single welded pole vertex.
inline Result<void> tessellate_sphere_patch(TessellateState& state, const Brep& brep, FaceId id,
                                            const Sphere3& sphere, double deflection,
                                            const std::vector<TessellateBoundaryEdge>& collected) {
  // The rows are built from the boundary samples, so the edge builder has already
  // fixed the sampling step.
  (void)deflection;
  const Face& face = brep.face(id);
  if (collected.size() != 3) {
    return Error{Errc::invalid_topology, "tessellate: sphere face has too many seam arcs",
                 id.index(), 0u};
  }
  for (const TessellateBoundaryEdge& boundary : collected) {
    if (boundary.positions.size() < 2) {
      return Error{Errc::invalid_topology, "tessellate: sphere face has too many seam arcs",
                   id.index(), 0u};
    }
  }

  // Walk the single loop so every chain follows the face's traversal direction.
  std::vector<std::vector<std::uint32_t>> chains;
  chains.reserve(3);
  const std::size_t loop_limit = brep.loops().size();
  const std::size_t coedge_limit = brep.coedges().size();
  std::size_t loop_count = 0;
  for (LoopId loop_id = face.first_loop; !loop_id.is_null(); loop_id = brep.loop(loop_id).next) {
    if (loop_count++ > loop_limit) {
      return Error{Errc::invalid_topology, "tessellate: loop chain is cyclic", id.index(), 0u};
    }
    const Loop& loop = brep.loop(loop_id);
    CoedgeId coedge_id = loop.start;
    if (coedge_id.is_null()) {
      return Error{Errc::degenerate, "tessellate: loop has no coedges", id.index(), 0u};
    }
    std::size_t coedge_count = 0;
    do {
      if (coedge_count++ > coedge_limit) {
        return Error{Errc::invalid_topology, "tessellate: coedge cycle is cyclic", id.index(), 0u};
      }
      const Coedge& coedge = brep.coedge(coedge_id);
      const TessellateBoundaryEdge* boundary = nullptr;
      for (const TessellateBoundaryEdge& candidate : collected) {
        if (candidate.edge == coedge.edge) {
          boundary = &candidate;
          break;
        }
      }
      if (boundary == nullptr) {
        return Error{Errc::invalid_topology, "tessellate: sphere patch is not a single octant",
                     id.index(), 0u};
      }
      if (coedge.reversed) {
        chains.emplace_back(boundary->positions.rbegin(), boundary->positions.rend());
      } else {
        chains.emplace_back(boundary->positions.begin(), boundary->positions.end());
      }
      coedge_id = coedge.next;
    } while (!coedge_id.is_null() && coedge_id != loop.start);
    if (coedge_id.is_null()) {
      return Error{Errc::invalid_topology, "tessellate: loop is not closed", id.index(), 0u};
    }
  }
  if (chains.size() != 3) {
    return Error{Errc::invalid_topology, "tessellate: sphere patch is not a single octant",
                 id.index(), 0u};
  }
  for (std::size_t chain = 0; chain < chains.size(); ++chain) {
    if (chains[chain].front() != chains[(chain + 2) % 3].back()) {
      return Error{Errc::invalid_topology, "tessellate: sphere patch boundary is not closed",
                   id.index(), 0u};
    }
  }

  // chain[i] connects corner[i] to corner[i + 1]; project the corners in loop
  // order so the longitude unwrapping never jumps across the chart seam.
  double corner_u[3] = {0.0, 0.0, 0.0};
  double corner_v[3] = {0.0, 0.0, 0.0};
  double previous_u = 0.0;
  bool has_previous_u = false;
  for (std::size_t corner = 0; corner < 3; ++corner) {
    const Result<Point2d> projected = face_uv_project_sphere(
        sphere, state.mesh.positions[chains[corner].front()], previous_u, has_previous_u);
    if (!projected.has_value()) return projected.error();
    corner_u[corner] = projected.value()[0];
    corner_v[corner] = projected.value()[1];
    previous_u = corner_u[corner];
    has_previous_u = true;
  }

  std::size_t pole = 0;
  for (std::size_t corner = 1; corner < 3; ++corner) {
    if (std::fabs(corner_v[corner]) > std::fabs(corner_v[pole])) pole = corner;
  }
  const std::size_t equator_a = (pole + 1) % 3;
  const std::size_t equator_b = (pole + 2) % 3;
  // One corner must be strictly nearer the pole than the other two, and the two
  // equator corners must span exactly one quarter turn of longitude. Anything
  // else is a trim this patch builder does not model.
  if (!(std::fabs(corner_v[pole]) > std::fabs(corner_v[equator_a])) ||
      !(std::fabs(corner_v[pole]) > std::fabs(corner_v[equator_b]))) {
    return Error{Errc::unsupported, "tessellate: sphere patch is not a single octant",
                 id.index(), 0u};
  }
  const bool first_is_a = corner_u[equator_a] <= corner_u[equator_b];
  const std::size_t first = first_is_a ? equator_a : equator_b;
  const std::size_t second = first_is_a ? equator_b : equator_a;
  const double u0 = corner_u[first];
  const double u1 = corner_u[second];
  const double longitude_span = u1 - u0;
  const double angle_tolerance = 1e-9;
  if (!(longitude_span > 0.0) || !(longitude_span <= 0.5 * kPi + angle_tolerance)) {
    return Error{Errc::unsupported, "tessellate: sphere patch is not a single octant",
                 id.index(), 0u};
  }

  // chain[pole] runs pole -> equator_a, chain[pole + 1] is the equator and
  // chain[pole + 2] runs equator_b -> pole.
  const std::vector<std::uint32_t>& equator_chain = chains[(pole + 1) % 3];
  std::vector<std::uint32_t> equator;
  std::vector<std::uint32_t> pole_to_first;
  std::vector<std::uint32_t> second_to_pole;
  if (first_is_a) {
    equator = equator_chain;
    pole_to_first = chains[pole];
    second_to_pole = chains[(pole + 2) % 3];
  } else {
    equator.assign(equator_chain.rbegin(), equator_chain.rend());
    pole_to_first.assign(chains[(pole + 2) % 3].rbegin(), chains[(pole + 2) % 3].rend());
    second_to_pole.assign(chains[pole].rbegin(), chains[pole].rend());
  }
  // A spherical octant is bounded by two meridian arcs and one equator arc. The
  // pole and longitude-span gates above are not enough on their own: a trim that
  // merely passes through the pole and the two equator corners can still bulge in
  // longitude, and the row builder below would then sweep the whole lune. Every
  // non-pole sample of each side chain must therefore sit on its meridian. The
  // pole itself has no longitude, so it is skipped.
  const auto on_meridian = [&](std::uint32_t index, double meridian_u) -> bool {
    const Result<Point2d> projected =
        face_uv_project_sphere(sphere, state.mesh.positions[index], meridian_u, true);
    if (!projected.has_value()) return false;
    return std::fabs(projected.value()[0] - meridian_u) <= angle_tolerance;
  };
  for (std::size_t sample = 1; sample < pole_to_first.size(); ++sample) {
    if (!on_meridian(pole_to_first[sample], u0)) {
      return Error{Errc::unsupported, "tessellate: sphere patch is not a single octant",
                   id.index(), 0u};
    }
  }
  for (std::size_t sample = 0; sample + 1 < second_to_pole.size(); ++sample) {
    if (!on_meridian(second_to_pole[sample], u1)) {
      return Error{Errc::unsupported, "tessellate: sphere patch is not a single octant",
                   id.index(), 0u};
    }
  }
  const std::size_t columns = equator.size() - 1;
  const std::size_t n_v = pole_to_first.size() - 1;
  if (n_v == 0 || second_to_pole.size() != n_v + 1) {
    return Error{Errc::numeric_failure, "tessellate: sphere patch meridians do not match",
                 id.index(), 0u};
  }
  const std::size_t triangle_count = columns * (2 * n_v - 1);
  if (triangle_count > kTrimmedMaxTriangles ||
      state.mesh.triangles.size() > kTrimmedMaxTriangles - triangle_count) {
    return Error{Errc::numeric_failure, "tessellate: sphere patch exceeds the triangle limit",
                 id.index(), static_cast<std::uint32_t>(kTrimmedMaxTriangles)};
  }

  const auto latitude = [&](std::uint32_t index) -> Result<double> {
    const Result<Point2d> projected =
        face_uv_project_sphere(sphere, state.mesh.positions[index], 0.0, false);
    if (!projected.has_value()) return projected.error();
    return projected.value()[1];
  };

  // Row 0 is the equator chain; row j carries the meridian samples at latitude
  // v_j and new interior points along that constant-latitude arc; the final row
  // is the welded pole vertex.
  std::vector<std::vector<std::uint32_t>> rows;
  rows.reserve(n_v + 1);
  rows.push_back(std::move(equator));
  for (std::size_t j = 1; j < n_v; ++j) {
    const std::uint32_t left = pole_to_first[n_v - j];
    const std::uint32_t right = second_to_pole[j];
    const Result<double> left_latitude = latitude(left);
    if (!left_latitude.has_value()) return left_latitude.error();
    const Result<double> right_latitude = latitude(right);
    if (!right_latitude.has_value()) return right_latitude.error();
    if (!(std::fabs(left_latitude.value() - right_latitude.value()) <= 1e-12)) {
      return Error{Errc::numeric_failure, "tessellate: sphere patch meridians do not match",
                   id.index(), 0u};
    }
    const double v = left_latitude.value();
    std::vector<std::uint32_t> row;
    row.reserve(columns + 1);
    row.push_back(left);
    for (std::size_t column = 1; column < columns; ++column) {
      const double u =
          u0 + (u1 - u0) * static_cast<double>(column) / static_cast<double>(columns);
      const Result<std::uint32_t> appended = tessellate_append_point(state, sphere.eval(u, v));
      if (!appended.has_value()) return appended.error();
      row.push_back(appended.value());
    }
    row.push_back(right);
    rows.push_back(std::move(row));
  }
  const std::uint32_t pole_index = chains[pole].front();
  rows.push_back(std::vector<std::uint32_t>{pole_index});

  const std::size_t first_triangle = state.mesh.triangles.size();
  const bool reversed = face.reversed;
  for (std::size_t j = 0; j + 1 < n_v; ++j) {
    const std::vector<std::uint32_t>& lower = rows[j];
    const std::vector<std::uint32_t>& upper = rows[j + 1];
    for (std::size_t column = 0; column < columns; ++column) {
      tessellate_push_triangle(state, id, reversed, lower[column], lower[column + 1],
                               upper[column + 1]);
      tessellate_push_triangle(state, id, reversed, lower[column], upper[column + 1],
                               upper[column]);
    }
  }
  const std::vector<std::uint32_t>& last_row = rows[n_v - 1];
  for (std::size_t column = 0; column < columns; ++column) {
    tessellate_push_triangle(state, id, reversed, last_row[column], last_row[column + 1],
                             pole_index);
  }

  // The uv winding alone is not trusted: use the first non-degenerate triangle
  // to make the mesh agree with the face sense (outward for a forward octant,
  // inward for a reversed one).
  for (std::size_t triangle = first_triangle; triangle < state.mesh.triangles.size(); ++triangle) {
    const std::array<std::uint32_t, 3>& indices = state.mesh.triangles[triangle];
    const Point3d& p0 = state.mesh.positions[indices[0]];
    const Point3d& p1 = state.mesh.positions[indices[1]];
    const Point3d& p2 = state.mesh.positions[indices[2]];
    const Vec3d normal = cross(p1 - p0, p2 - p0);
    if (!(dot(normal, normal) > 0.0)) continue;
    if ((dot(normal, p0 - sphere.center) < 0.0) != reversed) {
      for (std::size_t flip = first_triangle; flip < state.mesh.triangles.size(); ++flip) {
        std::swap(state.mesh.triangles[flip][1], state.mesh.triangles[flip][2]);
      }
    }
    break;
  }
  return {};
}

// Sphere face: the meridian seam supplies the v grid; every u column is a full
// turn at the same v, and both poles collapse to the seam endpoints so the mesh
// has a single south and a single north vertex.
inline Result<void> tessellate_sphere_face(TessellateState& state, const Brep& brep, FaceId id,
                                           const Sphere3& sphere, double deflection) {
  if (!tessellate_point_finite(sphere.center) || !tessellate_vec_finite(sphere.axis) ||
      !std::isfinite(sphere.radius)) {
    return Error{Errc::non_finite, "tessellate: sphere surface is not finite", id.index(), 0u};
  }
  if (!(sphere.radius > 0.0)) {
    return Error{Errc::degenerate, "tessellate: sphere radius must be positive", id.index(), 0u};
  }
  const Result<std::vector<TessellateBoundaryEdge>> collected =
      tessellate_boundary_edges(state, brep, id, deflection);
  if (!collected.has_value()) return collected.error();
  const TessellateBoundaryEdge* seam = nullptr;
  std::size_t seam_arcs = 0;
  for (const TessellateBoundaryEdge& boundary : collected.value()) {
    const Edge& edge = brep.edge(boundary.edge);
    if (tessellate_circle_curve(brep, boundary.edge) == nullptr || edge.v0 == edge.v1) continue;
    if (seam == nullptr) seam = &boundary;
    ++seam_arcs;
  }
  // A spherical octant is a single loop bounded by three quarter arcs rather than
  // by one meridian seam; it has its own row-from-the-boundary builder.
  if (seam_arcs > 1) {
    const LoopId first_loop = brep.face(id).first_loop;
    if (seam_arcs == 3 && !first_loop.is_null() && brep.loop(first_loop).next.is_null()) {
      return tessellate_sphere_patch(state, brep, id, sphere, deflection, collected.value());
    }
    return Error{Errc::invalid_topology, "tessellate: sphere face has too many seam arcs",
                 id.index(), 0u};
  }
  if (seam == nullptr || seam->positions.size() < 3) {
    return Error{Errc::invalid_topology, "tessellate: sphere face is missing its meridian",
                 id.index(), 0u};
  }
  const Edge& seam_edge = brep.edge(seam->edge);
  const std::size_t segments = seam->positions.size() - 1;
  const double span = seam_edge.t1 - seam_edge.t0;
  if (!std::isfinite(span) || !(span > 0.0)) {
    return Error{Errc::degenerate, "tessellate: sphere meridian interval is invalid", id.index(),
                 0u};
  }
  const double step_v = span / static_cast<double>(segments);
  double count = std::ceil(2.0 * kPi / step_v);
  if (!(count >= 3.0)) count = 3.0;
  const double maximum = static_cast<double>(std::numeric_limits<std::uint32_t>::max());
  if (!(count <= maximum)) {
    return Error{Errc::numeric_failure, "tessellate: sphere u count is too large", id.index(), 0u};
  }
  const std::uint32_t n_u = static_cast<std::uint32_t>(count);
  const double step_u = 2.0 * kPi / static_cast<double>(n_u);

  std::vector<std::vector<std::uint32_t>> rows(segments + 1);
  rows.front().push_back(seam->positions.front());
  rows.back().push_back(seam->positions.back());
  for (std::size_t j = 1; j < segments; ++j) {
    rows[j].push_back(seam->positions[j]);
    const double v = seam_edge.t0 + step_v * static_cast<double>(j);
    for (std::uint32_t k = 1; k < n_u; ++k) {
      const Result<std::uint32_t> index =
          tessellate_append_point(state, sphere.eval(step_u * static_cast<double>(k), v));
      if (!index.has_value()) return index.error();
      rows[j].push_back(index.value());
    }
  }

  const bool reversed = brep.face(id).reversed;
  for (std::size_t j = 0; j < segments; ++j) {
    const std::vector<std::uint32_t>& a = rows[j];
    const std::vector<std::uint32_t>& b = rows[j + 1];
    const bool a_pole = a.size() == 1;
    const bool b_pole = b.size() == 1;
    for (std::uint32_t k = 0; k < n_u; ++k) {
      const std::uint32_t next = (k + 1) % n_u;
      if (a_pole) {
        tessellate_push_triangle(state, id, reversed, a[0], b[next], b[k]);
      } else if (b_pole) {
        tessellate_push_triangle(state, id, reversed, a[k], a[next], b[0]);
      } else {
        tessellate_push_triangle(state, id, reversed, a[k], a[next], b[next]);
        tessellate_push_triangle(state, id, reversed, a[k], b[next], b[k]);
      }
    }
  }
  return {};
}

// Torus face: both circles are closed seams. The u seam is the ring whose
// samples are nearly axial-offset free, the v seam is the minor circle; both
// grids wrap in their own direction and reuse the seam samples at k == 0 / j == 0.
inline Result<void> tessellate_torus_face(TessellateState& state, const Brep& brep, FaceId id,
                                          const Torus3& torus, double deflection) {
  if (!tessellate_point_finite(torus.center) || !tessellate_vec_finite(torus.axis) ||
      !std::isfinite(torus.major_radius) || !std::isfinite(torus.minor_radius)) {
    return Error{Errc::non_finite, "tessellate: torus surface is not finite", id.index(), 0u};
  }
  if (!(torus.minor_radius > 0.0) || !(torus.major_radius > torus.minor_radius)) {
    return Error{Errc::degenerate, "tessellate: torus radii are degenerate", id.index(), 0u};
  }
  const Result<std::vector<TessellateBoundaryEdge>> collected =
      tessellate_boundary_edges(state, brep, id, deflection);
  if (!collected.has_value()) return collected.error();
  const TessellateBoundaryEdge* first_circle = nullptr;
  const TessellateBoundaryEdge* second_circle = nullptr;
  for (const TessellateBoundaryEdge& boundary : collected.value()) {
    if (tessellate_circle_curve(brep, boundary.edge) == nullptr) continue;
    const Edge& edge = brep.edge(boundary.edge);
    if (!(edge.v0 == edge.v1)) continue;
    if (first_circle == nullptr) {
      first_circle = &boundary;
    } else if (second_circle == nullptr) {
      second_circle = &boundary;
    } else {
      return Error{Errc::invalid_topology, "tessellate: torus face has too many circles",
                   id.index(), 0u};
    }
  }
  if (first_circle == nullptr || second_circle == nullptr) {
    return Error{Errc::invalid_topology, "tessellate: torus face is missing a seam", id.index(),
                 0u};
  }
  const auto axial_extent = [&](const TessellateBoundaryEdge& boundary) {
    double maximum = 0.0;
    for (const std::uint32_t index : boundary.positions) {
      const double offset = std::fabs(dot(state.mesh.positions[index] - torus.center, torus.axis));
      if (!(offset <= maximum)) maximum = offset;
    }
    return maximum;
  };
  const TessellateBoundaryEdge* u_seam = first_circle;
  const TessellateBoundaryEdge* v_seam = second_circle;
  if (axial_extent(*u_seam) > axial_extent(*v_seam)) std::swap(u_seam, v_seam);
  const std::size_t n_u = u_seam->positions.size();
  const std::size_t n_v = v_seam->positions.size();
  if (n_u < 3 || n_v < 3) {
    return Error{Errc::degenerate, "tessellate: torus seam circles are too coarse", id.index(), 0u};
  }
  const Edge& u_edge = brep.edge(u_seam->edge);
  const Edge& v_edge = brep.edge(v_seam->edge);
  const double step_u = (u_edge.t1 - u_edge.t0) / static_cast<double>(n_u);
  const double step_v = (v_edge.t1 - v_edge.t0) / static_cast<double>(n_v);
  if (!std::isfinite(step_u) || !std::isfinite(step_v) || !(step_u > 0.0) || !(step_v > 0.0)) {
    return Error{Errc::degenerate, "tessellate: torus seam interval is invalid", id.index(), 0u};
  }

  std::vector<std::vector<std::uint32_t>> rows(n_v);
  rows.front() = u_seam->positions;
  for (std::size_t j = 1; j < n_v; ++j) {
    rows[j].push_back(v_seam->positions[j]);
    const double v = v_edge.t0 + step_v * static_cast<double>(j);
    for (std::size_t k = 1; k < n_u; ++k) {
      const double u = u_edge.t0 + step_u * static_cast<double>(k);
      const Result<std::uint32_t> index = tessellate_append_point(state, torus.eval(u, v));
      if (!index.has_value()) return index.error();
      rows[j].push_back(index.value());
    }
  }

  const bool reversed = brep.face(id).reversed;
  for (std::size_t j = 0; j < n_v; ++j) {
    const std::vector<std::uint32_t>& a = rows[j];
    const std::vector<std::uint32_t>& b = rows[(j + 1) % n_v];
    for (std::size_t k = 0; k < n_u; ++k) {
      const std::size_t next = (k + 1) % n_u;
      tessellate_push_triangle(state, id, reversed, a[k], a[next], b[next]);
      tessellate_push_triangle(state, id, reversed, a[k], b[next], b[k]);
    }
  }
  return {};
}

// One boundary ring of a trimmed analytic face: the uv points and the welded
// position index of every point. The positions are exactly the edge samples the
// neighbouring faces see, so the trimmed triangles reuse the shared weld.
struct TessellateTrimmedRing {
  std::vector<Point2d> points;
  std::vector<std::uint32_t> positions;
  bool outer = false;
};

// Triangulates one trimmed polygon (outer ring first, then holes) and maps the
// uv triangle indices back to the shared position pool. A positive
// `interior_edge` asks the constrained-Delaunay mesher for well-shaped triangles
// with interior edges no longer than that in uv, which is what makes the
// post-refinement converge; without it the caller gets the ear clipper. The CDT
// is a preference, never a requirement: any failure (a numeric predicate, a
// constraint recovery, the point cap) falls back to `triangulate_trimmed_domain`,
// so no caller regresses. The mesher's interior Steiner points are placed on the
// surface here, so a positive target is usable.
inline Result<std::vector<std::array<std::uint32_t, 3>>>
tessellate_trimmed_polygon_triangles(std::vector<TessellateTrimmedRing> rings,
                                     TessellateState& state, const FaceUvProjection& projection,
                                     FaceId id, double interior_edge = -1.0) {
  std::vector<TrimmedBoundary> boundaries;
  TessellateTrimmedRingLayout layout;
  std::vector<std::uint32_t> positions;
  boundaries.reserve(rings.size());
  for (TessellateTrimmedRing& ring : rings) {
    TrimmedBoundary boundary;
    boundary.outer = ring.outer;
    boundary.points = std::move(ring.points);
    boundary.arcs.resize(boundary.points.size());
    layout.ring_begin.push_back(static_cast<std::uint32_t>(positions.size()));
    layout.ring_count.push_back(static_cast<std::uint32_t>(boundary.points.size()));
    positions.insert(positions.end(), ring.positions.begin(), ring.positions.end());
    boundaries.push_back(std::move(boundary));
  }
  layout.ring_of.resize(positions.size());
  for (std::uint32_t ring = 0; ring < layout.ring_begin.size(); ++ring) {
    for (std::uint32_t sample = 0; sample < layout.ring_count[ring]; ++sample) {
      layout.ring_of[layout.ring_begin[ring] + sample] = ring;
    }
  }
  std::optional<TrimmedUvTriangulation> triangulation;
  if (interior_edge >= 0.0) {
    // The samples' 3D positions, in the same order as the mesher's pool prefix:
    // the mesher may only drop a sample that is collinear with its neighbours in
    // SPACE, so that both faces of a shared edge collapse the same run.
    std::vector<Point3d> ring_points;
    ring_points.reserve(positions.size());
    for (const std::uint32_t position : positions) {
      ring_points.push_back(state.mesh.positions[position]);
    }
    Result<TrimmedUvTriangulation> cdt =
        detail::triangulate_trimmed_domain_cdt(boundaries, interior_edge, ring_points);
    if (cdt.has_value()) triangulation = std::move(cdt.value());
  }
  if (!triangulation.has_value()) {
    Result<TrimmedUvTriangulation> plain = triangulate_trimmed_domain(boundaries);
    if (!plain.has_value()) return plain.error();
    triangulation = std::move(plain.value());
  }
  // The mesher keeps every ring sample first in its pool and appends its interior
  // Steiner points after them, so a pool index at or beyond the sample count is a
  // point this path has not placed yet. Placing it keeps the mapping below valid.
  // Its edges belong to no ring, so the run expander must leave them alone.
  const std::uint32_t interior_ring = static_cast<std::uint32_t>(layout.ring_begin.size());
  while (positions.size() < triangulation->points.size()) {
    const Result<std::uint32_t> appended =
        tessellate_append_point(state, face_uv_eval(projection, triangulation->points[positions.size()]));
    if (!appended.has_value()) return appended.error();
    positions.push_back(appended.value());
    layout.ring_of.push_back(interior_ring);
  }
  const Result<std::vector<std::array<std::uint32_t, 3>>> expanded =
      tessellate_expand_trimmed_runs(triangulation->points, layout, triangulation->triangles, id);
  if (!expanded.has_value()) return expanded.error();
  std::vector<std::array<std::uint32_t, 3>> result;
  result.reserve(expanded.value().size());
  for (const std::array<std::uint32_t, 3>& triangle : expanded.value()) {
    result.push_back({positions[triangle[0]], positions[triangle[1]], positions[triangle[2]]});
  }
  return result;
}

// A periodic trimmed ring repeats its seam vertices: the loop climbs the seam at
// one end of the unwrapped u range and descends it at the other end. Triangulating
// the cut rectangle in one piece lets the ear clipper pick diagonals from both
// copies to the same far vertex, so after welding that 3D edge has four incident
// triangles. Splitting the ring at a cut placed half a period away from the seam
// keeps every piece on one side of the weld.
inline std::optional<std::array<TessellateTrimmedRing, 2>> tessellate_split_periodic_ring(
    const TessellateTrimmedRing& ring) {
  const std::size_t count = ring.points.size();
  if (count < 6) return std::nullopt;
  std::vector<std::uint32_t> sorted = ring.positions;
  std::sort(sorted.begin(), sorted.end());
  bool wrapped = false;
  for (std::size_t i = 1; i < sorted.size(); ++i) {
    if (sorted[i] == sorted[i - 1]) {
      wrapped = true;
      break;
    }
  }
  if (!wrapped) return std::nullopt;
  double u_min = ring.points[0][0];
  double u_max = u_min;
  double v_min = ring.points[0][1];
  double v_max = v_min;
  for (const Point2d& point : ring.points) {
    u_min = std::min(u_min, point[0]);
    u_max = std::max(u_max, point[0]);
    v_min = std::min(v_min, point[1]);
    v_max = std::max(v_max, point[1]);
  }
  if (!(u_max - u_min > 0.0) || u_max - u_min > 2.0 * kPi + 1e-9) return std::nullopt;
  const double target = u_min + 0.5 * (u_max - u_min);
  const double band = 0.25 * (v_max - v_min);
  std::size_t low = count;
  std::size_t high = count;
  double low_gap = 0.0;
  double high_gap = 0.0;
  for (std::size_t i = 0; i < count; ++i) {
    const Point2d& point = ring.points[i];
    const double gap = std::abs(point[0] - target);
    if (point[1] <= v_min + band && (low == count || gap < low_gap)) {
      low = i;
      low_gap = gap;
    }
    if (point[1] >= v_max - band && (high == count || gap < high_gap)) {
      high = i;
      high_gap = gap;
    }
  }
  if (low == count || high == count || low == high) return std::nullopt;
  std::array<TessellateTrimmedRing, 2> pieces;
  pieces[0].outer = true;
  pieces[1].outer = true;
  for (std::size_t piece = 0; piece < 2; ++piece) {
    const std::size_t begin = piece == 0 ? low : high;
    const std::size_t end = piece == 0 ? high : low;
    std::size_t index = begin;
    do {
      pieces[piece].points.push_back(ring.points[index]);
      pieces[piece].positions.push_back(ring.positions[index]);
      if (index == end) break;
      index = (index + 1) % count;
    } while (index != begin);
  }
  if (pieces[0].points.size() < 3 || pieces[1].points.size() < 3) return std::nullopt;
  return pieces;
}

// One boundary-aligned chain of the rectilinear strip decomposition, sorted by u.
struct TessellateStripChain {
  double v = 0.0;
  std::vector<double> u;
};

// Triangulates a rectilinear trimmed uv domain by stacking boundary-aligned
// strips instead of ear clipping the whole polygon. A domain is rectilinear when
// every boundary segment is axis aligned, which is the case for an analytic face
// cut by boxes: the cap circles and the window rims are lines of constant v, the
// trim lines are lines of constant u. Ear clipping such a polygon keeps only its
// corners and spans the band with long chords, which inflates the 3D area and
// folds the mesh; the stripes instead never span more than one row, so triangles
// follow the surface and every boundary sub-segment stays present on both sides.
// Returns `false` when the ring is not rectilinear (the caller keeps the generic
// polygon path) and an error result when the plan itself is invalid.
// A uv ring is rectilinear when every segment is parallel to a parameter axis.
// Both the strip decomposition and the trimmed mass properties require this: a
// non-rectilinear domain (a slanted cut ellipse) cannot be covered by boundary
// aligned strips, and a chordal fallback would break the surface-following
// contract at coarse deflections. Shared by tessellate.hpp and
// mass_properties.hpp so the two rejections agree.
inline bool tessellate_ring_rectilinear(const std::vector<Point2d>& points) {
  if (points.size() < 3) return false;
  for (std::size_t i = 0; i < points.size(); ++i) {
    const Point2d& a = points[i];
    const Point2d& b = points[(i + 1) % points.size()];
    const double scale = 1.0 + std::max(std::fabs(a[0]), std::fabs(a[1]));
    // A trim curve of a NURBS patch projects onto a line of constant u or v only
    // up to the projection and trim tolerances: a chain payload built in the
    // input chart and re-projected in the result chart misses the line by up to
    // about 1e-8, which is far below any genuine slant, so the band decomposition
    // still applies.
    const double tolerance = 1e-8 * scale;
    const double du = std::fabs(b[0] - a[0]);
    const double dv = std::fabs(b[1] - a[1]);
    if (du > tolerance && dv > tolerance) return false;
  }
  return true;
}

// Snaps the boundary samples of a rectilinear ring onto the ring's own bounding
// box lines. A curved trim edge projects to a line of constant u or v only up to
// the projection tolerance, so its samples can miss the box line by an ulp or
// two. The strip decomposition groups rows by exact v (and columns by exact u),
// so such a sample would become its own zero-height row and split the face into
// slivers whose long chords span the curvature and can never be refined. A
// coordinate moves only when it is within the ring-scale tolerance of that
// axis' box line and the box is wider than the tolerance, so a legitimately thin
// ring is left alone instead of being collapsed onto one line; an interior
// sample is never within tolerance of a box line on a ring wider than it.
inline void tessellate_snap_rectilinear_ring(std::vector<Point2d>& points) {
  if (points.size() < 3) return;
  double u_min = points[0][0];
  double u_max = u_min;
  double v_min = points[0][1];
  double v_max = v_min;
  for (const Point2d& point : points) {
    u_min = std::min(u_min, point[0]);
    u_max = std::max(u_max, point[0]);
    v_min = std::min(v_min, point[1]);
    v_max = std::max(v_max, point[1]);
  }
  const double scale =
      1.0 + std::max({std::fabs(u_min), std::fabs(u_max), std::fabs(v_min), std::fabs(v_max)});
  const double tolerance = 1e-8 * scale;
  const bool snap_u = (u_max - u_min) > tolerance;
  const bool snap_v = (v_max - v_min) > tolerance;
  for (Point2d& point : points) {
    if (snap_u && std::fabs(point[0] - u_min) <= tolerance) {
      point[0] = u_min;
    } else if (snap_u && std::fabs(point[0] - u_max) <= tolerance) {
      point[0] = u_max;
    }
    if (snap_v && std::fabs(point[1] - v_min) <= tolerance) {
      point[1] = v_min;
    } else if (snap_v && std::fabs(point[1] - v_max) <= tolerance) {
      point[1] = v_max;
    }
  }
}

// Collapses the coordinate noise a chart projection leaves on a ring that is
// rectilinear in exact arithmetic: the samples of one cut wall arrive with the
// same parameter up to the projection error, and the strip mesher classifies a
// segment as flat only when its other coordinate is bitwise constant. Clustering
// the coordinate values within the same tolerance snaps one wall onto a single
// column without moving any vertex: the ring positions are the shared pool and
// only the classification parameters change.
inline void tessellate_quantise_ring_coordinates(std::vector<Point2d>& points) {
  if (points.size() < 3u) return;
  const double scale = 1.0 + std::max({std::fabs(points[0][0]), std::fabs(points[0][1])});
  const double tolerance = 1e-8 * scale;
  for (int axis = 0; axis < 2; ++axis) {
    std::vector<double> values;
    values.reserve(points.size());
    for (const Point2d& point : points) values.push_back(point[axis]);
    std::sort(values.begin(), values.end());
    std::vector<double> clusters;
    clusters.reserve(values.size());
    double sum = values.front();
    std::size_t run = 1u;
    for (std::size_t i = 1u; i < values.size(); ++i) {
      if (values[i] - values[i - 1u] <= tolerance) {
        sum += values[i];
        ++run;
        continue;
      }
      clusters.push_back(sum / static_cast<double>(run));
      sum = values[i];
      run = 1u;
    }
    clusters.push_back(sum / static_cast<double>(run));
    clusters.erase(std::unique(clusters.begin(), clusters.end()), clusters.end());
    for (Point2d& point : points) {
      const auto at = std::lower_bound(clusters.begin(), clusters.end(), point[axis]);
      const double upper = at == clusters.end() ? clusters.back() : *at;
      const double lower = at == clusters.begin() ? clusters.front() : *(at - 1);
      point[axis] = std::fabs(point[axis] - lower) <= std::fabs(upper - point[axis]) ? lower : upper;
    }
  }
}

// Canonicalises a trim that follows parameter lines up to the chart's own
// curvature: a cut wall that the intersector samples along the exact surface may
// wander by a fraction of a percent of the chart while the strip mesher classifies
// a segment as flat only when one coordinate is bitwise constant. Every maximal
// run of near-vertical segments takes one mean u, every run of near-horizontal
// segments one mean v, so the ring becomes rectilinear without moving a vertex in
// space: the ring positions are the shared vertex pool and the strip mesher emits
// exactly those. Returns false when any segment is genuinely slanted.
inline bool tessellate_canonicalise_ring_runs(std::vector<Point2d>& points) {
  const std::size_t count = points.size();
  if (count < 4u) return false;
  constexpr double kSlantRatio = 1e-2;
  std::vector<int> kind(count, 0);  // 1 vertical, 2 horizontal, 0 slanted
  for (std::size_t i = 0; i < count; ++i) {
    const Point2d& a = points[i];
    const Point2d& b = points[(i + 1u) % count];
    const double du = std::fabs(a[0] - b[0]);
    const double dv = std::fabs(a[1] - b[1]);
    if (du == 0.0 && dv == 0.0) continue;
    if (du <= kSlantRatio * dv) {
      kind[i] = 1;
    } else if (dv <= kSlantRatio * du) {
      kind[i] = 2;
    } else {
      return false;
    }
  }
  std::size_t rotate = count;
  for (std::size_t i = 0; i < count; ++i) {
    if (kind[i] != kind[(i + count - 1u) % count]) {
      rotate = i;
      break;
    }
  }
  if (rotate == count) return false;  // one kind all the way round: nothing to canonicalise
  std::size_t index = rotate;
  for (std::size_t visited = 0; visited < count;) {
    const int value = kind[index];
    std::size_t run = 0;
    double sum = 0.0;
    std::size_t cursor = index;
    while (kind[cursor] == value) {
      sum += value == 1 ? points[cursor][0] : points[cursor][1];
      ++run;
      ++visited;
      cursor = (cursor + 1u) % count;
      if (cursor == rotate) break;
    }
    const double mean = sum / static_cast<double>(run);
    cursor = index;
    for (std::size_t step = 0; step < run; ++step) {
      if (value == 1) {
        points[cursor][0] = mean;
      } else {
        points[cursor][1] = mean;
      }
      cursor = (cursor + 1u) % count;
    }
    // The run's closing vertex is also the last segment's far end. Leaving it
    // at its sampled coordinate would keep that segment slanted even though the
    // strip mesher has classified the whole run as rectilinear.
    if (value == 1) {
      points[cursor][0] = mean;
    } else {
      points[cursor][1] = mean;
    }
    index = cursor;
  }
  return true;
}

inline constexpr double kStripEps = 1e-12;
inline Result<bool> tessellate_trimmed_strip_triangles_impl(
    TessellateState& state, const FaceUvProjection& projection, const TessellateTrimmedRing& outer,
    std::span<const TessellateTrimmedRing> holes, std::span<const double> extra_levels, FaceId id,
    std::vector<std::array<std::uint32_t, 3>>& triangles) {
  std::vector<const TessellateTrimmedRing*> rings;
  rings.reserve(1u + holes.size());
  rings.push_back(&outer);
  for (const TessellateTrimmedRing& hole : holes) rings.push_back(&hole);
  std::size_t count = 0;
  for (const TessellateTrimmedRing* ring : rings) {
    if (ring->points.size() < 3) return false;
    count += ring->points.size();
  }
  if (outer.points.size() < 4) return false;

  struct Horizontal {
    double v;
    double u0;
    double u1;
  };
  struct Vertical {
    double u;
    double v0;
    double v1;
  };
  std::vector<double> xs;
  std::vector<double> ys;
  std::vector<Horizontal> horizontals;
  std::vector<Vertical> verticals;
  xs.reserve(count);
  ys.reserve(count);
  double u_min = std::numeric_limits<double>::infinity();
  double u_max = -std::numeric_limits<double>::infinity();
  double v_min = std::numeric_limits<double>::infinity();
  double v_max = -std::numeric_limits<double>::infinity();
  for (const Point2d& point : outer.points) {
    u_min = std::min(u_min, point[0]);
    u_max = std::max(u_max, point[0]);
    v_min = std::min(v_min, point[1]);
    v_max = std::max(v_max, point[1]);
  }
  const double bound_tolerance =
      1e-9 * (1.0 + std::max({std::fabs(u_min), std::fabs(u_max), std::fabs(v_min),
                              std::fabs(v_max)}));
  // A trim that follows parameter lines up to the chart's own curvature arrives a
  // little off axis: one cut wall's samples differ in u by a fraction of the chart
  // span. The mesher classifies rows and walls by equality, so it uses a slack
  // scaled to the ring instead of machine epsilon. No vertex moves: the ring's
  // positions stay the shared pool, and the bands' zippers already stitch rows
  // whose chains disagree.
  const double strip_eps = std::max(kStripEps, 1e-6 * std::max(u_max - u_min, v_max - v_min));
  for (const TessellateTrimmedRing& hole : holes) {
    for (const Point2d& point : hole.points) {
      if (point[0] < u_min - bound_tolerance || point[0] > u_max + bound_tolerance ||
          point[1] < v_min - bound_tolerance || point[1] > v_max + bound_tolerance) {
        return false;
      }
    }
  }
  for (const TessellateTrimmedRing* ring : rings) {
    const std::size_t ring_count = ring->points.size();
    for (std::size_t i = 0; i < ring_count; ++i) {
      const Point2d& a = ring->points[i];
      const Point2d& b = ring->points[(i + 1) % ring_count];
      xs.push_back(a[0]);
      ys.push_back(a[1]);
      const bool flat_v = std::fabs(a[1] - b[1]) <= strip_eps;
      const bool flat_u = std::fabs(a[0] - b[0]) <= strip_eps;
      if (!flat_v && !flat_u) return false;
      if (flat_v && !flat_u) {
        horizontals.push_back(Horizontal{a[1], std::min(a[0], b[0]), std::max(a[0], b[0])});
      } else if (flat_u && !flat_v) {
        verticals.push_back(Vertical{a[0], std::min(a[1], b[1]), std::max(a[1], b[1])});
      }
    }
  }
  auto sort_unique = [strip_eps](std::vector<double>& values) {
    std::sort(values.begin(), values.end());
    std::vector<double> unique;
    unique.reserve(values.size());
    for (const double value : values) {
      if (unique.empty() || value - unique.back() > strip_eps) unique.push_back(value);
    }
    values = std::move(unique);
  };
  sort_unique(xs);
  sort_unique(ys);
  std::vector<double> levels;
  levels.reserve(horizontals.size() + extra_levels.size());
  for (const Horizontal& segment : horizontals) levels.push_back(segment.v);
  for (const double level : extra_levels) levels.push_back(level);
  sort_unique(levels);
  if (xs.size() < 2 || levels.size() < 2) return false;

  const auto on_boundary = [&](double v, double u) {
    for (const Horizontal& segment : horizontals) {
      if (std::fabs(segment.v - v) <= strip_eps && u >= segment.u0 - strip_eps &&
          u <= segment.u1 + strip_eps) {
        return true;
      }
    }
    for (const Vertical& segment : verticals) {
      if (std::fabs(segment.u - u) <= strip_eps && v >= segment.v0 - strip_eps &&
          v <= segment.v1 + strip_eps) {
        return true;
      }
    }
    return false;
  };

  const double v_low = levels.front();
  const double v_high = levels.back();
  const auto is_cap = [&](double v) {
    return std::fabs(v - v_low) <= strip_eps || std::fabs(v - v_high) <= strip_eps;
  };

  // Builds the sorted chain of row `v` inside [u0, u1]. Cap rows (the circles the
  // face shares with its cap neighbours) stay sample-only: every vertex of that
  // edge must be one of the neighbour's samples. Interior rows also carry the
  // domain's strip columns so the bands above and below a trim row share vertices.
  const auto build_chain = [&](double v, double u0,
                               double u1) -> std::optional<TessellateStripChain> {
    TessellateStripChain chain;
    chain.v = v;
    for (const TessellateTrimmedRing* ring : rings) {
      for (const Point2d& point : ring->points) {
        const double pu = point[0];
        const double pv = point[1];
        if (std::fabs(pv - v) <= strip_eps && pu >= u0 - strip_eps && pu <= u1 + strip_eps) {
          chain.u.push_back(pu);
        }
      }
    }
    if (!is_cap(v)) {
      for (const double u : xs) {
        if (u > u0 + strip_eps && u < u1 - strip_eps && !on_boundary(v, u)) {
          chain.u.push_back(u);
        }
      }
    }
    std::sort(chain.u.begin(), chain.u.end());
    chain.u.erase(std::unique(chain.u.begin(), chain.u.end(),
                              [strip_eps](double a, double b) { return b - a <= strip_eps; }),
                  chain.u.end());
    if (chain.u.size() < 2) return std::nullopt;
    if (std::fabs(chain.u.front() - u0) > strip_eps || std::fabs(chain.u.back() - u1) > strip_eps) {
      return std::nullopt;
    }
    return chain;
  };

  struct StripPair {
    TessellateStripChain bottom;
    TessellateStripChain top;
    std::vector<std::uint32_t> left_wall;
    std::vector<std::uint32_t> right_wall;
  };
  std::vector<StripPair> plan;
  std::size_t triangle_count = 0;

  // Samples of one trim wall, ordered from the bottom row to the top row. A band
  // wall shared with a planar neighbour may be split differently on each face, so
  // every sample of the wall is a vertex of this face as well.
  const auto wall_samples = [&](double u, double va, double vb) {
    std::vector<std::pair<double, std::uint32_t>> ordered;
    for (const TessellateTrimmedRing* ring : rings) {
      for (std::size_t i = 0; i < ring->points.size(); ++i) {
        const Point2d& point = ring->points[i];
        if (std::fabs(point[0] - u) <= strip_eps && point[1] >= va - strip_eps &&
            point[1] <= vb + strip_eps) {
          ordered.emplace_back(point[1], ring->positions[i]);
        }
      }
    }
    std::sort(ordered.begin(), ordered.end(),
              [](const auto& a, const auto& b) { return a.first < b.first; });
    std::vector<std::uint32_t> samples;
    for (const auto& entry : ordered) {
      if (samples.empty() || samples.back() != entry.second) samples.push_back(entry.second);
    }
    return samples;
  };

  // A band joins two rows and is closed with a zipper instead of a grid: the rows
  // carry their own samples and their chains may disagree. The trim walls keep
  // their own samples too; the emission fans the wall edge of the corner triangle
  // so no wall sample is lost.
  const auto add_zipper = [&](double va, double vb, double u0, double u1) -> bool {
    const std::optional<TessellateStripChain> bottom = build_chain(va, u0, u1);
    const std::optional<TessellateStripChain> top = build_chain(vb, u0, u1);
    if (!bottom.has_value() || !top.has_value()) return false;
    triangle_count += bottom.value().u.size() + top.value().u.size() - 2u;
    std::vector<std::uint32_t> left_wall = wall_samples(u0, va, vb);
    std::vector<std::uint32_t> right_wall = wall_samples(u1, va, vb);
    if (left_wall.size() > 2u) triangle_count += left_wall.size() - 2u;
    if (right_wall.size() > 2u) triangle_count += right_wall.size() - 2u;
    plan.push_back(StripPair{bottom.value(), top.value(), std::move(left_wall),
                             std::move(right_wall)});
    return true;
  };

  for (std::size_t band = 0; band + 1 < levels.size(); ++band) {
    const double va = levels[band];
    const double vb = levels[band + 1];
    const double vm = 0.5 * (va + vb);
    std::size_t run_begin = xs.size();
    for (std::size_t i = 0; i + 1 < xs.size(); ++i) {
      const double um = 0.5 * (xs[i] + xs[i + 1]);
      std::size_t crossings = 0;
      for (const Horizontal& segment : horizontals) {
        if (segment.v < vm && segment.u0 < um && um < segment.u1) ++crossings;
      }
      const bool inside = (crossings % 2u) == 1u;
      if (inside) {
        if (run_begin == xs.size()) run_begin = i;
        continue;
      }
      if (run_begin != xs.size()) {
        const double u0 = xs[run_begin];
        const double u1 = xs[i];
        const bool ok = add_zipper(va, vb, u0, u1);
        if (!ok) return false;
        run_begin = xs.size();
      }
    }
    if (run_begin != xs.size()) {
      const double u0 = xs[run_begin];
      const double u1 = xs.back();
      const bool ok = add_zipper(va, vb, u0, u1);
      if (!ok) return false;
    }
  }
  if (plan.empty()) return false;
  if (triangle_count > kTrimmedMaxTriangles ||
      state.mesh.triangles.size() > kTrimmedMaxTriangles - triangle_count) {
    return Error{Errc::numeric_failure, "tessellate: trimmed face exceeds the triangle limit",
                 id.index(), static_cast<std::uint32_t>(kTrimmedMaxTriangles)};
  }

  std::map<std::pair<double, double>, std::uint32_t> vertices;
  for (const TessellateTrimmedRing* ring : rings) {
    for (std::size_t i = 0; i < ring->points.size(); ++i) {
      vertices.insert_or_assign(std::make_pair(ring->points[i][1], ring->points[i][0]),
                                ring->positions[i]);
    }
  }
  const auto vertex_at = [&](double v, double u) -> Result<std::uint32_t> {
    const auto found = vertices.find(std::make_pair(v, u));
    if (found != vertices.end()) return found->second;
    const Point2d uv{u, v};
    const Point3d point = face_uv_eval(projection, uv);
    const Result<std::uint32_t> index = tessellate_append_point(state, point);
    if (!index.has_value()) return index.error();
    vertices.emplace(std::make_pair(v, u), index.value());
    return index.value();
  };

  triangles.clear();
  triangles.reserve(triangle_count);
  // Replaces the corner triangle of a band whose wall carries more samples than
  // its two corner vertices by a fan over those wall samples: the wall is a shared
  // boundary edge, so every sample of it must be a vertex of this face too.
  const auto fan_wall = [&](std::size_t first,
                            const std::vector<std::uint32_t>& wall) -> Result<void> {
    if (wall.size() <= 2) return {};
    for (std::size_t t = first; t < triangles.size(); ++t) {
      std::array<std::uint32_t, 3>& tri = triangles[t];
      const bool forward =
          (tri[0] == wall.front() && tri[1] == wall.back()) ||
          (tri[1] == wall.front() && tri[2] == wall.back()) ||
          (tri[2] == wall.front() && tri[0] == wall.back());
      const bool backward =
          (tri[0] == wall.back() && tri[1] == wall.front()) ||
          (tri[1] == wall.back() && tri[2] == wall.front()) ||
          (tri[2] == wall.back() && tri[0] == wall.front());
      if (!forward && !backward) continue;
      std::uint32_t corner = tri[0];
      for (int k = 0; k < 3; ++k) {
        if (tri[k] != wall.front() && tri[k] != wall.back()) corner = tri[k];
      }
      tri = forward ? std::array<std::uint32_t, 3>{corner, wall[0], wall[1]}
                    : std::array<std::uint32_t, 3>{corner, wall[1], wall[0]};
      for (std::size_t i = 1; i + 1 < wall.size(); ++i) {
        triangles.push_back(forward ? std::array<std::uint32_t, 3>{corner, wall[i], wall[i + 1]}
                                    : std::array<std::uint32_t, 3>{corner, wall[i + 1], wall[i]});
      }
      return {};
    }
    return Error{Errc::degenerate, "tessellate: trimmed band wall is not closed", id.index(), 0u};
  };
  for (const StripPair& pair : plan) {
    const std::size_t nb = pair.bottom.u.size();
    const std::size_t nt = pair.top.u.size();
    std::vector<std::uint32_t> bottom(nb);
    std::vector<std::uint32_t> top(nt);
    for (std::size_t i = 0; i < nb; ++i) {
      const Result<std::uint32_t> index = vertex_at(pair.bottom.v, pair.bottom.u[i]);
      if (!index.has_value()) return index.error();
      bottom[i] = index.value();
    }
    for (std::size_t i = 0; i < nt; ++i) {
      const Result<std::uint32_t> index = vertex_at(pair.top.v, pair.top.u[i]);
      if (!index.has_value()) return index.error();
      top[i] = index.value();
    }
    const std::size_t first = triangles.size();
    std::size_t i = 0;
    std::size_t j = 0;
    while (i + 1 < nb || j + 1 < nt) {
      if (j + 1 >= nt || (i + 1 < nb && pair.bottom.u[i + 1] <= pair.top.u[j + 1])) {
        triangles.push_back({bottom[i], bottom[i + 1], top[j]});
        ++i;
      } else {
        triangles.push_back({top[j], bottom[i], top[j + 1]});
        ++j;
      }
    }
    const Result<void> left = fan_wall(first, pair.left_wall);
    if (!left.has_value()) return left.error();
    const Result<void> right = fan_wall(first, pair.right_wall);
    if (!right.has_value()) return right.error();
  }
  return true;
}

// Meshes a piece of a periodic outer ring. `extra_levels` carries the hole rows
// that the peer piece uses so both sides of a shared seam/cut wall expose the
// same row vertices even when the hole is assigned to only one piece.
inline Result<bool> tessellate_trimmed_strip_triangles(
    TessellateState& state, const FaceUvProjection& projection, const TessellateTrimmedRing& outer,
    std::span<const TessellateTrimmedRing> holes, FaceId id,
    std::vector<std::array<std::uint32_t, 3>>& triangles) {
  return tessellate_trimmed_strip_triangles_impl(
      state, projection, outer, holes, std::span<const double>{}, id, triangles);
}

// The hole-free entry point keeps the historical four-argument contract: it
// delegates with an empty hole span so its output stays bitwise identical.
inline Result<bool> tessellate_trimmed_strip_triangles(
    TessellateState& state, const FaceUvProjection& projection, const TessellateTrimmedRing& ring,
    FaceId id, std::vector<std::array<std::uint32_t, 3>>& triangles) {
  return tessellate_trimmed_strip_triangles(state, projection, ring,
                                            std::span<const TessellateTrimmedRing>{}, id, triangles);
}

// Inserts samples into a vertical wall of a periodic piece. Both pieces that
// meet along the wall receive the same position indices, so splitting a wall at
// a hole level never opens a crack along the periodic seam or the artificial cut.
inline void tessellate_insert_wall_samples(
    TessellateTrimmedRing& ring, double wall_u,
    const std::vector<std::pair<double, std::uint32_t>>& samples) {
  const double tolerance = 1e-9 * (1.0 + std::fabs(wall_u));
  std::vector<Point2d> points;
  std::vector<std::uint32_t> positions;
  points.reserve(ring.points.size() + samples.size());
  positions.reserve(ring.positions.size() + samples.size());
  const std::size_t count = ring.points.size();
  for (std::size_t i = 0; i < count; ++i) {
    const Point2d& a = ring.points[i];
    const Point2d& b = ring.points[(i + 1) % count];
    points.push_back(a);
    positions.push_back(ring.positions[i]);
    if (std::fabs(a[0] - wall_u) > tolerance || std::fabs(b[0] - wall_u) > tolerance) continue;
    if (std::fabs(a[1] - b[1]) <= kStripEps) continue;
    if (b[1] > a[1]) {
      for (const auto& [v, position] : samples) {
        if ((v - a[1]) * (v - b[1]) >= 0.0) continue;
        points.push_back(Point2d{wall_u, v});
        positions.push_back(position);
      }
    } else {
      for (auto it = samples.rbegin(); it != samples.rend(); ++it) {
        const double v = it->first;
        if ((v - a[1]) * (v - b[1]) >= 0.0) continue;
        points.push_back(Point2d{wall_u, v});
        positions.push_back(it->second);
      }
    }
  }
  ring.points = std::move(points);
  ring.positions = std::move(positions);
}

// The trimmed refinement measures the chord error as the distance from the
// chord midpoint to the surface point above its parameter midpoint. On a cone
// that parameter point can sit far from the chord even when the chord hugs the
// surface: the two rims of a frustum are sampled independently, so a chord may
// join vertices with very different parameter rows. The distance to the surface
// itself is the only reliable sag there. Only a cone takes this path; every
// other surface keeps the parameter metric bitwise, and a failed projection
// falls back to it as well.
// The projection keeps the point's azimuth and axial height, so the value is an
// upper bound on the true nearest-surface distance; that is conservative for
// both the split decision and the final check.
inline std::optional<double> tessellate_cone_radial_sag_square(
    const FaceUvProjection& projection, const Point3d& point, double hint_u) {
  if (projection.surface == nullptr) return std::nullopt;
  if (!std::holds_alternative<Cone3>(*projection.surface)) return std::nullopt;
  const Result<Point2d> uv = face_uv_project(projection, point, hint_u, false);
  if (!uv.has_value()) return std::nullopt;
  const Point3d nearest = face_uv_eval(projection, uv.value());
  const double dx = point[0] - nearest[0];
  const double dy = point[1] - nearest[1];
  const double dz = point[2] - nearest[2];
  return dx * dx + dy * dy + dz * dz;
}

// Splits interior edges of a trimmed-face triangulation that are longer than the
// chord bound implied by `deflection`. Boundary edges (pairs of ring samples) are
// never split: they carry the vertices a neighbouring face sampled and must weld
// bit-identically. The refinement only adds interior vertices, so the mesh stays
// watertight while every triangle follows the surface closely.
inline Result<void> tessellate_refine_trimmed_edges(
    TessellateState& state, const FaceUvProjection& projection,
    std::vector<std::array<std::uint32_t, 3>>& triangles,
    std::vector<std::uint64_t> constrained, double deflection, FaceId id) {
  // An edge is refined only when the surface point above its chord midpoint is
  // farther than this from the chord: that is the exact deviation bound the
  // trimmed mesh promises, so refining to a length bound would over-split the
  // thin fan triangles that the boundary expansion creates.
  const double sag_limit = 0.9 * deflection;
  if (!(sag_limit > 0.0) || triangles.empty()) return {};
  std::sort(constrained.begin(), constrained.end());
  // A split point that lands on a vertex already in the mesh is a chart
  // T-junction, not a new sample: the fan around a collapsed row is sampled at
  // one spacing while its chords can span two, so the projected midpoint of a
  // chord is the sample in between. Appending it duplicates that vertex
  // (measured 2026-12-10: 56164 copies 7e-13 apart) and the copy then forms the
  // same chord again, so the loop spends its whole budget re-inserting the same
  // point. The edge is instead left unsplit: the vertex it wants is already a
  // vertex of the surface, and the chord's own sag is bounded by it.
  double entry_extent = 0.0;
  for (const Point3d& point : state.mesh.positions) {
    for (int k = 0; k < 3; ++k) {
      entry_extent = std::max(entry_extent, std::abs(point[k] - state.mesh.positions[0][k]));
    }
  }
  const double vertex_tolerance = 1e-9 * entry_extent;
  const double vertex_cell = std::max(2.0 * vertex_tolerance, 1e-12);
  const auto cell_key = [&](const Point3d& point) -> std::uint64_t {
    const auto index = [&](double value) -> std::int64_t {
      return static_cast<std::int64_t>(std::floor(value / vertex_cell));
    };
    const std::int64_t ix = index(point[0]);
    const std::int64_t iy = index(point[1]);
    const std::int64_t iz = index(point[2]);
    return (static_cast<std::uint64_t>(ix) * 73856093u) ^
           (static_cast<std::uint64_t>(iy) * 19349663u) ^
           (static_cast<std::uint64_t>(iz) * 83492791u);
  };
  std::map<std::uint64_t, std::vector<std::uint32_t>> vertex_grid;
  for (std::size_t i = 0; i < state.mesh.positions.size(); ++i) {
    vertex_grid[cell_key(state.mesh.positions[i])].push_back(static_cast<std::uint32_t>(i));
  }
  const auto existing_vertex = [&](const Point3d& point) -> std::optional<std::uint32_t> {
    const auto index = [&](double value) -> std::int64_t {
      return static_cast<std::int64_t>(std::floor(value / vertex_cell));
    };
    const std::int64_t ix = index(point[0]);
    const std::int64_t iy = index(point[1]);
    const std::int64_t iz = index(point[2]);
    const double square = vertex_tolerance * vertex_tolerance;
    for (std::int64_t dx = -1; dx <= 1; ++dx) {
      for (std::int64_t dy = -1; dy <= 1; ++dy) {
        for (std::int64_t dz = -1; dz <= 1; ++dz) {
          const std::uint64_t key = (static_cast<std::uint64_t>(ix + dx) * 73856093u) ^
                                    (static_cast<std::uint64_t>(iy + dy) * 19349663u) ^
                                    (static_cast<std::uint64_t>(iz + dz) * 83492791u);
          const auto it = vertex_grid.find(key);
          if (it == vertex_grid.end()) continue;
          for (const std::uint32_t candidate : it->second) {
            const Point3d& other = state.mesh.positions[candidate];
            const double ex = point[0] - other[0];
            const double ey = point[1] - other[1];
            const double ez = point[2] - other[2];
            if (ex * ex + ey * ey + ez * ez <= square) return candidate;
          }
        }
      }
    }
    return std::nullopt;
  };
  std::unordered_set<std::uint64_t> settled;
  const auto key = [](std::uint32_t a, std::uint32_t b) -> std::uint64_t {
    if (a > b) std::swap(a, b);
    return (static_cast<std::uint64_t>(a) << 32) | static_cast<std::uint64_t>(b);
  };
  const auto edge_length = [&](std::uint32_t a, std::uint32_t b) {
    const Point3d& pa = state.mesh.positions[a];
    const Point3d& pb = state.mesh.positions[b];
    double square = 0.0;
    for (int k = 0; k < 3; ++k) {
      const double d = pa[k] - pb[k];
      square += d * d;
    }
    return std::sqrt(square);
  };
  const auto is_boundary = [&](std::uint64_t edge) {
    return std::binary_search(constrained.begin(), constrained.end(), edge);
  };
  std::vector<bool> alive(triangles.size(), true);
  std::map<std::uint64_t, std::vector<std::uint32_t>> adjacency;
  for (std::size_t i = 0; i < triangles.size(); ++i) {
    for (int k = 0; k < 3; ++k) {
      adjacency[key(triangles[i][k], triangles[i][(k + 1) % 3])].push_back(
          static_cast<std::uint32_t>(i));
    }
  }
  std::size_t splits = 0;
  // Refinement is bounded so a chordal triangulation cannot grow without
  // limit. Hitting the budget is a failure, not a silent stop: the caller must
  // not accept a mesh whose chord error was never resolved.
  const std::size_t split_budget = 8 * triangles.size() + 64;
  // The widest deviation is refined first. A last-in-first-out walk spends the
  // budget inside the region it entered last: measured 2026-12-13 on the cone
  // intersection at 1e-3, 89408 splits left 770000 edges queued and 6909
  // triangles carrying chords of 0.1 to 1.3, so the face was refused. Ordering
  // by chord length attacks the worst chord first, so the bound is reached with
  // the fewest splits and no region is starved; the same page then needs 14482
  // triangles instead of the 368800 it had grown to.
  const auto queued_chord = [&](std::uint64_t edge) {
    return std::make_pair(
        edge_length(static_cast<std::uint32_t>(edge >> 32),
                    static_cast<std::uint32_t>(edge & 0xffffffffu)),
        edge);
  };
  std::priority_queue<std::pair<double, std::uint64_t>> queue;
  for (const auto& entry : adjacency) {
    if (is_boundary(entry.first)) continue;
    queue.push(queued_chord(entry.first));
  }
  while (!queue.empty()) {
    if (splits >= split_budget) {
      return Error{Errc::numeric_failure,
                   "tessellate: trimmed face refinement budget is exhausted", id.index(), 0u};
    }
    const std::uint64_t edge = queue.top().second;
    queue.pop();
    const auto found = adjacency.find(edge);
    if (found == adjacency.end()) continue;
    if (is_boundary(edge)) continue;
    if (settled.find(edge) != settled.end()) continue;
    const std::uint32_t a = static_cast<std::uint32_t>(edge >> 32);
    const std::uint32_t b = static_cast<std::uint32_t>(edge & 0xffffffffu);
    // The split point is the chord midpoint projected onto the surface. The
    // midpoint parameter is estimated from the two endpoint parameters so a
    // periodic seam cannot send the projection to the far side of the face;
    // the estimate is clamped to the segment's parameter box.
    const Point3d& pa = state.mesh.positions[a];
    const Point3d& pb = state.mesh.positions[b];
    const Result<Point2d> first = face_uv_project(projection, pa, 0.0, false);
    if (!first.has_value()) {
      return Error{Errc::numeric_failure,
                   "tessellate: trimmed face projection failed during refinement", id.index(),
                   0u};
    }
    const Point2d ua = first.value();
    const Result<Point2d> second = face_uv_project(projection, pb, ua[0], true);
    if (!second.has_value()) {
      return Error{Errc::numeric_failure,
                   "tessellate: trimmed face projection failed during refinement", id.index(),
                   0u};
    }
    Point2d ub = second.value();
    if (projection.periodic_u()) ub[0] = face_uv_unwrap(ub[0], ua[0]);
    if (projection.periodic_v()) ub[1] = face_uv_unwrap(ub[1], ua[1]);
    Point2d middle_uv{0.5 * (ua[0] + ub[0]), 0.5 * (ua[1] + ub[1])};
    middle_uv[0] = std::min(std::max(middle_uv[0], std::min(ua[0], ub[0])),
                            std::max(ua[0], ub[0]));
    middle_uv[1] = std::min(std::max(middle_uv[1], std::min(ua[1], ub[1])),
                            std::max(ua[1], ub[1]));
    const Point3d chord_middle{0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1]),
                               0.5 * (pa[2] + pb[2])};
    const Point3d surface_middle = face_uv_eval(projection, middle_uv);
    if (existing_vertex(surface_middle).has_value()) {
      // The chord midpoint is already a vertex of the mesh: the chord is the
      // base of a chart cap whose apex is that vertex. Splitting would insert a
      // duplicate of it, so the edge is retired instead.
      settled.insert(edge);
      continue;
    }
    double sag_square = 0.0;
    for (int k = 0; k < 3; ++k) {
      const double d = chord_middle[k] - surface_middle[k];
      sag_square += d * d;
    }
    // The parameter midpoint of a cone chord is not its nearest surface point;
    // measure the geometric distance instead so a frustum whose rims were
    // sampled at different counts still refines to the requested deflection.
    if (const std::optional<double> geometric =
            tessellate_cone_radial_sag_square(projection, chord_middle, middle_uv[0])) {
      sag_square = *geometric;
    }
    if (sag_square <= sag_limit * sag_limit) continue;
    const Result<std::uint32_t> appended = tessellate_append_point(state, surface_middle);
    if (!appended.has_value()) return appended.error();
    const std::uint32_t mid = appended.value();
    vertex_grid[cell_key(state.mesh.positions[mid])].push_back(mid);
    if (!(edge_length(a, mid) < 0.999 * edge_length(a, b)) ||
        !(edge_length(mid, b) < 0.999 * edge_length(a, b))) {
      continue;
    }
    ++splits;
    const std::vector<std::uint32_t> adjacent = found->second;
    adjacency.erase(found);
    for (const std::uint32_t t : adjacent) {
      if (!alive[t]) continue;
      alive[t] = false;
      const std::array<std::uint32_t, 3> triangle = triangles[t];
      std::uint32_t c = triangle[0];
      for (int k = 0; k < 3; ++k) {
        if (triangle[k] != a && triangle[k] != b) c = triangle[k];
      }
      for (int k = 0; k < 3; ++k) {
        const std::uint64_t other = key(triangle[k], triangle[(k + 1) % 3]);
        if (other == edge) continue;
        const auto it = adjacency.find(other);
        if (it == adjacency.end()) continue;
        std::vector<std::uint32_t>& list = it->second;
        list.erase(std::remove(list.begin(), list.end(), t), list.end());
        if (list.empty()) adjacency.erase(it);
      }
      // Keep the winding: the split edge is traversed a->b or b->a in the triangle.
      bool forward = false;
      for (int k = 0; k < 3; ++k) {
        if (triangle[k] == a && triangle[(k + 1) % 3] == b) forward = true;
      }
      const std::array<std::array<std::uint32_t, 3>, 2> added =
          forward ? std::array<std::array<std::uint32_t, 3>, 2>{{{a, mid, c}, {mid, b, c}}}
                  : std::array<std::array<std::uint32_t, 3>, 2>{{{b, mid, c}, {mid, a, c}}};
      for (const std::array<std::uint32_t, 3>& piece : added) {
        const std::uint32_t index = static_cast<std::uint32_t>(triangles.size());
        triangles.push_back(piece);
        alive.push_back(true);
        for (int k = 0; k < 3; ++k) {
          const std::uint64_t other = key(piece[k], piece[(k + 1) % 3]);
          adjacency[other].push_back(index);
          if (!is_boundary(other)) queue.push(queued_chord(other));
        }
      }
      if (triangles.size() > kTrimmedMaxTriangles) {
        return Error{Errc::numeric_failure, "tessellate: trimmed face exceeds the triangle limit",
                     id.index(), static_cast<std::uint32_t>(kTrimmedMaxTriangles)};
      }
    }
  }
  std::vector<std::array<std::uint32_t, 3>> compact;
  compact.reserve(triangles.size());
  for (std::size_t i = 0; i < triangles.size(); ++i) {
    if (alive[i]) compact.push_back(triangles[i]);
  }
  triangles = std::move(compact);
  return {};
}

// Two uv samples this close are the same point of the chart.
inline constexpr double kTrimmedSampleEps = 1e-12;

// Inserts the chart window's far corner where a ring runs into a collapsed row.
//
// A cone apex or a sphere pole maps a whole boundary row onto one 3D vertex, so
// projecting that vertex yields no azimuth of its own: it lands on the seam and
// the window's other corner, a full period away, never appears. The two corners
// are the azimuths of the run that arrives and the run that leaves, which is the
// same expansion the mass path applies when it builds its own rings.
inline void tessellate_expand_collapsed_ring(TessellateTrimmedRing& ring,
                                             const FaceUvProjection& projection) {
  const std::size_t count = ring.points.size();
  if (count < 3u) return;
  std::vector<Point2d> points;
  std::vector<std::uint32_t> positions;
  points.reserve(count + 4u);
  positions.reserve(count + 4u);
  for (std::size_t i = 0; i < count; ++i) {
    const Point2d& previous = ring.points[(i + count - 1u) % count];
    const Point2d& point = ring.points[i];
    const Point2d& next = ring.points[(i + 1u) % count];
    if (!trimmed_collapsed_v(projection, point[1])) {
      points.push_back(point);
      positions.push_back(ring.positions[i]);
      continue;
    }
    if (std::abs(previous[1] - point[1]) > kTrimmedSampleEps) {
      points.push_back(Point2d{previous[0], point[1]});
      positions.push_back(ring.positions[i]);
    }
    points.push_back(point);
    positions.push_back(ring.positions[i]);
    if (std::abs(next[1] - point[1]) > kTrimmedSampleEps &&
        std::abs(next[0] - point[0]) > kTrimmedSampleEps) {
      points.push_back(Point2d{next[0], point[1]});
      positions.push_back(ring.positions[i]);
    }
  }
  ring.points = std::move(points);
  ring.positions = std::move(positions);
}

// Samples every loop of a trimmed face into the face's chart, one ring per loop.
// The ring points are the loop's uv samples in boundary order, unwrapped across
// the seam when the chart is periodic, and `positions` carries the shared 3D pool
// index of every sample, so the mesh can be mapped back to that pool without
// re-sampling. A sample is kept even when it repeats the previous position: on a
// collapsed row two samples of one vertex are one point in space but two corners
// of the chart window, and dropping the far corner would close the window onto
// itself.
inline Result<void> tessellate_trimmed_rings(TessellateState& state, const Brep& brep, FaceId id,
                                            const FaceUvProjection& projection, double deflection,
                                            std::vector<TessellateTrimmedRing>& rings) {
  const Face& face = brep.face(id);
  const std::size_t loop_limit = brep.loops().size();
  const std::size_t coedge_limit = brep.coedges().size();
  LoopId loop_id = face.first_loop;
  std::size_t loop_count = 0;
  while (!loop_id.is_null()) {
    if (loop_count++ > loop_limit) {
      return Error{Errc::invalid_topology, "tessellate: loop chain is cyclic", id.index(), 0u};
    }
    const Loop& loop = brep.loop(loop_id);
    TessellateTrimmedRing ring;
    ring.outer = loop.outer;
    double previous_u = 0.0;
    bool has_previous_u = false;
    // A loop that wraps the chart's seam uses one edge twice, once in each
    // direction: the window opens between the two traversals, and the row where
    // they meet is collapsed to a single point in space, so the chart width of
    // that row comes from the loop's structure, not from a projection.
    bool wraps_seam = false;
    {
      std::vector<std::uint32_t> edges;
      CoedgeId probe = loop.start;
      std::size_t probe_count = 0;
      while (!probe.is_null() && probe_count++ <= coedge_limit) {
        const Coedge& walk = brep.coedge(probe);
        bool repeated = false;
        for (const std::uint32_t seen : edges) {
          if (seen == walk.edge.index()) {
            repeated = true;
            break;
          }
        }
        if (repeated) {
          wraps_seam = true;
          break;
        }
        edges.push_back(walk.edge.index());
        const CoedgeId next = walk.next;
        if (next.is_null() || next == loop.start) break;
        probe = next;
      }
    }
    bool window_opened = false;
    CoedgeId previous_coedge{};
    CoedgeId coedge_id = loop.start;
    std::size_t coedge_count = 0;
    if (coedge_id.is_null()) {
      return Error{Errc::degenerate, "tessellate: loop has no coedges", id.index(), 0u};
    }
    do {
      if (coedge_count++ > coedge_limit) {
        return Error{Errc::invalid_topology, "tessellate: coedge cycle is cyclic", id.index(), 0u};
      }
      const Coedge& coedge = brep.coedge(coedge_id);
      // A loop that wraps the chart's seam traverses one edge in both directions,
      // and the window opens between the two traversals. The row where they meet
      // collapses to a single 3D point, so the far corner a whole period away
      // cannot be projected: it is inserted here, and every sample that follows
      // unwraps against it.
      const bool seam_return =
          !previous_coedge.is_null() && brep.coedge(previous_coedge).edge == coedge.edge &&
          brep.coedge(previous_coedge).reversed != coedge.reversed;
      if (wraps_seam && !window_opened && seam_return && !ring.points.empty() &&
          trimmed_collapsed_v(projection, ring.points.back()[1])) {
        // The traversal that just arrived holds one seam copy of the collapsed row;
        // the one that starts here holds the other, and the two are one period
        // apart. Which side the window opens on is the side away from the ring's
        // first point: unwrapping toward the copy behind would fold the window onto
        // the seam.
        const double apex_u = ring.points.back()[0];
        const double away = std::abs(apex_u - ring.points.front()[0]) > kPi ? -1.0 : 1.0;
        previous_u = apex_u + away * 2.0 * kPi;
        has_previous_u = true;
        window_opened = true;
      }
      const Result<std::span<const std::uint32_t>> samples =
          tessellate_edge_positions(state, brep, coedge.edge, deflection);
      if (!samples.has_value()) return samples.error();
      const std::span<const std::uint32_t> order = samples.value();
      for (std::size_t k = 0; k < order.size(); ++k) {
        const std::uint32_t index = coedge.reversed ? order[order.size() - 1 - k] : order[k];
        const Result<Point2d> raw_uv =
            face_uv_project(projection, state.mesh.positions[index], 0.0, false);
        if (!raw_uv.has_value()) return raw_uv.error();
        Point2d value = raw_uv.value();
        if (projection.periodic_u() && has_previous_u) {
          value[0] = face_uv_unwrap(value[0], previous_u);
        }
        // A collapsed row holds two seam copies of one 3D point, and the chart puts
        // them on opposite sides: the repeated position is a real corner of the
        // window, not a redundant sample. Only a sample that repeats the position
        // AND the uv point is dropped.
if (!ring.positions.empty() && ring.positions.back() == index &&
            std::abs(value[0] - ring.points.back()[0]) <= kTrimmedSampleEps &&
            std::abs(value[1] - ring.points.back()[1]) <= kTrimmedSampleEps) {
          continue;
        }
        previous_u = value[0];
        has_previous_u = true;
        ring.points.push_back(value);
        ring.positions.push_back(index);
      }
      previous_coedge = coedge_id;
      coedge_id = coedge.next;
    } while (!coedge_id.is_null() && coedge_id != loop.start);
    if (coedge_id.is_null()) {
      return Error{Errc::invalid_topology, "tessellate: loop is not closed", id.index(), 0u};
    }
    if (!ring.points.empty() && ring.positions.front() == ring.positions.back() &&
        std::abs(ring.points.front()[0] - ring.points.back()[0]) <= kTrimmedSampleEps &&
        std::abs(ring.points.front()[1] - ring.points.back()[1]) <= kTrimmedSampleEps) {
      ring.points.pop_back();
      ring.positions.pop_back();
    }
    if (ring.points.size() < 3) {
      return Error{Errc::degenerate, "tessellate: trimmed loop has fewer than three samples",
                   id.index(), 0u};
    }
    if (projection.periodic_u() && !window_opened) tessellate_expand_collapsed_ring(ring, projection);
    const int winding = ring_orientation2(ring.points);
    if (winding == 0) {
      return Error{Errc::degenerate, "tessellate: trimmed loop has no area", id.index(), 0u};
    }
    if ((winding > 0) != ring.outer) {
      std::reverse(ring.points.begin(), ring.points.end());
      std::reverse(ring.positions.begin(), ring.positions.end());
    }
    rings.push_back(std::move(ring));
    loop_id = loop.next;
  }
  return {};
}

// Triangulates a trimmed analytic face from its boundary samples. Every loop of
// the face is projected through `projection`, unwrapped along the ring so the
// seam stays connected, normalised to outer CCW / holes CW, and handed to
// `triangulate_trimmed_domain`. The uv triangle vertices map back to the shared
// position pool, so a trim curve welds to the adjacent faces.
inline Result<void> tessellate_trimmed_face(TessellateState& state, const Brep& brep, FaceId id,
                                            const FaceUvProjection& projection,
                                            double deflection) {
  const Face& face = brep.face(id);
  if (face.first_loop.is_null()) {
    return Error{Errc::degenerate, "tessellate: face has no loop", id.index(), 0u};
  }

  std::vector<TessellateTrimmedRing> rings;
  const Result<void> sampled =
      tessellate_trimmed_rings(state, brep, id, projection, deflection, rings);
  if (!sampled.has_value()) return sampled.error();

  std::size_t outer_count = 0;
  for (const TessellateTrimmedRing& ring : rings) {
    if (ring.outer) ++outer_count;
  }
  if (outer_count != 1) {
    return Error{Errc::invalid_topology, "tessellate: trimmed face needs one outer loop",
                 id.index(), static_cast<std::uint32_t>(outer_count)};
  }

  std::vector<TessellateTrimmedRing> outer;
  std::vector<TessellateTrimmedRing> holes;
  for (TessellateTrimmedRing& ring : rings) {
    if (ring.outer) {
      outer.push_back(std::move(ring));
    } else {
      holes.push_back(std::move(ring));
    }
  }

  // A trimmed curved face is covered exactly by the boundary-aligned strips when
  // every ring is rectilinear. A slanted trim or a non-rectilinear hole cannot be
  // covered that way, and meshing it as chords would silently break the deflection
  // bound, so such a face takes the constrained-Delaunay path below: its boundary
  // samples are the mesher's constraints (never split, so the wireframe stays
  // bit-identical to the neighbouring faces) and only the interior is refined.
  // `strips` decides between the two paths. The original outer ring is only kept
  // when canonicalisation rewrote it, because a hole can still disqualify the
  // strip path afterwards.
  bool strips = tessellate_ring_rectilinear(outer.front().points);
  std::optional<TessellateTrimmedRing> original_outer;
  if (!strips) {
    // Canonicalising rewrites edges that are already within the snap tolerance of
    // rectilinear, so it is tried on a copy: a ring it cannot canonicalise must
    // reach the mesher untouched.
    TessellateTrimmedRing candidate = outer.front();
    if (tessellate_canonicalise_ring_runs(candidate.points)) {
      original_outer = std::move(outer.front());
      outer.front() = std::move(candidate);
      strips = true;
    }
  }
  if (strips) {
    for (const TessellateTrimmedRing& hole : holes) {
      if (tessellate_ring_rectilinear(hole.points)) continue;
      strips = false;
      break;
    }
    if (!strips && original_outer.has_value()) {
      // A hole disqualifies the strip path, so the canonicalised outer ring must
      // not reach the mesher: its samples are the wireframe the neighbouring
      // faces see, and the mesher needs them all.
      outer.front() = std::move(*original_outer);
    }
  }
  if (strips) {
    tessellate_snap_rectilinear_ring(outer.front().points);
    tessellate_quantise_ring_coordinates(outer.front().points);
    for (TessellateTrimmedRing& hole : holes) {
      tessellate_snap_rectilinear_ring(hole.points);
      tessellate_quantise_ring_coordinates(hole.points);
    }
  }

  // A cheap upper bound on the triangles the generic path can emit is checked
  // before that path allocates its triangulation: a simple polygon of n vertices
  // produces at most n - 2 triangles, and the fan expansion never adds more
  // triangles than the ring has samples.
  std::size_t triangle_bound = 2u * (outer.size() + holes.size());
  for (const TessellateTrimmedRing& ring : outer) triangle_bound += ring.points.size();
  for (const TessellateTrimmedRing& ring : holes) triangle_bound += ring.points.size();
  if (triangle_bound > kTrimmedMaxTriangles ||
      state.mesh.triangles.size() > kTrimmedMaxTriangles - triangle_bound) {
    return Error{Errc::numeric_failure,
                 "tessellate: trimmed face exceeds the triangle limit", id.index(),
                 static_cast<std::uint32_t>(kTrimmedMaxTriangles)};
  }

  std::vector<std::array<std::uint32_t, 3>> triangles;
  bool stripped = false;
  std::optional<std::array<TessellateTrimmedRing, 2>> pieces;
  std::array<std::vector<TessellateTrimmedRing>, 2> assigned_holes;
  if (!holes.empty()) {
    if (projection.periodic_u()) pieces = tessellate_split_periodic_ring(outer.front());
    if (pieces.has_value()) {
      struct PieceBounds {
        double u0 = 0.0;
        double u1 = 0.0;
        double v0 = 0.0;
        double v1 = 0.0;
      };
      std::array<PieceBounds, 2> bounds;
      for (std::size_t piece = 0; piece < 2; ++piece) {
        bounds[piece].u0 = std::numeric_limits<double>::infinity();
        bounds[piece].u1 = -std::numeric_limits<double>::infinity();
        bounds[piece].v0 = std::numeric_limits<double>::infinity();
        bounds[piece].v1 = -std::numeric_limits<double>::infinity();
        for (const Point2d& point : pieces.value()[piece].points) {
          bounds[piece].u0 = std::min(bounds[piece].u0, point[0]);
          bounds[piece].u1 = std::max(bounds[piece].u1, point[0]);
          bounds[piece].v0 = std::min(bounds[piece].v0, point[1]);
          bounds[piece].v1 = std::max(bounds[piece].v1, point[1]);
        }
      }
      double u_min = std::numeric_limits<double>::infinity();
      double u_max = -std::numeric_limits<double>::infinity();
      double v_min = std::numeric_limits<double>::infinity();
      double v_max = -std::numeric_limits<double>::infinity();
      for (const Point2d& point : outer.front().points) {
        u_min = std::min(u_min, point[0]);
        u_max = std::max(u_max, point[0]);
        v_min = std::min(v_min, point[1]);
        v_max = std::max(v_max, point[1]);
      }
      const double target = u_min + 0.5 * (u_max - u_min);
      const double tolerance =
          1e-9 * (1.0 + std::max({std::fabs(u_min), std::fabs(u_max), std::fabs(v_min),
                                  std::fabs(v_max)}));
      // The split cuts the ring at the bottom/top samples nearest the midpoint;
      // that sample column, not the midpoint itself, is the artificial cut wall.
      const double cut_wall =
          std::fabs(bounds[0].u0 - target) <= std::fabs(bounds[0].u1 - target) ? bounds[0].u0
                                                                             : bounds[0].u1;
      const auto assign = [&](const TessellateTrimmedRing& hole) -> int {
        int which = -1;
        for (const Point2d& point : hole.points) {
          if (std::fabs(point[0] - cut_wall) <= tolerance) return -2;
        }
        for (int piece = 0; piece < 2; ++piece) {
          const PieceBounds& box = bounds[static_cast<std::size_t>(piece)];
          bool inside = true;
          for (const Point2d& point : hole.points) {
            if (point[0] <= box.u0 + tolerance || point[0] >= box.u1 - tolerance ||
                point[1] <= box.v0 + tolerance || point[1] >= box.v1 - tolerance) {
              inside = false;
              break;
            }
          }
          if (!inside) continue;
          if (which >= 0) return -2;
          which = piece;
        }
        return which;
      };
      for (const TessellateTrimmedRing& hole : holes) {
        const int which = assign(hole);
        if (which < 0) {
          return Error{Errc::unsupported,
                       "tessellate: trimmed curved face hole crosses the periodic cut", id.index(),
                       0u};
        }
        assigned_holes[static_cast<std::size_t>(which)].push_back(hole);
      }

      if (strips) {
        // A hole row forces the strip bands to cross the piece's seam and cut walls.
        // Both pieces that meet on a wall must use the same split vertices, so the
        // row samples are created once and inserted into every piece wall.
        std::vector<double> levels;
        for (const TessellateTrimmedRing& hole : holes) {
          const std::size_t hole_count = hole.points.size();
          for (std::size_t i = 0; i < hole_count; ++i) {
            const Point2d& a = hole.points[i];
            const Point2d& b = hole.points[(i + 1) % hole_count];
            if (std::fabs(a[1] - b[1]) <= kStripEps && std::fabs(a[0] - b[0]) > kStripEps) {
              levels.push_back(a[1]);
            }
          }
        }
        std::sort(levels.begin(), levels.end());
        levels.erase(std::unique(levels.begin(), levels.end(),
                                 [](double a, double b) { return b - a <= kStripEps; }),
                     levels.end());
        std::vector<std::pair<double, std::uint32_t>> seam_samples;
        std::vector<std::pair<double, std::uint32_t>> cut_samples;
        for (const double level : levels) {
          if (level <= v_min + tolerance || level >= v_max - tolerance) continue;
          const Result<std::uint32_t> seam =
              tessellate_append_point(state, face_uv_eval(projection, Point2d{u_min, level}));
          if (!seam.has_value()) return seam.error();
          seam_samples.emplace_back(level, seam.value());
          const Result<std::uint32_t> cut_index =
              tessellate_append_point(state, face_uv_eval(projection, Point2d{cut_wall, level}));
          if (!cut_index.has_value()) return cut_index.error();
          cut_samples.emplace_back(level, cut_index.value());
        }
        for (std::size_t piece = 0; piece < 2; ++piece) {
          TessellateTrimmedRing& ring = pieces.value()[piece];
          const PieceBounds& box = bounds[piece];
          const double seam_u = std::fabs(box.u0 - cut_wall) <= tolerance ? box.u1 : box.u0;
          const double cut_u = std::fabs(box.u0 - cut_wall) <= tolerance ? box.u0 : box.u1;
          tessellate_insert_wall_samples(ring, seam_u, seam_samples);
          tessellate_insert_wall_samples(ring, cut_u, cut_samples);
        }

        bool ok = true;
        for (std::size_t piece = 0; piece < 2; ++piece) {
          std::vector<std::array<std::uint32_t, 3>> part;
          const Result<bool> strip = tessellate_trimmed_strip_triangles_impl(
              state, projection, pieces.value()[piece], assigned_holes[piece], levels, id, part);
          if (!strip.has_value()) return strip.error();
          if (!strip.value()) {
            ok = false;
            break;
          }
          triangles.insert(triangles.end(), part.begin(), part.end());
        }
        stripped = ok;
        if (!stripped) triangles.clear();
      }
    } else if (strips) {
      const Result<bool> strip = tessellate_trimmed_strip_triangles(
          state, projection, outer.front(), holes, id, triangles);
      if (!strip.has_value()) return strip.error();
      stripped = strip.value();
      if (!stripped) triangles.clear();
    }
  } else if (strips) {
    const Result<bool> strip = tessellate_trimmed_strip_triangles(
        state, projection, outer.front(), id, triangles);
    if (!strip.has_value()) return strip.error();
    stripped = strip.value();
  }
  // The mesher's interior edge target. A boundary-only mesh has interior edges
  // that span the whole patch, so refinement has to subdivide the chart from
  // scratch and its bounded split budget is spent long before the sag drops under
  // the deflection; seeding the mesh at the chord the deflection allows leaves it
  // only a few edges to fix. The floor keeps a very small deflection from asking
  // for a hundred thousand samples nobody needs, the ceiling leaves a coarse
  // deflection to the ear clipper.
  // A planar face needs no interior points to follow its surface: its boundary
  // samples lie on the plane, so the ear clipper's boundary-only mesh is both
  // exact and much cheaper than seeding the constrained mesher. Dense planar
  // rings (a NURBS rim chorded at a tight tolerance) are the normal case, not
  // the exception.
  const double mesher_edge =
      projection.is_plane() ? -1.0 : std::clamp(std::sqrt(8.0 * deflection), 1e-2, 0.5);
  if (!stripped) {
    triangles.clear();
    if (!pieces.has_value() && projection.periodic_u()) {
      pieces = tessellate_split_periodic_ring(outer.front());
    }
    if (pieces.has_value()) {
      bool split = true;
      for (std::size_t piece = 0; piece < 2; ++piece) {
        std::vector<TessellateTrimmedRing> polygon;
        polygon.push_back(pieces.value()[piece]);
        for (const TessellateTrimmedRing& hole : assigned_holes[piece]) polygon.push_back(hole);
        const Result<std::vector<std::array<std::uint32_t, 3>>> part =
            tessellate_trimmed_polygon_triangles(std::move(polygon), state, projection, id, mesher_edge);
        if (!part.has_value()) {
          // A ring that already carries both seam copies of the collapsed row spans
          // the whole chart window and is simple; the cut that keeps the two halves
          // on one side of the weld grazes the trim curve there, so the ring is
          // triangulated in one piece, the way the mass path triangulates it.
          split = false;
          break;
        }
        triangles.insert(triangles.end(), part.value().begin(), part.value().end());
      }
      if (!split) {
        triangles.clear();
        std::vector<TessellateTrimmedRing> polygon;
        polygon.push_back(outer.front());
        for (const TessellateTrimmedRing& hole : holes) polygon.push_back(hole);
        const Result<std::vector<std::array<std::uint32_t, 3>>> whole =
            tessellate_trimmed_polygon_triangles(std::move(polygon), state, projection, id, mesher_edge);
        if (!whole.has_value()) return whole.error();
        triangles = std::move(whole.value());
      }
    } else {
      std::vector<TessellateTrimmedRing> polygon;
      // A copy, not a move: the constrained-edge list below is built from `outer`,
      // and a moved-from ring would leave every boundary edge refinable.
      polygon.push_back(outer.front());
      for (const TessellateTrimmedRing& hole : holes) polygon.push_back(hole);
      const Result<std::vector<std::array<std::uint32_t, 3>>> part =
          tessellate_trimmed_polygon_triangles(std::move(polygon), state, projection, id, mesher_edge);
      if (!part.has_value()) return part.error();
      triangles = std::move(part.value());
    }
  }
  // The sample vertices are fixed by the neighbouring faces; only interior edges
  // of the triangulation may be split, so the trimmed mesh follows the surface
  // without ever splitting a shared boundary edge.
  std::vector<std::uint64_t> constrained;
  const auto add_ring_uvs = [&](const TessellateTrimmedRing& ring) {
    const std::size_t ring_size = ring.positions.size();
    constrained.reserve(constrained.size() + ring_size);
    for (std::size_t i = 0; i < ring_size; ++i) {
      std::uint32_t a = ring.positions[i];
      std::uint32_t b = ring.positions[(i + 1) % ring_size];
      if (a > b) std::swap(a, b);
      constrained.push_back((static_cast<std::uint64_t>(a) << 32) | static_cast<std::uint64_t>(b));
    }
  };
  for (const TessellateTrimmedRing& ring : outer) add_ring_uvs(ring);
  for (const TessellateTrimmedRing& ring : holes) add_ring_uvs(ring);
  const Result<void> refined = tessellate_refine_trimmed_edges(
      state, projection, triangles, std::move(constrained), deflection, id);
  if (!refined.has_value()) return refined.error();
  if (triangles.size() > kTrimmedMaxTriangles ||
      state.mesh.triangles.size() > kTrimmedMaxTriangles - triangles.size()) {
    return Error{Errc::numeric_failure,
                 "tessellate: trimmed face exceeds the triangle limit", id.index(),
                 static_cast<std::uint32_t>(kTrimmedMaxTriangles)};
  }
  // Every kept triangle must follow the surface: the surface point above the
  // triangle centroid has to stay within the requested deflection of the
  // centroid. A chordal triangulation of a domain that the strip decomposition
  // cannot cover is rejected here instead of silently breaking the contract.
  for (const std::array<std::uint32_t, 3>& triangle : triangles) {
    const Point3d& p0 = state.mesh.positions[triangle[0]];
    const Point3d& p1 = state.mesh.positions[triangle[1]];
    const Point3d& p2 = state.mesh.positions[triangle[2]];
    const Result<Point2d> uv0 = face_uv_project(projection, p0, 0.0, false);
    if (!uv0.has_value()) {
      return Error{Errc::numeric_failure,
                   "tessellate: trimmed face projection failed during the sag check",
                   id.index(), 0u};
    }
    const Result<Point2d> uv1 = face_uv_project(projection, p1, uv0.value()[0], true);
    if (!uv1.has_value()) {
      return Error{Errc::numeric_failure,
                   "tessellate: trimmed face projection failed during the sag check",
                   id.index(), 0u};
    }
    const Result<Point2d> uv2 = face_uv_project(projection, p2, uv0.value()[0], true);
    if (!uv2.has_value()) {
      return Error{Errc::numeric_failure,
                   "tessellate: trimmed face projection failed during the sag check",
                   id.index(), 0u};
    }
    Point2d second = uv1.value();
    Point2d third = uv2.value();
    if (projection.periodic_u()) {
      second[0] = face_uv_unwrap(second[0], uv0.value()[0]);
      third[0] = face_uv_unwrap(third[0], uv0.value()[0]);
    }
    if (projection.periodic_v()) {
      second[1] = face_uv_unwrap(second[1], uv0.value()[1]);
      third[1] = face_uv_unwrap(third[1], uv0.value()[1]);
    }
    const Point2d centroid_uv{(uv0.value()[0] + second[0] + third[0]) / 3.0,
                              (uv0.value()[1] + second[1] + third[1]) / 3.0};
    const Point3d surface = face_uv_eval(projection, centroid_uv);
    const Point3d centroid{(p0[0] + p1[0] + p2[0]) / 3.0, (p0[1] + p1[1] + p2[1]) / 3.0,
                           (p0[2] + p1[2] + p2[2]) / 3.0};
    double sag_square = 0.0;
    for (int k = 0; k < 3; ++k) {
      const double d = surface[k] - centroid[k];
      sag_square += d * d;
    }
    // A cone centroid can be far from the surface point above its parameter
    // centroid while the triangle itself still follows the surface; check the
    // geometric distance instead and keep the parameter metric elsewhere.
    if (const std::optional<double> geometric =
            tessellate_cone_radial_sag_square(projection, centroid, centroid_uv[0])) {
      sag_square = *geometric;
    }
    if (std::sqrt(sag_square) > deflection) {
      return Error{Errc::unsupported,
                   "tessellate: trimmed face does not follow the surface", id.index(), 0u};
    }
  }

  std::size_t kept = 0;
  for (const std::array<std::uint32_t, 3>& triangle : triangles) {
    const std::uint32_t a = triangle[0];
    const std::uint32_t b = triangle[1];
    const std::uint32_t c = triangle[2];
    const Point3d& pa = state.mesh.positions[a];
    const Point3d& pb = state.mesh.positions[b];
    const Point3d& pc = state.mesh.positions[c];
    const Vec3d normal = cross(pb - pa, pc - pa);
    // A triangle that collapses in 3D (a pole ring, a seam duplicate) has no
    // normal and would be a zero-area triangle in the mesh.
    if (!(dot(normal, normal) > 0.0)) continue;
    tessellate_push_triangle(state, id, face.reversed, a, b, c);
    ++kept;
  }
  if (kept == 0) {
    return Error{Errc::degenerate, "tessellate: trimmed face has no triangle", id.index(), 0u};
  }
  return {};
}

// A face whose boundary contains a degree-1 NURBS edge is a trimmed face
// produced by the curved boolean, which rewrites every split as a polyline.
// Faces bounded only by lines and circles stay on the analytic path: a failure
// there is a shape the analytic builders do not support, and the generic uv
// triangulation must not mask it.
inline bool tessellate_face_has_polyline_edge(const Brep& brep, FaceId id) {
  const Face& face = brep.face(id);
  const std::size_t loop_limit = brep.loops().size();
  const std::size_t coedge_limit = brep.coedges().size();
  LoopId loop_id = face.first_loop;
  std::size_t loop_count = 0;
  while (!loop_id.is_null()) {
    if (loop_count++ > loop_limit) return false;
    const Loop& loop = brep.loop(loop_id);
    CoedgeId coedge_id = loop.start;
    std::size_t coedge_count = 0;
    if (coedge_id.is_null()) {
      loop_id = loop.next;
      continue;
    }
    do {
      if (coedge_count++ > coedge_limit) return false;
      const Coedge& coedge = brep.coedge(coedge_id);
      const Edge& edge = brep.edge(coedge.edge);
      if (tessellate_polyline_edge_supported(brep, edge)) return true;
      coedge_id = coedge.next;
    } while (!coedge_id.is_null() && coedge_id != loop.start);
    loop_id = loop.next;
  }
  return false;
}

// Dispatches one face to its analytic grid. A face that the analytic builder
// cannot represent as a full primitive (a trimmed band, a cap with a window) is
// triangulated from its boundary samples in the face uv domain instead. A Nurbs
// face always takes the trimmed path.
inline Result<void> sample_curved_face(TessellateState& state, const Brep& brep, FaceId id,
                                       const TessellationOptions& options) {
  const Face& face = brep.face(id);
  if (face.surface >= brep.geometry().surfaces.size()) {
    return Error{Errc::unsupported, "tessellate: face has no surface geometry", id.index(), 0u};
  }
  const SurfaceGeometry& surface = brep.geometry().surfaces[face.surface];
  // A NURBS patch has no analytic grid: it goes straight to the trimmed path,
  // which samples the coedge edges into the shared pool (so the mesh stays
  // watertight) and refines the uv triangles by sag through face_uv_eval.
  if (std::holds_alternative<NurbsSurface>(surface)) {
    // The boundary ring must be rectilinear in uv to 1e-9 for the strip path,
    // so the projection is solved much tighter than the deflection: a coarse
    // deflection would otherwise leave samples far enough off the chart to be
    // rejected as a slanted trim.
    const double projection_tolerance = std::min(options.deflection, 1e-10);
    const Result<FaceUvProjection> projection =
        face_uv_projection(brep, face, projection_tolerance);
    if (!projection.has_value()) return projection.error();
    return tessellate_trimmed_face(state, brep, id, projection.value(), options.deflection);
  }
  // The analytic grid runs on a scratch copy so a rejected attempt leaves no
  // partial samples in the shared pool.
  TessellateState attempt = state;
  const auto canonical = [&](TessellateState& target) -> Result<void> {
    if (const Cylinder3* cylinder = std::get_if<Cylinder3>(&surface)) {
      return tessellate_cylinder_face(target, brep, id, *cylinder, options.deflection);
    }
    if (const Cone3* cone = std::get_if<Cone3>(&surface)) {
      return tessellate_cone_face(target, brep, id, *cone, options.deflection);
    }
    if (const Sphere3* sphere = std::get_if<Sphere3>(&surface)) {
      return tessellate_sphere_face(target, brep, id, *sphere, options.deflection);
    }
    if (const Torus3* torus = std::get_if<Torus3>(&surface)) {
      return tessellate_torus_face(target, brep, id, *torus, options.deflection);
    }
    return Error{Errc::unsupported, "tessellate: unsupported surface type", id.index(), 0u};
  };
  const Result<void> canonical_status = canonical(attempt);
  if (canonical_status.has_value()) {
    state = std::move(attempt);
    return canonical_status;
  }
  // The generic uv triangulation only serves trim faces whose boundary carries
  // polyline trim edges. Faces with pure line/circle boundaries keep the analytic
  // error so an unsupported shape is not silently remeshed. A polyline-bounded
  // face that the trimmed path also rejects surfaces the trimmed-path error: the
  // analytic error would describe a primitive the face is not.
  if (!tessellate_face_has_polyline_edge(brep, id)) return canonical_status.error();
  const Result<FaceUvProjection> projection = face_uv_projection(brep, face, options.deflection);
  if (!projection.has_value()) return projection.error();
  const Result<void> trimmed =
      tessellate_trimmed_face(state, brep, id, projection.value(), options.deflection);
  if (!trimmed.has_value()) return trimmed.error();
  return trimmed;
}

inline bool tessellate_supported_surface(const SurfaceGeometry& surface) {
  return std::holds_alternative<Plane3>(surface) ||
         std::holds_alternative<Cylinder3>(surface) || std::holds_alternative<Cone3>(surface) ||
         std::holds_alternative<Sphere3>(surface) || std::holds_alternative<Torus3>(surface) ||
         std::holds_alternative<NurbsSurface>(surface);
}

// Fast path for the canonical box: six planar faces, each a single outer loop of
// four line edges. The generic face loop would sample twelve edges, project six
// rings and ear-clip six convex quadrilaterals; for such a ring the clipper always
// emits the same two triangles, so the box writes them directly from the same
// welded vertex indices and in the same order. Every precondition that the
// generic path would exercise differently (an interior sample on an edge, a
// collinear or non-convex corner, an edge not shared by exactly two coedges)
// makes this return false so the caller falls back to the face loop unchanged.
inline bool tessellate_box_fast_path(TessellateState& state, const Brep& brep,
                                     const std::vector<FaceId>& faces) {
  if (faces.size() != 6u || brep.face_count() != 6u || brep.loop_count() != 6u ||
      brep.coedge_count() != 24u || brep.edge_count() != 12u || brep.vertex_count() != 8u) {
    return false;
  }
  const std::size_t vertex_slots = brep.vertices().size();

  struct FacePlan {
    std::array<std::uint32_t, 4> ring{};  // vertex slots in normalized ring order
    bool reversed = false;
  };
  std::array<FacePlan, 6> plans{};

  // Edge-use census without allocating: at most twelve distinct edges, each of
  // which has to be traversed by exactly two coedges for the solid to be closed.
  std::array<std::uint32_t, 12> used_edges{};
  std::array<std::uint32_t, 12> used_count{};
  std::size_t used_size = 0;

  const auto fail = [&state]() {
    state.mesh.positions.clear();
    state.mesh.triangles.clear();
    state.mesh.triangle_face.clear();
    std::fill(state.vertices.begin(), state.vertices.end(), 0u);
    std::fill(state.vertex_sampled.begin(), state.vertex_sampled.end(), char{0});
    return false;
  };

  for (std::size_t face_index = 0; face_index < 6u; ++face_index) {
    const FaceId id = faces[face_index];
    const Face& face = brep.face(id);
    if (face.surface >= brep.geometry().surfaces.size()) return fail();
    const Plane3* plane = std::get_if<Plane3>(&brep.geometry().surfaces[face.surface]);
    if (plane == nullptr) return fail();
    if (!std::isfinite(plane->offset) || !tessellate_vec_finite(plane->normal)) return fail();
    const double normal_length = std::hypot(plane->normal[0], plane->normal[1], plane->normal[2]);
    if (!(normal_length > 0.0)) return fail();
    const Vec3d unit{plane->normal[0] / normal_length, plane->normal[1] / normal_length,
                     plane->normal[2] / normal_length};
    const Vec3d reference =
        std::fabs(unit[0]) < 0.9 ? Vec3d{1.0, 0.0, 0.0} : Vec3d{0.0, 1.0, 0.0};
    const Vec3d raw_u = cross(reference, unit);
    const double u_length = std::hypot(raw_u[0], raw_u[1], raw_u[2]);
    if (!(u_length > 0.0)) return fail();
    const Vec3d u_axis{raw_u[0] / u_length, raw_u[1] / u_length, raw_u[2] / u_length};
    const Vec3d v_axis = cross(unit, u_axis);
    const double offset = plane->offset / normal_length;
    const Point3d origin{unit[0] * offset, unit[1] * offset, unit[2] * offset};

    if (face.first_loop.is_null() || !brep.loop_alive(face.first_loop)) return fail();
    const Loop& loop = brep.loop(face.first_loop);
    if (!loop.outer || !loop.next.is_null() || loop.face != id || loop.start.is_null()) {
      return fail();
    }

    std::array<std::uint32_t, 8> ring{};  // four coedges of two endpoints each
    std::size_t ring_size = 0;
    CoedgeId coedge_id = loop.start;
    for (std::size_t step = 0; step < 4u; ++step) {
      if (coedge_id.is_null() || !brep.coedge_alive(coedge_id)) return fail();
      const Coedge& coedge = brep.coedge(coedge_id);
      if (coedge.face != id || !brep.edge_alive(coedge.edge)) return fail();
      const Edge& edge = brep.edge(coedge.edge);
      if (edge.v0 == edge.v1 || !brep.vertex_alive(edge.v0) || !brep.vertex_alive(edge.v1)) {
        return fail();
      }
      if (edge.v0.index() >= vertex_slots || edge.v1.index() >= vertex_slots) return fail();
      // A no-geometry or line edge samples to exactly its two endpoints; a circle
      // or spline edge would add interior samples and change the ring.
      if (edge.curve != kNoGeometry && edge.curve < brep.geometry().curves.size() &&
          !std::holds_alternative<LineCurve3>(brep.geometry().curves[edge.curve])) {
        return fail();
      }
      const std::array<std::uint32_t, 2> slots{edge.v0.index(), edge.v1.index()};
      for (const std::uint32_t slot : slots) {
        if (state.vertex_sampled[slot] != 0) continue;
        const Point3d& point = brep.vertices()[slot].point;
        if (!tessellate_point_finite(point)) return fail();
        state.mesh.positions.push_back(point);
        state.vertices[slot] = static_cast<std::uint32_t>(state.mesh.positions.size() - 1u);
        state.vertex_sampled[slot] = 1;
      }
      const std::uint32_t from = coedge.reversed ? slots[1] : slots[0];
      const std::uint32_t to = coedge.reversed ? slots[0] : slots[1];
      if (ring_size == 0u || ring[ring_size - 1u] != from) ring[ring_size++] = from;
      if (ring[ring_size - 1u] != to) ring[ring_size++] = to;

      std::size_t used = 0;
      while (used < used_size && used_edges[used] != coedge.edge.index()) ++used;
      if (used == used_size) {
        if (used_size == used_edges.size()) return fail();
        used_edges[used_size] = coedge.edge.index();
        used_count[used_size] = 0u;
        ++used_size;
      }
      if (++used_count[used] > 2u) return fail();
      coedge_id = coedge.next;
    }
    if (coedge_id != loop.start) return fail();
    if (ring_size > 0u && ring[0] == ring[ring_size - 1u]) --ring_size;
    if (ring_size != 4u) return fail();
    for (std::size_t a = 0; a < 4u; ++a) {
      for (std::size_t b = a + 1u; b < 4u; ++b) {
        if (ring[a] == ring[b]) return fail();
      }
    }

    std::array<Point2d, 4> points{};
    for (std::size_t k = 0; k < 4u; ++k) {
      const Vec3d relative = brep.vertices()[ring[k]].point - origin;
      points[k] = Point2d{dot(relative, u_axis), dot(relative, v_axis)};
      if (!(std::isfinite(points[k][0]) && std::isfinite(points[k][1]))) return fail();
    }
    const int orientation = ring_orientation2(points);
    if (orientation == 0) return fail();
    if (orientation < 0) {
      std::reverse(ring.begin(), ring.begin() + 4);
      std::reverse(points.begin(), points.end());
    }
    // Strict convexity is what makes the ear clipper deterministic here; it also
    // rules out the collinear corners the clipper would merge away.
    for (std::size_t k = 0; k < 4u; ++k) {
      const Point2d& previous = points[(k + 3u) % 4u];
      const Point2d& current = points[k];
      const Point2d& next = points[(k + 1u) % 4u];
      if (sign_orient2d(previous[0], previous[1], current[0], current[1], next[0], next[1]) <= 0) {
        return fail();
      }
    }
    plans[face_index].ring = {ring[0], ring[1], ring[2], ring[3]};
    plans[face_index].reversed = face.reversed;
  }

  if (used_size != used_edges.size()) return fail();
  for (std::size_t k = 0; k < used_size; ++k) {
    if (used_count[k] != 2u) return fail();
  }

  state.mesh.positions.reserve(8u);
  state.mesh.triangles.reserve(12u);
  state.mesh.triangle_face.reserve(12u);
  for (std::size_t face_index = 0; face_index < 6u; ++face_index) {
    const FacePlan& plan = plans[face_index];
    const std::uint32_t r0 = state.vertices[plan.ring[0]];
    const std::uint32_t r1 = state.vertices[plan.ring[1]];
    const std::uint32_t r2 = state.vertices[plan.ring[2]];
    const std::uint32_t r3 = state.vertices[plan.ring[3]];
    std::array<std::uint32_t, 3> first{r3, r0, r1};
    std::array<std::uint32_t, 3> second{r1, r2, r3};
    if (plan.reversed) {
      std::swap(first[1], first[2]);
      std::swap(second[1], second[2]);
    }
    state.mesh.triangles.push_back(first);
    state.mesh.triangle_face.push_back(faces[face_index].index());
    state.mesh.triangles.push_back(second);
    state.mesh.triangle_face.push_back(faces[face_index].index());
  }
  return true;
}

// Split cones and their caps sample one cut circle through different code paths,
// so the same rim can appear as several position slots whose coordinates differ
// in the last bit (glibc) while MSVC happens to agree. Snap every position that
// lies on a closed full-turn circle edge to the uniform samples of that circle,
// then merge bitwise-identical positions. The snapped values are computed from
// the circle alone, so coincident samples become the same doubles and share one
// index; coincident positions that are not on a rim are left untouched.
inline void tessellate_snap_cone_rims(TriMesh& mesh, const Brep& brep, double deflection) {
  bool has_cone = false;
  for (const SurfaceGeometry& surface : brep.geometry().surfaces) {
    if (std::holds_alternative<Cone3>(surface)) {
      has_cone = true;
      break;
    }
  }
  if (!has_cone || mesh.positions.empty()) return;
  for (const EdgeId id : brep.edge_ids()) {
    const Edge& edge = brep.edge(id);
    if (edge.v0 != edge.v1 || edge.curve == kNoGeometry ||
        edge.curve >= brep.geometry().curves.size()) {
      continue;
    }
    const auto* circle = std::get_if<CircleCurve3>(&brep.geometry().curves[edge.curve]);
    if (circle == nullptr || !circle->is_valid()) continue;
    double t0 = edge.t0;
    double t1 = edge.t1;
    if (t1 < t0) std::swap(t0, t1);
    const double span = t1 - t0;
    if (!(std::abs(span - 2.0 * kPi) <= 1e-12)) continue;
    const Result<std::uint32_t> segments =
        tessellate_circle_segments(*circle, t0, t1, deflection, true);
    if (!segments.has_value() || segments.value() < 3u) continue;
    const double count = static_cast<double>(segments.value());
    const double step = span / count;
    const double radius_tolerance = 1e-9 * std::max(1.0, circle->radius);
    Vec3d normal = cross(circle->x_axis, circle->y_axis);
    const double normal_length = std::sqrt(dot(normal, normal));
    if (!(normal_length > 0.0)) continue;
    normal = Vec3d{normal[0] / normal_length, normal[1] / normal_length, normal[2] / normal_length};
    for (Point3d& point : mesh.positions) {
      const Vec3d relative = point - circle->center;
      const double axial = dot(relative, normal);
      if (!(std::abs(axial) <= radius_tolerance)) continue;
      const Vec3d in_plane = relative - Vec3d{axial * normal[0], axial * normal[1], axial * normal[2]};
      const double radial = std::sqrt(dot(in_plane, in_plane));
      if (!(std::abs(radial - circle->radius) <= radius_tolerance)) continue;
      const double angle = std::atan2(dot(in_plane, circle->y_axis), dot(in_plane, circle->x_axis));
      double turns = std::round((angle - t0) / step);
      turns = std::fmod(turns, count);
      if (turns < 0.0) turns += count;
      point = circle->eval(t0 + step * turns);
    }
  }
  std::map<std::array<double, 3>, std::uint32_t> unique;
  std::vector<std::uint32_t> remap(mesh.positions.size(), 0u);
  std::vector<Point3d> positions;
  positions.reserve(mesh.positions.size());
  for (std::size_t i = 0; i < mesh.positions.size(); ++i) {
    const Point3d& point = mesh.positions[i];
    const std::array<double, 3> key{point[0], point[1], point[2]};
    const auto [it, inserted] =
        unique.emplace(key, static_cast<std::uint32_t>(positions.size()));
    if (inserted) positions.push_back(point);
    remap[i] = it->second;
  }
  for (std::array<std::uint32_t, 3>& triangle : mesh.triangles) {
    for (std::uint32_t& index : triangle) index = remap[index];
  }
  mesh.positions = std::move(positions);
  std::size_t kept = 0;
  for (std::size_t i = 0; i < mesh.triangles.size(); ++i) {
    const std::array<std::uint32_t, 3>& triangle = mesh.triangles[i];
    if (triangle[0] == triangle[1] || triangle[1] == triangle[2] ||
        triangle[0] == triangle[2]) {
      continue;
    }
    mesh.triangles[kept] = triangle;
    mesh.triangle_face[kept] = mesh.triangle_face[i];
    ++kept;
  }
  mesh.triangles.resize(kept);
  mesh.triangle_face.resize(kept);
}

// Shared body of tessellate(). `allow_box_fast_path` is false only for tests that
// need the generic per-face loop as a reference; the public entry always passes
// true.
inline Result<TriMesh> tessellate_impl(const Brep& brep, const TessellationOptions& options,
                                       bool allow_box_fast_path) {
  if (!std::isfinite(options.deflection) || !(options.deflection > 0.0)) {
    return Error{Errc::tolerance_violation, "tessellate: deflection must be finite and positive",
                 0u, 0u};
  }
  if (!std::isfinite(options.angle_tolerance) || !(options.angle_tolerance > 0.0)) {
    return Error{Errc::tolerance_violation,
                 "tessellate: angle tolerance must be finite and positive", 0u, 0u};
  }

  const std::vector<FaceId> faces = brep.face_ids();
  for (const FaceId id : faces) {
    const Face& face = brep.face(id);
    if (face.surface >= brep.geometry().surfaces.size() ||
        !tessellate_supported_surface(brep.geometry().surfaces[face.surface])) {
      return Error{Errc::unsupported, "tessellate: unsupported surface type", id.index(), 0u};
    }
  }

  TessellateState state;
  state.edges.resize(brep.edges().size());
  state.vertices.resize(brep.vertices().size());
  state.vertex_sampled.assign(brep.vertices().size(), 0);
  state.edge_deflection.assign(brep.edges().size(), 0.0);
  state.edge_faces.assign(brep.edges().size(),
                         std::array<FaceId, 2>{FaceId{}, FaceId{}});
  if (allow_box_fast_path && tessellate_box_fast_path(state, brep, faces)) {
    tessellate_snap_cone_rims(state.mesh, brep, options.deflection);
    return std::move(state.mesh);
  }
  for (const FaceId id : faces) {
    const Face& face = brep.face(id);
    const bool planar =
        std::holds_alternative<Plane3>(brep.geometry().surfaces[face.surface]);
    const Result<void> status = planar
                                    ? tessellate_planar_face(state, brep, id, options)
                                    : sample_curved_face(state, brep, id, options);
    if (!status.has_value()) return status.error();
  }
  if (state.planar_repair) tessellate_drop_unreferenced_positions(state.mesh);
  tessellate_snap_cone_rims(state.mesh, brep, options.deflection);
  return std::move(state.mesh);
}

}  // namespace detail

// Triangulates the faces of `brep`. Planar faces are triangulated from their
// projected rings; analytic cylinder, cone, sphere and torus faces are sampled on
// a grid whose seam and cap columns reuse the welded edge samples, so a closed
// solid has no cracks along shared edges. Every edge is sampled once in
// edge-parameter order and the samples are shared by both coedges.
//
// A trimmed analytic face (a curved-boolean face whose boundary carries degree-1
// polyline trim edges) first tries its analytic builder; when that fails it is
// triangulated from its boundary uv rings and refined in uv until the chord
// deviation is under `deflection`.
//
// `angle_tolerance` does not resample the curved grids or the trimmed bands: the
// edge chord rule fixes every boundary sample, and re-deriving interior columns
// from a normal angle would break the bit-identical weld to those seams. It is
// validated here and reserved for a future adaptive pass.
inline Result<TriMesh> tessellate(const Brep& brep, const TessellationOptions& options) {
  return detail::tessellate_impl(brep, options, true);
}

}  // namespace v1
}  // namespace geom
