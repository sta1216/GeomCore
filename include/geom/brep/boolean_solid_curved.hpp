#pragma once

// Boolean operations between analytic B-rep solids whose boundary pieces meet
// in trimmed faces.
//
// The driver is the curved counterpart of `boolean_solid` (which is planar
// only). Operands must be built from planes, cylinders, tori, whole cones, and
// (for the sphere/sphere lens only) whole spheres; a torus can only be cut by a
// plane (perpendicular to its axis or containing it), and a cone only by a plane
// perpendicular to its axis or containing it (an oblique plane would need the
// ellipse this slice cannot represent). A cone is
// accepted only as a whole operand (one shell, one lateral face and its base cap,
// the canonical seam-only chart) and only against an all-planar partner; a cone
// paired with a cone, torus, cylinder or sphere is refused before any cut work.
// Sphere operands are accepted only
// as whole spheres that cross; the pair is re-charted onto a shared sphere frame
// whose poles lie on the line through both centres, so the exact circle where the
// two spheres cross becomes a latitude of both charts (ADR-0030). Every other use
// of a sphere - trimmed or partial spheres, containment, tangency and separation -
// is reported as `unsupported` before any work is done, as is every other analytic
// surface kind (NURBS patches have no analytic parameterization here).
//
// The driver pairs face bounding boxes, asks the surface/surface intersector for
// a cut curve per pair, clips each cut to the face it will split, splits every
// face of both operands along the cuts and keeps the fragments that the
// requested membership rule puts on the result boundary. Cut curves are chordal
// polylines; whenever a pair's intersection is an analytic circle (an
// axis-parallel cylinder meeting a plane) the chords are healed back into exact
// `CircleCurve3` arc spans, exactly as `split_solid_by_plane` does, so a trimmed
// cap keeps its exact area instead of an inscribed polygon. The healing helpers
// are shared with `split_solid.hpp` (they live in `detail` there and are
// included, not modified). A cut that crosses the periodic seam of a cylindrical
// face is placed so that its ends land on the seam edges (u = 0 and u = 2 pi),
// which is what lets a closed rim cut the full lateral face. Cuts are clipped to
// both faces of the pair, and where two cuts of the same face meet at a boundary
// edge the shared corner is recomputed as the exact circle/plane crossing (a
// uv-scaled junction tolerance decides when two ends meet, an endpoint that stays
// 1e-2 inside the face is still rejected). Healing only rewrites runs whose
// samples lie on the circle: a straight clipped chord between two on-circle
// vertices stays a chord, and a run may wrap the end of a ring.
//
// Classification is two-sided, mirroring `detail::solid_boolean_classify_face`
// in `boolean_solid.hpp`: a fragment is kept when the membership rule differs on
// its two sides, and its normal is flipped when the result interior lies on the
// side its own surface normal points to. Sampling membership once per fragment is
// enough here because the other operand's mesh must not contain the
// representative point (that case is reported as a numeric failure). The
// classification mesh comes from `tessellate` when that accepts the operand and
// from the uv triangulation otherwise. The uv path conforms the triangulation to
// every boundary sample (the triangulator drops collinear vertices, and a
// cylinder rim is a straight line in uv), so faces that share a boundary agree on
// their subdivision. In both cases the mesh is welded and checked to be
// watertight before use, and a mesh that is not closed is reported as a numeric
// failure instead of being classified against.
//
// A flipped fragment is emitted with the flipped normal baked into its geometry
// rather than through a face flag: a planar piece is re-expressed on the opposite
// plane, its rings are reversed and its parameters reprojected, so every output
// face is counter-clockwise about its surface normal with `reversed == false`,
// exactly like `boolean_solid`'s output. That keeps two faces sharing a cut
// edge walking it in opposite directions, and keeps `curved_solid_volume`'s
// planar area positively oriented.
//
// Deferred: coplanar and tangent face contact, cone operands, sphere operands
// other than two crossing whole spheres on an axis-parallel centre line
// (containment, tangency, separation, and general placements are deferred to
// M3c-3c), overlapping torus/torus and torus/cylinder pairs (a torus is only cut
// by a plane), NURBS operands, flipped fragments on curved surfaces (no
// reparameterization here), results that fall apart into several connected
// components, and results that touch themselves along an edge (for example the
// `symmetric_difference` of two boxes that share a face corner edge). All of
// them are reported as `unsupported` instead of producing a wrong solid.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <optional>
#include <span>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <variant>
#include <vector>

#include <geom/brep/assemble_curved.hpp>
#include <geom/brep/boolean_solid.hpp>
#include <geom/brep/detail/nurbs_chord_sampling.hpp>
#include <geom/brep/detail/ssi_patch.hpp>
#include <geom/brep/detail/ssi_solver.hpp>
#include <geom/brep/detail/ssi_surface.hpp>
#include <geom/brep/face_uv.hpp>
#include <geom/brep/mesh_inside.hpp>
#include <geom/brep/plane_frame.hpp>
#include <geom/brep/primitives.hpp>
#include <geom/brep/split_solid.hpp>
#include <geom/brep/ssi.hpp>
#include <geom/brep/tessellate.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/trim_domain.hpp>
#include <geom/brep/trim_face.hpp>
#include <geom/brep/validate.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/cgeom/triangulate2.hpp>
#include <geom/core/error.hpp>
#include <geom/core/result.hpp>
#include <geom/curves/analytic_curve.hpp>
#include <geom/surfaces/analytic.hpp>
#include <geom/surfaces/nurbs_surface.hpp>
#include <geom/surfaces/plane.hpp>

namespace geom {
inline namespace v1 {

struct CurvedBooleanOptions {
  double tolerance = 1e-9;
};

struct CurvedBooleanReport {
  std::uint32_t face_pairs = 0;
  std::uint32_t cuts = 0;
  std::uint32_t fragments = 0;
  std::uint32_t kept = 0;
  std::uint32_t dropped = 0;
  std::uint32_t flipped = 0;
  double max_cut_residual = 0.0;
};

struct CurvedBooleanResult {
  Brep brep;
  CurvedBooleanReport report;
};

namespace detail {

inline constexpr double kCurvedBooleanPi = 3.14159265358979323846;
inline constexpr double kCurvedBooleanTwoPi = 2.0 * kCurvedBooleanPi;

inline bool curved_boolean_valid_tolerance(double tolerance) noexcept {
  return std::isfinite(tolerance) && tolerance > 0.0;
}

// Axis-aligned 3D box used to reject face pairs that cannot meet. It is built
// from a 5x5 sample of the face's parameter domain, so it is a conservative
// underestimate of the face only up to one grid cell of a curved surface.
struct CurvedBooleanBounds {
  std::array<double, 3> lo{};
  std::array<double, 3> hi{};
};

inline bool curved_boolean_bounds_overlap(const CurvedBooleanBounds& a,
                                          const CurvedBooleanBounds& b,
                                          double tolerance) noexcept {
  for (int axis = 0; axis < 3; ++axis) {
    const std::size_t index = static_cast<std::size_t>(axis);
    if (a.lo[index] > b.hi[index] + tolerance) return false;
    if (b.lo[index] > a.hi[index] + tolerance) return false;
  }
  return true;
}

// The surface kinds the driver can cut. A whole cone is accepted here: its
// lateral face is the canonical seam-only chart whose cut-end and back-seam
// copies of the apex are welded during assembly, and the driver restricts a cone
// operand to plane cutters perpendicular to or containing its axis (see the cone guards in
// `boolean_solid_curved`). NURBS patches have no analytic parameterization here.
// A sphere is periodic in u and collapses at both poles, but its closed latitude
// cuts are supported: the splitter synthesizes the parameter rectangle and
// represents a pole-touching cap with one exact pole point. A torus is periodic
// on both axes, which the cut chains and the seam splitter handle one axis at a
// time.
struct CurvedBooleanSurfaceGate {
  bool supported = false;
  const char* message = nullptr;
};

inline CurvedBooleanSurfaceGate curved_boolean_surface_gate(
    const SurfaceGeometry& surface) noexcept {
  if (std::holds_alternative<Plane3>(surface) || std::holds_alternative<Cylinder3>(surface) ||
      std::holds_alternative<Torus3>(surface) || std::holds_alternative<Cone3>(surface)) {
    return CurvedBooleanSurfaceGate{true, nullptr};
  }
  if (std::holds_alternative<NurbsSurface>(surface)) {
    // A NURBS patch enters the boolean only as the operand side: the driver
    // pairs it with a plane-only partner (see the plane-operand gate below).
    return CurvedBooleanSurfaceGate{true, nullptr};
  }
  if (std::get_if<Sphere3>(&surface) != nullptr) {
    return CurvedBooleanSurfaceGate{true, nullptr};
  }
  return CurvedBooleanSurfaceGate{
      false, "boolean_solid_curved: unsupported surface type"};
}

// Full parameter rectangle of a surface whose face may have no real boundary
// loop (a sphere or torus whose only loop is its seam, or a cone whose lateral
// loop collapses at the apex). Returns {u_lo, u_hi, v_lo, v_hi}; nullopt for
// surfaces whose domain is not known analytically.
inline std::optional<std::array<double, 4>> curved_boolean_surface_uv_domain(
    const SurfaceGeometry& surface) noexcept {
  if (std::holds_alternative<Sphere3>(surface)) {
    return std::array<double, 4>{0.0, kCurvedBooleanTwoPi, -kCurvedBooleanPi / 2.0,
                                 kCurvedBooleanPi / 2.0};
  }
  if (std::holds_alternative<Torus3>(surface)) {
    return std::array<double, 4>{0.0, kCurvedBooleanTwoPi, 0.0, kCurvedBooleanTwoPi};
  }
  if (const auto* cone = std::get_if<Cone3>(&surface)) {
    // Cone3::eval takes v as the axial distance from the base: the apex sits at
    // v = radius / tan(half_angle), which is the primitive's height, so the
    // parameter rectangle ends there (not at the ruling length).
    return std::array<double, 4>{0.0, kCurvedBooleanTwoPi, 0.0,
                                 cone->radius / std::tan(cone->half_angle)};
  }
  return std::nullopt;
}

// One face of an operand in its surface parameter domain, with the domain, the
// face's 3D bounds and the projection needed to lift uv points back to 3D.
struct CurvedBooleanFaceInfo {
  FaceId id{};
  const SurfaceGeometry* surface = nullptr;
  FaceUvProjection projection{};
  std::vector<FaceUvLoop> loops;
  // True when `u`/`v` and `bounds` describe the synthesized full parameter
  // domain of a seam-only face (a sphere or torus whose stored loop is the
  // zero-area seam slit), not the stored loops. Clipping and classification
  // must then use `synthetic_boundary` as the region, because the stored loop
  // encloses no area.
  bool synthetic_domain = false;
  // {u_lo, v_lo, u_hi, v_hi} of that domain; zeros when the flag is false.
  std::array<double, 4> synthetic_boundary{};
  std::array<double, 2> u{};
  std::array<double, 2> v{};
  CurvedBooleanBounds bounds{};
};

// A rational NURBS patch with positive weights lies in the convex hull of its
// control points, and a face lies inside its bounding box. A plane that has the
// whole NURBS operand on one closed side (every NURBS control point and every
// face bounding-box corner within tolerance or on the far side, at least one
// beyond tolerance) cannot cut that operand: a NURBS patch of the operand can
// only touch it tangentially. The intersector has no tangent-contact
// classification for a NURBS patch and cannot trace a frame where the two
// surface normals are parallel, so such a pair is skipped instead. A plane that
// crosses the operand, or only touches one patch while the operand lies on both
// sides of it (a plane through the prism's vertical seams), returns false and
// still goes to SSI. A plane that contains a whole NURBS face is coplanar
// contact, not tangent contact, and is also left to SSI so its existing
// diagnostic is unchanged.
inline bool curved_boolean_nurbs_plane_tangent_contact(
    const CurvedBooleanFaceInfo& face_a, const CurvedBooleanFaceInfo& face_b,
    const std::vector<CurvedBooleanFaceInfo>& infos_a,
    const std::vector<CurvedBooleanFaceInfo>& infos_b, double tolerance) noexcept {
  const NurbsSurface* nurbs = nullptr;
  const Plane3* plane = nullptr;
  const std::vector<CurvedBooleanFaceInfo>* operand = nullptr;
  if (const NurbsSurface* nurbs_a = std::get_if<NurbsSurface>(face_a.surface)) {
    nurbs = nurbs_a;
    plane = std::get_if<Plane3>(face_b.surface);
    operand = &infos_a;
  } else if (const NurbsSurface* nurbs_b = std::get_if<NurbsSurface>(face_b.surface)) {
    nurbs = nurbs_b;
    plane = std::get_if<Plane3>(face_a.surface);
    operand = &infos_b;
  }
  if (nurbs == nullptr || plane == nullptr || !nurbs->is_valid()) return false;
  const double length = std::sqrt(plane->normal[0] * plane->normal[0] +
                                  plane->normal[1] * plane->normal[1] +
                                  plane->normal[2] * plane->normal[2]);
  if (!(length > 0.0) || !std::isfinite(length) || !std::isfinite(plane->offset)) {
    return false;
  }
  double lowest = std::numeric_limits<double>::infinity();
  double highest = -std::numeric_limits<double>::infinity();
  auto take = [&](const Point3d& point, double& distance) {
    distance = plane->signed_distance(point);
    if (!std::isfinite(distance)) return false;
    lowest = std::min(lowest, distance);
    highest = std::max(highest, distance);
    return true;
  };
  for (const CurvedBooleanFaceInfo& face : *operand) {
    if (const NurbsSurface* other = std::get_if<NurbsSurface>(face.surface)) {
      if (!other->is_valid()) return false;
      double face_lowest = std::numeric_limits<double>::infinity();
      double face_highest = -std::numeric_limits<double>::infinity();
      for (std::size_t i = 0; i < other->nu(); ++i) {
        for (std::size_t j = 0; j < other->nv(); ++j) {
          double distance = 0.0;
          if (!take(other->control(i, j), distance)) return false;
          face_lowest = std::min(face_lowest, distance);
          face_highest = std::max(face_highest, distance);
        }
      }
      if (face_lowest >= -tolerance && face_highest <= tolerance) return false;
      continue;
    }
    for (int corner = 0; corner < 8; ++corner) {
      Point3d point;
      for (int axis = 0; axis < 3; ++axis) {
        point[axis] = (corner & (1 << axis)) != 0 ? face.bounds.hi[axis] : face.bounds.lo[axis];
      }
      double distance = 0.0;
      if (!take(point, distance)) return false;
    }
  }
  return (lowest >= -tolerance && highest > tolerance) ||
         (highest <= tolerance && lowest < -tolerance);
}

// Defined below; forward-declared so the rim normalisation can use it.
inline std::vector<Point3d> curved_boolean_rim_samples(const CircleCurve3& circle, double t0,
                                                       double t1, double deflection);

// Expands every engaged circular boundary segment into the shared rim samples of
// its own circle, then clears the arcs. Both faces of a rim project the same 3D
// samples, so their chains carry identical vertices and weld without healing;
// the loop itself becomes a plain polyline, so a fragment can never mix an exact
// arc span with a cut-curve span.
inline Result<std::vector<FaceUvLoop>> curved_boolean_normalize_rims(
    const std::vector<FaceUvLoop>& loops, const FaceUvProjection& projection,
    double tolerance) {
  std::vector<FaceUvLoop> result;
  result.reserve(loops.size());
  for (const FaceUvLoop& loop : loops) {
    FaceUvLoop normalized;
    normalized.outer = loop.outer;
    const std::size_t count = loop.points.size();
    normalized.points.reserve(count * 4u);
    for (std::size_t i = 0; i < count; ++i) {
      const std::optional<FaceUvArcRef>* arc = i < loop.arcs.size() ? &loop.arcs[i] : nullptr;
      if (arc == nullptr || !arc->has_value()) {
        normalized.points.push_back(loop.points[i]);
        continue;
      }
      const FaceUvArcRef& span = arc->value();
      std::vector<Point3d> samples;
      if (span.t1 > span.t0) {
        samples = curved_boolean_rim_samples(span.circle, span.t0, span.t1, tolerance);
      } else {
        samples = curved_boolean_rim_samples(span.circle, span.t1, span.t0, tolerance);
        std::reverse(samples.begin(), samples.end());
      }
      if (samples.size() < 2u) {
        normalized.points.push_back(loop.points[i]);
        continue;
      }
      // Keep every sample but the last: the next segment supplies the shared
      // segment end, either as its own first sample or as the stored vertex.
      // Hint the projection with the stored segment start so the samples land
      // on the same 2*pi branch as the loop, then fold the run back onto it:
      // an unmatched branch would widen the ring past one period and the
      // region test would then reject genuine interior points.
      const double start_u = loop.points[i][0];
      std::vector<Point2d> run;
      run.reserve(samples.size());
      double hint_u = start_u;
      for (std::size_t k = 0; k + 1u < samples.size(); ++k) {
        const Result<Point2d> uv = face_uv_project(projection, samples[k], hint_u, true);
        if (!uv.has_value()) return uv.error();
        run.push_back(uv.value());
        hint_u = uv.value()[0];
      }
      const double fold = kCurvedBooleanTwoPi *
                          std::floor((run.front()[0] - start_u) / kCurvedBooleanTwoPi + 0.5);
      for (Point2d& point : run) {
        point[0] -= fold;
        normalized.points.push_back(point);
      }
    }
    result.push_back(std::move(normalized));
  }
  return result;
}

inline Result<CurvedBooleanFaceInfo> curved_boolean_face_info(const Brep& brep, FaceId id,
                                                              double tolerance,
                                                              bool normalize_rims = false) {
  Result<std::vector<FaceUvLoop>> loops = face_loops_uv(brep, id, tolerance);
  if (!loops.has_value()) return loops.error();
  Result<FaceUvProjection> projection =
      face_uv_projection(brep, brep.face(id), tolerance);
  if (!projection.has_value()) return projection.error();

  CurvedBooleanFaceInfo info;
  info.id = id;
  info.surface = projection.value().surface;
  info.projection = projection.value();
  info.loops = std::move(loops.value());
  if (info.surface == nullptr) {
    return Error{Errc::invalid_topology, "boolean_solid_curved: face has no surface geometry",
                 id.index(), 0u};
  }

  double u_lo = std::numeric_limits<double>::infinity();
  double u_hi = -std::numeric_limits<double>::infinity();
  double v_lo = std::numeric_limits<double>::infinity();
  double v_hi = -std::numeric_limits<double>::infinity();
  for (const FaceUvLoop& loop : info.loops) {
    for (const Point2d& point : loop.points) {
      u_lo = std::min(u_lo, point[0]);
      u_hi = std::max(u_hi, point[0]);
      v_lo = std::min(v_lo, point[1]);
      v_hi = std::max(v_hi, point[1]);
    }
  }
  if (!(u_hi >= u_lo) || !(v_hi >= v_lo)) {
    return Error{Errc::degenerate, "boolean_solid_curved: face has an empty parameter domain",
                 id.index(), 0u};
  }
  // A periodic axis must not be sampled across more than one period: the
  // projection folds the seam, so a wider patch would trace it twice.
  if (info.projection.periodic_u() && u_hi - u_lo > kCurvedBooleanTwoPi) {
    u_hi = u_lo + kCurvedBooleanTwoPi;
  }
  // A seam-only face (a sphere or cone lateral face, a torus cut along its own
  // seam) has no boundary loop of its own: its stored loop is a zero-area slit
  // (the pole, the two seam copies, the base rim plus the seam) even though the
  // face covers the whole surface. The chart still needs the analytic range for
  // the 5x5 sample, for the region test and for the splitter, so substitute it --
  // but only for a collapsed span or a whole-cone loop; a genuinely trimmed face
  // has a real rim above both thresholds and keeps its old range byte for byte.
  const std::optional<std::array<double, 4>> analytic_domain =
      curved_boolean_surface_uv_domain(*info.surface);
  if (analytic_domain.has_value()) {
    const bool collapsed =
        u_hi - u_lo <= 1e-12 * std::max(1.0, std::max(std::abs(u_lo), std::abs(u_hi)));
    // A whole cone's stored loop is the base rim (v = 0, the full period), the
    // seam up to the collapsed apex and the seam back down: its chart is the
    // analytic rectangle even though the loop itself only spans the triangle
    // (0, 0), (2*pi, 0), (0, apex). A cone whose loop stops short of the apex or
    // of a full period is a trimmed lateral face and keeps its own loops.
    bool whole_cone = false;
    if (std::get_if<Cone3>(info.surface) != nullptr) {
      // Only the canonical whole cone is supported. A trimmed lateral (a band,
      // a cap, or a face with a stored hole) has a real rim or an inner loop;
      // its outline cannot be treated as the analytic chart, so refuse it here
      // instead of failing later inside the splitter or the outline
      // triangulation.
      if (info.loops.size() != 1u) {
        return Error{Errc::unsupported,
                     "boolean_solid_curved: cone operands must be whole cones; trimmed cone "
                     "fragments are not supported",
                     id.index(), 0u};
      }
      const double u_lo_analytic = (*analytic_domain)[0];
      const double u_hi_analytic = (*analytic_domain)[1];
      const double v_lo_analytic = (*analytic_domain)[2];
      const double v_hi_analytic = (*analytic_domain)[3];
      const double slack =
          1e-9 * std::max(1.0, std::max(u_hi_analytic - u_lo_analytic,
                                        std::abs(v_hi_analytic) + std::abs(v_lo_analytic)));
      whole_cone = u_hi - u_lo >= u_hi_analytic - u_lo_analytic - slack &&
                   std::abs(v_hi - v_hi_analytic) <= slack &&
                   std::abs(v_lo - v_lo_analytic) <= slack;
      if (!whole_cone) {
        return Error{Errc::unsupported,
                     "boolean_solid_curved: cone operands must be whole cones; trimmed cone "
                     "fragments are not supported",
                     id.index(), 0u};
      }
    }
    if (collapsed || whole_cone) {
      u_lo = (*analytic_domain)[0];
      u_hi = (*analytic_domain)[1];
      v_lo = (*analytic_domain)[2];
      v_hi = (*analytic_domain)[3];
      info.synthetic_domain = true;
      info.synthetic_boundary = {u_lo, v_lo, u_hi, v_hi};
    }
  }
  info.u = {u_lo, u_hi};
  info.v = {v_lo, v_hi};
  if (normalize_rims) {
    Result<std::vector<FaceUvLoop>> normalized =
        curved_boolean_normalize_rims(info.loops, info.projection, tolerance);
    if (!normalized.has_value()) return normalized.error();
    info.loops = std::move(normalized.value());
  }

  bool have_bounds = false;
  for (int i = 0; i < 5; ++i) {
    for (int j = 0; j < 5; ++j) {
      const double fu = u_lo + (u_hi - u_lo) * (static_cast<double>(i) / 4.0);
      const double fv = v_lo + (v_hi - v_lo) * (static_cast<double>(j) / 4.0);
      const Result<SurfacePoint> sample = surface_eval(*info.surface, fu, fv);
      if (!sample.has_value()) return sample.error();
      const Point3d& point = sample.value().p;
      if (!have_bounds) {
        info.bounds.lo = {point[0], point[1], point[2]};
        info.bounds.hi = {point[0], point[1], point[2]};
        have_bounds = true;
        continue;
      }
      for (int axis = 0; axis < 3; ++axis) {
        const std::size_t slot = static_cast<std::size_t>(axis);
        info.bounds.lo[slot] = std::min(info.bounds.lo[slot], point[axis]);
        info.bounds.hi[slot] = std::max(info.bounds.hi[slot], point[axis]);
      }
    }
  }
  return info;
}

// Chord height a sampled boundary polyline may deviate from its exact circle.
constexpr double kCurvedBooleanMeshSag = 1e-3;

inline std::uint64_t curved_boolean_edge_key(std::uint32_t a, std::uint32_t b) noexcept {
  const std::uint32_t lo = a < b ? a : b;
  const std::uint32_t hi = a < b ? b : a;
  return (static_cast<std::uint64_t>(hi) << 32) | static_cast<std::uint64_t>(lo);
}

// Number of chords a circular boundary segment needs to stay within
// kCurvedBooleanMeshSag of its arc. It depends only on the circle and the sweep,
// so two faces that share the arc choose the same count.
inline int curved_boolean_arc_chords(const CircleCurve3& circle, double t0, double t1) noexcept {
  const double sweep = std::fabs(t1 - t0);
  if (!std::isfinite(sweep) || !(sweep > 0.0)) return 1;
  double step = 0.5 * kCurvedBooleanPi;
  if (std::isfinite(circle.radius) && circle.radius > kCurvedBooleanMeshSag) {
    const double cosine = 1.0 - kCurvedBooleanMeshSag / circle.radius;
    if (cosine > -1.0 && cosine < 1.0) step = 2.0 * std::acos(cosine);
  }
  if (!std::isfinite(step) || !(step > 1e-6)) step = 1e-6;
  const double chords = std::ceil(sweep / step);
  if (!(chords >= 1.0)) return 1;
  if (chords > 4096.0) return 4096;
  return static_cast<int>(chords);
}

// One face loop as a uv ring with every circular segment sampled on its own
// circle: the samples are exact curve points, and a face reached through a
// reversed coedge walks the same parameter range backwards, so both uses of an
// arc produce the same point set.
// Samples a circular rim from `t0` to `t1` with a fixed angular step derived from
// `deflection`, keeping both endpoints exact. Both faces of a shared rim use the
// same step, so their fragment boundaries carry identical vertices and no
// healing is needed to weld them.
inline std::vector<Point3d> curved_boolean_rim_samples(const CircleCurve3& circle, double t0,
                                                       double t1, double deflection) {
  constexpr double kRimPi = 3.14159265358979323846;
  std::vector<Point3d> samples;
  if (!circle.is_valid() || !(circle.radius > 0.0) || !std::isfinite(t0) ||
      !std::isfinite(t1) || !(t1 > t0)) {
    return samples;
  }
  double step = kRimPi;
  if (deflection > 0.0 && deflection < circle.radius) {
    step = 2.0 * std::acos(std::max(-1.0, 1.0 - deflection / circle.radius));
  }
  step = std::min(std::max(step, 2.0 * kRimPi / 4096.0), kRimPi / 8.0);
  const double sweep = t1 - t0;
  const std::size_t count =
      std::max<std::size_t>(1u, static_cast<std::size_t>(std::ceil(sweep / step)));
  samples.push_back(circle.eval(t0));
  for (std::size_t k = 1; k < count; ++k) {
    samples.push_back(
        circle.eval(t0 + sweep * static_cast<double>(k) / static_cast<double>(count)));
  }
  samples.push_back(circle.eval(t1));
  return samples;
}
inline Result<std::vector<Point2d>> curved_boolean_mesh_ring(const CurvedBooleanFaceInfo& info,
                                                             const FaceUvLoop& loop) {
  const std::size_t count = loop.points.size();
  if (count < 3) {
    return Error{Errc::invalid_topology,
                 "boolean_solid_curved: a face loop has fewer than three points", info.id.index(),
                 0u};
  }
  std::vector<Point2d> ring;
  ring.reserve(count * 4);
  double previous_u = 0.0;
  bool has_previous_u = false;
  for (std::size_t i = 0; i < count; ++i) {
    const std::optional<FaceUvArcRef>* arc = i < loop.arcs.size() ? &loop.arcs[i] : nullptr;
    if (arc == nullptr || !arc->has_value()) {
      const Point2d uv = loop.points[i];
      ring.push_back(uv);
      previous_u = uv[0];
      has_previous_u = true;
      continue;
    }
    const FaceUvArcRef& span = arc->value();
    const int chords = curved_boolean_arc_chords(span.circle, span.t0, span.t1);
    for (int k = 0; k < chords; ++k) {
      const double t =
          span.t0 + (span.t1 - span.t0) * (static_cast<double>(k) / static_cast<double>(chords));
      const Result<Point2d> projected =
          face_uv_project(info.projection, span.circle.eval(t), previous_u, has_previous_u);
      if (!projected.has_value()) return projected.error();
      ring.push_back(projected.value());
      previous_u = projected.value()[0];
      has_previous_u = true;
    }
  }
  return ring;
}

// triangulate_polygon2 drops exactly collinear ring vertices, and a curved
// face's boundary samples are collinear in uv (a cylinder rim is a straight line
// in uv). A face that shares the boundary keeps every sample, so this mesh must
// keep them too: every triangle edge that spans a run of dropped ring vertices is
// split into a fan over the run. The fan only subdivides the triangle - the area
// and the winding are unchanged - and it makes each boundary edge identical to
// the neighbour's.
inline void curved_boolean_conform_boundary(
    const std::vector<Point2d>& ring_points, const std::vector<std::uint32_t>& ring_starts,
    std::vector<std::array<std::uint32_t, 3>>& triangles) {
  if (ring_starts.size() < 2u || ring_points.empty()) return;
  const std::size_t ring_count = ring_starts.size() - 1u;
  std::vector<bool> used(ring_points.size(), false);
  bool dropped = false;
  for (const std::array<std::uint32_t, 3>& triangle : triangles) {
    for (const std::uint32_t index : triangle) {
      if (index < used.size() && !used[index]) used[index] = true;
    }
  }
  for (const bool value : used) {
    if (!value) {
      dropped = true;
      break;
    }
  }
  if (!dropped) return;
  const auto ring_of = [&](std::uint32_t index) -> std::size_t {
    for (std::size_t r = 0; r < ring_count; ++r) {
      if (index >= ring_starts[r] && index < ring_starts[r + 1u]) return r;
    }
    return ring_count;
  };
  const auto same_point = [](const Point2d& a, const Point2d& b) noexcept {
    return a[0] == b[0] && a[1] == b[1];
  };
  std::vector<std::array<std::uint32_t, 3>> pending = triangles;
  std::vector<std::array<std::uint32_t, 3>> result;
  result.reserve(triangles.size());
  while (!pending.empty()) {
    const std::array<std::uint32_t, 3> triangle = pending.back();
    pending.pop_back();
    bool split = false;
    for (int k = 0; k < 3 && !split; ++k) {
      const std::uint32_t from = triangle[static_cast<std::size_t>(k)];
      const std::uint32_t to = triangle[static_cast<std::size_t>((k + 1) % 3)];
      const std::uint32_t apex = triangle[static_cast<std::size_t>((k + 2) % 3)];
      const std::size_t ring = ring_of(from);
      if (ring == ring_count || ring_of(to) != ring) continue;
      const std::uint32_t first = ring_starts[ring];
      const std::size_t size = ring_starts[ring + 1u] - first;
      const auto chain = [&](std::uint32_t start, std::uint32_t end) {
        std::vector<std::uint32_t> points;
        std::size_t i = start - first;
        const std::size_t last = end - first;
        while (true) {
          i = (i + 1u) % size;
          if (i == last) break;
          const std::uint32_t index = first + static_cast<std::uint32_t>(i);
          if (used[index]) {
            points.clear();
            return points;
          }
          points.push_back(index);
        }
        return points;
      };
      std::vector<std::uint32_t> run = chain(from, to);
      std::vector<std::uint32_t> reversed;
      if (run.empty()) {
        reversed = chain(to, from);
        run.swap(reversed);
        if (!run.empty()) std::reverse(run.begin(), run.end());
      }
      if (run.empty()) continue;
      std::vector<std::uint32_t> chain_indices;
      chain_indices.reserve(run.size() + 2u);
      chain_indices.push_back(from);
      for (const std::uint32_t index : run) {
        if (!same_point(ring_points[chain_indices.back()], ring_points[index])) {
          chain_indices.push_back(index);
        }
      }
      if (!same_point(ring_points[chain_indices.back()], ring_points[to])) {
        chain_indices.push_back(to);
      }
      if (chain_indices.size() < 3u) continue;
      for (std::size_t i = 0; i + 1u < chain_indices.size(); ++i) {
        pending.push_back({chain_indices[i], chain_indices[i + 1u], apex});
      }
      split = true;
    }
    if (!split) result.push_back(triangle);
  }
  triangles = std::move(result);
}

// Appends one face's triangles. Both planar and curved faces are triangulated
// from the projected boundary loops only: the mesh is welded and checked for
// closure afterwards, so it must not add interior vertices that a neighbouring
// face would not share.
inline Result<void> curved_boolean_mesh_face(const CurvedBooleanFaceInfo& info,
                                             std::vector<Point3d>& positions,
                                             std::vector<std::array<std::uint32_t, 3>>& indices) {
  std::vector<Point2d> ring_points;
  std::vector<std::uint32_t> ring_starts;
  for (const FaceUvLoop& loop : info.loops) {
    Result<std::vector<Point2d>> ring = curved_boolean_mesh_ring(info, loop);
    if (!ring.has_value()) return ring.error();
    if (ring.value().size() < 3) continue;
    ring_starts.push_back(static_cast<std::uint32_t>(ring_points.size()));
    ring_points.insert(ring_points.end(), ring.value().begin(), ring.value().end());
  }
  if (ring_starts.empty() || ring_starts.front() != 0u) {
    return Error{Errc::invalid_topology, "boolean_solid_curved: a face has no usable outer loop",
                 info.id.index(), 0u};
  }
  const std::uint32_t ring_count = static_cast<std::uint32_t>(ring_points.size());
  ring_starts.push_back(ring_count);

  Polygon2d polygon;
  polygon.vertices = ring_points;
  polygon.ring_starts = ring_starts;
  const Triangulation2 triangulation = triangulate_polygon2(polygon);
  if (!triangulation.ok || triangulation.triangles.empty()) {
    return Error{Errc::numeric_failure,
                 "boolean_solid_curved: a face outline could not be triangulated", info.id.index(),
                 0u};
  }

  const std::uint32_t base = static_cast<std::uint32_t>(positions.size());
  for (const Point2d& uv : ring_points) positions.push_back(face_uv_eval(info.projection, uv));
  std::vector<std::array<std::uint32_t, 3>> triangles = triangulation.triangles;
  curved_boolean_conform_boundary(ring_points, ring_starts, triangles);
  for (const std::array<std::uint32_t, 3>& triangle : triangles) {
    indices.push_back({base + triangle[0], base + triangle[1], base + triangle[2]});
  }
  return {};
}

// Edge-use census of a triangle mesh: a closed (watertight) mesh uses every
// undirected edge exactly twice.
struct CurvedBooleanMeshClosure {
  std::size_t edges = 0;
  std::size_t used_once = 0;
  std::size_t nonmanifold = 0;

  bool closed() const noexcept {
    return edges > 0 && used_once == 0 && nonmanifold == 0;
  }
};

inline CurvedBooleanMeshClosure curved_boolean_mesh_closure(const TriMesh& mesh) noexcept {
  CurvedBooleanMeshClosure closure;
  std::vector<std::uint64_t> keys;
  keys.reserve(mesh.triangles.size() * 3u);
  for (const std::array<std::uint32_t, 3>& triangle : mesh.triangles) {
    const std::uint32_t a = triangle[0];
    const std::uint32_t b = triangle[1];
    const std::uint32_t c = triangle[2];
    if (a >= mesh.positions.size() || b >= mesh.positions.size() || c >= mesh.positions.size()) {
      ++closure.nonmanifold;
      continue;
    }
    if (a == b || b == c || c == a) continue;
    keys.push_back(curved_boolean_edge_key(a, b));
    keys.push_back(curved_boolean_edge_key(b, c));
    keys.push_back(curved_boolean_edge_key(c, a));
  }
  std::sort(keys.begin(), keys.end());
  for (std::size_t i = 0; i < keys.size();) {
    std::size_t next = i + 1;
    while (next < keys.size() && keys[next] == keys[i]) ++next;
    const std::size_t uses = next - i;
    ++closure.edges;
    if (uses == 1) {
      ++closure.used_once;
    } else if (uses > 2) {
      ++closure.nonmanifold;
    }
    i = next;
  }
  return closure;
}

// Merges mesh vertices closer than `weld` into one and drops the triangles that
// collapse onto an edge. Positions keep their first-seen order so the result is
// deterministic.
inline void curved_boolean_mesh_weld(TriMesh& mesh, double weld) {
  if (mesh.positions.empty()) return;
  const double cell = weld > 0.0 ? weld : 1e-12;
  struct CellHash {
    std::size_t operator()(const std::array<long long, 3>& cell_value) const noexcept {
      std::uint64_t hash = 1469598103934665603ull;
      for (int axis = 0; axis < 3; ++axis) {
        const std::uint64_t bits =
            static_cast<std::uint64_t>(cell_value[static_cast<std::size_t>(axis)]);
        hash = (hash ^ bits) * 1099511628211ull;
      }
      return static_cast<std::size_t>(hash);
    }
  };
  std::unordered_map<std::array<long long, 3>, std::vector<std::uint32_t>, CellHash> cells;
  std::vector<std::uint32_t> remap(mesh.positions.size(), 0);
  std::vector<Point3d> kept;
  kept.reserve(mesh.positions.size());
  for (std::size_t i = 0; i < mesh.positions.size(); ++i) {
    const Point3d& point = mesh.positions[i];
    std::array<long long, 3> home{};
    for (int axis = 0; axis < 3; ++axis) {
      home[static_cast<std::size_t>(axis)] =
          static_cast<long long>(std::floor(point[axis] / cell));
    }
    std::uint32_t match = std::numeric_limits<std::uint32_t>::max();
    for (int dx = -1; dx <= 1 && match == std::numeric_limits<std::uint32_t>::max(); ++dx) {
      for (int dy = -1; dy <= 1 && match == std::numeric_limits<std::uint32_t>::max(); ++dy) {
        for (int dz = -1; dz <= 1 && match == std::numeric_limits<std::uint32_t>::max(); ++dz) {
          const std::array<long long, 3> key{home[0] + dx, home[1] + dy, home[2] + dz};
          const auto found = cells.find(key);
          if (found == cells.end()) continue;
          for (const std::uint32_t candidate : found->second) {
            const Point3d& other = kept[candidate];
            const double d0 = point[0] - other[0];
            const double d1 = point[1] - other[1];
            const double d2 = point[2] - other[2];
            if (d0 * d0 + d1 * d1 + d2 * d2 <= weld * weld) {
              match = candidate;
              break;
            }
          }
        }
      }
    }
    if (match != std::numeric_limits<std::uint32_t>::max()) {
      remap[i] = match;
      continue;
    }
    const std::uint32_t index = static_cast<std::uint32_t>(kept.size());
    kept.push_back(point);
    cells[home].push_back(index);
    remap[i] = index;
  }

  std::vector<std::array<std::uint32_t, 3>> triangles;
  triangles.reserve(mesh.triangles.size());
  for (const std::array<std::uint32_t, 3>& triangle : mesh.triangles) {
    if (triangle[0] >= remap.size() || triangle[1] >= remap.size() ||
        triangle[2] >= remap.size()) {
      continue;
    }
    const std::uint32_t a = remap[triangle[0]];
    const std::uint32_t b = remap[triangle[1]];
    const std::uint32_t c = remap[triangle[2]];
    if (a == b || b == c || c == a) continue;
    triangles.push_back({a, b, c});
  }

  mesh.positions = std::move(kept);
  mesh.triangles = std::move(triangles);
  mesh.triangle_face.resize(mesh.triangles.size(), 0u);
}

// Triangulates an operand's faces into one closed mesh for membership tests.
// Full primitives go through `tessellate`, which already welds its vertex pool
// and samples cylinder caps and bands consistently; trimmed operands (open rim
// arcs) are rejected there, so the driver samples the face parameter domains
// itself and welds the result. Either way the mesh must be watertight before it
// is used: classification against an open mesh is meaningless.
inline Result<TriMesh> curved_boolean_solid_mesh(const Brep& brep,
                                                 const std::vector<CurvedBooleanFaceInfo>& infos,
                                                 double tolerance) {
  double scale = 0.0;
  for (const CurvedBooleanFaceInfo& info : infos) {
    for (std::size_t axis = 0; axis < 3; ++axis) {
      scale = std::max(scale, info.bounds.hi[axis] - info.bounds.lo[axis]);
    }
  }
  if (!(scale > 0.0)) scale = 1.0;
  const double weld = std::max(64.0 * tolerance, 1e-9 * scale);

  const TessellationOptions tessellation_options;
  Result<TriMesh> tessellated = tessellate(brep, tessellation_options);
  if (tessellated.has_value() && !tessellated.value().triangles.empty()) {
    TriMesh mesh = std::move(tessellated.value());
    curved_boolean_mesh_weld(mesh, weld);
    if (!mesh.triangles.empty() && curved_boolean_mesh_closure(mesh).closed()) {
      return mesh;
    }
  }

  TriMesh mesh;
  for (const CurvedBooleanFaceInfo& info : infos) {
    const Result<void> status = curved_boolean_mesh_face(info, mesh.positions, mesh.triangles);
    if (!status.has_value()) return status.error();
    mesh.triangle_face.resize(mesh.triangles.size(), info.id.index());
  }
  if (mesh.triangles.empty()) {
    return Error{Errc::invalid_topology,
                 "boolean_solid_curved: an operand has no triangulable face", 0u, 0u};
  }
  curved_boolean_mesh_weld(mesh, weld);
  if (!curved_boolean_mesh_closure(mesh).closed()) {
    return Error{Errc::numeric_failure,
                 "boolean_solid_curved: classification mesh is not watertight", 0u, 0u};
  }
  return mesh;
}


// Turns one intersector curve into the cut chains of one side. `segment.ua` /
// `ub` are the A-side parameters at the segment's two endpoints, `va` / `vb` the
// B-side ones. The generic unwrapping, deduplication, domain-side rejection and
// seam windowing live in trim_domain.hpp; only the boolean-specific re-basing of
// a closed cut that winds once around a periodic axis stays here.
inline std::vector<std::vector<Point2d>> curved_boolean_cut_chains(
    const SsiCurve& curve, bool a_side, const CurvedBooleanFaceInfo& face, double tolerance,
    bool project_from_trace = false) {
  std::vector<Point2d> points;
  points.reserve(curve.segments.size() + 1);
  // The intersector answers in the patch's own parameters, and those need not
  // match the chart the face's loops use: the chart is built from the face
  // normal, so a cap reached with its normal reversed mirrors both axes. The
  // chain is therefore projected from the trace's 3D samples, the same way
  // `face_loops_uv` builds the loops it is clipped against, so both sides of a
  // cut speak one chart. A sample the chart cannot hold is kept in the
  // intersector's parameters: refusing the whole chain there would drop a cut.
  Point2d previous{};
  bool has_previous = false;
  auto push = [&](const Point3d& sample, const std::array<double, 2>& params) {
    if (!project_from_trace) {
      points.push_back(Point2d{params[0], params[1]});
      previous = points.back();
      has_previous = true;
      return;
    }
    const Result<Point2d> uv =
        face_uv_project(face.projection, sample, previous[0], has_previous);
    const Point2d point = uv.has_value() ? uv.value() : Point2d{params[0], params[1]};
    points.push_back(point);
    previous = point;
    has_previous = true;
  };
  for (const SsiSegment& segment : curve.segments) {
    push(segment.a, a_side ? segment.ua : segment.va);
  }
  if (!curve.segments.empty()) {
    const SsiSegment& last = curve.segments.back();
    push(last.b, a_side ? last.ub : last.vb);
  }

  trim_face_unwrap_axis(points, 0, face.projection.periodic_u(), face.u);
  trim_face_unwrap_axis(points, 1, face.projection.periodic_v(), face.v);
  trim_face_dedupe_chain(points, tolerance);
  if (points.size() < 2) return {};

  const TrimFaceDomain domain =
      trim_face_domain_from_ranges(face.projection, face.u, face.v);
  if (trim_face_chain_on_domain_side(points, domain, tolerance)) return {};
  if (!domain.periodic_u && !domain.periodic_v) return {std::move(points)};

  // A closed cut that winds once around a periodic axis is re-expressed as a
  // single chain whose ends land exactly on the two seam edges: the intersector
  // answers in its own period ([-pi, pi] for a cylinder, (-pi, pi] on a torus),
  // which is offset from the face's seam by an arbitrary number of turns. The
  // chain is rotated to start on the low seam edge and end on the high one, so
  // both ends are boundary points and the cut closes over the seam instead of
  // through the middle of the face.
  for (const int axis : {0, 1}) {
    const bool periodic = axis == 0 ? domain.periodic_u : domain.periodic_v;
    if (!periodic || !curve.closed) continue;
    const int other = 1 - axis;
    const double base = domain.bounds[2 * static_cast<std::size_t>(axis)];
    const double high = domain.bounds[2 * static_cast<std::size_t>(axis) + 1];
    const double period = high - base;
    const double winding = points.back()[axis] - points.front()[axis];
    if (!(std::fabs(winding) > 0.5 * period)) continue;
    const bool forward = winding > 0.0;
    bool monotone = true;
    for (std::size_t i = 1; i < points.size(); ++i) {
      const double delta = points[i][axis] - points[i - 1][axis];
      if (forward ? delta < -tolerance : delta > tolerance) {
        monotone = false;
        break;
      }
    }
    const double span = std::fabs(winding);
    if (!monotone || !(span <= period + 64.0 * tolerance)) continue;
    if (!forward) std::reverse(points.begin(), points.end());
    const double start = points.front()[axis];
    const double seam = base + std::ceil((start - base) / period - 1e-12) * period;
    double crossing_other = points.front()[other];
    std::size_t after = points.size();
    for (std::size_t i = 1; i < points.size(); ++i) {
      const double low = points[i - 1][axis];
      const double next = points[i][axis];
      if (next < seam) continue;
      const double length = next - low;
      const double t = length > 0.0 ? (seam - low) / length : 0.0;
      crossing_other = points[i - 1][other] + t * (points[i][other] - points[i - 1][other]);
      after = i;
      break;
    }
    if (after >= points.size()) continue;
    const auto point_at = [axis, other](double along, double across) {
      Point2d point{};
      point[axis] = along;
      point[other] = across;
      return point;
    };
    // Re-order the lap so it starts at the seam: the samples after the crossing
    // come first, the samples before it follow shifted by one turn.
    std::vector<Point2d> chain;
    chain.reserve(points.size() + 2);
    chain.push_back(point_at(base, crossing_other));
    for (std::size_t step = 0; step < points.size(); ++step) {
      const std::size_t i = (after + step) % points.size();
      double along = points[i][axis] + (i < after ? period : 0.0);
      along = base + (along - seam);
      if (along >= high - tolerance) continue;
      if (along <= base + tolerance) continue;
      const Point2d candidate = point_at(along, points[i][other]);
      const double du = candidate[0] - chain.back()[0];
      const double dv = candidate[1] - chain.back()[1];
      if (du * du + dv * dv <= tolerance * tolerance) continue;
      chain.push_back(candidate);
    }
    chain.push_back(point_at(high, crossing_other));
    return trim_face_window_polyline(chain, domain, tolerance, true);
  }
  return trim_face_window_polyline(points, domain, tolerance, true);
}

// A closed cut that crosses a periodic seam becomes a single closed rim on the
// periodic face, running from the seam crossing at u = base to the same point
// at u = base + 2 pi. The other face carries the same rim without a seam, so
// its chain has to be re-based onto that crossing point: both faces then share
// one closed edge used twice, instead of two self-loops that never meet.
inline bool curved_boolean_rebase_closed_chain(std::vector<Point2d>& chain, const Point3d& start,
                                               const FaceUvProjection& projection,
                                               double tolerance) {
  if (chain.size() < 5) return false;
  const std::size_t count = chain.size() - 1;
  std::vector<Point3d> points;
  points.reserve(chain.size());
  for (const Point2d& uv : chain) {
    const Result<Point3d> point = face_uv_eval(projection, uv);
    if (!point.has_value()) return false;
    points.push_back(point.value());
  }
  double best = std::numeric_limits<double>::infinity();
  std::size_t segment = count;
  double fraction = 0.0;
  for (std::size_t i = 0; i < count; ++i) {
    const Point3d& begin = points[i];
    const Point3d& end = points[(i + 1) % count];
    const Vec3d span = end - begin;
    const double length2 = dot(span, span);
    double t = 0.0;
    if (length2 > 0.0) {
      t = dot(start - begin, span) / length2;
      t = std::min(1.0, std::max(0.0, t));
    }
    const Vec3d offset = (begin + span * t) - start;
    const double distance = std::sqrt(dot(offset, offset));
    if (distance < best) {
      best = distance;
      segment = i;
      fraction = t;
    }
  }
  if (segment >= count) return false;
  // The seam point sits on the rim arc between two samples, so it is only
  // within a chord's sag of the closed polyline: require it to be closer than
  // half the longest chord, which keeps a stray point from being inserted.
  double chord = 0.0;
  for (std::size_t i = 0; i < count; ++i) {
    const Vec3d span = points[(i + 1) % count] - points[i];
    chord = std::max(chord, std::sqrt(dot(span, span)));
  }
  if (!(best <= 0.5 * chord)) return false;
  const Result<Point2d> seam = face_uv_project(projection, start, chain[segment][0], true);
  if (!seam.has_value()) return false;
  const Result<Point3d> seam_point = face_uv_eval(projection, seam.value());
  if (!seam_point.has_value()) return false;
  const Vec3d seam_offset = seam_point.value() - start;
  const double seam_distance = std::sqrt(dot(seam_offset, seam_offset));
  const double start_scale = 1.0 + std::sqrt(start[0] * start[0] + start[1] * start[1] +
                                            start[2] * start[2]);
  // A NURBS chart is inverted numerically, so the projected seam point can sit
  // a trace chord error off the periodic side's interpolation. Bound that gap
  // by the weld slack the assembler already accepts between the two copies,
  // not by the far tighter rounding allowance analytic pairs achieve.
  const double seam_limit = std::max(1e-6 * start_scale, 64.0 * tolerance);
  if (!(seam_distance <= seam_limit)) return false;
  const std::size_t last_step = fraction <= 1e-12 ? count - 1 : count;
  std::vector<Point2d> rebased;
  rebased.reserve(last_step + 2);
  rebased.push_back(seam.value());
  for (std::size_t step = 1; step <= last_step; ++step) {
    Point2d point = chain[(segment + step) % count];
    if (projection.periodic_u()) point[0] = face_uv_unwrap(point[0], rebased.back()[0]);
    rebased.push_back(point);
  }
  rebased.push_back(seam.value());
  std::vector<Point2d> cleaned;
  cleaned.reserve(rebased.size());
  for (const Point2d& point : rebased) {
    if (!cleaned.empty()) {
      const double du = point[0] - cleaned.back()[0];
      const double dv = point[1] - cleaned.back()[1];
      if (du * du + dv * dv <= tolerance * tolerance) continue;
    }
    cleaned.push_back(point);
  }
  if (cleaned.size() < 4) return false;
  const double du = cleaned.back()[0] - cleaned.front()[0];
  const double dv = cleaned.back()[1] - cleaned.front()[1];
  if (du * du + dv * dv > tolerance * tolerance) cleaned.push_back(cleaned.front());
  chain = std::move(cleaned);
  return true;
}

// A closed cut re-expressed by `curved_boolean_cut_chains` starts at a seam
// crossing that is interpolated in uv between the two samples straddling the
// seam. The cut is sampled to the intersector's chord budget, so on an oblique
// torus/plane cut that interpolation can miss the plane by a chord sag. Re-basing
// the partner chain onto it then welds two different rims and the assembly
// rejects the result as touching itself along an edge. Both surfaces are
// analytic, so the crossing is solved on the seam meridian `u = seam[0]`: the
// plane has an isolated root there, and Newton iteration from the interpolated v
// finds it to `tolerance`. The crossing that is already on the plane is left
// bit-identical (exact families keep their exact behaviour), the iteration is
// capped at 32 steps, and a non-converged or out-of-tolerance result is reported
// as a failure instead of being snapped.
inline bool curved_boolean_refine_torus_seam(Point2d& seam, const Torus3& torus,
                                             const Plane3& plane, double tolerance) {
  const double u = seam[0];
  double v = seam[1];
  if (!std::isfinite(u) || !std::isfinite(v)) return false;
  const double normal_length = std::sqrt(dot(plane.normal, plane.normal));
  if (!(normal_length > 0.0) || !std::isfinite(normal_length)) return false;
  const auto residual = [&torus, &plane, u](double value) {
    return plane.signed_distance(torus.eval(u, value));
  };
  double offset = residual(v);
  if (!(std::abs(offset) > 1e-12 * (1.0 + std::abs(v)))) return false;
  bool converged = false;
  for (int iteration = 0; iteration < 32; ++iteration) {
    const double slope = dot(plane.normal, torus.dv(u, v)) / normal_length;
    if (!(std::abs(slope) > 1e-12)) return false;
    const double step = offset / slope;
    v -= step;
    if (!std::isfinite(v)) return false;
    offset = residual(v);
    if (std::abs(step) <= 1e-15 * (1.0 + std::abs(v))) {
      converged = true;
      break;
    }
  }
  if (!converged || !(std::abs(offset) <= tolerance)) return false;
  // The seam meridian is canonical in [0, 2*pi); a Newton step can leave the
  // canonical window by one turn, and the rebase below assumes that window.
  if (v < 0.0) {
    v += kCurvedBooleanTwoPi;
  } else if (v >= kCurvedBooleanTwoPi) {
    v -= kCurvedBooleanTwoPi;
  }
  seam[1] = v;
  return true;
}

// Finds the point where the 3D segment p0 -> p1 leaves the trimmed region of a
// face: a boundary arc contributes its exact circle crossing, a straight
// boundary edge a segment-to-segment contact. When the cut lies on a known
// circle, a straight boundary edge is intersected with that circle exactly: the
// chord between two samples lands inside the circle by the sagitta, which is far
// above the assembly weld and would leave the two faces' rims subdivided
// differently. The crossing nearest the middle of the segment wins, so a chain
// vertex that grazes the boundary is treated as a single crossing.
inline Result<Point3d> curved_boolean_boundary_crossing(const CurvedBooleanFaceInfo& face,
                                                        const Point3d& p0, const Point3d& p1,
                                                        const CircleCurve3* curve,
                                                        const Point3d* prefer,
                                                        double tolerance) {
  Point3d best;
  double best_score = std::numeric_limits<double>::infinity();
  bool found = false;
  const auto consider = [&](const Point3d& point) {
    const Vec3d span = p1 - p0;
    const double length2 = dot(span, span);
    double score = 0.5;
    if (prefer != nullptr) {
      const Vec3d gap = point - *prefer;
      const double distance = std::sqrt(dot(gap, gap));
      if (distance > 1e-4 * (1.0 + std::sqrt(length2))) return;
      score = distance;
    } else {
      if (length2 > 0.0) score = std::abs(dot(point - p0, span) / length2 - 0.5);
    }
    if (score < best_score) {
      best_score = score;
      best = point;
      found = true;
    }
  };
  for (const FaceUvLoop& loop : face.loops) {
    const std::size_t count = loop.points.size();
    for (std::size_t i = 0; i < count; ++i) {
      const std::size_t next = (i + 1) % count;
      if (i < loop.arcs.size() && loop.arcs[i].has_value()) {
        const FaceUvArcRef& ref = *loop.arcs[i];
        for (const TrimFaceCircleHit& hit : trim_face_circle_hits(ref.circle, p0, p1, tolerance)) {
          double offset = hit.t - ref.t0;
          while (offset > kCurvedBooleanPi) offset -= kCurvedBooleanTwoPi;
          while (offset < -kCurvedBooleanPi) offset += kCurvedBooleanTwoPi;
          const double lower = std::min(0.0, ref.t1 - ref.t0);
          const double upper = std::max(0.0, ref.t1 - ref.t0);
          if (offset < lower - tolerance || offset > upper + tolerance) continue;
          consider(hit.point);
        }
        continue;
      }
      const Result<Point3d> begin = face_uv_eval(face.projection, loop.points[i]);
      const Result<Point3d> end = face_uv_eval(face.projection, loop.points[next]);
      if (!begin.has_value() || !end.has_value()) continue;
      if (curve != nullptr) {
        const Vec3d normal = [&]() {
          const Vec3d raw = cross(curve->x_axis, curve->y_axis);
          const double length = std::sqrt(dot(raw, raw));
          if (!(length > 0.0)) return raw;
          return Vec3d{raw[0] / length, raw[1] / length, raw[2] / length};
        }();
        const auto in_plane = [&](const Point3d& point) {
          const double offset = dot(point - curve->center, normal);
          return Point3d{point[0] - normal[0] * offset, point[1] - normal[1] * offset,
                         point[2] - normal[2] * offset};
        };
        const Point3d plane_begin = in_plane(begin.value());
        const Point3d plane_end = in_plane(end.value());
        const Vec3d edge = plane_end - plane_begin;
        const Vec3d offset = plane_begin - curve->center;
        const double a = dot(edge, edge);
        if (a > 1e-30) {
          const double b = 2.0 * dot(offset, edge);
          const double c = dot(offset, offset) - curve->radius * curve->radius;
          const double discriminant = b * b - 4.0 * a * c;
          if (discriminant >= 0.0) {
            const double root = std::sqrt(discriminant);
            for (const double t : {(-b - root) / (2.0 * a), (-b + root) / (2.0 * a)}) {
              if (t < -1e-12 || t > 1.0 + 1e-12) continue;
              consider(Point3d{plane_begin[0] + edge[0] * t, plane_begin[1] + edge[1] * t,
                               plane_begin[2] + edge[2] * t});
            }
          }
        }
        continue;
      }
      const Vec3d cut = p1 - p0;
      const Vec3d edge = end.value() - begin.value();
      const Vec3d offset = p0 - begin.value();
      const double cut2 = dot(cut, cut);
      const double edge2 = dot(edge, edge);
      const double mixed = dot(cut, edge);
      const double denom = cut2 * edge2 - mixed * mixed;
      double cut_t = 0.0;
      double edge_t = 0.0;
      if (denom > 1e-24) {
        cut_t = (mixed * dot(edge, offset) - edge2 * dot(cut, offset)) / denom;
        edge_t = (cut2 * dot(edge, offset) - mixed * dot(cut, offset)) / denom;
      }
      cut_t = std::min(1.0, std::max(0.0, cut_t));
      edge_t = std::min(1.0, std::max(0.0, edge_t));
      const Point3d cut_point = p0 + cut * cut_t;
      const Point3d edge_point = begin.value() + edge * edge_t;
      const Vec3d gap = cut_point - edge_point;
      if (std::sqrt(dot(gap, gap)) <= tolerance) {
        consider(Point3d{(cut_point[0] + edge_point[0]) * 0.5, (cut_point[1] + edge_point[1]) * 0.5,
                         (cut_point[2] + edge_point[2]) * 0.5});
      }
    }
  }
  if (!found) {
    return Error{Errc::numeric_failure,
                 "boolean_solid_curved: a cut leaves an operand face without crossing its boundary",
                 0u, 0u};
  }
  return best;
}

// The distance from `point` to `circle`: the in-plane radial gap and the
// out-of-plane offset combined, so it is zero exactly on the circle.
inline double curved_boolean_circle_distance(const CircleCurve3& circle, const Point3d& point) {
  const auto unit_axis = [](const Vec3d& axis) {
    const double length = std::sqrt(dot(axis, axis));
    if (!(length > 0.0)) return Vec3d{1.0, 0.0, 0.0};
    return Vec3d{axis[0] / length, axis[1] / length, axis[2] / length};
  };
  const Vec3d x_axis = unit_axis(circle.x_axis);
  const Vec3d y_axis = unit_axis(circle.y_axis);
  const Vec3d normal = unit_axis(cross(x_axis, y_axis));
  const Vec3d offset = point - circle.center;
  const double out_of_plane = dot(offset, normal);
  const Vec3d in_plane = offset - normal * out_of_plane;
  const double radial = std::sqrt(dot(in_plane, in_plane)) - circle.radius;
  return std::sqrt(radial * radial + out_of_plane * out_of_plane);
}

// The traced cut chain lies on the intersection curve, so three well separated
// samples recover that circle to rounding error whenever the intersection
// really is one. A chain that does not fit a circle within the slack reports no
// circle and the corner refinement keeps the surface residual instead.
inline Result<CircleCurve3> curved_boolean_chain_circle(const CurvedBooleanFaceInfo& face,
                                                        const std::vector<Point2d>& chain,
                                                        double tolerance) {
  const auto reject = [](const char* message) {
    return Result<CircleCurve3>{Error{Errc::numeric_failure, message, 0u, 0u}};
  };
  if (chain.size() < 3) {
    return reject("boolean_solid_curved: a cut chain has too few samples to fit a circle");
  }
  const auto unit_axis = [](const Vec3d& axis) {
    const double length = std::sqrt(dot(axis, axis));
    if (!(length > 0.0)) return Vec3d{1.0, 0.0, 0.0};
    return Vec3d{axis[0] / length, axis[1] / length, axis[2] / length};
  };
  const std::size_t last = chain.size() - 1;
  const std::size_t middle = last / 2;
  const Result<Point3d> p0 = face_uv_eval(face.projection, chain[0]);
  const Result<Point3d> p1 = face_uv_eval(face.projection, chain[middle]);
  const Result<Point3d> p2 = face_uv_eval(face.projection, chain[last]);
  if (!p0.has_value() || !p1.has_value() || !p2.has_value()) {
    return reject("boolean_solid_curved: a cut chain sample has no surface point");
  }
  const Vec3d a = p1.value() - p0.value();
  const Vec3d b = p2.value() - p0.value();
  const double a_length = std::sqrt(dot(a, a));
  if (!(a_length > 0.0)) {
    return reject("boolean_solid_curved: a cut chain is too short to fit a circle");
  }
  const Vec3d x_axis = unit_axis(a);
  const Vec3d normal = unit_axis(cross(a, b));
  const Vec3d y_axis = unit_axis(cross(normal, x_axis));
  const double bx = dot(b, x_axis);
  const double by = dot(b, y_axis);
  if (!(std::fabs(by) > 0.0)) {
    return reject("boolean_solid_curved: a cut chain is straight and has no circle");
  }
  // In the (x_axis, y_axis) plane the three samples are (0, 0), (a_length, 0)
  // and (bx, by), so their circumcentre is the circle's centre.
  const double centre_x = 0.5 * a_length;
  const double centre_y = (bx * bx + by * by - a_length * bx) / (2.0 * by);
  const double radius = std::sqrt(centre_x * centre_x + centre_y * centre_y);
  CircleCurve3 circle{};
  circle.center = Point3d{p0.value()[0] + x_axis[0] * centre_x + y_axis[0] * centre_y,
                          p0.value()[1] + x_axis[1] * centre_x + y_axis[1] * centre_y,
                          p0.value()[2] + x_axis[2] * centre_x + y_axis[2] * centre_y};
  circle.x_axis = x_axis;
  circle.y_axis = y_axis;
  circle.radius = radius;
  if (!circle.is_valid()) {
    return reject("boolean_solid_curved: a cut chain does not fit a circle");
  }
  const double slack = std::max(8.0 * tolerance, 1e-9);
  for (const Point2d& sample_uv : chain) {
    const Result<Point3d> sample = face_uv_eval(face.projection, sample_uv);
    if (!sample.has_value()) {
      return reject("boolean_solid_curved: a cut chain sample has no surface point");
    }
    if (!(curved_boolean_circle_distance(circle, sample.value()) <= slack)) {
      return reject("boolean_solid_curved: a cut chain does not fit a circle");
    }
  }
  return circle;
}
// The distance from `point` to the surface of `face`: zero when the point lies
// on it. The projection runs with the caller's slack because a corner reached
// from the other operand's boundary sits a chord error off this surface.
inline double curved_boolean_surface_residual(const CurvedBooleanFaceInfo& face,
                                              const Point3d& point, double tolerance) {
  FaceUvProjection lax = face.projection;
  lax.tolerance = tolerance;
  const Result<Point2d> uv = face_uv_project(lax, point, 0.0, true);
  if (!uv.has_value()) return std::numeric_limits<double>::infinity();
  const Result<Point3d> on_surface = face_uv_eval(face.projection, uv.value());
  if (!on_surface.has_value()) return std::numeric_limits<double>::infinity();
  const Vec3d gap = on_surface.value() - point;
  return std::sqrt(dot(gap, gap));
}

// A corner where a cut leaves the region is the point where one operand's
// boundary circle meets the other operand's surface. The traced chain only
// approximates that point: its own chord error moves the crossing along the
// boundary, and a NURBS partner offers no analytic circle to intersect. Land
// the corner on the surface by walking the boundary circle, so both operands
// compute the same three-dimensional point no matter which side of the pair
// they are.
inline Result<Point3d> curved_boolean_boundary_corner(const CurvedBooleanFaceInfo& boundary_face,
                                                     const CurvedBooleanFaceInfo& surface_face,
                                                     const CircleCurve3* cut_circle,
                                                     const Point3d& point, double tolerance) {
  const FaceUvArcRef* arc_ref = nullptr;
  double arc_offset = std::numeric_limits<double>::infinity();
  for (const FaceUvLoop& loop : boundary_face.loops) {
    for (const std::optional<FaceUvArcRef>& arc : loop.arcs) {
      if (!arc.has_value()) continue;
      const Vec3d radial = point - arc->circle.center;
      const double offset = std::fabs(std::sqrt(dot(radial, radial)) - arc->circle.radius);
      if (!(offset < arc_offset)) continue;
      arc_offset = offset;
      arc_ref = &*arc;
    }
  }
  if (arc_ref == nullptr || !(arc_offset <= tolerance)) {
    return Error{Errc::numeric_failure,
                 "boolean_solid_curved: a cut corner is not on a boundary circle", 0u, 0u};
  }
  const CircleCurve3& circle = arc_ref->circle;
  const auto unit = [](const Vec3d& axis) {
    const double length = std::sqrt(dot(axis, axis));
    if (!(length > 0.0)) return Vec3d{1.0, 0.0, 0.0};
    return Vec3d{axis[0] / length, axis[1] / length, axis[2] / length};
  };
  const Vec3d x_axis = unit(circle.x_axis);
  const Vec3d y_axis = unit(circle.y_axis);
  const auto at = [&](double angle) {
    const double cosine = std::cos(angle);
    const double sine = std::sin(angle);
    return Point3d{circle.center[0] + circle.radius * (x_axis[0] * cosine + y_axis[0] * sine),
                   circle.center[1] + circle.radius * (x_axis[1] * cosine + y_axis[1] * sine),
                   circle.center[2] + circle.radius * (x_axis[2] * cosine + y_axis[2] * sine)};
  };
  const auto objective = [&](const Point3d& candidate) {
    if (cut_circle != nullptr) return curved_boolean_circle_distance(*cut_circle, candidate);
    return curved_boolean_surface_residual(surface_face, candidate, tolerance);
  };
  const double center = face_uv_circle_angle(circle, point);
  double low = center - std::max(1e-3, 16.0 * tolerance / std::max(circle.radius, 1e-12));
  double high = center + std::max(1e-3, 16.0 * tolerance / std::max(circle.radius, 1e-12));
  constexpr int kSteps = 72;
  const double ratio = 0.5 * (std::sqrt(5.0) - 1.0);
  for (int step = 0; step < kSteps; ++step) {
    const double first = high - ratio * (high - low);
    const double second = low + ratio * (high - low);
    if (objective(at(first)) <= objective(at(second))) {
      high = second;
    } else {
      low = first;
    }
  }
  const double angle = 0.5 * (low + high);
  const double residual = curved_boolean_surface_residual(surface_face, at(angle), tolerance);
  if (!(residual <= std::max(8.0 * tolerance, 1e-9))) {
    return Error{Errc::numeric_failure,
                 "boolean_solid_curved: a cut corner did not land on the other operand", 0u, 0u};
  }
  return at(angle);
}

// The region of a face in its own parameter chart. A seam-only face stores a
// zero-area seam slit, so membership must be tested against the synthesized
// rectangle instead (the caller's cut can only cross that rectangle).
inline std::vector<std::vector<Point2d>> curved_boolean_region_loops(
    const CurvedBooleanFaceInfo& info) {
  std::vector<std::vector<Point2d>> loops;
  if (info.synthetic_domain) {
    const double u_lo = info.synthetic_boundary[0];
    const double v_lo = info.synthetic_boundary[1];
    const double u_hi = info.synthetic_boundary[2];
    const double v_hi = info.synthetic_boundary[3];
    loops.push_back({Point2d{u_lo, v_lo}, Point2d{u_hi, v_lo}, Point2d{u_hi, v_hi},
                     Point2d{u_lo, v_hi}});
    return loops;
  }
  loops.reserve(info.loops.size());
  for (const FaceUvLoop& loop : info.loops) loops.push_back(loop.points);
  return loops;
}

// Keeps the part of a cut that lies inside both trimmed regions. The cut is the
// segment intersection of the two surfaces, so it is only a real edge of the
// result where it runs over both faces; the parameterizations are clipped at
// the exact boundary crossing so both faces meet in the same three-dimensional
// vertex.
inline std::vector<std::vector<Point2d>> curved_boolean_clip_pair(
    const CurvedBooleanFaceInfo& face, const std::vector<Point2d>& chain,
    const CurvedBooleanFaceInfo& other, const CircleCurve3* curve, double tolerance) {
  const std::size_t count = chain.size();
  if (count < 2) return {};
  const std::vector<std::vector<Point2d>> loops = curved_boolean_region_loops(face);
  const std::vector<std::vector<Point2d>> other_loops =
      curved_boolean_region_loops(other);

  std::vector<Point3d> points;
  points.reserve(count);
  for (const Point2d& uv : chain) {
    const Result<Point3d> point = face_uv_eval(face.projection, uv);
    if (!point.has_value()) return {chain};
    points.push_back(point.value());
  }
  std::vector<bool> inside(count, false);
  std::vector<bool> own_flags(count, false);
  bool all_inside = true;
  double other_u_hint = chain.front()[0];
  for (std::size_t i = 0; i < count; ++i) {
    const bool own = trim_face_uv_inside(loops, chain[i], tolerance);
    bool foreign = false;
    const Result<Point2d> project =
        face_uv_project(other.projection, points[i], other_u_hint, true);
    if (project.has_value()) {
      other_u_hint = project.value()[0];
      Point2d foreign_uv = project.value();
      if (other.projection.periodic_u()) {
        foreign_uv[0] =
            trim_face_wrap_periodic(foreign_uv[0], other.u[0], other.u[1] - other.u[0]);
      }
      if (other.projection.periodic_v()) {
        foreign_uv[1] =
            trim_face_wrap_periodic(foreign_uv[1], other.v[0], other.v[1] - other.v[0]);
      }
      foreign = trim_face_uv_inside(other_loops, foreign_uv, tolerance);
    }
    own_flags[i] = own;
    inside[i] = own && foreign;
    if (!inside[i]) all_inside = false;
  }
  const double diagonal_u = face.u[1] - face.u[0];
  const double diagonal_v = face.v[1] - face.v[0];
  const double junction_tol =
      std::max(64.0 * tolerance,
               1e-5 * std::sqrt(diagonal_u * diagonal_u + diagonal_v * diagonal_v));
  std::vector<std::vector<Point2d>> pieces;
  if (all_inside) {
    pieces.push_back(chain);
  } else {
  std::vector<Point2d> clipped;
  const auto flush = [&]() {
    if (clipped.size() >= 2) pieces.push_back(std::move(clipped));
    clipped.clear();
  };
  const auto append = [&](const Point2d& point) {
    if (!clipped.empty()) {
      const double du = point[0] - clipped.back()[0];
      const double dv = point[1] - clipped.back()[1];
      if (du * du + dv * dv <= tolerance * tolerance) return;
    }
    clipped.push_back(point);
  };
  // The outside end left the region through one of the two boundaries, and
  // the flag that rejected it names the boundary the cut really crosses.
  // Trying the face's own boundary first answers with its parameter corner
  // whenever the chain starts exactly on that boundary.
  const auto crossing = [&](std::size_t from, std::size_t to) {
    const std::size_t outside = inside[from] ? to : from;
    const Result<Point3d> own_cross = curved_boolean_boundary_crossing(
        face, points[from], points[to], curve, nullptr, tolerance);
    const Result<Point3d> other_cross = curved_boolean_boundary_crossing(
        other, points[from], points[to], curve, nullptr, tolerance);
    // Only a NURBS pair needs the crossing to come from the face that rejected
    // the sample: its chorded chart is what made the corner inexact in the first
    // place. An analytic pair crosses both charts exactly, so it keeps the
    // long-standing order (own boundary first) and its corners stay identical.
    const bool flag_aware = std::get_if<NurbsSurface>(face.surface) != nullptr ||
                            std::get_if<NurbsSurface>(other.surface) != nullptr;
    const bool prefer_other = flag_aware && own_flags[outside];
    const Result<Point3d>& preferred = prefer_other ? other_cross : own_cross;
    const Result<Point3d>& fallback = prefer_other ? own_cross : other_cross;
    for (const Result<Point3d>* candidate : {&preferred, &fallback}) {
      if (!candidate->has_value()) continue;
      const Result<Point2d> uv =
          face_uv_project(face.projection, candidate->value(), chain[from][0], true);
      if (uv.has_value()) return uv.value();
      // A crossing on the other face's boundary can sit a chord deviation off
      // this surface, too far for the exact projection to accept. The closest
      // point on this face is what the cut has to meet, so retry with the slack
      // the junction snapping below already allows: the crossing is a legitimate
      // boundary point of the other face, and the residual is the traced chain's
      // chord error, not a projection disagreement.
      FaceUvProjection lax = face.projection;
      lax.tolerance = junction_tol;
      const Result<Point2d> closest =
          face_uv_project(lax, candidate->value(), chain[from][0], true);
      if (closest.has_value()) return closest.value();
      const Vec3d edge = points[to] - points[from];
      const double length2 = dot(edge, edge);
      if (!(length2 > 0.0)) continue;
      const double along = dot(candidate->value() - points[from], edge) / length2;
      const double t = std::min(std::max(along, 0.0), 1.0);
      return Point2d{chain[from][0] + t * (chain[to][0] - chain[from][0]),
                     chain[from][1] + t * (chain[to][1] - chain[from][1])};
    }
    return Point2d{(chain[from][0] + chain[to][0]) * 0.5, (chain[from][1] + chain[to][1]) * 0.5};
  };
  for (std::size_t i = 0; i + 1 < count; ++i) {
    const bool a = inside[i];
    const bool b = inside[i + 1];
    if (a && b) {
      append(chain[i]);
      append(chain[i + 1]);
      continue;
    }
    if (!a && !b) {
      flush();
      continue;
    }
    const Point2d edge = crossing(i, i + 1);
    if (a) {
      append(chain[i]);
      append(edge);
      flush();
    } else {
      flush();
      append(edge);
      append(chain[i + 1]);
    }
  }
  flush();
  }
  // `trim_face_uv_inside` counts a sample within `tolerance` of a ring as
  // inside so that a point on the boundary belongs to the face. A cut that
  // only grazes a trimmed region - a line tangent to a circular trim whose
  // samples sit in that band - then forms a short piece whose every vertex is
  // inside only through the tolerance. It is not an interior cut and the
  // splitter would reject its open ends. Keep only pieces with a vertex
  // strictly inside both regions by ring parity.
  if (!pieces.empty()) {
    const auto strict_inside = [](const std::vector<std::vector<Point2d>>& rings,
                                  const Point2d& uv) {
      bool inside = false;
      for (const std::vector<Point2d>& ring : rings) {
        if (face_query_point_in_ring(ring, uv)) inside = !inside;
      }
      return inside;
    };
    std::vector<std::vector<Point2d>> interior_pieces;
    interior_pieces.reserve(pieces.size());
    for (std::vector<Point2d>& piece : pieces) {
      bool interior = false;
      for (const Point2d& uv : piece) {
        if (!strict_inside(loops, uv)) continue;
        const Result<Point3d> point = face_uv_eval(face.projection, uv);
        if (!point.has_value()) continue;
        const Result<Point2d> project =
            face_uv_project(other.projection, point.value(), uv[0], true);
        if (!project.has_value()) continue;
        Point2d foreign_uv = project.value();
        if (other.projection.periodic_u()) {
          foreign_uv[0] = trim_face_wrap_periodic(foreign_uv[0], other.u[0],
                                                  other.u[1] - other.u[0]);
        }
        if (other.projection.periodic_v()) {
          foreign_uv[1] = trim_face_wrap_periodic(foreign_uv[1], other.v[0],
                                                  other.v[1] - other.v[0]);
        }
        if (strict_inside(other_loops, foreign_uv)) {
          interior = true;
          break;
        }
      }
      if (interior) interior_pieces.push_back(std::move(piece));
    }
    pieces.swap(interior_pieces);
  }
  // The intersector traces within the surfaces' parameter rectangles, so an end
  // of the clipped chain can sit a few micro-units inside the true boundary
  // crossing. When the cut lies on a known circle, both faces snap their open
  // ends onto the exact circle-boundary crossing: otherwise one face heals its
  // rim into an arc while the other keeps a chord, and the assembler cannot pair
  // the two subdivisions.
  for (std::vector<Point2d>& piece : pieces) {
    if (piece.size() < 2) continue;
    for (const int end : {0, 1}) {
      const std::size_t index = end == 0 ? 0 : piece.size() - 1;
      const std::size_t neighbor = end == 0 ? 1 : piece.size() - 2;
      const Result<Point3d> tip = face_uv_eval(face.projection, piece[index]);
      const Result<Point3d> next = face_uv_eval(face.projection, piece[neighbor]);
      if (!tip.has_value() || !next.has_value()) continue;
      Result<Point3d> hit = curved_boolean_boundary_crossing(face, next.value(), tip.value(),
                                                             curve, &tip.value(), tolerance);
      if (!hit.has_value()) {
        hit = curved_boolean_boundary_crossing(other, next.value(), tip.value(), curve,
                                               &tip.value(), tolerance);
      }
      // An analytic pair crosses exactly in both parameterizations, so its
      // traced crossing already is the shared corner and is the only corner it
      // may use: moving it would part the two faces by the chord error of
      // whichever trace is coarser. A NURBS patch is different - its parameters
      // are not orthogonal to its chords, so the traced crossing can sit a
      // junction slack away from the true corner, and skipping the refinement
      // there would leave this face healing a chord where the partner heals an
      // arc.
      const bool nurbs_pair = std::get_if<NurbsSurface>(face.surface) != nullptr ||
                              std::get_if<NurbsSurface>(other.surface) != nullptr;
      if (!nurbs_pair) {
        if (!hit.has_value()) continue;
        const Vec3d gap = hit.value() - tip.value();
        if (!(std::sqrt(dot(gap, gap)) <= junction_tol)) continue;
      }
      // The crossing is only as exact as the traced chord, so the corner is not
      // yet the same point the partner face computes. Resolve it as the boundary
      // circle meeting the other surface: whichever face owns the circle, both
      // sides then land on one exact point.
      Point3d corner = hit.has_value() ? hit.value() : tip.value();
      if (nurbs_pair) {
        const double slack = std::max(64.0 * tolerance,
                                      1e-5 * std::sqrt(diagonal_u * diagonal_u +
                                                       diagonal_v * diagonal_v));
        const Result<CircleCurve3> fitted = curved_boolean_chain_circle(face, chain, tolerance);
        const CircleCurve3* cut_circle = fitted.has_value() ? &fitted.value() : nullptr;
        const Result<Point3d> refined =
            curved_boolean_boundary_corner(face, other, cut_circle, corner, slack);
        if (refined.has_value()) {
          corner = refined.value();
        } else {
          const Result<Point3d> partner =
              curved_boolean_boundary_corner(other, face, cut_circle, corner, slack);
          if (partner.has_value()) corner = partner.value();
        }
      }
      const Result<Point2d> projected =
          face_uv_project(face.projection, corner, piece[index][0], true);
      if (projected.has_value()) piece[index] = projected.value();
    }
  }
  // Without a previous-azimuth hint the intersector and `face_uv_project`
  // report a periodic coordinate in (-pi, pi]; with a hint the projection
  // returns the unwrapped coordinate instead. Either way the face's own window
  // is [u_lo, u_lo + 2*pi], and a chain that reaches the splitter with a
  // periodic coordinate below its window reads as "outside the face" there, so
  // the splitter trims its end and tears the ring it should close. Wrapping
  // every periodic sample into the window and splitting at each seam keeps
  // every piece inside the window with its ends exactly on the seam edges.
  if (face.projection.periodic_u() || face.projection.periodic_v()) {
    const TrimFaceDomain domain =
        trim_face_domain_from_ranges(face.projection, face.u, face.v);
    std::vector<std::vector<Point2d>> windowed;
    windowed.reserve(pieces.size());
    for (const std::vector<Point2d>& piece : pieces) {
      if (piece.size() < 2) continue;
      for (std::vector<Point2d>& run : trim_face_window_polyline(piece, domain, tolerance, true)) {
        windowed.push_back(std::move(run));
      }
    }
    pieces.swap(windowed);
  }
  return pieces;
}

// Appends the cut when it spans at least the tolerance, and reports whether it
// did.
inline bool curved_boolean_push_cut(std::vector<FaceCut>& cuts, std::vector<Point2d> points,
                                    double tolerance) {
  if (points.size() < 2) return false;
  bool spans = false;
  for (std::size_t i = 1; i < points.size(); ++i) {
    const double du = points[i][0] - points[i - 1][0];
    const double dv = points[i][1] - points[i - 1][1];
    if (du * du + dv * dv > tolerance * tolerance) {
      spans = true;
      break;
    }
  }
  if (!spans) return false;
  cuts.push_back(FaceCut{std::move(points)});
  return true;
}

// One degree-1 NURBS curve through a cut chain's samples on `face`. The curve is
// the payload the fragment healing pass collapses the chain run onto, so a cut
// chain becomes one edge instead of one edge per intersector sample. The control
// points are the chain's 3D surface points in order; consecutive duplicates
// within the tolerance are dropped. Invalid when the chain is degenerate.
// Makes every cut curve on the second operand identical to the matching curve on
// the first operand. The same 3D chain is projected into two different faces, so
// its two copies differ by the projection error; healing each face with its own
// copy would leave the shared edge with two curves that are not bit-identical and
// the vertices either side of the edge would not weld. Open chains keep the
// endpoint/degree/control-count first-match; closed chains have no endpoints to
// orient by and are matched geometrically.
inline void curved_boolean_unify_cut_curves(std::vector<std::vector<NurbsCurve>>& target,
                                            const std::vector<std::vector<NurbsCurve>>& source,
                                            double tolerance) {
  // The two copies of one chain end on the two faces' own boundary crossings,
  // which can differ by the junction slack the driver snaps endpoints with.
  // Requiring less than that would make the pairing impossible by construction.
  const double slack = std::max(64.0 * tolerance, 1e-12);
  for (std::vector<NurbsCurve>& face_curves : target) {
    for (NurbsCurve& curve : face_curves) {
      if (!curve.is_valid()) continue;
      const std::pair<double, double> domain = curve.domain();
      const Point3d first = curve.eval(domain.first);
      const Point3d last = curve.eval(domain.second);
      const bool closed = norm2(first - last) <= slack;
      if (!closed) {
        // Open chains keep the endpoint/degree/control-count first-match. A
        // geometric match here would adopt the other side's exact arc for a
        // shared-endpoint cut and turn a healed polyline into a dense NURBS
        // edge on one face only, which changes the existing cone tessellation
        // and tolerance-window behavior. Only closed chains have no endpoint
        // orientation to go on, so only they need the geometric match.
        bool adopted = false;
        for (const std::vector<NurbsCurve>& others : source) {
          for (const NurbsCurve& candidate : others) {
            if (!candidate.is_valid()) continue;
            if (candidate.degree() != curve.degree()) continue;
            if (candidate.control_points().size() != curve.control_points().size()) continue;
            const std::pair<double, double> candidate_domain = candidate.domain();
            const Point3d candidate_first = candidate.eval(candidate_domain.first);
            const Point3d candidate_last = candidate.eval(candidate_domain.second);
            if (norm2(first - candidate_first) <= slack &&
                norm2(last - candidate_last) <= slack) {
              curve = candidate;
              adopted = true;
              break;
            }
            if (norm2(first - candidate_last) <= slack &&
                norm2(last - candidate_first) <= slack) {
              curve = candidate.reversed();
              adopted = true;
              break;
            }
          }
          if (adopted) break;
        }
        continue;
      }
      // `curved_boolean_chain_curve` subdivides every chain chord in the face's
      // own chart, so two closed copies follow different 3D curves between the
      // shared chain samples: their control counts differ and the straight
      // chart segments sag apart by the chord's curvature error. Match the
      // whole closed curve geometrically with a relative slack; the
      // complementary arc of a closed intersection bulges far enough apart to
      // be rejected.
      const auto curve_size = [](const NurbsCurve& curve) {
        const std::vector<Point3d>& control = curve.control_points();
        Point3d lo = control.front();
        Point3d hi = control.front();
        for (const Point3d& point : control) {
          for (int axis = 0; axis < 3; ++axis) {
            lo[axis] = std::min(lo[axis], point[axis]);
            hi[axis] = std::max(hi[axis], point[axis]);
          }
        }
        double diagonal = 0.0;
        for (int axis = 0; axis < 3; ++axis) {
          const double extent = hi[axis] - lo[axis];
          diagonal += extent * extent;
        }
        return std::sqrt(diagonal);
      };
      const auto sample_count = [](const NurbsCurve& c) {
        return std::max<std::size_t>(64u, std::min<std::size_t>(256u,
                                                                 c.control_points().size()));
      };
      const auto symmetric_distance = [&](const NurbsCurve& a, const NurbsCurve& b) {
        const std::vector<Point3d>& control = a.control_points();
        const std::size_t n = sample_count(a);
        double worst = 0.0;
        for (std::size_t k = 0; k < n; ++k) {
          const std::size_t index =
              (k * (control.size() - 1u)) / std::max<std::size_t>(1u, n - 1u);
          worst = std::max(worst, split_solid_curve_distance(b, control[index]));
        }
        return worst;
      };
      const double match_slack = std::max(64.0 * tolerance, 0.02 * curve_size(curve));
      const NurbsCurve* best = nullptr;
      bool best_reverse = false;
      double best_distance = std::numeric_limits<double>::infinity();
      for (const std::vector<NurbsCurve>& others : source) {
        for (const NurbsCurve& candidate : others) {
          if (!candidate.is_valid()) continue;
          const std::pair<double, double> candidate_domain = candidate.domain();
          const Point3d candidate_first = candidate.eval(candidate_domain.first);
          const Point3d candidate_last = candidate.eval(candidate_domain.second);
          // A closed chain has no distinguishable endpoints: match the two
          // copies geometrically, with both curves starting at the same seam
          // vertex. The orientation is decided by where a point just past the
          // target's seam falls along the candidate.
          if (norm2(candidate_first - candidate_last) > slack) continue;
          if (norm2(first - candidate_first) > slack) continue;
          const double distance =
              std::max(symmetric_distance(curve, candidate), symmetric_distance(candidate, curve));
          if (!(distance <= match_slack) || !(distance < best_distance)) continue;
          const Point3d probe =
              curve.eval(domain.first + 0.01 * (domain.second - domain.first));
          const double fraction = split_solid_curve_fraction(candidate, probe);
          best = &candidate;
          best_reverse = fraction >= 0.5;
          best_distance = distance;
        }
      }
      if (best != nullptr) {
        curve = best_reverse ? best->reversed() : *best;
      }
    }
  }
}

// True when any face of the operand is a NURBS patch, i.e. when the cut chains of
// this pair have to be carried as NURBS edges instead of plain polylines.
inline bool curved_boolean_has_nurbs(const std::vector<CurvedBooleanFaceInfo>& infos) noexcept {
  return std::any_of(infos.begin(), infos.end(), [](const CurvedBooleanFaceInfo& info) {
    return info.surface != nullptr && std::get_if<NurbsSurface>(info.surface) != nullptr;
  });
}

// True when a clipped chain starts and ends on the same point, i.e. when the cut
// is a closed loop. Such a loop is refused: the payload would need a closed curve
// and a seam vertex that neither operand owns.
inline bool curved_boolean_chain_is_closed(const CurvedBooleanFaceInfo& face,
                                           const std::vector<Point2d>& chain,
                                           double tolerance) noexcept {
  if (chain.size() < 4u) return false;
  const Point3d first = face_uv_eval(face.projection, chain.front());
  const Point3d last = face_uv_eval(face.projection, chain.back());
  const double slack = std::max(8.0 * tolerance, 1e-12);
  return norm2(first - last) <= slack;
}

inline Result<NurbsCurve> curved_boolean_chain_curve(const CurvedBooleanFaceInfo& face,
                                                     const std::vector<Point2d>& chain,
                                                     double tolerance,
                                                     const CurvedBooleanFaceInfo* other = nullptr) {
  // The traced chain is a polyline through the SSI segments, whose chord error
  // is far above the cut tolerance. Subdividing each segment in the face's own
  // chart follows the face exactly (the chart is affine on the wall patches and
  // the plane), which keeps the payload curve dense enough that a measured
  // volume does not inherit the traced chord error.
  constexpr std::size_t kCutChainSubdivision = 32u;
  std::vector<Point3d> points;
  std::vector<Point2d> point_uvs;
  points.reserve(chain.size() * kCutChainSubdivision);
  point_uvs.reserve(chain.size() * kCutChainSubdivision);
  for (std::size_t i = 0; i < chain.size(); ++i) {
    const Point2d& from = chain[i];
    const Point2d& to = chain[(i + 1u) % chain.size()];
    const std::size_t steps = (i + 1u == chain.size()) ? 1u : kCutChainSubdivision;
    for (std::size_t step = 0; step < steps; ++step) {
      const double t = static_cast<double>(step) / static_cast<double>(steps);
      const Point2d uv{from[0] + (to[0] - from[0]) * t, from[1] + (to[1] - from[1]) * t};
      // A clipped chain can end a chord error outside this face's chart: the
      // trace stops where the other surface ends, not exactly on this face's
      // boundary. Clamping back into the chart puts such an endpoint on the
      // boundary edge, so the fragment loop that closes through that edge stays
      // closed instead of missing by the chord error.
      Point2d clamped{uv[0], uv[1]};
      clamped[0] = std::max(face.u[0], std::min(face.u[1], clamped[0]));
      clamped[1] = std::max(face.v[0], std::min(face.v[1], clamped[1]));
      const Point3d point = face_uv_eval(face.projection, clamped);
      if (!points.empty() && norm2(points.back() - point) <= tolerance) continue;
      points.push_back(point);
      point_uvs.push_back(clamped);
    }
  }
  if (other != nullptr) {
    // The chart chord between two traced SSI samples follows this face, not the
    // intersection curve: on two curved charts its sag is the trace chord error
    // even though every vertex is exact on this surface. Refine the interior
    // samples back onto both patches so the shared edge lies on the partner
    // face within the cut tolerance as well (the boundary endpoints stay
    // untouched because they are the exact crossings the loops are built on).
    SsiPatch this_patch;
    this_patch.surface = *face.surface;
    this_patch.u = face.u;
    this_patch.v = face.v;
    SsiPatch other_patch;
    other_patch.surface = *other->surface;
    other_patch.u = other->u;
    other_patch.v = other->v;
    for (std::size_t index = 1; index + 1u < points.size(); ++index) {
      const Result<Point2d> projected =
          face_uv_project(other->projection, points[index], 0.0, false);
      if (!projected.has_value()) continue;
      const std::array<double, 4> seed{point_uvs[index][0], point_uvs[index][1],
                                       projected.value()[0], projected.value()[1]};
      const Result<SsiPoint> refined =
          refine_ssi_point(this_patch, other_patch, seed, tolerance);
      if (refined.has_value() && refined.value().residual <= tolerance) {
        points[index] = refined.value().p;
      }
    }
  }
  if (points.size() < 2) {
    return Error{Errc::degenerate, "boolean_solid_curved: cut chain is degenerate",
                 face.id.index(), 0u};
  }
  std::vector<double> knots(points.size() + 2u, 0.0);
  for (std::size_t i = 0; i < points.size(); ++i) {
    knots[i + 1u] = static_cast<double>(i);
    knots[i + 2u] = static_cast<double>(i);
  }
  knots.front() = 0.0;
  std::vector<double> weights(points.size(), 1.0);
  return NurbsCurve(1, std::move(knots), std::move(points), std::move(weights));
}

// Candidate representative points of a fragment, in the face's parameter domain,
// ordered by how far inside the fragment they sit. The incenters of the
// triangulation triangles are ranked by inradius rather than by area: a thin ear
// (three nearly collinear ring vertices, common where a healed cut arc runs into
// a fragment) has an area centroid on the fragment's border, and a point that
// close to the border is classified by the surface it touches instead of by the
// body it belongs to. A ring-shaped fragment is represented by a point in its
// band because the whole fragment is triangulated, holes included.
// The first candidate that classifies cleanly is used; `split_solid_by_plane`
// documents the same failure mode and makes a similar choice.
inline std::vector<Point2d> curved_boolean_representatives(
    const std::vector<std::vector<Point2d>>& loops) {
  Polygon2d polygon;
  polygon.ring_starts.push_back(0u);
  for (const std::vector<Point2d>& loop : loops) {
    polygon.vertices.insert(polygon.vertices.end(), loop.begin(), loop.end());
    polygon.ring_starts.push_back(static_cast<std::uint32_t>(polygon.vertices.size()));
  }
  const std::vector<Point2d>& ring = polygon.vertices;
  const Triangulation2 triangulation = triangulate_polygon2(polygon);
  struct CurvedBooleanProbe {
    double inradius = 0.0;
    Point2d point{};
  };
  std::vector<CurvedBooleanProbe> probes;
  if (triangulation.ok && !triangulation.triangles.empty()) {
    probes.reserve(triangulation.triangles.size());
    for (const std::array<std::uint32_t, 3>& triangle : triangulation.triangles) {
      const Point2d& a = ring[triangle[0]];
      const Point2d& b = ring[triangle[1]];
      const Point2d& c = ring[triangle[2]];
      const double area2 =
          std::abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
      const double side_a = std::hypot(c[0] - b[0], c[1] - b[1]);
      const double side_b = std::hypot(a[0] - c[0], a[1] - c[1]);
      const double side_c = std::hypot(b[0] - a[0], b[1] - a[1]);
      const double perimeter = side_a + side_b + side_c;
      if (!(perimeter > 0.0)) continue;
      CurvedBooleanProbe probe;
      probe.inradius = area2 / perimeter;
      probe.point = Point2d{(side_a * a[0] + side_b * b[0] + side_c * c[0]) / perimeter,
                            (side_a * a[1] + side_b * b[1] + side_c * c[1]) / perimeter};
      probes.push_back(probe);
    }
  }
  std::stable_sort(probes.begin(), probes.end(),
                   [](const CurvedBooleanProbe& left, const CurvedBooleanProbe& right) {
                     return left.inradius > right.inradius;
                   });
  std::vector<Point2d> candidates;
  constexpr std::size_t kMaxCandidates = 16u;
  for (const CurvedBooleanProbe& probe : probes) {
    if (candidates.size() >= kMaxCandidates) break;
    candidates.push_back(probe.point);
  }
  if (candidates.empty() && !loops.empty()) {
    Point2d average{0.0, 0.0};
    for (const Point2d& point : loops.front()) {
      average[0] += point[0];
      average[1] += point[1];
    }
    if (!loops.front().empty()) {
      const double inverse = 1.0 / static_cast<double>(loops.front().size());
      average[0] *= inverse;
      average[1] *= inverse;
    }
    candidates.push_back(average);
  }
  return candidates;
}

// Signed area of a loop's parameter polygon. Split fragments are produced in the
// face's (u, v) frame, so a positive value means the ring runs counter-clockwise
// about the surface normal, which is the winding every consumer of
// `loops_uv` (the assembler's pcurves and `curved_solid_volume`'s planar area)
// expects.
inline double curved_boolean_uv_area(const std::vector<Point2d>& ring) noexcept {
  const std::size_t count = ring.size();
  double twice = 0.0;
  for (std::size_t i = 0; i < count; ++i) {
    const std::size_t next = (i + 1) % count;
    twice += ring[i][0] * ring[next][1] - ring[next][0] * ring[i][1];
  }
  return 0.5 * twice;
}

// Reverses a pcurve-span ring: reversing a loop maps segment i to old segment
// (n - 2 - i) mod n walked backwards, exactly as
// `split_solid_reversed_curve_spans` does for curve payloads.
inline std::vector<std::optional<std::vector<Point2d>>> curved_boolean_reversed_pcurve_spans(
    const std::vector<std::optional<std::vector<Point2d>>>& spans) {
  const std::size_t count = spans.size();
  std::vector<std::optional<std::vector<Point2d>>> reversed(count);
  if (count < 2) return reversed;
  for (std::size_t i = 0; i < count; ++i) {
    const std::optional<std::vector<Point2d>>& source = spans[(2 * count - 2 - i) % count];
    if (source.has_value()) reversed[i] = std::vector<Point2d>(source->rbegin(), source->rend());
  }
  return reversed;
}

// Reverses every ring of a fragment in place, keeping points, parameters, arc
// spans, curve spans and adopted pcurves in step.
inline void curved_boolean_reverse_rings(
    std::vector<std::vector<Point3d>>& loops, std::vector<std::vector<Point2d>>& loops_uv,
    std::vector<std::vector<std::optional<CurvedArcSpan>>>& arc_spans,
    std::vector<std::vector<std::optional<NurbsCurve>>>& curve_spans,
    std::vector<std::vector<std::optional<std::vector<Point2d>>>>& pcurve_spans) {
  const std::size_t loop_count = loops.size();
  if (loops_uv.size() != loop_count) loops_uv.resize(loop_count);
  if (arc_spans.size() != loop_count) arc_spans.resize(loop_count);
  if (curve_spans.size() != loop_count) curve_spans.resize(loop_count);
  if (pcurve_spans.size() != loop_count) pcurve_spans.resize(loop_count);
  for (std::size_t loop = 0; loop < loop_count; ++loop) {
    split_solid_reverse_loop(loops[loop], loops_uv[loop], arc_spans[loop]);
    if (curve_spans[loop].size() == loops[loop].size()) {
      curve_spans[loop] = split_solid_reversed_curve_spans(curve_spans[loop]);
    }
    if (pcurve_spans[loop].size() == loops[loop].size()) {
      pcurve_spans[loop] = curved_boolean_reversed_pcurve_spans(pcurve_spans[loop]);
    }
  }
}

inline void curved_boolean_reverse_rings(
    std::vector<std::vector<Point3d>>& loops, std::vector<std::vector<Point2d>>& loops_uv,
    std::vector<std::vector<std::optional<CurvedArcSpan>>>& arc_spans,
    std::vector<std::vector<std::optional<NurbsCurve>>>& curve_spans) {
  std::vector<std::vector<std::optional<std::vector<Point2d>>>> pcurve_spans;
  curved_boolean_reverse_rings(loops, loops_uv, arc_spans, curve_spans, pcurve_spans);
}

inline void curved_boolean_reverse_rings(std::vector<std::vector<Point3d>>& loops,
                                         std::vector<std::vector<Point2d>>& loops_uv,
                                         std::vector<std::vector<std::optional<CurvedArcSpan>>>&
                                             arc_spans) {
  std::vector<std::vector<std::optional<NurbsCurve>>> curve_spans;
  curved_boolean_reverse_rings(loops, loops_uv, arc_spans, curve_spans);
}

// A torus is only cuttable by planes whose cut loops the periodic charts can
// represent: a plane perpendicular to the axis closes the loop around the tube in
// both charts, and a plane that contains the axis closes it around a minor
// circle. The exact cut path cannot represent a merely near-aligned pair, and
// nothing here snaps: a plane 5e-13 short of perpendicular already dies in
// trim_face ("segment intersection is not representable"), and a plane 1e-10 off
// the axis winds through a degenerate SSI loop. So alignment must be exact up to
// floating-point rounding: the torus axis is normalized first (make_torus stores
// it unnormalized, only within kAnalyticSurfaceUnitTolerance of unit), and the
// dot with the normalized plane normal is compared within 8 ulp of 1
// (perpendicular) or of 0 (axis-containing). A comparison outside that band is a
// genuinely near-aligned plane, not a rounding artefact, and is rejected as
// unsupported. A plane exactly parallel to the axis but offset from it, or a
// tilted plane, is a separate M3c-3 limitation.
constexpr double kCurvedBooleanTorusAlignmentSlack = 8.0 * std::numeric_limits<double>::epsilon();

inline bool curved_boolean_torus_plane_cut_supported(const Plane3& plane, const Torus3& torus,
                                                     double tolerance) noexcept {
  const double length = std::sqrt(plane.normal[0] * plane.normal[0] +
                                  plane.normal[1] * plane.normal[1] +
                                  plane.normal[2] * plane.normal[2]);
  if (!(length > 0.0) || !std::isfinite(length)) return false;
  const Vec3d unit{plane.normal[0] / length, plane.normal[1] / length,
                   plane.normal[2] / length};
  const double axis_norm = std::sqrt(dot(torus.axis, torus.axis));
  if (!(axis_norm > 0.0) || !std::isfinite(axis_norm)) return false;
  const Vec3d axis{torus.axis[0] / axis_norm, torus.axis[1] / axis_norm,
                   torus.axis[2] / axis_norm};
  const double alignment = dot(unit, axis);
  if (std::abs(std::abs(alignment) - 1.0) <= kCurvedBooleanTorusAlignmentSlack) return true;
  if (std::abs(alignment) <= kCurvedBooleanTorusAlignmentSlack) {
    return std::abs(dot(unit, split_solid_as_vec(torus.center)) - plane.offset / length) <=
           tolerance;
  }
  return false;
}

// A cone's cut rim is a circle when the cutting plane is perpendicular to the
// cone axis, and two straight rulings when the plane contains the axis. Both are
// traced and assembled today. An oblique plane cuts an ellipse, which the
// splitter cannot trace, so it is deferred to M3c-3c-4b3. A plane that does not
// reach the cone cuts nothing, so its orientation is harmless; the test is
// against a conservative bounding sphere centred a third of the height up the
// axis with radius hypot(radius, 2*height/3), which contains the whole cone
// including its base disk. The perpendicularity band is 1e-9, far wider than the
// rounding error of a constructed perpendicular plane and far narrower than any
// constructed oblique cut. Containing the axis uses the caller's tolerance: the
// axis point `origin` lying on the plane is a geometric coincidence the caller
// owns, exactly like every other placement test in this file.
constexpr double kCurvedBooleanConePerpendicularSlack = 1e-9;

inline bool curved_boolean_cone_plane_contains_axis(const Cone3& cone, const Plane3& plane,
                                                    double tolerance) noexcept {
  const double length = std::sqrt(plane.normal[0] * plane.normal[0] +
                                  plane.normal[1] * plane.normal[1] +
                                  plane.normal[2] * plane.normal[2]);
  if (!(length > 0.0) || !std::isfinite(length)) return false;
  const Vec3d unit{plane.normal[0] / length, plane.normal[1] / length,
                   plane.normal[2] / length};
  const double axis_norm = std::sqrt(dot(cone.axis, cone.axis));
  if (!(axis_norm > 0.0) || !std::isfinite(axis_norm)) return false;
  const Vec3d axis{cone.axis[0] / axis_norm, cone.axis[1] / axis_norm,
                   cone.axis[2] / axis_norm};
  if (std::abs(dot(unit, axis)) > kCurvedBooleanConePerpendicularSlack) return false;
  return std::abs(dot(unit, split_solid_as_vec(cone.origin)) - plane.offset / length) <=
         tolerance;
}

inline bool curved_boolean_cone_plane_cut_supported(const Cone3& cone, const Plane3& plane,
                                                    double tolerance) noexcept {
  const double length = std::sqrt(plane.normal[0] * plane.normal[0] +
                                  plane.normal[1] * plane.normal[1] +
                                  plane.normal[2] * plane.normal[2]);
  if (!(length > 0.0) || !std::isfinite(length)) return false;
  const Vec3d unit{plane.normal[0] / length, plane.normal[1] / length,
                   plane.normal[2] / length};
  const double axis_norm = std::sqrt(dot(cone.axis, cone.axis));
  if (!(axis_norm > 0.0) || !std::isfinite(axis_norm)) return false;
  const Vec3d axis{cone.axis[0] / axis_norm, cone.axis[1] / axis_norm,
                   cone.axis[2] / axis_norm};
  if (std::abs(dot(unit, axis)) >= 1.0 - kCurvedBooleanConePerpendicularSlack) return true;
  if (curved_boolean_cone_plane_contains_axis(cone, plane, tolerance)) return true;
  const double height = cone.radius / std::tan(cone.half_angle);
  if (!(height > 0.0) || !std::isfinite(height)) return false;
  const Vec3d center = split_solid_as_vec(cone.origin) + axis * (height / 3.0);
  const double sphere_radius = std::hypot(cone.radius, 2.0 * height / 3.0);
  const double distance = std::abs(dot(unit, center) - plane.offset / length);
  return !(distance <= sphere_radius + tolerance);
}

// The exact circles in which a face pair meets. A plane and a cylinder or a
// sphere with a parallel axis meet in one circle; two spheres meet in one circle
// perpendicular to their centre line; a plane perpendicular to a torus axis
// meets the tube in two concentric circles of radius R +/- sqrt(r^2 - d^2), one
// for each side of the tube, and those are exactly the rims that bound the flat
// cap of a cut torus. Both faces of the pair receive the same circle objects,
// which is what lets the trimmed fragments and the healed arcs agree edge for
// edge. A plane that misses the tube, or that only touches it, yields no circle.
inline std::vector<CircleCurve3> curved_boolean_pair_circles(
    const SurfaceGeometry& a_surface, const PlaneFrame& a_frame,
    const SurfaceGeometry& b_surface, const PlaneFrame& b_frame, double tolerance) noexcept {
  std::vector<CircleCurve3> circles;
  const Plane3* plane = std::get_if<Plane3>(&a_surface);
  const SurfaceGeometry* other = &b_surface;
  const PlaneFrame* frame = &a_frame;
  if (plane == nullptr) {
    plane = std::get_if<Plane3>(&b_surface);
    other = &a_surface;
    frame = &b_frame;
  }
  if (plane == nullptr) {
    // Two whole spheres cross in one circle perpendicular to the centre line.
    // This is the only plane-free pair with an analytic cut circle; the driver
    // re-charts both operands so that the circle becomes a latitude of each
    // sphere. Containment, tangency and separation have no cutting circle, and
    // the inclusive guards keep the division by the centre distance away from
    // zero (a non-finite distance fails the first one).
    const Sphere3* a_sphere = std::get_if<Sphere3>(&a_surface);
    const Sphere3* b_sphere = std::get_if<Sphere3>(&b_surface);
    if (a_sphere == nullptr || b_sphere == nullptr || !a_sphere->is_valid() ||
        !b_sphere->is_valid()) {
      return circles;
    }
    const Vec3d delta = b_sphere->center - a_sphere->center;
    const double distance = norm2(delta);
    const double radius_sum = a_sphere->radius + b_sphere->radius;
    const double radius_gap = std::abs(a_sphere->radius - b_sphere->radius);
    if (!(distance > tolerance)) return circles;
    if (!(distance < radius_sum - tolerance)) return circles;
    if (!(distance > radius_gap + tolerance)) return circles;
    // t is the signed offset from a's centre to the circle plane along the
    // centre line; rho is the circle radius, real exactly when the spheres
    // cross.
    const Vec3d n{delta[0] / distance, delta[1] / distance, delta[2] / distance};
    const double along = (distance * distance + a_sphere->radius * a_sphere->radius -
                          b_sphere->radius * b_sphere->radius) /
                         (2.0 * distance);
    const double rho_squared = a_sphere->radius * a_sphere->radius - along * along;
    if (!(rho_squared > tolerance * tolerance)) return circles;
    // Deterministic frame: the reference axis is x unless n is too close to it,
    // in which case y keeps cross(n, candidate) away from zero (its norm is at
    // least 0.9 near x and at least sqrt(1 - 0.9^2) otherwise).
    const Vec3d candidate =
        std::abs(n[0]) >= 0.9 ? Vec3d{0.0, 1.0, 0.0} : Vec3d{1.0, 0.0, 0.0};
    const Vec3d x_axis = split_solid_unit(cross(n, candidate));
    const Vec3d y_axis = cross(n, x_axis);
    const CircleCurve3 circle{a_sphere->center + n * along, x_axis, y_axis,
                              std::sqrt(rho_squared)};
    if (circle.is_valid()) circles.push_back(circle);
    return circles;
  }
  const double length = std::sqrt(plane->normal[0] * plane->normal[0] +
                                  plane->normal[1] * plane->normal[1] +
                                  plane->normal[2] * plane->normal[2]);
  if (!(length > 0.0) || !std::isfinite(length)) return circles;
  const Vec3d unit{plane->normal[0] / length, plane->normal[1] / length,
                   plane->normal[2] / length};
  const double offset = plane->offset / length;
  CircleCurve3 circle;
  if (split_solid_face_circle(*other, unit, offset, *frame, circle)) {
    circles.push_back(circle);
    return circles;
  }
  const Torus3* torus = std::get_if<Torus3>(other);
  if (torus == nullptr || !torus->is_valid()) return circles;
  const double axis_norm = std::sqrt(dot(torus->axis, torus->axis));
  if (!(axis_norm > 0.0) || !std::isfinite(axis_norm)) return circles;
  const Vec3d axis{torus->axis[0] / axis_norm, torus->axis[1] / axis_norm,
                   torus->axis[2] / axis_norm};
  const double alignment = dot(unit, axis);
  const double distance = dot(unit, split_solid_as_vec(torus->center)) - offset;
  // Same normalized axis and 8 ulp band as the cut-plane guard, so the circles
  // agree with the pairs the boolean accepts; there is no geometric snapping, so
  // a plane outside the band still gets no circles.
  if (std::abs(alignment) <= kCurvedBooleanTorusAlignmentSlack) {
    // The cutting plane contains the torus axis. It meets the tube exactly at
    // the two cross-sections whose tube centre lies in the plane, and each of
    // those is a full minor circle of the tube, centred at centre +/- R * d
    // where d is the in-plane direction perpendicular to the axis. A plane that
    // is parallel but offset from the axis misses those circles entirely.
    if (!(std::abs(distance) <= tolerance)) return circles;
    const Vec3d d = split_solid_unit(cross(axis, unit));
    if (!(norm2(d) > 0.5)) return circles;
    const Vec3d x_axis = split_solid_unit(axis);
    const Vec3d y_axis = split_solid_unit(cross(unit, x_axis));
    for (const double side : {1.0, -1.0}) {
      const Point3d center = torus->center + d * (side * torus->major_radius);
      circle = CircleCurve3{center, x_axis, y_axis, torus->minor_radius};
      if (circle.is_valid()) circles.push_back(circle);
    }
    return circles;
  }
  if (std::abs(std::abs(alignment) - 1.0) > kCurvedBooleanTorusAlignmentSlack) return circles;
  // Signed distance of the torus centre from the cutting plane; the tube circle
  // reaches the plane only when |distance| < minor radius.
  const double tube = torus->minor_radius * torus->minor_radius - distance * distance;
  if (!(tube > tolerance * tolerance)) return circles;
  const double lift = std::sqrt(tube);
  const Point3d center = torus->center - unit * distance;
  Vec3d x_axis = split_solid_unit(torus->x_axis - unit * dot(torus->x_axis, unit));
  if (!(norm2(x_axis) > 0.5)) x_axis = frame->u;
  const Vec3d y_axis = split_solid_unit(cross(unit, x_axis));
  for (const double radius : {torus->major_radius + lift, torus->major_radius - lift}) {
    if (!(radius > tolerance)) continue;
    circle = CircleCurve3{center, x_axis, y_axis, radius};
    if (circle.is_valid()) circles.push_back(circle);
  }
  return circles;
}

// Number of connected components of the kept faces, glued by the 3D points their
// loops share. `assemble_curved_solid` wraps every input face in one shell, so a
// result that falls apart has to be rejected before it is assembled.
inline std::uint32_t curved_boolean_component_count(
    const std::vector<CurvedAssembledFace>& faces, double weld) {
  if (faces.empty()) return 0;
  std::vector<Point3d> points;
  std::vector<std::vector<std::size_t>> face_points(faces.size());
  for (std::size_t f = 0; f < faces.size(); ++f) {
    for (const std::vector<Point3d>& loop : faces[f].loops) {
      for (const Point3d& point : loop) {
        std::size_t slot = points.size();
        for (std::size_t i = 0; i < points.size(); ++i) {
          const Vec3d delta{point[0] - points[i][0], point[1] - points[i][1],
                            point[2] - points[i][2]};
          if (norm2(delta) <= weld) {
            slot = i;
            break;
          }
        }
        if (slot == points.size()) points.push_back(point);
        face_points[f].push_back(slot);
      }
    }
  }

  std::vector<std::size_t> parent(faces.size());
  std::iota(parent.begin(), parent.end(), std::size_t{0});
  auto find = [&parent](std::size_t start) {
    std::size_t root = start;
    while (parent[root] != root) root = parent[root];
    while (parent[start] != root) {
      const std::size_t next = parent[start];
      parent[start] = root;
      start = next;
    }
    return root;
  };
  std::vector<std::size_t> owner(points.size(), faces.size());
  for (std::size_t f = 0; f < faces.size(); ++f) {
    for (const std::size_t slot : face_points[f]) {
      if (owner[slot] == faces.size()) {
        owner[slot] = f;
        continue;
      }
      const std::size_t left = find(f);
      const std::size_t right = find(owner[slot]);
      if (left != right) parent[left] = right;
    }
  }
  std::uint32_t components = 0;
  for (std::size_t f = 0; f < faces.size(); ++f) {
    if (find(f) == f) ++components;
  }
  return components;
}

// Validates one operand and returns its faces. `solid` must be the document's
// only solid, and that solid must own exactly one shell whose faces carry
// supported surfaces.
inline Result<std::vector<FaceId>> curved_boolean_operand_faces(const Brep& brep, SolidId solid) {
  const std::vector<SolidId> solids = brep.solid_ids();
  bool alive = false;
  for (const SolidId candidate : solids) {
    if (candidate == solid) alive = true;
  }
  if (!alive || solids.size() != 1) {
    return Error{Errc::invalid_topology,
                 "boolean_solid_curved: operand must have exactly one solid", solid.index(), 0u};
  }
  const std::span<const ShellId> shells = brep.solid_shells(solid);
  if (shells.size() != 1) {
    return Error{Errc::unsupported, "boolean_solid_curved: operand must have exactly one shell",
                 solid.index(), 0u};
  }
  const ValidationReport topology = validate_topology(brep);
  if (!topology.ok()) {
    const ValidationIssue& issue = topology.issues.front();
    return Error{issue.code, issue.message, issue.entity, 0u};
  }

  std::vector<FaceId> faces;
  for (const FaceId id : brep.shell_faces(shells.front())) {
    const Face& entity = brep.face(id);
    if (entity.surface == kNoGeometry) {
      return Error{Errc::invalid_topology, "boolean_solid_curved: face has no surface geometry",
                   id.index(), 0u};
    }
    const SurfaceGeometry& surface = brep.geometry().surfaces[entity.surface];
    const CurvedBooleanSurfaceGate gate = curved_boolean_surface_gate(surface);
    if (!gate.supported) return Error{Errc::unsupported, gate.message, id.index(), 0u};
    faces.push_back(id);
  }
  return faces;
}

// True when every face of `solid` stores a plane, a cylinder or a cone. A
// NURBS-walled operand is cut by plane, cylinder and cone operands in this
// slice (the cut curve is carried as one NURBS curve per open chain on both
// fragments), so a partner with any other surface is refused before any cut
// work by `boolean_solid_curved`.
inline bool curved_boolean_operand_is_plane_cylinder_or_cone(const Brep& brep, SolidId solid) {
  for (const ShellId shell : brep.solid_shells(solid)) {
    for (const FaceId id : brep.shell_faces(shell)) {
      const Face& entity = brep.face(id);
      if (entity.surface == kNoGeometry) return false;
      const SurfaceGeometry& surface = brep.geometry().surfaces[entity.surface];
      if (std::get_if<Plane3>(&surface) == nullptr &&
          std::get_if<Cylinder3>(&surface) == nullptr &&
          std::get_if<Cone3>(&surface) == nullptr) {
        return false;
      }
    }
  }
  return true;
}

// The refusal message for a cutter kind that M4d-5b still defers to M4d-5c, or
// null when `solid` carries none of them.
inline const char* curved_boolean_deferred_cutter_message(const Brep& brep, SolidId solid) {
  bool sphere = false;
  bool torus = false;
  for (const ShellId shell : brep.solid_shells(solid)) {
    for (const FaceId id : brep.shell_faces(shell)) {
      const Face& entity = brep.face(id);
      if (entity.surface == kNoGeometry) continue;
      const SurfaceGeometry& surface = brep.geometry().surfaces[entity.surface];
      if (std::get_if<Sphere3>(&surface) != nullptr) sphere = true;
      if (std::get_if<Torus3>(&surface) != nullptr) torus = true;
    }
  }
  if (sphere) return "boolean_solid_curved: sphere cutters are deferred to M4d-5c";
  if (torus) return "boolean_solid_curved: torus cutters are deferred to M4d-5c";
  return nullptr;
}

// A whole-sphere operand rebuilt on the shared frame: `a` and `b` are new
// single-solid documents and `a_solid` / `b_solid` name their solids.
struct CurvedBooleanRebasedSpheres {
  Brep a;
  SolidId a_solid{};
  Brep b;
  SolidId b_solid{};
};

// One operand seen as a sphere: `surface` is null when the solid has no
// spherical face, and `whole` is true only when its only face is the whole
// sphere of `make_sphere`.
struct CurvedBooleanSphereOperand {
  const Sphere3* surface = nullptr;
  bool whole = false;
};

// Classifies one operand for `curved_boolean_rechart_whole_spheres`.
//
// Precondition, the same one `curved_boolean_operand_faces` enforces for the
// driver: `brep` holds exactly one solid and that solid owns exactly one shell.
// The Brep-level `edge_ids()` / `vertex_ids()` counts below are read on that
// assumption, so they describe the one selected solid rather than other solids
// in the document. A whole sphere is one shell with one face on a Sphere3 whose
// chart needs no boundary beyond the synthetic analytic domain, and whose single
// face loop uses the seam once in each direction (one edge, two pole vertices).
inline Result<CurvedBooleanSphereOperand> curved_boolean_sphere_operand(
    const Brep& brep, SolidId solid, double tolerance) {
  CurvedBooleanSphereOperand operand{};
  const std::span<const ShellId> shells = brep.solid_shells(solid);
  std::size_t face_count = 0;
  FaceId face{};
  for (const ShellId shell : shells) {
    for (const FaceId id : brep.shell_faces(shell)) {
      ++face_count;
      face = id;
      if (operand.surface != nullptr) continue;
      const Face& entity = brep.face(id);
      if (entity.surface == kNoGeometry) continue;
      const SurfaceGeometry& surface = brep.geometry().surfaces[entity.surface];
      if (const Sphere3* sphere = std::get_if<Sphere3>(&surface); sphere != nullptr) {
        operand.surface = sphere;
      }
    }
  }
  if (operand.surface == nullptr) return operand;
  if (shells.size() != 1 || face_count != 1) return operand;
  const Result<CurvedBooleanFaceInfo> info = curved_boolean_face_info(brep, face, tolerance);
  if (!info.has_value()) return info.error();
  if (!info.value().synthetic_domain) return operand;
  if (brep.edge_ids().size() != 1 || brep.vertex_ids().size() != 2) return operand;
  operand.whole = true;
  return operand;
}

// Re-charts a pair of whole-sphere operands so that the circle in which the two
// sphere boundaries cross becomes a latitude of both charts. The sphere/sphere
// cut circle (`curved_boolean_pair_circles`) lies in the plane perpendicular to
// the centre line, but the seam of `make_sphere` is a meridian, so unless the two
// axes already point at each other along the centre line, the circle is clipped
// against a seam that is not one of its meridians and the cut cannot be
// trimmed ("open cuts on a seam-only face"). Rebuilding both operands with
// `axis = +-n` (n the unit centre line) and a shared `x_axis` makes the seam a
// meridian of the cut circle, at which point the existing cut and split code
// handles both caps. The result is nullopt whenever the pair should take the
// existing path unchanged:
//
//   * neither operand has a spherical face, or exactly one does (that case
//     already has a plane-free analytic cut circle of its own);
//   * both are whole spheres and both axes already agree with the centre line:
//     this is the fixed point of the recursion, so the re-charted pair is
//     returned unchanged and the driver cannot recurse forever.
//
// A pair of spherical operands is rejected instead when either is not a whole
// sphere (a cap or a spherical face with further boundary cannot be re-expressed
// by `make_sphere`), or when the two boundaries do not cross (containment,
// tangency and separation have no cut circle).
//
// Termination is structural, not counted: step 5 compares each axis with the
// unit centre line, recomputed from the unchanged centres by this same
// deterministic code. After one rebuild the axes are exactly that unit vector
// (and its negation), so the comparison is a few ulp inside the 8-ulp band and
// the recursive call stops. Depth is therefore two: one re-chart, then the fixed
// point. No recursion counter is needed; one would only mask a bug that broke
// this argument.
//
// The driver calls this with the single-solid documents that
// `curved_boolean_sphere_operand` (and `curved_boolean_operand_faces`) require.
inline Result<std::optional<CurvedBooleanRebasedSpheres>> curved_boolean_rechart_whole_spheres(
    const Brep& a, SolidId a_solid, const Brep& b, SolidId b_solid, double tolerance) {
  const std::optional<CurvedBooleanRebasedSpheres> not_a_rechart{};
  const Result<CurvedBooleanSphereOperand> sphere_a =
      curved_boolean_sphere_operand(a, a_solid, tolerance);
  if (!sphere_a.has_value()) return sphere_a.error();
  const Result<CurvedBooleanSphereOperand> sphere_b =
      curved_boolean_sphere_operand(b, b_solid, tolerance);
  if (!sphere_b.has_value()) return sphere_b.error();
  if (sphere_a.value().surface == nullptr || sphere_b.value().surface == nullptr) {
    return not_a_rechart;
  }
  if (!sphere_a.value().whole || !sphere_b.value().whole) {
    return Error{Errc::unsupported,
                 "boolean_solid_curved: sphere/sphere booleans need whole-sphere operands",
                 a_solid.index(), b_solid.index()};
  }
  const Sphere3& first = *sphere_a.value().surface;
  const Sphere3& second = *sphere_b.value().surface;
  const Vec3d delta = second.center - first.center;
  const double distance = norm2(delta);
  const double radius_sum = first.radius + second.radius;
  const double radius_gap = std::abs(first.radius - second.radius);
  if (!(distance > tolerance) || !(distance < radius_sum - tolerance) ||
      !(distance > radius_gap + tolerance)) {
    return Error{Errc::unsupported,
                 "boolean_solid_curved: sphere/sphere booleans need two crossing spheres",
                 a_solid.index(), b_solid.index()};
  }
  const Vec3d axis{delta[0] / distance, delta[1] / distance, delta[2] / distance};
  const Vec3d negated_axis{-axis[0], -axis[1], -axis[2]};
  constexpr double kAxisAgreement = 8.0 * std::numeric_limits<double>::epsilon();
  if (std::abs(dot(first.axis, axis) - 1.0) <= kAxisAgreement &&
      std::abs(dot(second.axis, negated_axis) - 1.0) <= kAxisAgreement &&
      std::abs(dot(first.x_axis, second.x_axis) - 1.0) <= kAxisAgreement) {
    return not_a_rechart;
  }
  // Same deterministic shared frame as the sphere/sphere cut circle: the
  // reference axis is x unless the centre line is too close to it, in which case
  // y keeps cross(axis, candidate) away from zero.
  const Vec3d candidate =
      std::abs(axis[0]) >= 0.9 ? Vec3d{0.0, 1.0, 0.0} : Vec3d{1.0, 0.0, 0.0};
  const Vec3d x_axis = split_solid_unit(cross(axis, candidate));
  const Result<Brep> rechart_a = make_sphere(first.center, axis, x_axis, first.radius, tolerance);
  if (!rechart_a.has_value()) return rechart_a.error();
  const Result<Brep> rechart_b =
      make_sphere(second.center, negated_axis, x_axis, second.radius, tolerance);
  if (!rechart_b.has_value()) return rechart_b.error();
  CurvedBooleanRebasedSpheres rebased;
  rebased.a = rechart_a.value();
  rebased.b = rechart_b.value();
  const std::vector<SolidId> solids_a = rebased.a.solid_ids();
  const std::vector<SolidId> solids_b = rebased.b.solid_ids();
  if (solids_a.size() != 1 || solids_b.size() != 1) {
    return Error{Errc::invalid_topology,
                 "boolean_solid_curved: re-charted sphere must have exactly one solid",
                 a_solid.index(), b_solid.index()};
  }
  rebased.a_solid = solids_a.front();
  rebased.b_solid = solids_b.front();
  return std::optional<CurvedBooleanRebasedSpheres>{std::move(rebased)};
}

// A whole torus rebuilt with its seam circle moved into a free v band: `brep`
// is a new single-solid document and `solid` names its solid.
struct CurvedBooleanRebasedTorus {
  Brep brep;
  SolidId solid{};
};

// Planes whose normal is within this slack of the torus axis (the equatorial
// family) or of the plane perpendicular to it (the meridian family) keep the
// existing guard. The exact families are supported analytically; a near miss is
// a different limitation that must keep its current refusal. Only a genuine
// tilt is re-charted. The slack sits far above the guard's 8-ulp band and far
// below the oblique angles this path exists for.
inline constexpr double kCurvedBooleanTorusRechartAlignmentSlack = 1e-3;

// A re-charted torus may take a genuinely oblique plane, but the pass-scoped
// allowance must not admit the near-aligned bands the exact path refuses:
// otherwise one re-chart would silently widen every torus/plane pair in the
// same pass. Keep this test next to the re-chart trigger, which uses it too.
inline bool curved_boolean_torus_plane_cut_recharted(const Plane3& plane,
                                                     const Torus3& torus) noexcept {
  const double length = std::sqrt(plane.normal[0] * plane.normal[0] +
                                  plane.normal[1] * plane.normal[1] +
                                  plane.normal[2] * plane.normal[2]);
  if (!(length > 0.0) || !std::isfinite(length)) return false;
  const Vec3d unit{plane.normal[0] / length, plane.normal[1] / length,
                   plane.normal[2] / length};
  const double axis_norm = std::sqrt(dot(torus.axis, torus.axis));
  if (!(axis_norm > 0.0) || !std::isfinite(axis_norm)) return false;
  const Vec3d axis{torus.axis[0] / axis_norm, torus.axis[1] / axis_norm,
                   torus.axis[2] / axis_norm};
  const double alignment = std::abs(dot(unit, axis));
  return alignment > kCurvedBooleanTorusRechartAlignmentSlack &&
         1.0 - alignment > kCurvedBooleanTorusRechartAlignmentSlack;
}

// Re-charts a whole torus so that an oblique plane cut does not cross its seam.
//
// A plane that is neither perpendicular to the torus axis nor contains it cuts
// the tube in loops that wind around u and cross the v seam at two different
// transverse coordinates. `trim_face_split_domain` refuses those as a twisted
// seam crossing, and the cut cannot be trimmed. The seam circle of a torus is
// just the meridian v = v_origin of its chart, so `make_torus` can put it
// anywhere: rebuilding the torus with the seam in a v band that no cut crosses
// turns the same cut into an ordinary periodic one, while the solid is
// unchanged.
//
// The v bands are read from the cuts the driver itself would trace: for the
// torus face and each planar face whose bounds overlap, the intersector is run
// exactly as the driver runs it, every returned curve is converted with
// `curved_boolean_cut_chains` on the torus side, and each chain's v range is
// one covered band. The bands are merged within 1e-9 and the midpoint of the
// widest free band becomes the new `v_origin`.
//
// The result is nullopt whenever the pair should take the existing path:
//
//   * the operand is not a single whole-torus face (one loop whose uv area is
//     the full 4*pi^2 chart, so a trimmed torus patch never qualifies);
//   * the torus already has a nonzero `v_origin`: this is the recursion's fixed
//     point, so a re-charted pair is never re-charted again;
//   * the other operand has any non-planar face, or no plane tilted relative to
//     the axis overlaps the torus;
//   * no intersector curve survives (a miss or a tangency) or no free v band is
//     wide enough; the guard then reports the pair as before.
//
// Any failure after the re-chart decision (a tracing error, a rebuilt torus with
// the wrong solid count) is an Error, not a silent fallback: the pair was
// identified as re-chartable and the driver must not mask that with the old
// diagnostic.
inline Result<std::optional<CurvedBooleanRebasedTorus>> curved_boolean_rechart_twisted_torus(
    const Brep& torus_brep, SolidId torus_solid, const Brep& other, SolidId other_solid,
    double tolerance) {
  const std::optional<CurvedBooleanRebasedTorus> not_a_rechart{};
  const Result<std::vector<FaceId>> torus_faces =
      curved_boolean_operand_faces(torus_brep, torus_solid);
  if (!torus_faces.has_value()) return torus_faces.error();
  if (torus_faces.value().size() != 1) return not_a_rechart;
  const Result<CurvedBooleanFaceInfo> torus_info =
      curved_boolean_face_info(torus_brep, torus_faces.value().front(), tolerance);
  if (!torus_info.has_value()) return torus_info.error();
  const CurvedBooleanFaceInfo& torus_face = torus_info.value();
  const Torus3* torus = std::get_if<Torus3>(torus_face.surface);
  if (torus == nullptr) return not_a_rechart;
  if (torus->v_origin != 0.0) return not_a_rechart;
  if (torus_face.loops.size() != 1) return not_a_rechart;
  const double chart_area =
      (torus_face.u[1] - torus_face.u[0]) * (torus_face.v[1] - torus_face.v[0]);
  const double loop_area = std::abs(curved_boolean_uv_area(torus_face.loops.front().points));
  if (!(chart_area > 0.0) || !(std::abs(loop_area - chart_area) <= 1e-9 * chart_area)) {
    return not_a_rechart;
  }

  const Result<std::vector<FaceId>> other_faces =
      curved_boolean_operand_faces(other, other_solid);
  if (!other_faces.has_value()) return other_faces.error();
  std::vector<CurvedBooleanFaceInfo> plane_faces;
  plane_faces.reserve(other_faces.value().size());
  for (const FaceId id : other_faces.value()) {
    Result<CurvedBooleanFaceInfo> info = curved_boolean_face_info(other, id, tolerance);
    if (!info.has_value()) return info.error();
    if (std::get_if<Plane3>(info.value().surface) == nullptr) return not_a_rechart;
    plane_faces.push_back(std::move(info.value()));
  }

  std::vector<const CurvedBooleanFaceInfo*> overlapping;
  bool tilted = false;
  for (const CurvedBooleanFaceInfo& face : plane_faces) {
    if (!curved_boolean_bounds_overlap(torus_face.bounds, face.bounds, tolerance)) continue;
    overlapping.push_back(&face);
    const Plane3& plane = *std::get_if<Plane3>(face.surface);
    if (curved_boolean_torus_plane_cut_recharted(plane, *torus)) {
      tilted = true;
    }
  }
  if (!tilted) return not_a_rechart;

  SsiOptions options;
  options.tolerance = tolerance;
  std::vector<std::array<double, 2>> bands;
  for (const CurvedBooleanFaceInfo* face : overlapping) {
    SsiPatch torus_patch;
    torus_patch.surface = *torus_face.surface;
    torus_patch.u = torus_face.u;
    torus_patch.v = torus_face.v;
    SsiPatch plane_patch;
    plane_patch.surface = *face->surface;
    plane_patch.u = face->u;
    plane_patch.v = face->v;
    const Result<SsiResult> cut = ssi(torus_patch, plane_patch, options);
    if (!cut.has_value() || !cut.value().issues.empty()) continue;
    for (const SsiCurve& curve : cut.value().curves) {
      for (const std::vector<Point2d>& chain :
           curved_boolean_cut_chains(curve, true, torus_face, tolerance)) {
        if (chain.empty()) continue;
        double lo = chain.front()[1];
        double hi = lo;
        for (const Point2d& point : chain) {
          lo = std::min(lo, point[1]);
          hi = std::max(hi, point[1]);
        }
        bands.push_back({lo, hi});
      }
    }
  }
  if (bands.empty()) return not_a_rechart;

  std::sort(bands.begin(), bands.end());
  std::vector<std::array<double, 2>> merged;
  merged.reserve(bands.size());
  for (const std::array<double, 2>& band : bands) {
    if (!merged.empty() && band[0] <= merged.back()[1] + 1e-9) {
      merged.back()[1] = std::max(merged.back()[1], band[1]);
    } else {
      merged.push_back(band);
    }
  }
  double margin = 0.0;
  for (const std::array<double, 2>& band : merged) {
    margin = std::max(margin, std::max(std::abs(band[0]), std::abs(band[1])));
  }
  const std::optional<double> midpoint = trim_face_periodic_free_midpoint(
      merged, kCurvedBooleanTwoPi, 1e-9 * (1.0 + margin), 4);
  if (!midpoint.has_value() || !(*midpoint > 0.0)) return not_a_rechart;

  const Result<Brep> rebuilt = make_torus(torus->center, torus->axis, torus->major_radius,
                                          torus->minor_radius, tolerance, *midpoint);
  if (!rebuilt.has_value()) return rebuilt.error();
  const std::vector<SolidId> solids = rebuilt.value().solid_ids();
  if (solids.size() != 1) {
    return Error{Errc::invalid_topology,
                 "boolean_solid_curved: re-charted torus must have exactly one solid",
                 torus_solid.index(), 0u};
  }
  CurvedBooleanRebasedTorus rebased;
  rebased.brep = rebuilt.value();
  rebased.solid = solids.front();
  return std::optional<CurvedBooleanRebasedTorus>{std::move(rebased)};
}

// M4d-5e: recovers the operand's own pcurve for every fragment segment that the
// cut never touched. The split inserts cut endpoints, and the heal steps
// collapse every surviving operand run to two corners plus an exact span, so the
// operand's interior points are gone by the time the assembler runs; they are
// read back from the source face here, in this face's chart and in the direction
// the fragment walks the segment. A segment is matched to the one coedge of that
// face whose edge geometry equals the span and whose stored pcurve ends at the
// segment's own corners; a coedge without a stored pcurve, a partial run and a
// segment with no partner stay disengaged, and those boundaries keep the sampled
// pcurve.
inline std::vector<std::vector<std::optional<std::vector<Point2d>>>> curved_boolean_adopt_pcurves(
    const Brep& brep, const CurvedBooleanFaceInfo& info, const CurvedAssembledFace& face,
    double tolerance) {
  using assemble_curved_detail::assemble_curved_same_circle;
  using assemble_curved_detail::assemble_curved_same_curve;
  struct SourceRun {
    const CircleCurve3* circle = nullptr;
    const NurbsCurve* curve = nullptr;
    std::vector<Point3d> positions;
    std::vector<Point2d> points;
  };
  std::vector<std::vector<std::optional<std::vector<Point2d>>>> spans(face.loops.size());
  const auto& curves = brep.geometry().curves;
  std::vector<SourceRun> runs;
  for (const CoedgeId id : brep.coedge_ids()) {
    const Coedge& coedge = brep.coedge(id);
    if (coedge.face != info.id || coedge.pcurve == kNoGeometry) continue;
    const Edge& edge = brep.edge(coedge.edge);
    if (edge.curve == kNoGeometry || edge.curve >= curves.size()) continue;
    SourceRun run;
    if (const CircleCurve3* circle = std::get_if<CircleCurve3>(&curves[edge.curve])) {
      run.circle = circle;
    } else if (const NurbsCurve* curve = std::get_if<NurbsCurve>(&curves[edge.curve])) {
      run.curve = curve;
    } else {
      continue;
    }
    double previous_u = 0.0;
    bool has_previous_u = false;
    const Result<FaceUvRun> read =
        face_uv_coedge_run(brep, coedge, info.projection, tolerance, previous_u, has_previous_u);
    if (!read.has_value() || read.value().positions.size() < 2u) continue;
    run.positions = read.value().positions;
    run.points = read.value().points;
    runs.push_back(std::move(run));
  }
  if (runs.empty()) return spans;
  const double slack = std::max(8.0 * tolerance, 1e-12);
  for (std::size_t loop = 0; loop < face.loops.size(); ++loop) {
    const std::size_t count = face.loops[loop].size();
    spans[loop].assign(count, std::nullopt);
    if (count < 2u) continue;
    for (std::size_t i = 0; i < count; ++i) {
      const bool has_arc = loop < face.arc_spans.size() && i < face.arc_spans[loop].size() &&
                           face.arc_spans[loop][i].has_value();
      const bool has_curve = loop < face.curve_spans.size() &&
                             i < face.curve_spans[loop].size() &&
                             face.curve_spans[loop][i].has_value();
      if (!has_arc && !has_curve) continue;
      const CircleCurve3* arc_circle = has_arc ? &face.arc_spans[loop][i]->circle : nullptr;
      const NurbsCurve* curve_span = has_curve ? &*face.curve_spans[loop][i] : nullptr;
      const Point3d& start = face.loops[loop][i];
      const Point3d& end = face.loops[loop][(i + 1u) % count];
      for (const SourceRun& run : runs) {
        if (arc_circle != nullptr) {
          if (run.circle == nullptr ||
              !assemble_curved_same_circle(*run.circle, *arc_circle, tolerance)) {
            continue;
          }
        } else {
          // A fragment ring that runs against the operand coedge stores the
          // span's curve reversed; either way the points are the same curve.
          const bool same =
              run.curve != nullptr && assemble_curved_same_curve(*run.curve, *curve_span, tolerance);
          const bool same_reversed =
              run.curve != nullptr &&
              assemble_curved_same_curve(*run.curve, curve_span->reversed(), tolerance);
          if (!same && !same_reversed) continue;
        }
        const bool forward = face_uv_distance(run.positions.front(), start) <= slack &&
                             face_uv_distance(run.positions.back(), end) <= slack;
        const bool backward = face_uv_distance(run.positions.front(), end) <= slack &&
                              face_uv_distance(run.positions.back(), start) <= slack;
        if (!forward && !backward) continue;
        if (forward) {
          spans[loop][i] = run.points;
        } else {
          spans[loop][i] = std::vector<Point2d>(run.points.rbegin(), run.points.rend());
        }
        break;
      }
    }
  }
  return spans;
}

// M4o (D1/D2a): decision for a coincident planar pair. Only planar faces with
// the same unreversed surface direction and a strict nesting of their trimmed
// regions are handled; every other coplanar contact is left to the SSI
// coincident diagnosis. `trim` keeps the outer face after cutting the strictly
// nested inner footprint out of it.
enum class CurvedBooleanCoplanarAction { none, keep, drop, trim };

struct CurvedBooleanCoplanarPairActions {
  CurvedBooleanCoplanarAction a = CurvedBooleanCoplanarAction::none;
  CurvedBooleanCoplanarAction b = CurvedBooleanCoplanarAction::none;
};

inline double curved_boolean_coplanar_segment_distance(const Point2d& a0, const Point2d& a1,
                                                       const Point2d& b0,
                                                       const Point2d& b1) noexcept {
  const double da_x = a1[0] - a0[0];
  const double da_y = a1[1] - a0[1];
  const double db_x = b1[0] - b0[0];
  const double db_y = b1[1] - b0[1];
  const double denominator = da_x * db_y - da_y * db_x;
  const double offset_x = b0[0] - a0[0];
  const double offset_y = b0[1] - a0[1];
  if (denominator != 0.0) {
    const double ta = (offset_x * db_y - offset_y * db_x) / denominator;
    const double tb = (offset_x * da_y - offset_y * da_x) / denominator;
    if (ta >= 0.0 && ta <= 1.0 && tb >= 0.0 && tb <= 1.0) return 0.0;
  }
  const double dab = face_query_point_segment_distance(a0, b0, b1);
  const double dae = face_query_point_segment_distance(a1, b0, b1);
  const double dba = face_query_point_segment_distance(b0, a0, a1);
  const double dbe = face_query_point_segment_distance(b1, a0, a1);
  return std::min(std::min(dab, dae), std::min(dba, dbe));
}

// The outer rings must contain every point of the inner rings, no outer point
// may lie inside the inner region, and the two boundaries must stay separated
// by more than the margin. The segment test is also what rejects a tangency
// at a point that both polygons visit.
inline bool curved_boolean_coplanar_uv_inside_strict(
    const std::vector<std::vector<Point2d>>& inner,
    const std::vector<std::vector<Point2d>>& outer, double margin) noexcept {
  if (inner.empty() || outer.empty()) return false;
  for (const std::vector<Point2d>& ring : inner) {
    if (ring.size() < 3) return false;
    for (const Point2d& point : ring) {
      if (!trim_face_uv_inside(outer, point, 0.0)) return false;
    }
  }
  for (const std::vector<Point2d>& ring : outer) {
    if (ring.size() < 3) return false;
    for (const Point2d& point : ring) {
      if (trim_face_uv_inside(inner, point, 0.0)) return false;
    }
  }
  for (const std::vector<Point2d>& inner_ring : inner) {
    for (std::size_t i = 0; i < inner_ring.size(); ++i) {
      const Point2d& inner0 = inner_ring[i];
      const Point2d& inner1 = inner_ring[(i + 1) % inner_ring.size()];
      for (const std::vector<Point2d>& outer_ring : outer) {
        for (std::size_t j = 0; j < outer_ring.size(); ++j) {
          const Point2d& outer0 = outer_ring[j];
          const Point2d& outer1 = outer_ring[(j + 1) % outer_ring.size()];
          if (curved_boolean_coplanar_segment_distance(inner0, inner1, outer0, outer1) <=
              margin) {
            return false;
          }
        }
      }
    }
  }
  return true;
}

inline CurvedBooleanCoplanarPairActions curved_boolean_coplanar_actions(
    const Brep& a, const CurvedBooleanFaceInfo& face_a, const Brep& b,
    const CurvedBooleanFaceInfo& face_b, SolidBooleanOp op, double tolerance,
    double scale) {
  CurvedBooleanCoplanarPairActions actions;
  // A reversed planar face carries its surface normal in the face flag; only
  // the canonical unreversed planar representation enters D1.
  if (a.face(face_a.id).reversed || b.face(face_b.id).reversed) return actions;
  if (std::get_if<Plane3>(face_a.surface) == nullptr ||
      std::get_if<Plane3>(face_b.surface) == nullptr) {
    return actions;
  }
  const PlaneFrame& frame_a = face_a.projection.frame;
  const PlaneFrame& frame_b = face_b.projection.frame;
  const Vec3d normal_a = frame_a.normal;
  const Vec3d normal_b = frame_b.normal;
  if (!(dot(normal_a, normal_b) > 0.0)) return actions;
  const double angle_limit = std::max(1e-12, tolerance / (2.0 * scale));
  if (!(norm2(cross(normal_a, normal_b)) <= angle_limit)) return actions;
  const auto face_on_plane = [tolerance](const CurvedBooleanFaceInfo& face,
                                         const PlaneFrame& frame) {
    for (const FaceUvLoop& loop : face.loops) {
      for (const Point2d& uv : loop.points) {
        const Point3d point = plane_frame_to_3d(face.projection.frame, uv);
        if (std::abs(dot(point - frame.origin, frame.normal)) > tolerance) return false;
      }
    }
    return true;
  };
  if (!face_on_plane(face_a, frame_b) || !face_on_plane(face_b, frame_a)) return actions;
  const auto loops_in_frame = [](const CurvedBooleanFaceInfo& face,
                                 const PlaneFrame& frame) {
    std::vector<std::vector<Point2d>> loops;
    loops.reserve(face.loops.size());
    for (const FaceUvLoop& loop : face.loops) {
      std::vector<Point2d> ring;
      ring.reserve(loop.points.size());
      for (const Point2d& uv : loop.points) {
        ring.push_back(
            plane_frame_to_2d(frame, plane_frame_to_3d(face.projection.frame, uv)));
      }
      loops.push_back(std::move(ring));
    }
    return loops;
  };
  const std::vector<std::vector<Point2d>> loops_a = loops_in_frame(face_a, frame_a);
  const std::vector<std::vector<Point2d>> loops_b = loops_in_frame(face_b, frame_b);
  const std::vector<std::vector<Point2d>> loops_b_in_a = loops_in_frame(face_b, frame_a);
  const std::vector<std::vector<Point2d>> loops_a_in_b = loops_in_frame(face_a, frame_b);
  const double margin = std::max(8.0 * tolerance, 1e-9 * scale);
  const bool b_inside_a =
      curved_boolean_coplanar_uv_inside_strict(loops_b_in_a, loops_a, margin);
  const bool a_inside_b =
      curved_boolean_coplanar_uv_inside_strict(loops_a_in_b, loops_b, margin);
  if (a_inside_b == b_inside_a) return actions;
  const bool a_is_inner = a_inside_b;
  CurvedBooleanCoplanarAction outer = CurvedBooleanCoplanarAction::none;
  CurvedBooleanCoplanarAction inner = CurvedBooleanCoplanarAction::none;
  switch (op) {
    case SolidBooleanOp::union_:
      outer = CurvedBooleanCoplanarAction::keep;
      inner = CurvedBooleanCoplanarAction::drop;
      break;
    case SolidBooleanOp::intersection:
      outer = CurvedBooleanCoplanarAction::drop;
      inner = CurvedBooleanCoplanarAction::keep;
      break;
    case SolidBooleanOp::difference:
      outer = a_is_inner ? CurvedBooleanCoplanarAction::drop
                         : CurvedBooleanCoplanarAction::trim;
      inner = CurvedBooleanCoplanarAction::drop;
      break;
    case SolidBooleanOp::symmetric_difference:
      outer = CurvedBooleanCoplanarAction::trim;
      inner = CurvedBooleanCoplanarAction::drop;
      break;
  }
  if (a_is_inner) {
    actions.a = inner;
    actions.b = outer;
  } else {
    actions.a = outer;
    actions.b = inner;
  }
  return actions;
}

// M4o (D2a): an outer cap strictly containing the inner cap is trimmed along
// the inner cap's single boundary loop. The loop must be made of whole
// LineCurve3 or NurbsCurve carriers; the cuts use the inner curve projected
// into the outer cap's plane.
inline bool curved_boolean_coplanar_single_loop(const Brep& brep,
                                                const CurvedBooleanFaceInfo& info) noexcept {
  if (info.loops.size() != 1u || info.synthetic_domain || !brep.face_alive(info.id)) {
    return false;
  }
  const Face& face = brep.face(info.id);
  if (face.first_loop.is_null() || !brep.loop_alive(face.first_loop)) return false;
  const Loop& loop = brep.loop(face.first_loop);
  if (!loop.next.is_null() || loop.start.is_null() || !brep.coedge_alive(loop.start)) {
    return false;
  }
  CoedgeId current = loop.start;
  std::size_t count = 0u;
  do {
    if (!brep.coedge_alive(current)) return false;
    const Coedge& coedge = brep.coedge(current);
    if (coedge.loop != face.first_loop || coedge.edge.is_null() ||
        !brep.edge_alive(coedge.edge)) {
      return false;
    }
    ++count;
    if (count > brep.coedge_count()) return false;
    current = coedge.next;
  } while (current != loop.start);
  return count > 0u;
}

inline bool curved_boolean_coplanar_trim_supported(const Brep& inner,
                                                   const CurvedBooleanFaceInfo& inner_info,
                                                   const PlaneFrame& outer_frame,
                                                   double tolerance) noexcept {
  if (!curved_boolean_coplanar_single_loop(inner, inner_info)) return false;
  const Loop& loop = inner.loop(inner.face(inner_info.id).first_loop);
  const GeometryStore& geometry = inner.geometry();
  CoedgeId current = loop.start;
  std::size_t count = 0u;
  do {
    const Coedge& coedge = inner.coedge(current);
    const Edge& edge = inner.edge(coedge.edge);
    if (edge.curve == kNoGeometry || edge.curve >= geometry.curves.size()) return false;
    if (!std::isfinite(edge.t0) || !std::isfinite(edge.t1) || !(edge.t0 < edge.t1)) {
      return false;
    }
    const CurveGeometry& carrier = geometry.curves[edge.curve];
    if (const auto* line = std::get_if<LineCurve3>(&carrier)) {
      if (!line->is_valid()) return false;
      for (const double parameter : {edge.t0, edge.t1}) {
        const Point3d point = line->eval(parameter);
        if (!(std::abs(dot(point - outer_frame.origin, outer_frame.normal)) <= tolerance)) {
          return false;
        }
      }
    } else if (const auto* curve = std::get_if<NurbsCurve>(&carrier)) {
      if (!curve->is_valid()) return false;
      const auto [first, last] = curve->domain();
      if (!(edge.t0 <= first) || !(edge.t1 >= last)) return false;
      for (const Point3d& point : curve->control_points()) {
        if (!(std::abs(dot(point - outer_frame.origin, outer_frame.normal)) <= tolerance)) {
          return false;
        }
      }
    } else {
      return false;
    }
    ++count;
    if (count > inner.coedge_count()) return false;
    current = coedge.next;
  } while (current != loop.start);
  return count >= 2u;
}

inline Result<void> curved_boolean_append_coplanar_trim_cuts(
    const Brep& inner, const CurvedBooleanFaceInfo& inner_info,
    const CurvedBooleanFaceInfo& outer_info, std::vector<FaceCut>& cuts,
    std::vector<NurbsCurve>& cut_curves, double tolerance, std::uint32_t& cut_count) {
  const auto fail = [&]() -> Result<void> {
    return Error{Errc::unsupported,
                 "boolean_solid_curved: coplanar face contact is not supported yet",
                 outer_info.id.index(), inner_info.id.index()};
  };
  if (!curved_boolean_coplanar_trim_supported(inner, inner_info, outer_info.projection.frame,
                                              tolerance)) {
    return fail();
  }
  const Loop& loop = inner.loop(inner.face(inner_info.id).first_loop);
  const PlaneFrame& frame = outer_info.projection.frame;
  std::vector<FaceCut> added_cuts;
  std::vector<NurbsCurve> added_curves;
  CoedgeId current = loop.start;
  std::size_t count = 0u;
  do {
    const Coedge& coedge = inner.coedge(current);
    const Edge& edge = inner.edge(coedge.edge);
    const CurveGeometry& stored = inner.geometry().curves[edge.curve];
    NurbsCurve oriented;
    bool straight = false;
    if (const auto* line = std::get_if<LineCurve3>(&stored)) {
      Point3d p0 = line->eval(edge.t0);
      Point3d p1 = line->eval(edge.t1);
      if (coedge.reversed) std::swap(p0, p1);
      oriented = NurbsCurve(1, {0.0, 0.0, 1.0, 1.0}, {p0, p1}, {1.0, 1.0});
      straight = true;
    } else {
      const auto* curve = std::get_if<NurbsCurve>(&stored);
      if (curve == nullptr) return fail();
      oriented = coedge.reversed ? curve->reversed() : *curve;
    }
    if (!oriented.is_valid()) return fail();
    const auto [first, last] = oriented.domain();
    std::vector<Point3d> samples;
    if (straight) {
      samples.push_back(oriented.eval(first));
      samples.push_back(oriented.eval(last));
    } else {
      for (const double parameter :
           nurbs_chord_parameters(oriented, first, last, tolerance, 16384u)) {
        samples.push_back(oriented.eval(parameter));
      }
    }
    std::vector<Point2d> uv;
    uv.reserve(samples.size());
    for (const Point3d& sample : samples) {
      const Point3d on_plane =
          sample - frame.normal * dot(sample - frame.origin, frame.normal);
      uv.push_back(plane_frame_to_2d(frame, on_plane));
    }
    if (!curved_boolean_push_cut(added_cuts, std::move(uv), tolerance)) return fail();
    std::vector<Point3d> controls;
    controls.reserve(oriented.control_points().size());
    for (const Point3d& control : oriented.control_points()) {
      controls.push_back(control - frame.normal * dot(control - frame.origin, frame.normal));
    }
    NurbsCurve payload(oriented.degree(), oriented.knots(), std::move(controls),
                       oriented.weights());
    if (!payload.is_valid()) return fail();
    added_curves.push_back(std::move(payload));
    ++count;
    if (count > inner.coedge_count()) return fail();
    current = coedge.next;
  } while (current != loop.start);
  if (added_cuts.empty() || added_cuts.size() != added_curves.size()) return fail();
  cuts.insert(cuts.end(), added_cuts.begin(), added_cuts.end());
  cut_curves.insert(cut_curves.end(), added_curves.begin(), added_curves.end());
  cut_count += static_cast<std::uint32_t>(added_cuts.size());
  return Result<void>{};
}

}  // namespace detail

// Boolean combination of two analytic B-rep solids.
//
// `a` / `b` are single-solid documents, `a_solid` / `b_solid` their solids, and
// `op` the regularized operation. The result is a new document with one solid;
// counters in the report are a pure function of the inputs.
// `failure_report`, when non-null, is zero-initialized on entry; at an error
// return it carries the counters accumulated up to that point and is meaningful
// only when the Result is an error. On success it stays zeroed because the
// returned report is authoritative; nullptr is the previous behavior.
// `allow_recharted_torus` is internal: it is set only by the two torus recursion
// sites, after the helper has moved the seam onto a free band. A re-charted
// torus can carry an oblique cut plane that is in neither exact family; every
// public call keeps the exact family requirement.
inline Result<CurvedBooleanResult> boolean_solid_curved(const Brep& a, SolidId a_solid,
                                                        const Brep& b, SolidId b_solid,
                                                        SolidBooleanOp op,
                                                        const CurvedBooleanOptions& options = {},
                                                        CurvedBooleanReport* failure_report = nullptr,
                                                        bool allow_recharted_torus = false) {
  if (failure_report != nullptr) *failure_report = CurvedBooleanReport{};
  // One set of counters serves both the success result and the copy handed to
  // `failure_report` at every early error return.
  CurvedBooleanReport report;
  const auto record_failure = [&report, failure_report]() noexcept {
    if (failure_report != nullptr) *failure_report = report;
  };
  if (!detail::curved_boolean_valid_tolerance(options.tolerance)) {
    record_failure();
    return Error{Errc::tolerance_violation,
                 "boolean_solid_curved: tolerance must be positive and finite", 0u, 0u};
  }
  const double tolerance = options.tolerance;

  const Result<std::vector<FaceId>> faces_a = detail::curved_boolean_operand_faces(a, a_solid);
  if (!faces_a.has_value()) {
    record_failure();
    return faces_a.error();
  }
  const Result<std::vector<FaceId>> faces_b = detail::curved_boolean_operand_faces(b, b_solid);
  if (!faces_b.has_value()) {
    record_failure();
    return faces_b.error();
  }

  std::vector<detail::CurvedBooleanFaceInfo> infos_a;
  infos_a.reserve(faces_a.value().size());
  for (const FaceId id : faces_a.value()) {
    const Result<detail::CurvedBooleanFaceInfo> info =
        detail::curved_boolean_face_info(a, id, tolerance, false);
    if (!info.has_value()) {
      record_failure();
      return info.error();
    }
    infos_a.push_back(info.value());
  }
  std::vector<detail::CurvedBooleanFaceInfo> infos_b;
  infos_b.reserve(faces_b.value().size());
  for (const FaceId id : faces_b.value()) {
    const Result<detail::CurvedBooleanFaceInfo> info =
        detail::curved_boolean_face_info(b, id, tolerance, false);
    if (!info.has_value()) {
      record_failure();
      return info.error();
    }
    infos_b.push_back(info.value());
  }

  // Rim sampling rewrites every arc-bearing loop into a dense polyline on the
  // shared circle.  It is only needed when a NURBS face takes part: an analytic
  // pair keeps its chorded rims, which the analytic boundary crossings land on
  // exactly, and sampling them would leave the two sides of an edge subdivided
  // differently.
  if (detail::curved_boolean_has_nurbs(infos_a) || detail::curved_boolean_has_nurbs(infos_b)) {
    for (std::size_t index = 0; index < infos_a.size(); ++index) {
      const Result<detail::CurvedBooleanFaceInfo> sampled =
          detail::curved_boolean_face_info(a, faces_a.value()[index], tolerance, false);
      if (!sampled.has_value()) {
        record_failure();
        return sampled.error();
      }
      infos_a[index] = sampled.value();
    }
    for (std::size_t index = 0; index < infos_b.size(); ++index) {
      const Result<detail::CurvedBooleanFaceInfo> sampled =
          detail::curved_boolean_face_info(b, faces_b.value()[index], tolerance, false);
      if (!sampled.has_value()) {
        record_failure();
        return sampled.error();
      }
      infos_b[index] = sampled.value();
    }
  }

  // A NURBS-walled operand is cut by plane, cylinder and cone operands in this
  // slice. The cut curve is carried as one NURBS curve per open chain on both
  // faces, so any partner surface outside that set is refused before any cut
  // work. The test is on the operand faces, not on a particular overlapping pair,
  // so a disjoint NURBS/sphere boolean is refused too. Sphere and torus cutters
  // are deferred, as are trimmed (non-whole) cone fragments.
  //
  // Supported tolerance window: the NURBS path is exercised at 1e-4 and 1e-5 in
  // tests/unit/boolean_nurbs_plane_test.cpp and
  // tests/unit/boolean_nurbs_cylinder_test.cpp and by bench_m4d5/bench_m4d5b; the
  // cone lane is exercised at 1e-5 only (tests/unit/boolean_nurbs_cone_test.cpp),
  // because at 1e-4 the coarser trace samples no longer weld across the cut
  // faces. Coarser tolerances are not supported: a clip against a spline wall can
  // leave a fragment thinner than the membership band, and the boolean then
  // refuses with "fragment representative lies on the other solid" rather than
  // guessing its body.
  //
  // Known residuals of this slice (see ADR-0048): the two faces of a cut build
  // their chains through their own projections and are matched by endpoint within
  // 4*tolerance, so a chain that clips differently on each side falls back to a
  // polyline and the assembler can refuse the result; a loop that mixes an exact
  // arc span with a cut curve is healed by whichever span is engaged first.
  {
    const auto has_nurbs = [](const std::vector<detail::CurvedBooleanFaceInfo>& infos) {
      return std::any_of(infos.begin(), infos.end(),
                         [](const detail::CurvedBooleanFaceInfo& info) {
                           return std::get_if<NurbsSurface>(info.surface) != nullptr;
                         });
    };
    const bool a_nurbs = has_nurbs(infos_a);
    const bool b_nurbs = has_nurbs(infos_b);
    if (a_nurbs || b_nurbs) {
      const Brep& partner = a_nurbs ? b : a;
      const SolidId partner_solid = a_nurbs ? b_solid : a_solid;
      if (const char* deferred =
              detail::curved_boolean_deferred_cutter_message(partner, partner_solid)) {
        record_failure();
        return Error{Errc::unsupported, deferred, 0u, 0u};
      }
      if (!detail::curved_boolean_operand_is_plane_cylinder_or_cone(partner, partner_solid)) {
        record_failure();
        return Error{Errc::unsupported,
                     "boolean_solid_curved: NURBS operands need a plane, cylinder or cone operand",
                     0u, 0u};
      }
    }
  }

  // A cone operand is cut by planes and, since M4d-5c, by a NURBS-walled
  // operand whose cut chain is carried as NURBS curves on both fragments. The
  // analytic cone/plane cut circle, the apex fan and the seam-only chart have no
  // analogue for the analytic curved partners, so a cone paired with a cone, a
  // torus, a cylinder or a sphere is still refused before any cut work. The test
  // is on the operand faces, not on a particular overlapping pair: a disjoint
  // cone/torus boolean is still a cone/curved pair this slice does not accept.
  {
    const auto has_cone = [](const std::vector<detail::CurvedBooleanFaceInfo>& infos) {
      return std::any_of(infos.begin(), infos.end(),
                         [](const detail::CurvedBooleanFaceInfo& info) {
                           return std::get_if<Cone3>(info.surface) != nullptr;
                         });
    };
    const auto all_planar_or_nurbs = [](const std::vector<detail::CurvedBooleanFaceInfo>& infos) {
      return std::all_of(infos.begin(), infos.end(),
                         [](const detail::CurvedBooleanFaceInfo& info) {
                           return std::get_if<Plane3>(info.surface) != nullptr ||
                                  std::get_if<NurbsSurface>(info.surface) != nullptr;
                         });
    };
    if ((has_cone(infos_a) && !all_planar_or_nurbs(infos_b)) ||
        (has_cone(infos_b) && !all_planar_or_nurbs(infos_a))) {
      record_failure();
      return Error{Errc::unsupported,
                   "boolean_solid_curved: cone operands only support plane cutters", 0u, 0u};
    }
  }

  // A cone is cut exactly by a plane perpendicular to its axis (a circle) or one
  // that contains the axis (two rulings); see the predicate for why. Check every
  // cone/plane face pair (in either operand order) so an oblique cutter is
  // refused before the splitter produces an ellipse it cannot represent.
  for (std::size_t ia = 0; ia < infos_a.size(); ++ia) {
    for (std::size_t ib = 0; ib < infos_b.size(); ++ib) {
      const detail::CurvedBooleanFaceInfo& face_a = infos_a[ia];
      const detail::CurvedBooleanFaceInfo& face_b = infos_b[ib];
      if (!detail::curved_boolean_bounds_overlap(face_a.bounds, face_b.bounds, tolerance)) {
        continue;
      }
      const Cone3* cone = std::get_if<Cone3>(face_a.surface);
      const Plane3* plane = std::get_if<Plane3>(face_b.surface);
      if (cone == nullptr || plane == nullptr) {
        const Cone3* cone_b = std::get_if<Cone3>(face_b.surface);
        const Plane3* plane_a = std::get_if<Plane3>(face_a.surface);
        if (cone_b == nullptr || plane_a == nullptr) continue;
        cone = cone_b;
        plane = plane_a;
      }
      if (detail::curved_boolean_cone_plane_cut_supported(*cone, *plane, tolerance)) continue;
      record_failure();
      return Error{Errc::unsupported,
                   "boolean_solid_curved: cone cutters must be perpendicular to or contain "
                   "the cone axis; oblique planes are deferred to M3c-3c-4b3",
                   face_a.id.index(), face_b.id.index()};
    }
  }

  // A sphere/sphere pair has no splitter that can follow the seam unless both
  // operands are re-charted onto their centre line first: the cut circle is a
  // latitude of the shared chart only then (see the helper). This runs before the
  // torus gate because a sphere pair has no torus, and before the flipped-fragment
  // pre-check so the helper's diagnostics (not whole spheres, boundaries not
  // crossing) are not masked by a cut that cannot be trimmed.
  if (const auto rebased =
          detail::curved_boolean_rechart_whole_spheres(a, a_solid, b, b_solid, tolerance);
      !rebased.has_value()) {
    record_failure();
    return rebased.error();
  } else if (rebased.value().has_value()) {
    const detail::CurvedBooleanRebasedSpheres& pair = *rebased.value();
    return boolean_solid_curved(pair.a, pair.a_solid, pair.b, pair.b_solid, op, options,
                                failure_report);
  }

  // An oblique plane cuts a whole torus in loops that cross the v seam at
  // different transverse coordinates, which the splitter refuses. The seam of a
  // torus can sit anywhere, so re-chart the torus onto a free band before the
  // torus gate below; the rebuilt pair then takes the ordinary periodic path.
  // The helper returns nullopt for every pair that must keep the existing
  // refusal (not whole, not all-planar, near-aligned planes, misses), so the
  // gate below is unchanged for those.
  if (const auto rebased =
          detail::curved_boolean_rechart_twisted_torus(a, a_solid, b, b_solid, tolerance);
      !rebased.has_value()) {
    record_failure();
    return rebased.error();
  } else if (rebased.value().has_value()) {
    const detail::CurvedBooleanRebasedTorus& pair = *rebased.value();
    return boolean_solid_curved(pair.brep, pair.solid, b, b_solid, op, options, failure_report,
                                true);
  }
  if (const auto rebased =
          detail::curved_boolean_rechart_twisted_torus(b, b_solid, a, a_solid, tolerance);
      !rebased.has_value()) {
    record_failure();
    return rebased.error();
  } else if (rebased.value().has_value()) {
    const detail::CurvedBooleanRebasedTorus& pair = *rebased.value();
    return boolean_solid_curved(a, a_solid, pair.brep, pair.solid, op, options, failure_report,
                                true);
  }

  // A torus is only cut by a plane; overlapping torus/torus and torus/cylinder pairs have no
  // supported cut loops here. Reject them before the flipped-fragment pre-check
  // so the caller gets this diagnostic instead of a later trim failure.
  for (std::size_t ia = 0; ia < infos_a.size(); ++ia) {
    for (std::size_t ib = 0; ib < infos_b.size(); ++ib) {
      const detail::CurvedBooleanFaceInfo& face_a = infos_a[ia];
      const detail::CurvedBooleanFaceInfo& face_b = infos_b[ib];
      if (!detail::curved_boolean_bounds_overlap(face_a.bounds, face_b.bounds, tolerance)) {
        continue;
      }
      const Torus3* torus = std::get_if<Torus3>(face_a.surface);
      const SurfaceGeometry* other = face_b.surface;
      if (torus == nullptr) {
        torus = std::get_if<Torus3>(face_b.surface);
        other = face_a.surface;
      }
      if (torus == nullptr) continue;
      const Plane3* plane = std::get_if<Plane3>(other);
      if (plane == nullptr) {
        record_failure();
        return Error{Errc::unsupported,
                     "boolean_solid_curved: torus operands only support plane cuts; "
                     "torus/torus and torus/curved pairs are deferred to M3c-3",
                     face_a.id.index(), face_b.id.index()};
      }
      // `allow_recharted_torus` is set only by the two re-chart recursion sites
      // above: a torus whose seam was moved onto a free band can take an
      // oblique cut even though the plane is in neither exact family. The
      // allowance is per pair and still excludes the near-aligned bands, so one
      // re-chart cannot widen the contract for the other planes in the pass.
      if (detail::curved_boolean_torus_plane_cut_supported(*plane, *torus, tolerance) ||
          (allow_recharted_torus &&
           detail::curved_boolean_torus_plane_cut_recharted(*plane, *torus))) {
        continue;
      }
      record_failure();
      return Error{Errc::unsupported,
                   "boolean_solid_curved: torus cut plane must be perpendicular to or contain "
                   "the torus axis",
                   face_a.id.index(), face_b.id.index()};
    }
  }

  // A curved fragment whose result interior lies on the side its own surface
  // normal points to must be emitted with a flipped normal, and this driver has
  // no reparameterization for a curved surface (see the harvest lambda below).
  // Decide that from the operation and the operand bounds before any cut work:
  // such a fragment is discarded anyway, and a cut that cannot be traced would
  // otherwise mask the real limitation with a numeric failure.
  // A closed cut chain on a NURBS face is refused below: carrying one would need
  // a closed NURBS payload plus a seam vertex that neither operand owns. The same
  // flag decides how a flipped curved fragment can be baked (see the pre-check
  // below). A closed chain on a planar or other analytic face is not refused: the
  // analytic lane already carries it, and gating that refusal on this per-call
  // flag used to reject every NURBS-bounded solid whose caps meet a closed cutter.
  const bool nurbs_chains =
      detail::curved_boolean_has_nurbs(infos_a) || detail::curved_boolean_has_nurbs(infos_b);

  // Membership is decided against a triangulated copy of the other operand.
  const Result<TriMesh> mesh_a = detail::curved_boolean_solid_mesh(a, infos_a, tolerance);
  if (!mesh_a.has_value()) {
    record_failure();
    return mesh_a.error();
  }
  const Result<TriMesh> mesh_b = detail::curved_boolean_solid_mesh(b, infos_b, tolerance);
  if (!mesh_b.has_value()) {
    record_failure();
    return mesh_b.error();
  }

  double scale = 0.0;
  for (const detail::CurvedBooleanFaceInfo& info : infos_a) {
    for (std::size_t axis = 0; axis < 3; ++axis) {
      scale = std::max(scale, info.bounds.hi[axis] - info.bounds.lo[axis]);
    }
  }
  for (const detail::CurvedBooleanFaceInfo& info : infos_b) {
    for (std::size_t axis = 0; axis < 3; ++axis) {
      scale = std::max(scale, info.bounds.hi[axis] - info.bounds.lo[axis]);
    }
  }
  if (!(scale > 0.0)) scale = 1.0;

  // Decide the strictly nested, same-direction planar pairs before SSI runs.
  // D1 keeps or drops whole faces; D2a trims the outer cap of an outer-minus-
  // inner pair along the inner cap's boundary. A handled face's other face
  // pairs must not hand it to the cut machinery. Conflicting actions or trim
  // partners keep the existing coplanar error.
  std::vector<detail::CurvedBooleanCoplanarAction> coplanar_a(
      infos_a.size(), detail::CurvedBooleanCoplanarAction::none);
  std::vector<detail::CurvedBooleanCoplanarAction> coplanar_b(
      infos_b.size(), detail::CurvedBooleanCoplanarAction::none);
  constexpr std::size_t kNoCoplanarTrim = std::numeric_limits<std::size_t>::max();
  std::vector<std::size_t> trim_partner_a(infos_a.size(), kNoCoplanarTrim);
  std::vector<std::size_t> trim_partner_b(infos_b.size(), kNoCoplanarTrim);
  for (std::size_t ia = 0; ia < infos_a.size(); ++ia) {
    for (std::size_t ib = 0; ib < infos_b.size(); ++ib) {
      if (!detail::curved_boolean_bounds_overlap(infos_a[ia].bounds, infos_b[ib].bounds,
                                                 tolerance)) {
        continue;
      }
      const detail::CurvedBooleanCoplanarPairActions pair =
          detail::curved_boolean_coplanar_actions(a, infos_a[ia], b, infos_b[ib], op,
                                                  tolerance, scale);
      const auto none = detail::CurvedBooleanCoplanarAction::none;
      if (pair.a == none && pair.b == none) continue;
      const bool conflict_a =
          pair.a != none && coplanar_a[ia] != none && coplanar_a[ia] != pair.a;
      const bool conflict_b =
          pair.b != none && coplanar_b[ib] != none && coplanar_b[ib] != pair.b;
      if (conflict_a || conflict_b) {
        record_failure();
        return Error{Errc::unsupported,
                     "boolean_solid_curved: coplanar face contact is not supported yet",
                     infos_a[ia].id.index(), infos_b[ib].id.index()};
      }
      if (pair.a == detail::CurvedBooleanCoplanarAction::trim ||
          pair.b == detail::CurvedBooleanCoplanarAction::trim) {
        if (trim_partner_a[ia] != kNoCoplanarTrim || trim_partner_b[ib] != kNoCoplanarTrim) {
          record_failure();
          return Error{Errc::unsupported,
                       "boolean_solid_curved: coplanar face contact is not supported yet",
                       infos_a[ia].id.index(), infos_b[ib].id.index()};
        }
        const bool a_is_outer = pair.a == detail::CurvedBooleanCoplanarAction::trim;
        const detail::CurvedBooleanFaceInfo& outer_info = a_is_outer ? infos_a[ia] : infos_b[ib];
        const detail::CurvedBooleanFaceInfo& inner_info = a_is_outer ? infos_b[ib] : infos_a[ia];
        const Brep& outer_brep = a_is_outer ? a : b;
        const Brep& inner_brep = a_is_outer ? b : a;
        if (!detail::curved_boolean_coplanar_single_loop(outer_brep, outer_info) ||
            !detail::curved_boolean_coplanar_trim_supported(inner_brep, inner_info,
                                                             outer_info.projection.frame,
                                                             tolerance)) {
          record_failure();
          return Error{Errc::unsupported,
                       "boolean_solid_curved: coplanar face contact is not supported yet",
                       infos_a[ia].id.index(), infos_b[ib].id.index()};
        }
        trim_partner_a[ia] = ib;
        trim_partner_b[ib] = ia;
      }
      if (pair.a != none) coplanar_a[ia] = pair.a;
      if (pair.b != none) coplanar_b[ib] = pair.b;
    }
  }

  // A curved fragment whose result interior lies on the side its own surface
  // normal points to must be emitted with a flipped normal, and this driver has
  // no reparameterization for a curved surface (see the harvest lambda below).
  // Decide that from the operation and the operand bounds before any cut work:
  // such a fragment is discarded anyway, and a cut that cannot be traced would
  // otherwise mask the real limitation with a numeric failure. This runs after
  // the coplanar decision so an unsupported nested cap (for example a
  // CircleCurve3-bounded inner wall) keeps the coplanar refusal rather than
  // being masked by a flipped-wall refusal.
  {
    const auto operand_bounds =
        [](const std::vector<detail::CurvedBooleanFaceInfo>& infos) {
          detail::CurvedBooleanBounds bounds{};
          bool valid = false;
          for (const detail::CurvedBooleanFaceInfo& info : infos) {
            for (std::size_t axis = 0; axis < 3; ++axis) {
              if (!valid || info.bounds.lo[axis] < bounds.lo[axis]) {
                bounds.lo[axis] = info.bounds.lo[axis];
              }
              if (!valid || info.bounds.hi[axis] > bounds.hi[axis]) {
                bounds.hi[axis] = info.bounds.hi[axis];
              }
            }
            valid = true;
          }
          return bounds;
        };
    const detail::CurvedBooleanBounds bounds_a = operand_bounds(infos_a);
    const detail::CurvedBooleanBounds bounds_b = operand_bounds(infos_b);
    if (detail::curved_boolean_bounds_overlap(bounds_a, bounds_b, tolerance)) {
      const auto flipped_face =
          [op, nurbs_chains](const Brep& operand,
               const std::vector<detail::CurvedBooleanFaceInfo>& infos,
               bool from_a) -> std::optional<std::uint32_t> {
        for (const detail::CurvedBooleanFaceInfo& info : infos) {
          if (std::holds_alternative<Plane3>(*info.surface)) continue;
          // A spherical fragment can be emitted with a flipped normal: the
          // harvest reverses its rings and keeps the sphere surface, so it must
          // not be deferred by this pre-check. A NURBS fragment is emitted the
          // same way: it keeps its charted surface and carries the flipped
          // orientation in the `reversed` face flag, which is the sign the
          // volume integral multiplies by. Every other curved surface still has
          // no reparameterization and is rejected below.
          if (std::holds_alternative<Sphere3>(*info.surface)) continue;
          if (std::holds_alternative<NurbsSurface>(*info.surface)) continue;
          // A cone fragment is emitted the same way: the harvest keeps the
          // charted cone and carries the flipped orientation in the `reversed`
          // face flag, so this pre-check must not defer it either.
          if (std::holds_alternative<Cone3>(*info.surface)) continue;
          // A cylinder with the result interior on its normal side is the same
          // surface walked the other way: negating the chart's x axis mirrors
          // the angle parameter and flips the radial normal, so the harvest can
          // keep the surface and let the face flag carry the orientation. That
          // bake belongs to the NURBS lane (its cutter walls are flipped); an
          // analytic pair keeps the deferral contract the curved booleans had.
          if (nurbs_chains && std::holds_alternative<Cylinder3>(*info.surface)) continue;
          const bool reversed = operand.face(info.id).reversed;
          for (const bool other_in : {false, true}) {
            const bool keep_plus =
                from_a ? detail::solid_boolean_member(false, other_in, op)
                       : detail::solid_boolean_member(other_in, false, op);
            const bool keep_minus =
                from_a ? detail::solid_boolean_member(true, other_in, op)
                       : detail::solid_boolean_member(other_in, true, op);
            if (keep_plus == keep_minus) continue;
            if (reversed == keep_plus) continue;
            return static_cast<std::uint32_t>(info.id.index());
          }
        }
        return std::nullopt;
      };
      std::optional<std::uint32_t> flipped = flipped_face(a, infos_a, true);
      if (!flipped.has_value()) flipped = flipped_face(b, infos_b, false);
      if (flipped.has_value()) {
        record_failure();
        return Error{Errc::unsupported,
                     "boolean_solid_curved: flipped curved fragments are not supported yet",
                     flipped.value(), 0u};
      }
    }
  }

  SsiOptions ssi_options;
  ssi_options.tolerance = tolerance;
  ssi_options.analytic_sphere_plane = false;

  std::vector<std::vector<FaceCut>> cuts_a(infos_a.size());
  std::vector<std::vector<FaceCut>> cuts_b(infos_b.size());
  std::vector<std::vector<CircleCurve3>> circles_a(infos_a.size());
  std::vector<std::vector<CircleCurve3>> circles_b(infos_b.size());
  // One curve per accepted cut piece, aligned entry for entry with cuts_a and
  // cuts_b: a cut that carries no curve payload holds an invalid placeholder,
  // so dropping a cut can drop its curve at the same index. Handed to the
  // fragment healing pass so a whole cut chain becomes one edge instead of one
  // edge per SSI sample.
  std::vector<std::vector<NurbsCurve>> cut_curves_a(infos_a.size());
  std::vector<std::vector<NurbsCurve>> cut_curves_b(infos_b.size());

  // D2a: put the strict inner boundary onto the outer cap before SSI runs.
  // The outer cap is already excluded from SSI by its trim action.
  for (std::size_t ia = 0; ia < infos_a.size(); ++ia) {
    if (coplanar_a[ia] != detail::CurvedBooleanCoplanarAction::trim) continue;
    const std::size_t ib = trim_partner_a[ia];
    if (ib >= infos_b.size()) {
      record_failure();
      return Error{Errc::unsupported,
                   "boolean_solid_curved: coplanar face contact is not supported yet", 0u, 0u};
    }
    const Result<void> added = detail::curved_boolean_append_coplanar_trim_cuts(
        b, infos_b[ib], infos_a[ia], cuts_a[ia], cut_curves_a[ia], tolerance, report.cuts);
    if (!added.has_value()) {
      record_failure();
      return added.error();
    }
  }
  for (std::size_t ib = 0; ib < infos_b.size(); ++ib) {
    if (coplanar_b[ib] != detail::CurvedBooleanCoplanarAction::trim) continue;
    const std::size_t ia = trim_partner_b[ib];
    if (ia >= infos_a.size()) {
      record_failure();
      return Error{Errc::unsupported,
                   "boolean_solid_curved: coplanar face contact is not supported yet", 0u, 0u};
    }
    const Result<void> added = detail::curved_boolean_append_coplanar_trim_cuts(
        a, infos_a[ia], infos_b[ib], cuts_b[ib], cut_curves_b[ib], tolerance, report.cuts);
    if (!added.has_value()) {
      record_failure();
      return added.error();
    }
  }


  for (std::size_t ia = 0; ia < infos_a.size(); ++ia) {
    for (std::size_t ib = 0; ib < infos_b.size(); ++ib) {
      const detail::CurvedBooleanFaceInfo& face_a = infos_a[ia];
      const detail::CurvedBooleanFaceInfo& face_b = infos_b[ib];
      if (!detail::curved_boolean_bounds_overlap(face_a.bounds, face_b.bounds, tolerance)) {
        continue;
      }
      ++report.face_pairs;

      if (coplanar_a[ia] != detail::CurvedBooleanCoplanarAction::none ||
          coplanar_b[ib] != detail::CurvedBooleanCoplanarAction::none) {
        continue;
      }

      // When a plane has the whole NURBS operand on one closed side it cannot
      // cut that operand: the pair only touches the plane tangentially. Skip
      // that pair instead of asking the intersector for a curve that does not
      // exist (see curved_boolean_nurbs_plane_tangent_contact).
      if (detail::curved_boolean_nurbs_plane_tangent_contact(face_a, face_b, infos_a,
                                                             infos_b, tolerance)) {
        continue;
      }

      SsiPatch patch_a;
      patch_a.surface = *face_a.surface;
      patch_a.u = face_a.u;
      patch_a.v = face_a.v;
      SsiPatch patch_b;
      patch_b.surface = *face_b.surface;
      patch_b.u = face_b.u;
      patch_b.v = face_b.v;

      const Result<SsiResult> intersected = ssi(patch_a, patch_b, ssi_options);
      if (!intersected.has_value()) {
        record_failure();
        return Error{Errc::numeric_failure, "boolean_solid_curved: cut curve did not converge",
                     face_a.id.index(), face_b.id.index()};
      }
      if (!intersected.value().issues.empty()) {
        bool skip_pair = true;
        for (const SsiIssue& issue : intersected.value().issues) {
          switch (issue.code) {
            case SsiDiagnostic::coincident:
              record_failure();
              return Error{Errc::unsupported,
                           "boolean_solid_curved: coplanar face contact is not supported yet",
                           face_a.id.index(), face_b.id.index()};
            case SsiDiagnostic::tangent_contact:
              record_failure();
              return Error{Errc::unsupported,
                           "boolean_solid_curved: tangent face contact is not supported yet",
                           face_a.id.index(), face_b.id.index()};
            case SsiDiagnostic::no_convergence:
              record_failure();
              return Error{Errc::numeric_failure,
                           "boolean_solid_curved: cut curve did not converge",
                           face_a.id.index(), face_b.id.index()};
            case SsiDiagnostic::degenerate_patch:
              break;
            case SsiDiagnostic::none:
              skip_pair = false;
              break;
          }
        }
        if (skip_pair) continue;
      }
      report.max_cut_residual = std::max(report.max_cut_residual, intersected.value().max_residual);

      const std::vector<CircleCurve3> pair_circles = detail::curved_boolean_pair_circles(
          *face_a.surface, face_a.projection.frame, *face_b.surface, face_b.projection.frame,
          tolerance);
      for (const CircleCurve3& circle : pair_circles) {
        circles_a[ia].push_back(circle);
        circles_b[ib].push_back(circle);
      }

      for (const SsiCurve& curve : intersected.value().curves) {
        std::vector<std::vector<Point2d>> chains_a =
            detail::curved_boolean_cut_chains(curve, true, face_a, tolerance, nurbs_chains);
        std::vector<std::vector<Point2d>> chains_b =
            detail::curved_boolean_cut_chains(curve, false, face_b, tolerance, nurbs_chains);
        // Both faces must name the rim by the same vertex sequence. A closed
        // cut on the periodic side starts at the seam crossing, so the other
        // side's copy is re-based onto that crossing point.
        if (curve.closed && chains_a.size() == 1 && chains_b.size() == 1 &&
            face_a.projection.periodic_u() != face_b.projection.periodic_u()) {
          const bool periodic_a = face_a.projection.periodic_u();
          const auto& seam_face = periodic_a ? face_a : face_b;
          const auto& plain_face = periodic_a ? face_b : face_a;
          std::vector<Point2d>& seam_chain = periodic_a ? chains_a.front() : chains_b.front();
          std::vector<Point2d>& other_chain = periodic_a ? chains_b.front() : chains_a.front();
          // The seam crossing recorded in uv is an interpolation between the
          // two samples next to the seam. On an oblique cut that interpolation
          // misses the plane by a chord sag, so solve the crossing on the seam
          // meridian first; an exact crossing keeps its exact value.
          const Torus3* seam_torus = std::get_if<Torus3>(seam_face.surface);
          const Plane3* plain_plane = std::get_if<Plane3>(plain_face.surface);
          bool seam_refined = false;
          if (seam_torus != nullptr && plain_plane != nullptr &&
              std::abs(seam_chain.front()[1] - seam_chain.back()[1]) <= tolerance) {
            Point2d refined = seam_chain.front();
            if (detail::curved_boolean_refine_torus_seam(refined, *seam_torus, *plain_plane,
                                                         tolerance)) {
              seam_chain.front()[1] = refined[1];
              seam_chain.back()[1] = refined[1];
              seam_refined = true;
            }
          }
          const Result<Point3d> rim_start =
              detail::face_uv_eval(seam_face.projection, seam_chain.front());
          bool rebased_ok = false;
          if (rim_start.has_value()) {
            rebased_ok = detail::curved_boolean_rebase_closed_chain(
                other_chain, rim_start.value(), plain_face.projection, tolerance);
          }
          if (rebased_ok && seam_refined) {
            // The intersector's closed cut repeats its first sample by rounding,
            // and splitting the curve by patch can leave that sample one ulp
            // away from the seam the torus chain starts at. The periodic chain
            // drops it; drop the partner's copy so both rims name one vertex.
            const double seam_band = 2.0 * tolerance;
            const auto coincides = [&](const Point2d& uv) {
              const Result<Point3d> point = detail::face_uv_eval(plain_face.projection, uv);
              if (!point.has_value()) return false;
              const Vec3d span = point.value() - rim_start.value();
              return std::sqrt(dot(span, span)) <= seam_band;
            };
            std::vector<Point2d> kept;
            kept.reserve(other_chain.size());
            kept.push_back(other_chain.front());
            for (std::size_t index = 1; index + 1 < other_chain.size(); ++index) {
              if (!coincides(other_chain[index])) kept.push_back(other_chain[index]);
            }
            if (other_chain.size() > 1) kept.push_back(other_chain.back());
            other_chain = std::move(kept);
          }
        }
        const CircleCurve3* snap_circle = pair_circles.empty() ? nullptr : &pair_circles.front();
        for (std::vector<Point2d>& chain : chains_a) {
          for (std::vector<Point2d>& piece : detail::curved_boolean_clip_pair(
                   face_a, chain, face_b, snap_circle, tolerance)) {
            const std::vector<Point2d> kept = piece;
            const bool closed = detail::curved_boolean_chain_is_closed(face_a, kept, tolerance);
            if (detail::curved_boolean_push_cut(cuts_a[ia], std::move(piece), tolerance)) {
              ++report.cuts;
              // Only a NURBS operand needs the curve payload: analytic/analytic
              // pairs keep their exact circle healing, which a degree-one chain
              // would replace with a polyline. A closed chain on the analytic
              // partner of a NURBS face needs the payload too: the two sides of
              // the shared edge must carry the same closed curve so their seam
              // vertices weld.
              const bool this_nurbs = std::holds_alternative<NurbsSurface>(*face_a.surface);
              const bool other_nurbs = std::holds_alternative<NurbsSurface>(*face_b.surface);
              if (nurbs_chains && (!closed || this_nurbs || other_nurbs)) {
                const Result<NurbsCurve> span =
                    detail::curved_boolean_chain_curve(face_a, kept, tolerance,
                                                       closed ? &face_b : nullptr);
                if (!span.has_value()) {
                  record_failure();
                  return span.error();
                }
                cut_curves_a[ia].push_back(span.value());
              } else {
                cut_curves_a[ia].push_back(NurbsCurve{});
              }
            }
          }
        }
        for (std::vector<Point2d>& chain : chains_b) {
          for (std::vector<Point2d>& piece : detail::curved_boolean_clip_pair(
                   face_b, chain, face_a, snap_circle, tolerance)) {
            const std::vector<Point2d> kept = piece;
            const bool closed = detail::curved_boolean_chain_is_closed(face_b, kept, tolerance);
            if (detail::curved_boolean_push_cut(cuts_b[ib], std::move(piece), tolerance)) {
              ++report.cuts;
              // A closed chain on the analytic partner of a NURBS face carries
              // the same payload as the NURBS side; analytic/analytic pairs keep
              // their exact circle healing.
              const bool this_nurbs = std::holds_alternative<NurbsSurface>(*face_b.surface);
              const bool other_nurbs = std::holds_alternative<NurbsSurface>(*face_a.surface);
              if (nurbs_chains && (!closed || this_nurbs || other_nurbs)) {
                const Result<NurbsCurve> span =
                    detail::curved_boolean_chain_curve(face_b, kept, tolerance,
                                                       closed ? &face_a : nullptr);
                if (!span.has_value()) {
                  record_failure();
                  return span.error();
                }
                cut_curves_b[ib].push_back(span.value());
              } else {
                cut_curves_b[ib].push_back(NurbsCurve{});
              }
            }
          }
        }
      }
    }
  }

  struct CurvedBooleanCandidate {
    CurvedAssembledFace face;
    bool from_a = true;
    FaceId source{};
  };
  std::vector<CurvedBooleanCandidate> kept;

  // Splits every face, heals its circular cut chains and keeps the fragments the
  // membership rule puts on the result boundary.
  detail::curved_boolean_unify_cut_curves(cut_curves_b, cut_curves_a, tolerance);
  detail::curved_boolean_unify_cut_curves(cut_curves_a, cut_curves_b, tolerance);

  // Weld slack shared by the trim corner snapping, the curve healing and the
  // assembled vertices: a corner the other operand pins to its own boundary is
  // off this operand by the chord deviation of its rim, and every stage that
  // compares two such corners has to accept that deviation or the faces of one
  // edge stop agreeing.
  const double weld = std::max(64.0 * tolerance, 1e-9 * scale);
  auto harvest = [&](const Brep& brep, const std::vector<detail::CurvedBooleanFaceInfo>& infos,
                     const std::vector<std::vector<FaceCut>>& cuts,
                     const std::vector<std::vector<CircleCurve3>>& circles,
                     const std::vector<std::vector<NurbsCurve>>& cut_curves,
                     const std::vector<detail::CurvedBooleanCoplanarAction>& coplanar_actions,
                     const std::vector<std::size_t>& coplanar_partners,
                     const std::vector<detail::CurvedBooleanFaceInfo>& other_infos,
                     const TriMesh& other, bool from_a) -> Result<void> {
    // The operand's faces carry boundary pcurves sampled when it was built, at
    // the tolerance its B-rep records. This cut's tolerance does not refine
    // that stored sampling, so it is the floor under the strict healing window.
    // The donor operand stays out of it: its straight seam payloads are exact,
    // and its own faces are harvested separately with its own tolerance.
    double input_tolerance = 0.0;
    for (const SolidId solid_id : brep.solid_ids()) {
      const double recorded = brep.solid(solid_id).tol;
      if (std::isfinite(recorded) && recorded > input_tolerance) input_tolerance = recorded;
    }
    for (std::size_t index = 0; index < infos.size(); ++index) {
      const detail::CurvedBooleanFaceInfo& info = infos[index];
      const detail::CurvedBooleanCoplanarAction coplanar = coplanar_actions[index];
      if (coplanar == detail::CurvedBooleanCoplanarAction::drop) {
        ++report.dropped;
        continue;
      }
      // A retained coplanar cap is kept whole: no cut exists on it, and
      // reclassifying it against the other operand would reverse the very
      // membership decision that selected it. It still goes through the normal
      // split/heal/canonicalization path so its exact arcs and topology keep
      // agreeing with the retained walls.
      const bool keep_whole = coplanar == detail::CurvedBooleanCoplanarAction::keep;
      const bool trim_outer = coplanar == detail::CurvedBooleanCoplanarAction::trim;
      const detail::CurvedBooleanFaceInfo* trim_inner = nullptr;
      if (trim_outer) {
        const std::size_t partner = coplanar_partners[index];
        if (partner < other_infos.size()) trim_inner = &other_infos[partner];
      }
      // A whole-cone operand's base rim is the seam-only chart's synthetic
      // bottom side: it arrives as straight chords while the cone's own base
      // cap already carries the exact analytic arcs. Healing both fragments
      // with the cone's base circle re-engages the same arc run on each side,
      // so the shared rim agrees on one circle and one subdivision.
      std::vector<CircleCurve3> heal_circles = circles[index];
      for (const detail::CurvedBooleanFaceInfo& cone_info : infos) {
        const Cone3* cone = std::get_if<Cone3>(cone_info.surface);
        if (cone == nullptr || !(cone->radius > 0.0)) continue;
        heal_circles.push_back(CircleCurve3{cone->origin, cone->x_axis,
                                            cross(cone->axis, cone->x_axis), cone->radius});
      }
      std::vector<FaceCut> kept_cuts;
      const std::vector<FaceCut>* face_cuts = &cuts[index];
      std::vector<char> boundary_mask;
      if (!cuts[index].empty() &&
          cut_curves[index].size() == cuts[index].size()) {
        const Result<std::vector<char>> boundary =
            trim_face_boundary_cut_mask(brep, info.id, cuts[index], tolerance);
        if (!boundary.has_value()) {
          record_failure();
          return boundary.error();
        }
        boundary_mask = boundary.value();
        bool any_dropped = false;
        for (const char dropped : boundary_mask) {
          if (dropped != 0) {
            any_dropped = true;
            break;
          }
        }
        if (any_dropped) {
          kept_cuts.reserve(cuts[index].size());
          for (std::size_t ci = 0; ci < cuts[index].size(); ++ci) {
            if (boundary.value()[ci] != 0) continue;
            kept_cuts.push_back(cuts[index][ci]);
          }
          face_cuts = &kept_cuts;
        }
      }
      // Straight edges of the other operand come first: a cut chain that
      // follows an existing edge (for example a plane through a NURBS patch
      // seam) must take that exact segment instead of a chain charted on the
      // other side of the seam.
      std::vector<NurbsCurve> heal_curves;
      const Brep& donor_operand = from_a ? b : a;
      for (const EdgeId edge_id : donor_operand.edge_ids()) {
        const Edge& edge = donor_operand.edge(edge_id);
        if (edge.curve == kNoGeometry) continue;
        const auto& curves = donor_operand.geometry().curves;
        if (edge.curve >= curves.size()) continue;
        const NurbsCurve* nurbs = std::get_if<NurbsCurve>(&curves[edge.curve]);
        if (nurbs == nullptr || !nurbs->is_valid()) continue;
        if (nurbs->degree() != 1 || nurbs->control_points().size() != 2u) continue;
        heal_curves.push_back(*nurbs);
      }
      for (std::size_t ci = 0; ci < cut_curves[index].size(); ++ci) {
        if (ci < boundary_mask.size() && boundary_mask[ci] != 0) continue;
        if (cut_curves[index][ci].is_valid()) heal_curves.push_back(cut_curves[index][ci]);
      }
      // Own curved boundary edges still heal the arcs of a trimmed face.
      for (const CoedgeId coedge_id : brep.coedge_ids()) {
        const Coedge& coedge = brep.coedge(coedge_id);
        if (coedge.face != info.id) continue;
        const Edge& edge = brep.edge(coedge.edge);
        if (edge.curve == kNoGeometry) continue;
        const auto& curves = brep.geometry().curves;
        if (edge.curve >= curves.size()) continue;
        const NurbsCurve* nurbs = std::get_if<NurbsCurve>(&curves[edge.curve]);
        if (nurbs == nullptr || !nurbs->is_valid() || nurbs->degree() < 2) continue;
        heal_curves.push_back(*nurbs);
      }
      const Result<std::vector<CurvedFragment>> split =
          split_face_curved(brep, info.id, *face_cuts, tolerance);
      if (!split.has_value()) {
        record_failure();
        return split.error();
      }
      for (CurvedFragment fragment : split.value()) {
        if (fragment.loops.empty()) continue;
        ++report.fragments;
        const Result<void> healed_curves =
            detail::split_solid_heal_fragment_curves(fragment, heal_curves, weld,
                                                     input_tolerance);
        if (!healed_curves.has_value()) {
          record_failure();
          return healed_curves.error();
        }
        const Result<void> healed =
            detail::split_solid_heal_fragment(fragment, heal_circles, tolerance);
        if (!healed.has_value()) {
          record_failure();
          return healed.error();
        }
        // A kept coplanar cap is already decided: its interior is the side its
        // unreversed plane points away from (keep_plus false), matching the
        // original face orientation without any flip.
        bool keep_plus = false;
        bool keep_minus = true;
        if (trim_outer) {
          if (trim_inner == nullptr || trim_inner->surface == nullptr ||
              std::get_if<Plane3>(trim_inner->surface) == nullptr) {
            record_failure();
            return Error{Errc::unsupported,
                         "boolean_solid_curved: coplanar face contact is not supported yet",
                         info.id.index(), 0u};
          }
          const std::vector<std::vector<Point2d>> inner_loops =
              detail::curved_boolean_region_loops(*trim_inner);
          bool trim_classified = false;
          bool inside_inner = false;
          for (const Point2d& candidate :
               detail::curved_boolean_representatives(fragment.loops_uv)) {
            const Point3d point = detail::face_uv_eval(info.projection, candidate);
            const Result<Point2d> projected =
                detail::face_uv_project(trim_inner->projection, point, 0.0, false);
            if (!projected.has_value()) {
              record_failure();
              return projected.error();
            }
            if (detail::trim_face_uv_on_ring(inner_loops, projected.value(), tolerance)) {
              continue;
            }
            inside_inner =
                detail::trim_face_uv_inside(inner_loops, projected.value(), 0.0);
            trim_classified = true;
            break;
          }
          if (!trim_classified) {
            record_failure();
            return Error{Errc::numeric_failure,
                         "boolean_solid_curved: fragment representative lies on the other solid",
                         info.id.index(), 0u};
          }
          if (inside_inner) {
            ++report.dropped;
            continue;
          }
        } else if (!keep_whole) {
          // Classification is a numeric membership test, so a probe point that
          // lands on the other body's shell is ambiguous. Walk the fragment's
          // candidates from the deepest inradius inward and take the first answer.
          bool classified = false;
          bool other_in = false;
          for (const Point2d& candidate :
               detail::curved_boolean_representatives(fragment.loops_uv)) {
            // The probe is a numeric membership test with an on-surface band. A
            // fragment that grazes the other body starts out entirely inside that
            // band, so the band is narrowed until the point falls clearly to one
            // side; the geometry does not change, only the question gets sharper.
            bool done = false;
            for (const double band : {tolerance, 0.25 * tolerance, 0.0625 * tolerance}) {
              const Result<bool> probe = point_in_tessellation(
                  other, detail::face_uv_eval(info.projection, candidate), band);
              if (probe.has_value()) {
                classified = true;
                other_in = probe.value();
                done = true;
                break;
              }
              if (probe.error().code != Errc::numeric_failure) {
                record_failure();
                return probe.error();
              }
            }
            if (done) {
              break;
            }
          }
          if (!classified) {
            record_failure();
            return Error{Errc::numeric_failure,
                         "boolean_solid_curved: fragment representative lies on the other solid",
                         info.id.index(), 0u};
          }
          keep_plus =
              from_a ? detail::solid_boolean_member(false, other_in, op)
                     : detail::solid_boolean_member(other_in, false, op);
          keep_minus =
              from_a ? detail::solid_boolean_member(true, other_in, op)
                     : detail::solid_boolean_member(other_in, true, op);
        }
        if (keep_plus == keep_minus) {
          ++report.dropped;
          continue;
        }

        CurvedAssembledFace assembled;
        assembled.surface = *info.surface;
        assembled.loops = std::move(fragment.loops);
        assembled.loops_uv = std::move(fragment.loops_uv);
        assembled.arc_spans = std::move(fragment.arc_spans);
        assembled.curve_spans = std::move(fragment.curve_spans);
        assembled.reversed = false;
        if (!assembled.curve_spans.empty() &&
            assembled.curve_spans.size() != assembled.loops.size()) {
          assembled.curve_spans.resize(assembled.loops.size());
        }
        for (std::size_t loop = 0; loop < assembled.curve_spans.size(); ++loop) {
          if (assembled.curve_spans[loop].size() != assembled.loops[loop].size()) {
            assembled.curve_spans[loop].assign(assembled.loops[loop].size(), std::nullopt);
          }
        }
        // The synthetic-domain splitter emits no arc provenance at all; an
        // empty vector means "no arcs", while one ring per loop with empty
        // rings would mean "arcs are missing" to the assembler. Resize only a
        // partially filled vector. Defensive: no public input currently reaches
        // this branch; watch it if a splitter starts emitting partial spans.
        if (!assembled.arc_spans.empty() &&
            assembled.arc_spans.size() != assembled.loops.size()) {
          assembled.arc_spans.resize(assembled.loops.size());
        }
        if (assembled.loops_uv.size() != assembled.loops.size()) {
          assembled.loops_uv.resize(assembled.loops.size());
        }
        // M4d-5e: hand every untouched segment the operand's own pcurve before
        // the rings can be reversed or re-charted. The stored points are gone by
        // this point in the pipeline (the split inserts cut endpoints and the
        // heal steps collapse each surviving run to two corners plus an exact
        // span), so they are read back from the source face here.
        assembled.pcurve_spans =
            detail::curved_boolean_adopt_pcurves(brep, info, assembled, tolerance);
        // Ring winding invariant: counter-clockwise about the surface normal in
        // the face's (u, v) frame. `split_face_curved` inherits the winding of
        // the source face's loops, which is only guaranteed for an unreversed
        // face, so a reversed fragment is normalized here rather than handed to
        // the assembler and to the volume integral as-is.
        if (!assembled.loops_uv.empty() &&
            detail::curved_boolean_uv_area(assembled.loops_uv.front()) < 0.0) {
          detail::curved_boolean_reverse_rings(assembled.loops, assembled.loops_uv,
                                               assembled.arc_spans, assembled.curve_spans,
                                               assembled.pcurve_spans);
        }
        // A fragment whose result interior lies on the side its own surface
        // normal points to needs that normal flipped, exactly as
        // `detail::solid_boolean_classify_face` negates the plane it emits. Two
        // faces sharing a cut edge must walk it in opposite directions, so the
        // rings are reversed in every case, and a planar face is re-expressed
        // with the flipped normal baked into its plane (parameters reprojected
        // into the new frame) so that `reversed` stays false. A sphere, a NURBS
        // wall and a cone cannot be reparameterized that way, so their fragments
        // keep the charted surface and carry the flipped orientation in the
        // `reversed` face flag, which is also the sign `curved_solid_volume`
        // multiplies the integral by. A cylinder mirrors its chart's x axis
        // below; every other curved surface is deferred instead of being emitted
        // with an orientation the volume integral would misread.
        const bool flip = brep.face(info.id).reversed != keep_plus;
        if (flip && (std::holds_alternative<Sphere3>(assembled.surface) ||
                     std::holds_alternative<NurbsSurface>(assembled.surface) ||
                     std::holds_alternative<Cone3>(assembled.surface))) {
          // A reversed spherical cap, NURBS wall or cone keeps its surface and
          // sets the face flag: `reversed` carries the orientation and therefore
          // the sign of the volume contribution, exactly as the flipped plane
          // bakes its flipped normal into the plane. The rings are reversed as
          // well so the two faces sharing the cut rim walk it in opposite
          // directions; unlike a plane there is no plane-style reparameterization
          // to bake the flip into, so the flag is the invariant, not the ring
          // winding. A cone takes this route because its seam-only chart has no
          // frame to mirror (its apex fan collapses), and the face flag is what
          // `curved_solid_volume` reads.
          detail::curved_boolean_reverse_rings(assembled.loops, assembled.loops_uv,
                                               assembled.arc_spans, assembled.curve_spans,
                                               assembled.pcurve_spans);
          assembled.reversed = true;
        } else if (flip) {
          detail::curved_boolean_reverse_rings(assembled.loops, assembled.loops_uv,
                                               assembled.arc_spans, assembled.curve_spans,
                                               assembled.pcurve_spans);
          const Plane3* plane = std::get_if<Plane3>(&assembled.surface);
          const Cylinder3* cylinder = std::get_if<Cylinder3>(&assembled.surface);
          if (plane == nullptr && cylinder == nullptr) {
            record_failure();
            return Error{Errc::unsupported,
                         "boolean_solid_curved: flipped curved fragments are not supported yet",
                         info.id.index(), 0u};
          }
          detail::FaceUvProjection projection;
          projection.tolerance = tolerance;

          if (plane != nullptr) {
            const Plane3 flipped{Vec3d{-plane->normal[0], -plane->normal[1], -plane->normal[2]},
                                 -plane->offset};
            assembled.surface = SurfaceGeometry{flipped};
            const Result<PlaneFrame> frame = make_plane_frame(flipped);
            if (!frame.has_value()) {
              record_failure();
              return frame.error();
            }
            projection.frame = frame.value();
          } else {
            // A cylinder is the same surface walked the other way: negating the
            // chart's x axis mirrors the azimuth and flips the radial normal, so
            // the flipped fragment keeps an unreversed face and the volume
            // integral sees the flipped orientation through the chart.
            Cylinder3 mirrored = *cylinder;
            mirrored.x_axis =
                Vec3d{-cylinder->x_axis[0], -cylinder->x_axis[1], -cylinder->x_axis[2]};
            assembled.surface = SurfaceGeometry{mirrored};
            assembled.reversed = true;
          }
          projection.surface = &assembled.surface;
          std::vector<std::vector<Point2d>> reprojected(assembled.loops.size());
          for (std::size_t loop = 0; loop < assembled.loops.size(); ++loop) {
            reprojected[loop].reserve(assembled.loops[loop].size());
            double previous_u = 0.0;
            bool has_previous = false;
            for (const Point3d& surface_point : assembled.loops[loop]) {
              const Result<Point2d> uv =
                  detail::face_uv_project(projection, surface_point, previous_u, has_previous);
              if (!uv.has_value()) {
                record_failure();
                return uv.error();
              }
              reprojected[loop].push_back(uv.value());
              previous_u = uv.value()[0];
              has_previous = true;
            }
          }
          // The adopted pcurves live in the source chart; re-express them in the
          // flipped frame the rings were just reprojected into, with the same
          // periodic-u roll.
          for (std::size_t loop = 0; loop < assembled.pcurve_spans.size(); ++loop) {
            for (std::optional<std::vector<Point2d>>& span : assembled.pcurve_spans[loop]) {
              if (!span.has_value()) continue;
              std::vector<Point2d> shifted;
              shifted.reserve(span->size());
              double previous_u = 0.0;
              bool has_previous = false;
              for (const Point2d& uv_point : *span) {
                const Point3d surface_point = detail::face_uv_eval(info.projection, uv_point);
                const Result<Point2d> uv = detail::face_uv_project(projection, surface_point,
                                                                   previous_u, has_previous);
                if (!uv.has_value()) {
                  record_failure();
                  return uv.error();
                }
                shifted.push_back(uv.value());
                previous_u = uv.value()[0];
                has_previous = true;
              }
              *span = std::move(shifted);
            }
          }
          assembled.loops_uv = std::move(reprojected);
        }
        detail::split_solid_canonicalize_face(assembled, tolerance);
        kept.push_back(CurvedBooleanCandidate{std::move(assembled), from_a, info.id});
        if (flip) ++report.flipped;
      }
    }
    return Result<void>{};
  };

  const Result<void> harvested_a =
      harvest(a, infos_a, cuts_a, circles_a, cut_curves_a, coplanar_a, trim_partner_a, infos_b,
              mesh_b.value(), true);
  if (!harvested_a.has_value()) {
    record_failure();
    return harvested_a.error();
  }
  const Result<void> harvested_b =
      harvest(b, infos_b, cuts_b, circles_b, cut_curves_b, coplanar_b, trim_partner_b, infos_a,
              mesh_a.value(), false);
  if (!harvested_b.has_value()) {
    record_failure();
    return harvested_b.error();
  }

  if (kept.empty()) {
    record_failure();
    return Error{Errc::numeric_failure, "boolean_solid_curved: result is empty", 0u, 0u};
  }
  std::stable_sort(kept.begin(), kept.end(),
                   [](const CurvedBooleanCandidate& left, const CurvedBooleanCandidate& right) {
                     if (left.from_a != right.from_a) return left.from_a;
                     return left.source.index() < right.source.index();
                   });

  report.kept = static_cast<std::uint32_t>(kept.size());
  std::vector<CurvedAssembledFace> assembled_faces;
  assembled_faces.reserve(kept.size());
  for (CurvedBooleanCandidate& candidate : kept) {
    assembled_faces.push_back(std::move(candidate.face));
  }
  // A cone chart spans u = [0, 2*pi], and a seam-crossing cut can carry both
  // parameter copies of the same 3D point. Far from the origin the two
  // evaluations round to the same doubles; the duplicate then closes the ring
  // with a zero-length chord instead of the seam, and assembly cannot pair the
  // rim. Detect the coincidence and refuse deterministically rather than
  // reporting an internal topology failure. The apex is the exception: its
  // parameter row collapses to one point, so the two copies of the apex that
  // close a full sector ring are legitimate and must be welded, not refused.
  // Re-centring the operands would recover the other cases; that is deferred to
  // M3c-3c-4b3.
  for (const CurvedAssembledFace& face : assembled_faces) {
    const Cone3* face_cone = std::get_if<Cone3>(&face.surface);
    if (face_cone == nullptr) continue;
    const double apex_height = face_cone->radius / std::tan(face_cone->half_angle);
    const Point3d apex = face_cone->origin + face_cone->axis * apex_height;
    for (const std::vector<Point3d>& loop : face.loops) {
      for (std::size_t pi = 0; pi < loop.size(); ++pi) {
        const Point3d& first = loop[pi];
        const Point3d& second = loop[(pi + 1) % loop.size()];
        if (first[0] == second[0] && first[1] == second[1] && first[2] == second[2]) {
          if (norm2(first - apex) <= tolerance && norm2(second - apex) <= tolerance) continue;
          record_failure();
          return Error{Errc::unsupported,
                       "boolean_solid_curved: cone seam copies coincide at this placement; "
                       "cone booleans at this offset are deferred to M3c-3c-4b3",
                       0u, 0u};
        }
      }
    }
  }

  const std::size_t components = detail::curved_boolean_component_count(assembled_faces, weld);
  if (components > 1) {
    record_failure();
    return Error{Errc::unsupported,
                 "boolean_solid_curved: result is not a single connected component", 0u, 0u};
  }

  bool has_trim_contact = false;
  for (const detail::CurvedBooleanCoplanarAction action : coplanar_a) {
    if (action == detail::CurvedBooleanCoplanarAction::trim) {
      has_trim_contact = true;
      break;
    }
  }
  if (!has_trim_contact) {
    for (const detail::CurvedBooleanCoplanarAction action : coplanar_b) {
      if (action == detail::CurvedBooleanCoplanarAction::trim) {
        has_trim_contact = true;
        break;
      }
    }
  }
  Result<Brep> assembled = assemble_curved_solid(assembled_faces, tolerance);
  if (!assembled.has_value() && (nurbs_chains || has_trim_contact)) {
    // A NURBS payload edge has its corners snapped by the trim within the junction
    // slack, so its assembled vertices can sit a chord deviation apart and the weld
    // at the plain tolerance splits them. Retry at that slack rather than widening
    // it for every operand, where it would merge rims the analytic faces keep apart.
    Result<Brep> relaxed = assemble_curved_solid(assembled_faces, weld);
    if (relaxed.has_value()) assembled = std::move(relaxed);
  }
  if (!assembled.has_value()) {
    // A result that touches itself along an edge (for example the symmetric
    // difference of two boxes that share a corner edge) is non-manifold: the
    // assembler reports the shared edge as used once because it cannot decide
    // how many face uses it needs. That is a documented limit of this driver,
    // not a bug to work around, so report it as unsupported.
    if (assembled.error().code == Errc::invalid_topology &&
        assembled.error().message != nullptr &&
        std::string_view{assembled.error().message} ==
            "assemble_curved_solid: edge is used once") {
      record_failure();
      return Error{Errc::unsupported,
                   "boolean_solid_curved: result touches itself along an edge", 0u, 0u};
    }
    record_failure();
    return assembled.error();
  }
  if (!validate_topology(assembled.value()).ok()) {
    record_failure();
    return Error{Errc::numeric_failure,
                 "boolean_solid_curved: assembled result failed validation", 0u, 0u};
  }

  CurvedBooleanResult result;
  result.brep = std::move(assembled.value());
  result.report = report;
  return result;
}

}  // namespace v1
}  // namespace geom
