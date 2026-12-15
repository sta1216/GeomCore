#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <unordered_map>
#include <utility>
#include <variant>
#include <vector>

#include <geom/brep/detail/curve_polyline.hpp>
#include <geom/brep/detail/nurbs_chord_sampling.hpp>
#include <geom/brep/face_uv.hpp>
#include <geom/brep/solid_editor.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/trim_face.hpp>
#include <geom/brep/validate.hpp>
#include <geom/core/error.hpp>
#include <geom/core/result.hpp>
#include <geom/curves/analytic_curve.hpp>
#include <geom/primitives/point.hpp>
#include <geom/primitives/vec.hpp>
#include <geom/surfaces/analytic.hpp>
#include <geom/surfaces/plane.hpp>

namespace geom {
inline namespace v1 {

// One trimmed face handed to the curved assembler. Every loop lists only its
// corner points (the ring is implicitly closed); `loops_uv` holds the same
// rings in the surface's parameter domain and `arc_spans` is parallel to the
// segment point[i] -> point[(i + 1) % size]. A segment is a circular arc
// exactly when its span entry is engaged; all other segments are straight.
//
// The pieces of a loop share endpoints only by position: the assembler welds
// them within the tolerance and never trusts the caller's indexing.
struct CurvedAssembledFace {
  SurfaceGeometry surface;
  std::vector<std::vector<Point3d>> loops;      // outer first
  std::vector<std::vector<Point2d>> loops_uv;   // same sizes as loops
  std::vector<std::vector<std::optional<CurvedArcSpan>>> arc_spans;  // same shape; may be empty
  // True when the fragments were taken from an operand whose material lies on
  // the other side, so the face normal must be flipped relative to the surface.
  // The boolean driver sets this for kept B-side fragments.
  bool reversed = false;
  // Optional exact curve for a loop segment that is neither straight nor an arc
  // (a NURBS-curve boundary). Same shape as `arc_spans`, indexed by the loop
  // point that starts the segment. Declared last and defaulted so every
  // existing aggregate initialiser keeps compiling.
  std::vector<std::vector<std::optional<NurbsCurve>>> curve_spans;
  // Optional stored pcurve of the operand coedge for the same segment: a uv
  // polyline in this face's chart, running the way this loop traverses the
  // segment. The boolean driver fills it for every segment the cut never
  // touched, so the assembler reuses the operand's own polygon instead of
  // sampling the boundary again. The volume reader integrates this polygon, and
  // a re-sampled one makes the same operand face contribute two different areas
  // to the two bodies (M4d-5e). Same shape as `arc_spans`; defaulted so every
  // existing aggregate initialiser keeps compiling.
  std::vector<std::vector<std::optional<std::vector<Point2d>>>> pcurve_spans;
};

namespace detail {
namespace assemble_curved_detail {

// ---------------------------------------------------------------------------
// Small geometric helpers.
// ---------------------------------------------------------------------------

inline double assemble_curved_length(const Vec3d& v) noexcept { return std::sqrt(dot(v, v)); }

inline double assemble_curved_distance(const Point3d& a, const Point3d& b) noexcept {
  return assemble_curved_length(a - b);
}

inline Vec3d assemble_curved_unit(Vec3d v) noexcept {
  const double scale = std::max({std::abs(v[0]), std::abs(v[1]), std::abs(v[2])});
  if (!(scale > 0.0) || !std::isfinite(scale)) return Vec3d{0.0, 0.0, 0.0};
  v = v * (1.0 / scale);
  const double length = assemble_curved_length(v);
  if (!(length > 0.0)) return Vec3d{0.0, 0.0, 0.0};
  return v * (1.0 / length);
}

inline double assemble_curved_wrapped_delta(double delta) noexcept {
  const double turn = 2.0 * kFaceUvPi;
  delta = std::fmod(delta, turn);
  if (delta <= -kFaceUvPi) {
    delta += turn;
  } else if (delta > kFaceUvPi) {
    delta -= turn;
  }
  return delta;
}

inline bool assemble_curved_circle_normal(const CircleCurve3& circle, Vec3d& normal) noexcept {
  normal = assemble_curved_unit(cross(circle.x_axis, circle.y_axis));
  return assemble_curved_length(normal) > 0.0;
}

inline bool assemble_curved_same_circle(const CircleCurve3& lhs, const CircleCurve3& rhs,
                                        double tolerance) noexcept {
  if (!(lhs.radius > 0.0) || !(rhs.radius > 0.0)) return false;
  if (!(std::abs(lhs.radius - rhs.radius) <= tolerance)) return false;
  const double slack = std::max(tolerance, 1e-12 * std::max({lhs.radius, rhs.radius, 1.0}));
  if (!(assemble_curved_distance(lhs.center, rhs.center) <= slack)) return false;
  Vec3d lhs_normal{0.0, 0.0, 0.0};
  Vec3d rhs_normal{0.0, 0.0, 0.0};
  if (!assemble_curved_circle_normal(lhs, lhs_normal)) return false;
  if (!assemble_curved_circle_normal(rhs, rhs_normal)) return false;
  return assemble_curved_length(cross(lhs_normal, rhs_normal)) <= tolerance;
}

inline bool assemble_curved_same_surface(const SurfaceGeometry& lhs, const SurfaceGeometry& rhs,
                                         double tolerance) noexcept {
  if (lhs.index() != rhs.index()) return false;
  if (const Plane3* a = std::get_if<Plane3>(&lhs)) {
    const Plane3& b = std::get<Plane3>(rhs);
    const Vec3d an = assemble_curved_unit(a->normal);
    const Vec3d bn = assemble_curved_unit(b.normal);
    const double an_length = assemble_curved_length(a->normal);
    const double bn_length = assemble_curved_length(b.normal);
    if (!(assemble_curved_length(an) > 0.0) || !(assemble_curved_length(bn) > 0.0)) return false;
    const double alignment = dot(an, bn);
    if (std::abs(alignment) < 1.0 - tolerance) return false;
    const double lhs_offset = a->offset / an_length;
    const double rhs_offset = b.offset / bn_length;
    const double delta = alignment >= 0.0 ? lhs_offset - rhs_offset : lhs_offset + rhs_offset;
    return std::abs(delta) <= tolerance;
  }
  if (const Cylinder3* a = std::get_if<Cylinder3>(&lhs)) {
    const Cylinder3& b = std::get<Cylinder3>(rhs);
    return std::abs(a->radius - b.radius) <= tolerance &&
           assemble_curved_length(a->axis - b.axis) <= tolerance &&
           assemble_curved_distance(a->origin, b.origin) <= tolerance &&
           assemble_curved_length(a->x_axis - b.x_axis) <= tolerance;
  }
  if (const Cone3* a = std::get_if<Cone3>(&lhs)) {
    const Cone3& b = std::get<Cone3>(rhs);
    return std::abs(a->radius - b.radius) <= tolerance &&
           std::abs(a->half_angle - b.half_angle) <= tolerance &&
           assemble_curved_length(a->axis - b.axis) <= tolerance &&
           assemble_curved_distance(a->origin, b.origin) <= tolerance &&
           assemble_curved_length(a->x_axis - b.x_axis) <= tolerance;
  }
  if (const Sphere3* a = std::get_if<Sphere3>(&lhs)) {
    const Sphere3& b = std::get<Sphere3>(rhs);
    return std::abs(a->radius - b.radius) <= tolerance &&
           assemble_curved_distance(a->center, b.center) <= tolerance &&
           assemble_curved_length(a->axis - b.axis) <= tolerance &&
           assemble_curved_length(a->x_axis - b.x_axis) <= tolerance;
  }
  if (const Torus3* a = std::get_if<Torus3>(&lhs)) {
    const Torus3& b = std::get<Torus3>(rhs);
    return std::abs(a->major_radius - b.major_radius) <= tolerance &&
           std::abs(a->minor_radius - b.minor_radius) <= tolerance &&
           assemble_curved_distance(a->center, b.center) <= tolerance &&
           assemble_curved_length(a->axis - b.axis) <= tolerance &&
           assemble_curved_length(a->x_axis - b.x_axis) <= tolerance;
  }
  if (const NurbsSurface* a = std::get_if<NurbsSurface>(&lhs)) {
    const NurbsSurface& b = std::get<NurbsSurface>(rhs);
    if (!a->is_valid() || !b.is_valid()) return false;
    if (a->degree_u() != b.degree_u() || a->degree_v() != b.degree_v()) return false;
    if (a->nu() != b.nu() || a->nv() != b.nv()) return false;
    if (a->knots_u() != b.knots_u() || a->knots_v() != b.knots_v()) return false;
    for (std::size_t i = 0; i < a->nu(); ++i) {
      for (std::size_t j = 0; j < a->nv(); ++j) {
        if (assemble_curved_distance(a->control(i, j), b.control(i, j)) > tolerance) return false;
        if (std::abs(a->weight(i, j) - b.weight(i, j)) > tolerance) return false;
      }
    }
    return true;
  }
  return false;
}

// ---------------------------------------------------------------------------
// Vertex welding. Endpoints are the only vertices; equal positions within the
// tolerance must reach the same welded id, so the grid is searched in the
// 27 neighbouring cells as well as the point's own cell.
// ---------------------------------------------------------------------------

struct assemble_curved_cell {
  std::int64_t x = 0;
  std::int64_t y = 0;
  std::int64_t z = 0;

  bool operator==(const assemble_curved_cell& other) const noexcept {
    return x == other.x && y == other.y && z == other.z;
  }
};

struct assemble_curved_cell_hash {
  std::size_t operator()(const assemble_curved_cell& cell) const noexcept {
    std::uint64_t hash = 1469598103934665603ull;
    hash = (hash ^ static_cast<std::uint64_t>(cell.x)) * 1099511628211ull;
    hash = (hash ^ static_cast<std::uint64_t>(cell.y)) * 1099511628211ull;
    hash = (hash ^ static_cast<std::uint64_t>(cell.z)) * 1099511628211ull;
    return static_cast<std::size_t>(hash ^ (hash >> 29));
  }
};

inline std::int64_t assemble_curved_cell_coordinate(double value, double size) noexcept {
  double cell = std::floor(value / size);
  if (!(cell < 9.0e18)) cell = 9.0e18;
  if (!(cell > -9.0e18)) cell = -9.0e18;
  return static_cast<std::int64_t>(cell);
}

class assemble_curved_welder {
 public:
  explicit assemble_curved_welder(double tolerance) noexcept : tolerance_(tolerance) {}

  std::uint32_t weld(const Point3d& point) {
    const assemble_curved_cell base = cell_of(point);
    std::uint32_t best = kNoVertex;
    double best_distance = std::numeric_limits<double>::infinity();
    for (std::int64_t dx = -1; dx <= 1; ++dx) {
      for (std::int64_t dy = -1; dy <= 1; ++dy) {
        for (std::int64_t dz = -1; dz <= 1; ++dz) {
          const assemble_curved_cell cell{base.x + dx, base.y + dy, base.z + dz};
          const auto found = grid_.find(cell);
          if (found == grid_.end()) continue;
          for (const std::uint32_t index : found->second) {
            const double distance = assemble_curved_distance(points_[index], point);
            if (distance <= tolerance_ && distance < best_distance) {
              best_distance = distance;
              best = index;
            }
          }
        }
      }
    }
    if (best != kNoVertex) return best;
    const std::uint32_t index = static_cast<std::uint32_t>(points_.size());
    points_.push_back(point);
    grid_[cell_of(point)].push_back(index);
    return index;
  }

  const std::vector<Point3d>& points() const noexcept { return points_; }

 private:
  static constexpr std::uint32_t kNoVertex = 0xFFFFFFFFu;

  assemble_curved_cell cell_of(const Point3d& point) const noexcept {
    const double size = 2.0 * tolerance_;
    return assemble_curved_cell{
        assemble_curved_cell_coordinate(point[0], size),
        assemble_curved_cell_coordinate(point[1], size),
        assemble_curved_cell_coordinate(point[2], size)};
  }

  double tolerance_ = 0.0;
  std::vector<Point3d> points_;
  std::unordered_map<assemble_curved_cell, std::vector<std::uint32_t>, assemble_curved_cell_hash>
      grid_;
};

// ---------------------------------------------------------------------------
// Loop splitting: maximal same-circle arc runs and single straight segments.
// ---------------------------------------------------------------------------

inline bool assemble_curved_same_curve(const NurbsCurve& lhs, const NurbsCurve& rhs,
                                       double tolerance) noexcept;

// True when the curve's two ends are the same point: a closed cut curve has no
// distinguishable endpoints, so the assembler has to treat its single edge as a
// loop around one welded seam vertex.
inline bool assemble_curved_curve_closed(const NurbsCurve& curve, double tolerance) noexcept {
  if (!curve.is_valid()) return false;
  const std::pair<double, double> domain = curve.domain();
  if (!(domain.second > domain.first)) return false;
  return assemble_curved_distance(curve.eval(domain.first), curve.eval(domain.second)) <=
         std::max(8.0 * tolerance, 1e-12);
}

// A degree-one NURBS with two control points is exactly the straight segment
// between its endpoints. One face of a shared straight edge may carry that
// payload while the other describes the same edge as a plain chord, so the
// compatibility check treats the two representations as the same geometry.
inline bool assemble_curved_straight_payload(const NurbsCurve& curve, const Point3d& start,
                                             const Point3d& end, double tolerance) noexcept {
  if (!curve.is_valid() || curve.degree() != 1 || curve.control_points().size() != 2u) {
    return false;
  }
  const std::pair<double, double> domain = curve.domain();
  const Point3d first = curve.eval(domain.first);
  const Point3d last = curve.eval(domain.second);
  const double slack = std::max(8.0 * tolerance, 1e-12);
  const bool forward =
      assemble_curved_distance(first, start) <= slack &&
      assemble_curved_distance(last, end) <= slack;
  const bool backward =
      assemble_curved_distance(first, end) <= slack &&
      assemble_curved_distance(last, start) <= slack;
  return forward || backward;
}

struct assemble_curved_piece {
  bool arc = false;
  std::size_t start = 0;  // index of the first point of the piece in its loop
  std::size_t count = 1;  // number of loop segments in the piece
  double sweep = 0.0;     // signed sweep of an arc piece
  CircleCurve3 circle;
  std::uint32_t v0 = 0;  // welded id of the loop-order start point
  std::uint32_t v1 = 0;  // welded id of the loop-order end point
  std::size_t use = 0;   // index into the collected uses
  // Exact curve payload of a non-arc piece, carried in loop order. A closed
  // curve on every segment of a loop marks the whole loop as one closed edge.
  bool has_nurbs = false;
  NurbsCurve nurbs;
};

inline Result<assemble_curved_piece> assemble_curved_make_run(
    const std::vector<Point3d>& points, const std::vector<std::optional<CurvedArcSpan>>& spans,
    std::size_t start, std::size_t length, double tolerance) {
  const std::size_t size = points.size();
  const CircleCurve3& circle = spans[start].value().circle;
  if (!(circle.radius > 0.0) || !circle.is_valid()) {
    return Error{Errc::invalid_topology, "assemble_curved_solid: arc run is inconsistent", 0u, 0u};
  }
  // Every vertex of the run must actually lie on the span circle: a caller that
  // pairs a radius-2 span with radius-1 points would otherwise assemble a face
  // whose edge does not pass through its own vertices.
  const Vec3d normal = cross(circle.x_axis, circle.y_axis);
  const double radial_slack = std::max(tolerance, 1e-9 * circle.radius);
  for (std::size_t offset = 0; offset <= length; ++offset) {
    const Point3d& point = points[(start + offset) % size];
    const Vec3d offset_from_center = point - circle.center;
    const double axial = dot(offset_from_center, normal);
    const Vec3d in_plane = offset_from_center - normal * axial;
    if (!(std::abs(axial) <= radial_slack) ||
        !(std::abs(assemble_curved_length(in_plane) - circle.radius) <= radial_slack)) {
      return Error{Errc::invalid_topology, "assemble_curved_solid: arc run is inconsistent", 0u,
                   0u};
    }
  }
  const double angle_tolerance =
      std::min(kFaceUvPi, std::max(1e-12, 2.0 * tolerance / circle.radius));
  // The topology welds ring vertices within the junction slack (64 * tolerance),
  // so a span interval carried over from the producer may be that much stale in
  // angle. Anything beyond that is a span paired with the wrong points, not a
  // transported interval; the vertex sweep is only adopted inside this bound.
  const double stale_tolerance =
      std::min(kFaceUvPi, std::max(angle_tolerance, 64.0 * tolerance / circle.radius));
  double total = 0.0;
  int sign = 0;
  for (std::size_t offset = 0; offset < length; ++offset) {
    const std::size_t index = (start + offset) % size;
    const std::size_t next = (index + 1) % size;
    const double width = spans[index].value().t1 - spans[index].value().t0;
    if (!(width > 0.0) || width > 2.0 * kFaceUvPi + angle_tolerance) {
      return Error{Errc::invalid_topology, "assemble_curved_solid: arc run is inconsistent", 0u,
                   0u};
    }
    if (width >= 2.0 * kFaceUvPi - angle_tolerance) {
      // A full turn has identical endpoints, so its traversal direction cannot
      // be recovered from them; the two face uses would both be stored forward
      // and validate_topology would reject the solid. Reject it up front.
      return Error{Errc::unsupported, "assemble_curved_solid: a full-turn arc span is ambiguous",
                   0u, 0u};
    }
    const double begin_angle = face_uv_circle_angle(circle, points[index]);
    const double end_angle = face_uv_circle_angle(circle, points[next]);
    const double delta = assemble_curved_wrapped_delta(end_angle - begin_angle);
    // The ring vertices are the authoritative geometry: the topology welds them
    // and the tessellation runs through them, while the span interval is a
    // producer-side record whose end parameters can be up to one junction slack
    // short of the vertices they bound. Inside that bound the sweep is read from
    // the vertices; a wider disagreement means the span was paired with the
    // wrong points and is still rejected. The interval also has to describe a
    // positive, non-full turn (checked above) and every vertex has to lie on the
    // span circle (checked above).
    int segment_sign = 0;
    double segment_width = width;
    if (std::abs(delta - width) <= angle_tolerance) {
      segment_sign = 1;
    } else if (std::abs(delta + width) <= angle_tolerance) {
      segment_sign = -1;
    } else if (std::abs(std::abs(delta) - width) <= stale_tolerance) {
      segment_sign = delta >= 0.0 ? 1 : -1;
      segment_width = std::abs(delta);
    } else {
      return Error{Errc::invalid_topology, "assemble_curved_solid: arc run is inconsistent", 0u,
                   0u};
    }
    if (sign != 0 && sign != segment_sign) {
      return Error{Errc::invalid_topology, "assemble_curved_solid: arc run is inconsistent", 0u,
                   0u};
    }
    sign = segment_sign;
    total += segment_sign > 0 ? segment_width : -segment_width;
  }
  assemble_curved_piece piece;
  piece.arc = true;
  piece.start = start;
  piece.count = length;
  piece.sweep = total;
  piece.circle = circle;
  return piece;
}

inline Result<std::vector<assemble_curved_piece>> assemble_curved_split_loop(
    const std::vector<Point3d>& points, const std::vector<std::optional<CurvedArcSpan>>& spans,
    const std::vector<std::optional<NurbsCurve>>& curve_spans, double tolerance) {
  const std::size_t size = points.size();
  const auto assign_curve = [&curve_spans](assemble_curved_piece& piece) {
    if (piece.arc || (curve_spans.size() != 0 && piece.start >= curve_spans.size())) return;
    if (curve_spans.size() == 0 || !curve_spans[piece.start].has_value()) return;
    piece.has_nurbs = true;
    piece.nurbs = *curve_spans[piece.start];
  };
  // Every segment of the loop engaged with the same closed curve: the loop IS
  // that curve. Collapse it into a single closed edge starting at the loop
  // vertex nearest the curve's seam point, so both faces of the cut weld their
  // one seam vertex together.
  if (!curve_spans.empty() && curve_spans.size() == size && size >= 3u &&
      curve_spans[0].has_value() && assemble_curved_curve_closed(*curve_spans[0], tolerance)) {
    bool all_same = true;
    for (std::size_t i = 1; i < size && all_same; ++i) {
      if (!curve_spans[i].has_value()) {
        all_same = false;
        break;
      }
      const NurbsCurve& other = *curve_spans[i];
      if (!assemble_curved_same_curve(*curve_spans[0], other, tolerance) &&
          !assemble_curved_same_curve(curve_spans[0]->reversed(), other, tolerance)) {
        all_same = false;
      }
    }
    if (all_same) {
      const NurbsCurve& oriented = *curve_spans[0];
      const std::pair<double, double> domain = oriented.domain();
      const Point3d seam = oriented.eval(domain.first);
      std::size_t start = 0;
      double best = assemble_curved_distance(points[0], seam);
      for (std::size_t i = 1; i < size; ++i) {
        const double distance = assemble_curved_distance(points[i], seam);
        if (distance < best) {
          best = distance;
          start = i;
        }
      }
      assemble_curved_piece piece;
      piece.start = start;
      piece.count = size;
      piece.has_nurbs = true;
      piece.nurbs = oriented;
      return std::vector<assemble_curved_piece>{piece};
    }
  }
  std::vector<bool> arc(size, false);
  if (!spans.empty()) {
    for (std::size_t i = 0; i < size; ++i) arc[i] = spans[i].has_value();
  }
  const auto continues = [&](std::size_t previous, std::size_t current) {
    if (!arc[previous] || !arc[current]) return false;
    return assemble_curved_same_circle(spans[previous].value().circle,
                                       spans[current].value().circle, tolerance);
  };

  std::size_t start = size;
  for (std::size_t i = 0; i < size; ++i) {
    const std::size_t previous = (i + size - 1) % size;
    if (!continues(previous, i)) {
      start = i;
      break;
    }
  }
  if (start == size) start = 0;  // every segment continues the previous one

  std::vector<assemble_curved_piece> pieces;
  std::size_t processed = 0;
  while (processed < size) {
    const std::size_t index = (start + processed) % size;
    if (!arc[index]) {
      assemble_curved_piece piece;
      piece.start = index;
      piece.count = 1;
      assign_curve(piece);
      pieces.push_back(piece);
      ++processed;
      continue;
    }
    std::size_t length = 1;
    while (length < size - processed) {
      const std::size_t next = (start + processed + length) % size;
      const std::size_t previous = (next + size - 1) % size;
      if (!continues(previous, next)) break;
      ++length;
    }
    Result<assemble_curved_piece> run =
        assemble_curved_make_run(points, spans, index, length, tolerance);
    if (!run) return run.error();
    pieces.push_back(run.value());
    processed += length;
  }
  return pieces;
}

// ---------------------------------------------------------------------------
// Grouping by undirected edge key.
// ---------------------------------------------------------------------------

struct assemble_curved_use {
  std::size_t face = 0;
  std::size_t loop = 0;
  std::size_t piece = 0;
  std::uint32_t v0 = 0;
  std::uint32_t v1 = 0;
  bool arc = false;
  double sweep = 0.0;
  std::size_t edge = 0;
  bool reversed = false;
};

struct assemble_curved_edge_slot {
  std::uint32_t v0 = 0;
  std::uint32_t v1 = 0;
  std::vector<std::size_t> uses;
  bool arc = false;
  double sweep = 0.0;
  CircleCurve3 circle;
  double t0 = 0.0;
  double t1 = 1.0;
  std::uint32_t curve = kNoGeometry;
  EdgeId id{};
  // Exact curve for an edge that is neither straight nor an arc. Both faces of
  // a shared edge carry the same curve; `assemble_curved_same_curve` proves it.
  bool has_nurbs = false;
  NurbsCurve nurbs;
};

inline std::uint64_t assemble_curved_edge_key(std::uint32_t v0, std::uint32_t v1) noexcept {
  const std::uint32_t low = std::min(v0, v1);
  const std::uint32_t high = std::max(v0, v1);
  return (static_cast<std::uint64_t>(low) << 32) | static_cast<std::uint64_t>(high);
}

// Structural equality of two NURBS curves within `tolerance`: degree, knot
// vector, control points and weights all have to agree. Two faces of one edge
// keep separate copies of the curve, so this is the predicate that proves they
// are the same curve.
inline bool assemble_curved_same_curve(const NurbsCurve& lhs, const NurbsCurve& rhs,
                                       double tolerance) noexcept {
  if (!lhs.is_valid() || !rhs.is_valid()) return false;
  if (lhs.degree() != rhs.degree()) return false;
  const std::vector<double>& lhs_knots = lhs.knots();
  const std::vector<double>& rhs_knots = rhs.knots();
  if (lhs_knots.size() != rhs_knots.size()) return false;
  for (std::size_t i = 0; i < lhs_knots.size(); ++i) {
    if (std::fabs(lhs_knots[i] - rhs_knots[i]) > tolerance) return false;
  }
  const std::vector<Point3d>& lhs_points = lhs.control_points();
  const std::vector<Point3d>& rhs_points = rhs.control_points();
  if (lhs_points.size() != rhs_points.size()) return false;
  for (std::size_t i = 0; i < lhs_points.size(); ++i) {
    const Vec3d delta{lhs_points[i][0] - rhs_points[i][0],
                      lhs_points[i][1] - rhs_points[i][1],
                      lhs_points[i][2] - rhs_points[i][2]};
    if (norm2(delta) > tolerance) return false;
  }
  const std::vector<double>& lhs_weights = lhs.weights();
  const std::vector<double>& rhs_weights = rhs.weights();
  if (lhs_weights.size() != rhs_weights.size()) return false;
  for (std::size_t i = 0; i < lhs_weights.size(); ++i) {
    if (std::fabs(lhs_weights[i] - rhs_weights[i]) > tolerance) return false;
  }
  return true;
}

// Samples a NURBS edge so that consecutive chords stay within `tolerance` of
// the curve, through the shared chord sampler so tessellation and assembly
// agree on the rule. The sample cap matches the sampler used by the curved
// generators; a round that would not fit the cap is skipped as a whole, which
// keeps the coarse intervals evenly spread instead of spending the whole
// budget on the start of the curve.
inline std::vector<Point3d> assemble_curved_sample_curve(const NurbsCurve& curve, double t0,
                                                         double t1, double tolerance) {
  std::vector<Point3d> samples;
  if (!curve.is_valid()) {
    samples.push_back(Point3d{});
    return samples;
  }
  if (!(t1 > t0)) {
    samples.push_back(curve.eval(t0));
    return samples;
  }
  constexpr std::size_t kMaxSamples = 16384u;
  const std::vector<double> parameters =
      nurbs_chord_parameters(curve, t0, t1, tolerance, kMaxSamples);
  samples.reserve(parameters.size());
  for (double parameter : parameters) samples.push_back(curve.eval(parameter));
  return samples;
}

// Projects a polyline of 3D samples into the face's parameter space, keeping
// the periodic branch continuous with the fragment's uv ring.
inline Result<std::uint32_t> assemble_curved_add_pcurve(
    SolidEditor& editor, const FaceUvProjection& projection,
    const std::vector<Point3d>& samples, const Point2d& seed) {
  std::vector<Point2d> points;
  points.reserve(samples.size());
  double previous_u = seed[0];
  for (const Point3d& sample : samples) {
    const Result<Point2d> projected = face_uv_project(projection, sample, previous_u, true);
    if (!projected) return projected.error();
    Point2d uv = projected.value();
    if (projection.periodic_u()) uv[0] = face_uv_unwrap(uv[0], previous_u);
    previous_u = uv[0];
    points.push_back(uv);
  }
  // A NURBS chart inverts every sample to the face tolerance, so the polyline
  // can stop a few weld units short of the edge's own vertices. The trim loops
  // are built from those ends, and a face and its fragments have to agree on
  // where the trim corner is: a corner that stops short leaves a sliver out of
  // the trimmed area, and the sliver shows up as a normal-integral residue that
  // makes the divergence volume depend on where its origin is. Solve the two
  // ends again from their own parameter, which converges to the vertex instead
  // of to the seed's stopping point.
  if (projection.is_nurbs && points.size() >= 2u) {
    const NurbsSurface* nurbs = std::get_if<NurbsSurface>(projection.surface);
    if (nurbs != nullptr) {
      const auto [u_low, u_high] = nurbs->domain_u();
      const auto [v_low, v_high] = nurbs->domain_v();
      const double scale = 1.0 + std::fabs(u_high - u_low) + std::fabs(v_high - v_low);
      const std::size_t ends[2] = {0u, points.size() - 1u};
      for (const std::size_t end : ends) {
        const Result<Point2d> solved =
            nurbs_project_point(*nurbs, samples[end], points[end], scale, 1e-12);
        if (solved.has_value()) points[end] = solved.value();
      }
    }
  }
  Pcurve2d pcurve;
  pcurve.points = std::move(points);
  return editor.add_pcurve(std::move(pcurve));
}

inline Result<FaceUvProjection> assemble_curved_projection(const SurfaceGeometry& surface,
                                                           double tolerance) {
  FaceUvProjection projection;
  projection.surface = &surface;
  projection.tolerance = tolerance;
  if (std::holds_alternative<NurbsSurface>(surface)) {
    // A NURBS patch has an open parameter chart: no periodic axis, no frame,
    // and every point is projected with nurbs_project_point.
    projection.is_nurbs = true;
    return projection;
  }
  if (const Plane3* plane = std::get_if<Plane3>(&surface)) {
    const Result<PlaneFrame> frame = make_plane_frame(*plane);
    if (!frame) {
      return Error{Errc::invalid_topology,
                   "assemble_curved_solid: plane surface is degenerate", 0u, 0u};
    }
    projection.frame = frame.value();
  }
  return projection;
}

// ---------------------------------------------------------------------------
// The assembler itself.
// ---------------------------------------------------------------------------

inline Result<Brep> assemble_curved_impl(std::span<const CurvedAssembledFace> faces,
                                         double tolerance) {
  if (!std::isfinite(tolerance) || !(tolerance > 0.0)) {
    return Error{Errc::tolerance_violation,
                 "assemble_curved_solid: tolerance must be finite and positive", 0u, 0u};
  }
  if (faces.empty()) {
    return Error{Errc::invalid_topology, "assemble_curved_solid: at least one face is required",
                 0u, 0u};
  }

  // Step 1: validate the fragments before touching any geometry.
  for (std::size_t f = 0; f < faces.size(); ++f) {
    const CurvedAssembledFace& face = faces[f];
    const std::uint32_t face_index = static_cast<std::uint32_t>(f);
    if (face.loops.size() != face.loops_uv.size()) {
      return Error{Errc::invalid_topology,
                   "assemble_curved_solid: loop and uv loop counts differ", face_index, 0u};
    }
    if (!face.arc_spans.empty() && face.arc_spans.size() != face.loops.size()) {
      return Error{Errc::invalid_topology,
                   "assemble_curved_solid: arc provenance does not match the loops", face_index,
                   0u};
    }
    for (std::size_t l = 0; l < face.loops.size(); ++l) {
      const std::uint32_t loop_index = static_cast<std::uint32_t>(l);
      if (face.loops[l].size() < 3u) {
        return Error{Errc::invalid_topology,
                     "assemble_curved_solid: loop has fewer than three points", face_index,
                     loop_index};
      }
      if (face.loops_uv[l].size() != face.loops[l].size()) {
        return Error{Errc::invalid_topology,
                     "assemble_curved_solid: loop and uv loop sizes differ", face_index,
                     loop_index};
      }
      if (!face.arc_spans.empty() && face.arc_spans[l].size() != face.loops[l].size()) {
        return Error{Errc::invalid_topology,
                     "assemble_curved_solid: arc provenance does not match the loops", face_index,
                     loop_index};
      }
      for (const Point3d& point : face.loops[l]) {
        if (!face_uv_point3d_finite(point)) {
          return Error{Errc::non_finite, "assemble_curved_solid: loop point is not finite",
                       face_index, loop_index};
        }
      }
      for (const Point2d& uv : face.loops_uv[l]) {
        if (!face_uv_point2d_finite(uv)) {
          return Error{Errc::non_finite, "assemble_curved_solid: loop uv point is not finite",
                       face_index, loop_index};
        }
      }
    }
  }

  // Step 2: split every loop into arc runs and straight segments, and step 3:
  // weld the piece endpoints. Only those endpoints become vertices.
  assemble_curved_welder welder(tolerance);
  std::vector<std::vector<std::vector<assemble_curved_piece>>> layouts(faces.size());
  for (std::size_t f = 0; f < faces.size(); ++f) {
    const CurvedAssembledFace& face = faces[f];
    layouts[f].resize(face.loops.size());
    for (std::size_t l = 0; l < face.loops.size(); ++l) {
      const std::vector<std::optional<CurvedArcSpan>> empty;
      const std::vector<std::optional<CurvedArcSpan>>& spans =
          face.arc_spans.empty() ? empty : face.arc_spans[l];
      const std::vector<std::optional<NurbsCurve>> empty_curves;
      const std::vector<std::optional<NurbsCurve>>& curves =
          l < face.curve_spans.size() ? face.curve_spans[l] : empty_curves;
      Result<std::vector<assemble_curved_piece>> pieces =
          assemble_curved_split_loop(face.loops[l], spans, curves, tolerance);
      if (!pieces) return pieces.error();
      layouts[f][l] = std::move(pieces.value());
      const std::size_t size = face.loops[l].size();
      for (assemble_curved_piece& piece : layouts[f][l]) {
        piece.v0 = welder.weld(face.loops[l][piece.start]);
        piece.v1 = welder.weld(face.loops[l][(piece.start + piece.count) % size]);
      }
    }
  }
  if (welder.points().size() > 0xFFFFFFFFull) {
    return Error{Errc::invalid_topology, "assemble_curved_solid: too many vertices", 0u, 0u};
  }

  // Step 3b: split every arc run at the welded vertices lying inside it. A run
  // becomes one edge between its two end vertices, so a vertex that another
  // face uses in the middle of the run would leave that face's piece of the arc
  // unpaired: the assembler pairs edges by endpoints only. Trimming cannot know
  // about the other operand's vertices, so the split happens here where every
  // vertex is known. It changes no geometry, only the edge subdivision.
  {
    const std::vector<Point3d>& vertices = welder.points();
    const double angle_epsilon = 1e-12;
    for (std::size_t f = 0; f < faces.size(); ++f) {
      for (std::size_t l = 0; l < layouts[f].size(); ++l) {
        std::vector<assemble_curved_piece> pieces = std::move(layouts[f][l]);
        std::vector<assemble_curved_piece> split_pieces;
        split_pieces.reserve(pieces.size());
        for (const assemble_curved_piece& piece : pieces) {
          const double span = std::abs(piece.sweep);
          if (!piece.arc || !(span > angle_epsilon)) {
            split_pieces.push_back(piece);
            continue;
          }
          const double radius = piece.circle.radius;
          const Vec3d normal = assemble_curved_unit(cross(piece.circle.x_axis,
                                                          piece.circle.y_axis));
          const double radial_slack = std::max(tolerance, 1e-9 * radius);
          const double direction = piece.sweep > 0.0 ? 1.0 : -1.0;
          const double start_angle = face_uv_circle_angle(piece.circle, vertices[piece.v0]);
          const auto fold = [](double angle) {
            const double turn = 2.0 * kFaceUvPi;
            double value = std::fmod(angle, turn);
            if (value < 0.0) value += turn;
            return value;
          };
          std::vector<std::pair<double, std::uint32_t>> splits;
          for (std::uint32_t v = 0; v < vertices.size(); ++v) {
            if (v == piece.v0 || v == piece.v1) continue;
            const Vec3d offset = vertices[v] - piece.circle.center;
            if (!(std::abs(dot(offset, normal)) <= radial_slack)) continue;
            const Vec3d in_plane = offset - normal * dot(offset, normal);
            if (!(std::abs(assemble_curved_length(in_plane) - radius) <= radial_slack)) {
              continue;
            }
            const double angle = face_uv_circle_angle(piece.circle, vertices[v]);
            const double along =
                fold(direction > 0.0 ? angle - start_angle : start_angle - angle);
            if (along <= angle_epsilon || along >= span - angle_epsilon) continue;
            splits.emplace_back(along, v);
          }
          if (splits.empty()) {
            split_pieces.push_back(piece);
            continue;
          }
          std::sort(splits.begin(), splits.end());
          double previous = 0.0;
          std::uint32_t previous_vertex = piece.v0;
          for (const std::pair<double, std::uint32_t>& split : splits) {
            if (!(split.first - previous > angle_epsilon)) continue;
            assemble_curved_piece sub = piece;
            sub.sweep = direction * (split.first - previous);
            sub.v0 = previous_vertex;
            sub.v1 = split.second;
            split_pieces.push_back(sub);
            previous = split.first;
            previous_vertex = split.second;
          }
          assemble_curved_piece tail = piece;
          tail.sweep = direction * (span - previous);
          tail.v0 = previous_vertex;
          tail.v1 = piece.v1;
          split_pieces.push_back(tail);
        }
        layouts[f][l] = std::move(split_pieces);
      }
    }
  }

  // Step 3c: drop the zero-length segments left by welding coincident points.
  // The seam-only cone chart carries two parameter copies of the apex (the cut
  // end and the back-seam copy) that evaluate to the same 3D point; both weld
  // to one vertex, so the segment between them has no 3D extent and must not
  // become an edge (its key would be v->v and it would be used only once). The
  // segment is dropped from the assembled loop, not from loops_uv, so the two
  // neighbouring coedges meet at the welded apex. A closed rim also starts and
  // ends at one vertex but carries a full turn, so it stays.
  for (std::vector<std::vector<assemble_curved_piece>>& face_layouts : layouts) {
    for (std::vector<assemble_curved_piece>& loop_pieces : face_layouts) {
      std::erase_if(loop_pieces, [tolerance](const assemble_curved_piece& piece) {
        if (piece.v0 != piece.v1) return false;
        if (piece.arc) return std::abs(piece.sweep) < 2.0 * kFaceUvPi - 1e-12;
        if (piece.has_nurbs && assemble_curved_curve_closed(piece.nurbs, tolerance)) return false;
        return true;
      });
    }
  }

  // One edge can arrive spelled as the exact arc on one face and as the chord
  // between its samples on the other: the face whose corner the trim pinned to
  // the cut circle keeps a vertex on the rim, while the face whose chain stops a
  // chord short keeps two samples apart and its span stays straight. Both faces
  // describe the same edge, so the chord adopts the arc's circle, sweep and
  // representation before the uses are grouped; an arc piece is never rewritten.
  //
  // The upgrade is provenance-gated: a chord only becomes an arc when one of the
  // two loops carrying the shared edge came out of a sampled cut curve, i.e. at
  // least one segment of that loop has a NURBS payload. Two analytic faces that
  // merely spell one shared edge as an arc and as a straight chord must stay
  // mismatched - their chord is real geometry, not the chordal approximation of a
  // cut chain, and rewriting it would silently change the face. This keeps
  // analytic booleans exactly as they were before the NURBS slice while the
  // mixed-spelling cut rims still collapse onto the arc. The payload does not sit
  // on the arc's own segment (the chain is collapsed onto the short chord, then
  // the remaining rim heals into arc runs), so the test is per loop, not per
  // segment.
  const auto loop_has_cut_payload = [&faces](std::size_t face, std::size_t loop) {
    if (face >= faces.size() || loop >= faces[face].curve_spans.size()) return false;
    return std::any_of(faces[face].curve_spans[loop].begin(),
                       faces[face].curve_spans[loop].end(),
                       [](const std::optional<NurbsCurve>& span) { return span.has_value(); });
  };
  std::vector<std::vector<bool>> cut_loop(layouts.size());
  for (std::size_t face = 0; face < layouts.size(); ++face) {
    cut_loop[face].resize(layouts[face].size());
    for (std::size_t loop = 0; loop < layouts[face].size(); ++loop) {
      cut_loop[face][loop] = loop_has_cut_payload(face, loop);
    }
  }
  for (std::size_t face = 0; face < layouts.size(); ++face) {
    for (std::size_t loop = 0; loop < layouts[face].size(); ++loop) {
      for (assemble_curved_piece& chord : layouts[face][loop]) {
        if (chord.arc || chord.count != 1) continue;
        const std::uint64_t chord_key = assemble_curved_edge_key(chord.v0, chord.v1);
        bool upgraded = false;
        for (std::size_t other_face = 0; other_face < layouts.size() && !upgraded; ++other_face) {
          // A spelling mismatch is always across the two faces that share the
          // edge. An arc on the chord's own face that happens to span the same
          // two vertices is a different edge: the region between the chord and
          // that arc is a real (if thin) face of this solid, and rewriting the
          // chord as the arc would degenerate that face into a zero-area lens
          // whose edge is then used four times. Such a face is an ordinary
          // chord whose endpoints merely lie on one circle.
          if (other_face == face) continue;
          for (std::size_t other_loop = 0;
               other_loop < layouts[other_face].size() && !upgraded; ++other_loop) {
            if (!cut_loop[face][loop] && !cut_loop[other_face][other_loop]) continue;
            for (const assemble_curved_piece& arc : layouts[other_face][other_loop]) {
              if (!arc.arc || !arc.circle.is_valid() || !(arc.circle.radius > 0.0)) continue;
              if (assemble_curved_edge_key(arc.v0, arc.v1) != chord_key) continue;
              const Vec3d normal = cross(arc.circle.x_axis, arc.circle.y_axis);
              const auto offset = [&](std::uint32_t vertex) {
                const Vec3d radial = welder.points()[vertex] - arc.circle.center;
                const double axial = dot(radial, normal);
                const double planar =
                    std::sqrt(std::max(0.0, dot(radial, radial) - axial * axial));
                const double gap = planar - arc.circle.radius;
                return std::sqrt(axial * axial + gap * gap);
              };
              if (!(offset(chord.v0) <= tolerance && offset(chord.v1) <= tolerance)) continue;
              // The endpoints alone cannot tell the arc this chord spells from a
              // different arc that merely passes through the same two vertices
              // (two circles through the cut corners, say). A chord that spells an
              // arc hugs it, so its span and the arc it replaces have nearly the
              // same length: the ratio is 1.006 for the 32-chord cut chains and
              // 1.11 even for a single chord over 90 degrees. A chord that cuts a
              // long way across its circle (the straight line closing a lens
              // between two arcs) has a ratio well above that and is real geometry
              // of its own, not a chordal spelling.
              const Vec3d chord_span = welder.points()[chord.v1] - welder.points()[chord.v0];
              const double chord_length = std::sqrt(dot(chord_span, chord_span));
              const double first = face_uv_circle_angle(arc.circle, welder.points()[chord.v0]);
              const double second = face_uv_circle_angle(arc.circle, welder.points()[chord.v1]);
              double sweep = second - first;
              while (sweep > kFaceUvPi) sweep -= 2.0 * kFaceUvPi;
              while (sweep < -kFaceUvPi) sweep += 2.0 * kFaceUvPi;
              if (!(chord_length > 0.0)) continue;
              if (!(std::abs(sweep) * arc.circle.radius <= 1.2 * chord_length)) continue;
              chord.arc = true;
              chord.circle = arc.circle;
              chord.sweep = sweep;
              upgraded = true;
            }
          }
        }
      }
    }
  }
  // Step 4: group the uses by undirected key and check that every edge is
  // shared by exactly two compatible pieces. A closed arc can start and end at
  // the same vertex, and two different circles (the outer equator and the tube
  // circle of a torus) can share that one seam vertex, so a key may hold several
  // distinct edges: arc uses only join a slot on the same circle, straight uses
  // only a straight slot.
  std::vector<assemble_curved_use> uses;
  std::vector<assemble_curved_edge_slot> edges;
  std::unordered_map<std::uint64_t, std::vector<std::size_t>> edges_of_key;
  // How many pieces meet on each vertex pair. An open NURBS pair split at a
  // seam puts two distinct edges on one key (four uses); a key with only two
  // uses is one edge, so the uses belong to one slot even when their curves
  // disagree and the compatibility check must report the mismatch.
  std::unordered_map<std::uint64_t, std::size_t> uses_of_key;
  for (const std::vector<std::vector<assemble_curved_piece>>& face : layouts) {
    for (const std::vector<assemble_curved_piece>& loop : face) {
      for (const assemble_curved_piece& piece : loop) {
        ++uses_of_key[assemble_curved_edge_key(piece.v0, piece.v1)];
      }
    }
  }
  for (std::size_t f = 0; f < faces.size(); ++f) {
    for (std::size_t l = 0; l < layouts[f].size(); ++l) {
      for (std::size_t p = 0; p < layouts[f][l].size(); ++p) {
        assemble_curved_piece& piece = layouts[f][l][p];
        assemble_curved_use use;
        use.face = f;
        use.loop = l;
        use.piece = p;
        use.v0 = piece.v0;
        use.v1 = piece.v1;
        use.arc = piece.arc;
        use.sweep = piece.sweep;
        const std::uint64_t key = assemble_curved_edge_key(piece.v0, piece.v1);
        std::size_t edge = edges.size();
        const auto found = edges_of_key.find(key);
        if (found != edges_of_key.end()) {
          for (const std::size_t candidate : found->second) {
            const assemble_curved_edge_slot& slot = edges[candidate];
            if (slot.arc != piece.arc) continue;
            if (piece.arc) {
              if (!assemble_curved_same_circle(slot.circle, piece.circle, tolerance)) continue;
              // Two parallel arcs can join the same pair of vertices on one
              // circle (a closed rim split at a welded vertex yields a long and
              // a short arc). They are distinct edges, so the spans must match.
              const double sweep_tolerance =
                  std::max(1e-12, 4.0 * tolerance / std::max(slot.circle.radius, 1e-12));
              if (!(std::abs(std::abs(piece.sweep) - std::abs(slot.sweep)) <= sweep_tolerance)) {
                continue;
              }
            } else if (slot.v0 == slot.v1 || piece.v0 == piece.v1) {
              // Closed edges all collapse onto one seam vertex; the curve is
              // what distinguishes them. Two uses share the edge only when both
              // carry the same closed curve (in either orientation).
              if (slot.has_nurbs != piece.has_nurbs) continue;
              if (piece.has_nurbs &&
                  !assemble_curved_same_curve(slot.nurbs, piece.nurbs, tolerance) &&
                  !assemble_curved_same_curve(slot.nurbs, piece.nurbs.reversed(), tolerance)) {
                continue;
              }
            } else if (piece.has_nurbs && slot.has_nurbs && uses_of_key[key] > 2u) {
              // Two different open NURBS edges can share the same vertex pair
              // (the two halves of a closed intersection loop split at one seam
              // on a periodic face). The curve, not the vertex pair, decides
              // which uses belong to the same edge.
              if (!assemble_curved_same_curve(slot.nurbs, piece.nurbs, tolerance) &&
                  !assemble_curved_same_curve(slot.nurbs, piece.nurbs.reversed(), tolerance)) {
                continue;
              }
            }
            edge = candidate;
            break;
          }
        }
        if (edge == edges.size()) {
          // No slot on this key accepts the piece. If the key already holds an
          // edge of the other kind, attach to it so the compatibility checks
          // below report the mismatch (an arc shared with a chord) instead of
          // leaving two half-used edges behind. That only applies when the piece
          // is alone on its side: when the same vertex pair carries two pieces
          // of this kind, they are an edge of their own and get their own slot.
          if (found != edges_of_key.end()) {
            for (const std::size_t candidate : found->second) {
              if (edges[candidate].arc != piece.arc && edges[candidate].uses.size() == 1u &&
                  edges[candidate].v0 != edges[candidate].v1) {
                edge = candidate;
                break;
              }
            }
          }
        }
        if (edge == edges.size()) {
          assemble_curved_edge_slot slot;
          slot.v0 = piece.v0;
          slot.v1 = piece.v1;
          slot.arc = piece.arc;
          slot.sweep = piece.sweep;
          slot.circle = piece.circle;
          if (!piece.arc && piece.has_nurbs) {
            slot.has_nurbs = true;
            slot.nurbs = piece.nurbs;
            // Edge geometry always runs from v0 to v1: a pcurve lists its
            // points along t0 -> t1, starting at the edge's start vertex. The
            // face that first defines the edge may walk it either way round,
            // so orient the stored copy against the welded start point. A closed
            // edge has both ends on its one seam vertex, so its orientation is
            // the defining face's loop orientation.
            if (piece.nurbs.is_valid() &&
                !assemble_curved_curve_closed(piece.nurbs, tolerance)) {
              const std::pair<double, double> domain = piece.nurbs.domain();
              const double to_start = assemble_curved_distance(
                  piece.nurbs.eval(domain.first), welder.points()[slot.v0]);
              const double to_end = assemble_curved_distance(
                  piece.nurbs.eval(domain.second), welder.points()[slot.v0]);
              if (to_end < to_start) slot.nurbs = piece.nurbs.reversed();
            }
          }
          edges.push_back(slot);
          edges_of_key[key].push_back(edge);
        }
        use.edge = edge;
        piece.use = uses.size();
        uses.push_back(use);
        edges[use.edge].uses.push_back(uses.size() - 1);
      }
    }
  }

  for (std::size_t e = 0; e < edges.size(); ++e) {
    const assemble_curved_edge_slot& slot = edges[e];
    if (slot.uses.size() != 2u) {
      return Error{Errc::invalid_topology, "assemble_curved_solid: edge is used once", 0u, 0u};
    }
  }
  for (std::size_t e = 0; e < edges.size(); ++e) {
    const assemble_curved_edge_slot& slot = edges[e];
    for (std::size_t k = 1; k < slot.uses.size(); ++k) {
      assemble_curved_use& use = uses[slot.uses[k]];
      const assemble_curved_piece& piece = layouts[use.face][use.loop][use.piece];
      if (use.arc != slot.arc) {
        return Error{Errc::invalid_topology,
                     "assemble_curved_solid: shared edge curve mismatch", 0u, 0u};
      }
      if (!slot.arc) {
        // Both faces of a shared edge must describe the same curve: either both
        // carry a NURBS curve and it compares equal, or neither does. A face
        // that traverses the edge the other way round may hand its curve over
        // reversed, so the comparison accepts either orientation.
        bool matches = piece.has_nurbs == slot.has_nurbs;
        if (matches && slot.has_nurbs) {
          matches = assemble_curved_same_curve(piece.nurbs, slot.nurbs, tolerance) ||
                    assemble_curved_same_curve(piece.nurbs.reversed(), slot.nurbs, tolerance);
        }
        if (!matches && piece.has_nurbs != slot.has_nurbs) {
          if (slot.has_nurbs) {
            matches = assemble_curved_straight_payload(
                slot.nurbs, welder.points()[slot.v0], welder.points()[slot.v1], tolerance);
          } else {
            matches = assemble_curved_straight_payload(
                piece.nurbs, welder.points()[piece.v0], welder.points()[piece.v1], tolerance);
          }
        }
        if (!matches) {
          return Error{Errc::invalid_topology,
                       "assemble_curved_solid: shared edge curve mismatch", 0u, 0u};
        }
      }
      if (slot.arc) {
        if (!assemble_curved_same_circle(piece.circle, slot.circle, tolerance)) {
          return Error{Errc::invalid_topology,
                       "assemble_curved_solid: shared edge curve mismatch", 0u, 0u};
        }
        const double sweep_tolerance =
            std::max(1e-12, 4.0 * tolerance / std::max(slot.circle.radius, 1e-12));
        if (!(std::abs(std::abs(piece.sweep) - std::abs(slot.sweep)) <= sweep_tolerance)) {
          return Error{Errc::invalid_topology,
                       "assemble_curved_solid: shared edge curve mismatch", 0u, 0u};
        }
        // The sweep sign is measured against the piece's own circle frame, and
        // two faces may describe the same circle with anti-parallel normals
        // (same_circle above accepts that). Fold the frame alignment in before
        // comparing directions, otherwise a shared arc traversed oppositely on
        // the two faces looks like two forward runs.
        Vec3d slot_normal{0.0, 0.0, 0.0};
        Vec3d piece_normal{0.0, 0.0, 0.0};
        const bool slot_has_normal = assemble_curved_circle_normal(slot.circle, slot_normal);
        const bool piece_has_normal = assemble_curved_circle_normal(piece.circle, piece_normal);
        const double alignment =
            slot_has_normal && piece_has_normal ? dot(piece_normal, slot_normal) : 1.0;
        const double piece_direction =
            (piece.sweep < 0.0 ? -1.0 : 1.0) * (alignment >= 0.0 ? 1.0 : -1.0);
        const double slot_direction = slot.sweep < 0.0 ? -1.0 : 1.0;
        use.reversed = piece_direction != slot_direction;
      } else if (slot.v0 == slot.v1) {
        // A closed edge has one vertex, so the endpoints cannot tell the
        // direction; the payload orientation carries it.
        bool backward = false;
        if (slot.has_nurbs && piece.has_nurbs) {
          backward = assemble_curved_same_curve(piece.nurbs.reversed(), slot.nurbs, tolerance) &&
                     !assemble_curved_same_curve(piece.nurbs, slot.nurbs, tolerance);
        }
        use.reversed = backward;
      } else {
        use.reversed = use.v0 != slot.v0;
      }
    }
  }

  // Step 5: shared vertices, edges and surfaces.
  SolidEditor editor;
  std::vector<VertexId> vertex_ids;
  vertex_ids.reserve(welder.points().size());
  for (const Point3d& point : welder.points()) {
    const Result<VertexId> vertex = editor.add_vertex(point, tolerance);
    if (!vertex) return vertex.error();
    vertex_ids.push_back(vertex.value());
  }

  std::vector<std::uint32_t> surface_ids(faces.size(), kNoGeometry);
  std::vector<const SurfaceGeometry*> unique_surfaces;
  std::vector<std::uint32_t> unique_surface_ids;
  for (std::size_t f = 0; f < faces.size(); ++f) {
    std::uint32_t id = kNoGeometry;
    for (std::size_t k = 0; k < unique_surfaces.size(); ++k) {
      if (assemble_curved_same_surface(faces[f].surface, *unique_surfaces[k], tolerance)) {
        id = unique_surface_ids[k];
        break;
      }
    }
    if (id == kNoGeometry) {
      id = editor.add_surface(faces[f].surface);
      unique_surfaces.push_back(&faces[f].surface);
      unique_surface_ids.push_back(id);
    }
    surface_ids[f] = id;
  }

  for (assemble_curved_edge_slot& slot : edges) {
    if (slot.arc) {
      Vec3d normal{0.0, 0.0, 0.0};
      if (!assemble_curved_circle_normal(slot.circle, normal)) {
        return Error{Errc::invalid_topology, "assemble_curved_solid: arc run is inconsistent", 0u,
                     0u};
      }
      const Vec3d start_radial =
          assemble_curved_unit(welder.points()[slot.v0] - slot.circle.center);
      if (!(assemble_curved_length(start_radial) > 0.0)) {
        return Error{Errc::invalid_topology, "assemble_curved_solid: arc run is inconsistent", 0u,
                     0u};
      }
      Vec3d y_axis = assemble_curved_unit(cross(normal, start_radial));
      if (!(assemble_curved_length(y_axis) > 0.0)) {
        return Error{Errc::invalid_topology, "assemble_curved_solid: arc run is inconsistent", 0u,
                     0u};
      }
      // The edge starts at the run's start point (angle zero) and parameterises
      // towards the run's sweep: a negative run flips the handedness instead of
      // moving the start angle.
      if (slot.sweep < 0.0) y_axis = y_axis * -1.0;
      double t1 = std::abs(slot.sweep);
      if (slot.v0 == slot.v1 && t1 >= 2.0 * kFaceUvPi - 1e-12) t1 = 2.0 * kFaceUvPi;
      slot.circle = CircleCurve3{slot.circle.center, start_radial, y_axis, slot.circle.radius};
      slot.t0 = 0.0;
      slot.t1 = t1;
      slot.curve = editor.add_curve(CurveGeometry{slot.circle});
    } else if (slot.has_nurbs) {
      // The caller's own curve becomes the edge geometry; its parameter domain
      // is the edge's range, so the pcurve sampler walks the real spline. Both
      // faces of a shared edge trim their corners independently, so their payload
      // copies can end a fraction of the trim weld apart; re-anchoring the
      // control polygon on the welded vertices makes the payload agree with the
      // topology, with the pcurves sampled from it, and with the tessellation
      // weld, which requires the curve to meet its vertices exactly.
      std::vector<Point3d> control = slot.nurbs.control_points();
      if (control.size() >= 2u) {
        std::vector<double> knots = slot.nurbs.knots();
        std::vector<double> weights = slot.nurbs.weights();
        control.front() = welder.points()[slot.v0];
        control.back() = welder.points()[slot.v1];
        const NurbsCurve anchored(slot.nurbs.degree(), std::move(knots), std::move(control),
                                  std::move(weights));
        if (anchored.is_valid()) slot.nurbs = anchored;
      }
      const std::pair<double, double> domain = slot.nurbs.domain();
      slot.curve = editor.add_curve(CurveGeometry{slot.nurbs});
      slot.t0 = domain.first;
      slot.t1 = domain.second;
    } else {
      const std::array<Point3d, 2> span_points{welder.points()[slot.v0],
                                               welder.points()[slot.v1]};
      const Result<NurbsCurve> curve = make_polyline_curve(span_points);
      if (!curve) return curve.error();
      slot.curve = editor.add_curve(CurveGeometry{curve.value()});
      slot.t0 = 0.0;
      slot.t1 = 1.0;
    }
    const Result<EdgeId> edge =
        editor.add_edge(vertex_ids[slot.v0], vertex_ids[slot.v1], slot.curve, slot.t0, slot.t1,
                        tolerance);
    if (!edge) return edge.error();
    slot.id = edge.value();
  }

  std::vector<FaceId> face_ids;
  face_ids.reserve(faces.size());
  for (std::size_t f = 0; f < faces.size(); ++f) {
    const Result<FaceId> face = editor.add_face(surface_ids[f], faces[f].reversed, tolerance);
    if (!face) return face.error();
    face_ids.push_back(face.value());
  }

  // Step 6: one dense pcurve per coedge, always in the edge direction.
  for (std::size_t f = 0; f < faces.size(); ++f) {
    const CurvedAssembledFace& face = faces[f];
    const Result<FaceUvProjection> projection =
        assemble_curved_projection(face.surface, tolerance);
    if (!projection) return projection.error();
    for (std::size_t l = 0; l < face.loops.size(); ++l) {
      const std::size_t size = face.loops[l].size();
      std::vector<CoedgeSpec> coedges;
      coedges.reserve(layouts[f][l].size());
      for (const assemble_curved_piece& piece : layouts[f][l]) {
        const assemble_curved_use& use = uses[piece.use];
        const assemble_curved_edge_slot& slot = edges[use.edge];
        // M4d-5e: an operand coedge the cut never touched hands its stored
        // pcurve down as a uv polyline. The volume reader integrates that
        // polygon, so re-sampling it here would make the same face contribute
        // two different areas to the two bodies. The stored points are used as
        // they are, with the two welded ends proving that the polyline belongs
        // to this piece; a piece the split carved out of a healed run has no
        // span of its own and keeps the sampled boundary.
        std::vector<Point2d> adopted;
        bool has_adopted = false;
        if (l < face.pcurve_spans.size() && piece.start < face.pcurve_spans[l].size() &&
            face.pcurve_spans[l][piece.start].has_value()) {
          adopted = *face.pcurve_spans[l][piece.start];
          if (use.reversed) std::reverse(adopted.begin(), adopted.end());
          const double slack = std::max(8.0 * tolerance, 1e-12);
          has_adopted = adopted.size() >= 2u &&
                        assemble_curved_distance(face_uv_eval(projection.value(), adopted.front()),
                                                 welder.points()[slot.v0]) <= slack &&
                        assemble_curved_distance(face_uv_eval(projection.value(), adopted.back()),
                                                 welder.points()[slot.v1]) <= slack;
        }
        std::uint32_t pcurve = 0u;
        if (has_adopted) {
          pcurve = editor.add_pcurve(Pcurve2d{std::move(adopted)});
        } else {
          std::vector<Point3d> samples;
          if (slot.arc) {
            const double span = slot.t1 - slot.t0;
            const double ratio = std::min(std::min(tolerance, 1e-6) / slot.circle.radius, 1.0);
            const double step = 2.0 * std::acos(1.0 - ratio);
            double count = std::ceil(span / step);
            if (!std::isfinite(count) || count < 32.0) count = 32.0;
            if (count > 4096.0) count = 4096.0;
            const std::size_t segments = static_cast<std::size_t>(count);
            samples.reserve(segments + 1);
            for (std::size_t k = 0; k <= segments; ++k) {
              const double fraction =
                  static_cast<double>(k) / static_cast<double>(segments);
              samples.push_back(slot.circle.eval(slot.t0 + span * fraction));
            }
          } else if (slot.has_nurbs) {
            // A planar face's contribution to the volume is its area times a linear
            // function of position, so the chord bias of its boundary polyline,
            // -(2/3) * length * sagitta per curve, never cancels: the top and bottom
            // caps of a cut prism disagree by exactly that much, and a
            // reference-free volume reports the mismatch as error. Sampling the
            // pcurves of planar faces finer keeps that bias well below the volume
            // tolerance. Curved faces keep the model tolerance: their chord error is
            // a consistent approximation that both sides of a cut share, and
            // densifying them only costs points.
            const double pcurve_tolerance =
                std::holds_alternative<Plane3>(faces[f].surface) ? tolerance * (1.0 / 8.0)
                                                                 : tolerance;
            samples = assemble_curved_sample_curve(slot.nurbs, slot.t0, slot.t1, pcurve_tolerance);
          } else {
            samples.push_back(welder.points()[slot.v0]);
            samples.push_back(welder.points()[slot.v1]);
          }
          const std::size_t seed_index =
              use.reversed ? (piece.start + piece.count) % size : piece.start;
          const Result<std::uint32_t> added = assemble_curved_add_pcurve(
              editor, projection.value(), samples, face.loops_uv[l][seed_index]);
          if (!added) return added.error();
          pcurve = added.value();
        }
        coedges.push_back(CoedgeSpec{slot.id, use.reversed, pcurve, tolerance});
      }
      const Result<LoopId> loop = editor.add_loop(face_ids[f], coedges, l == 0);
      if (!loop) return loop.error();
    }
  }

  // Step 7 and 8: one closed shell, one solid, then commit.
  const Result<ShellId> shell = editor.add_shell(face_ids, true);
  if (!shell) return shell.error();
  const std::array<ShellId, 1> shells{shell.value()};
  const Result<SolidId> solid = editor.add_solid(shells, tolerance);
  if (!solid) return solid.error();
  Result<Brep> committed = editor.commit();
  if (!committed) return committed.error();

  // Step 9: surface the first topology finding.
  const ValidationReport report = validate_topology(committed.value());
  if (!report.ok()) {
    const ValidationIssue& issue = report.issues.front();
    return Error{Errc::invalid_topology, issue.message, issue.entity, 0u};
  }
  return std::move(committed).value();
}

}  // namespace assemble_curved_detail
}  // namespace detail

inline Result<Brep> assemble_curved_solid(std::span<const CurvedAssembledFace> faces,
                                          double tolerance) {
  return detail::assemble_curved_detail::assemble_curved_impl(faces, tolerance);
}

}  // namespace v1
}  // namespace geom
