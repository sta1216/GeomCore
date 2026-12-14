#pragma once

// Prismatic and ruled solids from curved sections.
//
// A `CurvedProfile2d` is one closed loop of straight, arc and NURBS segments in
// a plane. This header turns such a loop into a B-rep solid two ways:
//
//   * `extrude_curved_profile` sweeps it along the plane normal;
//   * `loft_curved_sections` rules it to a second, structurally matching loop
//     on a parallel plane.
//
// Representation: every section segment becomes one exact `NurbsCurve` with
// domain [0, 1] (a straight segment is a degree-1 curve, an arc is an exact
// rational quadratic arc chain, a NURBS segment keeps the caller's control net
// with its knots renormalised). Each wall is then one tensor-product
// `NurbsSurface`: u follows the segment curve, v runs from one section plane to
// the other, so `du x dv` is the outward normal of a counter-clockwise section.
// The caps carry the same curve objects as the walls, which is what lets the
// assembler weld cap and wall edges onto one NURBS edge.
//
// The u knot vector of every wall patch is renormalised to [0, 1]:
// `face_uv_projection` rejects NURBS patches whose u domain exceeds pi, and the
// normalised parameter also makes the caps and the walls agree bit for bit on
// the shared curve payloads.
//
// A section that is a single closed NURBS curve is split at its interior knot
// values into exact pieces (`nurbs_curve_segment`) and then follows the ordinary
// multi-segment path; a closed curve with fewer than two interior spans cannot
// form a cap and is rejected with `Errc::degenerate` and "curved_profile:
// section is not a simple loop".
//
// Beyond the design table, `loft_curved_sections` also rejects two coincident
// section planes with `Errc::degenerate` and
// "loft_curved_sections: section planes must be distinct": a zero-length loft
// has no material between the sections.

#include <geom/brep/assemble_curved.hpp>
#include <geom/brep/plane_frame.hpp>
#include <geom/cgeom/curved_profile2.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/cgeom/triangulate2.hpp>
#include <geom/core/error.hpp>
#include <geom/core/result.hpp>
#include <geom/curves/nurbs_curve.hpp>
#include <geom/curves/nurbs_curve_segment.hpp>
#include <geom/primitives/point.hpp>
#include <geom/primitives/vec.hpp>
#include <geom/surfaces/nurbs_surface.hpp>
#include <geom/surfaces/plane.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>

namespace geom {
inline namespace v1 {
namespace detail {

// One curved section normalised into a plane: the caller's segments become one
// exact NURBS curve per segment, all with domain [0, 1] and running with the
// section's counter-clockwise winding.
struct curved_section_shape {
  PlaneFrame frame;
  std::vector<Point2d> points;     // section vertices in the frame's 2D basis
  std::vector<Point3d> points3;    // the same vertices lifted onto the plane
  std::vector<NurbsCurve> curves;  // curves[i] runs points3[i] -> points3[i + 1]
};

// Signed double area from the profile's own Green terms, in the caller's 2D
// coordinates: positive means the loop runs counter-clockwise.
inline double curved_section_signed_double_area(const CurvedProfile2d& profile) noexcept {
  double total = 0.0;
  for (const ProfileSegment& segment : profile.segments) {
    if (segment.is_nurbs) {
      total += curved_profile_detail::nurbs_green_term(segment.curve);
    } else if (segment.is_arc) {
      total += segment.center[0] * (segment.end[1] - segment.start[1]) -
               segment.center[1] * (segment.end[0] - segment.start[0]) +
               segment.radius * segment.radius * segment.arc_sweep;
    } else {
      total += segment.start[0] * segment.end[1] - segment.end[0] * segment.start[1];
    }
  }
  return total;
}

// Walks the loop backwards: same geometry, opposite winding.
inline CurvedProfile2d curved_section_reversed(const CurvedProfile2d& profile) {
  CurvedProfile2d reversed;
  reversed.reversed_ok = profile.reversed_ok;
  reversed.segments.reserve(profile.segments.size());
  for (std::size_t i = profile.segments.size(); i > 0; --i) {
    ProfileSegment segment = profile.segments[i - 1];
    std::swap(segment.start, segment.end);
    if (segment.is_nurbs) {
      segment.curve = segment.curve.reversed();
    } else if (segment.is_arc) {
      segment.arc_sweep = -segment.arc_sweep;
    }
    reversed.segments.push_back(std::move(segment));
  }
  return reversed;
}

// Clamped knot vector of a chain of quadratic Bezier spans: {0, 0, 0}, then each
// interior breakpoint doubled, then {1, 1, 1}.
inline std::vector<double> curved_section_bezier_knots(int spans) {
  std::vector<double> knots;
  knots.reserve(static_cast<std::size_t>(2 * spans + 4));
  knots.insert(knots.end(), 3, 0.0);
  for (int k = 1; k < spans; ++k) {
    const double u = static_cast<double>(k) / static_cast<double>(spans);
    knots.push_back(u);
    knots.push_back(u);
  }
  knots.insert(knots.end(), 3, 1.0);
  return knots;
}

inline NurbsCurve curved_section_straight_curve(const Point3d& start, const Point3d& end) {
  return NurbsCurve(1, {0.0, 0.0, 1.0, 1.0}, {start, end}, {1.0, 1.0});
}

// Exact rational quadratic arc: |sweep| is split into spans of at most pi / 2 so
// the middle weight cos(delta / 2) stays at or above cos(pi / 4) and the middle
// control point radius / middle weight stays finite and close to the radius.
inline NurbsCurve curved_section_arc_curve(const ProfileSegment& segment, const PlaneFrame& frame) {
  constexpr double kHalfPi = 1.5707963267948966192313216916398;
  const double sweep = segment.arc_sweep;
  const int spans =
      std::max(1, static_cast<int>(std::ceil(std::fabs(sweep) / kHalfPi - 1e-9)));
  const double delta = sweep / static_cast<double>(spans);
  const double middle_weight = std::cos(0.5 * delta);
  const double start_angle =
      std::atan2(segment.start[1] - segment.center[1], segment.start[0] - segment.center[0]);
  std::vector<Point3d> controls;
  std::vector<double> weights;
  controls.reserve(static_cast<std::size_t>(2 * spans + 1));
  weights.reserve(static_cast<std::size_t>(2 * spans + 1));
  for (int k = 0; k < spans; ++k) {
    const double point_angle = start_angle + static_cast<double>(k) * delta;
    const Point2d point =
        k == 0 ? segment.start
               : Point2d{segment.center[0] + segment.radius * std::cos(point_angle),
                         segment.center[1] + segment.radius * std::sin(point_angle)};
    const double middle_angle = start_angle + (static_cast<double>(k) + 0.5) * delta;
    const double reach = segment.radius / middle_weight;
    const Point2d middle{segment.center[0] + reach * std::cos(middle_angle),
                         segment.center[1] + reach * std::sin(middle_angle)};
    controls.push_back(plane_frame_to_3d(frame, point));
    weights.push_back(1.0);
    controls.push_back(plane_frame_to_3d(frame, middle));
    weights.push_back(middle_weight);
  }
  controls.push_back(plane_frame_to_3d(frame, segment.end));
  weights.push_back(1.0);
  return NurbsCurve(2, curved_section_bezier_knots(spans), std::move(controls),
                    std::move(weights));
}

// The segment's curve carried into 3D. The caller's 2D section coordinate is the
// frame's (u, v) pair, so a NURBS segment's control points are mapped through
// the frame (their z is ignored) and its knots are renormalised to [0, 1]. The
// first and last control points are snapped to the section vertices so the caps
// and the walls agree bit for bit on every shared endpoint.
inline NurbsCurve curved_section_segment_curve(const ProfileSegment& segment, const PlaneFrame& frame,
                                               const Point3d& start, const Point3d& end) {
  if (segment.is_nurbs) {
    std::vector<Point3d> controls;
    controls.reserve(segment.curve.control_count());
    for (const Point3d& control : segment.curve.control_points()) {
      controls.push_back(plane_frame_to_3d(frame, Point2d{control[0], control[1]}));
    }
    std::vector<double> knots = segment.curve.knots();
    const std::pair<double, double> domain = segment.curve.domain();
    if (domain.second > domain.first &&
        !(domain.first == 0.0 && domain.second == 1.0)) {
      const double scale = 1.0 / (domain.second - domain.first);
      for (double& knot : knots) knot = (knot - domain.first) * scale;
    }
    if (!controls.empty()) {
      controls.front() = start;
      controls.back() = end;
    }
    return NurbsCurve(segment.curve.degree(), std::move(knots), std::move(controls),
                      segment.curve.weights());
  }
  if (segment.is_arc) return curved_section_arc_curve(segment, frame);
  return curved_section_straight_curve(start, end);
}

// A section sampled into a polygon: sixteen points per segment, consecutive
// duplicates removed. This is the certificate polygon for the simplicity test.
inline std::vector<Point2d> curved_section_sample_polygon(const curved_section_shape& shape) {
  constexpr std::size_t kSamplesPerCurve = 16;
  std::vector<Point2d> polygon;
  polygon.reserve(shape.curves.size() * kSamplesPerCurve);
  for (const NurbsCurve& curve : shape.curves) {
    for (std::size_t k = 0; k < kSamplesPerCurve; ++k) {
      const double t = static_cast<double>(k) / static_cast<double>(kSamplesPerCurve);
      const Point2d point = plane_frame_to_2d(shape.frame, curve.eval(t));
      if (!polygon.empty() && polygon.back()[0] == point[0] && polygon.back()[1] == point[1]) {
        continue;
      }
      polygon.push_back(point);
    }
  }
  while (polygon.size() > 1) {
    const Point2d& first = polygon.front();
    const Point2d& last = polygon.back();
    if (first[0] != last[0] || first[1] != last[1]) break;
    polygon.pop_back();
  }
  return polygon;
}

// The sampled section must be a simple polygon: at least three distinct points,
// a valid ring, triangulable, and free of proper crossings.
inline bool curved_section_is_simple_loop(const curved_section_shape& shape) {
  const std::vector<Point2d> polygon = curved_section_sample_polygon(shape);
  if (polygon.size() < 3) return false;
  Polygon2d ring;
  ring.vertices = polygon;
  ring.ring_starts = {0u, static_cast<std::uint32_t>(polygon.size())};
  if (validate_polygon2(ring) != Errc::none) return false;
  if (!triangulate_polygon2(ring).ok) return false;
  const std::size_t count = polygon.size();
  for (std::size_t i = 0; i < count; ++i) {
    const std::size_t a = i;
    const std::size_t b = (i + 1) % count;
    for (std::size_t j = i + 1; j < count; ++j) {
      const std::size_t c = j;
      const std::size_t d = (j + 1) % count;
      if (c == b || d == a) continue;  // adjacent edges share an endpoint
      if (properly_cross(polygon[a], polygon[b], polygon[c], polygon[d])) return false;
    }
  }
  return true;
}

// A section that is one closed NURBS curve is split at its interior knot values
// into the ordinary multi-segment loop the walls and caps expect. The split
// pieces are exact restrictions of the caller's curve, so the caps and the walls
// still share one curve payload. Returns an empty profile when the segment is
// not a closed NURBS curve or has fewer than two interior knot spans (fewer than
// three pieces), which the caller reports as not a simple loop.
// True when the segment is a NURBS curve whose two domain ends coincide.
inline bool curved_section_segment_is_closed_nurbs(const ProfileSegment& segment) {
  if (!segment.is_nurbs || segment.is_arc || !segment.curve.is_valid()) return false;
  const auto domain = segment.curve.domain();
  const Point3d first = segment.curve.eval(domain.first);
  const Point3d last = segment.curve.eval(domain.second);
  const double extent = 1.0 + std::fabs(first[0]) + std::fabs(first[1]);
  const double slack = 1e-9 * extent;
  return std::fabs(first[0] - last[0]) <= slack && std::fabs(first[1] - last[1]) <= slack;
}

inline CurvedProfile2d curved_section_split_closed_nurbs(const CurvedProfile2d& caller) {
  CurvedProfile2d split;
  if (caller.segments.size() != 1) return split;
  const ProfileSegment& only = caller.segments.front();
  if (!curved_section_segment_is_closed_nurbs(only)) return split;
  const auto domain = only.curve.domain();
  std::vector<double> breaks;
  for (const double knot : only.curve.knots()) {
    if (!(knot > domain.first) || !(knot < domain.second)) continue;
    if (!breaks.empty() && breaks.back() == knot) continue;
    breaks.push_back(knot);
  }
  if (breaks.size() < 2) return split;
  breaks.push_back(domain.second);
  double start = domain.first;
  for (const double stop : breaks) {
    if (!(stop > start)) continue;
    const Result<NurbsCurve> piece = nurbs_curve_segment(only.curve, start, stop);
    if (!piece.has_value()) {
      split.segments.clear();
      return split;
    }
    ProfileSegment segment{};
    const Point3d piece_start = piece.value().eval(start);
    const Point3d piece_end = piece.value().eval(stop);
    segment.start = Point2d{piece_start[0], piece_start[1]};
    segment.end = Point2d{piece_end[0], piece_end[1]};
    segment.is_nurbs = true;
    segment.curve = piece.value();
    split.segments.push_back(segment);
    start = stop;
  }
  return split;
}

// Validates, normalises the winding and converts the caller's loop into the
// canonical shape. `single_curve_message` is the operator-specific message for a
// single open segment, the one remaining one-curve limitation.
inline Result<curved_section_shape> curved_section_build(const PlaneFrame& frame,
                                                         const CurvedProfile2d& caller,
                                                         const char* single_curve_message) {
  const Result<void> validation = validate_curved_profile(caller);
  if (!validation.has_value()) return validation.error();
  if (caller.segments.empty()) {
    return Error{Errc::degenerate, "curved_profile: section loop is not closed"};
  }
  if (caller.segments.size() == 1) {
    const CurvedProfile2d split = curved_section_split_closed_nurbs(caller);
    if (!split.segments.empty()) return curved_section_build(frame, split, single_curve_message);
    if (curved_section_segment_is_closed_nurbs(caller.segments.front())) {
      return Error{Errc::degenerate, "curved_profile: section is not a simple loop"};
    }
    return Error{Errc::unsupported, single_curve_message};
  }
  if (caller.segments.size() < 3) {
    return Error{Errc::degenerate, "curved_profile: section is not a simple loop"};
  }
  const double double_area = curved_section_signed_double_area(caller);
  if (!(double_area > 0.0) && !(double_area < 0.0)) {
    return Error{Errc::degenerate, "curved_profile: section is not a simple loop"};
  }
  const CurvedProfile2d profile = double_area < 0.0 ? curved_section_reversed(caller) : caller;
  curved_section_shape shape;
  shape.frame = frame;
  shape.points.reserve(profile.segments.size());
  shape.points3.reserve(profile.segments.size());
  shape.curves.reserve(profile.segments.size());
  for (const ProfileSegment& segment : profile.segments) {
    const Point3d start = plane_frame_to_3d(frame, segment.start);
    const Point3d end = plane_frame_to_3d(frame, segment.end);
    shape.points.push_back(segment.start);
    shape.points3.push_back(start);
    shape.curves.push_back(curved_section_segment_curve(segment, frame, start, end));
  }
  if (!curved_section_is_simple_loop(shape)) {
    return Error{Errc::degenerate, "curved_profile: section is not a simple loop"};
  }
  return shape;
}

// The plane that faces the other way out of the solid: the base cap of an
// extrusion and the lower cap of a loft store this plane so that every cap keeps
// its stored surface normal pointing out of the solid.
inline Plane3 curved_section_opposite_plane(const Plane3& plane) noexcept {
  return Plane3{Vec3d{-plane.normal[0], -plane.normal[1], -plane.normal[2]}, -plane.offset};
}

inline std::vector<Point2d> curved_section_cap_uv(const PlaneFrame& frame,
                                                  const std::vector<Point3d>& points) {
  std::vector<Point2d> uv;
  uv.reserve(points.size());
  for (const Point3d& point : points) uv.push_back(plane_frame_to_2d(frame, point));
  return uv;
}

// One planar cap: the loop runs counter-clockwise about the stored plane normal,
// which is the cap's outward direction, and the base cap walks the section
// backwards (`backwards`) so that neighbouring faces share every edge in
// opposite directions. The loop is never marked reversed: the mass and volume
// integrators read a cap's signed loop area in the stored plane's frame, so the
// stored plane must already be the outward one.
inline CurvedAssembledFace curved_section_cap_face(const std::vector<Point3d>& points,
                                                   const std::vector<Point2d>& uv,
                                                   const std::vector<NurbsCurve>& curves,
                                                   const Plane3& plane, bool backwards) {
  const std::size_t count = points.size();
  CurvedAssembledFace face;
  face.surface = plane;
  face.reversed = false;
  face.loops.resize(1);
  face.loops_uv.resize(1);
  face.curve_spans.resize(1);
  face.loops[0].reserve(count);
  face.loops_uv[0].reserve(count);
  face.curve_spans[0].resize(count);
  for (std::size_t j = 0; j < count; ++j) {
    const std::size_t p = backwards ? (count - j) % count : j;
    const std::size_t q = backwards ? count - 1 - j : j;
    face.loops[0].push_back(points[p]);
    face.loops_uv[0].push_back(uv[p]);
    face.curve_spans[0][j] = curves[q];
  }
  return face;
}

inline Point3d curved_section_translate(const Point3d& point, const Vec3d& offset) noexcept {
  return Point3d{point[0] + offset[0], point[1] + offset[1], point[2] + offset[2]};
}

inline NurbsCurve curved_section_lift_curve(const NurbsCurve& curve, const Vec3d& offset) {
  std::vector<Point3d> controls;
  controls.reserve(curve.control_count());
  for (const Point3d& control : curve.control_points()) {
    controls.push_back(curved_section_translate(control, offset));
  }
  return NurbsCurve(curve.degree(), curve.knots(), std::move(controls), curve.weights());
}

// One wall patch between two structurally matching curve rows: u follows the
// curve, v runs from `bottom` to `top` with a degree-1 knot vector. Control and
// weight rows are interleaved so the control index (i * nv() + j) holds the
// bottom control at j = 0 and the top control at j = 1.
inline NurbsSurface curved_section_wall_patch_between(const NurbsCurve& bottom,
                                                      const NurbsCurve& top) {
  const std::vector<Point3d> bottom_controls = bottom.control_points();
  const std::vector<Point3d> top_controls = top.control_points();
  const std::vector<double> bottom_weights = bottom.weights();
  const std::vector<double> top_weights = top.weights();
  const std::size_t count = std::min({bottom_controls.size(), top_controls.size(),
                                      bottom_weights.size(), top_weights.size()});
  std::vector<Point3d> controls;
  std::vector<double> weights;
  controls.reserve(count * 2);
  weights.reserve(count * 2);
  for (std::size_t i = 0; i < count; ++i) {
    controls.push_back(bottom_controls[i]);
    controls.push_back(top_controls[i]);
    weights.push_back(bottom_weights[i]);
    weights.push_back(top_weights[i]);
  }
  return NurbsSurface(bottom.degree(), 1, bottom.knots(), {0.0, 0.0, 1.0, 1.0},
                      std::move(controls), std::move(weights));
}

// One wall patch of a section segment: u follows the segment's curve, v runs
// from height `z0` to height `z1` above the plane along its normal. `z0` and
// `z1` are signed heights, so the rows sit on the section plane when zero.
inline NurbsSurface curved_section_wall_patch(const ProfileSegment& segment, const Plane3& plane,
                                              double z0, double z1) {
  const Result<PlaneFrame> frame = make_plane_frame(plane);
  if (!frame.has_value()) {
    return NurbsSurface(1, 1, {0.0, 0.0, 1.0, 1.0}, {0.0, 0.0, 1.0, 1.0}, {}, {});
  }
  const Point3d start = plane_frame_to_3d(frame.value(), segment.start);
  const Point3d end = plane_frame_to_3d(frame.value(), segment.end);
  const NurbsCurve curve = curved_section_segment_curve(segment, frame.value(), start, end);
  const NurbsCurve bottom = curved_section_lift_curve(curve, frame.value().normal * z0);
  const NurbsCurve top = curved_section_lift_curve(curve, frame.value().normal * z1);
  return curved_section_wall_patch_between(bottom, top);
}

// One side wall: the four boundary curves of a unit uv square, with the bottom
// and top rows carried as exact curve payloads. `du` follows the section curve
// and `dv` the plane normal, so the surface normal is outward for a
// counter-clockwise section.
inline CurvedAssembledFace curved_section_wall_face(const NurbsCurve& bottom,
                                                    const NurbsCurve& top,
                                                    const NurbsSurface& surface) {
  CurvedAssembledFace face;
  face.surface = surface;
  face.loops = {std::vector<Point3d>{bottom.eval(0.0), bottom.eval(1.0), top.eval(1.0),
                                     top.eval(0.0)}};
  face.loops_uv = {std::vector<Point2d>{Point2d{0.0, 0.0}, Point2d{1.0, 0.0}, Point2d{1.0, 1.0},
                                        Point2d{0.0, 1.0}}};
  face.curve_spans = {std::vector<std::optional<NurbsCurve>>{bottom, std::nullopt, top,
                                                             std::nullopt}};
  return face;
}

// Two section curves can be ruled together exactly when their degree, knot
// vector and weights agree; the control points may differ (that is the loft).
inline bool curved_section_same_structure(const NurbsCurve& lhs, const NurbsCurve& rhs,
                                          double tolerance) noexcept {
  if (!lhs.is_valid() || !rhs.is_valid()) return false;
  if (lhs.degree() != rhs.degree()) return false;
  const std::vector<double> lhs_knots = lhs.knots();
  const std::vector<double> rhs_knots = rhs.knots();
  const std::vector<double> lhs_weights = lhs.weights();
  const std::vector<double> rhs_weights = rhs.weights();
  if (lhs_knots.size() != rhs_knots.size()) return false;
  if (lhs_weights.size() != rhs_weights.size()) return false;
  const double slack = tolerance > 0.0 ? tolerance : 1e-12;
  for (std::size_t i = 0; i < lhs_knots.size(); ++i) {
    if (!(std::fabs(lhs_knots[i] - rhs_knots[i]) <= slack)) return false;
  }
  for (std::size_t i = 0; i < lhs_weights.size(); ++i) {
    if (!(std::fabs(lhs_weights[i] - rhs_weights[i]) <= slack)) return false;
  }
  return true;
}

}  // namespace detail

// Extrudes a closed curved section along its plane normal. The section is
// normalised to counter-clockwise winding first; the base cap stores the
// opposite plane (its outward normal), walks the section backwards and is never
// marked reversed, the top cap runs the lifted curves in their natural direction
// on the section plane.
inline Result<Brep> extrude_curved_profile(const Plane3& plane, const CurvedProfile2d& profile,
                                           double height, double tolerance) {
  if (!(tolerance > 0.0) || !std::isfinite(tolerance)) {
    return Error{Errc::tolerance_violation,
                 "extrude_curved_profile: tolerance must be finite and positive"};
  }
  if (!(height > 0.0) || !std::isfinite(height)) {
    return Error{Errc::tolerance_violation,
                 "extrude_curved_profile: height must be finite and positive"};
  }
  for (int i = 0; i < 3; ++i) {
    if (!std::isfinite(plane.normal[i])) {
      return Error{Errc::non_finite, "extrude_curved_profile: plane normal is not finite"};
    }
  }
  const Result<PlaneFrame> frame = make_plane_frame(plane);
  if (!frame.has_value()) return frame.error();
  const Result<detail::curved_section_shape> shape = detail::curved_section_build(
      frame.value(), profile,
      "extrude_curved_profile: a single closed NURBS curve section is not supported");
  if (!shape.has_value()) return shape.error();

  const detail::curved_section_shape& section = shape.value();
  const Vec3d offset = frame.value().normal * height;
  std::vector<Point3d> top_points;
  top_points.reserve(section.points3.size());
  for (const Point3d& point : section.points3) {
    top_points.push_back(detail::curved_section_translate(point, offset));
  }
  std::vector<NurbsCurve> top_curves;
  top_curves.reserve(section.curves.size());
  for (const NurbsCurve& curve : section.curves) {
    top_curves.push_back(detail::curved_section_lift_curve(curve, offset));
  }

  const Plane3 base_plane = plane_frame_plane(frame.value());
  const Plane3 top_plane{frame.value().normal, base_plane.offset + height};
  const Plane3 back_plane = detail::curved_section_opposite_plane(base_plane);
  const Result<PlaneFrame> back_frame = make_plane_frame(back_plane);
  if (!back_frame.has_value()) return back_frame.error();
  std::vector<CurvedAssembledFace> faces;
  faces.reserve(2 + section.curves.size());
  faces.push_back(detail::curved_section_cap_face(
      section.points3, detail::curved_section_cap_uv(back_frame.value(), section.points3),
      section.curves, back_plane, true));
  faces.push_back(detail::curved_section_cap_face(top_points, section.points, top_curves, top_plane,
                                                  false));
  for (std::size_t i = 0; i < section.curves.size(); ++i) {
    faces.push_back(detail::curved_section_wall_face(
        section.curves[i], top_curves[i],
        detail::curved_section_wall_patch_between(section.curves[i], top_curves[i])));
  }
  Result<Brep> solid = assemble_curved_solid(faces, tolerance);
  if (!solid.has_value()) {
    return Error{Errc::invalid_topology, "extrude_curved_profile: solid could not be assembled"};
  }
  return solid;
}

// Rules the start section to the end section. The two section planes must be
// parallel and co-directed; the section closer to the start frame's origin along
// its normal becomes the lower row. Corresponding segments must agree on degree,
// knots and weights so the ruled wall is a tensor product.
inline Result<Brep> loft_curved_sections(const Plane3& start_plane,
                                         const CurvedProfile2d& start_profile,
                                         const Plane3& end_plane,
                                         const CurvedProfile2d& end_profile, double tolerance) {
  if (!(tolerance > 0.0) || !std::isfinite(tolerance)) {
    return Error{Errc::tolerance_violation,
                 "loft_curved_sections: tolerance must be finite and positive"};
  }
  const Result<PlaneFrame> start_frame = make_plane_frame(start_plane);
  if (!start_frame.has_value()) return start_frame.error();
  const Result<PlaneFrame> end_frame = make_plane_frame(end_plane);
  if (!end_frame.has_value()) return end_frame.error();
  if (!(dot(start_frame.value().normal, end_frame.value().normal) >= 1.0 - 1e-12)) {
    return Error{Errc::unsupported,
                 "loft_curved_sections: section planes must be parallel and co-directed"};
  }
  const PlaneFrame* lower_frame = &start_frame.value();
  const PlaneFrame* upper_frame = &end_frame.value();
  const CurvedProfile2d* lower_profile = &start_profile;
  const CurvedProfile2d* upper_profile = &end_profile;
  double gap = dot(upper_frame->origin - lower_frame->origin, lower_frame->normal);
  if (gap < 0.0) {
    std::swap(lower_frame, upper_frame);
    std::swap(lower_profile, upper_profile);
    gap = -gap;
  }
  if (!(gap > tolerance)) {
    return Error{Errc::degenerate, "loft_curved_sections: section planes must be distinct"};
  }
  const Result<detail::curved_section_shape> lower = detail::curved_section_build(
      *lower_frame, *lower_profile,
      "loft_curved_sections: a single closed NURBS curve section is not supported");
  if (!lower.has_value()) return lower.error();
  const Result<detail::curved_section_shape> upper = detail::curved_section_build(
      *upper_frame, *upper_profile,
      "loft_curved_sections: a single closed NURBS curve section is not supported");
  if (!upper.has_value()) return upper.error();
  if (lower.value().curves.size() != upper.value().curves.size()) {
    return Error{Errc::unsupported, "loft_curved_sections: section structures must match"};
  }
  for (std::size_t i = 0; i < lower.value().curves.size(); ++i) {
    if (!detail::curved_section_same_structure(lower.value().curves[i], upper.value().curves[i],
                                               tolerance)) {
      return Error{Errc::unsupported, "loft_curved_sections: section structures must match"};
    }
  }

  const Plane3 lower_plane = plane_frame_plane(*lower_frame);
  const Plane3 upper_plane = plane_frame_plane(*upper_frame);
  const Plane3 back_plane = detail::curved_section_opposite_plane(lower_plane);
  const Result<PlaneFrame> back_frame = make_plane_frame(back_plane);
  if (!back_frame.has_value()) return back_frame.error();
  std::vector<CurvedAssembledFace> faces;
  faces.reserve(2 + lower.value().curves.size());
  faces.push_back(detail::curved_section_cap_face(
      lower.value().points3, detail::curved_section_cap_uv(back_frame.value(), lower.value().points3),
      lower.value().curves, back_plane, true));
  faces.push_back(detail::curved_section_cap_face(upper.value().points3, upper.value().points,
                                                  upper.value().curves, upper_plane, false));
  for (std::size_t i = 0; i < lower.value().curves.size(); ++i) {
    faces.push_back(detail::curved_section_wall_face(
        lower.value().curves[i], upper.value().curves[i],
        detail::curved_section_wall_patch_between(lower.value().curves[i],
                                                  upper.value().curves[i])));
  }
  Result<Brep> solid = assemble_curved_solid(faces, tolerance);
  if (!solid.has_value()) {
    return Error{Errc::invalid_topology, "loft_curved_sections: solid could not be assembled"};
  }
  return solid;
}

}  // namespace v1
}  // namespace geom
