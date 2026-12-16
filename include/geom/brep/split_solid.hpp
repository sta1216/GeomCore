#pragma once

// M3b-2 Task 6: split a solid by a plane into two trimmed halves.
//
// The driver trims every face against the cut plane with the curved
// surface-surface intersector, heals the circular cut chains into exact
// `CircleCurve3` arc spans, stitches the cut polylines into planar cap loops and
// assembles one closed shell per side. Both sides are reported in a
// `SplitSolidResult`: `below` is the negative side of the plane normal and
// `above` the positive side.
//
// The exact circles used for healing are the intersections of the cut plane with
// the analytic surfaces of the solid: a cylinder whose axis is parallel to the
// plane normal and a sphere that meets the plane in a real circle. Both the
// trimmed lateral fragments and the two cap faces are healed against the same
// circle objects, so their shared cut edges are bit-identical arcs.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <optional>
#include <span>
#include <utility>
#include <vector>

#include <geom/brep/assemble_curved.hpp>
#include <geom/brep/detail/arc_heal.hpp>
#include <geom/brep/detail/ssi_patch.hpp>
#include <geom/brep/detail/ssi_surface.hpp>
#include <geom/brep/face_uv.hpp>
#include <geom/brep/plane_frame.hpp>
#include <geom/brep/ssi.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/trim_face.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/cgeom/triangulate2.hpp>
#include <geom/core/error.hpp>
#include <geom/core/result.hpp>
#include <geom/curves/analytic_curve.hpp>
#include <geom/curves/nurbs_curve_segment.hpp>
#include <geom/curves/nurbs_distance.hpp>
#include <geom/surfaces/analytic.hpp>
#include <geom/surfaces/plane.hpp>

namespace geom {
inline namespace v1 {

struct SplitSolidResult {
  Brep below;  // negative side of the plane normal
  Brep above;  // positive side of the plane normal
};

namespace detail {

inline constexpr double kSplitSolidPi = 3.141592653589793238462643383279502884;
inline constexpr double kSplitSolidTwoPi = 2.0 * kSplitSolidPi;

// Largest angular step accepted between two consecutive vertices of a healed
// chain (28.6 degrees). Cut circles are sampled at 1.4 to 3.2 degrees, so a
// segment spanning more than this between two on-circle vertices is a straight
// chord of the face boundary (for example where a clipped planar fragment meets
// a side face), not a sample of the circle.
inline constexpr double kSplitSolidArcStep = 0.5;

inline Vec3d split_solid_unit(const Vec3d& v) noexcept {
  const double length = norm2(v);
  if (!(length > 0.0) || !std::isfinite(length)) return Vec3d{0.0, 0.0, 0.0};
  return v * (1.0 / length);
}

inline double split_solid_wrapped_delta(double delta) noexcept {
  delta = std::fmod(delta, kSplitSolidTwoPi);
  if (delta <= -kSplitSolidPi) delta += kSplitSolidTwoPi;
  if (delta > kSplitSolidPi) delta -= kSplitSolidTwoPi;
  return delta;
}

inline Vec3d split_solid_circle_normal(const CircleCurve3& circle) noexcept {
  return cross(circle.x_axis, circle.y_axis);
}

inline double split_solid_circle_angle(const CircleCurve3& circle,
                                       const Point3d& point) noexcept {
  const Vec3d offset = point - circle.center;
  return std::atan2(dot(offset, circle.y_axis), dot(offset, circle.x_axis));
}

inline bool split_solid_near(const Point3d& a, const Point3d& b, double tolerance) noexcept {
  return norm2(a - b) <= tolerance;
}

inline Vec3d split_solid_as_vec(const Point3d& point) noexcept {
  return Vec3d{point[0], point[1], point[2]};
}

inline bool split_solid_same2(const Point2d& a, const Point2d& b, double tolerance) noexcept {
  return std::abs(a[0] - b[0]) <= tolerance && std::abs(a[1] - b[1]) <= tolerance;
}

inline bool split_solid_on_circle(const CircleCurve3& circle, const Point3d& point,
                                  double tolerance) noexcept {
  const double slack = std::max(10.0 * tolerance, 1e-9 * circle.radius);
  const Vec3d normal = split_solid_circle_normal(circle);
  const Vec3d offset = point - circle.center;
  const double axial = dot(offset, normal);
  if (std::abs(axial) > slack) return false;
  const Vec3d in_plane = offset - normal * axial;
  return std::abs(norm2(in_plane) - circle.radius) <= slack;
}

// Signed area of a closed uv ring: positive when the ring is counter-clockwise.
inline double split_solid_ring_area(const std::vector<Point2d>& ring) noexcept {
  double twice_area = 0.0;
  const std::size_t count = ring.size();
  for (std::size_t i = 0; i < count; ++i) {
    const Point2d& a = ring[i];
    const Point2d& b = ring[(i + 1) % count];
    twice_area += a[0] * b[1] - b[0] * a[1];
  }
  return 0.5 * twice_area;
}

// Even-odd ray cast; the point is assumed not to lie exactly on the ring.
inline bool split_solid_point_in_ring(const std::vector<Point2d>& ring,
                                      const Point2d& point) noexcept {
  bool inside = false;
  const std::size_t count = ring.size();
  for (std::size_t i = 0, j = count - 1; i < count; j = i++) {
    const Point2d& a = ring[i];
    const Point2d& b = ring[j];
    if (((a[1] > point[1]) != (b[1] > point[1])) &&
        (point[0] < (b[0] - a[0]) * (point[1] - a[1]) / (b[1] - a[1]) + a[0])) {
      inside = !inside;
    }
  }
  return inside;
}

// Reverses a loop: point order, and the per-segment spans so span i still
// describes the segment from point i to point (i + 1) % size.
inline std::vector<std::optional<CurvedArcSpan>> split_solid_reversed_spans(
    const std::vector<std::optional<CurvedArcSpan>>& spans) {
  const std::size_t count = spans.size();
  std::vector<std::optional<CurvedArcSpan>> out(count);
  for (std::size_t i = 0; i < count; ++i) {
    out[i] = spans[(2 * count + count - 2 - i) % count];
  }
  return out;
}

inline void split_solid_reverse_loop(std::vector<Point3d>& points, std::vector<Point2d>& uv,
                                     std::vector<std::optional<CurvedArcSpan>>& spans) {
  const std::size_t count = points.size();
  std::reverse(points.begin(), points.end());
  if (uv.size() == count) std::reverse(uv.begin(), uv.end());
  if (spans.size() == count) spans = split_solid_reversed_spans(spans);
}

// Reverses a closed loop while keeping its first point first: [p0, p_{n-1}, ...,
// p1]. Cap loops must keep their start vertex because a full-circle cut rim is
// keyed by its single welded vertex: if the cap chain and the matching trimmed
// fragment started at different welded vertices the assembler would see the arc
// edge used only once. New segment i runs p_{n-i} -> p_{n-1-i}, which is old
// segment (n - 1 - i) mod n.
inline void split_solid_reverse_loop_keep_start(
    std::vector<Point3d>& points, std::vector<Point2d>& uv,
    std::vector<std::optional<CurvedArcSpan>>& spans) {
  const std::size_t count = points.size();
  if (count < 2) return;
  std::vector<Point3d> rotated_points;
  rotated_points.reserve(count);
  rotated_points.push_back(points.front());
  for (std::size_t i = count; i-- > 1;) rotated_points.push_back(points[i]);
  points = std::move(rotated_points);
  if (uv.size() == count) {
    std::vector<Point2d> rotated_uv;
    rotated_uv.reserve(count);
    rotated_uv.push_back(uv.front());
    for (std::size_t i = count; i-- > 1;) rotated_uv.push_back(uv[i]);
    uv = std::move(rotated_uv);
  }
  if (spans.size() == count) {
    std::vector<std::optional<CurvedArcSpan>> rotated_spans(count);
    const std::size_t n = count;
    for (std::size_t i = 0; i < count; ++i) rotated_spans[i] = spans[(n - 1 - i) % n];
    spans = std::move(rotated_spans);
  }
}

// A single loop in surface parameter space plus its healed arc spans.
struct SplitSolidLoop {
  std::vector<Point3d> points;
  std::vector<Point2d> uv;
  std::vector<std::optional<CurvedArcSpan>> spans;
};

// Engages spans on every on-circle run of one loop.
//
// Runs shorter than half a turn are left unengaged for
// `collapse_circular_chains`, which merges them into a single exact span. Runs
// of half a turn or more are engaged segment by segment, because
// `assemble_curved_solid` recovers a span's traversal direction from the point
// order with a wrapped delta in (-pi, pi]: a span wider than pi can never match
// that test, and two spans that split a full turn cannot both be shorter than
// half a turn. Per-segment spans are exactly the representation the assembler
// receives from `face_loops_uv` for the full-circle rims of `make_cylinder`.
inline Result<void> split_solid_heal_loop(SplitSolidLoop& loop, const CircleCurve3& circle,
                                          double tolerance) {
  const std::size_t count = loop.points.size();
  if (count < 3) return Result<void>{};
  if (loop.uv.size() != count) return Result<void>{};
  if (!circle.is_valid()) return Result<void>{};
  if (loop.spans.size() != count) loop.spans.assign(count, std::nullopt);
  const double angle_tolerance =
      std::min(kSplitSolidPi, std::max(1e-12, 2.0 * tolerance / circle.radius));

  std::vector<char> on(count, 0);
  for (std::size_t i = 0; i < count; ++i) {
    on[i] = split_solid_on_circle(circle, loop.points[i], tolerance) ? 1 : 0;
  }

  std::vector<char> usable(count, 0);
  std::size_t usable_count = 0;
  bool all_arc_edges = true;
  for (std::size_t i = 0; i < count; ++i) {
    const std::size_t next = (i + 1) % count;
    const bool on_edge = on[i] != 0 && on[next] != 0;
    const double step =
        on_edge ? split_solid_wrapped_delta(split_solid_circle_angle(circle, loop.points[next]) -
                                            split_solid_circle_angle(circle, loop.points[i]))
                : 0.0;
    if (!on_edge || !(std::abs(step) <= kSplitSolidArcStep)) all_arc_edges = false;
    if (loop.spans[i].has_value() || !on_edge) continue;
    if (!(std::abs(step) <= kSplitSolidArcStep)) continue;
    usable[i] = 1;
    ++usable_count;
  }

  auto heal_run = [&](std::size_t run_start, std::size_t length) {
    double sweep = 0.0;
    for (std::size_t k = 0; k < length; ++k) {
      const std::size_t a = (run_start + k) % count;
      const std::size_t b = (a + 1) % count;
      sweep += split_solid_wrapped_delta(split_solid_circle_angle(circle, loop.points[b]) -
                                         split_solid_circle_angle(circle, loop.points[a]));
    }
    if (std::abs(sweep) < kSplitSolidPi - angle_tolerance) return;
    for (std::size_t k = 0; k < length; ++k) {
      const std::size_t a = (run_start + k) % count;
      const std::size_t b = (a + 1) % count;
      const double t0 = split_solid_circle_angle(circle, loop.points[a]);
      const double delta = split_solid_wrapped_delta(
          split_solid_circle_angle(circle, loop.points[b]) - t0);
      // A half turn cannot record a direction; leave that segment alone.
      if (!(std::abs(delta) < kSplitSolidPi)) continue;
      const double t1 = t0 + delta;
      loop.spans[a] = CurvedArcSpan{circle, std::min(t0, t1), std::max(t0, t1)};
    }
  };

  if (usable_count > 0) {
    std::size_t start = count;
    for (std::size_t i = 0; i < count; ++i) {
      if (usable[i] && !usable[(i + count - 1) % count]) {
        start = i;
        break;
      }
    }
    if (start == count) {
      heal_run(0, count);
    } else {
      std::size_t index = start;
      std::size_t walked = 0;
      while (walked < count) {
        while (walked < count && !usable[index]) {
          index = (index + 1) % count;
          ++walked;
        }
        if (walked >= count) break;
        const std::size_t run_start = index;
        std::size_t length = 0;
        while (walked < count && usable[index]) {
          index = (index + 1) % count;
          ++length;
          ++walked;
        }
        if (length >= 2) heal_run(run_start, length);
      }
    }
  }

  bool unengaged_on = false;
  for (std::size_t i = 0; i < count; ++i) {
    if (loop.spans[i].has_value() || !on[i] || !on[(i + 1) % count]) continue;
    unengaged_on = true;
    break;
  }
  // A loop whose every segment samples the circle has already been handled
  // above: handing it to `collapse_circular_chains` would rewrite it into two
  // half-turn spans and drop any span the pre-pass just engaged. A loop that
  // also contains straight chords still needs the collapse pass for its
  // remaining short arc runs.
  if (unengaged_on && !all_arc_edges) {
    CurvedFragment fragment;
    fragment.loops.push_back(loop.points);
    fragment.loops_uv.push_back(loop.uv);
    fragment.arc_spans.push_back(loop.spans);
    fragment.reversed = false;
    const Result<bool> healed = collapse_circular_chains(fragment, circle, tolerance);
    if (!healed.has_value()) return healed.error();
    if (healed.value() && fragment.loops.size() == 1 && fragment.loops_uv.size() == 1 &&
        fragment.arc_spans.size() == 1) {
      const std::size_t healed_count = fragment.loops[0].size();
      if (fragment.loops_uv[0].size() == healed_count &&
          fragment.arc_spans[0].size() == healed_count) {
        loop.points = std::move(fragment.loops[0]);
        loop.uv = std::move(fragment.loops_uv[0]);
        loop.spans = std::move(fragment.arc_spans[0]);
      }
    }
  }

  for (std::optional<CurvedArcSpan>& span : loop.spans) {
    if (span.has_value() && span->t1 < span->t0) std::swap(span->t0, span->t1);
  }
  return Result<void>{};
}

inline Result<void> split_solid_heal_fragment(CurvedFragment& fragment,
                                              const std::vector<CircleCurve3>& circles,
                                              double tolerance) {
  if (circles.empty()) return Result<void>{};
  if (fragment.loops_uv.size() != fragment.loops.size()) return Result<void>{};
  if (fragment.arc_spans.size() != fragment.loops.size()) {
    fragment.arc_spans.resize(fragment.loops.size());
  }
  for (std::size_t l = 0; l < fragment.loops.size(); ++l) {
    // A loop segment already engaged as an exact NURBS curve is not a chord of
    // a circle run the healing pass should rewrite: mix the two and the
    // assembler would see one edge with two payload kinds.
    if (l < fragment.curve_spans.size()) {
      const bool engaged = std::any_of(fragment.curve_spans[l].begin(),
                                       fragment.curve_spans[l].end(),
                                       [](const std::optional<NurbsCurve>& span) {
                                         return span.has_value();
                                       });
      if (engaged) continue;
    }
    SplitSolidLoop loop;
    loop.points = fragment.loops[l];
    loop.uv = fragment.loops_uv[l];
    const std::size_t count = loop.points.size();
    if (loop.uv.size() != count) continue;
    if (fragment.arc_spans[l].size() == count) {
      loop.spans = fragment.arc_spans[l];
    } else {
      loop.spans.assign(count, std::nullopt);
    }
    for (const CircleCurve3& circle : circles) {
      const Result<void> healed = split_solid_heal_loop(loop, circle, tolerance);
      if (!healed.has_value()) return healed.error();
    }
    fragment.loops[l] = std::move(loop.points);
    fragment.loops_uv[l] = std::move(loop.uv);
    fragment.arc_spans[l] = std::move(loop.spans);
  }
  return Result<void>{};
}

// Distance from `point` to a NURBS curve. The cut curves the boolean driver
// builds are degree 1 with one control point per chain sample, so their control
// polygon is the curve and the nearest segment gives the distance exactly. A
// degree-2 or higher curve (a section edge the fragment keeps) is projected
// numerically: sample the domain, then refine around the best sample.
inline double split_solid_curve_distance(
    const NurbsCurve& curve, const Point3d& point,
    double limit = std::numeric_limits<double>::infinity()) {
  const std::vector<Point3d>& controls = curve.control_points();
  if (!curve.is_valid() || controls.empty()) return std::numeric_limits<double>::infinity();
  if (curve.degree() == 1) {
    if (controls.size() == 1) return norm2(point - controls.front());
    double best = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i + 1 < controls.size(); ++i) {
      const Vec3d edge = controls[i + 1] - controls[i];
      const double length2 = dot(edge, edge);
      double parameter = 0.0;
      if (length2 > 0.0) {
        parameter = dot(point - controls[i], edge) / length2;
        parameter = std::max(0.0, std::min(1.0, parameter));
      }
      const Point3d nearest = controls[i] + edge * parameter;
      best = std::min(best, norm2(point - nearest));
    }
    return best;
  }
  const std::pair<double, double> domain = curve.domain();
  constexpr std::size_t kCoarseSamples = 128;
  double best_distance = std::numeric_limits<double>::infinity();
  double best_parameter = domain.first;
  for (std::size_t i = 0; i <= kCoarseSamples; ++i) {
    const double parameter = domain.first +
                             (domain.second - domain.first) *
                                 (static_cast<double>(i) / static_cast<double>(kCoarseSamples));
    const double distance = norm2(point - curve.eval(parameter));
    if (std::isfinite(limit) && distance <= limit) return distance;
    if (distance < best_distance) {
      best_distance = distance;
      best_parameter = parameter;
    }
  }
  double step = (domain.second - domain.first) / static_cast<double>(kCoarseSamples);
  // The healing checks below compare this distance with a tight on-curve
  // tolerance (a fraction of the boolean tolerance), so the coarse sample grid
  // alone is not accurate enough: eight halvings still leave a few 1e-5 of
  // parameter distance, which reads as a real off-curve point once the welding
  // slack is no longer used for membership.
  for (int round = 0; round < 24; ++round) {
    step *= 0.5;
    const double left = std::max(domain.first, best_parameter - step);
    const double right = std::min(domain.second, best_parameter + step);
    const double left_distance = norm2(point - curve.eval(left));
    if (std::isfinite(limit) && left_distance <= limit) return left_distance;
    if (left_distance < best_distance) {
      best_distance = left_distance;
      best_parameter = left;
    }
    const double right_distance = norm2(point - curve.eval(right));
    if (std::isfinite(limit) && right_distance <= limit) return right_distance;
    if (right_distance < best_distance) {
      best_distance = right_distance;
      best_parameter = right;
    }
  }
  return best_distance;
}

// Fraction of the curve's domain nearest to `point`, in [0, 1]. The cut curves
// are degree-1 with unit weights, so the control polygon gives the projection
// exactly; other curves fall back to a coarse sample.
inline double split_solid_curve_fraction(const NurbsCurve& curve, const Point3d& point) {
  const std::pair<double, double> domain = curve.domain();
  if (!curve.is_valid() || !(domain.second > domain.first)) return 0.0;
  const std::vector<Point3d>& controls = curve.control_points();
  if (curve.degree() == 1 && controls.size() >= 2) {
    bool unit_weights = true;
    for (double weight : curve.weights()) {
      if (weight != 1.0) {
        unit_weights = false;
        break;
      }
    }
    if (unit_weights) {
      double best = std::numeric_limits<double>::infinity();
      double best_fraction = 0.0;
      for (std::size_t i = 0; i + 1 < controls.size(); ++i) {
        const Vec3d edge = controls[i + 1] - controls[i];
        const double length2 = dot(edge, edge);
        double parameter = 0.0;
        if (length2 > 0.0) {
          parameter = dot(point - controls[i], edge) / length2;
          parameter = std::max(0.0, std::min(1.0, parameter));
        }
        const Point3d nearest = controls[i] + edge * parameter;
        const double distance = norm2(point - nearest);
        if (distance < best) {
          best = distance;
          best_fraction = (static_cast<double>(i) + parameter) /
                          static_cast<double>(controls.size() - 1u);
        }
      }
      return best_fraction;
    }
  }
  constexpr std::size_t kSamples = 256;
  double best_distance = std::numeric_limits<double>::infinity();
  double best_fraction = 0.0;
  for (std::size_t i = 0; i <= kSamples; ++i) {
    const double fraction = static_cast<double>(i) / static_cast<double>(kSamples);
    const double parameter = domain.first + (domain.second - domain.first) * fraction;
    const double distance = norm2(point - curve.eval(parameter));
    if (distance < best_distance) {
      best_distance = distance;
      best_fraction = fraction;
    }
  }
  return best_fraction;
}

inline double split_solid_wrapped_fraction_delta(double delta) {
  while (delta > 0.5) delta -= 1.0;
  while (delta <= -0.5) delta += 1.0;
  return delta;
}

// A closed cut curve (the intersection of a NURBS face with a periodic face,
// lifted to 3D) has coincident endpoints, so the open-run heuristic above cannot
// tell which way the ring walks it. A ring that lies wholly on the closed curve
// keeps all its points (classification still needs a real polygon) and engages
// the closed curve on EVERY segment; the assembler folds an all-engaged same
// closed curve loop into one coedge with a single welded seam vertex. A ring
// that only visits the curve on one run (the periodic face, where the loop is
// cut open at its seam) collapses that run into two seam endpoints carrying the
// whole closed curve, exactly like an open run. The ring's own direction decides
// whether the stored payload is `source` or `source.reversed()`.
inline void split_solid_heal_closed_curve(CurvedFragment& fragment, const NurbsCurve& source,
                                          double tolerance) {
  const std::pair<double, double> domain = source.domain();
  const Point3d first = source.eval(domain.first);
  const Point3d last = source.eval(domain.second);
  const double slack = std::max(8.0 * tolerance, 1e-12);
  for (std::size_t l = 0; l < fragment.loops.size(); ++l) {
    std::vector<Point3d>& points = fragment.loops[l];
    std::vector<Point2d>& uv = fragment.loops_uv[l];
    const std::size_t count = points.size();
    if (count < 3 || uv.size() != count) continue;
    std::vector<std::optional<NurbsCurve>> spans = fragment.curve_spans[l];
    const bool had_spans = spans.size() == count;
    if (!had_spans) spans.assign(count, std::nullopt);
    std::vector<std::optional<CurvedArcSpan>> arcs;
    const bool had_arcs = fragment.arc_spans.size() > l &&
                          fragment.arc_spans[l].size() == count;
    if (had_arcs) arcs = fragment.arc_spans[l];
    std::vector<char> on(count, 0);
    std::vector<double> fraction(count, 0.0);
    bool all_on = true;
    bool any_on = false;
    for (std::size_t i = 0; i < count; ++i) {
      if (split_solid_curve_distance(source, points[i]) <= slack) {
        on[i] = 1;
        any_on = true;
        fraction[i] = split_solid_curve_fraction(source, points[i]);
      } else {
        all_on = false;
      }
    }
    if (!any_on) continue;
    if (all_on) {
      bool free = true;
      for (std::size_t i = 0; i < count; ++i) {
        if ((had_spans && spans[i].has_value()) ||
            (had_arcs && arcs[i].has_value())) {
          free = false;
          break;
        }
      }
      if (!free) {
        if (!had_spans && fragment.curve_spans[l].size() != count) {
          fragment.curve_spans[l] = spans;
        }
        continue;
      }
      double winding = 0.0;
      for (std::size_t i = 0; i < count; ++i) {
        const std::size_t next = (i + 1) % count;
        winding += split_solid_wrapped_fraction_delta(fraction[next] - fraction[i]);
      }
      if (std::abs(std::abs(winding) - 1.0) > 0.25) {
        if (!had_spans && fragment.curve_spans[l].size() != count) {
          fragment.curve_spans[l] = spans;
        }
        continue;
      }
      const NurbsCurve oriented = winding > 0.0 ? source : source.reversed();
      for (std::size_t i = 0; i < count; ++i) spans[i] = oriented;
      fragment.curve_spans[l] = spans;
      if (!fragment.arc_spans.empty()) {
        if (fragment.arc_spans.size() <= l) fragment.arc_spans.resize(fragment.loops.size());
        if (fragment.arc_spans[l].size() != points.size()) {
          fragment.arc_spans[l].assign(points.size(), std::nullopt);
        }
      }
      continue;
    }
    // Partial visit: find a contiguous run of on-curve ring points.
    bool healed = false;
    for (std::size_t s = 0; s < count && !healed; ++s) {
      if (!on[s] || on[(s + count - 1) % count]) continue;
      std::vector<std::size_t> run;
      std::size_t index = s;
      while (on[index] && run.size() < count) {
        run.push_back(index);
        index = (index + 1) % count;
      }
      const std::size_t r = run.size();
      if (r < 2) continue;
      bool free = true;
      for (std::size_t k = 0; k + 1 < r; ++k) {
        const std::size_t a = run[k];
        if ((had_spans && spans[a].has_value()) ||
            (had_arcs && arcs[a].has_value())) {
          free = false;
          break;
        }
      }
      if (!free) continue;
      if (norm2(points[run.front()] - first) > slack ||
          norm2(points[run.back()] - last) > slack) {
        continue;
      }
      double winding = 0.0;
      for (std::size_t k = 0; k + 1 < r; ++k) {
        winding += split_solid_wrapped_fraction_delta(fraction[run[k + 1]] -
                                                      fraction[run[k]]);
      }
      if (std::abs(std::abs(winding) - 1.0) > 0.25) continue;
      const NurbsCurve oriented = winding > 0.0 ? source : source.reversed();
      const auto rot = [s, count](std::size_t k) { return (s + k) % count; };
      const std::size_t new_count = count - r + 2;
      std::vector<Point3d> kept_points(new_count);
      std::vector<Point2d> kept_uv(new_count);
      std::vector<std::optional<NurbsCurve>> kept_spans(new_count);
      std::vector<std::optional<CurvedArcSpan>> kept_arcs;
      if (had_arcs) kept_arcs.assign(new_count, std::nullopt);
      kept_points[0] = first;
      kept_uv[0] = uv[s];
      kept_spans[0] = oriented;
      kept_points[1] = last;
      kept_uv[1] = uv[rot(r - 1)];
      for (std::size_t j = 1; j < new_count; ++j) {
        const std::size_t orig = rot(r + j - 2);
        if (j >= 2) {
          kept_points[j] = points[orig];
          kept_uv[j] = uv[orig];
        }
        if (had_spans) kept_spans[j] = spans[orig];
        if (had_arcs) kept_arcs[j] = arcs[orig];
      }
      points = std::move(kept_points);
      uv = std::move(kept_uv);
      spans = std::move(kept_spans);
      fragment.curve_spans[l] = spans;
      if (!fragment.arc_spans.empty()) {
        if (fragment.arc_spans.size() <= l) fragment.arc_spans.resize(fragment.loops.size());
        if (had_arcs) {
          fragment.arc_spans[l] = std::move(kept_arcs);
        } else if (fragment.arc_spans[l].size() != points.size()) {
          fragment.arc_spans[l].assign(points.size(), std::nullopt);
        }
      }
      healed = true;
    }
    if (!healed && fragment.curve_spans[l].size() != points.size()) {
      fragment.curve_spans[l] = spans;
    }
  }
}

// Reverses a curve-span ring in place. Reversing a loop maps segment i to old
// segment (n - 2 - i) mod n walked backwards, so the payload is the partner's
// curve traversed the other way. This mirrors `split_solid_reversed_spans`.
inline std::vector<std::optional<NurbsCurve>> split_solid_reversed_curve_spans(
    const std::vector<std::optional<NurbsCurve>>& spans) {
  const std::size_t count = spans.size();
  std::vector<std::optional<NurbsCurve>> reversed(count);
  if (count == 0) return reversed;
  for (std::size_t i = 0; i < count; ++i) {
    const std::optional<NurbsCurve>& source = spans[(2 * count - 2 - i) % count];
    if (source.has_value()) reversed[i] = source->reversed();
  }
  return reversed;
}

// Collapses every run of a fragment loop that lies on one of `curves` into two
// endpoints plus an exact curve span, exactly as `split_solid_heal_fragment`
// collapses a run on a circle. A run that does not cover the whole curve is
// still collapsed, but to the exact subcurve between its two corners: a plane
// can trim a face's dense NURBS boundary arc inside the arc, and leaving that
// run as thousands of chords would keep the two sides of the cut edge from
// agreeing on the shared boundary. The payload stored for segment `i` is the
// curve that the segment from point i to point (i+1)%size follows, reversed
// when the loop walks the run backwards, so both faces of a shared edge carry
// the same curve.
//
// `tolerance` is the welding tolerance of this cut. `input_tolerance` is the
// tolerance the operand's own B-rep records for its stored boundary: a boolean
// tolerance finer than that cannot make the existing pcurve samples more
// accurate, so the strict partial-run window is never tighter than the fidelity
// the input itself guarantees. It defaults to zero, leaving callers that do not
// carry an input B-rep metrology on the welding-derived window alone.
inline Result<void> split_solid_heal_fragment_curves(CurvedFragment& fragment,
                                                     const std::vector<NurbsCurve>& curves,
                                                     double tolerance,
                                                     double input_tolerance = 0.0) {
  if (curves.empty()) return Result<void>{};
  if (fragment.loops_uv.size() != fragment.loops.size()) return Result<void>{};
  if (fragment.curve_spans.size() != fragment.loops.size()) {
    fragment.curve_spans.resize(fragment.loops.size());
  }
  const double slack = std::max(8.0 * tolerance, 1e-12);
  // `slack` absorbs the corner displacement left by welding two trimmed
  // boundaries together. A segment's interior points are much closer to their
  // carrier (they come from a pcurve sample or a cut-chain polyline), and using
  // the welding slack to find runs would let one straight boundary swallow the
  // neighbouring arc's first chords.
  // The operand's recorded tolerance is the floor: its own sampled boundary
  // deviates from its carrier by up to that much, whatever boolean tolerance
  // the caller asked for.
  const double curve_slack =
      std::max({tolerance / 16.0, input_tolerance, 1e-12});
  for (const NurbsCurve& source : curves) {
    if (!source.is_valid()) continue;
    const std::pair<double, double> domain = source.domain();
    const Point3d first = source.eval(domain.first);
    const Point3d last = source.eval(domain.second);
    if (norm2(first - last) <= curve_slack) {
      split_solid_heal_closed_curve(fragment, source, tolerance);
      continue;
    }
    // A cheap convex-hull box rejects points far from the curve before the
    // numerical distance query, which otherwise samples the whole domain for
    // every point of a dense loop.
    std::array<double, 3> box_low{std::numeric_limits<double>::infinity(),
                                  std::numeric_limits<double>::infinity(),
                                  std::numeric_limits<double>::infinity()};
    std::array<double, 3> box_high{-std::numeric_limits<double>::infinity(),
                                   -std::numeric_limits<double>::infinity(),
                                   -std::numeric_limits<double>::infinity()};
    for (const Point3d& control : source.control_points()) {
      for (int axis = 0; axis < 3; ++axis) {
        box_low[axis] = std::min(box_low[axis], control[axis]);
        box_high[axis] = std::max(box_high[axis], control[axis]);
      }
    }
    const auto in_box = [&](const Point3d& point) {
      for (int axis = 0; axis < 3; ++axis) {
        if (point[axis] < box_low[axis] - curve_slack ||
            point[axis] > box_high[axis] + curve_slack) {
          return false;
        }
      }
      return true;
    };
    const auto on_source = [&](const Point3d& point) {
      return in_box(point) &&
             split_solid_curve_distance(source, point, curve_slack) <= curve_slack;
    };
    const auto parameter_at = [&](const Point3d& point) -> std::optional<double> {
      if (norm2(point - first) <= curve_slack) return domain.first;
      if (norm2(point - last) <= curve_slack) return domain.second;
      if (source.degree() == 1) {
        const double fraction = split_solid_curve_fraction(source, point);
        return domain.first + fraction * (domain.second - domain.first);
      }
      const Result<double> parameter =
          nurbs_curve_nearest_point(source, point, domain.first, domain.second, 1.0, 1e-12);
      if (!parameter.has_value()) return std::nullopt;
      return parameter.value();
    };
    for (std::size_t l = 0; l < fragment.loops.size(); ++l) {
      std::vector<Point3d>& points = fragment.loops[l];
      std::vector<Point2d>& uv = fragment.loops_uv[l];
      const std::size_t count = points.size();
      if (count < 4 || uv.size() != count) continue;
      std::vector<std::optional<NurbsCurve>> spans = fragment.curve_spans[l];
      if (spans.size() != count) spans.assign(count, std::nullopt);
      std::vector<std::optional<CurvedArcSpan>> arcs;
      if (l < fragment.arc_spans.size() && fragment.arc_spans[l].size() == count) {
        arcs = fragment.arc_spans[l];
      }
      bool healed = false;
      // Phase 1: collapse a run that covers the whole curve using the welding
      // slack. Cut chains sample a curved intersection coarsely (one corner per
      // chain segment), so their chord midpoints are not near the interpolated
      // curve; the strict midpoint test below would reject them. A whole-curve
      // run is unambiguous and keeps the original corner-snapping behavior.
      for (std::size_t i = 0; i < count && !healed; ++i) {
        if (spans[i].has_value()) continue;
        if (i < arcs.size() && arcs[i].has_value()) continue;
        // The loop may walk the chain forwards or backwards; the payload is
        // the curve that the collapsed segment follows, so the run's own
        // direction decides whether the stored span is `source` or
        // `source.reversed()`.
        const bool starts_at_first = norm2(points[i] - first) <= curve_slack;
        if (!starts_at_first && norm2(points[i] - last) > curve_slack) continue;
        const std::size_t next_forward = (i + 1) % count;
        const std::size_t next_backward = (i + count - 1) % count;
        int direction = 0;
        if (!spans[next_forward].has_value() &&
            split_solid_curve_distance(source, points[next_forward]) <= curve_slack) {
          direction = 1;
        } else if (!spans[next_backward].has_value() &&
                   split_solid_curve_distance(source, points[next_backward]) <= curve_slack) {
          direction = -1;
        }
        if (direction == 0) continue;
        const auto advance = [count, direction](std::size_t index) {
          return direction > 0 ? (index + 1) % count : (index + count - 1) % count;
        };
        std::size_t j = i;
        std::size_t steps = 0;
        const Point3d expected_end = starts_at_first ? last : first;
        while (steps + 2 < count) {
          if (norm2(points[j] - expected_end) <= curve_slack) break;
          const std::size_t next = advance(j);
          if (spans[next].has_value() || (next < arcs.size() && arcs[next].has_value())) {
            // The run may end on a point that already belongs to the next
            // curve's span (the shared corner); accept it when it is the
            // expected end.
            if (norm2(points[next] - expected_end) <= curve_slack) {
              j = next;
              ++steps;
            }
            break;
          }
          if (split_solid_curve_distance(source, points[next]) > curve_slack) {
            if (norm2(points[next] - expected_end) <= curve_slack) {
              j = next;
              ++steps;
            }
            break;
          }
          j = next;
          ++steps;
        }
        if (steps == 0) continue;
        if (norm2(points[j] - expected_end) > curve_slack) continue;
        const std::size_t keep = count - steps + 1;
        std::vector<Point3d> kept_points(keep);
        std::vector<Point2d> kept_uv(keep);
        std::vector<std::optional<NurbsCurve>> kept_spans(keep);
        std::vector<std::optional<CurvedArcSpan>> kept_arcs;
        if (arcs.size() == count) kept_arcs.assign(keep, std::nullopt);
        // Collapse the run in the ring's own order. A ring that walks the chain
        // backwards enters the run at its last curve end and leaves at the
        // first, so the run's ring-order start is `j` (the far end of the
        // walk), not `i`: rebuilding from `i` would reverse the ring and rotate
        // the payload onto the wrong segments.
        const std::size_t a = direction > 0 ? i : j;
        const std::size_t b = direction > 0 ? j : i;
        const bool a_is_first = norm2(points[a] - first) <= curve_slack;
        // Snap the collapsed endpoints onto the curve's own endpoints so both
        // faces of the shared edge carry bit-identical corner points.
        kept_points[0] = a_is_first ? first : last;
        kept_uv[0] = uv[a];
        kept_points[1] = a_is_first ? last : first;
        kept_uv[1] = uv[b];
        kept_spans[0] = a_is_first ? source : source.reversed();
        if (!kept_arcs.empty()) kept_arcs[0] = arcs[a];
        for (std::size_t m = 1; m < keep; ++m) {
          const std::size_t tail = (b + (m - 1)) % count;
          if (m >= 2) {
            kept_points[m] = points[tail];
            kept_uv[m] = uv[tail];
          }
          kept_spans[m] = spans[tail];
          if (!kept_arcs.empty()) kept_arcs[m] = arcs[tail];
        }
        points = std::move(kept_points);
        uv = std::move(kept_uv);
        spans = std::move(kept_spans);
        if (!kept_arcs.empty()) fragment.arc_spans[l] = std::move(kept_arcs);
        fragment.curve_spans[l] = spans;
        healed = true;
      }
      if (healed) continue;
      std::vector<char> on_curve(count, 0);
      for (std::size_t i = 0; i < count; ++i) {
        on_curve[i] = on_source(points[i]) ? 1 : 0;
      }
      // A segment belongs to the run only when its chord actually follows the
      // curve (the midpoint is on it too). This rejects a straight boundary
      // chord whose two ends merely happen to lie on the same curved edge.
      std::vector<char> segment_on_curve(count, 0);
      for (std::size_t i = 0; i < count; ++i) {
        if (spans[i].has_value()) continue;
        if (i < arcs.size() && arcs[i].has_value()) continue;
        const std::size_t next = (i + 1) % count;
        if (!on_curve[i] || !on_curve[next]) continue;
        const Point3d midpoint = points[i] + (points[next] - points[i]) * 0.5;
        if (!on_source(midpoint)) continue;
        segment_on_curve[i] = 1;
      }
      for (std::size_t start = 0; start < count && !healed; ++start) {
        if (!segment_on_curve[start]) continue;
        // Recover one maximal cyclic run starting at this segment.
        const std::size_t preceding = (start + count - 1) % count;
        if (segment_on_curve[preceding]) continue;
        std::size_t steps = 0;
        std::size_t cursor = start;
        while (steps < count && segment_on_curve[cursor]) {
          ++steps;
          cursor = (cursor + 1) % count;
        }
        if (steps >= count || steps + 2 > count) continue;
        const std::size_t a = start;
        const std::size_t b = (start + steps) % count;
        // The loop may walk the chain forwards or backwards; the payload is
        // the curve that the collapsed segment follows, so the run's own
        // direction decides the stored span's orientation.
        const bool a_first = norm2(points[a] - first) <= slack;
        const bool a_last = norm2(points[a] - last) <= slack;
        const bool b_first = norm2(points[b] - first) <= slack;
        const bool b_last = norm2(points[b] - last) <= slack;
        std::optional<NurbsCurve> payload;
        if ((a_first && b_last) || (a_last && b_first)) {
          payload = a_first ? source : source.reversed();
        } else {
          const std::optional<double> a_parameter = parameter_at(points[a]);
          const std::optional<double> b_parameter = parameter_at(points[b]);
          if (!a_parameter.has_value() || !b_parameter.has_value()) continue;
          const double low = std::min(*a_parameter, *b_parameter);
          const double high = std::max(*a_parameter, *b_parameter);
          if (!(high - low > 0.0)) continue;
          const Result<NurbsCurve> segment = nurbs_curve_segment(source, low, high);
          if (!segment.has_value()) continue;
          payload = *a_parameter <= *b_parameter ? segment.value() : segment.value().reversed();
        }
        if (!payload.has_value() || !payload->is_valid()) continue;
        const std::size_t keep = count - steps + 1;
        std::vector<Point3d> kept_points(keep);
        std::vector<Point2d> kept_uv(keep);
        std::vector<std::optional<NurbsCurve>> kept_spans(keep);
        std::vector<std::optional<CurvedArcSpan>> kept_arcs;
        if (arcs.size() == count) kept_arcs.assign(keep, std::nullopt);
        // Snap the collapsed endpoints onto the payload so both faces of the
        // shared edge carry the same corner points.
        kept_points[0] = payload->eval(payload->domain().first);
        kept_uv[0] = uv[a];
        kept_points[1] = payload->eval(payload->domain().second);
        kept_uv[1] = uv[b];
        kept_spans[0] = std::move(*payload);
        if (!kept_arcs.empty()) kept_arcs[0] = arcs[a];
        for (std::size_t m = 1; m < keep; ++m) {
          const std::size_t tail = (b + (m - 1)) % count;
          if (m >= 2) {
            kept_points[m] = points[tail];
            kept_uv[m] = uv[tail];
          }
          kept_spans[m] = spans[tail];
          if (!kept_arcs.empty()) kept_arcs[m] = arcs[tail];
        }
        points = std::move(kept_points);
        uv = std::move(kept_uv);
        spans = std::move(kept_spans);
        if (!kept_arcs.empty()) fragment.arc_spans[l] = std::move(kept_arcs);
        fragment.curve_spans[l] = spans;
        healed = true;
      }
      if (!healed && fragment.curve_spans[l].size() != points.size()) {
        fragment.curve_spans[l] = spans;
      }
    }
  }
  return Result<void>{};
}

// A loop whose every segment is an arc span on the same circle is assembled as
// a single edge: its one welded vertex becomes the edge's start key. The two
// uses of such an edge (for example a cylinder rim shared by a cap and the
// lateral face) must therefore start at the SAME 3D point. A trimmed lateral
// run always starts at the face's u = 0 column, i.e. at angle 0 of the shared
// edge circle, so every all-arc loop is rotated to begin at its smallest
// non-negative angle around the circle. Both uses read the circle from the same
// edge geometry (or from the same constructed cut circle), so the choice is
// consistent. Rotation cannot split a run because the whole loop is one run.
inline void split_solid_canonicalize_all_arc_loop(
    std::vector<Point3d>& points, std::vector<Point2d>& uv,
    std::vector<std::optional<CurvedArcSpan>>& spans, double tolerance,
    std::vector<std::optional<std::vector<Point2d>>>* pcurves = nullptr) {
  const std::size_t count = points.size();
  if (count < 3 || spans.size() != count || uv.size() != count) return;
  if (!spans.front().has_value()) return;
  const CircleCurve3 circle = spans.front()->circle;
  if (!circle.is_valid()) return;
  const Vec3d axis = split_solid_circle_normal(circle);
  const double slack = std::max(10.0 * tolerance, 1e-9 * circle.radius);
  for (const std::optional<CurvedArcSpan>& span : spans) {
    if (!span.has_value()) return;
    const Vec3d other_axis = split_solid_circle_normal(span->circle);
    if (norm2(other_axis - axis) > 1e-9 && norm2(other_axis + axis) > 1e-9) return;
    if (std::abs(span->circle.radius - circle.radius) > slack) return;
    if (norm2(span->circle.center - circle.center) > slack) return;
  }
  for (const Point3d& point : points) {
    if (!split_solid_on_circle(circle, point, tolerance)) return;
  }
  std::size_t start = 0;
  double best_angle = std::numeric_limits<double>::infinity();
  for (std::size_t i = 0; i < count; ++i) {
    double angle = split_solid_circle_angle(circle, points[i]);
    angle -= kSplitSolidTwoPi * std::floor(angle / kSplitSolidTwoPi);
    // A point sampled at t = 2*pi evaluates with a tiny negative sine, which
    // wraps to a full turn; treat that as the zero angle it represents.
    if (angle > kSplitSolidTwoPi - 1e-9) angle = 0.0;
    if (angle < best_angle - 1e-12) {
      best_angle = angle;
      start = i;
    }
  }
  if (start == 0) return;
  std::vector<Point3d> rotated_points(count);
  std::vector<Point2d> rotated_uv(count);
  std::vector<std::optional<CurvedArcSpan>> rotated_spans(count);
  const bool rotate_pcurves = pcurves != nullptr && pcurves->size() == count;
  std::vector<std::optional<std::vector<Point2d>>> rotated_pcurves(
      rotate_pcurves ? count : 0u);
  for (std::size_t i = 0; i < count; ++i) {
    const std::size_t source = (start + i) % count;
    rotated_points[i] = points[source];
    rotated_uv[i] = uv[source];
    rotated_spans[i] = spans[source];
    if (rotate_pcurves) rotated_pcurves[i] = (*pcurves)[source];
  }
  points = std::move(rotated_points);
  uv = std::move(rotated_uv);
  spans = std::move(rotated_spans);
  if (rotate_pcurves) *pcurves = std::move(rotated_pcurves);
}

inline void split_solid_canonicalize_face(CurvedAssembledFace& face, double tolerance) {
  for (std::size_t l = 0; l < face.loops.size(); ++l) {
    if (l >= face.arc_spans.size() || l >= face.loops_uv.size()) continue;
    // A rotated loop would slide an exact curve payload off its endpoints, so a
    // loop that carries one keeps its caller order.
    bool carries_curve = false;
    if (l < face.curve_spans.size()) {
      for (const std::optional<NurbsCurve>& span : face.curve_spans[l]) {
        if (span.has_value()) {
          carries_curve = true;
          break;
        }
      }
    }
    if (carries_curve) continue;
    std::vector<std::optional<std::vector<Point2d>>>* pcurves =
        l < face.pcurve_spans.size() ? &face.pcurve_spans[l] : nullptr;
    split_solid_canonicalize_all_arc_loop(face.loops[l], face.loops_uv[l], face.arc_spans[l],
                                          tolerance, pcurves);
  }
}

// The exact circle in which `surface` meets the plane n . x = offset, when that
// intersection is a circle known analytically. The circle axis is +n for every
// face so the trimmed fragments and both caps share one circle object.
inline bool split_solid_face_circle(const SurfaceGeometry& surface, const Vec3d& normal,
                                    double offset, const PlaneFrame& frame,
                                    CircleCurve3& circle) noexcept {
  if (const auto* cylinder = std::get_if<Cylinder3>(&surface)) {
    const double alignment = dot(normal, cylinder->axis);
    if (!(std::abs(alignment) >= 1.0 - 1e-12)) return false;
    if (!(cylinder->radius > 0.0)) return false;
    const double t = (offset - dot(normal, split_solid_as_vec(cylinder->origin))) / alignment;
    if (!std::isfinite(t)) return false;
    Point3d center = cylinder->origin + cylinder->axis * t;
    center = center - normal * (dot(normal, split_solid_as_vec(center)) - offset);
    Vec3d x_axis = split_solid_unit(cylinder->x_axis - normal * dot(cylinder->x_axis, normal));
    if (!(norm2(x_axis) > 0.5)) x_axis = frame.u;
    const Vec3d y_axis = split_solid_unit(cross(normal, x_axis));
    circle = CircleCurve3{center, x_axis, y_axis, cylinder->radius};
    return circle.is_valid();
  }
  if (const auto* sphere = std::get_if<Sphere3>(&surface)) {
    if (!(sphere->radius > 0.0)) return false;
    const double distance = dot(normal, split_solid_as_vec(sphere->center)) - offset;
    if (!(std::abs(distance) < sphere->radius)) return false;
    const double radius2 = sphere->radius * sphere->radius - distance * distance;
    if (!(radius2 > 0.0)) return false;
    const Point3d center = sphere->center - normal * distance;
    Vec3d x_axis = split_solid_unit(sphere->x_axis - normal * dot(sphere->x_axis, normal));
    if (!(norm2(x_axis) > 0.5)) x_axis = frame.u;
    const Vec3d y_axis = split_solid_unit(cross(normal, x_axis));
    circle = CircleCurve3{center, x_axis, y_axis, std::sqrt(radius2)};
    return circle.is_valid();
  }
  if (const auto* cone = std::get_if<Cone3>(&surface)) {
    // A plane perpendicular to the axis meets the cone in a circle whose radius
    // follows from the axial distance to the base: rho = radius - t*tan(half_angle).
    // cos(half_angle) > 0, so the sign of the normal does not matter: the circle
    // axis is +n for every face.
    const double alignment = dot(normal, cone->axis);
    if (!(std::abs(alignment) >= 1.0 - 1e-12)) return false;
    if (!(cone->radius > 0.0)) return false;
    const double t = (offset - dot(normal, split_solid_as_vec(cone->origin))) / alignment;
    if (!std::isfinite(t)) return false;
    const double rho = cone->radius - t * std::tan(cone->half_angle);
    // tan(half_angle) can round a few ulps low, leaving a sub-ulp positive rho for a
    // plane tangent at the apex. Treat that as the degenerate apex, not a circle.
    if (!(rho > 1e-12 * cone->radius) || !std::isfinite(rho)) return false;
    Point3d center = cone->origin + cone->axis * t;
    center = center - normal * (dot(normal, split_solid_as_vec(center)) - offset);
    Vec3d x_axis = split_solid_unit(cone->x_axis - normal * dot(cone->x_axis, normal));
    if (!(norm2(x_axis) > 0.5)) x_axis = frame.u;
    const Vec3d y_axis = split_solid_unit(cross(normal, x_axis));
    circle = CircleCurve3{center, x_axis, y_axis, rho};
    return circle.is_valid();
  }
  return false;
}

// Liang-Barsky clipping of one uv polyline to an axis-aligned rectangle. The
// pieces that stay inside are chained; a segment that leaves the rectangle
// flushes the current chain.
inline std::vector<std::vector<Point2d>> split_solid_clip_polyline(
    const std::vector<Point2d>& polyline, double u0, double u1, double v0, double v1,
    double weld) {
  std::vector<std::vector<Point2d>> chains;
  if (polyline.size() < 2) return chains;
  std::vector<Point2d> current;
  for (std::size_t i = 0; i + 1 < polyline.size(); ++i) {
    const Point2d a = polyline[i];
    const Point2d b = polyline[i + 1];
    const double du = b[0] - a[0];
    const double dv = b[1] - a[1];
    double t0 = 0.0;
    double t1 = 1.0;
    bool accepted = true;
    auto clip = [&t0, &t1](double p, double q) {
      if (p == 0.0) return q >= 0.0;
      const double r = q / p;
      if (p < 0.0) {
        if (r > t1) return false;
        if (r > t0) t0 = r;
      } else {
        if (r < t0) return false;
        if (r < t1) t1 = r;
      }
      return true;
    };
    accepted = clip(-du, a[0] - u0) && clip(du, u1 - a[0]) && clip(-dv, a[1] - v0) &&
               clip(dv, v1 - a[1]);
    if (!accepted || t1 < t0) {
      if (current.size() >= 2) chains.push_back(std::move(current));
      current.clear();
      continue;
    }
    const Point2d start{a[0] + t0 * du, a[1] + t0 * dv};
    const Point2d end{a[0] + t1 * du, a[1] + t1 * dv};
    if (current.empty() || !split_solid_same2(current.back(), start, weld)) {
      if (current.size() >= 2) chains.push_back(std::move(current));
      current.clear();
      current.push_back(start);
    }
    if (!split_solid_same2(start, end, weld)) current.push_back(end);
  }
  if (current.size() >= 2) chains.push_back(std::move(current));
  return chains;
}

// Solves one free parameter so a point already pinned to a face boundary
// column/row also lies exactly on the cut plane.
inline void split_solid_solve_free(const SurfaceGeometry& surface, const Vec3d& normal,
                                   double offset, Point2d& point, bool fixed_u) {
  for (int iteration = 0; iteration < 4; ++iteration) {
    const Result<SurfacePoint> evaluated = surface_eval(surface, point[0], point[1]);
    if (!evaluated.has_value()) return;
    const double gap = dot(normal, split_solid_as_vec(evaluated.value().p)) - offset;
    if (std::abs(gap) <= 1e-15 * (1.0 + std::abs(offset))) return;
    const double slope =
        fixed_u ? dot(normal, evaluated.value().dv) : dot(normal, evaluated.value().du);
    if (!(std::abs(slope) > 0.0)) return;
    if (fixed_u) {
      point[1] -= gap / slope;
    } else {
      point[0] -= gap / slope;
    }
  }
}

// The intersector can end a whole tracing step short of a patch boundary when
// its last seed falls outside the patch domain. Pull such an endpoint onto the
// face uv rectangle along the last chord, then re-project it onto the cut plane
// so the cut reaches the face boundary exactly.
inline void split_solid_extend_cut_end(std::vector<Point2d>& polyline, bool front,
                                       const SurfaceGeometry& surface, const Vec3d& normal,
                                       double offset, double u0, double u1, double v0, double v1,
                                       double snap, double limit) {
  if (polyline.size() < 2) return;
  const std::size_t end = front ? 0 : polyline.size() - 1;
  const std::size_t inner = front ? 1 : polyline.size() - 2;
  const Point2d point = polyline[end];
  const Point2d& other = polyline[inner];
  const double near_u = std::min(std::abs(point[0] - u0), std::abs(point[0] - u1));
  const double near_v = std::min(std::abs(point[1] - v0), std::abs(point[1] - v1));
  if (std::min(near_u, near_v) <= snap) return;
  if (point[0] < u0 || point[0] > u1 || point[1] < v0 || point[1] > v1) return;
  const double du = point[0] - other[0];
  const double dv = point[1] - other[1];
  const double length = std::sqrt(du * du + dv * dv);
  const double scale = std::max({1.0, std::abs(u1 - u0), std::abs(v1 - v0)});
  const double epsilon = 1e-15 * scale;
  if (!(length > epsilon)) return;
  const double ux = du / length;
  const double vx = dv / length;
  double best_t = limit;
  int best_kind = -1;
  double best_u = 0.0;
  double best_v = 0.0;
  auto consider = [&](double t, double u, double v, int kind) {
    if (!(t > 0.0) || t > best_t) return;
    if (u < u0 - epsilon || u > u1 + epsilon || v < v0 - epsilon || v > v1 + epsilon) return;
    best_t = t;
    best_kind = kind;
    best_u = u;
    best_v = v;
  };
  if (std::abs(ux) > 1e-12) {
    consider((u0 - point[0]) / ux, u0, point[1] + (u0 - point[0]) / ux * vx, 0);
    consider((u1 - point[0]) / ux, u1, point[1] + (u1 - point[0]) / ux * vx, 0);
  }
  if (std::abs(vx) > 1e-12) {
    consider((v0 - point[1]) / vx, point[0] + (v0 - point[1]) / vx * ux, v0, 1);
    consider((v1 - point[1]) / vx, point[0] + (v1 - point[1]) / vx * ux, v1, 1);
  }
  if (best_kind < 0) return;
  Point2d extended{best_u, best_v};
  split_solid_solve_free(surface, normal, offset, extended, best_kind == 0);
  polyline[end] = extended;
}

struct SplitSolidFaceInfo {
  FaceId face{};
  const SurfaceGeometry* surface = nullptr;
  FaceUvProjection projection{};
  std::vector<FaceUvLoop> loops;
  double distance_min = 0.0;
  double distance_max = 0.0;
};

struct SplitSolidCutChain {
  std::vector<Point3d> points;
  std::optional<CircleCurve3> circle;
};

struct SplitSolidCutLoop {
  std::vector<Point3d> points;
  std::vector<std::optional<CurvedArcSpan>> spans;
  std::vector<CircleCurve3> circles;
};

inline void split_solid_append_circles(std::vector<CircleCurve3>& circles,
                                       const CircleCurve3& circle) {
  for (const CircleCurve3& existing : circles) {
    if (split_solid_near(existing.center, circle.center, 1e-9 * std::max(1.0, circle.radius)) &&
        std::abs(existing.radius - circle.radius) <= 1e-9 * std::max(1.0, circle.radius)) {
      return;
    }
  }
  circles.push_back(circle);
}

// Drops chains that trace the same intersection curve twice. The tracer can
// report two coincident curves for one face when several seeds land on it; the
// duplicate cut would otherwise make the cap stitch fail.
inline void split_solid_dedupe_chains(std::vector<SplitSolidCutChain>& chains, double weld) {
  std::vector<SplitSolidCutChain> unique;
  unique.reserve(chains.size());
  for (SplitSolidCutChain& chain : chains) {
    bool duplicate = false;
    for (const SplitSolidCutChain& kept : unique) {
      if (kept.points.size() != chain.points.size()) continue;
      bool same = true;
      bool mirrored = true;
      for (std::size_t i = 0; i < kept.points.size(); ++i) {
        if (!split_solid_near(kept.points[i], chain.points[i], weld)) same = false;
        if (!split_solid_near(kept.points[i], chain.points[chain.points.size() - 1 - i], weld)) {
          mirrored = false;
        }
      }
      if (same || mirrored) {
        duplicate = true;
        break;
      }
    }
    if (!duplicate) unique.push_back(std::move(chain));
  }
  chains = std::move(unique);
}

// Drops consecutive points that collapse onto one another. Extending a cut end
// onto a face boundary can leave a sub-tolerance backward kink against the
// neighbouring trace point; the arrangement would keep the resulting sliver as
// an extra fragment sitting exactly on the cut plane.
inline void split_solid_dedupe_polyline(std::vector<Point2d>& points, double weld) {
  std::vector<Point2d> unique;
  unique.reserve(points.size());
  for (const Point2d& point : points) {
    if (!unique.empty() && std::hypot(point[0] - unique.back()[0], point[1] - unique.back()[1]) <=
                               weld) {
      continue;
    }
    unique.push_back(point);
  }
  points = std::move(unique);
}

// Stitches the cut polylines of all faces into closed loops in the cut plane.
inline Result<std::vector<SplitSolidCutLoop>> split_solid_stitch_cuts(
    std::vector<SplitSolidCutChain>& chains, double weld) {
  std::vector<SplitSolidCutLoop> loops;
  std::vector<char> used(chains.size(), 0);
  for (std::size_t i = 0; i < chains.size(); ++i) {
    if (used[i]) continue;
    std::vector<Point3d> points = chains[i].points;
    std::vector<CircleCurve3> circles;
    if (chains[i].circle.has_value()) circles.push_back(*chains[i].circle);
    used[i] = 1;
    if (points.size() < 3) continue;
    if (split_solid_near(points.front(), points.back(), weld)) {
      points.pop_back();
      if (points.size() < 3) continue;
      SplitSolidCutLoop loop;
      loop.points = std::move(points);
      loop.spans.assign(loop.points.size(), std::nullopt);
      loop.circles = std::move(circles);
      loops.push_back(std::move(loop));
      continue;
    }
    bool closed = false;
    while (!closed) {
      bool extended = false;
      for (std::size_t j = 0; j < chains.size(); ++j) {
        if (used[j]) continue;
        const std::vector<Point3d>& other = chains[j].points;
        if (other.size() < 2) {
          used[j] = 1;
          continue;
        }
        if (split_solid_near(other.front(), points.back(), weld)) {
          points.insert(points.end(), other.begin() + 1, other.end());
          if (chains[j].circle.has_value()) {
            split_solid_append_circles(circles, *chains[j].circle);
          }
          used[j] = 1;
          extended = true;
          break;
        }
        if (split_solid_near(other.back(), points.back(), weld)) {
          points.insert(points.end(), other.rbegin() + 1, other.rend());
          if (chains[j].circle.has_value()) {
            split_solid_append_circles(circles, *chains[j].circle);
          }
          used[j] = 1;
          extended = true;
          break;
        }
        if (split_solid_near(other.front(), points.front(), weld)) {
          std::vector<Point3d> merged(other.rbegin(), other.rend());
          merged.insert(merged.end(), points.begin() + 1, points.end());
          points = std::move(merged);
          if (chains[j].circle.has_value()) {
            split_solid_append_circles(circles, *chains[j].circle);
          }
          used[j] = 1;
          extended = true;
          break;
        }
        if (split_solid_near(other.back(), points.front(), weld)) {
          std::vector<Point3d> merged(other.begin(), other.end());
          merged.insert(merged.end(), points.begin() + 1, points.end());
          points = std::move(merged);
          if (chains[j].circle.has_value()) {
            split_solid_append_circles(circles, *chains[j].circle);
          }
          used[j] = 1;
          extended = true;
          break;
        }
      }
      if (!extended) {
        return Error{Errc::numeric_failure, "split_solid_by_plane: cut loops do not close",
                     static_cast<std::uint32_t>(i), 0u};
      }
      closed = split_solid_near(points.front(), points.back(), weld);
    }
    if (points.size() < 4) {
      return Error{Errc::numeric_failure, "split_solid_by_plane: cut loops do not close",
                   static_cast<std::uint32_t>(i), 0u};
    }
    points.pop_back();
    SplitSolidCutLoop loop;
    loop.points = std::move(points);
    loop.spans.assign(loop.points.size(), std::nullopt);
    loop.circles = std::move(circles);
    loops.push_back(std::move(loop));
  }
  return loops;
}

// Heals and orients one cap loop. `want_ccw` is true for the outer ring of a cap
// face and false for its holes.
inline Result<void> split_solid_finish_cap_loop(std::vector<Point3d>& points,
                                                std::vector<Point2d>& uv,
                                                std::vector<std::optional<CurvedArcSpan>>& spans,
                                                const std::vector<CircleCurve3>& circles,
                                                double tolerance, bool want_ccw) {
  if (points.size() < 3 || uv.size() != points.size() || spans.size() != points.size()) {
    return Error{Errc::invalid_topology, "split_solid_by_plane: malformed cap loop", 0u, 0u};
  }
  SplitSolidLoop loop;
  loop.points = std::move(points);
  loop.uv = std::move(uv);
  loop.spans = std::move(spans);
  for (const CircleCurve3& circle : circles) {
    const Result<void> healed = split_solid_heal_loop(loop, circle, tolerance);
    if (!healed.has_value()) return healed.error();
  }
  const double area = split_solid_ring_area(loop.uv);
  const bool is_ccw = area > 0.0;
  if (is_ccw != want_ccw) {
    split_solid_reverse_loop_keep_start(loop.points, loop.uv, loop.spans);
  }
  points = std::move(loop.points);
  uv = std::move(loop.uv);
  spans = std::move(loop.spans);
  return Result<void>{};
}

// Builds one planar cap face per top-level cut loop. Loops nested directly in a
// cap face become its holes; a loop nested in a hole starts a new cap face.
inline Result<std::vector<CurvedAssembledFace>> split_solid_build_caps(
    const std::vector<SplitSolidCutLoop>& loops, const Vec3d& normal, double offset,
    double tolerance) {
  std::vector<CurvedAssembledFace> faces;
  if (loops.empty()) return faces;
  const Result<PlaneFrame> frame_result = make_plane_frame(Plane3{normal, offset});
  if (!frame_result.has_value()) return frame_result.error();
  const PlaneFrame frame = frame_result.value();
  const std::size_t count = loops.size();
  std::vector<std::vector<Point2d>> uv(count);
  std::vector<double> area(count, 0.0);
  for (std::size_t i = 0; i < count; ++i) {
    uv[i].reserve(loops[i].points.size());
    for (const Point3d& point : loops[i].points) {
      uv[i].push_back(plane_frame_to_2d(frame, point));
    }
    area[i] = split_solid_ring_area(uv[i]);
  }
  std::vector<std::size_t> order(count);
  std::iota(order.begin(), order.end(), std::size_t{0});
  std::sort(order.begin(), order.end(), [&area](std::size_t a, std::size_t b) {
    return std::abs(area[a]) > std::abs(area[b]);
  });
  std::vector<int> parent(count, -1);
  for (std::size_t a = 0; a < count; ++a) {
    const std::size_t i = order[a];
    if (loops[i].points.size() < 3) continue;
    for (std::size_t b = a + 1; b < count; ++b) {
      const std::size_t j = order[b];
      if (!(std::abs(area[j]) > std::abs(area[i]))) continue;
      if (loops[j].points.size() < 3) continue;
      if (split_solid_point_in_ring(uv[j], uv[i][0])) parent[i] = static_cast<int>(j);
    }
  }
  std::vector<int> depth(count, 0);
  for (std::size_t i = 0; i < count; ++i) {
    int current = parent[i];
    int level = 0;
    while (current >= 0 && level < 64) {
      ++level;
      current = parent[static_cast<std::size_t>(current)];
    }
    depth[i] = level;
  }

  for (std::size_t i = 0; i < count; ++i) {
    if (depth[i] % 2 != 0) continue;
    CurvedAssembledFace face;
    face.surface = SurfaceGeometry{Plane3{normal, offset}};
    face.reversed = false;

    std::vector<std::size_t> members;
    members.push_back(i);
    for (std::size_t j = 0; j < count; ++j) {
      if (parent[j] == static_cast<int>(i)) members.push_back(j);
    }
    std::vector<CircleCurve3> circles;
    for (std::size_t member : members) {
      for (const CircleCurve3& circle : loops[member].circles) {
        split_solid_append_circles(circles, circle);
      }
    }
    for (std::size_t k = 0; k < members.size(); ++k) {
      const std::size_t member = members[k];
      std::vector<Point3d> points = loops[member].points;
      std::vector<Point2d> loop_uv = uv[member];
      std::vector<std::optional<CurvedArcSpan>> spans = loops[member].spans;
      if (spans.size() != points.size()) spans.assign(points.size(), std::nullopt);
      const Result<void> finished =
          split_solid_finish_cap_loop(points, loop_uv, spans, circles, tolerance, k == 0);
      if (!finished.has_value()) return finished.error();
      face.loops.push_back(std::move(points));
      face.loops_uv.push_back(std::move(loop_uv));
      face.arc_spans.push_back(std::move(spans));
    }
    faces.push_back(std::move(face));
  }
  return faces;
}

// Lifts one intersector curve into the face parameter domain: unwraps the
// periodic parameter, re-projects every point onto the cut plane with Newton
// steps on the analytic partials, and places the chain inside the face patch.
inline Result<std::vector<Point2d>> split_solid_cut_uv(const SsiCurve& curve,
                                                       const SurfaceGeometry& surface,
                                                       const FaceUvProjection& projection,
                                                       const std::vector<FaceUvLoop>& loops,
                                                       const Vec3d& normal, double offset,
                                                       double scale) {
  if (curve.segments.empty()) {
    return Error{Errc::numeric_failure, "split_solid_by_plane: empty intersection curve", 0u, 0u};
  }
  std::vector<Point2d> polyline;
  polyline.reserve(curve.segments.size() + 1);
  for (const SsiSegment& segment : curve.segments) {
    polyline.push_back(Point2d{segment.ua[0], segment.ua[1]});
  }
  const SsiSegment& last = curve.segments.back();
  polyline.push_back(Point2d{last.ub[0], last.ub[1]});
  if (projection.periodic_u()) {
    for (std::size_t i = 1; i < polyline.size(); ++i) {
      polyline[i][0] = polyline[i - 1][0] +
                       split_solid_wrapped_delta(polyline[i][0] - polyline[i - 1][0]);
    }
  }

  double face_u_min = loops.front().points.front()[0];
  double face_u_max = face_u_min;
  double face_v_min = loops.front().points.front()[1];
  double face_v_max = face_v_min;
  for (const FaceUvLoop& loop : loops) {
    for (const Point2d& point : loop.points) {
      face_u_min = std::min(face_u_min, point[0]);
      face_u_max = std::max(face_u_max, point[0]);
      face_v_min = std::min(face_v_min, point[1]);
      face_v_max = std::max(face_v_max, point[1]);
    }
  }

  if (curve.closed) {
    if (projection.periodic_u()) {
      double min_u = polyline.front()[0];
      for (const Point2d& point : polyline) min_u = std::min(min_u, point[0]);
      const double shift = face_u_min - min_u;
      for (Point2d& point : polyline) point[0] += shift;
    } else if (!split_solid_same2(polyline.front(), polyline.back(), 1e-12 * scale)) {
      polyline.push_back(polyline.front());
    }
  } else if (projection.periodic_u()) {
    double min_u = polyline.front()[0];
    double max_u = polyline.front()[0];
    for (const Point2d& point : polyline) {
      min_u = std::min(min_u, point[0]);
      max_u = std::max(max_u, point[0]);
    }
    double best_shift = 0.0;
    double best_overlap = -std::numeric_limits<double>::infinity();
    for (int turn = -1; turn <= 1; ++turn) {
      const double shift = static_cast<double>(turn) * kSplitSolidTwoPi;
      const double overlap = std::min(max_u + shift, face_u_max) -
                             std::max(min_u + shift, face_u_min);
      if (overlap > best_overlap) {
        best_overlap = overlap;
        best_shift = shift;
      }
    }
    for (Point2d& point : polyline) point[0] += best_shift;
  }

  // Place every sample exactly on the cut plane: the intersector stops at the
  // patch boundary within its own tolerance, while the assembler compares
  // circles at max(tolerance, 1e-9 * radius).
  const double plane_tolerance = 1e-15 * scale;
  for (Point2d& point : polyline) {
    for (int iteration = 0; iteration < 3; ++iteration) {
      const Result<SurfacePoint> evaluated = surface_eval(surface, point[0], point[1]);
      if (!evaluated.has_value()) break;
      const double gap = dot(normal, split_solid_as_vec(evaluated.value().p)) - offset;
      if (std::abs(gap) <= plane_tolerance) break;
      const double gu = dot(normal, evaluated.value().du);
      const double gv = dot(normal, evaluated.value().dv);
      const double denominator = gu * gu + gv * gv;
      if (!(denominator > 0.0)) break;
      point[0] -= gap * gu / denominator;
      point[1] -= gap * gv / denominator;
    }
  }

  const double weld = 1e-12 * scale;
  std::vector<Point2d> deduped;
  deduped.reserve(polyline.size());
  for (const Point2d& point : polyline) {
    if (!deduped.empty() && split_solid_same2(deduped.back(), point, weld)) continue;
    deduped.push_back(point);
  }
  if (deduped.size() < 2) {
    return Error{Errc::numeric_failure, "split_solid_by_plane: empty intersection curve", 0u, 0u};
  }
  return deduped;
}

}  // namespace detail

inline Result<SplitSolidResult> split_solid_by_plane(const Brep& brep, SolidId solid,
                                                     const Plane3& plane, double tolerance) {
  if (!std::isfinite(tolerance) || !(tolerance > 0.0)) {
    return Error{Errc::tolerance_violation,
                 "split_solid_by_plane: tolerance must be finite and positive"};
  }
  if (!brep.solid_alive(solid)) {
    return Error{Errc::index_out_of_range, "split_solid_by_plane: solid is not alive"};
  }
  const double raw_length = norm2(plane.normal);
  if (!std::isfinite(raw_length) || !(raw_length > 0.0)) {
    return Error{Errc::degenerate, "split_solid_by_plane: plane normal is zero"};
  }
  const Vec3d normal = plane.normal * (1.0 / raw_length);
  const double offset = plane.offset / raw_length;
  if (!std::isfinite(offset)) {
    return Error{Errc::non_finite, "split_solid_by_plane: plane is not finite"};
  }

  std::vector<FaceId> faces;
  for (ShellId shell : brep.solid_shells(solid)) {
    for (FaceId face : brep.shell_faces(shell)) faces.push_back(face);
  }
  if (faces.empty()) {
    return Error{Errc::invalid_topology, "split_solid_by_plane: solid has no faces"};
  }

  double scale = 1.0;
  for (VertexId vertex : brep.vertex_ids()) {
    const Point3d& point = brep.vertex(vertex).point;
    for (int component = 0; component < 3; ++component) {
      scale = std::max(scale, std::abs(point[component]));
    }
  }

  const Result<PlaneFrame> plane_frame_result = make_plane_frame(Plane3{normal, offset});
  if (!plane_frame_result.has_value()) return plane_frame_result.error();
  const PlaneFrame plane_frame = plane_frame_result.value();

  std::vector<detail::SplitSolidFaceInfo> infos;
  infos.reserve(faces.size());

  // Cut-plane patch bounds come from the face boundary points, not the B-rep
  // vertices: a full circular rim is a single closed edge with one vertex, so
  // the vertex set does not span the solid.
  double patch_u_min = std::numeric_limits<double>::infinity();
  double patch_u_max = -std::numeric_limits<double>::infinity();
  double patch_v_min = std::numeric_limits<double>::infinity();
  double patch_v_max = -std::numeric_limits<double>::infinity();

  for (FaceId face : faces) {
    detail::SplitSolidFaceInfo info;
    info.face = face;
    const Result<std::vector<FaceUvLoop>> loops_result = face_loops_uv(brep, face, tolerance);
    if (!loops_result.has_value()) return loops_result.error();
    info.loops = std::move(loops_result.value());
    if (info.loops.empty()) {
      return Error{Errc::invalid_topology, "split_solid_by_plane: face has no boundary loops",
                   face.index(), 0u};
    }
    const Result<detail::FaceUvProjection> projection_result =
        detail::face_uv_projection(brep, brep.face(face), tolerance);
    if (!projection_result.has_value()) return projection_result.error();
    info.projection = projection_result.value();
    info.surface = info.projection.surface;
    bool first = true;
    for (const FaceUvLoop& loop : info.loops) {
      for (const Point2d& point : loop.points) {
        const Point3d point3d = detail::face_uv_eval(info.projection, point);
        const double distance = dot(normal, detail::split_solid_as_vec(point3d)) - offset;
        for (int component = 0; component < 3; ++component) {
          scale = std::max(scale, std::abs(point3d[component]));
        }
        const Point2d plane_uv = plane_frame_to_2d(plane_frame, point3d);
        patch_u_min = std::min(patch_u_min, plane_uv[0]);
        patch_u_max = std::max(patch_u_max, plane_uv[0]);
        patch_v_min = std::min(patch_v_min, plane_uv[1]);
        patch_v_max = std::max(patch_v_max, plane_uv[1]);
        if (first) {
          info.distance_min = distance;
          info.distance_max = distance;
          first = false;
        } else {
          info.distance_min = std::min(info.distance_min, distance);
          info.distance_max = std::max(info.distance_max, distance);
        }
      }
    }
    if (!first && std::abs(info.distance_min) <= tolerance &&
        std::abs(info.distance_max) <= tolerance) {
      return Error{Errc::unsupported,
                   "split_solid_by_plane: plane is tangent or coincident with a face",
                   face.index(), 0u};
    }
    infos.push_back(std::move(info));
  }

  const double expand = std::max(tolerance, 1e-12 * scale);
  // The cut curves must end on a face boundary, never on the plane patch
  // border: a cut that runs along (or touches) the plane patch border makes the
  // tracer leave the patch and lose whole steps. Give the plane patch a
  // generous geometric margin so the face patch is the limiting domain, and so
  // a straight prediction that cuts the corner of a tangency to the border
  // cannot overshoot it.
  const double plane_margin =
      std::max(expand, 0.25 * std::max(patch_u_max - patch_u_min, patch_v_max - patch_v_min));
  SsiPatch plane_patch;
  plane_patch.surface = SurfaceGeometry{Plane3{normal, offset}};
  plane_patch.u = {patch_u_min - plane_margin, patch_u_max + plane_margin};
  plane_patch.v = {patch_v_min - plane_margin, patch_v_max + plane_margin};

  SsiOptions options;
  // This splitter folds parameters onto the seam itself; the analytic chart's
  // unwrapped closed loop is not what its seam logic expects.
  options.analytic_sphere_plane = false;
  options.tolerance = tolerance;

  std::vector<detail::SplitSolidCutChain> chains;
  std::vector<CurvedAssembledFace> below_faces;
  std::vector<CurvedAssembledFace> above_faces;

  auto add_face = [&](std::vector<CurvedAssembledFace>& target, const SurfaceGeometry& surface,
                      const CurvedFragment& fragment, bool reversed) {
    CurvedAssembledFace face;
    face.surface = surface;
    face.loops = fragment.loops;
    face.loops_uv = fragment.loops_uv;
    face.arc_spans = fragment.arc_spans;
    face.reversed = reversed;
    detail::split_solid_canonicalize_face(face, tolerance);
    target.push_back(std::move(face));
  };

  auto classify = [&](const detail::SplitSolidFaceInfo& info,
                      const CurvedFragment& fragment) -> int {
    const std::vector<Point2d>& ring = fragment.loops_uv.front();
    Polygon2d polygon;
    polygon.vertices = ring;
    polygon.ring_starts = {0u, static_cast<std::uint32_t>(ring.size())};
    const Triangulation2 triangulation = triangulate_polygon2(polygon);
    Point2d representative = ring.front();
    if (triangulation.ok && !triangulation.triangles.empty()) {
      // Use the largest triangle: a near-degenerate first ear (three nearly
      // collinear ring vertices) has a centroid on the cut itself, which would
      // classify a fragment by the plane it lies on instead of by its body.
      double best_area = -1.0;
      for (const std::array<std::uint32_t, 3>& triangle : triangulation.triangles) {
        const Point2d& a = ring[triangle[0]];
        const Point2d& b = ring[triangle[1]];
        const Point2d& c = ring[triangle[2]];
        const double area =
            std::abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
        if (area <= best_area) continue;
        best_area = area;
        representative = Point2d{0.0, 0.0};
        for (std::uint32_t index : triangle) {
          representative[0] += ring[index][0];
          representative[1] += ring[index][1];
        }
        representative[0] *= (1.0 / 3.0);
        representative[1] *= (1.0 / 3.0);
      }
    }
    const Point3d point = detail::face_uv_eval(info.projection, representative);
    const double signed_distance = dot(normal, detail::split_solid_as_vec(point)) - offset;
    return signed_distance >= 0.0 ? 1 : -1;
  };

  for (const detail::SplitSolidFaceInfo& info : infos) {
    const bool needs_cut =
        info.distance_min <= tolerance && info.distance_max >= -tolerance;
    double face_u_min = std::numeric_limits<double>::infinity();
    double face_u_max = -std::numeric_limits<double>::infinity();
    double face_v_min = std::numeric_limits<double>::infinity();
    double face_v_max = -std::numeric_limits<double>::infinity();
    for (const FaceUvLoop& loop : info.loops) {
      for (const Point2d& point : loop.points) {
        face_u_min = std::min(face_u_min, point[0]);
        face_u_max = std::max(face_u_max, point[0]);
        face_v_min = std::min(face_v_min, point[1]);
        face_v_max = std::max(face_v_max, point[1]);
      }
    }
    if (info.projection.periodic_u() && face_u_max - face_u_min > detail::kSplitSolidTwoPi) {
      face_u_max = face_u_min + detail::kSplitSolidTwoPi;
    }
    const double face_extent = std::max(face_u_max - face_u_min, face_v_max - face_v_min);
    std::vector<CircleCurve3> circles;
    std::vector<FaceCut> cuts;
    if (needs_cut) {
      CircleCurve3 circle;
      if (detail::split_solid_face_circle(*info.surface, normal, offset, plane_frame, circle)) {
        circles.push_back(circle);
      }
      // Clamp a periodic patch to exactly one period. Keep any padding inside
      // the period: a patch wider than the period would fold the seam twice.
      double u_pad = tolerance;
      if (info.projection.periodic_u()) {
        const double width = face_u_max - face_u_min;
        u_pad = std::min(tolerance,
                         std::max(0.0, 0.5 * (detail::kSplitSolidTwoPi - width)));
      }
      SsiPatch face_patch;
      face_patch.surface = *info.surface;
      face_patch.u = {face_u_min - u_pad, face_u_max + u_pad};
      face_patch.v = {face_v_min - tolerance, face_v_max + tolerance};
      if (face_patch.u[1] - face_patch.u[0] <= 0.0 ||
          face_patch.v[1] - face_patch.v[0] <= 0.0) {
        return Error{Errc::degenerate, "split_solid_by_plane: face patch is degenerate",
                     info.face.index(), 0u};
      }

      const Result<SsiResult> intersected = ssi(face_patch, plane_patch, options);
      if (!intersected.has_value()) return intersected.error();
      if (!intersected.value().issues.empty()) {
        const SsiIssue& issue = intersected.value().issues.front();
        if (issue.code == SsiDiagnostic::tangent_contact ||
            issue.code == SsiDiagnostic::coincident) {
          return Error{Errc::unsupported,
                       "split_solid_by_plane: plane is tangent or coincident with a face",
                       info.face.index(), 0u};
        }
        return Error{Errc::numeric_failure, "split_solid_by_plane: intersection failed",
                     info.face.index(), 0u};
      }
      const std::vector<FaceUvLoop>& loops = info.loops;
      const double snap_radius = std::max(tolerance, 1e-12 * face_extent);
      const double extend_limit = std::max(0.05 * face_extent, 8.0 * tolerance);
      for (const SsiCurve& curve : intersected.value().curves) {
        const Result<std::vector<Point2d>> polyline = detail::split_solid_cut_uv(
            curve, *info.surface, info.projection, loops, normal, offset, scale);
        if (!polyline.has_value()) return polyline.error();
        std::vector<Point2d> lifted = polyline.value();
        detail::split_solid_extend_cut_end(lifted, true, *info.surface, normal, offset,
                                           face_u_min, face_u_max, face_v_min, face_v_max,
                                           snap_radius, extend_limit);
        detail::split_solid_extend_cut_end(lifted, false, *info.surface, normal, offset,
                                           face_u_min, face_u_max, face_v_min, face_v_max,
                                           snap_radius, extend_limit);
        detail::split_solid_dedupe_polyline(lifted, std::max(tolerance, 1e-12 * scale));
        std::vector<std::vector<Point2d>> clipped = detail::split_solid_clip_polyline(
            lifted, face_u_min, face_u_max, face_v_min, face_v_max,
            std::max(1e-12 * scale, tolerance));
        const std::vector<std::vector<Point2d>> loop_points = [&info] {
          std::vector<std::vector<Point2d>> points;
          points.reserve(info.loops.size());
          for (const FaceUvLoop& loop : info.loops) points.push_back(loop.points);
          return points;
        }();
        for (std::vector<Point2d>& piece : clipped) {
          if (piece.size() < 2) continue;
          const detail::TrimFaceSnap front =
              detail::trim_face_find_snap(loop_points, piece.front(), snap_radius);
          if (front.boundary) piece.front() = front.point;
          const detail::TrimFaceSnap back =
              detail::trim_face_find_snap(loop_points, piece.back(), snap_radius);
          if (back.boundary) piece.back() = back.point;
          cuts.push_back(FaceCut{piece});
        }
      }
    }

    const Result<std::vector<CurvedFragment>> split_result =
        split_face_curved(brep, info.face, cuts, tolerance);
    if (!split_result.has_value()) return split_result.error();
    std::vector<CircleCurve3> heal_circles = circles;
    if (const auto* cone = std::get_if<Cone3>(info.surface)) {
      if (cone->radius > 0.0) {
        const Vec3d y_axis = detail::split_solid_unit(cross(cone->axis, cone->x_axis));
        const CircleCurve3 rim{cone->origin, cone->x_axis, y_axis, cone->radius};
        if (rim.is_valid()) heal_circles.push_back(rim);
      }
    }
    for (CurvedFragment fragment : split_result.value()) {
      if (fragment.loops.empty()) continue;
      const int side = classify(info, fragment);
      const Result<void> healed =
          detail::split_solid_heal_fragment(fragment, heal_circles, tolerance);
      if (!healed.has_value()) return healed.error();
      add_face(side >= 0 ? above_faces : below_faces, *info.surface, fragment,
               brep.face(info.face).reversed);
    }
    // One chain per cut polyline per face, independent of how many fragments
    // the cut produced. The traced cut reaches past a trimmed face boundary, so
    // clip it to the real loops before stitching: a chain that overshoots a
    // neighbouring trim edge cannot meet its continuation at the true junction.
    if (needs_cut) {
      std::vector<std::vector<Point2d>> loop_points;
      loop_points.reserve(info.loops.size());
      for (const FaceUvLoop& loop : info.loops) loop_points.push_back(loop.points);
      const double clip_tolerance = std::max(tolerance, 1e-12 * scale);
      // Only planar trims are represented by a simple polygon in UV. A curved
      // face loop may double back along a seam, and clipping a rim against it
      // drops half of the cut; those faces keep the traced chain.
      const bool planar_face = std::holds_alternative<Plane3>(*info.surface);
      for (const FaceCut& cut : cuts) {
        const bool closed =
            detail::split_solid_same2(cut.uv.front(), cut.uv.back(), clip_tolerance);
        std::vector<std::vector<Point2d>> clipped;
        if (planar_face) {
          clipped = detail::trim_face_clip_cut(loop_points, cut.uv, closed, clip_tolerance);
        } else {
          clipped.assign(1, cut.uv);
        }
        if (closed) {
          // A closed chain is one rim. Clipping it against a periodic loop can
          // split it at the seam and drop the closing run, which leaves the cap
          // without a loop; keep the traced rim unless clipping preserved the
          // whole closed chain.
          const bool kept_closed =
              clipped.size() == 1 && clipped.front().size() >= 3 &&
              detail::split_solid_same2(clipped.front().front(), clipped.front().back(),
                                        clip_tolerance);
          if (!kept_closed) clipped.assign(1, cut.uv);
        }
        for (const std::vector<Point2d>& run : clipped) {
          detail::SplitSolidCutChain chain;
          chain.points.reserve(run.size());
          for (const Point2d& point : run) {
            chain.points.push_back(detail::face_uv_eval(info.projection, point));
          }
          if (!circles.empty()) chain.circle = circles.front();
          chains.push_back(std::move(chain));
        }
      }
    }
  }

  if (below_faces.empty() || above_faces.empty()) {
    return Error{Errc::degenerate, "split_solid_by_plane: plane does not split the solid"};
  }

  const double weld = std::max(64.0 * tolerance, 1e-9 * scale);
  detail::split_solid_dedupe_chains(chains, weld);
  Result<std::vector<detail::SplitSolidCutLoop>> stitched =
      detail::split_solid_stitch_cuts(chains, weld);
  if (!stitched.has_value()) return stitched.error();

  const Result<std::vector<CurvedAssembledFace>> below_caps =
      detail::split_solid_build_caps(stitched.value(), normal, offset, tolerance);
  if (!below_caps.has_value()) return below_caps.error();
  const Result<std::vector<CurvedAssembledFace>> above_caps = detail::split_solid_build_caps(
      stitched.value(), normal * -1.0, -offset, tolerance);
  if (!above_caps.has_value()) return above_caps.error();
  for (CurvedAssembledFace cap : below_caps.value()) {
    detail::split_solid_canonicalize_face(cap, tolerance);
    below_faces.push_back(std::move(cap));
  }
  for (CurvedAssembledFace cap : above_caps.value()) {
    detail::split_solid_canonicalize_face(cap, tolerance);
    above_faces.push_back(std::move(cap));
  }

  const Result<Brep> below = assemble_curved_solid(below_faces, tolerance);
  if (!below.has_value()) return below.error();
  const Result<Brep> above = assemble_curved_solid(above_faces, tolerance);
  if (!above.has_value()) return above.error();

  SplitSolidResult result;
  result.below = std::move(below.value());
  result.above = std::move(above.value());
  return result;
}

}  // namespace v1
}  // namespace geom
