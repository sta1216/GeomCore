#pragma once

// Closest point on a NURBS curve: given a 3D point and a parameter range,
// find the parameter of the curve nearest to it. This is the curve counterpart
// of nurbs_surface_nearest_point() and the NURBS counterpart of the analytic
// inverses in <geom/brep/face_uv.hpp>; heal uses it to answer whether two
// carriers are near each other along a shared edge range.
//
// The search is the same damped Newton descent on the distance function as
// <geom/surfaces/nurbs_distance.hpp>, restricted to [t0, t1]:
//
//   f(t) = |C(t) - point|,   g = (C'(t), r),   H = |C'|^2 + (C'', r)
//
// the step is -g / H when H is positive and a tiny multiple of |C'|^2
// otherwise (a regularizer), halved until |r| decreases, and clamped to
// [t0, t1]. A step that points out of the range clamps back onto the current
// value, so the component is frozen and the iterate is accepted as an endpoint
// minimum. Between consecutive samples the distance function can be very
// curved, so the range is split at the knots of the curve and each knot span
// gets its own seed; a span whose solve stalls (a spurious minimum, or a
// straight segment along which the point lies) is retried from a five-point
// grid over that span, and the best result over all spans wins.
//
// Stopping is on the distance, not on the step: |r| = 0 is not reachable at a
// radius of 1e6 because a parameter error epsilon leaves a distance error of
// order epsilon * R. The descent stops once the distance has improved by less
// than 1e-14 * max(1, max|P|) over two successive iterations, then all spans
// are compared and the smallest distance is returned.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

#include <geom/core/error.hpp>
#include <geom/core/result.hpp>
#include <geom/curves/nurbs_curve.hpp>
#include <geom/primitives/point.hpp>
#include <geom/primitives/vec.hpp>

namespace geom {
inline namespace v1 {

namespace detail {

inline double nurbs_curve_distance(const NurbsCurve& curve, const Point3d& point, double t) {
  const Point3d q = curve.eval(t);
  return std::sqrt((q[0] - point[0]) * (q[0] - point[0]) +
                   (q[1] - point[1]) * (q[1] - point[1]) +
                   (q[2] - point[2]) * (q[2] - point[2]));
}

inline double nurbs_curve_net_magnitude(const NurbsCurve& curve) {
  double magnitude = 1.0;
  for (const Point3d& p : curve.control_points()) {
    magnitude = std::max(magnitude, std::fabs(p[0]));
    magnitude = std::max(magnitude, std::fabs(p[1]));
    magnitude = std::max(magnitude, std::fabs(p[2]));
  }
  return magnitude;
}

}  // namespace detail

// Returns the parameter in [t0, t1] of the point of `curve` nearest to
// `point`. The caller owns the range: a carrier's own domain when the whole
// curve is in play, or the edge's parameter interval when a guarded edge is
// being tested.
inline Result<double> nurbs_curve_nearest_point(const NurbsCurve& curve, const Point3d& point,
                                                double t0, double t1, double scale,
                                                double tolerance, int max_iterations = 64) {
  if (!std::isfinite(scale) || !(scale > 0.0)) {
    return Error{Errc::tolerance_violation,
                 "NURBS curve nearest point: scale must be finite and positive"};
  }
  if (!std::isfinite(tolerance) || !(tolerance > 0.0)) {
    return Error{Errc::tolerance_violation,
                 "NURBS curve nearest point: tolerance must be finite and positive"};
  }
  if (!curve.is_valid()) {
    return Error{Errc::degenerate, "NURBS curve nearest point: curve is not valid"};
  }
  if (!std::isfinite(point[0]) || !std::isfinite(point[1]) || !std::isfinite(point[2])) {
    return Error{Errc::non_finite, "NURBS curve nearest point: point is not finite"};
  }
  const auto [domain_low, domain_high] = curve.domain();
  if (!std::isfinite(t0) || !std::isfinite(t1) || !(t0 < t1) || t0 < domain_low ||
      t1 > domain_high) {
    return Error{Errc::index_out_of_range,
                 "NURBS curve nearest point: range must be finite, non-empty and inside the domain"};
  }

  const double target = scale * tolerance;
  const double distance_floor = 1e-14 * detail::nurbs_curve_net_magnitude(curve);

  const auto distance_at = [&](double t) { return detail::nurbs_curve_distance(curve, point, t); };

  // True when neither neighbour of `t` inside the span is measurably closer,
  // so a stall at `t` is a real minimum (a kink of the curve, or an end of the
  // range) rather than one the descent should back out of. The probe is a
  // millionth of the span, tiny enough that a smooth slope moves the distance
  // by far more than the floor.
  const auto is_local_minimum = [&](double t, double low, double high, double best) {
    const double probe = 1e-6 * (high - low) + 1e-12;
    const double left = std::clamp(t - probe, low, high);
    const double right = std::clamp(t + probe, low, high);
    const double floor = 1e-13 * (best + 1.0);
    return !(distance_at(left) < best - floor) &&
           !(distance_at(right) < best - floor);
  };

  // One descent from a seed inside [low, high].
  const auto solve_between = [&](double seed, double low, double high) -> std::optional<double> {
    double t = std::clamp(seed, low, high);
    double best = distance_at(t);
    if (best <= target) return t;
    int small_improvements = 0;
    for (int iteration = 0; iteration < max_iterations; ++iteration) {
      const Point3d q = curve.eval(t);
      const Vec3d residual{q[0] - point[0], q[1] - point[1], q[2] - point[2]};
      const Vec3d tangent = curve.derivative(t);
      // The second derivative is taken by a central difference of the first:
      // NurbsCurve exposes no second-derivative query, and the difference is
      // accurate to O(h^2) with h tied to the span being solved.
      const double dh = 1e-6 * (high - low) + 1e-12;
      const Vec3d forward = curve.derivative(t + dh);
      const Vec3d backward = curve.derivative(t - dh);
      const Vec3d second{(forward[0] - backward[0]) / (2.0 * dh),
                         (forward[1] - backward[1]) / (2.0 * dh),
                         (forward[2] - backward[2]) / (2.0 * dh)};
      const double speed2 = dot(tangent, tangent);
      const double g = dot(tangent, residual);
      const double curvature_term = dot(second, residual);
      const double h = speed2 + curvature_term;
      if (!std::isfinite(g) || !std::isfinite(h)) return std::nullopt;
      const double lambda = 1e-12 * speed2 + 1e-300;
      // A central difference that straddles a knot can report a strongly
      // negative curvature even where the distance really has a corner
      // minimum; let the neighbours decide instead of backing out.
      if (!(h + lambda > 0.0)) {
        return is_local_minimum(t, low, high, best)
                   ? std::optional<double>{t}
                   : std::nullopt;
      }
      double step = -g / (h + lambda);
      const bool pushed_out = std::clamp(t + step, low, high) == t && std::fabs(step) > 0.0;
      bool improved = false;
      for (int halving = 0; halving < 40; ++halving) {
        if (pushed_out) step = 0.0;
        if (!(std::fabs(step) > 0.0)) break;
        const double next = std::clamp(t + step, low, high);
        const double candidate = distance_at(next);
        if (candidate < best) {
          const double improvement = best - candidate;
          const double movement = std::fabs(next - t);
          t = next;
          best = candidate;
          improved = true;
          if (best <= target) return t;
          if (improvement < distance_floor) {
            if (++small_improvements >= 2) return t;
          } else {
            small_improvements = 0;
          }
          if (movement < 1e-12 * (high - low) && improvement < distance_floor) return t;
          break;
        }
        step *= 0.5;
        if (!(std::fabs(step) > 0.0)) break;
      }
      if (!improved) {
        // A frozen component at the range boundary is a constrained minimum;
        // a vanishing gradient is an interior stationary point. Anything else
        // is either a kink of the curve (the one-sided gradient can point into
        // the range even though the distance grows on both sides) or a spurious
        // stall. Both neighbours of the point decide which: a real minimum has
        // no closer neighbour within a probe of the span.
        const double gradient_scale = 1e-12 * (best + std::sqrt(speed2) + 1.0);
        if (pushed_out || std::fabs(g) <= gradient_scale) return t;
        if (is_local_minimum(t, low, high, best)) return t;
        return std::nullopt;
      }
    }
    return t;
  };

  // The range is split at the interior knots: the distance function can bend
  // sharply at a knot, and a single seed across the whole range can settle in
  // a neighbour span.
  std::vector<double> breaks{t0, t1};
  for (double knot : curve.knots()) {
    if (knot > t0 && knot < t1) breaks.push_back(knot);
  }
  std::sort(breaks.begin(), breaks.end());
  breaks.erase(std::unique(breaks.begin(), breaks.end()), breaks.end());

  std::optional<double> best_t;
  double best_distance = std::numeric_limits<double>::infinity();
  const auto consider = [&](double candidate_t) {
    const double candidate = distance_at(candidate_t);
    if (candidate < best_distance) {
      best_distance = candidate;
      best_t = candidate_t;
    }
  };

  for (std::size_t span = 0; span + 1 < breaks.size(); ++span) {
    const double low = breaks[span];
    const double high = breaks[span + 1];
    if (const std::optional<double> t = solve_between(0.5 * (low + high), low, high)) {
      consider(*t);
      continue;
    }
    // Five-point fallback over the span: a stalled solve is retried from the
    // best of the span's endpoints, its midpoint and its quarter points.
    double seed = low;
    double seeded_distance = std::numeric_limits<double>::infinity();
    for (int i = 0; i <= 4; ++i) {
      const double candidate = low + (high - low) * static_cast<double>(i) / 4.0;
      const double candidate_distance = distance_at(candidate);
      if (candidate_distance < seeded_distance) {
        seeded_distance = candidate_distance;
        seed = candidate;
      }
    }
    if (const std::optional<double> t = solve_between(seed, low, high)) consider(*t);
  }
  if (!best_t.has_value()) {
    return Error{Errc::unsupported, "NURBS curve nearest point did not converge"};
  }
  return *best_t;
}

// The whole domain of the curve.
inline Result<double> nurbs_curve_nearest_point(const NurbsCurve& curve, const Point3d& point,
                                                double scale, double tolerance,
                                                int max_iterations = 64) {
  if (!curve.is_valid()) {
    return Error{Errc::degenerate, "NURBS curve nearest point: curve is not valid"};
  }
  const auto [low, high] = curve.domain();
  return nurbs_curve_nearest_point(curve, point, low, high, scale, tolerance, max_iterations);
}

}  // namespace v1
}  // namespace geom
