#pragma once

// Closest point on a NURBS patch: given a 3D point, find the parameter pair
// over which the surface is nearest. This is the NURBS counterpart of the
// analytic inverses in <geom/brep/face_uv.hpp>, and unlike
// nurbs_project_point() it also answers for a point that is NOT on the patch
// (a carrier of another face that only lies near this patch).
//
// The search is a damped Gauss-Newton descent on the distance function: the
// Jacobian of the residual r(u, v) = S(u, v) - point is (du, dv), and the step
// solves the regularized normal equations (J^T J + lambda I) d = -J^T r with
// lambda = 1e-12 * (|du|^2 + |dv|^2). A step that does not decrease |r| is
// halved, and the iterate is clamped to the parameter domain, so the search
// never leaves the patch.
//
// The stopping rule is on the DISTANCE, not on the parameter step: |r| = 0 is
// an accuracy no double can deliver at a radius of 1e6, because a parameter
// error epsilon leaves a distance error of order epsilon * |S_u| = epsilon * R.
// The descent stops once the distance has improved by less than
// 1e-14 * max(1, max|P|) over two successive iterations. A stalled iterate is
// accepted as a constrained minimum when every component that could still move
// has a vanishing gradient (a boundary corner, or a stationary point of the
// patch).
//
// A far seed can leave the descent in a flat spot; the search then falls back
// to a coarse 8 x 8 grid over the domain, keeps the best sample as a new seed,
// and solves again. The interior grid is tried before the grid that includes
// the four boundary lines, so a sample clamped onto an edge cannot trap the
// restart.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>

#include <geom/core/error.hpp>
#include <geom/core/result.hpp>
#include <geom/primitives/point.hpp>
#include <geom/primitives/vec.hpp>
#include <geom/surfaces/nurbs_surface.hpp>

namespace geom {
inline namespace v1 {

namespace detail {

inline double nurbs_surface_distance(const NurbsSurface& surface, const Point3d& point, double u,
                                     double v) {
  const Point3d q = surface.eval(u, v);
  return std::sqrt((q[0] - point[0]) * (q[0] - point[0]) +
                   (q[1] - point[1]) * (q[1] - point[1]) +
                   (q[2] - point[2]) * (q[2] - point[2]));
}

// Largest coordinate magnitude of the defining net: the length scale of the
// patch, used to make the distance-based stopping rule absolute.
inline double nurbs_surface_net_magnitude(const NurbsSurface& surface) {
  double magnitude = 1.0;
  for (std::size_t i = 0; i < surface.nu(); ++i) {
    for (std::size_t j = 0; j < surface.nv(); ++j) {
      const Point3d p = surface.control(i, j);
      magnitude = std::max(magnitude, std::fabs(p[0]));
      magnitude = std::max(magnitude, std::fabs(p[1]));
      magnitude = std::max(magnitude, std::fabs(p[2]));
    }
  }
  return magnitude;
}

}  // namespace detail

// Returns the parameter pair of the nearest point of `surface` to `point`.
// `scale` and `tolerance` only make the early exit relative: the search stops
// as soon as the residual is within scale * tolerance, and otherwise descends
// to the accuracy floor of the distance-based rule.
inline Result<Point2d> nurbs_surface_nearest_point(const NurbsSurface& surface,
                                                   const Point3d& point, double scale,
                                                   double tolerance,
                                                   int max_iterations = 64) {
  if (!std::isfinite(scale) || !(scale > 0.0)) {
    return Error{Errc::tolerance_violation,
                 "NURBS nearest point: scale must be finite and positive"};
  }
  if (!std::isfinite(tolerance) || !(tolerance > 0.0)) {
    return Error{Errc::tolerance_violation,
                 "NURBS nearest point: tolerance must be finite and positive"};
  }
  if (!surface.is_valid()) {
    return Error{Errc::degenerate, "NURBS nearest point: surface is not valid"};
  }
  if (!std::isfinite(point[0]) || !std::isfinite(point[1]) || !std::isfinite(point[2])) {
    return Error{Errc::non_finite, "NURBS nearest point: point is not finite"};
  }

  const auto [u_low, u_high] = surface.domain_u();
  const auto [v_low, v_high] = surface.domain_v();
  const double target = scale * tolerance;
  const double distance_floor = 1e-14 * detail::nurbs_surface_net_magnitude(surface);
  const double span = std::max(u_high - u_low, v_high - v_low);

  const auto distance_at = [&](double uu, double vv) {
    return detail::nurbs_surface_distance(surface, point, uu, vv);
  };

  // One descent from a seed. Returns the minimizing parameters when the
  // descent reached a local minimum, and nothing when it stalled away from one.
  const auto solve_from = [&](double seed_u, double seed_v) -> std::optional<Point2d> {
    double u = std::clamp(seed_u, u_low, u_high);
    double v = std::clamp(seed_v, v_low, v_high);
    double best = distance_at(u, v);
    if (best <= target) return Point2d{u, v};
    int small_improvements = 0;
    for (int iteration = 0; iteration < max_iterations; ++iteration) {
      const Point3d q = surface.eval(u, v);
      const Vec3d residual{q[0] - point[0], q[1] - point[1], q[2] - point[2]};
      const Vec3d du = surface.du(u, v);
      const Vec3d dv = surface.dv(u, v);
      const double a = dot(du, du);
      const double b = dot(du, dv);
      const double c = dot(dv, dv);
      const double g_u = dot(du, residual);
      const double g_v = dot(dv, residual);
      const double lambda = 1e-12 * (a + c) + 1e-300;
      const double det = (a + lambda) * (c + lambda) - b * b;
      if (!(det > 0.0) || !std::isfinite(det)) return std::nullopt;
      double step_u = -((c + lambda) * g_u - b * g_v) / det;
      double step_v = -((a + lambda) * g_v - b * g_u) / det;
      // A step that points out of the domain clamps back onto the current
      // value, so no halving can improve it: freeze that component and keep
      // solving along the free one (the rule of nurbs_projection.hpp). The
      // flags are taken from the unhalved step, so the stall branch below sees
      // a corner/edge minimum rather than a merely short step.
      const bool pushed_out_u =
          std::clamp(u + step_u, u_low, u_high) == u && std::fabs(step_u) > 0.0;
      const bool pushed_out_v =
          std::clamp(v + step_v, v_low, v_high) == v && std::fabs(step_v) > 0.0;
      bool improved = false;
      for (int halving = 0; halving < 40; ++halving) {
        if (pushed_out_u) step_u = 0.0;
        if (pushed_out_v) step_v = 0.0;
        if (!(std::fabs(step_u) + std::fabs(step_v) > 0.0)) break;
        const double next_u = std::clamp(u + step_u, u_low, u_high);
        const double next_v = std::clamp(v + step_v, v_low, v_high);
        const double candidate = distance_at(next_u, next_v);
        if (candidate < best) {
          const double improvement = best - candidate;
          const double movement = std::fabs(next_u - u) + std::fabs(next_v - v);
          u = next_u;
          v = next_v;
          best = candidate;
          improved = true;
          if (best <= target) return Point2d{u, v};
          if (improvement < distance_floor) {
            if (++small_improvements >= 2) return Point2d{u, v};
          } else {
            small_improvements = 0;
          }
          // A step too short to buy any distance ends the descent at the
          // resolution of the parameter space (the radius-scale exit); as long
          // as the residual still improves, the loop keeps going.
          if (movement < 1e-12 * span && improvement < distance_floor) return Point2d{u, v};
          break;
        }
        step_u *= 0.5;
        step_v *= 0.5;
        if (!(std::fabs(step_u) + std::fabs(step_v) > 0.0)) break;
      }
      if (!improved) {
        // No step improved. The iterate is a constrained minimum when every
        // component that is free to move has a vanishing gradient: a corner
        // minimum, or a stationary point of the patch. Otherwise the descent
        // stalled away from a minimum and the caller must reseed.
        const double gradient_scale = 1e-12 * (best + std::sqrt(a) + std::sqrt(c) + 1.0);
        if (pushed_out_u && pushed_out_v) return Point2d{u, v};
        if ((pushed_out_u || std::fabs(g_u) <= gradient_scale) &&
            (pushed_out_v || std::fabs(g_v) <= gradient_scale)) {
          return Point2d{u, v};
        }
        return std::nullopt;
      }
    }
    return Point2d{u, v};
  };

  if (const std::optional<Point2d> uv = solve_from(u_low, v_low)) return *uv;

  // Reseed from a coarse grid and descend again. The interior grid runs first:
  // a seed clamped onto the boundary can stall, which is exactly the situation
  // of a loop along a patch edge.
  constexpr int kGridSteps = 8;
  const auto best_grid_seed = [&](bool interior_only) -> std::optional<Point2d> {
    const int first = interior_only ? 1 : 0;
    const int last = interior_only ? kGridSteps - 1 : kGridSteps;
    double best = std::numeric_limits<double>::infinity();
    Point2d seed{u_low, v_low};
    for (int i = first; i <= last; ++i) {
      const double u = u_low + (u_high - u_low) * static_cast<double>(i) / kGridSteps;
      for (int j = first; j <= last; ++j) {
        const double v = v_low + (v_high - v_low) * static_cast<double>(j) / kGridSteps;
        const double candidate = distance_at(u, v);
        if (candidate < best) {
          best = candidate;
          seed = Point2d{u, v};
        }
      }
    }
    if (!std::isfinite(best)) return std::nullopt;
    return seed;
  };

  if (const std::optional<Point2d> seed = best_grid_seed(true)) {
    if (const std::optional<Point2d> uv = solve_from((*seed)[0], (*seed)[1])) return *uv;
  }
  if (const std::optional<Point2d> seed = best_grid_seed(false)) {
    if (const std::optional<Point2d> uv = solve_from((*seed)[0], (*seed)[1])) return *uv;
  }
  return Error{Errc::unsupported, "NURBS nearest point did not converge"};
}

}  // namespace v1
}  // namespace geom
