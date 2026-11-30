#pragma once

// Point inversion on a tensor-product NURBS surface: given a 3D point, find
// the parameter pair (u, v) whose surface value is closest to it. This is the
// NURBS counterpart of the analytic inverses in <geom/brep/face_uv.hpp>.
//
// The primary iteration is a damped Gauss-Newton solve on the residual
// r(u, v) = S(u, v) - point. The Jacobian columns are du and dv; the step
// solves the regularized normal equations (J^T J + lambda I) d = -J^T r with
// lambda = 1e-12 * (|du|^2 + |dv|^2), and is halved until the residual strictly
// decreases. The iterate is clamped to the parameter domain every step, so the
// inversion never leaves the patch.
//
// A far seed can leave Gauss-Newton in a flat spot where the tangent plane no
// longer contains the direction of the target (a corner of a strongly curved
// patch is the usual case). When the local solve stalls the classifier falls
// back to a coarse grid over the domain, keeps the best sample as a new seed,
// and solves again. The fallback only runs when the local solve fails, so the
// common case (a seed from the previous loop sample) stays one short solve.
//
// Convergence is |r| <= scale * tolerance. `scale` is a length that makes
// `tolerance` relative: callers pass the model scale (bounding box diagonal, or
// 1 + |u domain| + |v domain| for a patch). A point that is not on the surface
// leaves a non-vanishing residual, so both solves stall and the classifier
// reports `Errc::unsupported` rather than returning a projection onto the
// closest boundary point.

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

inline Result<Point2d> nurbs_project_point(const NurbsSurface& surface, const Point3d& point,
                                           const Point2d& guess, double scale, double tolerance,
                                           int max_iterations = 32) {
  if (!std::isfinite(scale) || !(scale > 0.0)) {
    return Error{Errc::tolerance_violation, "NURBS projection: scale must be finite and positive"};
  }
  if (!std::isfinite(tolerance) || !(tolerance > 0.0)) {
    return Error{Errc::tolerance_violation,
                 "NURBS projection: tolerance must be finite and positive"};
  }
  if (!surface.is_valid()) {
    return Error{Errc::degenerate, "NURBS projection: surface is not valid"};
  }
  if (!std::isfinite(point[0]) || !std::isfinite(point[1]) || !std::isfinite(point[2])) {
    return Error{Errc::non_finite, "NURBS projection: point is not finite"};
  }

  const auto [u_low, u_high] = surface.domain_u();
  const auto [v_low, v_high] = surface.domain_v();
  const double target = scale * tolerance;

  const auto residual_at = [&surface, &point](double uu, double vv) {
    const Point3d current = surface.eval(uu, vv);
    return Vec3d{current[0] - point[0], current[1] - point[1], current[2] - point[2]};
  };

  // Returns the converged parameter pair, or nothing when the local iteration
  // stalls (a non-vanishing residual or a degenerate normal matrix).
  const auto solve_from = [&](double seed_u, double seed_v) -> std::optional<Point2d> {
    double u = std::clamp(seed_u, u_low, u_high);
    double v = std::clamp(seed_v, v_low, v_high);
    if (dot(residual_at(u, v), residual_at(u, v)) <= target * target) return Point2d{u, v};
    for (int iteration = 0; iteration < max_iterations; ++iteration) {
      const Vec3d residual = residual_at(u, v);
      const double error2 = dot(residual, residual);
      if (std::sqrt(error2) <= target) return Point2d{u, v};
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
      bool improved = false;
      for (int halving = 0; halving < 40; ++halving) {
        // At a domain boundary a step that points outwards clamps back onto the
        // current point, so no halving can ever improve; freeze the trapped
        // component and keep solving along the free one. Without this, a sample
        // that projects onto the patch boundary stalls and falls through to the
        // expensive grid restart.
        if (std::clamp(u + step_u, u_low, u_high) == u && std::fabs(step_u) > 0.0) step_u = 0.0;
        if (std::clamp(v + step_v, v_low, v_high) == v && std::fabs(step_v) > 0.0) step_v = 0.0;
        if (!(std::fabs(step_u) + std::fabs(step_v) > 0.0)) return std::nullopt;
        const double next_u = std::clamp(u + step_u, u_low, u_high);
        const double next_v = std::clamp(v + step_v, v_low, v_high);
        const Vec3d candidate = residual_at(next_u, next_v);
        if (dot(candidate, candidate) < error2) {
          u = next_u;
          v = next_v;
          improved = true;
          break;
        }
        step_u *= 0.5;
        step_v *= 0.5;
        if (!(std::fabs(step_u) + std::fabs(step_v) > 0.0)) break;
      }
      if (!improved) return std::nullopt;
    }
    if (dot(residual_at(u, v), residual_at(u, v)) <= target * target) return Point2d{u, v};
    return std::nullopt;
  };

  if (const std::optional<Point2d> uv = solve_from(guess[0], guess[1])) return *uv;

  // Coarse restart: pick the best sample on a small grid, then solve again. A
  // seed clamped onto a domain boundary can stall the damped step, which is the
  // situation a loop that runs along a patch edge creates, so the interior grid
  // is tried before the grid that includes the four boundary lines.
  constexpr int kGridSteps = 8;
  const auto best_grid_seed = [&](bool interior_only, Point2d& seed) {
    const int first = interior_only ? 1 : 0;
    const int last = interior_only ? kGridSteps - 1 : kGridSteps;
    double best_error = std::numeric_limits<double>::infinity();
    for (int i = first; i <= last; ++i) {
      const double u = u_low + (u_high - u_low) * static_cast<double>(i) / kGridSteps;
      for (int j = first; j <= last; ++j) {
        const double v = v_low + (v_high - v_low) * static_cast<double>(j) / kGridSteps;
        const Vec3d residual = residual_at(u, v);
        const double error2 = dot(residual, residual);
        if (error2 < best_error) {
          best_error = error2;
          seed = Point2d{u, v};
        }
      }
    }
    return std::isfinite(best_error);
  };

  Point2d seed{0.0, 0.0};
  if (best_grid_seed(true, seed)) {
    if (const std::optional<Point2d> uv = solve_from(seed[0], seed[1])) return *uv;
  }
  if (best_grid_seed(false, seed)) {
    if (const std::optional<Point2d> uv = solve_from(seed[0], seed[1])) return *uv;
  }
  return Error{Errc::unsupported, "NURBS projection did not converge"};
}

}  // namespace v1
}  // namespace geom
