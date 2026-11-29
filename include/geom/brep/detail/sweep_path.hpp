#pragma once

// Path sampling and frame propagation for `sweep_profile`.
//
// `sweep_stations` picks the path parameters the sweep stands on: the polyline
// through them deviates from the true path by at most `facet_tolerance` at every
// interval midpoint's chord, no interval turns more than `kMaxStationTurn` away
// from its predecessor, and no interval hides a degenerate tangent. The station
// list is a pure function of the path and the two tolerances.
//
// `sweep_sections` pairs each station with a rotation-minimizing frame: the
// double-reflection method transports the first station's basis along the path
// instead of re-deriving a basis from a fixed world axis, so a circular profile
// stays circular and the pipe does not spin around its own tangent.
//
// Errors, in check order:
//   - a path that is not valid, or whose domain is empty -> Errc::degenerate
//     "sweep_profile: path is degenerate";
//   - endpoints closer than `tolerance` -> Errc::degenerate
//     "sweep_profile: path endpoints must be farther apart than the tolerance";
//   - a zero or non-finite tangent at a station or an interval midpoint ->
//     Errc::degenerate "sweep_profile: path tangent is degenerate";
//   - a path that needs more than `kMaxSweepStations` stations (or a bisection
//     deeper than `kMaxStationDepth`) -> Errc::unsupported
//     "sweep_profile: path needs more stations than the cap allows";
//   - adjacent stations closer than `tolerance` -> Errc::degenerate
//     "sweep_profile: facet tolerance is too small for the model tolerance".

#include <cmath>
#include <cstddef>
#include <vector>

#include <geom/brep/plane_frame.hpp>
#include <geom/core/result.hpp>
#include <geom/curves/nurbs_curve.hpp>
#include <geom/primitives/point.hpp>
#include <geom/primitives/vec.hpp>

namespace geom {
inline namespace v1 {
namespace detail {

// The largest angle, in radians, a station interval may turn through. A larger
// turn means the chord-height test alone is not resolving the path, so another
// bisection is forced; this is what keeps a cusp from slipping between stations.
inline constexpr double kMaxStationTurn = 0.78539816339744831;  // 45 degrees

// Bisection depth cap. 2^24 intervals is far more than any printable pipe needs
// and still bounds the recursion.
inline constexpr int kMaxStationDepth = 24;

// Station-count cap, checked independently of the depth cap.
inline constexpr std::size_t kMaxSweepStations = 65537u;

struct SectionFrame {
  Point3d origin{};
  Vec3d u{};
  Vec3d v{};
  Vec3d normal{};
};

namespace sweep_path_detail {

inline bool non_degenerate(const Vec3d& v) noexcept {
  return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]) &&
         norm2(v) > 0.0;
}

// Angle between two unit vectors, clamped so rounding cannot produce NaN.
inline double turn_angle(const Vec3d& a, const Vec3d& b) noexcept {
  const double c = dot(a, b) / (norm2(a) * norm2(b));
  return std::atan2(norm2(cross(a, b)) / (norm2(a) * norm2(b)), c);
}

inline Result<void> split_interval(const NurbsCurve& path, double ua, double ub,
                                   int depth, double facet_tolerance,
                                   double tolerance, std::vector<double>& out) {
  if (depth > kMaxStationDepth) {
    return Error{Errc::unsupported,
                 "sweep_profile: path needs more stations than the cap allows"};
  }

  const Point3d pa = path.eval(ua);
  const Point3d pb = path.eval(ub);
  if (norm2(pb - pa) <= tolerance) {
    return Error{Errc::degenerate,
                 "sweep_profile: facet tolerance is too small for the model tolerance"};
  }

  const double mid = 0.5 * (ua + ub);
  const Point3d pm = path.eval(mid);
  const Vec3d ta = path.derivative(ua);
  const Vec3d tm = path.derivative(mid);
  const Vec3d tb = path.derivative(ub);
  if (!non_degenerate(tm)) {
    return Error{Errc::degenerate, "sweep_profile: path tangent is degenerate"};
  }

  // Chord height at the midpoint: distance from the true midpoint to the chord
  // midpoint. This is the only deviation measure the station list depends on.
  const Point3d chord_mid{0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1]),
                          0.5 * (pa[2] + pb[2])};
  const bool too_far = norm2(pm - chord_mid) > facet_tolerance;
  const bool too_sharp =
      turn_angle(ta, tm) > kMaxStationTurn + 1e-12 ||
      turn_angle(tm, tb) > kMaxStationTurn + 1e-12;
  if (too_far || too_sharp) {
    Result<void> left = split_interval(path, ua, mid, depth + 1, facet_tolerance,
                                       tolerance, out);
    if (!left) return left;
    return split_interval(path, mid, ub, depth + 1, facet_tolerance, tolerance, out);
  }

  out.push_back(ub);
  return Result<void>{};
}

}  // namespace sweep_path_detail

inline Result<std::vector<double>> sweep_stations(const NurbsCurve& path,
                                                 double facet_tolerance,
                                                 double tolerance) noexcept {
  if (!path.is_valid()) {
    return Error{Errc::degenerate, "sweep_profile: path is degenerate"};
  }
  const auto [first, last] = path.domain();
  if (!(first < last) || !std::isfinite(first) || !std::isfinite(last)) {
    return Error{Errc::degenerate, "sweep_profile: path is degenerate"};
  }

  const Point3d start = path.eval(first);
  const Point3d end = path.eval(last);
  if (norm2(end - start) <= tolerance) {
    return Error{Errc::degenerate,
                 "sweep_profile: path endpoints must be farther apart than the tolerance"};
  }
  if (!sweep_path_detail::non_degenerate(path.derivative(first)) ||
      !sweep_path_detail::non_degenerate(path.derivative(last))) {
    return Error{Errc::degenerate, "sweep_profile: path tangent is degenerate"};
  }

  std::vector<double> stations;
  stations.reserve(16u);
  stations.push_back(first);
  const Result<void> split = sweep_path_detail::split_interval(
      path, first, last, 0, facet_tolerance, tolerance, stations);
  if (!split) return split.error();
  if (stations.size() > kMaxSweepStations) {
    return Error{Errc::unsupported,
                 "sweep_profile: path needs more stations than the cap allows"};
  }
  return stations;
}

inline Result<std::vector<SectionFrame>> sweep_sections(const NurbsCurve& path,
                                                       double facet_tolerance,
                                                       double tolerance) noexcept {
  const Result<std::vector<double>> stations =
      sweep_stations(path, facet_tolerance, tolerance);
  if (!stations) return stations.error();

  std::vector<SectionFrame> sections;
  sections.reserve(stations.value().size());

  SectionFrame first{};
  first.origin = path.eval(stations.value().front());
  first.normal = path.derivative(stations.value().front());
  const double first_length = norm2(first.normal);
  if (!(first_length > 0.0) || !std::isfinite(first_length)) {
    return Error{Errc::degenerate, "sweep_profile: path tangent is degenerate"};
  }
  first.normal = Vec3d{first.normal[0] / first_length, first.normal[1] / first_length,
                       first.normal[2] / first_length};
  plane_frame_basis(first.normal, first.u, first.v);
  sections.push_back(first);

  for (std::size_t i = 1; i < stations.value().size(); ++i) {
    const SectionFrame& previous = sections.back();
    SectionFrame next{};
    next.origin = path.eval(stations.value()[i]);
    const Vec3d tangent = path.derivative(stations.value()[i]);
    const double length = norm2(tangent);
    if (!(length > 0.0) || !std::isfinite(length)) {
      return Error{Errc::degenerate, "sweep_profile: path tangent is degenerate"};
    }
    next.normal = Vec3d{tangent[0] / length, tangent[1] / length, tangent[2] / length};

    // Double reflection: reflect u and t across the plane bisecting the segment
    // between the two origins, then reflect the result across the plane bisecting
    // the two tangents. The u axis follows the path with minimal rotation.
    const Vec3d step = next.origin - previous.origin;
    const double step_squared = dot(step, step);
    if (!(step_squared > 0.0)) {
      return Error{Errc::degenerate,
                   "sweep_profile: facet tolerance is too small for the model tolerance"};
    }
    const Vec3d reflected_u =
        previous.u - step * (2.0 / step_squared) * dot(step, previous.u);
    const Vec3d reflected_t =
        previous.normal - step * (2.0 / step_squared) * dot(step, previous.normal);
    const Vec3d turn = next.normal - reflected_t;
    const double turn_squared = dot(turn, turn);
    Vec3d u = reflected_u;
    if (turn_squared > 0.0) {
      u = reflected_u - turn * (2.0 / turn_squared) * dot(turn, reflected_u);
    }
    // Re-orthogonalize against the exact tangent so rounding cannot accumulate.
    u = u - next.normal * dot(u, next.normal);
    const double u_length = norm2(u);
    if (!(u_length > 0.0) || !std::isfinite(u_length)) {
      return Error{Errc::degenerate, "sweep_profile: path tangent is degenerate"};
    }
    next.u = Vec3d{u[0] / u_length, u[1] / u_length, u[2] / u_length};
    next.v = cross(next.normal, next.u);
    sections.push_back(next);
  }
  return sections;
}

}  // namespace detail
}  // namespace v1
}  // namespace geom
