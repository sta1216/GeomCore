#pragma once

// Mixed line/arc section loops (M4d-3).
//
// `Polygon2d` is straight-only. A section whose edges mix straight runs and
// circular arcs (a capsule, a rounded square, a slot) is described here by one
// closed loop of `ProfileSegment`s. The area is exact for both kinds of edge:
// straight edges contribute the trapezoid term of Green's theorem, arcs the
// closed-form circular segment.
//
// The loop is not re-ordered: `segments[0].start` is the first vertex, and the
// caller's order defines the correspondence used by lofting.

#include <geom/cgeom/polygon2.hpp>
#include <geom/core/error.hpp>
#include <geom/core/result.hpp>
#include <geom/curves/nurbs_curve.hpp>
#include <geom/primitives/point.hpp>

#include <array>
#include <cmath>
#include <cstddef>
#include <string_view>
#include <vector>

namespace geom {
inline namespace v1 {

struct ProfileSegment {
  // Straight: from `start` to `end`. Arc: the circle `center`/`radius` from the
  // azimuth of `start` to the azimuth of `end`, running through the signed
  // sweep `arc_sweep` (0 < |arc_sweep| <= 2*pi - 1e-12). NURBS: `curve`
  // traversed over its full domain in increasing parameter, from `start` to
  // `end`; the control points' x and y are used, z is ignored.
  Point2d start;
  Point2d end;
  bool is_arc = false;
  Point2d center;
  double radius = 0.0;
  double arc_sweep = 0.0;
  bool is_nurbs = false;
  NurbsCurve curve;
};

struct CurvedProfile2d {
  std::vector<ProfileSegment> segments;  // closed: last end == first start
  bool reversed_ok = false;              // winding is normalized by consumers
};

namespace curved_profile_detail {

inline double extent_of(const CurvedProfile2d& profile) noexcept {
  double min_x = 0.0;
  double max_x = 0.0;
  double min_y = 0.0;
  double max_y = 0.0;
  bool first = true;
  for (const ProfileSegment& segment : profile.segments) {
    for (const Point2d& p : {segment.start, segment.end}) {
      if (!(std::isfinite(p[0]) && std::isfinite(p[1]))) continue;
      if (first) {
        min_x = max_x = p[0];
        min_y = max_y = p[1];
        first = false;
        continue;
      }
      if (p[0] < min_x) min_x = p[0];
      if (p[0] > max_x) max_x = p[0];
      if (p[1] < min_y) min_y = p[1];
      if (p[1] > max_y) max_y = p[1];
    }
  }
  const double dx = max_x - min_x;
  const double dy = max_y - min_y;
  const double extent = std::sqrt(dx * dx + dy * dy);
  return extent > 0.0 ? extent : 1.0;
}

inline bool finite_point(const Point2d& p) noexcept {
  return std::isfinite(p[0]) && std::isfinite(p[1]);
}

// Gauss-Legendre quadrature of the Green integrand 2 * d(area) / dt over one
// knot span. Seven points per evaluation; the caller decides on splitting.
constexpr std::array<double, 4> kNurbsGaussNodes{{0.0, 0.4058451513773972,
                                                 0.7415311855993945,
                                                 0.9491079123427585}};
constexpr std::array<double, 4> kNurbsGaussWeights{{0.4179591836734694,
                                                    0.3818300505051189,
                                                    0.2797053914892766,
                                                    0.1294849661688697}};

inline double nurbs_green_span(const NurbsCurve& curve, double a, double b) noexcept {
  const double middle = 0.5 * (a + b);
  const double half = 0.5 * (b - a);
  double sum = 0.0;
  for (std::size_t k = 0; k < kNurbsGaussNodes.size(); ++k) {
    const double offset = kNurbsGaussNodes[k] * half;
    for (int side = -1; side <= 1; side += 2) {
      if (k == 0u && side > 0) continue;
      const double t = middle + static_cast<double>(side) * offset;
      const Point3d p = curve.eval(t);
      const Vec3d d = curve.derivative(t);
      sum += kNurbsGaussWeights[k] * (p[0] * d[1] - p[1] * d[0]);
    }
  }
  return sum * half;
}

inline double nurbs_green_span_adaptive(const NurbsCurve& curve, double a, double b,
                                        int depth) noexcept {
  const double whole = nurbs_green_span(curve, a, b);
  const double middle = 0.5 * (a + b);
  const double split =
      nurbs_green_span(curve, a, middle) + nurbs_green_span(curve, middle, b);
  const double scale = std::fabs(split) > 1.0 ? std::fabs(split) : 1.0;
  if (depth >= 12 || std::fabs(whole - split) <= 1e-13 * scale) return split;
  return nurbs_green_span_adaptive(curve, a, middle, depth + 1) +
         nurbs_green_span_adaptive(curve, middle, b, depth + 1);
}

// Integral of `x * y' - y * x'` over the curve's whole domain, i.e. twice the
// signed area the curve encloses together with the chord that closes it.
inline double nurbs_green_term(const NurbsCurve& curve) noexcept {
  if (!curve.is_valid()) return 0.0;
  const std::vector<double>& knots = curve.knots();
  const std::size_t p = static_cast<std::size_t>(curve.degree());
  double total = 0.0;
  for (std::size_t i = p; i + 1u < knots.size() - p; ++i) {
    const double lo = knots[i];
    const double hi = knots[i + 1u];
    if (!(hi > lo)) continue;
    total += nurbs_green_span_adaptive(curve, lo, hi, 0);
  }
  return total;
}

}  // namespace curved_profile_detail

// Structural validation. Every segment must be finite, contiguous with the next
// one (last end == first start), and an arc must name a real circle whose two
// endpoints lie on it.
inline Result<void> validate_curved_profile(const CurvedProfile2d& profile) noexcept {
  // A loop of one closed NURBS curve is a legal section; every other loop needs
  // at least three segments to enclose an area.
  const bool single_closed_curve = profile.segments.size() == 1u &&
                                   profile.segments[0].is_nurbs &&
                                   !profile.segments[0].is_arc;
  if (profile.segments.size() < 3u && !single_closed_curve) {
    return Error{Errc::degenerate, "curved_profile: section loop is not closed"};
  }
  const double extent = curved_profile_detail::extent_of(profile);
  const double closure = 1e-12 * extent;
  const double two_pi = 2.0 * std::acos(-1.0);

  for (std::size_t i = 0; i < profile.segments.size(); ++i) {
    const ProfileSegment& segment = profile.segments[i];
    const ProfileSegment& next = profile.segments[(i + 1u) % profile.segments.size()];
    if (!curved_profile_detail::finite_point(segment.start) ||
        !curved_profile_detail::finite_point(segment.end)) {
      return Error{Errc::non_finite, "curved_profile: section coordinate is not finite"};
    }
    if (segment.is_nurbs) {
      if (segment.is_arc || !segment.curve.is_valid()) {
        return Error{Errc::degenerate,
                     "curved_profile: section curve is not a valid NURBS curve"};
      }
      const auto [t0, t1] = segment.curve.domain();
      const Point3d first = segment.curve.eval(t0);
      const Point3d last = segment.curve.eval(t1);
      const double on_curve = 1e-9 * extent;
      const double start_x = first[0] - segment.start[0];
      const double start_y = first[1] - segment.start[1];
      const double end_x = last[0] - segment.end[0];
      const double end_y = last[1] - segment.end[1];
      if (std::sqrt(start_x * start_x + start_y * start_y) > on_curve ||
          std::sqrt(end_x * end_x + end_y * end_y) > on_curve) {
        return Error{Errc::degenerate,
                     "curved_profile: section curve does not match its endpoints"};
      }
    } else if (!segment.is_arc) {
      const double dx = segment.end[0] - segment.start[0];
      const double dy = segment.end[1] - segment.start[1];
      if (std::sqrt(dx * dx + dy * dy) <= closure) {
        return Error{Errc::degenerate, "curved_profile: section loop is not closed"};
      }
    } else {
      if (!curved_profile_detail::finite_point(segment.center) ||
          !(std::isfinite(segment.radius) && std::isfinite(segment.arc_sweep))) {
        return Error{Errc::degenerate, "curved_profile: section arc is degenerate"};
      }
      if (!(segment.radius > 0.0) || !(std::fabs(segment.arc_sweep) > 0.0) ||
          !(std::fabs(segment.arc_sweep) <= two_pi - 1e-12)) {
        return Error{Errc::degenerate, "curved_profile: section arc is degenerate"};
      }
      const double on_circle = 1e-9 * segment.radius;
      for (const Point2d& p : {segment.start, segment.end}) {
        const double dx = p[0] - segment.center[0];
        const double dy = p[1] - segment.center[1];
        if (std::fabs(std::sqrt(dx * dx + dy * dy) - segment.radius) > on_circle) {
          return Error{Errc::degenerate, "curved_profile: section arc is degenerate"};
        }
      }
    }
    const double gap_x = next.start[0] - segment.end[0];
    const double gap_y = next.start[1] - segment.end[1];
    if (std::sqrt(gap_x * gap_x + gap_y * gap_y) > closure) {
      return Error{Errc::degenerate, "curved_profile: section loop is not closed"};
    }
  }
  return Result<void>{};
}

// Absolute enclosed area. Green's theorem: 1/2 * sum over segments of the
// trapezoid term (straight) or of `c_x * dy - c_y * dx + r^2 * sweep` (arc),
// where the arc term follows from integrating the circle chart around `center`.
inline double curved_profile_area(const CurvedProfile2d& profile) noexcept {
  long double total = 0.0L;
  for (const ProfileSegment& segment : profile.segments) {
    const long double x0 = segment.start[0];
    const long double y0 = segment.start[1];
    const long double x1 = segment.end[0];
    const long double y1 = segment.end[1];
    if (segment.is_nurbs) {
      total += curved_profile_detail::nurbs_green_term(segment.curve);
    } else if (!segment.is_arc) {
      total += x0 * y1 - x1 * y0;
    } else {
      const long double cx = segment.center[0];
      const long double cy = segment.center[1];
      const long double r = segment.radius;
      total += cx * (y1 - y0) - cy * (x1 - x0) + r * r * segment.arc_sweep;
    }
  }
  const long double half = 0.5L * total;
  return static_cast<double>(half < 0.0L ? -half : half);
}

// One straight segment per outer-ring edge. Holes are not part of an M4d-3
// section; only the first ring is read.
inline CurvedProfile2d curved_profile_from_polygon2(const Polygon2d& polygon) {
  CurvedProfile2d profile;
  if (polygon.ring_count() == 0u) return profile;
  const std::span<const Point2d> ring = polygon.ring(0u);
  profile.segments.reserve(ring.size());
  for (std::size_t i = 0; i < ring.size(); ++i) {
    ProfileSegment segment;
    segment.start = ring[i];
    segment.end = ring[(i + 1u) % ring.size()];
    profile.segments.push_back(segment);
  }
  return profile;
}

}  // namespace v1
}  // namespace geom
