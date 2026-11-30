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
#include <geom/primitives/point.hpp>

#include <cmath>
#include <cstddef>
#include <vector>

namespace geom {
inline namespace v1 {

struct ProfileSegment {
  // Straight: from `start` to `end`. Arc: the circle `center`/`radius` from the
  // azimuth of `start` to the azimuth of `end`, running through the signed
  // sweep `arc_sweep` (0 < |arc_sweep| <= 2*pi - 1e-12).
  Point2d start;
  Point2d end;
  bool is_arc = false;
  Point2d center;
  double radius = 0.0;
  double arc_sweep = 0.0;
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

}  // namespace curved_profile_detail

// Structural validation. Every segment must be finite, contiguous with the next
// one (last end == first start), and an arc must name a real circle whose two
// endpoints lie on it.
inline Result<void> validate_curved_profile(const CurvedProfile2d& profile) noexcept {
  if (profile.segments.size() < 3u) {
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
    if (!segment.is_arc) {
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
    if (!segment.is_arc) {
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
