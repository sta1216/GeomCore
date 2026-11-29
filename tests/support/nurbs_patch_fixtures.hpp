#pragma once

// Shared fixtures for the M4d-3 NURBS surface tests. Everything here is test
// scaffolding: the library never depends on this header.

#include <geom/cgeom/curved_profile2.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/core/error.hpp>

#include <cmath>
#include <vector>

namespace nurbs_fixtures {

using geom::CurvedProfile2d;
using geom::Point2d;
using geom::Polygon2d;
using geom::ProfileSegment;

// Axis-aligned square [0, side] x [0, side], counter-clockwise, one ring.
inline Polygon2d square_profile2d(double side) {
  Polygon2d polygon;
  polygon.vertices = {Point2d{0.0, 0.0}, Point2d{side, 0.0}, Point2d{side, side},
                      Point2d{0.0, side}};
  polygon.ring_starts = {0u, 4u};
  return polygon;
}

inline ProfileSegment line_segment(Point2d start, Point2d end) {
  return ProfileSegment{start, end, false, Point2d{0.0, 0.0}, 0.0, 0.0};
}

inline ProfileSegment arc_segment(Point2d start, Point2d end, Point2d center, double radius,
                                  double sweep) {
  return ProfileSegment{start, end, true, center, radius, sweep};
}

// Rectangle of w x h with two half-circle caps of radius h/2, counter-clockwise.
// Area = w*h + pi*(h/2)^2.
inline CurvedProfile2d capsule_profile(double w, double h) {
  const double r = 0.5 * h;
  CurvedProfile2d profile;
  profile.segments.push_back(line_segment(Point2d{0.0, 0.0}, Point2d{w, 0.0}));
  profile.segments.push_back(arc_segment(Point2d{w, 0.0}, Point2d{w, h}, Point2d{w, r}, r,
                                         std::acos(-1.0)));
  profile.segments.push_back(line_segment(Point2d{w, h}, Point2d{0.0, h}));
  profile.segments.push_back(arc_segment(Point2d{0.0, h}, Point2d{0.0, 0.0}, Point2d{0.0, r}, r,
                                         std::acos(-1.0)));
  return profile;
}

// Square of side a with four quarter-circle corners of radius r, counter-clockwise.
// Area = a^2 - (4 - pi)*r^2.
inline CurvedProfile2d rounded_square_profile(double a, double r) {
  const double pi = std::acos(-1.0);
  CurvedProfile2d profile;
  profile.segments.push_back(line_segment(Point2d{r, 0.0}, Point2d{a - r, 0.0}));
  profile.segments.push_back(arc_segment(Point2d{a - r, 0.0}, Point2d{a, r}, Point2d{a - r, r}, r,
                                        0.5 * pi));
  profile.segments.push_back(line_segment(Point2d{a, r}, Point2d{a, a - r}));
  profile.segments.push_back(arc_segment(Point2d{a, a - r}, Point2d{a - r, a}, Point2d{a - r, a - r},
                                         r, 0.5 * pi));
  profile.segments.push_back(line_segment(Point2d{a - r, a}, Point2d{r, a}));
  profile.segments.push_back(arc_segment(Point2d{r, a}, Point2d{0.0, a - r}, Point2d{r, a - r}, r,
                                        0.5 * pi));
  profile.segments.push_back(line_segment(Point2d{0.0, a - r}, Point2d{0.0, r}));
  profile.segments.push_back(arc_segment(Point2d{0.0, r}, Point2d{r, 0.0}, Point2d{r, r}, r,
                                        0.5 * pi));
  return profile;
}

// Mirror across the y axis and walk the loop backwards: same shape, opposite
// orientation. Mirroring reverses each arc's traversal, and reversing the loop
// order reverses it again, so the signed sweep is unchanged.
inline CurvedProfile2d mirrored_profile(const CurvedProfile2d& profile) {
  CurvedProfile2d mirrored;
  const std::size_t n = profile.segments.size();
  mirrored.segments.reserve(n);
  for (std::size_t i = 0; i < n; ++i) {
    const ProfileSegment& source = profile.segments[n - 1 - i];
    ProfileSegment segment;
    segment.start = Point2d{-source.end[0], source.end[1]};
    segment.end = Point2d{-source.start[0], source.start[1]};
    segment.is_arc = source.is_arc;
    segment.center = Point2d{-source.center[0], source.center[1]};
    segment.radius = source.radius;
    segment.arc_sweep = source.arc_sweep;
    mirrored.segments.push_back(segment);
  }
  return mirrored;
}

}  // namespace nurbs_fixtures
