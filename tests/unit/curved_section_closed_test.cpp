#include <doctest/doctest.h>

#include <geom/brep/curved_section.hpp>
#include <geom/brep/detail/curved_volume.hpp>
#include <geom/brep/primitives.hpp>
#include <geom/brep/tessellate.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/validate.hpp>
#include <geom/cgeom/curved_profile2.hpp>
#include <geom/core/error.hpp>
#include <geom/core/result.hpp>
#include <geom/curves/nurbs_curve.hpp>
#include <geom/primitives/point.hpp>
#include <geom/surfaces/plane.hpp>

#include <cmath>
#include <cstddef>
#include <numbers>
#include <string_view>
#include <variant>
#include <vector>

namespace {

using geom::Brep;
using geom::CurvedProfile2d;
using geom::NurbsCurve;
using geom::Plane3;
using geom::Point2d;
using geom::Point3d;
using geom::Vec3d;

constexpr double kTolerance = 1e-7;
constexpr double kVolumeGap = 1e-6;

Plane3 section_plane() { return Plane3{Vec3d{0.0, 0.0, 1.0}, 0.0}; }

// The exact rational quadratic full circle: four 90 degree arcs. The odd control
// points sit on the tangent intersection (radius sqrt(2)) with weight sqrt(2)/2,
// so the curve bulges to radius 1 at every arc midpoint. Knots 0..4 with
// multiplicity three at the seam; the first and last control points coincide, so
// the curve is closed.
NurbsCurve closed_rational_circle(double radius, bool clockwise) {
  const double half_sqrt_two = std::sqrt(0.5);
  std::vector<Point3d> controls;
  std::vector<double> weights;
  for (int step = 0; step <= 8; ++step) {
    const double angle =
        (clockwise ? -1.0 : 1.0) * std::numbers::pi * 0.25 * static_cast<double>(step);
    const double reach = step % 2 == 0 ? radius : radius * std::sqrt(2.0);
    controls.push_back(Point3d{reach * std::cos(angle), reach * std::sin(angle), 0.0});
    weights.push_back(step % 2 == 0 ? 1.0 : half_sqrt_two);
  }
  const std::vector<double> knots{0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0};
  return NurbsCurve(2, knots, controls, weights);
}

// A closed degree-1 polyline around a circle: `segments` straight spans, clamped
// at both ends of the parameter range.
NurbsCurve closed_polyline_circle(double radius, int segments) {
  std::vector<Point3d> controls;
  for (int i = 0; i <= segments; ++i) {
    const double angle =
        2.0 * std::numbers::pi * static_cast<double>(i) / static_cast<double>(segments);
    controls.push_back(Point3d{radius * std::cos(angle), radius * std::sin(angle), 0.0});
  }
  const auto n = static_cast<double>(segments);
  std::vector<double> knots{0.0, 0.0};
  for (int i = 1; i < segments; ++i) knots.push_back(static_cast<double>(i));
  knots.push_back(n);
  knots.push_back(n);
  std::vector<double> weights(controls.size(), 1.0);
  return NurbsCurve(1, knots, controls, weights);
}

CurvedProfile2d one_segment_profile(const NurbsCurve& curve, Point2d start, Point2d end) {
  CurvedProfile2d profile;
  geom::ProfileSegment segment{};
  segment.start = start;
  segment.end = end;
  segment.is_nurbs = true;
  segment.curve = curve;
  profile.segments.push_back(segment);
  return profile;
}

double solid_volume(const Brep& brep, double tolerance = kTolerance) {
  const geom::Result<double> volume =
      geom::detail::curved_solid_volume(brep, brep.solid_ids().front(), tolerance);
  REQUIRE(volume.has_value());
  return volume.value();
}

double relative_gap(double actual, double expected) {
  return std::fabs(actual - expected) / std::fabs(expected);
}

}  // namespace

TEST_CASE("closed NURBS section: a rational circle extrudes to a prism") {
  constexpr double kRadius = 1.0;
  constexpr double kHeight = 2.0;
  const NurbsCurve circle = closed_rational_circle(kRadius, false);
  const CurvedProfile2d profile = one_segment_profile(
      circle, Point2d{kRadius, 0.0}, Point2d{kRadius, 0.0});

  const geom::Result<Brep> solid =
      geom::extrude_curved_profile(section_plane(), profile, kHeight, kTolerance);
  REQUIRE(solid.has_value());
  CHECK(geom::validate_topology(solid.value()).ok());

  // Four split arcs become four wall patches; the two caps keep the section
  // plane, so 6 faces in total.
  CHECK(solid.value().face_count() == 6u);
  CHECK(solid.value().edge_count() == 12u);

  const double expected = std::numbers::pi * kRadius * kRadius * kHeight;
  CHECK(relative_gap(solid_volume(solid.value()), expected) <= kVolumeGap);
}

TEST_CASE("closed NURBS section: a polyline circle keeps its polygon volume") {
  constexpr double kRadius = 1.5;
  constexpr double kHeight = 1.0;
  constexpr int kSegments = 8;
  const NurbsCurve circle = closed_polyline_circle(kRadius, kSegments);
  const CurvedProfile2d profile = one_segment_profile(
      circle, Point2d{kRadius, 0.0}, Point2d{kRadius, 0.0});

  const geom::Result<Brep> solid =
      geom::extrude_curved_profile(section_plane(), profile, kHeight, kTolerance);
  REQUIRE(solid.has_value());

  const double polygon_area = 0.5 * static_cast<double>(kSegments) * kRadius * kRadius *
                              std::sin(2.0 * std::numbers::pi / static_cast<double>(kSegments));
  CHECK(relative_gap(solid_volume(solid.value()), polygon_area * kHeight) <= kVolumeGap);
}

TEST_CASE("closed NURBS section: a clockwise circle keeps the same volume") {
  constexpr double kRadius = 0.75;
  constexpr double kHeight = 3.0;
  const NurbsCurve circle = closed_rational_circle(kRadius, true);
  const CurvedProfile2d profile =
      one_segment_profile(circle, Point2d{kRadius, 0.0}, Point2d{kRadius, 0.0});

  const geom::Result<Brep> solid =
      geom::extrude_curved_profile(section_plane(), profile, kHeight, kTolerance);
  REQUIRE(solid.has_value());
  const double expected = std::numbers::pi * kRadius * kRadius * kHeight;
  CHECK(relative_gap(solid_volume(solid.value()), expected) <= kVolumeGap);
}

TEST_CASE("closed NURBS section: two closed circles loft to a frustum") {
  constexpr double kLower = 1.0;
  constexpr double kUpper = 0.5;
  constexpr double kHeight = 2.0;
  const NurbsCurve lower = closed_rational_circle(kLower, false);
  const NurbsCurve upper = closed_rational_circle(kUpper, false);
  const CurvedProfile2d lower_profile =
      one_segment_profile(lower, Point2d{kLower, 0.0}, Point2d{kLower, 0.0});
  const CurvedProfile2d upper_profile =
      one_segment_profile(upper, Point2d{kUpper, 0.0}, Point2d{kUpper, 0.0});

  const geom::Result<Brep> solid =
      geom::loft_curved_sections(Plane3{Vec3d{0.0, 0.0, 1.0}, 0.0}, lower_profile,
                                 Plane3{Vec3d{0.0, 0.0, 1.0}, kHeight}, upper_profile,
                                 kTolerance);
  REQUIRE(solid.has_value());
  CHECK(geom::validate_topology(solid.value()).ok());

  const double expected = std::numbers::pi * kHeight / 3.0 *
                          (kLower * kLower + kLower * kUpper + kUpper * kUpper);
  CHECK(relative_gap(solid_volume(solid.value()), expected) <= kVolumeGap);
}

TEST_CASE("closed NURBS section: a one-span closed curve is rejected") {
  // A quadratic spindle: three control points with the first and last equal over
  // a single knot span. The curve is closed but has no interior knot to split
  // at, so the caps cannot be built.
  const std::vector<Point3d> controls{Point3d{1.0, 0.0, 0.0}, Point3d{0.0, 1.0, 0.0},
                                      Point3d{1.0, 0.0, 0.0}};
  const NurbsCurve loop(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0}, controls, {1.0, 1.0, 1.0});
  const CurvedProfile2d profile =
      one_segment_profile(loop, Point2d{1.0, 0.0}, Point2d{1.0, 0.0});

  const geom::Result<Brep> solid =
      geom::extrude_curved_profile(section_plane(), profile, 1.0, kTolerance);
  REQUIRE(!solid.has_value());
  CHECK(solid.error().code == geom::Errc::degenerate);
  CHECK(std::string_view(solid.error().message) ==
        "curved_profile: section is not a simple loop");
}
