#include <doctest/doctest.h>

#include <geom/cgeom/curved_profile2.hpp>

#include "../support/nurbs_patch_fixtures.hpp"

#include <cmath>
#include <string_view>

using namespace geom;
using namespace nurbs_fixtures;

TEST_CASE("curved_profile: area of a capsule") {
  // Rectangle 4x2 plus two half circles of radius 1: 8 + pi.
  const CurvedProfile2d profile = capsule_profile(4.0, 2.0);
  CHECK(curved_profile_area(profile) == doctest::Approx(8.0 + std::acos(-1.0)).epsilon(1e-12));
}

TEST_CASE("curved_profile: area of a rounded square") {
  // 4x4 square with corner radius 1: 16 - (4 - pi).
  const CurvedProfile2d profile = rounded_square_profile(4.0, 1.0);
  CHECK(curved_profile_area(profile) == doctest::Approx(16.0 - (4.0 - std::acos(-1.0))).epsilon(1e-12));
}

TEST_CASE("curved_profile: a straight-only loop matches the shoelace area") {
  const Polygon2d square = square_profile2d(2.0);
  const CurvedProfile2d profile = curved_profile_from_polygon2(square);
  REQUIRE(profile.segments.size() == 4u);
  CHECK(curved_profile_area(profile) == doctest::Approx(4.0));
}

TEST_CASE("curved_profile: a clockwise loop gives the same absolute area") {
  const CurvedProfile2d reversed = mirrored_profile(capsule_profile(4.0, 2.0));
  CHECK(curved_profile_area(reversed) == doctest::Approx(8.0 + std::acos(-1.0)).epsilon(1e-12));
}

TEST_CASE("curved_profile: an open loop is rejected") {
  CurvedProfile2d profile;
  profile.segments.push_back(line_segment(Point2d{0.0, 0.0}, Point2d{1.0, 0.0}));
  profile.segments.push_back(line_segment(Point2d{1.0, 0.0}, Point2d{1.0, 1.0}));
  const Result<void> checked = validate_curved_profile(profile);
  REQUIRE(!checked);
  CHECK(checked.error().code == Errc::degenerate);
  CHECK(std::string_view(checked.error().message) == "curved_profile: section loop is not closed");
}

TEST_CASE("curved_profile: a degenerate arc is rejected") {
  CurvedProfile2d profile = capsule_profile(4.0, 2.0);
  profile.segments[1].radius = 0.0;
  const Result<void> checked = validate_curved_profile(profile);
  REQUIRE(!checked);
  CHECK(checked.error().code == Errc::degenerate);
  CHECK(std::string_view(checked.error().message) == "curved_profile: section arc is degenerate");
}

namespace {

// The unit circle as one closed rational quadratic curve: four quarter arcs of
// a degree-2 Bezier each, weights 1 and sqrt(2)/2 at the joins.
NurbsCurve unit_circle_curve() {
  const double h = std::sqrt(0.5);
  std::vector<double> knots{0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0};
  std::vector<Point3d> control{
      Point3d{1.0, 0.0, 0.0},  Point3d{1.0, 1.0, 0.0},  Point3d{0.0, 1.0, 0.0},
      Point3d{-1.0, 1.0, 0.0}, Point3d{-1.0, 0.0, 0.0}, Point3d{-1.0, -1.0, 0.0},
      Point3d{0.0, -1.0, 0.0}, Point3d{1.0, -1.0, 0.0}, Point3d{1.0, 0.0, 0.0}};
  std::vector<double> weights{1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0};
  return NurbsCurve(2, std::move(knots), std::move(control), std::move(weights));
}

}  // namespace

TEST_CASE("nurbs curve: the default curve is invalid") {
  const NurbsCurve curve;
  CHECK_FALSE(curve.is_valid());
  CHECK(curve.control_points().empty());
}

TEST_CASE("nurbs curve: reversal keeps the geometry") {
  const NurbsCurve circle = unit_circle_curve();
  const NurbsCurve reversed = circle.reversed();
  REQUIRE(reversed.is_valid());
  const auto [a0, b0] = circle.domain();
  const auto [a1, b1] = reversed.domain();
  const Point3d first = reversed.eval(a1);
  const Point3d last = reversed.eval(b1);
  CHECK(first[0] == doctest::Approx(circle.eval(b0)[0]).epsilon(1e-12));
  CHECK(first[1] == doctest::Approx(circle.eval(b0)[1]).epsilon(1e-12));
  CHECK(last[0] == doctest::Approx(circle.eval(a0)[0]).epsilon(1e-12));
  CHECK(last[1] == doctest::Approx(circle.eval(a0)[1]).epsilon(1e-12));
}

TEST_CASE("curved_profile: a closed nurbs curve is a section") {
  CurvedProfile2d profile;
  ProfileSegment segment;
  segment.is_nurbs = true;
  segment.curve = unit_circle_curve();
  segment.start = Point2d{1.0, 0.0};
  segment.end = Point2d{1.0, 0.0};
  profile.segments.push_back(segment);

  CHECK(validate_curved_profile(profile).has_value());
  // The unit disk: pi, within the quadrature tolerance.
  CHECK(curved_profile_area(profile) ==
        doctest::Approx(std::acos(-1.0)).epsilon(1e-9));
}

TEST_CASE("curved_profile: a nurbs segment must match its endpoints") {
  CurvedProfile2d profile;
  ProfileSegment segment;
  segment.is_nurbs = true;
  segment.curve = unit_circle_curve();
  segment.start = Point2d{1.5, 0.0};
  segment.end = Point2d{1.0, 0.0};
  profile.segments.push_back(segment);

  const Result<void> validated = validate_curved_profile(profile);
  REQUIRE_FALSE(validated.has_value());
  CHECK(validated.error().code == Errc::degenerate);
  CHECK(std::string_view(validated.error().message) ==
        "curved_profile: section curve does not match its endpoints");
}

TEST_CASE("curved_profile: an invalid nurbs segment is rejected") {
  CurvedProfile2d profile;
  ProfileSegment segment;
  segment.is_nurbs = true;
  segment.start = Point2d{1.0, 0.0};
  segment.end = Point2d{1.0, 0.0};
  profile.segments.push_back(segment);

  const Result<void> validated = validate_curved_profile(profile);
  REQUIRE_FALSE(validated.has_value());
  CHECK(validated.error().code == Errc::degenerate);
  CHECK(std::string_view(validated.error().message) ==
        "curved_profile: section curve is not a valid NURBS curve");
}
