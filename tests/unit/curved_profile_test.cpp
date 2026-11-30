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
