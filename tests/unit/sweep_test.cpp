#include <doctest/doctest.h>

#include <cmath>
#include <cstdint>
#include <limits>
#include <string_view>
#include <vector>

#include <geom/brep/assemble.hpp>
#include <geom/brep/mass_properties.hpp>
#include <geom/brep/sweep.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/validate.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/curves/nurbs_curve.hpp>
#include <geom/primitives/point.hpp>

namespace {

using namespace geom;

Polygon2d square_profile() {
  Polygon2d profile;
  profile.vertices = {{0.0, 0.0}, {2.0, 0.0}, {2.0, 2.0}, {0.0, 2.0}};
  profile.ring_starts = {0u, 4u};
  return profile;
}

Polygon2d regular_ring(std::uint32_t sides, double radius) {
  Polygon2d polygon;
  polygon.ring_starts = {0u, sides};
  polygon.vertices.reserve(sides);
  for (std::uint32_t i = 0; i < sides; ++i) {
    const double angle = 6.28318530717958647692 * static_cast<double>(i) /
                         static_cast<double>(sides);
    polygon.vertices.push_back(
        Point2d{radius * std::cos(angle), radius * std::sin(angle)});
  }
  return polygon;
}

Polygon2d ring_with_hole(std::uint32_t outer_sides, double outer_radius,
                         std::uint32_t hole_sides, double hole_radius) {
  Polygon2d polygon;
  polygon.ring_starts = {0u, outer_sides, outer_sides + hole_sides};
  polygon.vertices.reserve(outer_sides + hole_sides);
  for (std::uint32_t i = 0; i < outer_sides; ++i) {
    const double angle = 6.28318530717958647692 * static_cast<double>(i) /
                         static_cast<double>(outer_sides);
    polygon.vertices.push_back(
        Point2d{outer_radius * std::cos(angle), outer_radius * std::sin(angle)});
  }
  // Holes are stored clockwise, the order the sweep normalizes them to.
  for (std::uint32_t i = 0; i < hole_sides; ++i) {
    const double angle = -6.28318530717958647692 * static_cast<double>(i) /
                         static_cast<double>(hole_sides);
    polygon.vertices.push_back(
        Point2d{hole_radius * std::cos(angle), hole_radius * std::sin(angle)});
  }
  return polygon;
}

NurbsCurve straight_line() {
  return NurbsCurve(1, {0.0, 0.0, 1.0, 1.0},
                    {Point3d{0.0, 0.0, 0.0}, Point3d{0.0, 0.0, 3.0}}, {1.0, 1.0});
}

NurbsCurve quarter_circle() {
  return NurbsCurve(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                    {Point3d{5.0, 0.0, 0.0}, Point3d{5.0, 5.0, 0.0},
                     Point3d{0.0, 5.0, 0.0}},
                    {1.0, std::sqrt(0.5), 1.0});
}

}  // namespace

TEST_CASE("sweep_profile extrudes a straight path like a prism") {
  const Result<Brep> solid = sweep_profile(straight_line(), square_profile(), 1e-3, 1e-9);
  REQUIRE(solid.has_value());
  CHECK(solid.value().vertex_count() == 8u);
  CHECK(solid.value().edge_count() == 16u);
  CHECK(solid.value().face_count() == 10u);
  CHECK(mass_properties(solid.value()).value().volume == doctest::Approx(12.0).epsilon(1e-12));
  CHECK(validate_topology(solid.value()).ok());
}

TEST_CASE("sweep_profile follows a quarter circle") {
  // Annulus profile, outer radius 1.5, hole radius 0.5, quarter circle of radius
  // 5: the exact volume is area * R * theta.
  const Result<Brep> solid = sweep_profile(
      quarter_circle(), ring_with_hole(32, 1.5, 16, 0.5), 0.02, 1e-9);
  REQUIRE(solid.has_value());
  const double analytic =
      3.14159265358979323846 * (2.25 - 0.25) * 5.0 * 1.57079632679489662;
  CHECK(mass_properties(solid.value()).value().volume ==
        doctest::Approx(analytic).epsilon(0.01));
  CHECK(validate_topology(solid.value()).ok());
}

TEST_CASE("sweep_profile is deterministic and leaves its inputs unchanged") {
  const NurbsCurve path = quarter_circle();
  const Polygon2d profile = ring_with_hole(16, 1.0, 8, 0.4);
  const std::vector<Point2d> vertices_before = profile.vertices;
  const std::vector<std::uint32_t> ring_starts_before = profile.ring_starts;

  const Result<Brep> first = sweep_profile(path, profile, 0.05, 1e-9);
  const Result<Brep> second = sweep_profile(path, profile, 0.05, 1e-9);
  REQUIRE(first.has_value());
  REQUIRE(second.has_value());
  CHECK(first.value().vertex_count() == second.value().vertex_count());
  CHECK(first.value().edge_count() == second.value().edge_count());
  CHECK(first.value().face_count() == second.value().face_count());
  CHECK(mass_properties(first.value()).value().volume ==
        doctest::Approx(mass_properties(second.value()).value().volume).epsilon(1e-15));
  CHECK(profile.vertices.size() == vertices_before.size());
  CHECK(profile.ring_starts == ring_starts_before);
  for (std::size_t i = 0; i < vertices_before.size(); ++i) {
    CHECK(profile.vertices[i][0] == vertices_before[i][0]);
    CHECK(profile.vertices[i][1] == vertices_before[i][1]);
  }
}

TEST_CASE("sweep_profile rejects non-finite profile coordinates") {
  Polygon2d profile = square_profile();
  profile.vertices[1][0] = std::numeric_limits<double>::quiet_NaN();
  const Result<Brep> solid = sweep_profile(straight_line(), profile, 1e-3, 1e-9);
  REQUIRE_FALSE(solid.has_value());
  CHECK(solid.error().code == Errc::non_finite);
  CHECK(std::string_view(solid.error().message) ==
        "sweep_profile: profile coordinates are not finite");
}

TEST_CASE("sweep_profile rejects a profile feature smaller than the tolerance") {
  Polygon2d tiny;
  tiny.vertices = {{0.0, 0.0}, {1e-3, 0.0}, {1e-3, 1e-3}, {0.0, 1e-3}};
  tiny.ring_starts = {0u, 4u};
  const Result<Brep> solid = sweep_profile(straight_line(), tiny, 1e-4, 1e-2);
  REQUIRE_FALSE(solid.has_value());
  CHECK(solid.error().code == Errc::degenerate);
  CHECK(std::string_view(solid.error().message) ==
        "sweep_profile: profile feature is smaller than the tolerance");
}

TEST_CASE("sweep_profile rejects a non-simple profile") {
  // A ring that touches itself at (2, 2): positive area, but no simple polygon.
  Polygon2d pinched;
  pinched.vertices = {{0.0, 0.0}, {4.0, 0.0}, {2.0, 2.0},
                      {4.0, 4.0}, {0.0, 4.0}, {2.0, 2.0}};
  pinched.ring_starts = {0u, 6u};
  const Result<Brep> solid = sweep_profile(straight_line(), pinched, 1e-3, 1e-9);
  REQUIRE_FALSE(solid.has_value());
  CHECK(solid.error().code == Errc::degenerate);
  CHECK(std::string_view(solid.error().message) ==
        "sweep_profile: profile is not a simple polygon with holes");
}

TEST_CASE("sweep_profile rejects an invalid facet tolerance") {
  const Result<Brep> zero = sweep_profile(straight_line(), square_profile(), 0.0, 1e-9);
  REQUIRE_FALSE(zero.has_value());
  CHECK(zero.error().code == Errc::tolerance_violation);
  CHECK(std::string_view(zero.error().message) ==
        "sweep_profile: facet tolerance must be finite and positive");

  const Result<Brep> not_finite = sweep_profile(
      straight_line(), square_profile(), std::numeric_limits<double>::quiet_NaN(), 1e-9);
  REQUIRE_FALSE(not_finite.has_value());
  CHECK(not_finite.error().code == Errc::tolerance_violation);
}
