#include <doctest/doctest.h>

#include <cmath>
#include <cstdint>
#include <string_view>
#include <vector>

#include <geom/brep/assemble.hpp>
#include <geom/brep/loft.hpp>
#include <geom/brep/mass_properties.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/validate.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/surfaces/plane.hpp>
#include <geom/primitives/point.hpp>

namespace {

using namespace geom;

// Counter-clockwise square of side `side`, lower-left corner at (x, y).
Polygon2d square(double side, double x = 0.0, double y = 0.0) {
  Polygon2d profile;
  profile.vertices = {{x, y}, {x + side, y}, {x + side, y + side}, {x, y + side}};
  profile.ring_starts = {0u, 4u};
  return profile;
}

Plane3 plane_at(double z) {
  return Plane3{Vec3d{0.0, 0.0, 1.0}, z};
}

}  // namespace

TEST_CASE("loft_between two parallel squares is a prism") {
  const Result<Brep> solid =
      loft_between(plane_at(0.0), square(2.0), plane_at(3.0), square(2.0), 1e-9);
  REQUIRE(solid.has_value());
  CHECK(solid.value().vertex_count() == 8u);
  CHECK(solid.value().edge_count() == 16u);
  CHECK(solid.value().face_count() == 10u);
  CHECK(mass_properties(solid.value()).value().volume ==
        doctest::Approx(12.0).epsilon(1e-12));
  CHECK(validate_topology(solid.value()).ok());
}

TEST_CASE("loft_between a square and a quarter-size square is a frustum") {
  const Result<Brep> solid =
      loft_between(plane_at(0.0), square(2.0), plane_at(2.0), square(1.0), 1e-9);
  REQUIRE(solid.has_value());
  CHECK(mass_properties(solid.value()).value().volume ==
        doctest::Approx(14.0 / 3.0).epsilon(1e-9));
  CHECK(validate_topology(solid.value()).ok());
}

TEST_CASE("loft_between accepts a clockwise end profile") {
  // The same unit square wound clockwise, keeping (0, 0) first: normalization
  // reverses around the first vertex, so this must reproduce the CCW loft.
  Polygon2d reversed = square(1.0);
  reversed.vertices = {{0.0, 0.0}, {0.0, 1.0}, {1.0, 1.0}, {1.0, 0.0}};
  const Result<Brep> solid =
      loft_between(plane_at(0.0), square(2.0), plane_at(2.0), reversed, 1e-9);
  REQUIRE(solid.has_value());
  CHECK(mass_properties(solid.value()).value().volume ==
        doctest::Approx(14.0 / 3.0).epsilon(1e-9));
  CHECK(validate_topology(solid.value()).ok());
}

TEST_CASE("loft_between rejects coincident planes") {
  const Result<Brep> solid =
      loft_between(plane_at(0.0), square(2.0), plane_at(0.0), square(1.0), 1e-9);
  REQUIRE_FALSE(solid.has_value());
  CHECK(solid.error().code == Errc::degenerate);
  CHECK(std::string_view(solid.error().message) ==
        "loft_between: section planes must be distinct");
}

TEST_CASE("loft_between rejects a flipped end plane") {
  const Plane3 flipped{Vec3d{0.0, 0.0, -1.0}, -2.0};
  const Result<Brep> solid =
      loft_between(plane_at(0.0), square(2.0), flipped, square(1.0), 1e-9);
  REQUIRE_FALSE(solid.has_value());
  CHECK(solid.error().code == Errc::degenerate);
  CHECK(std::string_view(solid.error().message) ==
        "loft_between: section planes must be parallel and co-directed");
}

TEST_CASE("loft_between rejects a ring structure mismatch") {
  Polygon2d pentagon;
  pentagon.vertices = {{0.0, 0.0}, {1.0, 0.0}, {1.5, 1.0}, {0.5, 1.0}, {-0.5, 0.5}};
  pentagon.ring_starts = {0u, 5u};
  const Result<Brep> solid =
      loft_between(plane_at(0.0), square(2.0), plane_at(2.0), pentagon, 1e-9);
  REQUIRE_FALSE(solid.has_value());
  CHECK(solid.error().code == Errc::degenerate);
  CHECK(std::string_view(solid.error().message) ==
        "loft_between: section ring structures must match");
}

TEST_CASE("loft_between rejects an invalid tolerance") {
  const Result<Brep> solid =
      loft_between(plane_at(0.0), square(2.0), plane_at(2.0), square(1.0), 0.0);
  REQUIRE_FALSE(solid.has_value());
  CHECK(solid.error().code == Errc::tolerance_violation);
  CHECK(std::string_view(solid.error().message) ==
        "loft_between: tolerance must be finite and positive");
}
