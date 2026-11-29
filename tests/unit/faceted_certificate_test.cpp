#include <doctest/doctest.h>

#include <cmath>
#include <span>
#include <string_view>
#include <vector>

#include <geom/brep/detail/faceted_certificate.hpp>
#include <geom/brep/detail/faceted_mesh.hpp>
#include <geom/brep/loft.hpp>
#include <geom/brep/sweep.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/core/result.hpp>
#include <geom/curves/nurbs_curve.hpp>
#include <geom/brep/mass_properties.hpp>
#include <geom/primitives/point.hpp>
#include <geom/primitives/vec.hpp>
#include <geom/surfaces/plane.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/validate.hpp>

using namespace geom;

namespace {

detail::FacetTriangle facet(Point3d a, Point3d b, Point3d c, Vec3d expected, int owner) {
  return detail::FacetTriangle{{a, b, c}, expected, owner};
}

bool rejected(const Result<Brep>& result, const char* message) {
  if (result.has_value()) return false;
  if (result.error().code != Errc::degenerate) return false;
  return std::string_view(result.error().message) == std::string_view(message);
}

NurbsCurve quarter_circle() {
  // Unit quarter circle in the XY plane: (1,0) -> (0,1).
  return NurbsCurve(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                    {Point3d{1.0, 0.0, 0.0}, Point3d{1.0, 1.0, 0.0}, Point3d{0.0, 1.0, 0.0}},
                    {1.0, std::sqrt(0.5), 1.0});
}

NurbsCurve straight_line() {
  return NurbsCurve(1, {0.0, 0.0, 1.0, 1.0},
                    {Point3d{0.0, 0.0, 0.0}, Point3d{0.0, 0.0, 3.0}}, {1.0, 1.0});
}

Polygon2d square(double half) {
  Polygon2d polygon;
  polygon.vertices = {{-half, -half}, {half, -half}, {half, half}, {-half, half}};
  polygon.ring_starts = {0, 4};
  return polygon;
}

Plane3 plane_at(double height) { return Plane3{Vec3d{0.0, 0.0, 1.0}, height}; }

}  // namespace

TEST_CASE("faceted certificate accepts a regular tube") {
  const std::vector<detail::FacetTriangle> facets{
      facet({0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, 0),
      facet({0.0, 0.0, 0.0}, {1.0, 1.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, 0),
      facet({0.0, 0.0, 2.0}, {1.0, 0.0, 2.0}, {1.0, 1.0, 2.0}, {0.0, 0.0, 1.0}, 2),
      facet({0.0, 0.0, 2.0}, {1.0, 1.0, 2.0}, {0.0, 1.0, 2.0}, {0.0, 0.0, 1.0}, 2)};
  CHECK_FALSE(detail::faceted_self_intersects(facets, 1e-9));
}

TEST_CASE("faceted certificate rejects a folded band") {
  // Wound clockwise in the XY plane, so the geometric normal is -Z while the
  // band expects +Z.
  const std::vector<detail::FacetTriangle> facets{
      facet({0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {1.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, 0)};
  CHECK(detail::faceted_self_intersects(facets, 1e-9));
}

TEST_CASE("faceted certificate rejects a zero-area facet") {
  const std::vector<detail::FacetTriangle> facets{
      facet({0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {2.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, 0)};
  CHECK(detail::faceted_self_intersects(facets, 1e-9));
}

TEST_CASE("faceted certificate rejects crossing non-adjacent owners") {
  const std::vector<detail::FacetTriangle> facets{
      facet({-1.0, -1.0, 0.0}, {1.0, -1.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, 0),
      facet({0.0, -1.0, -1.0}, {0.0, 1.0, -1.0}, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}, 2)};
  CHECK(detail::faceted_self_intersects(facets, 1e-9));
}

TEST_CASE("faceted certificate ignores facets that share a vertex") {
  const std::vector<detail::FacetTriangle> facets{
      facet({-1.0, -1.0, 0.0}, {1.0, -1.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, 0),
      facet({0.0, 1.0, 0.0}, {0.0, 1.0, 2.0}, {1.0, 0.0, 2.0}, {1.0, 1.0, 0.0}, 2)};
  CHECK_FALSE(detail::faceted_self_intersects(facets, 1e-9));
}

TEST_CASE("faceted certificate ignores exactly coplanar owners") {
  const std::vector<detail::FacetTriangle> facets{
      facet({-1.0, -1.0, 0.0}, {1.0, -1.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, 0),
      facet({-1.0, 0.0, 0.0}, {0.5, 0.0, 0.0}, {0.0, 0.5, 0.0}, {0.0, 0.0, 1.0}, 2)};
  CHECK_FALSE(detail::faceted_self_intersects(facets, 1e-9));
}

TEST_CASE("sweep_profile rejects a profile wider than the path curvature") {
  // A profile reaching past the centre of a unit-radius bend folds the bands.
  const Result<Brep> solid = sweep_profile(quarter_circle(), square(2.0), 0.05, 1e-9);
  CHECK(rejected(solid, "sweep_profile: the sweep self-intersects"));
}

TEST_CASE("sweep_profile accepts a sweep that stays outside the bend") {
  const Result<Brep> solid = sweep_profile(quarter_circle(), square(0.25), 0.05, 1e-9);
  REQUIRE(solid.has_value());
  CHECK(validate_topology(solid.value()).ok());
}

TEST_CASE("sweep_profile accepts a straight sweep with collinear vertices") {
  Polygon2d profile = square(1.0);
  profile.vertices.insert(profile.vertices.begin() + 1, Point2d{0.0, -1.0});
  profile.ring_starts = {0, 5};
  const Result<Brep> solid = sweep_profile(straight_line(), profile, 0.05, 1e-9);
  REQUIRE(solid.has_value());
  CHECK(mass_properties(solid.value()).value().volume ==
        doctest::Approx(12.0).epsilon(1e-9));
}

TEST_CASE("loft_between rejects crossing bands") {
  // The end square keeps the caller's first vertex, which turns the
  // correspondence into a pair of crossing diagonals.
  Polygon2d end = square(1.0);
  end.vertices = {{1.0, 1.0}, {-1.0, 1.0}, {-1.0, -1.0}, {1.0, -1.0}};
  const Result<Brep> solid =
      loft_between(plane_at(0.0), square(1.0), plane_at(2.0), end, 1e-9);
  CHECK(rejected(solid, "loft_between: the loft self-intersects"));
}
