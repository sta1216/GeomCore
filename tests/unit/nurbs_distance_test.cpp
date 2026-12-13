#include <doctest/doctest.h>

#include <cmath>
#include <limits>

#include <geom/core/error.hpp>
#include <geom/surfaces/nurbs_distance.hpp>
#include <geom/surfaces/nurbs_surface.hpp>

namespace {

using geom::Errc;
using geom::NurbsSurface;
using geom::Point3d;

// A flat unit square, bilinear, coincident with the z = 0 plane.
NurbsSurface flat_patch() {
  return NurbsSurface(1, 1, {0.0, 0.0, 1.0, 1.0}, {0.0, 0.0, 1.0, 1.0},
                      {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {1.0, 1.0, 0.0}},
                      {1.0, 1.0, 1.0, 1.0});
}

// A quarter of a cylinder of radius 2 about the z axis, u along the angle.
NurbsSurface quarter_cylinder() {
  const double w = std::sqrt(2.0) / 2.0;
  return NurbsSurface(2, 1, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0}, {0.0, 0.0, 1.0, 1.0},
                      {{2.0, 0.0, 0.0},
                       {2.0, 2.0, 0.0},
                       {0.0, 2.0, 0.0},
                       {2.0, 0.0, 1.0},
                       {2.0, 2.0, 1.0},
                       {0.0, 2.0, 1.0}},
                      {1.0, w, 1.0, 1.0, w, 1.0});
}

// A bilinear net lifted by a weight of 2 at its centre: a convex cap whose
// top is at (0, 0, 1/2) over the [-1, 1] square.
NurbsSurface weighted_cap() {
  const double a = 2.0;
  return NurbsSurface(2, 2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0}, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                      {{-1.0, -1.0, 0.0},
                       {0.0, -1.0, 0.0},
                       {1.0, -1.0, 0.0},
                       {-1.0, 0.0, 0.0},
                       {0.0, 0.0, 1.0},
                       {1.0, 0.0, 0.0},
                       {-1.0, 1.0, 0.0},
                       {0.0, 1.0, 0.0},
                       {1.0, 1.0, 0.0}},
                      {1.0, 1.0, 1.0, 1.0, a, 1.0, 1.0, 1.0, 1.0});
}

void check_between(const geom::Point3d& value, const NurbsSurface& surface, double u, double v,
                   double tolerance) {
  const Point3d expected = surface.eval(u, v);
  CHECK(value[0] == doctest::Approx(expected[0]).epsilon(tolerance));
  CHECK(value[1] == doctest::Approx(expected[1]).epsilon(tolerance));
  CHECK(value[2] == doctest::Approx(expected[2]).epsilon(tolerance));
}

}  // namespace

TEST_CASE("nurbs_surface_nearest_point recovers the foot on a flat patch") {
  const NurbsSurface surface = flat_patch();
  // Control index i runs along u, so S(u, v) = (v, u, 0) on this patch: the
  // foot of (0.3, 0.7, 2) is (u, v) = (0.7, 0.3).
  const auto result = geom::nurbs_surface_nearest_point(surface, {0.3, 0.7, 2.0}, 2.0, 1e-10);
  REQUIRE(result.has_value());
  CHECK(result.value()[0] == doctest::Approx(0.7).epsilon(1e-8));
  CHECK(result.value()[1] == doctest::Approx(0.3).epsilon(1e-8));
}

TEST_CASE("nurbs_surface_nearest_point clamps a point beyond the patch boundary") {
  const NurbsSurface surface = flat_patch();
  const auto result = geom::nurbs_surface_nearest_point(surface, {-1.0, -1.0, 0.0}, 2.0, 1e-10);
  REQUIRE(result.has_value());
  CHECK(result.value()[0] == 0.0);
  CHECK(result.value()[1] == 0.0);
}

TEST_CASE("nurbs_surface_nearest_point solves a curved patch from a far corner seed") {
  const NurbsSurface surface = weighted_cap();
  const Point3d target = surface.eval(0.3, 0.65);
  const auto result = geom::nurbs_surface_nearest_point(surface, target, 2.0, 1e-10);
  REQUIRE(result.has_value());
  const Point3d found = surface.eval(result.value()[0], result.value()[1]);
  const double residual = std::sqrt((found[0] - target[0]) * (found[0] - target[0]) +
                                    (found[1] - target[1]) * (found[1] - target[1]) +
                                    (found[2] - target[2]) * (found[2] - target[2]));
  CHECK(residual <= 1e-9);
}

TEST_CASE("nurbs_surface_nearest_point reports a non-finite point") {
  const NurbsSurface surface = flat_patch();
  const auto result = geom::nurbs_surface_nearest_point(
      surface, {std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0}, 2.0, 1e-10);
  REQUIRE_FALSE(result.has_value());
  CHECK(result.error().code == Errc::non_finite);
}

TEST_CASE("nurbs_surface_nearest_point rejects a bad scale and an invalid surface") {
  const NurbsSurface flat = flat_patch();
  CHECK(geom::nurbs_surface_nearest_point(flat, {0.0, 0.0, 1.0}, 0.0, 1e-10).error().code ==
        Errc::tolerance_violation);
  const NurbsSurface invalid(3, 1, {0.0, 0.0, 1.0}, {0.0, 0.0, 1.0}, {}, {});
  CHECK(geom::nurbs_surface_nearest_point(invalid, {0.0, 0.0, 1.0}, 1.0, 1e-10).error().code ==
        Errc::degenerate);
}
