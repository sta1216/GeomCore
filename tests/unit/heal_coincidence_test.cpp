#include <doctest/doctest.h>

#include <vector>

#include <geom/brep/heal.hpp>
#include <geom/surfaces/analytic.hpp>
#include <geom/surfaces/nurbs_surface.hpp>
#include <geom/surfaces/plane.hpp>

using namespace geom;

namespace {

NurbsSurface flat_patch(double z) {
  return NurbsSurface(1, 1, {0.0, 0.0, 1.0, 1.0}, {0.0, 0.0, 1.0, 1.0},
                      {Point3d{0.0, 0.0, z}, Point3d{0.0, 1.0, z},
                       Point3d{1.0, 0.0, z}, Point3d{1.0, 1.0, z}},
                      {1.0, 1.0, 1.0, 1.0});
}

// The same unit square with a refined knot vector: a different net describing
// the same carrier. The structural layer cannot prove the two nets equal, so
// the pair must be reported as not coincident (conservative).
NurbsSurface refined_patch(double z) {
  return NurbsSurface(1, 1, {0.0, 0.0, 0.5, 1.0, 1.0}, {0.0, 0.0, 1.0, 1.0},
                      {Point3d{0.0, 0.0, z}, Point3d{0.0, 1.0, z},
                       Point3d{0.5, 0.0, z}, Point3d{0.5, 1.0, z},
                       Point3d{1.0, 0.0, z}, Point3d{1.0, 1.0, z}},
                      {1.0, 1.0, 1.0, 1.0, 1.0, 1.0});
}

std::vector<Point3d> path_on(const NurbsSurface& patch) {
  std::vector<Point3d> path;
  for (int step = 0; step <= 4; ++step) {
    const double u = 0.1 + 0.2 * step;
    path.push_back(patch.eval(u, 0.5));
  }
  return path;
}

}  // namespace

TEST_CASE("coincide_along accepts one patch against itself") {
  const NurbsSurface patch = flat_patch(0.0);
  const auto path = path_on(patch);
  CHECK(detail::heal_surfaces_coincide_along(patch, patch, path, 1e-4));
}

TEST_CASE("coincide_along accepts a copy lifted inside the tolerance") {
  const NurbsSurface patch = flat_patch(0.0);
  const auto path = path_on(patch);
  // The caller's path may sit a little off both carriers; samples are checked
  // against each surface independently.
  std::vector<Point3d> wiggle = path;
  for (Point3d& point : wiggle) point[2] += 5e-5;
  CHECK(detail::heal_surfaces_coincide_along(patch, patch, wiggle, 1e-4));
}

TEST_CASE("coincide_along rejects a patch offset past the tolerance") {
  const NurbsSurface lower = flat_patch(0.0);
  const NurbsSurface upper = flat_patch(1e-3);
  const auto path = path_on(lower);
  CHECK(detail::heal_surfaces_coincide_along(lower, lower, path, 1e-4));
  CHECK_FALSE(detail::heal_surfaces_coincide_along(lower, upper, path, 1e-4));
}

TEST_CASE("coincide_along rejects a different net on the same carrier") {
  const NurbsSurface flat = flat_patch(0.0);
  const NurbsSurface refined = refined_patch(0.0);
  const auto path = path_on(flat);
  // Every sample lies on both carriers, but the structural layer cannot certify
  // the nets as equal, so the pair is not proven coincident.
  CHECK_FALSE(detail::heal_surfaces_coincide_along(flat, refined, path, 1e-4));
}

TEST_CASE("coincide_along rejects two planes that only share the path") {
  const Plane3 level;
  const Plane3 raised{Vec3d{0.0, 0.0, 1.0}, 1e-3};
  std::vector<Point3d> path;
  for (int step = 0; step <= 4; ++step) {
    path.push_back(Point3d{-1.0 + 0.5 * step, 0.0, 0.0});
  }
  const SurfaceGeometry a = level;
  const SurfaceGeometry b = raised;
  CHECK(detail::heal_surfaces_coincide_along(a, a, path, 1e-4));
  CHECK_FALSE(detail::heal_surfaces_coincide_along(a, b, path, 1e-4));
}

TEST_CASE("coincide_along rejects an empty path and mixed kinds") {
  const Plane3 level;
  const Cylinder3 cylinder;
  const SurfaceGeometry a = level;
  const SurfaceGeometry b = cylinder;
  const std::vector<Point3d> empty;
  const std::vector<Point3d> one{Point3d{0.0, 0.0, 0.0}};
  CHECK_FALSE(detail::heal_surfaces_coincide_along(a, a, empty, 1e-4));
  CHECK_FALSE(detail::heal_surfaces_coincide_along(a, b, one, 1e-4));
}
