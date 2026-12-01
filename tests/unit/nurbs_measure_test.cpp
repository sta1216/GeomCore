// M4d-3 Task 5: NURBS-bounded solids are measurable.
//
// A bilinear-patch cube is really a plane typed as NURBS, so it pins the
// plumbing (the gate removal, the quadrature, the mass integration) against a
// value nobody can dispute: a unit cube has volume 1 and centroid (0.5, 0.5,
// 0.5). The hexagonal prism then pins a solid whose caps are closed polygon
// loops and whose walls are genuinely curved images (one bilinear patch per
// side): its volume is the polygon area times the height, so the measured value
// is exact up to rounding.
//
// The capsule prism (mixed line/arc sections) is exercised by Task 6's fixtures;
// it is not part of this task because the arc-provenance fixture work belongs
// with the cross-checks, not with the measurement gates.

#include <doctest/doctest.h>

#include <cmath>

#include <geom/brep/curved_section.hpp>
#include <geom/brep/detail/curved_volume.hpp>
#include <geom/brep/mass_properties.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/validate.hpp>

#include "../support/nurbs_patch_fixtures.hpp"

namespace {

using nurbs_fixtures::capsule_prism;
using nurbs_fixtures::fixture_bilinear_box;
using nurbs_fixtures::hexagon_prism;

}  // namespace

TEST_CASE("nurbs measure: a bilinear cube has volume one and a centred centroid") {
  const geom::Result<geom::Brep> box = fixture_bilinear_box();
  REQUIRE(box.has_value());
  const geom::SolidId solid = box.value().solid_ids().front();

  const geom::Result<double> volume =
      geom::detail::curved_solid_volume(box.value(), solid, 1e-9);
  REQUIRE(volume.has_value());
  CHECK(volume.value() == doctest::Approx(1.0).epsilon(1e-10));

  const geom::Result<geom::MassProperties> props = geom::mass_properties(box.value());
  REQUIRE(props.has_value());
  CHECK(props.value().volume == doctest::Approx(1.0).epsilon(1e-10));
  CHECK(props.value().centroid[0] == doctest::Approx(0.5).epsilon(1e-9));
  CHECK(props.value().centroid[1] == doctest::Approx(0.5).epsilon(1e-9));
  CHECK(props.value().centroid[2] == doctest::Approx(0.5).epsilon(1e-9));
}

TEST_CASE("nurbs measure: a hexagonal prism keeps its exact volume") {
  constexpr double side = 2.0;
  constexpr double height = 3.0;
  const geom::Result<geom::Brep> solid = hexagon_prism(side, height);
  REQUIRE(solid.has_value());

  const geom::ValidationReport report = geom::validate_topology(solid.value());
  CHECK(report.ok());

  // A regular hexagon with side a has area (3 sqrt(3) / 2) a^2.
  const double expected = 1.5 * std::sqrt(3.0) * side * side * height;
  const geom::SolidId solid_id = solid.value().solid_ids().front();
  const geom::Result<double> volume =
      geom::detail::curved_solid_volume(solid.value(), solid_id, 1e-9);
  REQUIRE(volume.has_value());
  CHECK(volume.value() == doctest::Approx(expected).epsilon(1e-10));

  const geom::Result<geom::MassProperties> props = geom::mass_properties(solid.value());
  REQUIRE(props.has_value());
  CHECK(props.value().volume == doctest::Approx(expected).epsilon(1e-7));
  CHECK(props.value().centroid[0] == doctest::Approx(0.0).epsilon(1e-7));
  CHECK(props.value().centroid[1] == doctest::Approx(0.0).epsilon(1e-7));
  CHECK(props.value().centroid[2] == doctest::Approx(0.5 * height).epsilon(1e-7));
}

// The capsule prism is the fixture that mixes straight walls with exact circular
// arcs: two planar caps whose loops carry `CircleCurve3` spans and four quarter
// patches per half circle. Its volume is the section area times the height, and
// the section area is exact by construction (trapezoids plus circular segments).
TEST_CASE("nurbs measure: a capsule prism keeps its exact arc-aware volume") {
  constexpr double width = 4.0;
  constexpr double height = 2.0;
  constexpr double depth = 3.0;
  const geom::Result<geom::Brep> solid = capsule_prism(width, height, depth);
  REQUIRE(solid.has_value());

  const geom::ValidationReport report = geom::validate_topology(solid.value());
  CHECK(report.ok());

  const double expected =
      geom::curved_profile_area(nurbs_fixtures::capsule_profile(width, height)) * depth;
  const double analytic_area =
      width * height + std::acos(-1.0) * (0.5 * height) * (0.5 * height);
  CHECK(expected == doctest::Approx(analytic_area * depth).epsilon(1e-12));
  const geom::SolidId solid_id = solid.value().solid_ids().front();
  const geom::Result<double> volume =
      geom::detail::curved_solid_volume(solid.value(), solid_id, 1e-9);
  REQUIRE(volume.has_value());
  CHECK(volume.value() == doctest::Approx(expected).epsilon(1e-10));
}

// A concave section: the L-shaped hexagon. Straight walls only, so the quadrature
// is exact up to rounding, but the reflex corner exercises the wall orientation
// rule on a concave loop.
TEST_CASE("nurbs measure: a concave hexagon prism keeps its exact volume") {
  constexpr double side = 2.0;
  constexpr double height = 3.0;
  const geom::Result<geom::Brep> solid = nurbs_fixtures::concave_hexagon_prism(side, height);
  REQUIRE(solid.has_value());
  CHECK(geom::validate_topology(solid.value()).ok());

  const double expected =
      geom::polygon_area2(nurbs_fixtures::concave_hexagon_profile(side)) * height;
  CHECK(expected == doctest::Approx(0.75 * side * side * height).epsilon(1e-12));
  const geom::SolidId solid_id = solid.value().solid_ids().front();
  const geom::Result<double> volume =
      geom::detail::curved_solid_volume(solid.value(), solid_id, 1e-9);
  REQUIRE(volume.has_value());
  CHECK(volume.value() == doctest::Approx(expected).epsilon(1e-10));
}

// A fully curved section: two quarter arcs and two cubic splines. The walls are
// NURBS tensor patches whose ring samples land on the parameter box only up to
// the projection tolerance; the trimmed mass path therefore needs the snapping
// the tessellator already does.
TEST_CASE("nurbs measure: a spline teardrop prism has mass properties") {
  const geom::Result<geom::Brep> prism = geom::extrude_curved_profile(
      geom::Plane3{geom::Vec3d{0.0, 0.0, 1.0}, 0.0}, nurbs_fixtures::spline_teardrop_profile(),
      3.0, 1e-7);
  REQUIRE(prism.has_value());
  const geom::Brep& brep = prism.value();
  const geom::Result<double> reference =
      geom::detail::curved_solid_volume(brep, brep.solid_ids().front(), 1e-7);
  REQUIRE(reference.has_value());
  const geom::Result<geom::MassProperties> properties = geom::mass_properties(brep);
  REQUIRE(properties.has_value());
  CHECK(std::fabs(properties.value().volume - reference.value()) <= 1e-7 * reference.value());
  CHECK(std::fabs(properties.value().centroid[2] - 1.5) <= 1e-6);
}
