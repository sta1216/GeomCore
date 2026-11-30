#include <doctest/doctest.h>

#include <geom/brep/curved_section.hpp>
#include <geom/brep/detail/curved_volume.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/validate.hpp>
#include <geom/cgeom/curved_profile2.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/core/error.hpp>
#include <geom/core/result.hpp>
#include <geom/surfaces/nurbs_surface.hpp>
#include <geom/surfaces/plane.hpp>

#include <cmath>
#include <cstddef>
#include <limits>
#include <string_view>
#include <variant>
#include <vector>

#include "../support/nurbs_patch_fixtures.hpp"

namespace {

using geom::Brep;
using geom::CurvedProfile2d;
using geom::Plane3;
using geom::Vec3d;

// The assembler stores a curved edge boundary as a pcurve polyline, so the
// measured volume of a solid with curved caps carries the chord error of that
// polyline: it scales with the assembly tolerance (2.7e-8 relative for the
// teardrop at 1e-7) while a straight rectangle stays exact to 1e-12.
constexpr double kTolerance = 1e-7;
constexpr double kVolumeGap = 1e-6;

Plane3 section_plane(double offset) { return Plane3{Vec3d{0.0, 0.0, 1.0}, offset}; }

// Wall faces are the ones whose surface is a tensor-product NURBS patch; the two
// caps stay on their section planes.
std::size_t wall_face_count(const Brep& brep) {
  std::size_t count = 0;
  for (const geom::FaceId id : brep.face_ids()) {
    const geom::SurfaceGeometry& surface = brep.geometry().surfaces[brep.face(id).surface];
    if (std::holds_alternative<geom::NurbsSurface>(surface)) ++count;
  }
  return count;
}

double solid_volume(const Brep& brep) {
  const geom::Result<double> volume =
      geom::detail::curved_solid_volume(brep, brep.solid_ids().front(), kTolerance);
  REQUIRE(volume.has_value());
  return volume.value();
}

double relative_gap(double actual, double expected) {
  return std::fabs(actual - expected) / std::fabs(expected);
}

bool same_vertices(const Brep& lhs, const Brep& rhs) {
  if (lhs.vertex_ids().size() != rhs.vertex_ids().size()) return false;
  for (const geom::VertexId id : lhs.vertex_ids()) {
    const geom::Point3d& left = lhs.vertex(id).point;
    const geom::Point3d& right = rhs.vertex(id).point;
    if (left[0] != right[0] || left[1] != right[1] || left[2] != right[2]) return false;
  }
  return true;
}

}  // namespace

TEST_CASE("nurbs profile prism: a spline teardrop keeps its volume") {
  const CurvedProfile2d profile = nurbs_fixtures::spline_teardrop_profile();
  const geom::Result<Brep> solid =
      geom::extrude_curved_profile(section_plane(0.0), profile, 3.0, kTolerance);
  REQUIRE(solid.has_value());

  CHECK(geom::validate_topology(solid.value()).ok());
  CHECK(solid.value().face_count() == 6u);
  CHECK(wall_face_count(solid.value()) == 4u);
  // A prism over an n-gon section has 2n vertices and 3n edges.
  CHECK(solid.value().vertex_count() == 8u);
  CHECK(solid.value().edge_count() == 12u);

  const double expected = geom::curved_profile_area(profile) * 3.0;
  CHECK(relative_gap(solid_volume(solid.value()), expected) <= kVolumeGap);
}

TEST_CASE("nurbs profile prism: a clockwise section is normalised") {
  const CurvedProfile2d counter_clockwise = nurbs_fixtures::spline_teardrop_profile();
  const CurvedProfile2d clockwise = nurbs_fixtures::mirrored_profile(counter_clockwise);
  REQUIRE(geom::validate_curved_profile(clockwise).has_value());
  const geom::Result<Brep> solid =
      geom::extrude_curved_profile(section_plane(0.0), clockwise, 3.0, kTolerance);
  REQUIRE(solid.has_value());

  CHECK(geom::validate_topology(solid.value()).ok());
  CHECK(solid.value().face_count() == 6u);
  CHECK(wall_face_count(solid.value()) == 4u);
  const double expected = geom::curved_profile_area(counter_clockwise) * 3.0;
  CHECK(relative_gap(solid_volume(solid.value()), expected) <= kVolumeGap);
}

TEST_CASE("nurbs profile prism: a wide knot range is renormalised") {
  const CurvedProfile2d unit = nurbs_fixtures::spline_teardrop_profile();
  const CurvedProfile2d wide = nurbs_fixtures::scaled_knots(unit, 10.0);
  REQUIRE(geom::validate_curved_profile(wide).has_value());
  const geom::Result<Brep> solid =
      geom::extrude_curved_profile(section_plane(0.0), wide, 2.0, kTolerance);
  REQUIRE(solid.has_value());

  CHECK(geom::validate_topology(solid.value()).ok());
  CHECK(solid.value().face_count() == 6u);
  const double expected = geom::curved_profile_area(wide) * 2.0;
  CHECK(relative_gap(solid_volume(solid.value()), expected) <= kVolumeGap);
}

TEST_CASE("nurbs profile prism: a spline notch assembles") {
  const CurvedProfile2d profile = nurbs_fixtures::spline_notch_profile();
  REQUIRE(geom::validate_curved_profile(profile).has_value());
  const geom::Result<Brep> solid =
      geom::extrude_curved_profile(section_plane(0.0), profile, 2.0, kTolerance);
  REQUIRE(solid.has_value());

  CHECK(geom::validate_topology(solid.value()).ok());
  CHECK(solid.value().face_count() == 10u);
  CHECK(wall_face_count(solid.value()) == 8u);
  CHECK(solid.value().vertex_count() == 16u);
  CHECK(solid.value().edge_count() == 24u);
}

TEST_CASE("nurbs profile prism: is deterministic") {
  const CurvedProfile2d profile = nurbs_fixtures::spline_teardrop_profile();
  const geom::Result<Brep> first =
      geom::extrude_curved_profile(section_plane(0.0), profile, 1.5, kTolerance);
  const geom::Result<Brep> second =
      geom::extrude_curved_profile(section_plane(0.0), profile, 1.5, kTolerance);
  REQUIRE(first.has_value());
  REQUIRE(second.has_value());

  CHECK(first.value().vertex_count() == second.value().vertex_count());
  CHECK(first.value().edge_count() == second.value().edge_count());
  CHECK(first.value().face_count() == second.value().face_count());
  CHECK(wall_face_count(first.value()) == wall_face_count(second.value()));
  CHECK(same_vertices(first.value(), second.value()));
}

TEST_CASE("nurbs profile prism: a straight rectangle section is exact") {
  geom::Polygon2d rectangle;
  rectangle.vertices = {geom::Point2d{0.0, 0.0}, geom::Point2d{2.0, 0.0},
                        geom::Point2d{2.0, 1.5}, geom::Point2d{0.0, 1.5}};
  rectangle.ring_starts = {0u, 4u};
  const CurvedProfile2d profile = geom::curved_profile_from_polygon2(rectangle);
  const geom::Result<Brep> solid =
      geom::extrude_curved_profile(section_plane(0.0), profile, 2.0, kTolerance);
  REQUIRE(solid.has_value());
  CHECK(geom::validate_topology(solid.value()).ok());
  CHECK(solid.value().face_count() == 6u);
  CHECK(relative_gap(solid_volume(solid.value()), 2.0 * 1.5 * 2.0) <= 1e-9);
}

TEST_CASE("nurbs profile prism: rejects a self-intersecting section") {
  const geom::Result<Brep> solid = geom::extrude_curved_profile(
      section_plane(0.0), nurbs_fixtures::self_intersecting_profile(), 1.0, kTolerance);
  REQUIRE_FALSE(solid.has_value());
  CHECK(solid.error().code == geom::Errc::degenerate);
  CHECK(std::string_view(solid.error().message) ==
        "curved_profile: section is not a simple loop");
}

TEST_CASE("nurbs profile prism: rejects invalid tolerance, height and plane") {
  const CurvedProfile2d profile = nurbs_fixtures::spline_teardrop_profile();

  const geom::Result<Brep> bad_tolerance =
      geom::extrude_curved_profile(section_plane(0.0), profile, 1.0, 0.0);
  REQUIRE_FALSE(bad_tolerance.has_value());
  CHECK(bad_tolerance.error().code == geom::Errc::tolerance_violation);
  CHECK(std::string_view(bad_tolerance.error().message) ==
        "extrude_curved_profile: tolerance must be finite and positive");

  const geom::Result<Brep> bad_height =
      geom::extrude_curved_profile(section_plane(0.0), profile, -1.0, kTolerance);
  REQUIRE_FALSE(bad_height.has_value());
  CHECK(bad_height.error().code == geom::Errc::tolerance_violation);
  CHECK(std::string_view(bad_height.error().message) ==
        "extrude_curved_profile: height must be finite and positive");

  const double nan = std::numeric_limits<double>::quiet_NaN();
  const geom::Result<Brep> bad_plane =
      geom::extrude_curved_profile(Plane3{Vec3d{nan, 0.0, 1.0}, 0.0}, profile, 1.0, kTolerance);
  REQUIRE_FALSE(bad_plane.has_value());
  CHECK(bad_plane.error().code == geom::Errc::non_finite);
  CHECK(std::string_view(bad_plane.error().message) ==
        "extrude_curved_profile: plane normal is not finite");
}
