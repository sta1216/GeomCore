#include <doctest/doctest.h>

#include <geom/brep/assemble_curved.hpp>
#include <geom/brep/heal.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/validate.hpp>
#include <geom/core/result.hpp>
#include <geom/surfaces/nurbs_surface.hpp>

#include <cstddef>
#include <string_view>
#include <vector>

#include "../support/nurbs_patch_fixtures.hpp"

namespace {

using geom::Brep;
using geom::CurvedAssembledFace;
using geom::NurbsSurface;
using geom::Point3d;
using geom::SurfaceGeometry;

// The unit cube's faces, with one face's shared corner moved along z. The
// patch stays exact; only the welded vertex disagrees, so the two faces that
// meet there no longer share an edge.
std::vector<CurvedAssembledFace> box_faces_with_moved_corner(double delta) {
  std::vector<CurvedAssembledFace> faces = nurbs_fixtures::fixture_bilinear_box_faces();
  Point3d& corner = faces[0].loops[0][1];
  corner[2] += delta;
  return faces;
}
}  // namespace

TEST_CASE("nurbs assemble: a bilinear cube assembles and validates") {
  const geom::Result<Brep> box = nurbs_fixtures::fixture_bilinear_box();
  REQUIRE(box.has_value());
  CHECK(box.value().vertex_count() == 8u);
  CHECK(box.value().edge_count() == 12u);
  CHECK(box.value().face_count() == 6u);
  CHECK(geom::validate_topology(box.value()).ok());
}

TEST_CASE("nurbs assemble: every cube face keeps a valid NURBS patch") {
  // The cube's six patches differ, so the assembler must not collapse them;
  // the shared-surface branch is exercised directly in the next case.
  const geom::Result<Brep> box = nurbs_fixtures::fixture_bilinear_box();
  REQUIRE(box.has_value());
  const geom::GeometryStore& store = box.value().geometry();
  REQUIRE(store.surfaces.size() == 6u);
  for (const geom::SurfaceGeometry& surface : store.surfaces) {
    REQUIRE(std::holds_alternative<NurbsSurface>(surface));
    CHECK(std::get<NurbsSurface>(surface).is_valid());
  }
}

TEST_CASE("nurbs assemble: patches differing by a moved control point are not the same surface") {
  const std::vector<CurvedAssembledFace> faces = nurbs_fixtures::fixture_bilinear_box_faces();
  const NurbsSurface& a = std::get<NurbsSurface>(faces[0].surface);
  const NurbsSurface& b = std::get<NurbsSurface>(faces[1].surface);
  CHECK_FALSE(geom::detail::assemble_curved_detail::assemble_curved_same_surface(faces[0].surface, faces[1].surface, 1e-9));

  // A copy with one control point moved by more than the tolerance is a
  // different surface; moving it less than the tolerance keeps them equal.
  std::vector<Point3d> control;
  for (std::size_t i = 0; i < a.nu(); ++i) {
    for (std::size_t j = 0; j < a.nv(); ++j) control.push_back(a.control(i, j));
  }
  control[0][0] += 1e-3;
  const SurfaceGeometry moved =
      NurbsSurface(1, 1, {0.0, 0.0, 1.0, 1.0}, {0.0, 0.0, 1.0, 1.0}, control,
                   {1.0, 1.0, 1.0, 1.0});
  CHECK_FALSE(geom::detail::assemble_curved_detail::assemble_curved_same_surface(faces[0].surface, moved, 1e-9));

  control[0][0] -= 1e-3 - 1e-12;
  const SurfaceGeometry nearly_same =
      NurbsSurface(1, 1, {0.0, 0.0, 1.0, 1.0}, {0.0, 0.0, 1.0, 1.0}, control,
                   {1.0, 1.0, 1.0, 1.0});
  CHECK(geom::detail::assemble_curved_detail::assemble_curved_same_surface(faces[0].surface, nearly_same, 1e-9));
  (void)b;
}

TEST_CASE("nurbs assemble: a moved corner leaves an edge used once") {
  // A 1e-3 move on a shared corner is far above the weld tolerance, so the two
  // faces that meet there no longer share an edge.
  const std::vector<CurvedAssembledFace> faces = box_faces_with_moved_corner(1e-3);
  const geom::Result<Brep> box = geom::assemble_curved_solid(faces, 1e-9);
  REQUIRE_FALSE(box.has_value());
  CHECK(box.error().code == geom::Errc::invalid_topology);
  CHECK(std::string_view(box.error().message) == "assemble_curved_solid: edge is used once");
}

TEST_CASE("nurbs assemble: heal still pins its message") {
  const geom::Result<Brep> box = nurbs_fixtures::fixture_bilinear_box();
  REQUIRE(box.has_value());
  geom::HealOptions options;
  options.tolerance = 1e-9;
  const geom::Result<geom::HealResult> healed =
      geom::heal_brep(box.value(), box.value().solid_ids().front(), options);
  REQUIRE_FALSE(healed.has_value());
  CHECK(healed.error().code == geom::Errc::unsupported);
  CHECK(std::string_view(healed.error().message) ==
        "heal_brep: surface type is not supported yet");
}

// A rounded square mixes straight walls with convex quarter-circle corners; the
// caps carry the arcs as `CircleCurve3` spans and every wall is a NURBS patch.
TEST_CASE("nurbs assemble: a rounded square prism assembles") {
  const geom::Result<geom::Brep> solid = nurbs_fixtures::rounded_square_prism(4.0, 1.0, 2.0);
  REQUIRE(solid.has_value());
  CHECK(geom::validate_topology(solid.value()).ok());
  CHECK(solid.value().geometry().surfaces.size() == 10u);
}
