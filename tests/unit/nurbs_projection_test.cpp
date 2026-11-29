#include <doctest/doctest.h>

#include <cmath>
#include <cstddef>
#include <string_view>
#include <vector>

#include <geom/brep/face_uv.hpp>
#include <geom/brep/solid_editor.hpp>
#include <geom/brep/topology.hpp>
#include <geom/core/error.hpp>
#include <geom/curves/analytic_curve.hpp>
#include <geom/primitives/point.hpp>
#include <geom/surfaces/nurbs_projection.hpp>
#include <geom/surfaces/nurbs_surface.hpp>

#include "../support/nurbs_patch_fixtures.hpp"

namespace {

using geom::detail::FaceUvProjection;
using geom::NurbsSurface;
using geom::Point2d;
using geom::Point3d;

constexpr double kPi = 3.14159265358979323846;

// One face on an invalid NURBS surface. The 3D corners are hardcoded because
// eval() is undefined behaviour on an invalid patch; only face_uv_projection
// is exercised, and it must reject the surface before anything evaluates it.
geom::Brep make_invalid_nurbs_solid() {
  geom::SolidEditor editor;
  const std::uint32_t surface = editor.add_surface(nurbs_fixtures::fixture_invalid_patch());
  const Point3d corners[4] = {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}, {0.0, 1.0, 0.0}};
  const Point2d parameters[4] = {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}};
  std::vector<geom::CoedgeSpec> coedges;
  for (int i = 0; i < 4; ++i) {
    const geom::VertexId from = editor.add_vertex(corners[i], 0.0).value();
    const geom::VertexId to = editor.add_vertex(corners[(i + 1) % 4], 0.0).value();
    const geom::Vec3d direction{corners[(i + 1) % 4][0] - corners[i][0],
                                corners[(i + 1) % 4][1] - corners[i][1],
                                corners[(i + 1) % 4][2] - corners[i][2]};
    const std::uint32_t curve = editor.add_curve(geom::LineCurve3{corners[i], direction});
    const geom::EdgeId edge = editor.add_edge(from, to, curve, 0.0, 1.0, 0.0).value();
    const std::uint32_t pcurve =
        editor.add_pcurve(geom::Pcurve2d{parameters[i], parameters[(i + 1) % 4]});
    coedges.push_back(geom::CoedgeSpec{edge, false, pcurve, 0.0});
  }
  const geom::FaceId face = editor.add_face(surface, false, 0.0).value();
  editor.add_loop(face, coedges, true).value();
  return editor.brep();
}

}  // namespace

TEST_CASE("nurbs projection: round trip on a bilinear patch") {
  const NurbsSurface patch = nurbs_fixtures::fixture_bilinear_patch();
  for (double u : {0.0, 0.25, 0.5, 0.75, 1.0}) {
    for (double v : {0.0, 0.5, 1.0}) {
      const Point3d p = patch.eval(u, v);
      const geom::Result<Point2d> uv = geom::nurbs_project_point(patch, p, Point2d{0.5, 0.5}, 2.0,
                                                                 1e-12);
      REQUIRE(uv);
      CHECK(uv.value()[0] == doctest::Approx(u).epsilon(1e-9));
      CHECK(uv.value()[1] == doctest::Approx(v).epsilon(1e-9));
    }
  }
}

TEST_CASE("nurbs projection: round trip on a rational arc patch") {
  const NurbsSurface patch = nurbs_fixtures::fixture_arc_patch(2.0, kPi);
  const Point3d p = patch.eval(0.3, 0.7);
  const geom::Result<Point2d> uv = geom::nurbs_project_point(patch, p, Point2d{0.5, 0.5}, 4.0, 1e-12);
  REQUIRE(uv);
  CHECK(uv.value()[0] == doctest::Approx(0.3).epsilon(1e-9));
  CHECK(uv.value()[1] == doctest::Approx(0.7).epsilon(1e-9));
}

TEST_CASE("nurbs projection: a corner converges from a far seed") {
  const NurbsSurface patch = nurbs_fixtures::fixture_arc_patch(2.0, kPi);
  const geom::Result<Point2d> uv =
      geom::nurbs_project_point(patch, patch.eval(1.0, 1.0), Point2d{0.0, 0.0}, 4.0, 1e-12);
  REQUIRE(uv);
  CHECK(uv.value()[0] == doctest::Approx(1.0).epsilon(1e-7));
  CHECK(uv.value()[1] == doctest::Approx(1.0).epsilon(1e-7));
}

TEST_CASE("nurbs projection: a point off the surface does not converge") {
  const NurbsSurface patch = nurbs_fixtures::fixture_bilinear_patch();
  const geom::Result<Point2d> uv =
      geom::nurbs_project_point(patch, Point3d{0.5, 0.5, 1.0}, Point2d{0.5, 0.5}, 2.0, 1e-12);
  REQUIRE(!uv);
  CHECK(uv.error().code == geom::Errc::unsupported);
  CHECK(std::string_view(uv.error().message) == "NURBS projection did not converge");
}

TEST_CASE("nurbs domain: a patch wider than pi is rejected") {
  const geom::Brep brep = nurbs_fixtures::make_single_face_solid(
      nurbs_fixtures::fixture_wide_patch(1.5 * kPi), nurbs_fixtures::loops_uv_rectangle());
  const geom::Result<std::vector<geom::FaceUvLoop>> loops =
      geom::face_loops_uv(brep, brep.face_ids().front(), 1e-9);
  REQUIRE(!loops);
  CHECK(loops.error().code == geom::Errc::unsupported);
  CHECK(std::string_view(loops.error().message) ==
        "face_loops_uv: NURBS patch u domain must be at most pi");
}

TEST_CASE("nurbs domain: an invalid surface is rejected") {
  const geom::Brep brep = make_invalid_nurbs_solid();
  const geom::Result<std::vector<geom::FaceUvLoop>> loops =
      geom::face_loops_uv(brep, brep.face_ids().front(), 1e-9);
  REQUIRE(!loops);
  CHECK(loops.error().code == geom::Errc::degenerate);
  CHECK(std::string_view(loops.error().message) == "face_loops_uv: NURBS surface is not valid");
}

TEST_CASE("nurbs domain: a loop outside the parameter domain is rejected") {
  const geom::Brep brep = nurbs_fixtures::make_single_face_solid(
      nurbs_fixtures::fixture_bilinear_patch(),
      {{Point2d{0.0, 0.0}, Point2d{1.2, 0.0}, Point2d{1.2, 1.0}, Point2d{0.0, 1.0}}});
  const geom::Result<std::vector<geom::FaceUvLoop>> loops =
      geom::face_loops_uv(brep, brep.face_ids().front(), 1e-9);
  REQUIRE(!loops);
  CHECK(loops.error().code == geom::Errc::unsupported);
  CHECK(std::string_view(loops.error().message) ==
        "face_loops_uv: loop leaves the NURBS parameter domain");
}

TEST_CASE("nurbs domain: a singular patch is rejected") {
  const geom::Brep brep = nurbs_fixtures::make_single_face_solid(
      nurbs_fixtures::fixture_centre_singular_patch(),
      {{Point2d{0.1, 0.1}, Point2d{0.9, 0.1}, Point2d{0.9, 0.9}, Point2d{0.1, 0.9}}});
  const geom::Result<std::vector<geom::FaceUvLoop>> loops =
      geom::face_loops_uv(brep, brep.face_ids().front(), 1e-9);
  REQUIRE(!loops);
  CHECK(loops.error().code == geom::Errc::unsupported);
  CHECK(std::string_view(loops.error().message) ==
        "face_loops_uv: NURBS patch has a singular point");
}

TEST_CASE("nurbs domain: projection and evaluation agree through the wrapper") {
  const NurbsSurface patch = nurbs_fixtures::fixture_arc_patch(3.0, 0.5 * kPi);
  const geom::SurfaceGeometry surface = patch;
  FaceUvProjection projection;
  projection.surface = &surface;
  projection.tolerance = 1e-9;
  projection.is_nurbs = true;
  for (double u : {0.0, 0.4, 1.0}) {
    for (double v : {0.0, 0.6, 1.0}) {
      const Point3d p = patch.eval(u, v);
      const geom::Result<Point2d> uv = geom::detail::face_uv_project(projection, p, 0.0, false);
      REQUIRE(uv);
      const Point3d back = geom::detail::face_uv_eval(projection, uv.value());
      CHECK(back[0] == doctest::Approx(p[0]).epsilon(1e-9));
      CHECK(back[1] == doctest::Approx(p[1]).epsilon(1e-9));
      CHECK(back[2] == doctest::Approx(p[2]).epsilon(1e-9));
    }
  }
}
