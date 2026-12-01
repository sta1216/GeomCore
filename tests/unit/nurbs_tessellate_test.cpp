#include <doctest/doctest.h>

#include <geom/brep/curved_section.hpp>
#include <geom/brep/solid_editor.hpp>
#include <geom/brep/tessellate.hpp>
#include <geom/brep/topology.hpp>
#include <geom/core/result.hpp>
#include <geom/surfaces/plane.hpp>

#include <algorithm>
#include <cstdint>
#include <map>
#include <utility>
#include <vector>

#include "../support/nurbs_patch_fixtures.hpp"

namespace {

using geom::Brep;
using geom::TriMesh;

void check_watertight(const TriMesh& mesh) {
  std::map<std::pair<std::uint32_t, std::uint32_t>, int> uses;
  for (const auto& triangle : mesh.triangles) {
    for (int k = 0; k < 3; ++k) {
      const std::uint32_t a = triangle[static_cast<std::size_t>(k)];
      const std::uint32_t b = triangle[static_cast<std::size_t>((k + 1) % 3)];
      uses[{std::min(a, b), std::max(a, b)}] += 1;
    }
  }
  for (const auto& [edge, count] : uses) CHECK(count == 2);
}

}  // namespace

TEST_CASE("nurbs tessellate: a bilinear cube is watertight") {
  const geom::Result<Brep> box = nurbs_fixtures::fixture_bilinear_box();
  REQUIRE(box.has_value());
  geom::TessellationOptions options;
  options.deflection = 0.1;
  const geom::Result<TriMesh> mesh = geom::tessellate(box.value(), options);
  REQUIRE(mesh.has_value());
  CHECK(mesh.value().triangles.size() >= 12u);
  check_watertight(mesh.value());
  for (const auto& triangle : mesh.value().triangles) {
    for (const std::uint32_t index : triangle) CHECK(index < mesh.value().positions.size());
  }
}

TEST_CASE("nurbs tessellate: a coarser deflection produces no more triangles") {
  const geom::Result<Brep> box = nurbs_fixtures::fixture_bilinear_box();
  REQUIRE(box.has_value());
  geom::TessellationOptions fine_options;
  fine_options.deflection = 0.01;
  geom::TessellationOptions coarse_options;
  coarse_options.deflection = 0.5;
  const geom::Result<TriMesh> fine = geom::tessellate(box.value(), fine_options);
  const geom::Result<TriMesh> coarse = geom::tessellate(box.value(), coarse_options);
  REQUIRE(fine.has_value());
  REQUIRE(coarse.has_value());
  CHECK(coarse.value().triangles.size() <= fine.value().triangles.size());
}

TEST_CASE("nurbs tessellate: no face is rejected as an unsupported surface") {
  const geom::Result<Brep> box = nurbs_fixtures::fixture_bilinear_box();
  REQUIRE(box.has_value());
  const geom::Result<TriMesh> mesh = geom::tessellate(box.value(), geom::TessellationOptions{});
  REQUIRE(mesh.has_value());
  CHECK_FALSE(mesh.value().triangles.empty());
}

TEST_CASE("nurbs tessellate: a spline teardrop prism is watertight") {
  const geom::Result<Brep> prism = geom::extrude_curved_profile(
      geom::Plane3{geom::Vec3d{0.0, 0.0, 1.0}, 0.0}, nurbs_fixtures::spline_teardrop_profile(),
      3.0, 1e-7);
  REQUIRE(prism.has_value());
  geom::TessellationOptions options;
  options.deflection = 1e-2;
  const geom::Result<TriMesh> mesh = geom::tessellate(prism.value(), options);
  REQUIRE(mesh.has_value());
  CHECK(mesh.value().triangles.size() > 0u);
  check_watertight(mesh.value());
  for (const auto& triangle : mesh.value().triangles) {
    for (const std::uint32_t index : triangle) CHECK(index < mesh.value().positions.size());
  }
}

TEST_CASE("nurbs tessellate: a teardrop prism has no more triangles when coarse") {
  const geom::Result<Brep> prism = geom::extrude_curved_profile(
      geom::Plane3{geom::Vec3d{0.0, 0.0, 1.0}, 0.0}, nurbs_fixtures::spline_teardrop_profile(),
      3.0, 1e-7);
  REQUIRE(prism.has_value());
  geom::TessellationOptions fine_options;
  fine_options.deflection = 1e-3;
  geom::TessellationOptions coarse_options;
  coarse_options.deflection = 1e-1;
  const geom::Result<TriMesh> fine = geom::tessellate(prism.value(), fine_options);
  const geom::Result<TriMesh> coarse = geom::tessellate(prism.value(), coarse_options);
  REQUIRE(fine.has_value());
  REQUIRE(coarse.has_value());
  check_watertight(fine.value());
  check_watertight(coarse.value());
  CHECK(coarse.value().triangles.size() <= fine.value().triangles.size());
}

TEST_CASE("nurbs tessellate: a closed NURBS edge keeps a three-vertex ring") {
  geom::SolidEditor editor;
  const std::uint32_t curve = editor.add_curve(
      geom::NurbsCurve(3, {0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0},
                       {geom::Point3d{1.0, 0.0, 0.0}, geom::Point3d{0.0, 1.0, 0.0},
                        geom::Point3d{-1.0, 0.0, 0.0}, geom::Point3d{1.0, 0.0, 0.0}},
                       {1.0, 1.0, 1.0, 1.0}));
  const geom::Result<geom::VertexId> vertex = editor.add_vertex(geom::Point3d{1.0, 0.0, 0.0}, 0.0);
  REQUIRE(vertex.has_value());
  const geom::Result<geom::EdgeId> edge =
      editor.add_edge(vertex.value(), vertex.value(), curve, 0.0, 1.0, 1e-9);
  REQUIRE(edge.has_value());
  // A deflection so coarse that the sampler would only return the two ends: the
  // closed edge must still produce at least three ring vertices.
  const geom::Result<std::vector<geom::Point3d>> samples =
      geom::detail::tessellate_sample_edge(editor.brep(), edge.value(), 1e9);
  REQUIRE(samples.has_value());
  CHECK(samples.value().size() >= 3u);
}

TEST_CASE("nurbs tessellate: the rectilinear ring snap moves only box-line samples") {
  std::vector<geom::Point2d> ulp{{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 0.99999999999999989}};
  geom::detail::tessellate_snap_rectilinear_ring(ulp);
  CHECK(ulp[3][1] == 1.0);

  // A ring thinner than the snap tolerance is left alone instead of collapsing
  // onto a single line.
  std::vector<geom::Point2d> thin{{0.0, 0.0}, {1.0, 0.0}, {1.0, 1e-12}, {0.0, 1e-12}};
  geom::detail::tessellate_snap_rectilinear_ring(thin);
  CHECK(thin[1][1] == 0.0);
  CHECK(thin[2][1] == 1e-12);
  CHECK(thin[3][1] == 1e-12);
}