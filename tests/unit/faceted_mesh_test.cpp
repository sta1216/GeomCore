#include <doctest/doctest.h>

#include <cstddef>
#include <cstdint>
#include <vector>

#include <geom/brep/detail/faceted_mesh.hpp>
#include <geom/brep/plane_frame.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/cgeom/triangulate2.hpp>
#include <geom/primitives/point.hpp>
#include <geom/primitives/vec.hpp>

namespace {

using namespace geom;

// 2x2 square in the XY plane, counter-clockwise.
Polygon2d square_profile() {
  Polygon2d profile;
  profile.vertices = {{0.0, 0.0}, {2.0, 0.0}, {2.0, 2.0}, {0.0, 2.0}};
  profile.ring_starts = {0u, 4u};
  return profile;
}

std::vector<detail::SectionFrame> two_sections(double height) {
  std::vector<detail::SectionFrame> sections(2);
  for (std::size_t i = 0; i < sections.size(); ++i) {
    sections[i].origin = Point3d{0.0, 0.0, height * static_cast<double>(i)};
    sections[i].normal = Vec3d{0.0, 0.0, 1.0};
    detail::plane_frame_basis(sections[i].normal, sections[i].u, sections[i].v);
  }
  return sections;
}

}  // namespace

TEST_CASE("faceted_mesh builds two caps and two triangles per edge") {
  const Polygon2d profile = square_profile();
  const std::vector<std::uint32_t> ring_sizes{4u};
  const detail::FacetedMesh mesh =
      detail::faceted_mesh(two_sections(3.0), profile, Triangulation2{}, ring_sizes);

  CHECK(mesh.faces.size() == 10u);  // 2 caps + 8 band triangles
  CHECK(mesh.facets.size() == 8u);
  CHECK(mesh.faces[0].normal[2] == doctest::Approx(-1.0).epsilon(1e-12));
  CHECK(mesh.faces[1].normal[2] == doctest::Approx(1.0).epsilon(1e-12));
  for (std::size_t i = 2; i < mesh.faces.size(); ++i) {
    CHECK(mesh.faces[i].outer.size() == 3u);
    CHECK(mesh.faces[i].triangulation.has_value() == false);
  }
  for (const detail::FacetTriangle& facet : mesh.facets) {
    CHECK(facet.owner >= 0);
    CHECK(facet.owner < 8);
  }
}

TEST_CASE("faceted_mesh records cap facets only when it has a triangulation") {
  const Polygon2d profile = square_profile();
  const std::vector<std::uint32_t> ring_sizes{4u};
  const Triangulation2 certificate = triangulate_polygon2(profile);
  REQUIRE(certificate.ok);
  const detail::FacetedMesh mesh = detail::faceted_mesh(
      two_sections(3.0), profile, certificate, ring_sizes);

  CHECK(mesh.facets.size() == 8u + 2u * certificate.triangles.size());
  CHECK(mesh.faces[0].triangulation.has_value());
  CHECK(mesh.faces[1].triangulation.has_value());
  for (const detail::FacetTriangle& facet : mesh.facets) {
    if (facet.owner < 0 || facet.owner == 8) {
      CHECK(norm2(facet.expected) == doctest::Approx(0.0).epsilon(1e-12));
    }
  }
}

TEST_CASE("faceted_mesh keeps the band normals pointing out of the material") {
  const Polygon2d profile = square_profile();
  const std::vector<std::uint32_t> ring_sizes{4u};
  const detail::FacetedMesh mesh = detail::faceted_mesh(
      two_sections(3.0), profile, Triangulation2{}, ring_sizes);

  // The frame maps the profile plane with a rotation, so the reference point for
  // "outward" is the mapped ring's own centroid, not an assumed axis.
  const std::vector<Point3d>& ring0 = mesh.faces[0].outer;
  Point3d centre{0.0, 0.0, 0.0};
  for (const Point3d& point : ring0) {
    centre[0] += point[0] / static_cast<double>(ring0.size());
    centre[1] += point[1] / static_cast<double>(ring0.size());
  }
  for (std::size_t i = 2; i < mesh.faces.size(); ++i) {
    const std::vector<Point3d>& ring = mesh.faces[i].outer;
    const Point3d facet_centre{(ring[0][0] + ring[1][0] + ring[2][0]) / 3.0,
                               (ring[0][1] + ring[1][1] + ring[2][1]) / 3.0,
                               0.0};
    const Vec3d radial = facet_centre - centre;
    CHECK(dot(mesh.faces[i].normal, radial) > 0.0);
  }
}
