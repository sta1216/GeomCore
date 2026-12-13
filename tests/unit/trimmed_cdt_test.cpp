#include <doctest/doctest.h>

#include <geom/brep/trimmed_cdt.hpp>
#include <geom/brep/trimmed_domain.hpp>
#include <geom/core/result.hpp>

#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <optional>
#include <ostream>
#include <string_view>
#include <utility>
#include <vector>

namespace {

constexpr double kTolerance = 1e-12;

geom::TrimmedBoundary square_ring(double u0, double v0, double u1, double v1, bool outer) {
  geom::TrimmedBoundary boundary;
  boundary.outer = outer;
  boundary.points = {{u0, v0}, {u1, v0}, {u1, v1}, {u0, v1}};
  boundary.arcs.assign(boundary.points.size(), std::nullopt);
  return boundary;
}

double mesh_area(const geom::TrimmedUvTriangulation& mesh) {
  double twice = 0.0;
  for (const std::array<std::uint32_t, 3>& triangle : mesh.triangles) {
    const geom::Point2d& a = mesh.points[triangle[0]];
    const geom::Point2d& b = mesh.points[triangle[1]];
    const geom::Point2d& c = mesh.points[triangle[2]];
    twice += (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
  }
  return 0.5 * twice;
}

// How many triangles carry each undirected edge.
std::map<std::pair<std::uint32_t, std::uint32_t>, std::size_t> mesh_edges(
    const geom::TrimmedUvTriangulation& mesh) {
  std::map<std::pair<std::uint32_t, std::uint32_t>, std::size_t> edges;
  for (const std::array<std::uint32_t, 3>& triangle : mesh.triangles) {
    for (int k = 0; k < 3; ++k) {
      std::uint32_t a = triangle[k];
      std::uint32_t b = triangle[(k + 1) % 3];
      if (a > b) std::swap(a, b);
      ++edges[{a, b}];
    }
  }
  return edges;
}

// The same order `mesh_edges` stores, so a lookup by the ring's own (i, i + 1)
// pair finds the edge.
std::pair<std::uint32_t, std::uint32_t> mesh_edge_key(std::uint32_t a, std::uint32_t b) {
  if (a > b) std::swap(a, b);
  return {a, b};
}

}  // namespace

TEST_CASE("trimmed cdt: a quad domain meshes with every constraint edge once") {
  const std::vector<geom::TrimmedBoundary> boundaries{square_ring(0.0, 0.0, 2.0, 1.0, true)};
  const geom::Result<geom::TrimmedUvTriangulation> mesh =
      geom::detail::triangulate_trimmed_domain_cdt(boundaries, 0.0);
  REQUIRE(mesh.has_value());
  // The pool keeps every ring sample, in boundary order, so the tessellation can
  // map its uv samples to 3D by index.
  REQUIRE(mesh.value().points.size() == 4u);
  REQUIRE(mesh.value().triangles.size() == 2u);
  CHECK(std::fabs(mesh_area(mesh.value()) - 2.0) <= kTolerance);

  const auto edges = mesh_edges(mesh.value());
  for (std::uint32_t i = 0; i < 4u; ++i) {
    const std::uint32_t j = (i + 1u) % 4u;
    const auto found = edges.find(mesh_edge_key(i, j));
    REQUIRE(found != edges.end());
    CHECK(found->second == 1u);
  }
  CHECK(edges.size() == 5u);
}

TEST_CASE("trimmed cdt: a straight run keeps its samples in the prefix") {
  // The bottom edge is sampled three times. Only its endpoints can be mesh
  // vertices, because a collinear triple has no fan seed, but all three samples
  // stay in the pool prefix for the ring writer.
  geom::TrimmedBoundary boundary;
  boundary.outer = true;
  boundary.points = {{0.0, 0.0}, {1.0, 0.0}, {2.0, 0.0}, {2.0, 1.0}, {0.0, 1.0}};
  boundary.arcs.assign(boundary.points.size(), std::nullopt);
  const geom::Result<geom::TrimmedUvTriangulation> mesh =
      geom::detail::triangulate_trimmed_domain_cdt(std::vector<geom::TrimmedBoundary>{boundary}, 0.0);
  REQUIRE(mesh.has_value());
  REQUIRE(mesh.value().points.size() == 5u);
  CHECK(mesh.value().triangles.size() == 2u);
  CHECK(std::fabs(mesh_area(mesh.value()) - 2.0) <= kTolerance);
}

TEST_CASE("trimmed cdt: a hole is excluded from the mesh") {
  const std::vector<geom::TrimmedBoundary> boundaries{
      square_ring(0.0, 0.0, 4.0, 4.0, true), square_ring(1.0, 1.0, 3.0, 3.0, false)};
  const geom::Result<geom::TrimmedUvTriangulation> mesh =
      geom::detail::triangulate_trimmed_domain_cdt(boundaries, 0.0);
  REQUIRE(mesh.has_value());
  REQUIRE(mesh.value().points.size() == 8u);
  CHECK(std::fabs(mesh_area(mesh.value()) - 12.0) <= 1e-9);
}

TEST_CASE("trimmed cdt: an interior target adds points and leaves the boundary alone") {
  const std::vector<geom::TrimmedBoundary> boundaries{square_ring(0.0, 0.0, 4.0, 4.0, true)};
  const geom::Result<geom::TrimmedUvTriangulation> refined =
      geom::detail::triangulate_trimmed_domain_cdt(boundaries, 0.5);
  REQUIRE(refined.has_value());
  CHECK(refined.value().points.size() > 4u);
  // Measured 37 points and 64 triangles at this target; the bound only has to
  // leave room for a different refinement order.
  CHECK(refined.value().points.size() < 200u);
  // Refinement moves the interior, never the ring: the area is exact and the
  // four boundary edges are still mesh edges, each carried by one triangle.
  CHECK(std::fabs(mesh_area(refined.value()) - 16.0) <= 1e-9);
  const auto edges = mesh_edges(refined.value());
  for (std::uint32_t i = 0; i < 4u; ++i) {
    const std::uint32_t j = (i + 1u) % 4u;
    const auto found = edges.find(mesh_edge_key(i, j));
    REQUIRE(found != edges.end());
    CHECK(found->second == 1u);
  }
}

TEST_CASE("trimmed cdt: only one outer ring is allowed") {
  const std::vector<geom::TrimmedBoundary> boundaries{square_ring(0.0, 0.0, 1.0, 1.0, true),
                                                     square_ring(2.0, 2.0, 3.0, 3.0, true)};
  const geom::Result<geom::TrimmedUvTriangulation> mesh =
      geom::detail::triangulate_trimmed_domain_cdt(boundaries, 0.0);
  REQUIRE(!mesh.has_value());
  CHECK(mesh.error().code == geom::Errc::invalid_topology);
  CHECK(std::string_view(mesh.error().message) == "trimmed_cdt: exactly one outer ring is required");
}

TEST_CASE("trimmed cdt: a ring needs three points") {
  geom::TrimmedBoundary boundary;
  boundary.outer = true;
  boundary.points = {{0.0, 0.0}, {1.0, 0.0}};
  boundary.arcs.assign(boundary.points.size(), std::nullopt);
  const geom::Result<geom::TrimmedUvTriangulation> mesh =
      geom::detail::triangulate_trimmed_domain_cdt(std::vector<geom::TrimmedBoundary>{boundary}, 0.0);
  REQUIRE(!mesh.has_value());
  CHECK(mesh.error().code == geom::Errc::degenerate);
  CHECK(std::string_view(mesh.error().message) == "trimmed_cdt: a ring needs at least three points");
}

TEST_CASE("trimmed cdt: a straight ring is refused") {
  geom::TrimmedBoundary boundary;
  boundary.outer = true;
  boundary.points = {{0.0, 0.0}, {1.0, 0.0}, {2.0, 0.0}, {3.0, 0.0}};
  boundary.arcs.assign(boundary.points.size(), std::nullopt);
  const geom::Result<geom::TrimmedUvTriangulation> mesh =
      geom::detail::triangulate_trimmed_domain_cdt(std::vector<geom::TrimmedBoundary>{boundary}, 0.0);
  REQUIRE(!mesh.has_value());
  CHECK(mesh.error().code == geom::Errc::degenerate);
  CHECK(std::string_view(mesh.error().message) == "trimmed_cdt: a ring is a straight line");
}

TEST_CASE("trimmed cdt: a row collinear in the chart keeps its samples and tiles") {
  // This is the shape a trim curve makes when it runs along a chart axis: every
  // sample has the same v, so the row is collinear in the chart, while the curve
  // it samples is not straight in space, so the row cannot be dropped. The row
  // triangles then have areas around 1e-20 and the domain filter has to leave the
  // tiling alone: the mesh must still be the unit square, once.
  geom::TrimmedBoundary boundary;
  boundary.outer = true;
  constexpr std::size_t kRowSamples = 9u;
  std::vector<geom::Point3d> row_points;
  for (std::size_t i = 0; i < kRowSamples; ++i) {
    const double u = static_cast<double>(i) / static_cast<double>(kRowSamples - 1u);
    boundary.points.push_back({u, 0.0});
    // Straight in the chart, curved in space: a shallow arc below the row.
    row_points.push_back({u, -0.25 * u * (1.0 - u), 0.0});
  }
  boundary.points.push_back({1.0, 1.0});
  boundary.points.push_back({0.0, 1.0});
  row_points.push_back({1.0, 1.0, 0.0});
  row_points.push_back({0.0, 1.0, 0.0});
  boundary.arcs.assign(boundary.points.size(), std::nullopt);
  const geom::Result<geom::TrimmedUvTriangulation> mesh =
      geom::detail::triangulate_trimmed_domain_cdt(std::vector<geom::TrimmedBoundary>{boundary},
                                                   0.0, row_points);
  REQUIRE(mesh.has_value());
  REQUIRE(mesh.value().points.size() == 11u);
  // Eleven vertices and no interior point: exactly nine triangles, and the square
  // they tile is one unit wide and one unit tall.
  CHECK(mesh.value().triangles.size() == 9u);
  CHECK(mesh_area(mesh.value()) == doctest::Approx(1.0));
  // Every chord of the row is a boundary chord: used by exactly one triangle.
  const auto edges = mesh_edges(mesh.value());
  for (std::uint32_t i = 0; i + 1u < kRowSamples; ++i) {
    const auto found = edges.find(mesh_edge_key(i, i + 1u));
    REQUIRE(found != edges.end());
    CHECK(found->second == 1u);
  }
}

TEST_CASE("trimmed cdt: a disc refines to the edge length it was given") {
  // The mesh of a disc must cost about the number of equilateral triangles that
  // fit it at the requested edge length, and no interior edge may be longer than
  // that. The ring is coarser than the target, so the boundary chords are allowed
  // to exceed it; everything the refinement places is not.
  constexpr std::size_t kSamples = 40u;
  constexpr double kTarget = 0.1;
  constexpr double kPi = 3.14159265358979323846;
  geom::TrimmedBoundary boundary;
  boundary.outer = true;
  for (std::size_t i = 0; i < kSamples; ++i) {
    const double angle = 2.0 * kPi * static_cast<double>(i) / static_cast<double>(kSamples);
    boundary.points.push_back({std::cos(angle), std::sin(angle)});
  }
  boundary.arcs.assign(boundary.points.size(), std::nullopt);
  const geom::Result<geom::TrimmedUvTriangulation> mesh =
      geom::detail::triangulate_trimmed_domain_cdt(std::vector<geom::TrimmedBoundary>{boundary},
                                                   kTarget);
  REQUIRE(mesh.has_value());

  // The ring's own polygon is the domain, so its area is the mesh's area.
  double twice_ring = 0.0;
  for (std::size_t i = 0; i < boundary.points.size(); ++i) {
    const geom::Point2d& a = boundary.points[i];
    const geom::Point2d& b = boundary.points[(i + 1u) % boundary.points.size()];
    twice_ring += a[0] * b[1] - b[0] * a[1];
  }
  const double domain_area = 0.5 * twice_ring;
  CHECK(mesh_area(mesh.value()) == doctest::Approx(domain_area));
  // Bisection halves an edge, so a converged interior edge lands between h/2 and
  // h: the count is within about four times the equilateral ideal, measured 3.4
  // times here. Reaching two times would need Ruppert-style encroachment
  // handling, which this mesher does not do.
  const double ideal = domain_area / (std::sqrt(3.0) / 4.0 * kTarget * kTarget);
  CHECK(static_cast<double>(mesh.value().triangles.size()) <= 4.0 * ideal);

  // Interior edges only: the (i, i + 1) chords belong to the ring.
  const auto on_ring = [&](std::uint32_t a, std::uint32_t b) {
    if (a >= kSamples || b >= kSamples) return false;
    const std::uint32_t low = a < b ? a : b;
    const std::uint32_t high = a < b ? b : a;
    return high - low == 1u || (low == 0u && high == kSamples - 1u);
  };
  double longest_interior = 0.0;
  for (const std::array<std::uint32_t, 3>& triangle : mesh.value().triangles) {
    for (int k = 0; k < 3; ++k) {
      const std::uint32_t a = triangle[k];
      const std::uint32_t b = triangle[(k + 1) % 3];
      if (on_ring(a, b)) continue;
      const geom::Point2d& p = mesh.value().points[a];
      const geom::Point2d& q = mesh.value().points[b];
      const double length = std::hypot(q[0] - p[0], q[1] - p[1]);
      if (length > longest_interior) longest_interior = length;
    }
  }
  // The last round inserts midpoints but does not re-split the edges they create,
  // so an edge can land just over the target (measured 1.11 h at n = 40).
  CHECK(longest_interior <= 1.15 * kTarget);
}

