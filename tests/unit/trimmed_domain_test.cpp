#include <doctest/doctest.h>

#include <geom/brep/boolean_solid.hpp>
#include <geom/brep/boolean_solid_curved.hpp>
#include <geom/brep/face_uv.hpp>
#include <geom/brep/primitives.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/brep/tessellate.hpp>
#include <geom/brep/trimmed_domain.hpp>
#include <geom/core/result.hpp>

#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <optional>
#include <span>
#include <string_view>
#include <variant>
#include <vector>

namespace {

constexpr double kPi = std::numbers::pi_v<double>;

geom::Brep cut_cylinder() {
  const geom::Brep cylinder =
      geom::make_cylinder(geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 2.0,
                          1e-9)
          .value();
  const geom::Brep box =
      geom::make_box(geom::Point3d{0.5, -0.5, 0.5}, geom::Point3d{2.0, 0.5, 1.5}, 1e-9).value();
  const geom::Result<geom::CurvedBooleanResult> result = geom::boolean_solid_curved(
      cylinder, cylinder.solid_ids().front(), box, box.solid_ids().front(),
      geom::SolidBooleanOp::difference, geom::CurvedBooleanOptions{1e-9});
  REQUIRE(result.has_value());
  return result.value().brep;
}

std::vector<geom::FaceId> cylinder_faces(const geom::Brep& brep) {
  std::vector<geom::FaceId> faces;
  for (const geom::FaceId id : brep.face_ids()) {
    const geom::Face& face = brep.face(id);
    if (face.surface < brep.geometry().surfaces.size() &&
        std::holds_alternative<geom::Cylinder3>(brep.geometry().surfaces[face.surface])) {
      faces.push_back(id);
    }
  }
  return faces;
}

double polygon_area(const std::vector<geom::TrimmedBoundary>& boundaries) {
  double total = 0.0;
  for (const geom::TrimmedBoundary& ring : boundaries) {
    total += geom::signed_area2(ring.points);
  }
  return total;
}

double triangle_area(const geom::TrimmedUvTriangulation& triangulation) {
  double total = 0.0;
  for (const std::array<std::uint32_t, 3>& triangle : triangulation.triangles) {
    const geom::Point2d& a = triangulation.points[triangle[0]];
    const geom::Point2d& b = triangulation.points[triangle[1]];
    const geom::Point2d& c = triangulation.points[triangle[2]];
    total += 0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
  }
  return total;
}

// Planar plate 4 x 4 x 1 with a 1 x 1 through-hole at its centre. Both z faces
// carry an outer loop and a hole loop, so they exercise boundary ordering and
// hole winding that the curved window fixture cannot reach.
geom::Brep plate_with_hole() {
  const geom::Brep plate =
      geom::make_box(geom::Point3d{0.0, 0.0, 0.0}, geom::Point3d{4.0, 4.0, 1.0}, 1e-9).value();
  const geom::Brep cutter =
      geom::make_box(geom::Point3d{1.5, 1.5, -1.0}, geom::Point3d{2.5, 2.5, 2.0}, 1e-9).value();
  const geom::Result<geom::SolidBooleanResult> result = geom::boolean_solid(
      plate, cutter, geom::SolidBooleanOp::difference, geom::SolidBooleanOptions{1e-9});
  REQUIRE(result.has_value());
  return result.value().brep;
}

geom::detail::FaceUvProjection uv_projection(const geom::Brep& brep, geom::FaceId face) {
  const geom::Result<geom::detail::FaceUvProjection> projection =
      geom::detail::face_uv_projection(brep, brep.face(face), 1e-9);
  REQUIRE(projection.has_value());
  return projection.value();
}

// Drives the extraction/orientation path directly: no triangulation in
// between, so the winding normalization in trimmed_build_ring is what is
// actually asserted.
geom::Result<geom::TrimmedBoundary> build_ring_direct(
    const geom::FaceUvLoop& loop, const geom::detail::FaceUvProjection& projection,
    geom::FaceId face) {
  const std::vector<geom::detail::TrimmedRingRun> runs =
      geom::detail::trimmed_ring_runs(loop.arcs);
  const geom::Result<std::size_t> planned = geom::detail::trimmed_plan_ring(runs, 1e-2, face);
  if (!planned) return planned.error();
  return geom::detail::trimmed_build_ring(loop, projection, 1e-2, runs, planned.value(),
                                          loop.outer, face);
}

}  // namespace

TEST_CASE("trimmed domain: a side window leaves one notched outer ring") {
  const geom::Brep brep = cut_cylinder();
  const std::vector<geom::FaceId> faces = cylinder_faces(brep);
  REQUIRE(!faces.empty());

  std::size_t holes = 0;
  double lateral_area = 0.0;
  for (const geom::FaceId id : faces) {
    const geom::Result<geom::detail::FaceUvProjection> projection =
        geom::detail::face_uv_projection(brep, brep.face(id), 1e-9);
    REQUIRE(projection.has_value());
    const geom::Result<std::vector<geom::TrimmedBoundary>> boundaries =
        geom::trimmed_face_boundaries(brep, id, projection.value(), 1e-2);
    REQUIRE(boundaries.has_value());
    REQUIRE(!boundaries.value().empty());
    std::size_t outer = 0;
    for (const geom::TrimmedBoundary& ring : boundaries.value()) {
      CHECK(ring.points.size() >= 3);
      CHECK(ring.arcs.size() == ring.points.size());
      CHECK(geom::signed_area2(ring.points) != 0.0);
      for (std::size_t i = 0; i < ring.points.size(); ++i) {
        const geom::Point2d& a = ring.points[i];
        const geom::Point2d& b = ring.points[(i + 1) % ring.points.size()];
        CHECK(std::abs(b[0] - a[0]) < kPi);  // unwrapped: no jump at the seam
      }
      if (ring.outer) {
        ++outer;
        CHECK(geom::signed_area2(ring.points) > 0.0);
      } else {
        ++holes;
        CHECK(geom::signed_area2(ring.points) < 0.0);
      }
    }
    CHECK(outer == 1);
    lateral_area += polygon_area(boundaries.value());
  }
  CHECK(holes == 0);
  // The seam-crossing window is a notch in the single outer ring: lateral band
  // 4*pi minus the window. y = +-0.5 cuts the unit circle at theta = +-pi/6, so
  // the window spans pi/3 radians and height 1.
  CHECK(lateral_area == doctest::Approx(2.0 * kPi * 1.0 * 2.0 - kPi / 3.0).epsilon(1e-9));
}

TEST_CASE("trimmed domain: deflection adds boundary samples monotonically") {
  const geom::Brep brep = cut_cylinder();
  const geom::FaceId id = cylinder_faces(brep).front();
  const geom::detail::FaceUvProjection projection =
      geom::detail::face_uv_projection(brep, brep.face(id), 1e-9).value();

  const auto count = [&](double deflection) {
    const auto boundaries = geom::trimmed_face_boundaries(brep, id, projection, deflection);
    REQUIRE(boundaries.has_value());
    std::size_t total = 0;
    for (const geom::TrimmedBoundary& ring : boundaries.value()) total += ring.points.size();
    return total;
  };
  CHECK(count(1e-3) > count(1e-2));
  CHECK(count(1e-4) >= count(1e-3));
}

TEST_CASE("trimmed domain: triangulation covers the ring area exactly") {
  const geom::Brep brep = cut_cylinder();
  const geom::FaceId id = cylinder_faces(brep).front();
  const geom::detail::FaceUvProjection projection =
      geom::detail::face_uv_projection(brep, brep.face(id), 1e-9).value();
  const auto boundaries = geom::trimmed_face_boundaries(brep, id, projection, 5e-3);
  REQUIRE(boundaries.has_value());

  const auto triangulation = geom::triangulate_trimmed_domain(boundaries.value());
  REQUIRE(triangulation.has_value());
  CHECK(triangulation.value().points.size() ==
        [&] {
          std::size_t total = 0;
          for (const auto& ring : boundaries.value()) total += ring.points.size();
          return total;
        }());
  REQUIRE(!triangulation.value().triangles.empty());

  double area = 0.0;
  for (const std::array<std::uint32_t, 3>& triangle : triangulation.value().triangles) {
    const geom::Point2d& a = triangulation.value().points[triangle[0]];
    const geom::Point2d& b = triangulation.value().points[triangle[1]];
    const geom::Point2d& c = triangulation.value().points[triangle[2]];
    const double twice = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    CHECK(twice > 0.0);
    area += 0.5 * twice;
  }
  CHECK(area == doctest::Approx(polygon_area(boundaries.value())).epsilon(1e-12));
}

TEST_CASE("trimmed domain: a ring that touches itself at a repeated vertex triangulates") {
  // Two unit squares sharing the edge from (1, 0) to (1, 1), written as one ring
  // of eight points: the shared edge is walked once in each direction, so the
  // ring meets itself at the repeated vertices (1, 0) and (1, 1). A cone cut that
  // runs out through a corner of the wall produces exactly this shape. The union
  // of the two squares is a 2 x 1 rectangle, so a triangulation that ignores the
  // ring's path would still cover the right area with two triangles; what makes
  // the ring weak is that both squares' boundary segments must stay in the mesh,
  // which is what keeps the trimmed patch conforming with its neighbours.
  geom::TrimmedBoundary ring;
  ring.outer = true;
  ring.points = {{1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}, {0.0, 0.0},
                 {1.0, 0.0}, {2.0, 0.0}, {2.0, 1.0}, {1.0, 1.0}};
  ring.arcs.resize(ring.points.size());

  const geom::Result<geom::TrimmedUvTriangulation> triangulation =
      geom::triangulate_trimmed_domain(std::span<const geom::TrimmedBoundary>(&ring, 1));
  REQUIRE(triangulation.has_value());
  CHECK(triangulation.value().triangles.size() == 4u);  // two triangles per unit square
  CHECK(triangle_area(triangulation.value()) ==
        doctest::Approx(geom::signed_area2(ring.points)).epsilon(1e-12));

  const auto has_edge = [](const geom::TrimmedUvTriangulation& mesh, const geom::Point2d& a,
                           const geom::Point2d& b) {
    const auto equal = [](const geom::Point2d& u, const geom::Point2d& v) {
      return u[0] == v[0] && u[1] == v[1];
    };
    for (const std::array<std::uint32_t, 3>& triangle : mesh.triangles) {
      for (std::size_t k = 0; k < 3; ++k) {
        const geom::Point2d& u = mesh.points[triangle[k]];
        const geom::Point2d& v = mesh.points[triangle[(k + 1) % 3]];
        if ((equal(u, a) && equal(v, b)) || (equal(u, b) && equal(v, a))) return true;
      }
    }
    return false;
  };
  std::size_t covered = 0u;
  for (std::size_t i = 0; i < ring.points.size(); ++i) {
    if (has_edge(triangulation.value(), ring.points[i], ring.points[(i + 1) % ring.points.size()])) {
      ++covered;
    }
  }
  CHECK(covered == ring.points.size());
}

TEST_CASE("trimmed domain: a pinched ring splits into simple sub-rings") {
  geom::TrimmedBoundary ring;
  ring.outer = true;
  ring.points = {{1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}, {0.0, 0.0},
                 {1.0, 0.0}, {2.0, 0.0}, {2.0, 1.0}, {1.0, 1.0}};
  ring.arcs.resize(ring.points.size());

  std::vector<geom::TrimmedBoundary> pieces;
  REQUIRE(geom::detail::trimmed_split_pinched_ring(ring, pieces));
  REQUIRE(pieces.size() == 2u);
  CHECK(pieces[0].points.size() + pieces[1].points.size() == ring.points.size() + 2u);
  CHECK(geom::detail::trimmed_point_in_ring(pieces[0].points, geom::Point2d{0.5, 0.5}));
  CHECK(!geom::detail::trimmed_point_in_ring(pieces[0].points, geom::Point2d{1.5, 0.5}));
  CHECK(geom::detail::trimmed_point_in_ring(pieces[1].points, geom::Point2d{1.5, 0.5}));
}

TEST_CASE("trimmed domain: a hole touching the pinched outer ring is refused") {
  geom::TrimmedBoundary outer;
  outer.outer = true;
  outer.points = {{1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}, {0.0, 0.0},
                  {1.0, 0.0}, {2.0, 0.0}, {2.0, 1.0}, {1.0, 1.0}};
  outer.arcs.resize(outer.points.size());
  geom::TrimmedBoundary hole;
  hole.points = {{1.0, 0.0}, {1.5, 0.25}, {1.5, 0.75}};
  hole.arcs.resize(hole.points.size());

  const std::array<geom::TrimmedBoundary, 2> rings{outer, hole};
  const geom::Result<geom::TrimmedUvTriangulation> mesh = geom::triangulate_trimmed_domain(rings);
  REQUIRE(!mesh.has_value());
  CHECK(mesh.error().code == geom::Errc::degenerate);
  CHECK(mesh.error().message == "trimmed domain: hole touches the outer ring");
}

TEST_CASE("trimmed domain: triangulation subtracts a hole ring") {
  geom::TrimmedBoundary outer;
  outer.outer = true;
  outer.points = {{0.0, 0.0}, {4.0, 0.0}, {4.0, 4.0}, {0.0, 4.0}};  // CCW
  outer.arcs.resize(outer.points.size());

  geom::TrimmedBoundary hole;
  hole.outer = false;
  hole.points = {{1.0, 1.0}, {1.0, 3.0}, {3.0, 3.0}, {3.0, 1.0}};  // CW
  hole.arcs.resize(hole.points.size());

  const std::vector<geom::TrimmedBoundary> rings{outer, hole};
  const auto triangulation = geom::triangulate_trimmed_domain(rings);
  REQUIRE(triangulation.has_value());
  CHECK(triangulation.value().points.size() == 8);
  double area = 0.0;
  for (const std::array<std::uint32_t, 3>& triangle : triangulation.value().triangles) {
    const geom::Point2d& a = triangulation.value().points[triangle[0]];
    const geom::Point2d& b = triangulation.value().points[triangle[1]];
    const geom::Point2d& c = triangulation.value().points[triangle[2]];
    area += 0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
  }
  CHECK(area == doctest::Approx(12.0).epsilon(1e-12));  // 4x4 minus the 2x2 hole
}

TEST_CASE("trimmed domain: duplicate or non-finite rings are rejected") {
  const geom::Brep brep = cut_cylinder();
  const geom::FaceId id = cylinder_faces(brep).front();
  const geom::detail::FaceUvProjection projection =
      geom::detail::face_uv_projection(brep, brep.face(id), 1e-9).value();
  auto boundaries = geom::trimmed_face_boundaries(brep, id, projection, 1e-2).value();

  std::vector<geom::TrimmedBoundary> duplicated = boundaries;
  duplicated.push_back(boundaries.front());
  CHECK(!geom::triangulate_trimmed_domain(duplicated).has_value());

  std::vector<geom::TrimmedBoundary> non_finite = boundaries;
  non_finite.front().points.front() = geom::Point2d{std::nan(""), 0.0};
  CHECK(!geom::triangulate_trimmed_domain(non_finite).has_value());

  const auto too_fine = geom::trimmed_face_boundaries(brep, id, projection, 1e-12);
  REQUIRE(!too_fine.has_value());
  CHECK(too_fine.error().code == geom::Errc::numeric_failure);
}

TEST_CASE("trimmed domain: extraction normalizes ring winding directly") {
  const geom::Brep brep =
      geom::make_box(geom::Point3d{0.0, 0.0, 0.0}, geom::Point3d{4.0, 4.0, 4.0}, 1e-9).value();
  const geom::FaceId face = brep.face_ids().front();
  const geom::detail::FaceUvProjection projection = uv_projection(brep, face);

  // Clockwise in the face's own uv frame: the outer ring must come back CCW.
  geom::FaceUvLoop clockwise_outer;
  clockwise_outer.outer = true;
  clockwise_outer.points = {{0.0, 0.0}, {0.0, 1.0}, {1.0, 1.0}, {1.0, 0.0}};
  clockwise_outer.arcs.resize(clockwise_outer.points.size());
  const geom::Result<geom::TrimmedBoundary> outer_ring =
      build_ring_direct(clockwise_outer, projection, face);
  REQUIRE(outer_ring.has_value());
  CHECK(outer_ring.value().points.size() == 4);
  CHECK(geom::ring_orientation2(outer_ring.value().points) > 0);
  CHECK(geom::signed_area2(outer_ring.value().points) > 0.0);

  // Counter-clockwise hole input must come back clockwise.
  geom::FaceUvLoop counter_clockwise_hole;
  counter_clockwise_hole.outer = false;
  counter_clockwise_hole.points = {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}};
  counter_clockwise_hole.arcs.resize(counter_clockwise_hole.points.size());
  const geom::Result<geom::TrimmedBoundary> hole_ring =
      build_ring_direct(counter_clockwise_hole, projection, face);
  REQUIRE(hole_ring.has_value());
  CHECK(hole_ring.value().points.size() == 4);
  CHECK(geom::ring_orientation2(hole_ring.value().points) < 0);
  CHECK(geom::signed_area2(hole_ring.value().points) < 0.0);
}

TEST_CASE("trimmed domain: extraction rejects zero-area and collapsing rings") {
  const geom::Brep brep =
      geom::make_box(geom::Point3d{0.0, 0.0, 0.0}, geom::Point3d{4.0, 4.0, 4.0}, 1e-9).value();
  const geom::FaceId face = brep.face_ids().front();
  const geom::detail::FaceUvProjection projection = uv_projection(brep, face);

  geom::FaceUvLoop collinear;
  collinear.outer = true;
  collinear.points = {{0.0, 0.0}, {1.0, 1.0}, {2.0, 2.0}};
  collinear.arcs.resize(collinear.points.size());
  const geom::Result<geom::TrimmedBoundary> zero_area =
      build_ring_direct(collinear, projection, face);
  REQUIRE(!zero_area.has_value());
  CHECK(zero_area.error().code == geom::Errc::degenerate);

  // Three identical vertices collapse in the duplicate pass and leave fewer
  // than three points.
  geom::FaceUvLoop collapsing;
  collapsing.outer = true;
  collapsing.points = {{0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}};
  collapsing.arcs.resize(collapsing.points.size());
  const geom::Result<geom::TrimmedBoundary> collapsed =
      build_ring_direct(collapsing, projection, face);
  REQUIRE(!collapsed.has_value());
  CHECK(collapsed.error().code == geom::Errc::invalid_topology);
}

TEST_CASE("trimmed domain: full-period ring closes across the seam modulo 2*pi") {
  const geom::Brep brep =
      geom::make_cylinder(geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 2.0, 1e-9)
          .value();
  geom::FaceId lateral = brep.face_ids().front();
  for (const geom::FaceId id : brep.face_ids()) {
    const geom::Face& face = brep.face(id);
    if (std::holds_alternative<geom::Cylinder3>(brep.geometry().surfaces[face.surface])) {
      lateral = id;
      break;
    }
  }
  const geom::detail::FaceUvProjection projection = uv_projection(brep, lateral);

  // Synthetic full-period loop on the barrel that starts at u = 0.5 (off the
  // seam); its closing vertex is the front vertex one period later, so only the
  // modulo-2*pi closure path can accept it.
  geom::FaceUvLoop loop;
  loop.outer = true;
  loop.points = {{0.5, 0.0}, {2.5, 0.5}, {4.5, 0.5}, {6.5, 0.5}};
  loop.arcs.resize(loop.points.size());
  const geom::Result<geom::TrimmedBoundary> ring = build_ring_direct(loop, projection, lateral);
  REQUIRE(ring.has_value());
  CHECK(ring.value().points.size() == 4);
  CHECK(geom::ring_orientation2(ring.value().points) > 0);
  for (std::size_t i = 0; i < ring.value().points.size(); ++i) {
    const geom::Point2d& a = ring.value().points[i];
    const geom::Point2d& b = ring.value().points[(i + 1) % ring.value().points.size()];
    CHECK(std::abs(a[0] - b[0]) + std::abs(a[1] - b[1]) > 1e-12);  // no zero-length segment
  }
}

TEST_CASE("trimmed domain: opposite arc sweeps do not merge into one run") {
  const geom::CircleCurve3 circle{geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{1.0, 0.0, 0.0},
                                  geom::Vec3d{0.0, 1.0, 0.0}, 1.0};

  std::vector<std::optional<geom::FaceUvArcRef>> same_direction(2);
  same_direction[0] = geom::FaceUvArcRef{circle, 0.0, 0.5};
  same_direction[1] = geom::FaceUvArcRef{circle, 0.5, 1.0};
  CHECK(geom::detail::trimmed_ring_runs(same_direction).size() == 1);

  std::vector<std::optional<geom::FaceUvArcRef>> opposite(2);
  opposite[0] = geom::FaceUvArcRef{circle, 0.0, 0.5};
  opposite[1] = geom::FaceUvArcRef{circle, 0.5, 0.2};  // retraces the first span
  CHECK(geom::detail::trimmed_ring_runs(opposite).size() == 2);
}

TEST_CASE("trimmed domain: triangulation rejects duplicate holes and a missing outer") {
  geom::TrimmedBoundary outer;
  outer.outer = true;
  outer.points = {{0.0, 0.0}, {4.0, 0.0}, {4.0, 4.0}, {0.0, 4.0}};
  outer.arcs.resize(outer.points.size());

  geom::TrimmedBoundary hole;
  hole.outer = false;
  hole.points = {{1.0, 1.0}, {1.0, 3.0}, {3.0, 3.0}, {3.0, 1.0}};
  hole.arcs.resize(hole.points.size());

  // Two identical holes must be rejected by the duplicate-ring check, not by
  // the outer-count check.
  const std::vector<geom::TrimmedBoundary> duplicate_holes{outer, hole, hole};
  const auto duplicated = geom::triangulate_trimmed_domain(duplicate_holes);
  REQUIRE(!duplicated.has_value());
  CHECK(duplicated.error().code == geom::Errc::degenerate);

  // A hole with no outer ring is an invalid domain.
  const std::vector<geom::TrimmedBoundary> hole_only{hole};
  const auto missing_outer = geom::triangulate_trimmed_domain(hole_only);
  REQUIRE(!missing_outer.has_value());
  CHECK(missing_outer.error().code == geom::Errc::invalid_topology);
}

TEST_CASE("trimmed domain: planar plate extracts outer and hole rings in order") {
  const geom::Brep brep = plate_with_hole();
  std::size_t plate_faces = 0;
  for (const geom::FaceId id : brep.face_ids()) {
    const geom::Result<std::vector<geom::FaceUvLoop>> loops = geom::face_loops_uv(brep, id, 1e-9);
    REQUIRE(loops.has_value());
    if (loops.value().size() != 2) continue;
    ++plate_faces;

    const geom::detail::FaceUvProjection projection =
        geom::detail::face_uv_projection(brep, brep.face(id), 1e-9).value();
    const auto boundaries = geom::trimmed_face_boundaries(brep, id, projection, 1e-2);
    REQUIRE(boundaries.has_value());
    REQUIRE(boundaries.value().size() == 2);
    CHECK(boundaries.value()[0].outer);
    CHECK(!boundaries.value()[1].outer);
    CHECK(boundaries.value()[0].points.size() == 4);
    CHECK(boundaries.value()[1].points.size() == 4);
    CHECK(geom::ring_orientation2(boundaries.value()[0].points) > 0);
    CHECK(geom::ring_orientation2(boundaries.value()[1].points) < 0);
    CHECK(boundaries.value()[0].arcs.size() == boundaries.value()[0].points.size());
    CHECK(boundaries.value()[1].arcs.size() == boundaries.value()[1].points.size());

    const auto triangulation = geom::triangulate_trimmed_domain(boundaries.value());
    REQUIRE(triangulation.has_value());
    CHECK(triangulation.value().points.size() == 8);
    CHECK(triangle_area(triangulation.value()) == doctest::Approx(15.0).epsilon(1e-12));
  }
  CHECK(plate_faces == 2);
}

TEST_CASE("trimmed domain: a cone lateral face yields one boundary spanning the chart") {
  const geom::Brep cone = geom::make_cone(geom::Point3d{0.0, 0.0, 0.0},
                                          geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 2.0, 1e-9)
                              .value();
  geom::FaceId lateral{};
  for (const geom::FaceId id : cone.face_ids()) {
    const geom::Face& face = cone.face(id);
    if (face.surface < cone.geometry().surfaces.size() &&
        std::holds_alternative<geom::Cone3>(cone.geometry().surfaces[face.surface])) {
      lateral = id;
      break;
    }
  }
  REQUIRE_FALSE(lateral.is_null());

  const double v_apex = 1.0 / std::tan(std::atan2(1.0, 2.0));
  const geom::Result<std::vector<geom::TrimmedBoundary>> boundaries =
      geom::trimmed_face_boundaries(cone, lateral, uv_projection(cone, lateral), 1e-2);
  REQUIRE(boundaries.has_value());
  REQUIRE(boundaries.value().size() == 1u);
  const geom::TrimmedBoundary& ring = boundaries.value().front();
  CHECK(ring.outer);
  REQUIRE(ring.points.size() == ring.arcs.size());

  // The base rim is resampled along v = 0; the collapsed apex side expands into
  // the two meridians at u = 2*pi and u = 0, both evaluating to the same apex.
  CHECK(ring.points.front()[1] == 0.0);
  REQUIRE(ring.points.size() >= 3u);
  CHECK(ring.points[ring.points.size() - 2u][0] == 2.0 * kPi);
  CHECK(ring.points[ring.points.size() - 2u][1] == v_apex);
  CHECK(ring.points.back()[0] == 0.0);
  CHECK(ring.points.back()[1] == v_apex);
  std::size_t apex_points = 0u;
  for (const geom::Point2d& point : ring.points) {
    if (point[1] == v_apex) ++apex_points;
    else CHECK(point[1] == 0.0);
  }
  CHECK(apex_points == 2u);
  double twice_area = 0.0;
  for (std::size_t i = 0; i < ring.points.size(); ++i) {
    const geom::Point2d& a = ring.points[i];
    const geom::Point2d& b = ring.points[(i + 1u) % ring.points.size()];
    twice_area += a[0] * b[1] - b[0] * a[1];
  }
  CHECK(0.5 * twice_area == doctest::Approx(4.0 * kPi).epsilon(1e-12));
}

TEST_CASE("trimmed tessellation: a cone window ring keeps both apex copies") {
  // The window ring of a cone's lateral chart runs along the base rim and closes
  // up the two seam meridians to the collapsed apex row. Both apex copies are the
  // same 3D point, so the shared sample in the middle is dropped unless the
  // sampler keeps it: the ring then folds onto the seam and bounds the complement
  // of the chart instead of the chart window. This is the tessellator's side of
  // the ring the mass path already expands.
  const geom::Brep cone = geom::make_cone(geom::Point3d{0.0, 0.0, 0.0},
                                          geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 2.0, 1e-9)
                              .value();
  geom::FaceId lateral{};
  for (const geom::FaceId id : cone.face_ids()) {
    const geom::Face& face = cone.face(id);
    if (face.surface < cone.geometry().surfaces.size() &&
        std::holds_alternative<geom::Cone3>(cone.geometry().surfaces[face.surface])) {
      lateral = id;
      break;
    }
  }
  REQUIRE_FALSE(lateral.is_null());

  const auto projection = geom::detail::face_uv_projection(cone, cone.face(lateral), 1e-2);
  REQUIRE(projection.has_value());
  geom::detail::TessellateState state;
  state.edges.resize(cone.edges().size());
  state.vertices.assign(cone.vertices().size(), 0u);
  state.vertex_sampled.assign(cone.vertices().size(), 0);
  std::vector<geom::detail::TessellateTrimmedRing> rings;
  const geom::Result<void> built =
      geom::detail::tessellate_trimmed_rings(state, cone, lateral, projection.value(), 1e-2, rings);
  REQUIRE(built.has_value());
  REQUIRE(rings.size() == 1u);
  const geom::detail::TessellateTrimmedRing& ring = rings.front();
  REQUIRE(ring.points.size() == ring.positions.size());
  REQUIRE(ring.points.size() >= 3u);

  const double v_apex = 1.0 / std::tan(std::atan2(1.0, 2.0));
  std::size_t apex_points = 0u;
  for (const geom::Point2d& point : ring.points) {
    if (std::abs(point[1] - v_apex) <= 1e-12) ++apex_points;
  }
  CHECK(apex_points == 2u);

  double twice_area = 0.0;
  for (std::size_t i = 0; i < ring.points.size(); ++i) {
    const geom::Point2d& a = ring.points[i];
    const geom::Point2d& b = ring.points[(i + 1u) % ring.points.size()];
    twice_area += a[0] * b[1] - b[0] * a[1];
  }
  CHECK(0.5 * twice_area == doctest::Approx(4.0 * kPi).epsilon(1e-12));
}

TEST_CASE("trimmed domain: an apex-row window edge across the seam keeps the chart") {
  // A cone cut by a slanted wall hands back its apex row as one explicit
  // full-period segment between the two seam copies of the apex (u = 0 and
  // u = 2*pi). Both copies are the same 3D point, so the segment is the chart
  // window's closing edge; unwrapping it onto its twin collapses the window into
  // a sliver along the seam and the ring then bounds the complement of the
  // trimmed region. The window has to survive.
  const geom::Brep cone = geom::make_cone(geom::Point3d{0.0, 0.0, 0.0},
                                          geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 2.0, 1e-9)
                              .value();
  geom::FaceId lateral{};
  for (const geom::FaceId id : cone.face_ids()) {
    const geom::Face& face = cone.face(id);
    if (face.surface < cone.geometry().surfaces.size() &&
        std::holds_alternative<geom::Cone3>(cone.geometry().surfaces[face.surface])) {
      lateral = id;
      break;
    }
  }
  REQUIRE_FALSE(lateral.is_null());
  const double v_apex = 1.0 / std::tan(std::atan2(1.0, 2.0));

  geom::FaceUvLoop loop;
  loop.outer = true;
  loop.points = {{2.0 * kPi, 0.0}, {2.0 * kPi, v_apex}, {0.0, v_apex}, {0.0, 0.0}};
  loop.arcs.resize(loop.points.size());
  const geom::Result<geom::TrimmedBoundary> ring =
      build_ring_direct(loop, uv_projection(cone, lateral), lateral);
  REQUIRE(ring.has_value());
  std::size_t apex_points = 0u;
  for (const geom::Point2d& point : ring.value().points) {
    if (point[1] == v_apex) ++apex_points;
  }
  CHECK(apex_points == 2u);
  double twice_area = 0.0;
  for (std::size_t i = 0; i < ring.value().points.size(); ++i) {
    const geom::Point2d& a = ring.value().points[i];
    const geom::Point2d& b = ring.value().points[(i + 1u) % ring.value().points.size()];
    twice_area += a[0] * b[1] - b[0] * a[1];
  }
  CHECK(0.5 * std::abs(twice_area) == doctest::Approx(4.0 * kPi).epsilon(1e-12));
}

TEST_CASE("trimmed domain: a many-vertex star triangulates monotonically with the same area") {
  std::vector<geom::Point2d> ring;
  constexpr std::size_t kSpokes = 200;
  for (std::size_t i = 0; i < kSpokes; ++i) {
    const double angle = 2.0 * std::numbers::pi * static_cast<double>(i) / static_cast<double>(kSpokes);
    const double radius = (i % 2u == 0u) ? 3.0 : 1.0;
    ring.push_back(geom::Point2d{radius * std::cos(angle), radius * std::sin(angle)});
  }
  geom::TrimmedBoundary boundary;
  boundary.outer = true;
  boundary.points = ring;
  boundary.arcs.resize(ring.size());

  const geom::Result<geom::TrimmedUvTriangulation> mesh =
      geom::triangulate_trimmed_domain(std::span<const geom::TrimmedBoundary>(&boundary, 1));
  REQUIRE(mesh.has_value());
  CHECK(mesh.value().triangles.size() == ring.size() - 2u);
  CHECK(triangle_area(mesh.value()) == doctest::Approx(std::fabs(geom::signed_area2(ring))));

  const geom::Result<geom::TrimmedUvTriangulation> again =
      geom::triangulate_trimmed_domain(std::span<const geom::TrimmedBoundary>(&boundary, 1));
  REQUIRE(again.has_value());
  CHECK(again.value().triangles == mesh.value().triangles);
  CHECK(again.value().points.size() == mesh.value().points.size());
}

TEST_CASE("trimmed domain: a star with a hole keeps the domain area") {
  std::vector<geom::Point2d> outer;
  constexpr std::size_t kSpokes = 120;
  for (std::size_t i = 0; i < kSpokes; ++i) {
    const double angle = 2.0 * std::numbers::pi * static_cast<double>(i) / static_cast<double>(kSpokes);
    const double radius = (i % 2u == 0u) ? 2.0 : 1.2;
    outer.push_back(geom::Point2d{radius * std::cos(angle), radius * std::sin(angle)});
  }
  geom::TrimmedBoundary ring_outer;
  ring_outer.outer = true;
  ring_outer.points = outer;
  ring_outer.arcs.resize(outer.size());
  geom::TrimmedBoundary ring_hole;
  ring_hole.points = {{-0.3, -0.3}, {0.3, -0.3}, {0.3, 0.3}, {-0.3, 0.3}};
  ring_hole.arcs.resize(ring_hole.points.size());

  const std::array<geom::TrimmedBoundary, 2> rings{ring_outer, ring_hole};
  const geom::Result<geom::TrimmedUvTriangulation> mesh = geom::triangulate_trimmed_domain(rings);
  REQUIRE(mesh.has_value());
  // A hole takes area away from the domain.
  CHECK(triangle_area(mesh.value()) ==
        doctest::Approx(std::fabs(geom::signed_area2(outer)) -
                        std::fabs(geom::signed_area2(ring_hole.points))));
}

TEST_CASE("trimmed domain: a ring that crosses itself splits into simple pieces") {
  // ADR-0049: the cone-cut cap's trim ring overlaps itself along a zero-width
  // tangency, which in uv means the ring's closing edge properly crosses the cut
  // curve. A bowtie is the smallest witness: edge 0->1 crosses edge 2->3 at
  // (1, 1). The split inserts that point after both crossed vertices, so the
  // walk visits it twice and `trimmed_pinch_pieces` can cut the ring there.
  const std::vector<geom::Point2d> ring{{0.0, 0.0}, {2.0, 2.0}, {2.0, 0.0}, {0.0, 2.0}};
  const std::optional<std::vector<std::vector<geom::Point2d>>> pieces =
      geom::detail::trimmed_split_self_intersections(ring);
  REQUIRE(pieces.has_value());
  REQUIRE(pieces->size() == 2u);
  double signed_area = 0.0;
  double magnitude = 0.0;
  for (const std::vector<geom::Point2d>& piece : *pieces) {
    // The piece walks out of the crossing and back into it, so the pinch vertex
    // closes the piece explicitly: four points, three distinct corners.
    CHECK(piece.size() == 4u);
    CHECK(geom::detail::trimmed_points_close(piece.front(), piece.back()));
    signed_area += geom::signed_area2(piece);
    magnitude += std::fabs(geom::signed_area2(piece));
  }
  // The pieces are the two halves of the crossing, with opposite windings: their
  // signed areas cancel exactly and each has area 1.
  CHECK(std::fabs(signed_area) <= 1e-12);
  CHECK(magnitude == doctest::Approx(2.0).epsilon(1e-12));
}

TEST_CASE("trimmed domain: a simple ring is not split") {
  const std::vector<geom::Point2d> ring{{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}};
  const std::optional<std::vector<std::vector<geom::Point2d>>> pieces =
      geom::detail::trimmed_split_self_intersections(ring);
  REQUIRE(pieces.has_value());
  REQUIRE(pieces->size() == 1u);
  CHECK((*pieces)[0].size() == 4u);
  CHECK(geom::signed_area2((*pieces)[0]) == doctest::Approx(1.0).epsilon(1e-12));
}

TEST_CASE("trimmed domain: the monotone kernel triangulates without the ear fallback") {
  geom::Polygon2d polygon;
  polygon.ring_starts = {0u, 6u};
  polygon.vertices = {{0.0, 0.0}, {4.0, 0.0}, {4.0, 4.0}, {3.0, 1.0}, {1.0, 1.0}, {0.0, 4.0}};
  const std::optional<geom::Triangulation2> triangulation =
      geom::detail::triangulate_polygon2_monotone(polygon);
  REQUIRE(triangulation.has_value());
  CHECK(triangulation->ok);
  CHECK(triangulation->triangles.size() == 4u);
}
