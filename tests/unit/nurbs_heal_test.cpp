#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include <doctest/doctest.h>
#include <geom/brep/detail/curved_volume.hpp>
#include <geom/brep/heal.hpp>
#include <geom/brep/solid_editor.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/validate.hpp>
#include <geom/curves/analytic_curve.hpp>
#include <geom/primitives/point.hpp>
#include <geom/surfaces/nurbs_surface.hpp>

#include "../support/nurbs_patch_fixtures.hpp"

using namespace geom;

namespace {

struct TornShell {
  Brep brep;
  SolidId solid{};
};

struct LoopUse {
  EdgeId edge{};
  bool reversed = false;
};

// The unit cube's six bilinear patches, cut along the ring at z = 1/2 and torn
// there: the upper half (roof plus the upper half of each wall) floats `offset`
// above the lower half. Each wall keeps ONE carrier for both of its halves, so
// every pair of ring edges lies on one surface and heal's same-carrier rule
// applies. A closed tear loop is also what keeps the Euler characteristic
// stable: four duplicated vertices balance four duplicated edges.
TornShell torn_nurbs_shell(double offset) {
  SolidEditor editor;

  const std::array<Point3d, 4> floor{Point3d{0.0, 0.0, 0.0}, Point3d{1.0, 0.0, 0.0},
                                     Point3d{1.0, 1.0, 0.0}, Point3d{0.0, 1.0, 0.0}};
  const std::array<Point3d, 4> roof{Point3d{0.0, 0.0, 1.0}, Point3d{1.0, 0.0, 1.0},
                                    Point3d{1.0, 1.0, 1.0}, Point3d{0.0, 1.0, 1.0}};
  const double half_height = 0.5;
  const double upper_height = 0.5 + offset;

  std::array<VertexId, 4> b{};
  std::array<VertexId, 4> t{};
  std::array<VertexId, 4> ring_low{};
  std::array<VertexId, 4> ring_high{};
  for (int i = 0; i < 4; ++i) {
    const auto at = static_cast<std::size_t>(i);
    b[at] = editor.add_vertex(floor[at], 0.0).value();
    t[at] = editor.add_vertex(roof[at], 0.0).value();
    ring_low[at] =
        editor.add_vertex(Point3d{floor[at][0], floor[at][1], half_height}, 0.0)
            .value();
    ring_high[at] =
        editor.add_vertex(Point3d{floor[at][0], floor[at][1], upper_height}, 0.0)
            .value();
  }

  // Line carriers on every edge: the patches are what make the carriers NURBS.
  const auto edge = [&](VertexId from, VertexId to) {
    const Point3d start = editor.brep().vertex(from).point;
    const Point3d end = editor.brep().vertex(to).point;
    const Vec3d delta{end[0] - start[0], end[1] - start[1], end[2] - start[2]};
    const double length = norm2(delta);
    // A line carrier's direction is unit and its parameter is arc length, so an
    // edge covers [0, length] of it (the same convention as the heal fixtures).
    const std::uint32_t curve = editor.add_curve(
        LineCurve3{start, length > 0.0 ? delta * (1.0 / length) : Vec3d{1.0, 0.0, 0.0}});
    return editor.add_edge(from, to, curve, 0.0, length, 0.0).value();
  };

  std::array<EdgeId, 4> brim{};
  std::array<EdgeId, 4> rim{};
  std::array<EdgeId, 4> upright_low{};
  std::array<EdgeId, 4> upright_high{};
  std::array<EdgeId, 4> ring_low_edge{};
  std::array<EdgeId, 4> ring_high_edge{};
  for (int i = 0; i < 4; ++i) {
    const auto here = static_cast<std::size_t>(i);
    const auto next = static_cast<std::size_t>((i + 1) % 4);
    brim[here] = edge(b[here], b[next]);
    rim[here] = edge(t[here], t[next]);
    upright_low[here] = edge(ring_low[here], b[here]);
    upright_high[here] = edge(t[here], ring_high[here]);
    ring_low_edge[here] = edge(ring_low[here], ring_low[next]);
    ring_high_edge[here] = edge(ring_high[here], ring_high[next]);
  }

  const auto face = [&](std::uint32_t index, const std::vector<LoopUse>& loop) {
    const FaceId id = editor.add_face(index, false, 0.0).value();
    std::vector<CoedgeSpec> coedges;
    coedges.reserve(loop.size());
    // No pcurves: face_loops_uv projects the 3D edge path onto the carrier,
    // which keeps the two halves' uv loops continuous at the welded ring.
    for (const LoopUse& use : loop) {
      coedges.push_back(CoedgeSpec{use.edge, use.reversed});
    }
    editor.add_loop(id, coedges, true).value();
    return id;
  };

  std::vector<FaceId> faces;
  for (int i = 0; i < 4; ++i) {
    const auto here = static_cast<std::size_t>(i);
    const auto next = static_cast<std::size_t>((i + 1) % 4);
    const std::uint32_t wall = editor.add_surface(nurbs_fixtures::bilinear_patch(
        floor[here], floor[next], roof[next], roof[here]));
    // Lower half of the wall: base ring, up right, ring back, down left.
    faces.push_back(face(wall, {{brim[here], false},
                                {upright_low[next], true},
                                {ring_low_edge[here], true},
                                {upright_low[here], false}}));
    // Upper half: the same carrier, its parameter range restricted to v >= 1/2.
    faces.push_back(face(wall, {{ring_high_edge[here], false},
                                {upright_high[next], true},
                                {rim[here], true},
                                {upright_high[here], false}}));
  }

  faces.push_back(
      face(editor.add_surface(nurbs_fixtures::bilinear_patch(roof[0], roof[1], roof[2], roof[3])),
           {{rim[0], false}, {rim[1], false}, {rim[2], false}, {rim[3], false}}));
  faces.push_back(
      face(editor.add_surface(nurbs_fixtures::bilinear_patch(floor[0], floor[1], floor[2], floor[3])),
           {{brim[3], true}, {brim[2], true}, {brim[1], true}, {brim[0], true}}));

  const ShellId shell = editor.add_shell(faces, false).value();
  const SolidId solid = editor.add_solid(std::array<ShellId, 1>{shell}, 0).value();
  return TornShell{editor.commit().value(), solid};
}

}  // namespace

TEST_CASE("nurbs heal: a closed NURBS box heals to a no-op") {
  const Result<Brep> box = nurbs_fixtures::fixture_bilinear_box();
  REQUIRE(box.has_value());
  const SolidId solid = box.value().solid_ids().front();

  const auto healed = heal_brep(box.value(), solid, {});
  REQUIRE(healed.has_value());
  CHECK_FALSE(healed.value().report.changed);
  CHECK(healed.value().report.issues.empty());
  CHECK(healed.value().report.sewn_edges == 0u);
  CHECK(validate_topology(healed.value().brep).ok());
}

TEST_CASE("nurbs heal: a rounded square prism keeps its mass") {
  const Result<Brep> prism = nurbs_fixtures::rounded_square_prism(1.0, 0.2, 1.0);
  REQUIRE(prism.has_value());
  const SolidId solid = prism.value().solid_ids().front();
  const Result<double> before = detail::curved_solid_volume(prism.value(), solid, 1e-9);
  REQUIRE(before.has_value());

  const auto healed = heal_brep(prism.value(), solid, {});
  REQUIRE(healed.has_value());
  const Result<double> after = detail::curved_solid_volume(healed.value().brep, solid, 1e-9);
  REQUIRE(after.has_value());
  CHECK(std::fabs(after.value() - before.value()) <= 1e-9);
  CHECK(validate_topology(healed.value().brep).ok());
}

TEST_CASE("nurbs heal: a torn shell of NURBS patches sews shut") {
  const TornShell torn = torn_nurbs_shell(1e-7);

  // The tear is four edge pairs on four carriers, so the fixture itself is only
  // useful if the planner finds them.
  CHECK(detail::heal_boundary_edges(torn.brep, torn.solid).size() == 8u);
  const auto healed = heal_brep(torn.brep, torn.solid, HealOptions{1e-6});
  REQUIRE(healed.has_value());
  const HealReport& report = healed.value().report;
  CHECK(report.changed);
  // Four ring vertices and four ring edges are duplicated by the tear.
  CHECK(report.welded_vertices >= 4u);
  CHECK(report.sewn_edges >= 4u);
  CHECK(detail::heal_boundary_edges(healed.value().brep, torn.solid).empty());
  CHECK(validate_topology(healed.value().brep).ok());
  const Result<double> volume = detail::curved_solid_volume(healed.value().brep, torn.solid, 1e-9);
  REQUIRE(volume.has_value());
  CHECK(std::fabs(volume.value() - 1.0) <= 1e-6);
}
