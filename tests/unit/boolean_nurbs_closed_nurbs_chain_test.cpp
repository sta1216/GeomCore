#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <numbers>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include <geom/brep/boolean_solid_curved.hpp>
#include <geom/brep/curved_section.hpp>
#include <geom/brep/detail/curved_volume.hpp>
#include <geom/brep/primitives.hpp>
#include <geom/brep/tessellate.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/validate.hpp>
#include <geom/curves/nurbs_curve.hpp>
#include <geom/surfaces/plane.hpp>

using geom::Brep;

namespace {

constexpr double kTolerance = 1e-5;
constexpr double kVolumeGap = 1e-9;
// Slab cuts trim the cap arcs inside their quarter-arc edges, so their
// quadrant/partial-run pcurve integration is only accurate to a few 1e-7
// relative at the 1e-5 working tolerance.
constexpr double kPartialRunVolumeGap = 1e-6;
// The closed cut chain is carried as a dense degree-1 curve lifted from a chart,
// so the constrained mesher would emit a very large interior mesh at the 1e-3
// default deflection. Watertightness is checked at 1e-2, still far below the
// cutter radius 0.2.
constexpr double kTessellationDeflection = 1e-2;

// The exact rational quadratic full circle (four 90 degree arcs, odd controls on
// the tangent intersection at radius sqrt(2), weights sqrt(2)/2), the same net
// as the M4g fixture.
geom::NurbsCurve closed_circle(double radius) {
  const double half_sqrt_two = std::sqrt(0.5);
  std::vector<geom::Point3d> controls;
  std::vector<double> weights;
  for (int step = 0; step <= 8; ++step) {
    const double angle = std::numbers::pi * 0.25 * static_cast<double>(step);
    const double reach = step % 2 == 0 ? radius : radius * std::sqrt(2.0);
    controls.push_back(
        geom::Point3d{reach * std::cos(angle), reach * std::sin(angle), 0.0});
    weights.push_back(step % 2 == 0 ? 1.0 : half_sqrt_two);
  }
  const std::vector<double> knots{0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0,
                                  3.0, 3.0, 4.0, 4.0, 4.0};
  return geom::NurbsCurve(2, knots, controls, weights);
}

geom::Brep section_prism() {
  geom::CurvedProfile2d profile;
  geom::ProfileSegment segment{};
  segment.start = geom::Point2d{1.0, 0.0};
  segment.end = geom::Point2d{1.0, 0.0};
  segment.is_nurbs = true;
  segment.curve = closed_circle(1.0);
  profile.segments.push_back(segment);
  const geom::Result<Brep> solid = geom::extrude_curved_profile(
      geom::Plane3{geom::Vec3d{0.0, 0.0, 1.0}, 0.0}, profile, 2.0, kTolerance);
  REQUIRE(solid.has_value());
  return solid.value();
}

// A radial cutter through the middle of the prism: axis along (1, 1, 0) at
// z = 1, length 4, radius 0.2. It cuts both NURBS wall faces and the periodic
// cylinder wall, so the intersection loops are closed chain cuts.
geom::Brep radial_cylinder() {
  const double inv = std::sqrt(0.5);
  const geom::Result<Brep> solid = geom::make_cylinder(
      geom::Point3d{-2.0 * inv, -2.0 * inv, 1.0}, geom::Vec3d{inv, inv, 0.0}, 0.2, 4.0,
      1e-9);
  REQUIRE(solid.has_value());
  return solid.value();
}

geom::Result<Brep> boolean(const geom::Brep& a, const geom::Brep& b,
                           geom::SolidBooleanOp op, double tolerance = kTolerance) {
  const geom::Result<geom::CurvedBooleanResult> result = geom::boolean_solid_curved(
      a, a.solid_ids().front(), b, b.solid_ids().front(), op,
      geom::CurvedBooleanOptions{tolerance});
  if (!result.has_value()) return result.error();
  return std::move(result.value().brep);
}

double volume_of(const Brep& brep) {
  const geom::Result<double> volume =
      geom::detail::curved_solid_volume(brep, brep.solid_ids().front(), kTolerance);
  REQUIRE(volume.has_value());
  return volume.value();
}

double relative_gap(double actual, double expected) {
  return std::abs(actual - expected) / std::abs(expected);
}

void check_watertight(const std::string& name, const Brep& brep,
                      double deflection = kTessellationDeflection) {
  geom::TessellationOptions options;
  options.deflection = deflection;
  const geom::Result<geom::TriMesh> mesh = geom::tessellate(brep, options);
  REQUIRE_MESSAGE(mesh.has_value(), name << ": " << mesh.error().message);
  REQUIRE(!mesh.value().triangles.empty());
  std::map<std::pair<std::uint32_t, std::uint32_t>, int> uses;
  for (const auto& triangle : mesh.value().triangles) {
    for (int k = 0; k < 3; ++k) {
      const std::uint32_t a = triangle[static_cast<std::size_t>(k)];
      const std::uint32_t b = triangle[static_cast<std::size_t>((k + 1) % 3)];
      uses[{std::min(a, b), std::max(a, b)}] += 1;
    }
  }
  for (const auto& [edge, count] : uses) {
    CHECK_MESSAGE(count == 2, name << ": open mesh edge");
  }
}

struct ClosedNurbsEdge {
  geom::EdgeId edge{};
  std::vector<geom::CoedgeId> uses;
};

std::vector<ClosedNurbsEdge> closed_nurbs_edges(const Brep& brep) {
  std::vector<ClosedNurbsEdge> result;
  for (const geom::EdgeId edge_id : brep.edge_ids()) {
    const geom::Edge& edge = brep.edge(edge_id);
    const geom::Point3d& start = brep.vertex(edge.v0).point;
    const geom::Point3d& end = brep.vertex(edge.v1).point;
    if (start[0] != end[0] || start[1] != end[1] || start[2] != end[2]) continue;
    if (edge.curve == geom::kNoGeometry) continue;
    if (std::get_if<geom::NurbsCurve>(&brep.geometry().curves[edge.curve]) == nullptr) {
      continue;
    }
    ClosedNurbsEdge entry;
    entry.edge = edge_id;
    for (const geom::CoedgeId coedge_id : brep.coedge_ids()) {
      if (brep.coedge(coedge_id).edge == edge_id) entry.uses.push_back(coedge_id);
    }
    result.push_back(std::move(entry));
  }
  return result;
}

}  // namespace

// M4h: the radial cylinder cuts each NURBS wall face along a closed intersection
// chain, so the loop carries a single closed NURBS curve instead of a sequence
// of open segments. Both the NURBS faces and the periodic cylinder wall must
// accept that chain.
TEST_CASE("closed NURBS cut chain: boolean operations are valid and watertight") {
  const Brep prism = section_prism();
  const Brep cylinder = radial_cylinder();
  const struct {
    const char* name;
    geom::SolidBooleanOp op;
    std::size_t faces;
    std::size_t edges;
  } cases[] = {
      {"difference", geom::SolidBooleanOp::difference, 7u, 15u},
      {"intersection", geom::SolidBooleanOp::intersection, 3u, 3u},
      {"union", geom::SolidBooleanOp::union_, 10u, 20u},
  };
  for (const auto& item : cases) {
    CAPTURE(item.name);
    const auto result = boolean(prism, cylinder, item.op);
    REQUIRE_MESSAGE(result.has_value(), item.name << ": " << result.error().message);
    const Brep& brep = result.value();
    CHECK(brep.face_count() == item.faces);
    CHECK(brep.edge_count() == item.edges);
    const geom::ValidationReport valid = geom::validate_topology(brep);
    CHECK_MESSAGE(valid.ok(), item.name << ": topology is not valid");
    CHECK(volume_of(brep) > 0.0);
    check_watertight(item.name, brep);
  }
}

TEST_CASE("closed NURBS cut chain: volume identities hold") {
  const Brep prism = section_prism();
  const Brep cylinder = radial_cylinder();
  const auto diff = boolean(prism, cylinder, geom::SolidBooleanOp::difference);
  REQUIRE_MESSAGE(diff.has_value(), diff.error().message);
  const auto inter = boolean(prism, cylinder, geom::SolidBooleanOp::intersection);
  REQUIRE_MESSAGE(inter.has_value(), inter.error().message);
  const auto uni = boolean(prism, cylinder, geom::SolidBooleanOp::union_);
  REQUIRE_MESSAGE(uni.has_value(), uni.error().message);
  const double prism_volume = volume_of(prism);
  const double cylinder_volume = volume_of(cylinder);
  const double difference_volume = volume_of(diff.value());
  const double intersection_volume = volume_of(inter.value());
  const double union_volume = volume_of(uni.value());
  CHECK(relative_gap(difference_volume + intersection_volume, prism_volume) <= kVolumeGap);
  CHECK(relative_gap(union_volume + intersection_volume,
                     prism_volume + cylinder_volume) <= kVolumeGap);
  CHECK(intersection_volume > 0.0);
  CHECK(intersection_volume < prism_volume);
  CHECK(intersection_volume < cylinder_volume);
}

TEST_CASE("closed NURBS cut chain: difference is deterministic") {
  const Brep prism = section_prism();
  const Brep cylinder = radial_cylinder();
  const auto first = boolean(prism, cylinder, geom::SolidBooleanOp::difference);
  REQUIRE_MESSAGE(first.has_value(), first.error().message);
  const auto second = boolean(prism, cylinder, geom::SolidBooleanOp::difference);
  REQUIRE_MESSAGE(second.has_value(), second.error().message);
  CHECK(first.value().face_count() == second.value().face_count());
  CHECK(first.value().edge_count() == second.value().edge_count());
  CHECK(volume_of(first.value()) == volume_of(second.value()));
}

TEST_CASE("closed NURBS cut chain: both faces share the closed curve") {
  const Brep prism = section_prism();
  const Brep cylinder = radial_cylinder();
  for (const geom::SolidBooleanOp op :
       {geom::SolidBooleanOp::difference, geom::SolidBooleanOp::union_}) {
    CAPTURE(static_cast<int>(op));
    const auto result = boolean(prism, cylinder, op);
    REQUIRE_MESSAGE(result.has_value(), result.error().message);
    const Brep& brep = result.value();
    const std::vector<ClosedNurbsEdge> closed = closed_nurbs_edges(brep);
    REQUIRE_MESSAGE(!closed.empty(), "expected a closed NURBS cut edge");
    for (const ClosedNurbsEdge& entry : closed) {
      const geom::Edge& edge = brep.edge(entry.edge);
      const geom::Point3d& start = brep.vertex(edge.v0).point;
      const geom::Point3d& end = brep.vertex(edge.v1).point;
      CHECK(start[0] == end[0]);
      CHECK(start[1] == end[1]);
      CHECK(start[2] == end[2]);
      REQUIRE(entry.uses.size() == 2u);
      const geom::Coedge& first = brep.coedge(entry.uses[0]);
      const geom::Coedge& second = brep.coedge(entry.uses[1]);
      CHECK(first.edge == entry.edge);
      CHECK(second.edge == entry.edge);
      CHECK(first.face != second.face);
      CHECK(first.pcurve != geom::kNoGeometry);
      CHECK(second.pcurve != geom::kNoGeometry);
      const auto* curve =
          std::get_if<geom::NurbsCurve>(&brep.geometry().curves[edge.curve]);
      REQUIRE(curve != nullptr);
      CHECK(curve->control_count() > 2u);
    }
  }
}

// M4i: a box face that passes through the prism's vertical patch seams used to
// leave a sliver along the seam and then fail to mesh the NURBS patches. The
// seam-hugging cut chains are dropped as boundary cuts, the surviving seam edge
// takes the exact straight segment from the prism, and the box plane's chain
// curve is not forced onto the neighbouring patch.
TEST_CASE("plane through a NURBS seam cuts the closed-section prism") {
  const Brep prism = section_prism();
  const geom::Result<Brep> box_result =
      geom::make_box(geom::Point3d{0.0, -2.0, -1.0}, geom::Point3d{2.0, 2.0, 3.0}, 1e-9);
  REQUIRE(box_result.has_value());
  const Brep& box = box_result.value();
  const struct {
    const char* name;
    geom::SolidBooleanOp op;
    std::size_t faces;
    std::size_t edges;
    double volume;
  } cases[] = {
      {"difference", geom::SolidBooleanOp::difference, 5u, 9u, std::numbers::pi},
      {"intersection", geom::SolidBooleanOp::intersection, 5u, 9u, std::numbers::pi},
      {"union", geom::SolidBooleanOp::union_, 10u, 21u, 32.0 + std::numbers::pi},
  };
  for (const auto& item : cases) {
    CAPTURE(item.name);
    const auto result = boolean(prism, box, item.op);
    REQUIRE_MESSAGE(result.has_value(), item.name << ": " << result.error().message);
    const Brep& brep = result.value();
    CHECK(brep.face_count() == item.faces);
    CHECK(brep.edge_count() == item.edges);
    const geom::ValidationReport valid = geom::validate_topology(brep);
    CHECK_MESSAGE(valid.ok(), item.name << ": topology is not valid");
    CHECK(relative_gap(volume_of(brep), item.volume) <= kVolumeGap);
    check_watertight(item.name, brep);
  }
}

// M4j: a box slab trims the prism cap arcs away from the quarter-arc knots and
// the wall NURBS faces. The surviving partial runs of the original NURBS edges
// must still be healed into subcurves on both sides; leaving the cap boundary as
// thousands of chords makes the assembler reject the result with a self-touch.
TEST_CASE("a box slab trims NURBS boundary runs and heals the survivors") {
  const Brep prism = section_prism();
  const double sqrt_three_over_two = std::sqrt(3.0) * 0.5;
  const struct {
    const char* name;
    geom::Point3d low;
    geom::Point3d high;
    double box_volume;
    double intersection_volume;
  } boxes[] = {
      {"x0_slab", geom::Point3d{0.0, -0.5, -1.0}, geom::Point3d{2.0, 0.5, 3.0}, 8.0,
       sqrt_three_over_two + std::numbers::pi / 3.0},
      {"through_knot", geom::Point3d{0.5, -0.5, -1.0}, geom::Point3d{2.0, 0.5, 3.0}, 6.0,
       sqrt_three_over_two + std::numbers::pi / 3.0 - 1.0},
  };
  const struct {
    const char* name;
    geom::SolidBooleanOp op;
    std::size_t faces;
    std::size_t edges;
  } operations[] = {
      {"difference", geom::SolidBooleanOp::difference, 9u, 21u},
      {"intersection", geom::SolidBooleanOp::intersection, 7u, 15u},
      {"union", geom::SolidBooleanOp::union_, 13u, 33u},
  };
  for (const auto& box_spec : boxes) {
    CAPTURE(box_spec.name);
    const auto box_result = geom::make_box(box_spec.low, box_spec.high, 1e-9);
    REQUIRE(box_result.has_value());
    const Brep& box = box_result.value();
    const double prism_volume = 2.0 * std::numbers::pi;
    for (const auto& operation : operations) {
      CAPTURE(operation.name);
      const auto result = boolean(prism, box, operation.op);
      REQUIRE_MESSAGE(result.has_value(),
                      operation.name << ": " << result.error().message);
      const Brep& brep = result.value();
      CHECK(brep.face_count() == operation.faces);
      CHECK(brep.edge_count() == operation.edges);
      const geom::ValidationReport valid = geom::validate_topology(brep);
      CHECK_MESSAGE(valid.ok(), operation.name << ": topology is not valid");
      double expected = box_spec.intersection_volume;
      if (operation.op == geom::SolidBooleanOp::difference) {
        expected = prism_volume - box_spec.intersection_volume;
      } else if (operation.op == geom::SolidBooleanOp::union_) {
        expected = prism_volume + box_spec.box_volume - box_spec.intersection_volume;
      }
      CHECK(relative_gap(volume_of(brep), expected) <= kPartialRunVolumeGap);
      check_watertight(operation.name, brep);
    }
  }
}

// M4k: the same slab cuts at boolean tolerance 1e-7. The operand prism is still
// sampled and snapped at 1e-5; asking the boolean for a finer tolerance must
// not shrink the partial-run healing window below the fidelity of the input
// B-rep, or the trimmed wall arcs are left as chords and the assembler refuses
// the result with a self-touch.
TEST_CASE("a fine boolean tolerance heals NURBS slab runs sampled at the operand tolerance") {
  constexpr double kFineBooleanTolerance = 1e-7;
  const Brep prism = section_prism();
  const double sqrt_three_over_two = std::sqrt(3.0) * 0.5;
  const struct {
    const char* name;
    geom::Point3d low;
    geom::Point3d high;
    double box_volume;
    double intersection_volume;
  } boxes[] = {
      {"x0_slab", geom::Point3d{0.0, -0.5, -1.0}, geom::Point3d{2.0, 0.5, 3.0}, 8.0,
       sqrt_three_over_two + std::numbers::pi / 3.0},
      {"through_knot", geom::Point3d{0.5, -0.5, -1.0}, geom::Point3d{2.0, 0.5, 3.0}, 6.0,
       sqrt_three_over_two + std::numbers::pi / 3.0 - 1.0},
  };
  const struct {
    const char* name;
    geom::SolidBooleanOp op;
    std::size_t faces;
    std::size_t edges;
  } operations[] = {
      {"difference", geom::SolidBooleanOp::difference, 9u, 21u},
      {"intersection", geom::SolidBooleanOp::intersection, 7u, 15u},
      {"union", geom::SolidBooleanOp::union_, 13u, 33u},
  };
  for (const auto& box_spec : boxes) {
    CAPTURE(box_spec.name);
    const auto box_result = geom::make_box(box_spec.low, box_spec.high, 1e-9);
    REQUIRE(box_result.has_value());
    const Brep& box = box_result.value();
    const double prism_volume = 2.0 * std::numbers::pi;
    for (const auto& operation : operations) {
      CAPTURE(operation.name);
      CAPTURE(kFineBooleanTolerance);
      const auto result = boolean(prism, box, operation.op, kFineBooleanTolerance);
      REQUIRE_MESSAGE(result.has_value(),
                      operation.name << ": " << result.error().message);
      const Brep& brep = result.value();
      CHECK(brep.face_count() == operation.faces);
      CHECK(brep.edge_count() == operation.edges);
      const geom::ValidationReport valid = geom::validate_topology(brep);
      CHECK_MESSAGE(valid.ok(), operation.name << ": topology is not valid");
      double expected = box_spec.intersection_volume;
      if (operation.op == geom::SolidBooleanOp::difference) {
        expected = prism_volume - box_spec.intersection_volume;
      } else if (operation.op == geom::SolidBooleanOp::union_) {
        expected = prism_volume + box_spec.box_volume - box_spec.intersection_volume;
      }
      CHECK(relative_gap(volume_of(brep), expected) <= kPartialRunVolumeGap);
      check_watertight(operation.name, brep);
    }
  }
}

// M4l: a box whose four side faces touch the inscribed closed-section prism
// along vertical tangents. The four NURBS wall patches meet the box side
// planes tangentially, and at tolerance 1e-3 the traced lines of the cap
// planes graze the circular cap boundary inside the trim band. Intersection
// and union are regular solids at every tolerance in the window.
TEST_CASE("tangent box contact: a NURBS prism and a touching box intersect and unite across the tolerance window") {
  const Brep prism = section_prism();
  const auto box_result = geom::make_box(geom::Point3d{-1.0, -1.0, -1.0},
                                         geom::Point3d{1.0, 1.0, 3.0}, 1e-9);
  REQUIRE(box_result.has_value());
  const Brep& box = box_result.value();
  const double prism_volume = 2.0 * std::numbers::pi;
  const struct {
    const char* name;
    geom::SolidBooleanOp op;
    double expected_volume;
  } operations[] = {
      {"intersection", geom::SolidBooleanOp::intersection, prism_volume},
      {"union", geom::SolidBooleanOp::union_, 16.0},
  };
  for (const double tolerance : {1e-7, 1e-5, 1e-3}) {
    CAPTURE(tolerance);
    for (const auto& operation : operations) {
      CAPTURE(operation.name);
      const auto result = boolean(prism, box, operation.op, tolerance);
      REQUIRE_MESSAGE(result.has_value(),
                      operation.name << ": " << result.error().message);
      const Brep& brep = result.value();
      CHECK(brep.face_count() == 6);
      CHECK(brep.edge_count() == 12);
      const geom::ValidationReport valid = geom::validate_topology(brep);
      CHECK_MESSAGE(valid.ok(), operation.name << ": topology is not valid");
      CHECK(relative_gap(volume_of(brep), operation.expected_volume) <= kPartialRunVolumeGap);
      check_watertight(operation.name, brep);
    }
  }
}

// M4l: the prism is inscribed in the box, so the differences are legitimately
// rejected: the box removes the whole prism (empty) and the prism splits the
// box into four corner columns (not a single connected component). Both must
// keep their existing diagnosis instead of failing to cut.
TEST_CASE("tangent box contact: the differences are diagnosed instead of failing to cut") {
  const Brep prism = section_prism();
  const auto box_result = geom::make_box(geom::Point3d{-1.0, -1.0, -1.0},
                                         geom::Point3d{1.0, 1.0, 3.0}, 1e-9);
  REQUIRE(box_result.has_value());
  const Brep& box = box_result.value();
  for (const double tolerance : {1e-7, 1e-5, 1e-3}) {
    CAPTURE(tolerance);
    const auto removed = boolean(prism, box, geom::SolidBooleanOp::difference, tolerance);
    REQUIRE_FALSE(removed.has_value());
    CHECK(removed.error().message == "boolean_solid_curved: result is empty");
    const auto remaining = boolean(box, prism, geom::SolidBooleanOp::difference, tolerance);
    REQUIRE_FALSE(remaining.has_value());
    CHECK(remaining.error().message ==
          "boolean_solid_curved: result is not a single connected component");
  }
}

// M4m: the same slab cuts at coarse boolean tolerance 1e-3, where the welding
// slack (64 * tolerance) is large. The whole-curve healing phase used to accept
// interior cut-line starts, walk past the source curve's end into the
// neighbouring circular samples, and treat the short open cut lines as closed
// curves; the healed cap then no longer matched the NURBS wall's trimmed arcs
// and the assembler rejected the result with a self-touch. The volumes at 1e-3
// are accurate to a few 1e-5 relative (the coarse boolean snap tolerance),
// hence the wider volume gap than for the fine-tolerance cases.
TEST_CASE("a coarse boolean tolerance heals NURBS slab runs without swallowing neighbours") {
  constexpr double kCoarseBooleanTolerance = 1e-3;
  constexpr double kCoarseVolumeGap = 1e-4;
  const Brep prism = section_prism();
  const double sqrt_three_over_two = std::sqrt(3.0) * 0.5;
  const struct {
    const char* name;
    geom::Point3d low;
    geom::Point3d high;
    double box_volume;
    double intersection_volume;
  } boxes[] = {
      {"x0_slab", geom::Point3d{0.0, -0.5, -1.0}, geom::Point3d{2.0, 0.5, 3.0}, 8.0,
       sqrt_three_over_two + std::numbers::pi / 3.0},
      {"through_knot", geom::Point3d{0.5, -0.5, -1.0}, geom::Point3d{2.0, 0.5, 3.0}, 6.0,
       sqrt_three_over_two + std::numbers::pi / 3.0 - 1.0},
  };
  const struct {
    const char* name;
    geom::SolidBooleanOp op;
    std::size_t faces;
    std::size_t edges;
  } operations[] = {
      {"difference", geom::SolidBooleanOp::difference, 9u, 21u},
      {"intersection", geom::SolidBooleanOp::intersection, 7u, 15u},
      {"union", geom::SolidBooleanOp::union_, 13u, 33u},
  };
  for (const auto& box_spec : boxes) {
    CAPTURE(box_spec.name);
    const auto box_result = geom::make_box(box_spec.low, box_spec.high, 1e-9);
    REQUIRE(box_result.has_value());
    const Brep& box = box_result.value();
    const double prism_volume = 2.0 * std::numbers::pi;
    for (const auto& operation : operations) {
      CAPTURE(operation.name);
      CAPTURE(kCoarseBooleanTolerance);
      const auto result = boolean(prism, box, operation.op, kCoarseBooleanTolerance);
      REQUIRE_MESSAGE(result.has_value(),
                      operation.name << ": " << result.error().message);
      const Brep& brep = result.value();
      CHECK(brep.face_count() == operation.faces);
      CHECK(brep.edge_count() == operation.edges);
      const geom::ValidationReport valid = geom::validate_topology(brep);
      CHECK_MESSAGE(valid.ok(), operation.name << ": topology is not valid");
      double expected = box_spec.intersection_volume;
      if (operation.op == geom::SolidBooleanOp::difference) {
        expected = prism_volume - box_spec.intersection_volume;
      } else if (operation.op == geom::SolidBooleanOp::union_) {
        expected = prism_volume + box_spec.box_volume - box_spec.intersection_volume;
      }
      CHECK(relative_gap(volume_of(brep), expected) <= kCoarseVolumeGap);
      check_watertight(operation.name, brep);
    }
  }
}

// M4o (D1): the prism and the box share the bottom cap plane z = 0 (outward
// normal -z) and the top cap plane z = 2 (outward normal +z). Each prism cap is
// strictly inside the matching box cap with the same direction. The union is
// the box and the intersection is the prism; their cap faces must be kept whole
// rather than cut, healed or classified as coincident fragments.
TEST_CASE("coplanar box caps: nested same-direction caps select the outer or inner face") {
  const Brep prism = section_prism();
  const auto box_result = geom::make_box(geom::Point3d{-1.5, -1.5, 0.0},
                                         geom::Point3d{1.5, 1.5, 2.0}, 1e-9);
  REQUIRE(box_result.has_value());
  const Brep& box = box_result.value();
  const double prism_volume = 2.0 * std::numbers::pi;
  const struct {
    const char* name;
    geom::SolidBooleanOp op;
    double expected_volume;
  } operations[] = {
      {"intersection", geom::SolidBooleanOp::intersection, prism_volume},
      {"union", geom::SolidBooleanOp::union_, 18.0},
  };
  const auto check_result = [&](const Brep& left, const Brep& right,
                                const auto& operation, double tolerance) {
    CAPTURE(tolerance);
    CAPTURE(operation.name);
    const auto result = boolean(left, right, operation.op, tolerance);
    REQUIRE_MESSAGE(result.has_value(), operation.name << ": " << result.error().message);
    const Brep& brep = result.value();
    CHECK(brep.face_count() == 6);
    CHECK(brep.edge_count() == 12);
    const geom::ValidationReport valid = geom::validate_topology(brep);
    CHECK_MESSAGE(valid.ok(), operation.name << ": topology is not valid");
    CHECK(relative_gap(volume_of(brep), operation.expected_volume) <= kPartialRunVolumeGap);
    check_watertight(operation.name, brep);
  };
  for (const double tolerance : {1e-7, 1e-5, 1e-3}) {
    for (const auto& operation : operations) {
      check_result(prism, box, operation, tolerance);
    }
    const auto empty = boolean(prism, box, geom::SolidBooleanOp::difference, tolerance);
    REQUIRE_FALSE(empty.has_value());
    CHECK(empty.error().code == geom::Errc::numeric_failure);
    CHECK(std::string{empty.error().message} == "boolean_solid_curved: result is empty");
  }
  // The outer face belongs to A when the operands are swapped; the face-level
  // action table must not assume that the outer cap is always on B.
  for (const auto& operation : operations) {
    check_result(box, prism, operation, kTolerance);
  }
}

// M4o (D2a): the strictly nested inner cap cuts a cavity into the outer cap.
// Difference and symmetric difference keep the outer box with the inner solid
// removed; the inner cap is dropped and the outer cap is split along the inner
// rim and healed back to the exact NURBS/straight boundary of the walls.
TEST_CASE("coplanar box caps: strictly nested outer-minus-inner caps are trimmed and healed") {
  const Brep prism = section_prism();
  const auto box_result = geom::make_box(geom::Point3d{-1.5, -1.5, 0.0},
                                         geom::Point3d{1.5, 1.5, 2.0}, 1e-9);
  const auto inner_result = geom::make_box(geom::Point3d{-1.0, -1.0, 0.0},
                                           geom::Point3d{1.0, 1.0, 2.0}, 1e-9);
  REQUIRE(box_result.has_value());
  REQUIRE(inner_result.has_value());
  const Brep& box = box_result.value();
  const Brep& inner = inner_result.value();
  const double prism_volume = 2.0 * std::numbers::pi;
  const double outer_volume = 18.0;
  const auto check_trimmed = [&](const char* name, const Brep& left, const Brep& right,
                                 geom::SolidBooleanOp op, double expected_volume,
                                 double tolerance) {
    CAPTURE(tolerance);
    CAPTURE(name);
    const auto result = boolean(left, right, op, tolerance);
    REQUIRE_MESSAGE(result.has_value(), name << ": " << result.error().message);
    const Brep& brep = result.value();
    CHECK(brep.face_count() == 10);
    CHECK(brep.edge_count() == 24);
    const geom::ValidationReport valid = geom::validate_topology(brep);
    CHECK_MESSAGE(valid.ok(), name << ": topology is not valid");
    CHECK(relative_gap(volume_of(brep), expected_volume) <= kPartialRunVolumeGap);
    check_watertight(name, brep);
  };
  for (const double tolerance : {1e-7, 1e-5, 1e-3}) {
    check_trimmed("box - prism difference", box, prism, geom::SolidBooleanOp::difference,
                  outer_volume - prism_volume, tolerance);
    check_trimmed("box - prism symmetric difference", box, prism,
                  geom::SolidBooleanOp::symmetric_difference, outer_volume - prism_volume,
                  tolerance);
    check_trimmed("prism - box symmetric difference", prism, box,
                  geom::SolidBooleanOp::symmetric_difference, outer_volume - prism_volume,
                  tolerance);
    check_trimmed("box - inner box difference", box, inner, geom::SolidBooleanOp::difference,
                  outer_volume - 8.0, tolerance);
    check_trimmed("box - inner box symmetric difference", box, inner,
                  geom::SolidBooleanOp::symmetric_difference, outer_volume - 8.0, tolerance);
    check_trimmed("inner box - box symmetric difference", inner, box,
                  geom::SolidBooleanOp::symmetric_difference, outer_volume - 8.0, tolerance);
  }
  // The complementary direction remains the D1 empty result at every tolerance.
  for (const double tolerance : {1e-7, 1e-5, 1e-3}) {
    for (const Brep* inner_solid : {&prism, &inner}) {
      const auto empty = boolean(*inner_solid, box, geom::SolidBooleanOp::difference, tolerance);
      REQUIRE_FALSE(empty.has_value());
      CHECK(empty.error().code == geom::Errc::numeric_failure);
      CHECK(std::string{empty.error().message} == "boolean_solid_curved: result is empty");
    }
  }
}

// M4o (D1): only strictly nested same-direction planar pairs are handled. The
// remaining coplanar contacts must keep the existing unsupported diagnosis.
TEST_CASE("coplanar box caps: unsupported contacts keep the existing coplanar diagnosis") {
  const Brep prism = section_prism();
  const auto outer_result = geom::make_box(geom::Point3d{-1.5, -1.5, 0.0},
                                           geom::Point3d{1.5, 1.5, 2.0}, 1e-9);
  const auto partial_result = geom::make_box(geom::Point3d{-0.5, -0.5, 0.0},
                                             geom::Point3d{1.5, 1.5, 2.0}, 1e-9);
  const auto touching_result = geom::make_box(geom::Point3d{-1.0, -1.0, 0.0},
                                              geom::Point3d{1.0, 1.0, 2.0}, 1e-9);
  const auto below_result = geom::make_box(geom::Point3d{-1.5, -1.5, -2.0},
                                           geom::Point3d{1.5, 1.5, 0.0}, 1e-9);
  REQUIRE(outer_result.has_value());
  REQUIRE(partial_result.has_value());
  REQUIRE(touching_result.has_value());
  REQUIRE(below_result.has_value());
  const Brep& outer = outer_result.value();
  const Brep& partial = partial_result.value();
  const Brep& touching = touching_result.value();
  const Brep& below = below_result.value();
  const auto expect_coplanar_error = [](const geom::Result<Brep>& result) {
    REQUIRE_FALSE(result.has_value());
    CHECK(result.error().code == geom::Errc::unsupported);
    CHECK(std::string{result.error().message} ==
          "boolean_solid_curved: coplanar face contact is not supported yet");
  };

  // Partial overlap and boundary contact are not strict containment.
  expect_coplanar_error(boolean(prism, partial, geom::SolidBooleanOp::union_));
  expect_coplanar_error(boolean(partial, prism, geom::SolidBooleanOp::union_));
  expect_coplanar_error(boolean(prism, touching, geom::SolidBooleanOp::union_));

  // The box below z = 0 has its top cap on z = 0 with outward normal +z, opposite
  // to the prism bottom cap; the pair must still be refused as coplanar contact.
  expect_coplanar_error(boolean(prism, below, geom::SolidBooleanOp::union_));
  expect_coplanar_error(boolean(below, prism, geom::SolidBooleanOp::union_));

  // Identical faces are not strictly nested, and a partial overlap in the
  // outer-minus-inner direction is still general coplanar overlap in D2a.
  expect_coplanar_error(boolean(outer, outer, geom::SolidBooleanOp::difference));
  expect_coplanar_error(boolean(outer, partial, geom::SolidBooleanOp::difference));
  expect_coplanar_error(boolean(outer, partial, geom::SolidBooleanOp::symmetric_difference));

  // A cylinder cap is strictly inside the box cap, but its rim carrier is a
  // CircleCurve3, which D2a deliberately leaves outside the trim path.
  const auto cylinder_result = geom::make_cylinder(
      geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{0.0, 0.0, 1.0}, 0.5, 2.0, 1e-9);
  REQUIRE(cylinder_result.has_value());
  expect_coplanar_error(boolean(outer, cylinder_result.value(), geom::SolidBooleanOp::difference));
}
