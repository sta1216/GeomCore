#include <doctest/doctest.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <numbers>
#include <utility>
#include <vector>

#include <geom/brep/boolean_solid_curved.hpp>
#include <geom/brep/curved_section.hpp>
#include <geom/brep/detail/curved_volume.hpp>
#include <geom/brep/primitives.hpp>
#include <geom/brep/tessellate.hpp>
#include <geom/brep/validate.hpp>
#include <geom/core/error.hpp>
#include <geom/curves/nurbs_curve.hpp>
#include <geom/surfaces/plane.hpp>
#include <geom/brep/topology.hpp>

using geom::Brep;

namespace {

constexpr double kTolerance = 1e-7;
constexpr double kVolumeGap = 1e-6;
constexpr double kPrismRadius = 1.0;
constexpr double kPrismHeight = 2.0;
constexpr double kCutterRadius = 0.5;
constexpr double kCutterHeight = 4.0;

// The exact rational quadratic full circle (four 90 degree arcs, odd controls on
// the tangent intersection at radius sqrt(2), weights sqrt(2)/2). Same net as
// `curved_section_closed_test.cpp`: it is a closed NURBS section, which M4f
// splits into four wall patches.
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

// A NURBS-bounded prism: the closed circle section extruded along +z. The two
// caps are planes; four side patches are NURBS.
geom::Brep section_prism() {
  geom::CurvedProfile2d profile;
  geom::ProfileSegment segment{};
  segment.start = geom::Point2d{kPrismRadius, 0.0};
  segment.end = geom::Point2d{kPrismRadius, 0.0};
  segment.is_nurbs = true;
  segment.curve = closed_circle(kPrismRadius);
  profile.segments.push_back(segment);
  const geom::Result<Brep> solid = geom::extrude_curved_profile(
      geom::Plane3{geom::Vec3d{0.0, 0.0, 1.0}, 0.0}, profile, kPrismHeight, kTolerance);
  REQUIRE(solid.has_value());
  return solid.value();
}

// The coaxial cylinder: it crosses both caps and protrudes past them, so its own
// caps lie outside the prism and the cut loops on the prism caps are circles.
geom::Brep cutter() {
  const geom::Result<Brep> solid = geom::make_cylinder(
      geom::Point3d{0.0, 0.0, -1.0}, geom::Vec3d{0.0, 0.0, 1.0}, kCutterRadius,
      kCutterHeight, 1e-9);
  REQUIRE(solid.has_value());
  return solid.value();
}

geom::Result<Brep> boolean(const geom::Brep& a, const geom::Brep& b,
                           geom::SolidBooleanOp op) {
  const geom::Result<geom::CurvedBooleanResult> result = geom::boolean_solid_curved(
      a, a.solid_ids().front(), b, b.solid_ids().front(), op,
      geom::CurvedBooleanOptions{kTolerance});
  if (!result.has_value()) return result.error();
  return std::move(result.value().brep);
}

double volume_of(const Brep& brep, double tolerance = kTolerance) {
  const geom::Result<double> volume =
      geom::detail::curved_solid_volume(brep, brep.solid_ids().front(), tolerance);
  REQUIRE(volume.has_value());
  return volume.value();
}

double relative_gap(double actual, double expected) {
  return std::abs(actual - expected) / std::abs(expected);
}

void check_result(const char* name, const Brep& brep, std::size_t faces, std::size_t edges,
                  double expected_volume) {
  CAPTURE(name);
  CHECK(brep.face_count() == faces);
  CHECK(brep.edge_count() == edges);
  const geom::ValidationReport valid = geom::validate_topology(brep);
  CHECK_MESSAGE(valid.ok(), name << ": topology is not valid");
  CHECK(relative_gap(volume_of(brep), expected_volume) <= kVolumeGap);
  const geom::Result<geom::TriMesh> mesh =
      geom::tessellate(brep, geom::TessellationOptions{});
  REQUIRE_MESSAGE(mesh.has_value(), name << ": " << mesh.error().message);
  CHECK(!mesh.value().triangles.empty());
  std::map<std::pair<std::uint32_t, std::uint32_t>, int> uses;
  for (const auto& triangle : mesh.value().triangles) {
    for (int k = 0; k < 3; ++k) {
      const std::uint32_t a = triangle[static_cast<std::size_t>(k)];
      const std::uint32_t b = triangle[static_cast<std::size_t>((k + 1) % 3)];
      uses[{std::min(a, b), std::max(a, b)}] += 1;
    }
  }
  for (const auto& [edge, count] : uses) CHECK_MESSAGE(count == 2, name << ": open mesh edge");
}

}  // namespace

// M4g: the cut the coaxial cylinder leaves on each planar cap of a NURBS-bounded
// prism is a closed chain. It used to be refused because the call carried NURBS
// faces at all; the chain is on a plane and follows the analytic lane.
TEST_CASE("closed chain on a planar face: the difference keeps the prism shell") {
  const geom::Result<Brep> cut = boolean(section_prism(), cutter(), geom::SolidBooleanOp::difference);
  REQUIRE_MESSAGE(cut.has_value(), cut.error().message);
  // Six prism faces with a circular hole in each cap, plus the cylinder wall.
  check_result("difference", cut.value(), 7u, 15u,
               2.0 * std::numbers::pi * kPrismHeight * 0.5 *
                   (kPrismRadius * kPrismRadius - kCutterRadius * kCutterRadius));
}

TEST_CASE("closed chain on a planar face: the intersection is the cylinder") {
  const geom::Result<Brep> cut =
      boolean(section_prism(), cutter(), geom::SolidBooleanOp::intersection);
  REQUIRE_MESSAGE(cut.has_value(), cut.error().message);
  // Two cylinder caps and the wall; the prism only trims the cylinder's height.
  check_result("intersection", cut.value(), 3u, 3u,
               std::numbers::pi * kCutterRadius * kCutterRadius * kPrismHeight);
}

TEST_CASE("closed chain on a planar face: the union keeps both stubs") {
  const geom::Result<Brep> cut =
      boolean(section_prism(), cutter(), geom::SolidBooleanOp::union_);
  REQUIRE_MESSAGE(cut.has_value(), cut.error().message);
  // The prism, plus the cylinder stubs above and below it.
  check_result("union", cut.value(), 10u, 18u,
               std::numbers::pi * kPrismHeight * kPrismRadius * kPrismRadius +
                   std::numbers::pi * kCutterRadius * kCutterRadius *
                       (kCutterHeight - kPrismHeight));
}

TEST_CASE("closed chain on a planar face: a repeated call is identical") {
  const geom::Brep prism = section_prism();
  const geom::Brep cylinder = cutter();
  const geom::Result<Brep> first = boolean(prism, cylinder, geom::SolidBooleanOp::difference);
  const geom::Result<Brep> second = boolean(prism, cylinder, geom::SolidBooleanOp::difference);
  REQUIRE(first.has_value());
  REQUIRE(second.has_value());
  CHECK(first.value().face_count() == second.value().face_count());
  CHECK(first.value().edge_count() == second.value().edge_count());
  CHECK(volume_of(first.value()) == volume_of(second.value()));
}

// M4g: the prism's cap rim is the closed rational circle chorded at the call
// tolerance, which is 32768 points at 1e-7. Choosing each arrangement cycle's
// representative point by ear clipping cost 190 s per cap, so a single
// difference took eight minutes. The O(n) centroid path keeps the whole case in
// single-digit seconds; the bound is deliberately loose and only has to catch a
// return to the quadratic behaviour.
TEST_CASE("closed chain on a planar face: a dense rim does not make the split quadratic") {
  const auto started = std::chrono::steady_clock::now();
  const geom::Result<Brep> cut =
      boolean(section_prism(), cutter(), geom::SolidBooleanOp::difference);
  const double elapsed =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
  REQUIRE_MESSAGE(cut.has_value(), cut.error().message);
  CHECK_MESSAGE(elapsed < 60.0, "difference took " << elapsed << " s");
}
