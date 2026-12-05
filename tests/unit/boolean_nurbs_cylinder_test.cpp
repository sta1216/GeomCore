#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <string_view>
#include <utility>
#include <vector>

#include <geom/brep/boolean_solid_curved.hpp>
#include <geom/brep/curved_section.hpp>
#include <geom/brep/detail/curved_volume.hpp>
#include <geom/brep/primitives.hpp>
#include <geom/brep/tessellate.hpp>
#include <geom/brep/validate.hpp>
#include <geom/core/error.hpp>
#include <geom/surfaces/plane.hpp>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kTolerance = 1e-5;
constexpr double kSweepGap = 1e-3;
constexpr double kCylinderRadius = 0.7;
constexpr double kCylinderHeight = 1.6;

geom::ProfileSegment arc_segment(geom::Point2d start, geom::Point2d end, geom::Point2d center,
                                 double radius, double sweep) {
  geom::ProfileSegment segment{};
  segment.start = start;
  segment.end = end;
  segment.is_arc = true;
  segment.center = center;
  segment.radius = radius;
  segment.arc_sweep = sweep;
  return segment;
}

geom::ProfileSegment cubic_segment(geom::Point2d start, geom::Point2d first,
                                   geom::Point2d second, geom::Point2d end) {
  geom::ProfileSegment segment{};
  segment.start = start;
  segment.end = end;
  segment.is_nurbs = true;
  segment.curve = geom::NurbsCurve(
      3, {0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0},
      {geom::Point3d{start[0], start[1], 0.0}, geom::Point3d{first[0], first[1], 0.0},
       geom::Point3d{second[0], second[1], 0.0}, geom::Point3d{end[0], end[1], 0.0}},
      {1.0, 1.0, 1.0, 1.0});
  return segment;
}

geom::CurvedProfile2d teardrop() {
  geom::CurvedProfile2d profile;
  profile.segments.push_back(arc_segment({-1.0, 0.0}, {0.0, -1.0}, {0.0, 0.0}, 1.0, kPi / 2.0));
  profile.segments.push_back(arc_segment({0.0, -1.0}, {1.0, 0.0}, {0.0, 0.0}, 1.0, kPi / 2.0));
  profile.segments.push_back(cubic_segment({1.0, 0.0}, {1.2, 0.7}, {0.6, 1.6}, {0.0, 1.6}));
  profile.segments.push_back(cubic_segment({0.0, 1.6}, {-0.6, 1.6}, {-1.2, 0.7}, {-1.0, 0.0}));
  return profile;
}

geom::Brep section_prism(double height, double tolerance) {
  const geom::Result<geom::Brep> prism = geom::extrude_curved_profile(
      geom::Plane3{geom::Vec3d{0.0, 0.0, 1.0}, 0.0}, teardrop(), height, tolerance);
  REQUIRE(prism.has_value());
  return prism.value();
}

geom::Brep cylinder_cutter() {
  const geom::Result<geom::Brep> cylinder = geom::make_cylinder(
      geom::Point3d{-0.4, -0.4, 0.8}, geom::Vec3d{0.0, 0.0, 1.0}, kCylinderRadius,
      kCylinderHeight, 1e-9);
  REQUIRE(cylinder.has_value());
  return cylinder.value();
}

geom::Brep box_cutter() {
  const geom::Result<geom::Brep> box = geom::make_box(geom::Point3d{-1.2, -1.2, 0.0},
                                                      geom::Point3d{1.7, 1.2, 3.0}, 1e-9);
  REQUIRE(box.has_value());
  return box.value();
}

geom::Result<geom::Brep> boolean(const geom::Brep& a, const geom::Brep& b,
                                 geom::SolidBooleanOp op, double tolerance) {
  const geom::Result<geom::CurvedBooleanResult> result = geom::boolean_solid_curved(
      a, a.solid_ids().front(), b, b.solid_ids().front(), op,
      geom::CurvedBooleanOptions{tolerance});
  if (!result.has_value()) return result.error();
  return std::move(result.value().brep);
}

double volume_of(const geom::Brep& brep, double tolerance = kTolerance) {
  const geom::Result<double> volume = geom::detail::curved_solid_volume(
      brep, brep.solid_ids().front(), std::max(1e-6, tolerance));
  REQUIRE(volume.has_value());
  return volume.value();
}

double relative_gap(double actual, double expected) {
  return std::abs(actual - expected) / std::abs(expected);
}

bool watertight(const geom::TriMesh& mesh) {
  std::map<std::pair<std::uint32_t, std::uint32_t>, int> uses;
  for (const auto& triangle : mesh.triangles) {
    for (int k = 0; k < 3; ++k) {
      const std::uint32_t a = triangle[static_cast<std::size_t>(k)];
      const std::uint32_t b = triangle[static_cast<std::size_t>((k + 1) % 3)];
      if (a >= mesh.positions.size() || b >= mesh.positions.size()) return false;
      uses[{std::min(a, b), std::max(a, b)}] += 1;
    }
  }
  if (uses.empty()) return false;
  for (const auto& [edge, count] : uses) {
    if (count != 2) return false;
  }
  return true;
}

geom::TriMesh mesh_of(const geom::Brep& brep) {
  geom::TessellationOptions options;
  options.deflection = 1e-3;
  const geom::Result<geom::TriMesh> mesh = geom::tessellate(brep, options);
  REQUIRE(mesh.has_value());
  return mesh.value();
}

// Deterministic coarse lattice: a sanity bound, not an accuracy reference.
double lattice_volume(const geom::TriMesh& a, const geom::TriMesh& b, int samples) {
  double lo[3] = {1e300, 1e300, 1e300};
  double hi[3] = {-1e300, -1e300, -1e300};
  for (const geom::TriMesh* mesh : {&a, &b}) {
    for (const geom::Point3d& p : mesh->positions) {
      for (int k = 0; k < 3; ++k) {
        lo[k] = std::min(lo[k], p[static_cast<std::size_t>(k)]);
        hi[k] = std::max(hi[k], p[static_cast<std::size_t>(k)]);
      }
    }
  }
  const double cell[3] = {(hi[0] - lo[0]) / samples, (hi[1] - lo[1]) / samples,
                          (hi[2] - lo[2]) / samples};
  const double cell_volume = cell[0] * cell[1] * cell[2];
  std::size_t inside = 0;
  for (int i = 0; i < samples; ++i) {
    for (int j = 0; j < samples; ++j) {
      for (int k = 0; k < samples; ++k) {
        const geom::Point3d p{lo[0] + (i + 0.5) * cell[0], lo[1] + (j + 0.5) * cell[1],
                              lo[2] + (k + 0.5) * cell[2]};
        const geom::Result<bool> in_a = geom::point_in_tessellation(a, p, kTolerance);
        if (!in_a.has_value() || !in_a.value()) continue;
        const geom::Result<bool> in_b = geom::point_in_tessellation(b, p, kTolerance);
        if (!in_b.has_value() || !in_b.value()) continue;
        ++inside;
      }
    }
  }
  return static_cast<double>(inside) * cell_volume;
}

}  // namespace

TEST_CASE("nurbs cylinder boolean: intersects the prism") {
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Brep cylinder = cylinder_cutter();
  const geom::Result<geom::Brep> result =
      boolean(prism, cylinder, geom::SolidBooleanOp::intersection, kTolerance);
  REQUIRE(result.has_value());
  REQUIRE(geom::validate_topology(result.value()).ok());
  const geom::TriMesh mesh = mesh_of(result.value());
  CHECK(watertight(mesh));

  const double volume = volume_of(result.value());
  const double prism_volume = volume_of(prism);
  const double cylinder_volume = volume_of(cylinder);
  CHECK(volume > 0.0);
  CHECK(volume <= std::min(prism_volume, cylinder_volume) * (1.0 + 1e-9));
  const double coarse = lattice_volume(mesh_of(prism), mesh_of(cylinder), 32);
  CHECK(relative_gap(volume, coarse) <= 0.1);
}

TEST_CASE("nurbs cylinder boolean: the difference keeps the rest") {
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Brep cylinder = cylinder_cutter();
  const geom::Result<geom::Brep> difference =
      boolean(prism, cylinder, geom::SolidBooleanOp::difference, kTolerance);
  const geom::Result<geom::Brep> intersection =
      boolean(prism, cylinder, geom::SolidBooleanOp::intersection, kTolerance);
  REQUIRE(difference.has_value());
  REQUIRE(intersection.has_value());
  REQUIRE(geom::validate_topology(difference.value()).ok());
  const double gap = relative_gap(volume_of(difference.value()) + volume_of(intersection.value()),
                                  volume_of(prism));
  CHECK(gap <= 1e-9);
}

TEST_CASE("nurbs cylinder boolean: the union adds both") {
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Brep cylinder = cylinder_cutter();
  const geom::Result<geom::Brep> united =
      boolean(prism, cylinder, geom::SolidBooleanOp::union_, kTolerance);
  const geom::Result<geom::Brep> intersection =
      boolean(prism, cylinder, geom::SolidBooleanOp::intersection, kTolerance);
  REQUIRE(united.has_value());
  REQUIRE(intersection.has_value());
  REQUIRE(geom::validate_topology(united.value()).ok());
  const double expected =
      volume_of(prism) + volume_of(cylinder) - volume_of(intersection.value());
  CHECK(relative_gap(volume_of(united.value()), expected) <= 1e-9);
}

TEST_CASE("nurbs cylinder boolean: is deterministic") {
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Brep cylinder = cylinder_cutter();
  const geom::Result<geom::Brep> first =
      boolean(prism, cylinder, geom::SolidBooleanOp::intersection, kTolerance);
  const geom::Result<geom::Brep> second =
      boolean(prism, cylinder, geom::SolidBooleanOp::intersection, kTolerance);
  REQUIRE(first.has_value());
  REQUIRE(second.has_value());
  CHECK(first.value().face_count() == second.value().face_count());
  CHECK(first.value().edge_count() == second.value().edge_count());
  CHECK(first.value().vertex_count() == second.value().vertex_count());
  CHECK(volume_of(first.value()) == volume_of(second.value()));
}

TEST_CASE("nurbs cylinder boolean: survives the tolerance sweep") {
  const geom::Brep prism = section_prism(3.0, 1e-5);
  const geom::Brep cylinder = cylinder_cutter();
  double coarse_volume = 0.0;
  double fine_volume = 0.0;
  for (const double tolerance : {1e-4, 1e-5}) {
    const geom::Result<geom::Brep> result =
        boolean(prism, cylinder, geom::SolidBooleanOp::intersection, tolerance);
    REQUIRE_MESSAGE(result.has_value(), result.error().message);
    const double volume = volume_of(result.value(), tolerance);
    if (tolerance == 1e-4) {
      coarse_volume = volume;
    } else {
      fine_volume = volume;
    }
  }
  CHECK(relative_gap(coarse_volume, fine_volume) <= kSweepGap);
}

TEST_CASE("nurbs cylinder boolean: the prism volume matches the profile integral") {
  // A planar face contributes its area times a linear function of position, so a
  // chorded trim boundary biases it and nothing inside the face cancels that bias.
  // The extrusion's analytic volume is the profile integral times the height, which
  // is what pins the planar pcurve sampling density: at the model tolerance the
  // prism is short by 2.6e-6 relative, at tolerance / 8 by 1.0e-7.
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const double expected = geom::curved_profile_area(teardrop()) * 3.0;
  CHECK(relative_gap(volume_of(prism), expected) <= 1e-6);
}

TEST_CASE("nurbs cylinder boolean: refuses a cone cutter") {
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Result<geom::Brep> cone =
      geom::make_cone(geom::Point3d{-0.4, -0.4, 1.0}, geom::Vec3d{0.0, 0.0, 1.0}, 0.7, 1.5, 1e-9);
  REQUIRE(cone.has_value());
  const geom::Result<geom::Brep> result =
      boolean(prism, cone.value(), geom::SolidBooleanOp::intersection, kTolerance);
  REQUIRE(!result.has_value());
  CHECK(result.error().code == geom::Errc::unsupported);
  CHECK(std::string_view(result.error().message) ==
        "boolean_solid_curved: cone cutters are deferred to M4d-5c");
}

TEST_CASE("nurbs cylinder boolean: refuses a sphere cutter") {
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Result<geom::Brep> sphere = geom::make_sphere(geom::Point3d{0.4, 0.4, 1.5}, 0.8, 1e-9);
  REQUIRE(sphere.has_value());
  const geom::Result<geom::Brep> result =
      boolean(prism, sphere.value(), geom::SolidBooleanOp::intersection, kTolerance);
  REQUIRE(!result.has_value());
  CHECK(result.error().code == geom::Errc::unsupported);
  CHECK(std::string_view(result.error().message) ==
        "boolean_solid_curved: sphere cutters are deferred to M4d-5c");
}

TEST_CASE("nurbs cylinder boolean: refuses a torus cutter") {
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Result<geom::Brep> torus = geom::make_torus(
      geom::Point3d{0.4, 0.4, 1.5}, geom::Vec3d{0.0, 0.0, 1.0}, 0.6, 0.25, 1e-9);
  REQUIRE(torus.has_value());
  const geom::Result<geom::Brep> result =
      boolean(prism, torus.value(), geom::SolidBooleanOp::intersection, kTolerance);
  REQUIRE(!result.has_value());
  CHECK(result.error().code == geom::Errc::unsupported);
  CHECK(std::string_view(result.error().message) ==
        "boolean_solid_curved: torus cutters are deferred to M4d-5c");
}

TEST_CASE("nurbs cylinder boolean: keeps cylinder x box exact") {
  const geom::Brep box = box_cutter();
  const geom::Brep cylinder = cylinder_cutter();
  const geom::Result<geom::Brep> result =
      boolean(box, cylinder, geom::SolidBooleanOp::intersection, kTolerance);
  REQUIRE(result.has_value());
  REQUIRE(geom::validate_topology(result.value()).ok());
  CHECK(result.value().face_count() == 3u);
  CHECK(result.value().edge_count() == 3u);
  const double expected = kPi * kCylinderRadius * kCylinderRadius * kCylinderHeight;
  CHECK(relative_gap(volume_of(result.value()), expected) <= 1e-12);
}
TEST_CASE("nurbs cylinder boolean: rim samples are exact and shared") {
  const double pi = 3.14159265358979323846;
  const geom::CircleCurve3 circle{geom::Point3d{0.0, 0.0, 2.4}, geom::Vec3d{1.0, 0.0, 0.0},
                                  geom::Vec3d{0.0, 1.0, 0.0}, 0.7};
  const std::vector<geom::Point3d> samples =
      geom::detail::curved_boolean_rim_samples(circle, 0.0, 0.5 * pi, 1e-3);
  REQUIRE(samples.size() >= 3u);
  for (const geom::Point3d& point : samples) {
    const geom::Vec3d delta = point - circle.center;
    const double radial = std::sqrt(geom::dot(delta, delta));
    CHECK(std::abs(radial - circle.radius) <= 1e-12);
    CHECK(std::abs(delta[2]) <= 1e-12);
  }
  CHECK(samples.front()[0] == circle.eval(0.0)[0]);
  CHECK(samples.back()[0] == circle.eval(0.5 * pi)[0]);
  const std::vector<geom::Point3d> again =
      geom::detail::curved_boolean_rim_samples(circle, 0.0, 0.5 * pi, 1e-3);
  CHECK(again.size() == samples.size());
}