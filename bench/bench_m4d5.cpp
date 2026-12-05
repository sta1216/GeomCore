// M4d-5a benchmark: a NURBS-walled prism cut by a plane box.
//
// Measures assembly. measurement and topology of the intersection between a
// spline teardrop prism and an axis-aligned box, checks the volume against the
// closed-form value and fails with exit code 2 when the geometry is wrong.
//
// Build:  cmake -S . -B build-bench -DGEOM_BUILD_BENCH=ON -DGEOM_BUILD_TESTS=OFF \
//              -DGEOM_WERROR=ON && cmake --build build-bench --config Release --target geom_bench_m4d5
// Run:    build-bench/Release/geom_bench_m4d5.exe   (or build-bench/geom_bench_m4d5)

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <optional>

#include <geom/brep/boolean_solid_curved.hpp>
#include <geom/brep/curved_section.hpp>
#include <geom/brep/detail/curved_volume.hpp>
#include <geom/brep/primitives.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/validate.hpp>
#include <geom/cgeom/curved_profile2.hpp>
#include <geom/primitives/point.hpp>
#include <geom/primitives/vec.hpp>
#include <geom/surfaces/plane.hpp>

namespace {

using namespace geom;

constexpr int kSamples = 5;
constexpr double kTolerance = 1e-5;
constexpr double kVolumeTolerance = 1e-6;
constexpr double kVolumeGap = 2e-6;

constexpr double kHalfPi = 1.5707963267948966192313216916398;
constexpr double kPi = 2.0 * kHalfPi;

// The cone row stands a right cone on the prism's floor: base radius 0.7 at
// z = 0.6, apex at z = 2.2, so its base circle pokes out of the unit belly.
constexpr double kConeRadius = 0.7;
constexpr double kConeHeight = 1.6;

// Closed-form area of the teardrop: a half disk of radius one below the x axis
// plus the region above the axis between the two cubic Beziers. Green's theorem
// on those cubics integrates to exactly 2.662 for the control points below, so
// the expected volume needs no sampling at all.
constexpr double kBezierArea = 2.662;
constexpr double kSectionArea = kHalfPi + kBezierArea;

// The box spans z in [-1, 1.5], so a prism of height 3 loses its top 1.5.
constexpr double kCutHeight = 1.5;

using Clock = std::chrono::steady_clock;

double seconds_since(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}

struct Stats {
  double min;
  double median;
  double max;
};

Stats summarize(std::array<double, kSamples> samples) {
  std::sort(samples.begin(), samples.end());
  return Stats{samples[0], samples[kSamples / 2], samples[kSamples - 1]};
}

ProfileSegment arc_segment(const Point2d& start, const Point2d& end, const Point2d& center,
                           double radius, double sweep) {
  ProfileSegment segment;
  segment.start = start;
  segment.end = end;
  segment.is_arc = true;
  segment.center = center;
  segment.radius = radius;
  segment.arc_sweep = sweep;
  return segment;
}

ProfileSegment spline_segment(const Point2d& start, const Point2d& first_control,
                              const Point2d& second_control, const Point2d& end) {
  ProfileSegment segment;
  segment.start = start;
  segment.end = end;
  segment.is_nurbs = true;
  segment.curve = NurbsCurve(3, {0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0},
                             {Point3d{start[0], start[1], 0.0},
                              Point3d{first_control[0], first_control[1], 0.0},
                              Point3d{second_control[0], second_control[1], 0.0},
                              Point3d{end[0], end[1], 0.0}},
                             {1.0, 1.0, 1.0, 1.0});
  return segment;
}

// Counter-clockwise teardrop: the lower half is a circle, the upper half is two
// cubic Beziers meeting at (0, 1.6).
CurvedProfile2d teardrop_profile() {
  CurvedProfile2d profile;
  profile.segments = {
      arc_segment(Point2d{-1.0, 0.0}, Point2d{0.0, -1.0}, Point2d{0.0, 0.0}, 1.0, kHalfPi),
      arc_segment(Point2d{0.0, -1.0}, Point2d{1.0, 0.0}, Point2d{0.0, 0.0}, 1.0, kHalfPi),
      spline_segment(Point2d{1.0, 0.0}, Point2d{1.2, 0.7}, Point2d{0.6, 1.6},
                     Point2d{0.0, 1.6}),
      spline_segment(Point2d{0.0, 1.6}, Point2d{-0.6, 1.6}, Point2d{-1.2, 0.7},
                     Point2d{-1.0, 0.0}),
  };
  return profile;
}

// One measured workload: the timing summary plus the last volume and its
// topology counts. `volumes` keeps every sample so determinism is checkable.
struct Outcome {
  double measured = 0.0;
  std::size_t faces = 0;
  std::size_t edges = 0;
  Stats boolean{};
  Stats volume{};
  std::array<double, kSamples> volumes{};

  bool is_deterministic() const {
    for (int sample = 1; sample < kSamples; ++sample) {
      if (volumes[sample] != volumes[0]) return false;
    }
    return true;
  }
};

// Cuts `prism` with `cutter` `kSamples` times and fills the timing summary.
// `name` prefixes every failure message; a geometry failure returns nullopt.
std::optional<Outcome> measure(const char* name, const Brep& prism, const Brep& cutter,
                               SolidBooleanOp op) {
  std::array<double, kSamples> boolean{};
  std::array<double, kSamples> volume_samples{};
  Outcome outcome;
  for (int sample = 0; sample < kSamples; ++sample) {
    const auto start = Clock::now();
    const Result<CurvedBooleanResult> result = boolean_solid_curved(
        prism, prism.solid_ids().front(), cutter, cutter.solid_ids().front(), op,
        CurvedBooleanOptions{kTolerance});
    boolean[sample] = seconds_since(start);
    if (!result) {
      std::fprintf(stderr, "%s: boolean failed: %s\n", name, result.error().message);
      return std::nullopt;
    }
    const Brep& cut = result.value().brep;
    const ValidationReport report = validate_topology(cut);
    if (!report.ok()) {
      std::fprintf(stderr, "%s: topology is invalid\n", name);
      return std::nullopt;
    }
    outcome.faces = cut.face_count();
    outcome.edges = cut.edge_count();
    const auto volume_start = Clock::now();
    // The measured loops are re-read at the volume tolerance, so it can never be
    // tighter than the tolerance the solid was assembled at.
    const Result<double> volume = detail::curved_solid_volume(
        cut, cut.solid_ids().front(), std::max(kVolumeTolerance, kTolerance));
    volume_samples[sample] = seconds_since(volume_start);
    if (!volume) {
      std::fprintf(stderr, "%s: volume failed: %s\n", name, volume.error().message);
      return std::nullopt;
    }
    outcome.measured = volume.value();
    outcome.volumes[sample] = outcome.measured;
  }
  outcome.boolean = summarize(boolean);
  outcome.volume = summarize(volume_samples);
  return outcome;
}

void report(const char* name, const Outcome& outcome) {
  const Stats& b = outcome.boolean;
  const Stats& v = outcome.volume;
  std::printf("%-26s boolean %.3f/%.3f/%.3f ms  volume %.3f/%.3f/%.3f ms  (%zu faces, %zu edges)\n",
              name, b.min * 1e3, b.median * 1e3, b.max * 1e3, v.min * 1e3, v.median * 1e3,
              v.max * 1e3, outcome.faces, outcome.edges);
}

// Builds the teardrop prism every row cuts, after checking the section's
// closed-form area against `curved_profile_area`.
std::optional<Brep> make_prism(const char* name) {
  const CurvedProfile2d profile = teardrop_profile();
  const Result<void> valid = validate_curved_profile(profile);
  if (!valid) {
    std::fprintf(stderr, "%s: section is invalid: %s\n", name, valid.error().message);
    return std::nullopt;
  }
  const double area = curved_profile_area(profile);
  if (std::fabs(area - kSectionArea) > 1e-12 * kSectionArea) {
    std::fprintf(stderr, "%s: section area %.15f, expected %.15f\n", name, area, kSectionArea);
    return std::nullopt;
  }
  const Result<Brep> prism =
      extrude_curved_profile(Plane3{Vec3d{0.0, 0.0, 1.0}, 0.0}, profile, 3.0, kTolerance);
  if (!prism) {
    std::fprintf(stderr, "%s: prism failed: %s\n", name, prism.error().message);
    return std::nullopt;
  }
  return prism.value();
}

// Row one: the plane box cuts the prism exactly at height 1.5, so the volume has
// a closed form and the row fails when the geometry is wrong.
int run_box_row() {
  const char* name = "nurbs prism x plane box";
  std::optional<Brep> prism = make_prism(name);
  if (!prism) return 2;
  const Result<Brep> box = make_box(Point3d{-2.0, -2.0, -1.0}, Point3d{2.0, 2.0, kCutHeight}, 1e-9);
  if (!box) {
    std::fprintf(stderr, "%s: box failed: %s\n", name, box.error().message);
    return 2;
  }
  const std::optional<Outcome> outcome =
      measure(name, prism.value(), box.value(), SolidBooleanOp::intersection);
  if (!outcome) return 2;
  const double expected = kSectionArea * kCutHeight;
  if (std::fabs(outcome->measured - expected) > kVolumeGap * expected) {
    std::fprintf(stderr, "%s: volume %.12f, expected %.12f\n", name, outcome->measured, expected);
    return 2;
  }
  if (!outcome->is_deterministic()) {
    std::fprintf(stderr, "%s: volume is not deterministic\n", name);
    return 2;
  }
  report(name, *outcome);
  std::printf("%-26s volume %.12f (expected %.12f)\n", name, outcome->measured, expected);
  return 0;
}

// Row two: the cylinder cutter intersects the prism in a lens whose volume has
// no closed form, so the row checks that the value is positive, smaller than the
// prism it came from, and identical across the five samples.
int run_cylinder_row() {
  const char* name = "nurbs prism x cylinder";
  std::optional<Brep> prism = make_prism(name);
  if (!prism) return 2;
  const Result<Brep> cylinder =
      make_cylinder(Point3d{-0.4, -0.4, 0.8}, Vec3d{0.0, 0.0, 1.0}, 0.7, 1.6, 1e-9);
  if (!cylinder) {
    std::fprintf(stderr, "%s: cylinder failed: %s\n", name, cylinder.error().message);
    return 2;
  }
  const std::optional<Outcome> outcome =
      measure(name, prism.value(), cylinder.value(), SolidBooleanOp::intersection);
  if (!outcome) return 2;
  const double prism_volume = kSectionArea * 3.0;
  if (!(outcome->measured > 0.0) || !(outcome->measured < prism_volume)) {
    std::fprintf(stderr, "%s: volume %.12f is not a cut of the prism %.12f\n", name,
                 outcome->measured, prism_volume);
    return 2;
  }
  if (!outcome->is_deterministic()) {
    std::fprintf(stderr, "%s: volume is not deterministic\n", name);
    return 2;
  }
  report(name, *outcome);
  std::printf("%-26s volume %.12f (prism %.12f)\n", name, outcome->measured, prism_volume);
  return 0;
}

// Row three: the cone cutter follows the same shape as the cylinder row: the
// lens has no closed form, so the row checks that the value is positive, smaller
// than both operands, and identical across the five samples. The cone lane is a
// 1e-5-only window (see the driver comment in boolean_solid_curved.hpp).
int run_cone_row() {
  const char* name = "nurbs prism x cone";
  std::optional<Brep> prism = make_prism(name);
  if (!prism) return 2;
  const Result<Brep> cone =
      make_cone(Point3d{-0.4, -0.4, 0.6}, Vec3d{0.0, 0.0, 1.0}, kConeRadius, kConeHeight, 1e-9);
  if (!cone) {
    std::fprintf(stderr, "%s: cone failed: %s\n", name, cone.error().message);
    return 2;
  }
  const std::optional<Outcome> outcome =
      measure(name, prism.value(), cone.value(), SolidBooleanOp::intersection);
  if (!outcome) return 2;
  const double prism_volume = kSectionArea * 3.0;
  const double cone_volume = kPi * kConeRadius * kConeRadius * kConeHeight / 3.0;
  if (!(outcome->measured > 0.0) || !(outcome->measured < prism_volume) ||
      !(outcome->measured < cone_volume)) {
    std::fprintf(stderr, "%s: volume %.12f is not a cut of the prism %.12f / cone %.12f\n", name,
                 outcome->measured, prism_volume, cone_volume);
    return 2;
  }
  if (!outcome->is_deterministic()) {
    std::fprintf(stderr, "%s: volume is not deterministic\n", name);
    return 2;
  }
  report(name, *outcome);
  std::printf("%-26s volume %.12f (prism %.12f, cone %.12f)\n", name, outcome->measured,
              prism_volume, cone_volume);
  return 0;
}

}  // namespace

int main() {
  if (const int status = run_box_row(); status != 0) return status;
  if (const int status = run_cylinder_row(); status != 0) return status;
  if (const int status = run_cone_row(); status != 0) return status;
  return 0;
}
