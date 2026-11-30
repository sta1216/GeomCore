// M4d-4 benchmark: curved-section extrusion end to end.
//
// Measures assembly and measurement of a prism whose section is a spline
// teardrop (two quarter arcs and two cubic Bezier segments), checks the volume
// against the closed-form value, and fails with exit code 2 when the geometry is
// wrong.
//
// Tessellation is not measured: the tessellator still rejects NURBS edges that
// are not degree-1 polylines and trimmed uv boundaries that are not rectilinear,
// which is exactly what a NURBS-section solid has. That limitation is recorded in
// docs/adr/0048-nurbs-section-boundaries.md.
//
// Build:  cmake -S . -B build-bench -DGEOM_BUILD_BENCH=ON -DGEOM_BUILD_TESTS=OFF \
//              -DGEOM_WERROR=ON && cmake --build build-bench --config Release --target geom_bench_m4d4
// Run:    build-bench/Release/geom_bench_m4d4.exe   (or build-bench/geom_bench_m4d4)

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

#include <geom/brep/curved_section.hpp>
#include <geom/brep/detail/curved_volume.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/validate.hpp>
#include <geom/cgeom/curved_profile2.hpp>
#include <geom/primitives/point.hpp>
#include <geom/primitives/vec.hpp>
#include <geom/surfaces/plane.hpp>

namespace {

using namespace geom;

constexpr int kSamples = 5;
constexpr double kTolerance = 1e-7;
constexpr double kVolumeTolerance = 1e-6;
constexpr double kVolumeGap = 1e-6;

constexpr double kHalfPi = 1.5707963267948966192313216916398;

// Closed-form area of the teardrop: a half disk of radius one below the x axis
// plus the region above the axis between the two cubic Beziers. Green's theorem
// on those cubics integrates to exactly 2.662 for the control points below, so
// the expected volume needs no sampling at all.
constexpr double kBezierArea = 2.662;
constexpr double kSectionArea = kHalfPi + kBezierArea;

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

int run_workload(const char* name, double height) {
  const CurvedProfile2d profile = teardrop_profile();
  const Result<void> valid = validate_curved_profile(profile);
  if (!valid) {
    std::fprintf(stderr, "%s: section is invalid: %s\n", name, valid.error().message);
    return 2;
  }
  const double area = curved_profile_area(profile);
  if (std::fabs(area - kSectionArea) > 1e-12 * kSectionArea) {
    std::fprintf(stderr, "%s: section area %.15f, expected %.15f\n", name, area, kSectionArea);
    return 2;
  }

  const double expected = kSectionArea * height;
  std::array<double, kSamples> assemble{};
  std::array<double, kSamples> volume_samples{};
  double measured = 0.0;
  std::size_t faces = 0;
  std::size_t edges = 0;
  for (int sample = 0; sample < kSamples; ++sample) {
    const auto start = Clock::now();
    const Result<Brep> solid =
        extrude_curved_profile(Plane3{Vec3d{0.0, 0.0, 1.0}, 0.0}, profile, height, kTolerance);
    assemble[sample] = seconds_since(start);
    if (!solid) {
      std::fprintf(stderr, "%s: extrusion failed: %s\n", name, solid.error().message);
      return 2;
    }
    const ValidationReport report = validate_topology(solid.value());
    if (!report.ok()) {
      std::fprintf(stderr, "%s: topology is invalid\n", name);
      return 2;
    }
    faces = solid.value().face_count();
    edges = solid.value().edge_count();
    const SolidId id = solid.value().solid_ids().front();
    const auto volume_start = Clock::now();
    const Result<double> volume =
        detail::curved_solid_volume(solid.value(), id, kVolumeTolerance);
    volume_samples[sample] = seconds_since(volume_start);
    if (!volume) {
      std::fprintf(stderr, "%s: volume failed: %s\n", name, volume.error().message);
      return 2;
    }
    measured = volume.value();
    if (std::fabs(measured - expected) > kVolumeGap * expected) {
      std::fprintf(stderr, "%s: volume %.12f, expected %.12f\n", name, measured, expected);
      return 2;
    }
  }
  const Stats a = summarize(assemble);
  const Stats v = summarize(volume_samples);
  std::printf("%-22s assemble %.3f/%.3f/%.3f ms  volume %.3f/%.3f/%.3f ms  (%zu faces, %zu edges)\n",
              name, a.min * 1e3, a.median * 1e3, a.max * 1e3, v.min * 1e3, v.median * 1e3,
              v.max * 1e3, faces, edges);
  std::printf("%-22s volume %.12f (expected %.12f)\n", name, measured, expected);
  return 0;
}

}  // namespace

int main() {
  if (const int status = run_workload("spline teardrop prism h=3", 3.0); status != 0) {
    return status;
  }
  return 0;
}
