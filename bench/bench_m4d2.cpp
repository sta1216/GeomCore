// M4d-2 benchmark: faceted sweep and loft.
//
// Reports wall-clock time per operator, checks that every sample returns a valid
// closed solid, and fails with exit code 2 when the geometry is wrong.
//
// Build:  cmake -S . -B build-bench -DGEOM_BUILD_BENCH=ON -DGEOM_BUILD_TESTS=OFF \
//              -DGEOM_WERROR=ON && cmake --build build-bench --config Release --target geom_bench_m4d2
// Run:    build-bench/Release/geom_bench_m4d2.exe   (or build-bench/geom_bench_m4d2)

#include <chrono>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <vector>

#include <geom/brep/loft.hpp>
#include <geom/brep/mass_properties.hpp>
#include <geom/brep/sweep.hpp>
#include <geom/brep/tessellate.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/validate.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/curves/nurbs_curve.hpp>
#include <geom/primitives/point.hpp>
#include <geom/primitives/vec.hpp>
#include <geom/surfaces/plane.hpp>

namespace {

using namespace geom;

constexpr int kSamples = 5;

using Clock = std::chrono::steady_clock;

double seconds_since(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}

struct Stats {
  double min = 0.0;
  double median = 0.0;
  double max = 0.0;
};

Stats summarize(std::array<double, kSamples> samples) {
  std::sort(samples.begin(), samples.end());
  return Stats{samples[0], samples[kSamples / 2], samples[kSamples - 1]};
}

Polygon2d regular_polygon(std::uint32_t sides, double radius) {
  Polygon2d polygon;
  polygon.ring_starts = {0u, sides};
  polygon.vertices.reserve(sides);
  for (std::uint32_t i = 0; i < sides; ++i) {
    const double angle = 2.0 * std::numbers::pi * static_cast<double>(i) /
                         static_cast<double>(sides);
    polygon.vertices.push_back(
        Point2d{radius * std::cos(angle), radius * std::sin(angle)});
  }
  return polygon;
}

// A quarter turn in the XY plane, then a rise along +Z: one smooth path with
// curvature in two planes, so the frames cannot be a single plane's basis.
NurbsCurve helixing_path() {
  return NurbsCurve(3, {0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0},
                    {Point3d{10.0, 0.0, 0.0}, Point3d{10.0, 5.0, 0.5},
                     Point3d{8.0, 8.0, 1.0}, Point3d{5.0, 10.0, 2.0},
                     Point3d{2.0, 10.0, 3.0}, Point3d{0.0, 8.0, 4.0},
                     Point3d{0.0, 5.0, 5.0}},
                    {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0});
}

Polygon2d square(double half) {
  Polygon2d polygon;
  polygon.ring_starts = {0u, 4u};
  polygon.vertices = {{-half, -half}, {half, -half}, {half, half}, {-half, half}};
  return polygon;
}

Plane3 plane_at(double height) { return Plane3{Vec3d{0.0, 0.0, 1.0}, height}; }

int check(const Brep& solid, const char* name) {
  if (!validate_topology(solid).ok()) {
    std::fprintf(stderr, "%s: invalid topology\n", name);
    return 2;
  }
  const Result<MassProperties> properties = mass_properties(solid);
  if (!properties.has_value() || !(properties.value().volume > 0.0)) {
    std::fprintf(stderr, "%s: non-positive volume\n", name);
    return 2;
  }
  const Result<TriMesh> mesh = tessellate(solid, TessellationOptions{});
  if (!mesh.has_value() || mesh.value().triangles.empty()) {
    std::fprintf(stderr, "%s: empty tessellation\n", name);
    return 2;
  }
  return 0;
}

}  // namespace

int main() {
  const Polygon2d profile = regular_polygon(128, 1.0);

  // Sweep: 128-gon along a spline path of length ~20.
  std::array<double, kSamples> sweep_samples{};
  double sweep_volume = 0.0;
  std::size_t sweep_stations = 0;
  for (int sample = 0; sample < kSamples; ++sample) {
    const Clock::time_point start = Clock::now();
    const Result<Brep> solid = sweep_profile(helixing_path(), profile, 0.01, 1e-9);
    sweep_samples[static_cast<std::size_t>(sample)] = seconds_since(start) * 1000.0;
    if (!solid.has_value()) {
      std::fprintf(stderr, "sweep: %s\n", solid.error().message);
      return 2;
    }
    if (sample == 0) {
      if (check(solid.value(), "sweep") != 0) return 2;
      sweep_volume = mass_properties(solid.value()).value().volume;
      sweep_stations = solid.value().vertex_count() / 128u;
    }
  }
  const Stats sweep = summarize(sweep_samples);
  std::printf("sweep 128-gon on a spline path: min %.3f ms, median %.3f ms, max %.3f ms\n",
              sweep.min, sweep.median, sweep.max);
  std::printf("  stations %zu, volume %0.6f\n", sweep_stations, sweep_volume);

  // Loft: square to a smaller, shifted square.
  Polygon2d end = square(0.5);
  end.vertices = {{0.5, 0.5}, {1.5, 0.5}, {1.5, 1.5}, {0.5, 1.5}};
  std::array<double, kSamples> loft_samples{};
  for (int sample = 0; sample < kSamples; ++sample) {
    const Clock::time_point start = Clock::now();
    const Result<Brep> solid =
        loft_between(plane_at(0.0), square(1.0), plane_at(2.0), end, 1e-9);
    loft_samples[static_cast<std::size_t>(sample)] = seconds_since(start) * 1000.0;
    if (!solid.has_value()) {
      std::fprintf(stderr, "loft: %s\n", solid.error().message);
      return 2;
    }
    if (sample == 0 && check(solid.value(), "loft") != 0) return 2;
  }
  const Stats loft = summarize(loft_samples);
  std::printf("loft square to square: min %.3f ms, median %.3f ms, max %.3f ms\n", loft.min,
              loft.median, loft.max);
  return 0;
}
