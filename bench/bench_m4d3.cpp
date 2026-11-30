// M4d-3 benchmark: NURBS-bounded solids end to end.
//
// Measures assembly, tessellation and measurement of solids bounded by NURBS
// patches, checks every result against a closed-form volume, and fails with exit
// code 2 when the geometry is wrong.
//
// Build:  cmake -S . -B build-bench -DGEOM_BUILD_BENCH=ON -DGEOM_BUILD_TESTS=OFF \
//              -DGEOM_WERROR=ON && cmake --build build-bench --config Release --target geom_bench_m4d3
// Run:    build-bench/Release/geom_bench_m4d3.exe   (or build-bench/geom_bench_m4d3)

#include <chrono>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <vector>

#include <geom/brep/assemble_curved.hpp>
#include <geom/brep/detail/curved_volume.hpp>
#include <geom/brep/mass_properties.hpp>
#include <geom/brep/tessellate.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/validate.hpp>
#include <geom/cgeom/polygon2.hpp>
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
  double min;
  double median;
  double max;
};

Stats summarize(std::array<double, kSamples> samples) {
  std::sort(samples.begin(), samples.end());
  return Stats{samples[0], samples[kSamples / 2], samples[kSamples - 1]};
}

// A regular hexagonal prism: straight section edges, so the expected volume is
// exact and the only approximation left is the NURBS quadrature.
Polygon2d regular_hexagon(double side) {
  Polygon2d polygon;
  polygon.vertices.reserve(6);
  for (int i = 0; i < 6; ++i) {
    const double angle = 2.0 * std::numbers::pi * static_cast<double>(i) / 6.0;
    polygon.vertices.push_back(Point2d{side * std::cos(angle), side * std::sin(angle)});
  }
  polygon.ring_starts = {0u, 6u};
  return polygon;
}

// The same patch grid the fixtures use: one bilinear NURBS patch per side.
NurbsSurface bilinear_patch(const Point3d& p00, const Point3d& p10, const Point3d& p11,
                            const Point3d& p01) {
  return NurbsSurface(1, 1, {0.0, 0.0, 1.0, 1.0}, {0.0, 0.0, 1.0, 1.0},
                      {p00, p01, p10, p11}, {1.0, 1.0, 1.0, 1.0});
}

CurvedAssembledFace bilinear_face(const Point3d& p00, const Point3d& p10, const Point3d& p11,
                                  const Point3d& p01) {
  CurvedAssembledFace face;
  face.surface = bilinear_patch(p00, p10, p11, p01);
  face.loops.push_back({p00, p10, p11, p01});
  face.loops_uv.push_back({{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}});
  face.arc_spans.push_back({std::nullopt, std::nullopt, std::nullopt, std::nullopt});
  face.reversed = false;
  return face;
}

// The hexagonal prism as NURBS faces: two planar caps plus one patch per side.
std::vector<CurvedAssembledFace> hexagon_prism_faces(double side, double height) {
  const Polygon2d polygon = regular_hexagon(side);
  std::vector<CurvedAssembledFace> faces;
  const Plane3 bottom{Vec3d{0.0, 0.0, -1.0}, 0.0};
  const Plane3 top{Vec3d{0.0, 0.0, 1.0}, height};
  for (int cap = 0; cap < 2; ++cap) {
    const Plane3& plane = cap == 0 ? bottom : top;
    const double z = cap == 0 ? 0.0 : height;
    CurvedAssembledFace face;
    face.surface = plane;
    std::vector<Point3d> points;
    std::vector<Point2d> uv;
    // The bottom cap stores its outward plane (normal -z) and walks the ring
    // backwards, so its coedges run opposite to the walls' bottom edges.
    for (std::size_t k = 0; k < polygon.vertices.size(); ++k) {
      const std::size_t i = cap == 0 ? polygon.vertices.size() - 1 - k : k;
      const Point2d& vertex = polygon.vertices[i];
      points.push_back(Point3d{vertex[0], vertex[1], z});
      uv.push_back(vertex);
    }
    face.loops.push_back(std::move(points));
    face.loops_uv.push_back(std::move(uv));
    face.arc_spans.push_back(std::vector<std::optional<CurvedArcSpan>>(6u));
    face.reversed = false;
    faces.push_back(std::move(face));
  }
  for (std::size_t i = 0; i < polygon.vertices.size(); ++i) {
    const Point2d& a = polygon.vertices[i];
    const Point2d& b = polygon.vertices[(i + 1) % polygon.vertices.size()];
    faces.push_back(bilinear_face(Point3d{a[0], a[1], 0.0}, Point3d{b[0], b[1], 0.0},
                                  Point3d{b[0], b[1], height}, Point3d{a[0], a[1], height}));
  }
  return faces;
}

int run_workload(const char* name, double side, double height, double tolerance) {
  const double expected = 1.5 * std::sqrt(3.0) * side * side * height;
  std::array<double, kSamples> assemble{};
  std::array<double, kSamples> tessellate_samples{};
  std::array<double, kSamples> volume_samples{};
  double measured = 0.0;
  std::size_t triangles = 0;
  for (int sample = 0; sample < kSamples; ++sample) {
    const auto start = Clock::now();
    const Result<Brep> solid = assemble_curved_solid(hexagon_prism_faces(side, height), 1e-9);
    assemble[sample] = seconds_since(start);
    if (!solid) {
      std::fprintf(stderr, "%s: assembly failed: %s\n", name, solid.error().message);
      return 2;
    }
    const ValidationReport report = validate_topology(solid.value());
    if (!report.ok()) {
      std::fprintf(stderr, "%s: topology is invalid\n", name);
      return 2;
    }
    const SolidId id = solid.value().solid_ids().front();
    const auto volume_start = Clock::now();
    const Result<double> volume = detail::curved_solid_volume(solid.value(), id, tolerance);
    volume_samples[sample] = seconds_since(volume_start);
    if (!volume) {
      std::fprintf(stderr, "%s: volume failed: %s\n", name, volume.error().message);
      return 2;
    }
    measured = volume.value();
    if (std::fabs(measured - expected) > 1e-9 * expected) {
      std::fprintf(stderr, "%s: volume %.12f, expected %.12f\n", name, measured, expected);
      return 2;
    }
    const auto tess_start = Clock::now();
    const Result<TriMesh> mesh = tessellate(solid.value(), TessellationOptions{});
    tessellate_samples[sample] = seconds_since(tess_start);
    if (!mesh || mesh.value().triangles.empty()) {
      std::fprintf(stderr, "%s: tessellation failed\n", name);
      return 2;
    }
    triangles = mesh.value().triangles.size();
  }
  const Stats a = summarize(assemble);
  const Stats t = summarize(tessellate_samples);
  const Stats v = summarize(volume_samples);
  std::printf(
      "%-22s assemble %.3f/%.3f/%.3f ms  tessellate %.3f/%.3f/%.3f ms  "
      "volume %.3f/%.3f/%.3f ms  (%zu triangles)\n",
      name, a.min * 1e3, a.median * 1e3, a.max * 1e3, t.min * 1e3, t.median * 1e3, t.max * 1e3,
      v.min * 1e3, v.median * 1e3, v.max * 1e3, triangles);
  std::printf("%-22s volume %.12f (expected %.12f)\n", name, measured, expected);
  return 0;
}

}  // namespace

int main() {
  if (const int status = run_workload("hexagon prism side=2 h=3", 2.0, 3.0, 1e-9); status != 0) {
    return status;
  }
  return 0;
}
