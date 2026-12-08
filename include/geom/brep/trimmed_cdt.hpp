#pragma once

// Triangulation of a trimmed face domain through a uv-limited constrained
// Delaunay mesh.
//
// `triangulate_trimmed_domain` meshes the domain by ear clipping a simple
// polygon, which is exact but can only follow the boundary: every interior edge
// is a chord of the ring, so a domain with a long trim curve produces slivers
// along it and long interior triangles across the rest. This header meshes the
// same domain through `cdt2` instead: the ring points are the fixed vertex set,
// the ring segments are constraint edges, and interior Steiner points are added
// in bounded rounds until the interior edge length is under `max_edge_uv`.
//
// Two invariants keep the result usable by the trimmed face mesher:
//
//   * The output `points` holds every ring vertex first, in boundary order, one
//     entry per ring sample. The tessellation maps its uv samples to 3D through
//     that prefix by index, so a welded ring vertex must not be dropped here.
//   * A constraint edge is never split by a Steiner point. The ring samples are
//     the samples the neighbouring faces see; splitting one would break the
//     shared-pcurve contract of M4d-5e. Every candidate Steiner point is
//     therefore kept at least a quarter of its target length away from every
//     ring segment.
//
// The caller keeps the ear-clip triangulator as the fallback: any error from
// this path (a constraint the recovery cannot place, an exponent span, a point
// budget) is a reason to mesh the domain the simple way, not a reason to fail.

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <unordered_map>
#include <utility>

#include <geom/primitives/point.hpp>
#include <vector>

#include <geom/brep/trimmed_domain.hpp>
#include <geom/cgeom/cdt2.hpp>
#include <geom/numeric/predicates2.hpp>

namespace geom {
inline namespace v1 {
namespace detail {

// The mesher is a refinement driver, not an integrator: the point budget is
// what keeps a coarse request from allocating unboundedly.
inline constexpr std::size_t kTrimmedCdtMaxPoints = 200000u;
inline constexpr std::size_t kTrimmedCdtMaxTriangles = 2000000u;
// Refinement is batched: each round triangulates once with every point queued
// by the round before, which is why a handful of rounds reaches a near-uniform
// interior.
inline constexpr int kTrimmedCdtRounds = 6;

// Circumcentre and circumradius of a triangle. Returns false when the triangle
// is degenerate or the circumcircle is not representable as a finite double
// pair, which is exactly when the refinement test cannot say anything.
inline bool trimmed_cdt_circumcircle(const Point2d& a, const Point2d& b, const Point2d& c,
                                     Point2d& centre, double& radius) noexcept {
  const double d = 2.0 * (a[0] * (b[1] - c[1]) + b[0] * (c[1] - a[1]) + c[0] * (a[1] - b[1]));
  if (!(std::fabs(d) > 1e-300)) return false;
  const double aa = a[0] * a[0] + a[1] * a[1];
  const double bb = b[0] * b[0] + b[1] * b[1];
  const double cc = c[0] * c[0] + c[1] * c[1];
  const double ux = (aa * (b[1] - c[1]) + bb * (c[1] - a[1]) + cc * (a[1] - b[1])) / d;
  const double uy = (aa * (c[0] - b[0]) + bb * (a[0] - c[0]) + cc * (b[0] - a[0])) / d;
  const double dx = a[0] - ux;
  const double dy = a[1] - uy;
  const double r2 = dx * dx + dy * dy;
  if (!std::isfinite(ux) || !std::isfinite(uy) || !std::isfinite(r2) || !(r2 > 0.0)) {
    return false;
  }
  centre = Point2d{ux, uy};
  radius = std::sqrt(r2);
  return true;
}

// True when `point` lies on the 3D segment `from`->`to`, strictly between the
// ends. A sample of a straight trim run satisfies this exactly up to rounding;
// a sample that is straight in the face's uv plane but curved in space does not,
// and such a sample must stay a mesh vertex: the neighbouring face of the same
// 3D curve may see it as curved too, and a chord that one side collapses while
// the other keeps is a T-junction along a shared edge.
inline bool trimmed_cdt_on_segment3(const Point3d& from, const Point3d& point,
                                    const Point3d& to) noexcept {
  const double ax = to[0] - from[0];
  const double ay = to[1] - from[1];
  const double az = to[2] - from[2];
  const double length_square = ax * ax + ay * ay + az * az;
  if (!(length_square > 0.0)) return false;
  const double px = point[0] - from[0];
  const double py = point[1] - from[1];
  const double pz = point[2] - from[2];
  const double along = (px * ax + py * ay + pz * az) / length_square;
  if (!(along > 0.0 && along < 1.0)) return false;
  const double dx = px - along * ax;
  const double dy = py - along * ay;
  const double dz = pz - along * az;
  const double tolerance = 1e-12 * std::sqrt(length_square);
  return dx * dx + dy * dy + dz * dz <= tolerance * tolerance;
}

// True when `point` lies strictly between `from` and `to` along their common
// line. Used together with an exact zero orientation to recognise a sample that
// a straight trim run does not need as a mesh vertex.
inline bool trimmed_cdt_between(const Point2d& from, const Point2d& point,
                                const Point2d& to) noexcept {
  const double ax = point[0] - from[0];
  const double ay = point[1] - from[1];
  const double bx = to[0] - point[0];
  const double by = to[1] - point[1];
  return ax * bx + ay * by > 0.0;
}

// Distance from `p` to the segment `a`-`b`. The ring guards use it to keep
// Steiner points off the constraint edges.
inline double trimmed_cdt_segment_distance(const Point2d& a, const Point2d& b,
                                           const Point2d& p) noexcept {
  const double dx = b[0] - a[0];
  const double dy = b[1] - a[1];
  const double length2 = dx * dx + dy * dy;
  if (!(length2 > 0.0)) {
    const double ex = p[0] - a[0];
    const double ey = p[1] - a[1];
    return std::sqrt(ex * ex + ey * ey);
  }
  double t = ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / length2;
  t = t < 0.0 ? 0.0 : (t > 1.0 ? 1.0 : t);
  const double ex = p[0] - (a[0] + t * dx);
  const double ey = p[1] - (a[1] + t * dy);
  return std::sqrt(ex * ex + ey * ey);
}

// Distance from `p` to the nearest ring segment.
inline double trimmed_cdt_ring_distance(const std::vector<std::vector<Point2d>>& rings,
                                        const Point2d& p) noexcept {
  double best = std::numeric_limits<double>::infinity();
  for (const std::vector<Point2d>& ring : rings) {
    const std::size_t count = ring.size();
    for (std::size_t i = 0; i < count; ++i) {
      const double distance = trimmed_cdt_segment_distance(ring[i], ring[(i + 1u) % count], p);
      if (distance < best) best = distance;
    }
  }
  return best;
}

// Symbolic perturbation that puts the mesh input in general position.
//
// `cdt2` (through `delaunay2`) requires general position: it asserts when an
// inserted point lies exactly on an existing circumcircle, and a symmetric trim
// ring produces exactly that, because two nested rectangles or the four corners
// of a rectangle are concyclic. Point `index` therefore moves by
// `(index, index * index) * kTrimmedCdtPerturbation`, a shift far below any uv
// tolerance, which turns a tie into a decision and makes the result independent
// of the build's assertion settings. The geometry is always read back from the
// unperturbed pool, so the perturbation only chooses between two equally valid
// diagonals; it never moves a vertex of the output.
inline constexpr double kTrimmedCdtPerturbation = 1e-13;

inline Point2d trimmed_cdt_perturb(const Point2d& point, std::size_t index) noexcept {
  const double step = static_cast<double>(index);
  return Point2d{point[0] + step * kTrimmedCdtPerturbation,
                 point[1] + step * step * kTrimmedCdtPerturbation};
}

// True when `p` is inside the domain: inside the outer ring and outside every
// hole. `trimmed_point_in_ring` counts a point on the ring as inside, which is
// what the domain filter wants: a centroid that lands exactly on a ring edge is
// a boundary triangle, not an outside one.
inline bool trimmed_cdt_in_domain(const std::vector<std::vector<Point2d>>& rings,
                                  std::size_t outer_index, const Point2d& p) {
  if (!trimmed_point_in_ring(rings[outer_index], p)) return false;
  for (std::size_t i = 0; i < rings.size(); ++i) {
    if (i == outer_index) continue;
    if (trimmed_point_in_ring(rings[i], p)) return false;
  }
  return true;
}

// A hash grid over the Steiner points added so far. Two candidate points closer
// than one cell cannot both be queued: the rounds are what makes the mesh
// uniform, and a duplicate would only inflate the point set.
class TrimmedCdtGrid {
 public:
  explicit TrimmedCdtGrid(double cell) : cell_(cell > 0.0 ? cell : 1.0) {}

  bool add(const Point2d& p) {
    const std::int64_t ix = static_cast<std::int64_t>(std::floor(p[0] / cell_));
    const std::int64_t iy = static_cast<std::int64_t>(std::floor(p[1] / cell_));
    for (std::int64_t dx = -1; dx <= 1; ++dx) {
      for (std::int64_t dy = -1; dy <= 1; ++dy) {
        const auto it = cells_.find(trimmed_cdt_key(ix + dx, iy + dy));
        if (it == cells_.end()) continue;
        for (const std::uint32_t index : it->second) {
          if (trimmed_points_close(points_[index], p)) return false;
        }
      }
    }
    const std::uint64_t key = trimmed_cdt_key(ix, iy);
    const std::uint32_t index = static_cast<std::uint32_t>(points_.size());
    points_.push_back(p);
    cells_[key].push_back(index);
    return true;
  }

 private:
  static std::uint64_t trimmed_cdt_key(std::int64_t x, std::int64_t y) noexcept {
    return (static_cast<std::uint64_t>(x) * 0x9E3779B97F4A7C15ull) ^
           (static_cast<std::uint64_t>(y) * 0xC2B2AE3D27D4EB4Full);
  }

  double cell_ = 1.0;
  std::vector<Point2d> points_;
  std::unordered_map<std::uint64_t, std::vector<std::uint32_t>> cells_;
};

// Triangulates the trimmed domain with constraint edges on every ring segment
// and interior Steiner points down to `max_edge_uv`.
//
// `max_edge_uv` is a length in the face's uv plane; a non-positive value meshes
// the ring without interior refinement, which is what a caller that only needs a
// valid topology asks for.
//
// `ring_points` is the 3D position of every ring sample, in the same order as
// `result.points` (the caller's pool prefix). It decides which samples a
// straight run may drop: dropping is only allowed when the sample is collinear
// with its neighbours in SPACE, because uv collinearity is a property of one
// face's chart and two faces of the same 3D edge can disagree about it. An empty
// span falls back to the uv test.
inline Result<TrimmedUvTriangulation> triangulate_trimmed_domain_cdt(
    std::span<const TrimmedBoundary> boundaries, double max_edge_uv,
    std::span<const Point3d> ring_points = {}) {
  std::size_t outer_index = boundaries.size();
  std::size_t outer_count = 0;
  for (std::size_t i = 0; i < boundaries.size(); ++i) {
    if (boundaries[i].outer) {
      outer_index = i;
      ++outer_count;
    }
  }
  if (outer_count != 1) {
    return Error{Errc::invalid_topology, "trimmed_cdt: exactly one outer ring is required", 0u,
                 static_cast<std::uint32_t>(outer_count)};
  }

  std::vector<std::vector<Point2d>> rings;
  rings.reserve(boundaries.size());
  for (const TrimmedBoundary& boundary : boundaries) {
    if (boundary.points.size() < 3u) {
      return Error{Errc::degenerate, "trimmed_cdt: a ring needs at least three points", 0u, 0u};
    }
    for (const Point2d& point : boundary.points) {
      if (!trimmed_point_finite(point)) {
        return Error{Errc::non_finite, "trimmed_cdt: ring point is not finite", 0u, 0u};
      }
    }
    rings.push_back(boundary.points);
  }

  // Every ring vertex goes into the pool in boundary order. The tessellation
  // maps its samples to 3D through this prefix, so it is never deduplicated:
  // `cdt2` collapses duplicate coordinates onto their first occurrence and the
  // triangles still index a valid pool entry.
  TrimmedUvTriangulation result;
  for (const std::vector<Point2d>& ring : rings) {
    result.points.insert(result.points.end(), ring.begin(), ring.end());
  }
  if (result.points.size() > kTrimmedCdtMaxPoints) {
    return Error{Errc::numeric_failure, "trimmed_cdt: ring samples exceed the point limit", 0u,
                 static_cast<std::uint32_t>(kTrimmedCdtMaxPoints)};
  }

  // The triangulator is seeded from the convex hull of its input, and a hull
  // that carries a collinear triple has no fan seed. The ring is full of such
  // triples: a straight trim run is sampled along the line, so its samples are
  // collinear on the hull. The mesh input therefore drops exactly the samples
  // that lie strictly between their neighbours on a straight run; the samples
  // stay in `result.points` (the tessellation fans each chord back out through
  // the ring writer), and the chord covers the same area as the run.
  std::vector<Point2d> mesh_points;
  std::vector<std::uint32_t> mesh_index;  // mesh point index -> pool index
  std::vector<std::vector<std::uint32_t>> mesh_ring;  // per ring, mesh-point indices
  mesh_ring.reserve(rings.size());
  const bool has_ring_points = ring_points.size() == result.points.size();
  std::size_t pool_base = 0;
  for (const std::vector<Point2d>& ring : rings) {
    const std::size_t count = ring.size();
    // A sample is droppable when it lies strictly between its two neighbours
    // both in uv and, when the caller supplied positions, in space. The second
    // test is what keeps a run that only looks straight in this chart: the
    // neighbouring face of the same edge would keep those samples, and a chord
    // that one side collapses while the other keeps is a T-junction.
    const auto droppable = [&](std::size_t prev, std::size_t point, std::size_t next) {
      const Point2d& from = ring[prev];
      const Point2d& at = ring[point];
      const Point2d& to = ring[next];
      if (sign_orient2d(from[0], from[1], at[0], at[1], to[0], to[1]) != 0 ||
          !trimmed_cdt_between(from, at, to)) {
        return false;
      }
      if (!has_ring_points) return true;
      return trimmed_cdt_on_segment3(ring_points[pool_base + prev], ring_points[pool_base + point],
                                     ring_points[pool_base + next]);
    };
    std::size_t start = count;
    for (std::size_t i = 0; i < count; ++i) {
      if (!droppable((i + count - 1u) % count, i, (i + 1u) % count)) {
        start = i;
        break;
      }
    }
    if (start == count) {
      return Error{Errc::degenerate, "trimmed_cdt: a ring is a straight line", 0u, 0u};
    }
    std::vector<std::uint32_t> kept;
    kept.push_back(static_cast<std::uint32_t>(start));
    std::size_t previous = start;
    std::size_t cursor = (start + 1u) % count;
    while (cursor != start) {
      const std::size_t next = (cursor + 1u) % count;
      if (droppable(previous, cursor, next)) {
        cursor = next;
        continue;
      }
      kept.push_back(static_cast<std::uint32_t>(cursor));
      previous = cursor;
      cursor = next;
    }
    if (kept.size() < 3u) {
      return Error{Errc::degenerate, "trimmed_cdt: a ring is a straight line", 0u, 0u};
    }
    std::vector<std::uint32_t> mesh_ids;
    mesh_ids.reserve(kept.size());
    for (const std::uint32_t local : kept) {
      const std::uint32_t pool_index = static_cast<std::uint32_t>(pool_base + local);
      mesh_ids.push_back(static_cast<std::uint32_t>(mesh_points.size()));
      mesh_points.push_back(result.points[pool_index]);
      mesh_index.push_back(pool_index);
    }
    mesh_ring.push_back(std::move(mesh_ids));
    pool_base += count;
  }
  if (mesh_points.size() < 3u) {
    return Error{Errc::degenerate, "trimmed_cdt: the rings carry fewer than three points", 0u, 0u};
  }

  std::vector<CdtConstraint> constraints;
  for (const std::vector<std::uint32_t>& ring : mesh_ring) {
    const std::size_t count = ring.size();
    for (std::size_t i = 0; i < count; ++i) {
      constraints.push_back(CdtConstraint{ring[i], ring[(i + 1u) % count]});
    }
  }
  if (constraints.size() < 3u) {
    return Error{Errc::degenerate, "trimmed_cdt: the rings carry fewer than three segments", 0u,
                 0u};
  }

  const double target = std::isfinite(max_edge_uv) && max_edge_uv > 0.0 ? max_edge_uv : 0.0;

  std::vector<Point2d> cdt_points;
  std::vector<std::array<std::uint32_t, 3>> triangles;
  for (int round = 0; round <= kTrimmedCdtRounds; ++round) {
    // The mesh input is perturbed, the geometry is not: see
    // `trimmed_cdt_perturb`. The copy is rebuilt every round because the round
    // below appends Steiner points to `mesh_points`.
    cdt_points.clear();
    cdt_points.reserve(mesh_points.size());
    for (std::size_t i = 0; i < mesh_points.size(); ++i) {
      cdt_points.push_back(trimmed_cdt_perturb(mesh_points[i], i));
    }
    const Result<CdtResult> mesh = cdt2(cdt_points, constraints);
    if (!mesh.has_value()) {
      return Error{Errc::numeric_failure, "trimmed_cdt: constrained triangulation failed", 0u, 0u};
    }

    // The constrained mesh covers the convex hull, so the domain filter is what
    // turns it into a triangulation of the trimmed region. A centroid test is not
    // enough: where the trim curve dips inward between two samples, the triangle
    // filling that pocket has a centroid inside the band and is kept, so its
    // boundary chord ends up used by two triangles. Mark the OUTSIDE instead -
    // every triangle reachable from a convex-hull edge without crossing a ring
    // edge - and drop it; the hull edges are exactly the mesh edges used once.
    triangles.clear();
    triangles.reserve(mesh.value().triangles.size());
    const std::vector<std::array<std::uint32_t, 3>>& mesh_triangles = mesh.value().triangles;
    const auto edge_key = [](std::uint32_t from, std::uint32_t to) {
      const std::uint32_t low = from < to ? from : to;
      const std::uint32_t high = from < to ? to : from;
      return (static_cast<std::uint64_t>(low) << 32) | static_cast<std::uint64_t>(high);
    };
    std::unordered_set<std::uint64_t> ring_edges;
    ring_edges.reserve(constraints.size() * 2u);
    for (const CdtConstraint& constraint : constraints) {
      ring_edges.insert(edge_key(constraint.a, constraint.b));
    }
    std::unordered_map<std::uint64_t, std::vector<std::uint32_t>> edge_uses;
    edge_uses.reserve(mesh_triangles.size() * 2u);
    for (std::size_t t = 0; t < mesh_triangles.size(); ++t) {
      for (std::size_t k = 0; k < 3u; ++k) {
        edge_uses[edge_key(mesh_triangles[t][k], mesh_triangles[t][(k + 1u) % 3u])].push_back(
            static_cast<std::uint32_t>(t));
      }
    }
    std::vector<bool> outside(mesh_triangles.size(), false);
    std::vector<std::uint32_t> stack;
    for (std::size_t t = 0; t < mesh_triangles.size(); ++t) {
      for (std::size_t k = 0; k < 3u; ++k) {
        const std::uint64_t edge = edge_key(mesh_triangles[t][k], mesh_triangles[t][(k + 1u) % 3u]);
        if (edge_uses[edge].size() != 1u) continue;
        outside[t] = true;
        stack.push_back(static_cast<std::uint32_t>(t));
        break;
      }
    }
    const auto across = [&](std::uint32_t t, const auto& visit) {
      for (std::size_t k = 0; k < 3u; ++k) {
        const std::uint64_t edge = edge_key(mesh_triangles[t][k], mesh_triangles[t][(k + 1u) % 3u]);
        if (ring_edges.count(edge) != 0u) continue;
        const auto found = edge_uses.find(edge);
        if (found == edge_uses.end()) continue;
        for (const std::uint32_t other : found->second) {
          if (other != t) visit(other);
        }
      }
    };
    while (!stack.empty()) {
      const std::uint32_t t = stack.back();
      stack.pop_back();
      across(t, [&](std::uint32_t other) {
        if (outside[other]) return;
        outside[other] = true;
        stack.push_back(other);
      });
    }
    // A hole's interior is bounded by ring edges, so the hull flood cannot reach
    // it: drop every remaining component whose first triangle tests outside.
    std::vector<bool> seen(mesh_triangles.size(), false);
    for (std::size_t seed = 0; seed < mesh_triangles.size(); ++seed) {
      if (outside[seed] || seen[seed]) continue;
      std::vector<std::uint32_t> component{static_cast<std::uint32_t>(seed)};
      seen[seed] = true;
      for (std::size_t head = 0; head < component.size(); ++head) {
        across(component[head], [&](std::uint32_t other) {
          if (seen[other] || outside[other]) return;
          seen[other] = true;
          component.push_back(other);
        });
      }
      const std::array<std::uint32_t, 3>& tri = mesh_triangles[component.front()];
      const Point2d& a = mesh_points[tri[0]];
      const Point2d& b = mesh_points[tri[1]];
      const Point2d& c = mesh_points[tri[2]];
      const Point2d centroid{(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0};
      if (trimmed_cdt_in_domain(rings, outer_index, centroid)) continue;
      for (const std::uint32_t t : component) outside[t] = true;
    }
    for (std::size_t t = 0; t < mesh_triangles.size(); ++t) {
      if (outside[t]) continue;
      const Point2d& a = mesh_points[mesh_triangles[t][0]];
      const Point2d& b = mesh_points[mesh_triangles[t][1]];
      const Point2d& c = mesh_points[mesh_triangles[t][2]];
      if (sign_orient2d(a[0], a[1], b[0], b[1], c[0], c[1]) <= 0) continue;
      triangles.push_back(
          {mesh_index[mesh_triangles[t][0]], mesh_index[mesh_triangles[t][1]],
           mesh_index[mesh_triangles[t][2]]});
    }
    if (triangles.empty()) {
      // A mesh with no hull edge is not a mesh this filter can reason about:
      // fall back to the centroid test rather than refusing the domain.
      for (const std::array<std::uint32_t, 3>& triangle : mesh_triangles) {
        const Point2d& a = mesh_points[triangle[0]];
        const Point2d& b = mesh_points[triangle[1]];
        const Point2d& c = mesh_points[triangle[2]];
        if (sign_orient2d(a[0], a[1], b[0], b[1], c[0], c[1]) <= 0) continue;
        const Point2d centroid{(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0};
        if (!trimmed_cdt_in_domain(rings, outer_index, centroid)) continue;
        triangles.push_back(
            {mesh_index[triangle[0]], mesh_index[triangle[1]], mesh_index[triangle[2]]});
      }
    }
    if (triangles.empty()) {
      return Error{Errc::numeric_failure, "trimmed_cdt: the domain covered no triangle", 0u, 0u};
    }
    if (triangles.size() > kTrimmedCdtMaxTriangles) {
      return Error{Errc::numeric_failure, "trimmed_cdt: the mesh exceeds the triangle limit", 0u,
                   static_cast<std::uint32_t>(kTrimmedCdtMaxTriangles)};
    }
    if (!(target > 0.0) || round == kTrimmedCdtRounds) break;

    // Queue one Steiner point per triangle whose circumcircle is larger than
    // the target and whose circumcentre is a safe interior point: inside the
    // domain and far enough from every ring segment that it cannot land on one.
    TrimmedCdtGrid grid(target / 8.0);
    std::vector<Point2d> queued;
    for (const std::array<std::uint32_t, 3>& triangle : triangles) {
      Point2d centre{};
      double radius = 0.0;
      if (!trimmed_cdt_circumcircle(result.points[triangle[0]], result.points[triangle[1]],
                                    result.points[triangle[2]], centre, radius)) {
        continue;
      }
      if (!(radius > 0.5 * target)) continue;
      if (!trimmed_cdt_in_domain(rings, outer_index, centre)) continue;
      if (!(trimmed_cdt_ring_distance(rings, centre) >= 0.25 * target)) continue;
      if (!grid.add(centre)) continue;
      queued.push_back(centre);
    }
    if (queued.empty()) break;
    if (mesh_points.size() + queued.size() > kTrimmedCdtMaxPoints) {
      return Error{Errc::numeric_failure, "trimmed_cdt: refinement exceeds the point limit", 0u,
                   static_cast<std::uint32_t>(kTrimmedCdtMaxPoints)};
    }
    for (const Point2d& point : queued) {
      mesh_index.push_back(static_cast<std::uint32_t>(result.points.size()));
      result.points.push_back(point);
      mesh_points.push_back(point);
    }
  }

  result.triangles = std::move(triangles);
  return result;
}

}  // namespace detail
}  // namespace v1
}  // namespace geom
