#pragma once

// Triangulation of a trimmed face domain through a uv-limited constrained
// Delaunay mesh.
//
// `triangulate_trimmed_domain` meshes the domain by ear clipping a simple
// polygon, which is exact but can only follow the boundary: every interior edge
// is a chord of the ring, so a domain with a long trim curve produces slivers
// along it and long interior triangles across the rest. This header meshes the
// same domain through `cdt2` instead. The ring points are the fixed vertex set,
// the ring segments are constraint edges, and interior Steiner points are added
// in bounded rounds as midpoints of interior edges that are still longer than
// `max_edge_uv`.
//
// Two invariants keep the result usable by the trimmed face mesher:
//
//   * The output `points` holds every ring vertex first, in boundary order, one
//     entry per ring sample. The tessellation maps its uv samples to 3D through
//     that prefix by index, so a welded ring vertex must not be dropped here.
//   * A constraint edge is never split by a Steiner point. The ring samples are
//     the samples the neighbouring faces see; splitting one would break the
//     shared-pcurve contract of M4d-5e. Every Steiner point is therefore a
//     midpoint of an interior edge, never of a ring chord.
//
// The caller keeps the ear-clip triangulator as the fallback: any error from
// this path (a constraint the recovery cannot place, an exponent span, a point
// budget) is a reason to mesh the domain the simple way, not a reason to fail.

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <unordered_set>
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
// Above this many ring samples the mesher is not worth its superlinear cost:
// the caller's ear clipper tiles a 3508 point ring in 3.8 s and a planar face
// needs no interior points to follow its surface.
inline constexpr std::size_t kTrimmedCdtSizeGate = 4096u;
// Refinement is batched: each round triangulates once with every point queued
// by the round before, which is why a handful of rounds reaches a near-uniform
// interior.
// A triangle whose height is below this fraction of its own longest edge has no
// area worth keeping: a trim ring can carry a sample row that is collinear to
// within rounding, which otherwise leaves a fan of slivers along that row, uses
// each of its chords twice and makes the mesh stop being a partition of the ring.
inline constexpr double kTrimmedCdtSliver = 1e-12;

inline constexpr int kTrimmedCdtRounds = 6;

// A chart that collapses to a point reaches its target through many small
// bisections instead of one. The rows next to the collapsed sample are short in
// one direction and long in the other, so a single halving buys a quarter of the
// sag, and the queue of over-large edges is still full when an ordinary chart
// has converged: measured on the cone chart at deflection 1e-3, six rounds leave
// 779 edges over the target and the surviving chords sag 1.8e-3, which the final
// check refuses. Such a chart keeps bisecting past the ordinary cap while the
// queue is still shrinking, and the first round that does not shrink it ends the
// extension: past that point the remaining edges are the ones the collapse
// itself keeps short, splitting them only adds triangles, and `cdt2` eventually
// fails (measured at nineteen rounds).
inline constexpr int kTrimmedCdtCollapsedRounds = 24;
// Two ring samples closer than this are one point in space: the tessellator emits
// the collapsed row once per seam copy (`kTrimmedSampleEps` in tessellate.hpp).
inline constexpr double kTrimmedCdtCollapsedSample = 1e-12;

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
//
// The magnitude is a compromise between those two jobs. It has to survive
// double rounding (a shift of 1e-16 relative to a coordinate near 1 is absorbed,
// which is why the quadratic term is worth having: at index 30000 it still moves
// a point by 9e-08), and it has to stay below every usable uv edge length,
// because the domain filter below reads pristine coordinates: at 1e-13 the
// quadratic term reached 4e-05 at index 20000, the size of a 1e-4 chart's edges,
// the orientation test then dropped about 13000 of 29507 raw triangles, and the
// union 1e-4 mesh came out with 145 single-use edges (M4d-7c T2b). At 1e-16 the
// same page is closed and every coarser page is bit for bit unchanged.
inline constexpr double kTrimmedCdtPerturbation = 1e-16;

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
  const std::size_t ring_pool_count = result.points.size();
  if (result.points.size() > kTrimmedCdtMaxPoints) {
    return Error{Errc::numeric_failure, "trimmed_cdt: ring samples exceed the point limit", 0u,
                 static_cast<std::uint32_t>(kTrimmedCdtMaxPoints)};
  }
  // The CDT's cost is superlinear in the ring size (measured 2026-12-08: a 3508
  // point ring had not returned after 240 s, while the ear clipper tiles the same
  // ring in 3.8 s), and a planar cap does not need interior points to follow its
  // surface. Above the gate the caller's ear-clip fallback is the scalable path,
  // so refusing here is a routing decision, not a failure.
  if (result.points.size() > kTrimmedCdtSizeGate) {
    return Error{Errc::numeric_failure, "trimmed_cdt: the ring exceeds the mesher size gate", 0u,
                 static_cast<std::uint32_t>(kTrimmedCdtSizeGate)};
  }

  // The triangulator is seeded from the convex hull of its input, and a hull
  // that carries a collinear triple has no fan seed. The ring is full of such
  // triples: a straight trim run is sampled along the line, so its samples are
  // collinear on the hull. The mesh input therefore drops exactly the samples
  // that lie strictly between their neighbours on a straight run; the samples
  // stay in `result.points` (the tessellation fans each chord back out through
  // the ring writer), and the chord covers the same area as the run.
  std::vector<Point2d> mesh_points;
  // The unperturbed geometry of every mesh point, in the same order: `cdt2` sees
  // `mesh_points` so that a cocircular tie is decided, but every geometric test
  // (orientation, domain, circumcircle) must read the real coordinates, or a row
  // of trim samples that is collinear to within rounding comes back as a fan of
  // zero-area triangles.
  std::vector<Point2d> pristine_points;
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
      pristine_points.push_back(result.points[pool_index]);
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

  // A ring chord is a constraint edge and must never be bisected: the ring
  // samples are the samples the neighbouring faces see (M4d-5e), so the
  // refinement only splits edges the triangulation added.
  const auto edge_key = [](std::uint32_t a, std::uint32_t b) {
    const std::uint32_t low = a < b ? a : b;
    const std::uint32_t high = a < b ? b : a;
    return (static_cast<std::uint64_t>(low) << 32) | static_cast<std::uint64_t>(high);
  };
  std::unordered_set<std::uint64_t> constrained;

  std::vector<Point2d> cdt_points;
  std::vector<std::array<std::uint32_t, 3>> triangles;
  // The kept triangles in `cdt2`'s own point indexing, so the refinement can
  // read their edges and the constraint set without mapping back through the
  // ring's pool positions.
  std::vector<std::array<std::uint32_t, 3>> mesh_triangles;

  for (const CdtConstraint& constraint : constraints) {
    constrained.insert(edge_key(constraint.a, constraint.b));
  }
  // A chart collapses to a point when two of its ring samples share a position.
  // The 3D samples are only available when the caller passed them; a chart
  // meshed from its uv ring alone keeps the ordinary round cap. The scan is
  // quadratic but `kTrimmedCdtSizeGate` bounds it at 1024 samples, and a
  // collapsed chart hits its first pair after a few dozen comparisons.
  bool collapsed = false;
  for (std::size_t i = 0; i < ring_points.size() && !collapsed; ++i) {
    for (std::size_t j = i + 1; j < ring_points.size(); ++j) {
      const Point3d& p = ring_points[i];
      const Point3d& q = ring_points[j];
      const double dx = p[0] - q[0];
      const double dy = p[1] - q[1];
      const double dz = p[2] - q[2];
      if (dx * dx + dy * dy + dz * dz <=
          kTrimmedCdtCollapsedSample * kTrimmedCdtCollapsedSample) {
        collapsed = true;
        break;
      }
    }
  }
  const int round_cap = collapsed ? kTrimmedCdtCollapsedRounds : kTrimmedCdtRounds;
  std::size_t last_queued = 0;
  for (int round = 0; round <= round_cap; ++round) {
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
    // turns it into a triangulation of the trimmed region. Constraint edges are
    // mesh edges, so no triangle can straddle a ring segment; the centroid test is
    // therefore exact, and it reads the unperturbed points because the perturbed
    // ones only exist to decide ties inside `cdt2`.
    triangles.clear();
    mesh_triangles.clear();
    triangles.reserve(mesh.value().triangles.size());
    for (const std::array<std::uint32_t, 3>& triangle : mesh.value().triangles) {
      const Point2d& a = pristine_points[triangle[0]];
      const Point2d& b = pristine_points[triangle[1]];
      const Point2d& c = pristine_points[triangle[2]];
      const int orient = sign_orient2d(a[0], a[1], b[0], b[1], c[0], c[1]);
      const bool all_ring = mesh_index[triangle[0]] < ring_pool_count &&
                            mesh_index[triangle[1]] < ring_pool_count &&
                            mesh_index[triangle[2]] < ring_pool_count;
      if (orient <= 0 && all_ring) continue;
      // A ring row can be collinear only to within rounding, so its fan triangles
      // pass the orientation test with areas around 1e-20 while each chord of the
      // row is used twice. Such a ring-only triangle carries no area and the
      // boundary fan re-expands that chord through the ring samples, so it is
      // dropped. Interior triangles are kept: dropping one would leave a hole.
      const double twice = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
      const double squared_ab = (b[0] - a[0]) * (b[0] - a[0]) + (b[1] - a[1]) * (b[1] - a[1]);
      const double squared_bc = (c[0] - b[0]) * (c[0] - b[0]) + (c[1] - b[1]) * (c[1] - b[1]);
      const double squared_ca = (a[0] - c[0]) * (a[0] - c[0]) + (a[1] - c[1]) * (a[1] - c[1]);
      const double longest_squared = std::max(squared_ab, std::max(squared_bc, squared_ca));
      if (all_ring && twice <= kTrimmedCdtSliver * longest_squared) {
        continue;
      }
      const Point2d centroid{(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0};
      if (!trimmed_cdt_in_domain(rings, outer_index, centroid)) continue;
      const std::uint32_t first = mesh_index[triangle[0]];
      const std::uint32_t second = mesh_index[triangle[1]];
      const std::uint32_t third = mesh_index[triangle[2]];
      // A perturbation that decides a cocircular tie can also flip a triangle
      // whose unperturbed area is below the perturbation scale. That triangle is
      // still needed to keep the mesh a partition: dropping it leaves a hole.
      // Flip its winding back instead; a ring-only row keeps its old removal
      // because the boundary fan re-expands that chord through the ring samples.
      triangles.push_back(orient < 0 ? std::array<std::uint32_t, 3>{first, third, second}
                                     : std::array<std::uint32_t, 3>{first, second, third});
      mesh_triangles.push_back(triangle);
    }
    if (triangles.empty()) {
      return Error{Errc::numeric_failure, "trimmed_cdt: the domain covered no triangle", 0u, 0u};
    }
    if (triangles.size() > kTrimmedCdtMaxTriangles) {
      return Error{Errc::numeric_failure, "trimmed_cdt: the mesh exceeds the triangle limit", 0u,
                   static_cast<std::uint32_t>(kTrimmedCdtMaxTriangles)};
    }
    if (!(target > 0.0) || round == round_cap) break;

    // Bisect the longest interior edge of every triangle that is still larger
    // than the target. A ring chord is never bisected. The circumcentre is the
    // wrong operator here: a thin triangle's circumcentre lies far outside it, so
    // splitting there makes two thin triangles and each round doubles the count
    // (measured: 81 * n triangles for every ring density, median triangle five
    // thousandths wide and 0.063 long).
    std::unordered_set<std::uint64_t> split;
    std::vector<Point2d> queued;
    for (const std::array<std::uint32_t, 3>& triangle : mesh_triangles) {
      std::uint32_t longest_a = 0u;
      std::uint32_t longest_b = 0u;
      double longest_length = 0.0;
      bool found = false;
      for (int k = 0; k < 3; ++k) {
        const std::uint32_t a = triangle[k];
        const std::uint32_t b = triangle[(k + 1) % 3];
        if (constrained.count(edge_key(a, b)) != 0u) continue;
        const Point2d& p = pristine_points[a];
        const Point2d& q = pristine_points[b];
        const double length = std::hypot(q[0] - p[0], q[1] - p[1]);
        if (!found || length > longest_length) {
          found = true;
          longest_length = length;
          longest_a = a;
          longest_b = b;
        }
      }
      if (!found || !(longest_length > target)) continue;
      if (!split.insert(edge_key(longest_a, longest_b)).second) continue;
      const Point2d& p = pristine_points[longest_a];
      const Point2d& q = pristine_points[longest_b];
      const Point2d midpoint{0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])};
      if (!trimmed_cdt_in_domain(rings, outer_index, midpoint)) continue;
      queued.push_back(midpoint);
    }
    if (queued.empty()) break;
    if (collapsed && round >= kTrimmedCdtRounds &&
        !(last_queued > 0u && queued.size() < last_queued)) {
      break;
    }
    last_queued = queued.size();
    if (mesh_points.size() + queued.size() > kTrimmedCdtMaxPoints) {
      return Error{Errc::numeric_failure, "trimmed_cdt: refinement exceeds the point limit", 0u,
                   static_cast<std::uint32_t>(kTrimmedCdtMaxPoints)};
    }
    for (const Point2d& point : queued) {
      mesh_index.push_back(static_cast<std::uint32_t>(result.points.size()));
      result.points.push_back(point);
      mesh_points.push_back(point);
      pristine_points.push_back(point);
    }
  }

  result.triangles = std::move(triangles);
  return result;
}

}  // namespace detail
}  // namespace v1
}  // namespace geom
