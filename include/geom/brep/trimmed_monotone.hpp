#pragma once

// Quality triangulation of trimmed uv domains.
//
// The ear clipper in cgeom/triangulate2.hpp is a correctness tool: it keeps the
// lowest-index valid ear and leaves the fan-shaped slivers that force the
// tessellate path into its refinement budget. M4d-6 gives the trimmed-domain
// kernel a triangulation that does not produce those slivers: the polygon is cut
// into convex pieces through visible diagonals from its reflex vertices, each
// piece is fanned from a well-chosen corner, and the result is improved by
// constrained Lawson flips. Every triangle still indexes the caller's vertex pool
// (no interior points), every emission is counter-clockwise, and a ring that
// cannot be decomposed returns std::nullopt so the caller can fall back to the ear
// clip.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <utility>
#include <vector>

#include <geom/cgeom/polygon2.hpp>
#include <geom/numeric/predicates2.hpp>
#include <geom/cgeom/triangulate2.hpp>

namespace geom {
inline namespace v1 {
namespace detail {

// One boundary vertex with its index in the caller's pool. The shape mirrors
// TriVertex from cgeom/triangulate2.hpp and carries the source ring for callers
// that need to attribute a piece back to its ring.
struct TrimmedMonotoneVertex {
  Point2d p;
  std::uint32_t original = 0u;
  std::size_t ring = 0u;
};

using TrimmedMonotoneRing = std::vector<TrimmedMonotoneVertex>;

// Interior angle of `ring[i]` for a counter-clockwise ring: positive when the
// vertex is convex, negative when it is reflex. Exact, because the sign comes
// from the shared orientation predicate.
inline bool trimmed_monotone_reflex(const TriRing& ring, std::size_t i) noexcept {
  const std::size_t n = ring.size();
  const Point2d& a = ring[(i + n - 1u) % n].p;
  const Point2d& b = ring[i].p;
  const Point2d& c = ring[(i + 1u) % n].p;
  return sign_orient2d(a[0], a[1], b[0], b[1], c[0], c[1]) < 0;
}

// Smallest angle of the counter-clockwise triangle abc, in radians. Used only to
// decide flips, so the trigonometric form is enough.
inline double trimmed_monotone_min_angle(const Point2d& a, const Point2d& b,
                                         const Point2d& c) noexcept {
  const auto sq = [](const Point2d& p, const Point2d& q) {
    const double du = p[0] - q[0];
    const double dv = p[1] - q[1];
    return du * du + dv * dv;
  };
  const double ab = sq(a, b);
  const double bc = sq(b, c);
  const double ca = sq(c, a);
  const auto angle = [](double l1, double l2, double opposite) {
    if (!(l1 > 0.0) || !(l2 > 0.0)) return 0.0;
    double cosine = (l1 + l2 - opposite) / (2.0 * std::sqrt(l1) * std::sqrt(l2));
    cosine = std::clamp(cosine, -1.0, 1.0);
    return std::acos(cosine);
  };
  const double at_a = angle(ab, ca, bc);
  const double at_b = angle(ab, bc, ca);
  const double at_c = angle(bc, ca, ab);
  return std::min({at_a, at_b, at_c});
}

// A diagonal from reflex vertex `r` to vertex `v` is usable when both interior
// cones contain the diagonal, no non-incident ring edge crosses it, and no other
// ring vertex lies on it. All decisions use exact predicates except the
// on-segment bounding box, which only accepts already-collinear points.
inline bool trimmed_monotone_diagonal_ok(const TriRing& ring, std::size_t r,
                                         std::size_t v) noexcept {
  if (r == v) return false;
  const std::size_t n = ring.size();
  if (v == (r + 1u) % n || r == (v + 1u) % n) return false;
  const Point2d& pr = ring[r].p;
  const Point2d& pv = ring[v].p;
  if (same_xy(pr, pv)) return false;
  if (!interior_cone_contains(ring, r, pv)) return false;
  if (!interior_cone_contains(ring, v, pr)) return false;
  if (diagonal_crosses_ring(ring, r, v)) return false;
  for (std::size_t k = 0; k < n; ++k) {
    if (k == r || k == v) continue;
    if (same_xy(ring[k].p, pr) || same_xy(ring[k].p, pv)) return false;
    if (on_open_segment(pr, pv, ring[k].p)) return false;
  }
  return true;
}

// Splits `ring` at the diagonal (r, v) into two closed rings that share the two
// diagonal endpoints. Both pieces keep their source order, so a piece is a valid
// simple polygon boundary.
inline void trimmed_monotone_split(const TriRing& ring, std::size_t r, std::size_t v,
                                   TriRing& first, TriRing& second) {
  const std::size_t n = ring.size();
  first.clear();
  second.clear();
  first.reserve(n);
  second.reserve(n);
  for (std::size_t k = r;; k = (k + 1u) % n) {
    first.push_back(ring[k]);
    if (k == v) break;
  }
  for (std::size_t k = v;; k = (k + 1u) % n) {
    second.push_back(ring[k]);
    if (k == r) break;
  }
}

// Fills `out` with a fan over a convex ring. The fan starts at the corner
// opposite the ring's longest edge so the triangles stay as compact as the fan
// form allows.
inline void trimmed_monotone_fan(const TriRing& ring,
                                 std::vector<std::array<std::uint32_t, 3>>& out) {
  const std::size_t n = ring.size();
  if (n < 3u) return;
  std::size_t start = 0u;
  double longest = -1.0;
  for (std::size_t i = 0; i < n; ++i) {
    const Point2d& a = ring[i].p;
    const Point2d& b = ring[(i + 1u) % n].p;
    const double du = a[0] - b[0];
    const double dv = a[1] - b[1];
    const double length = du * du + dv * dv;
    if (length > longest) {
      longest = length;
      start = (i + 2u) % n;
    }
  }
  for (std::size_t k = 1; k + 1u < n; ++k) {
    const TriVertex& a = ring[start];
    const TriVertex& b = ring[(start + k) % n];
    const TriVertex& c = ring[(start + k + 1u) % n];
    if (sign_orient2d(a.p[0], a.p[1], b.p[0], b.p[1], c.p[0], c.p[1]) <= 0) continue;
    out.push_back({a.original, b.original, c.original});
  }
}

// Decomposes `ring` into convex pieces through visible diagonals from its reflex
// vertices and fans each piece. Returns false when no diagonal can be found, which
// lets the caller fall back to the ear clipper.
inline bool trimmed_monotone_decompose(const TriRing& ring,
                                       std::vector<std::array<std::uint32_t, 3>>& out) {
  std::vector<TriRing> stack;
  stack.push_back(ring);
  const std::size_t max_pieces = 4u * ring.size() + 8u;
  std::size_t pieces = 0u;
  while (!stack.empty()) {
    TriRing current = std::move(stack.back());
    stack.pop_back();
    if (++pieces > max_pieces) return false;
    const std::size_t n = current.size();
    if (n < 3u) return false;
    if (n == 3u) {
      const TriVertex& a = current[0];
      const TriVertex& b = current[1];
      const TriVertex& c = current[2];
      if (sign_orient2d(a.p[0], a.p[1], b.p[0], b.p[1], c.p[0], c.p[1]) > 0) {
        out.push_back({a.original, b.original, c.original});
        continue;
      }
      return false;
    }

    std::size_t reflex = n;
    for (std::size_t i = 0; i < n; ++i) {
      if (trimmed_monotone_reflex(current, i)) {
        reflex = i;
        break;
      }
    }
    if (reflex == n) {
      trimmed_monotone_fan(current, out);
      continue;
    }

    // Candidate order: nearest first, ties by walk index, so the output does not
    // depend on container iteration order.
    const Point2d origin = current[reflex].p;
    std::vector<std::pair<double, std::size_t>> candidates;
    candidates.reserve(n);
    for (std::size_t k = 0; k < n; ++k) {
      if (!trimmed_monotone_diagonal_ok(current, reflex, k)) continue;
      const Point2d& p = current[k].p;
      const double du = p[0] - origin[0];
      const double dv = p[1] - origin[1];
      candidates.emplace_back(du * du + dv * dv, k);
    }
    if (candidates.empty()) return false;
    std::sort(candidates.begin(), candidates.end());

    const std::size_t v = candidates.front().second;
    TriRing first;
    TriRing second;
    trimmed_monotone_split(current, reflex, v, first, second);
    if (first.size() < 3u || second.size() < 3u) return false;
    stack.push_back(std::move(first));
    stack.push_back(std::move(second));
  }
  return true;
}

struct TrimmedMonotoneEdge {
  std::uint32_t a = 0u;
  std::uint32_t b = 0u;
  std::uint32_t left = 0u;
  std::uint32_t right = 0u;
  bool paired = false;
};

// One pass of constrained Lawson flips over the interior diagonals. A flip is
// taken when both replacement triangles are counter-clockwise, the new diagonal
// does not cross a boundary edge and is not already present, and the smallest
// angle strictly improves. Deterministic: the diagonal list is ordered by index.
inline bool trimmed_monotone_flip_pass(const std::vector<Point2d>& pool,
                                       std::vector<std::array<std::uint32_t, 3>>& triangles,
                                       std::size_t& flip_budget) {
  if (triangles.size() < 2u) return false;
  std::map<std::pair<std::uint32_t, std::uint32_t>, TrimmedMonotoneEdge> edges;
  const auto key_of = [](std::uint32_t a, std::uint32_t b) {
    return a < b ? std::make_pair(a, b) : std::make_pair(b, a);
  };
  for (std::uint32_t t = 0; t < triangles.size(); ++t) {
    for (std::size_t k = 0; k < 3u; ++k) {
      const std::uint32_t a = triangles[t][k];
      const std::uint32_t b = triangles[t][(k + 1u) % 3u];
      const auto key = key_of(a, b);
      const auto found = edges.find(key);
      if (found == edges.end()) {
        TrimmedMonotoneEdge edge;
        edge.a = key.first;
        edge.b = key.second;
        edge.left = t;
        edge.right = t;
        edges.emplace(key, edge);
      } else if (!found->second.paired) {
        found->second.paired = true;
        found->second.right = t;
      } else {
        found->second.paired = false;  // non-manifold: leave it alone
      }
    }
  }

  bool flipped = false;
  for (auto& entry : edges) {
    if (flip_budget == 0u) break;
    TrimmedMonotoneEdge& edge = entry.second;
    if (!edge.paired || edge.left == edge.right) continue;
    const std::array<std::uint32_t, 3>& first = triangles[edge.left];
    const std::array<std::uint32_t, 3>& second = triangles[edge.right];
    const auto corner = [&](const std::array<std::uint32_t, 3>& triangle) {
      for (const std::uint32_t id : triangle) {
        if (id != edge.a && id != edge.b) return id;
      }
      return std::numeric_limits<std::uint32_t>::max();
    };
    const std::uint32_t c = corner(first);
    const std::uint32_t d = corner(second);
    if (c == std::numeric_limits<std::uint32_t>::max() ||
        d == std::numeric_limits<std::uint32_t>::max()) continue;

    const Point2d& pa = pool[edge.a];
    const Point2d& pb = pool[edge.b];
    const Point2d& pc = pool[c];
    const Point2d& pd = pool[d];
    if (same_xy(pc, pd)) continue;
    if (sign_orient2d(pa[0], pa[1], pb[0], pb[1], pc[0], pc[1]) == 0) continue;
    if (sign_orient2d(pa[0], pa[1], pb[0], pb[1], pd[0], pd[1]) == 0) continue;
    if (sign_orient2d(pc[0], pc[1], pa[0], pa[1], pd[0], pd[1]) <= 0) continue;
    if (sign_orient2d(pd[0], pd[1], pb[0], pb[1], pc[0], pc[1]) <= 0) continue;
    if (edges.find(key_of(c, d)) != edges.end()) continue;  // would duplicate an edge
    // The new diagonal must stay inside the quad: c and d on opposite sides of
    // the old diagonal is already guaranteed by the two orientation tests above.
    const double before = std::min(trimmed_monotone_min_angle(pa, pb, pc),
                                   trimmed_monotone_min_angle(pb, pa, pd));
    const double after = std::min(trimmed_monotone_min_angle(pc, pa, pd),
                                  trimmed_monotone_min_angle(pd, pb, pc));
    if (!(after > before + 1e-12)) continue;
    triangles[edge.left] = {c, edge.a, d};
    triangles[edge.right] = {d, edge.b, c};
    --flip_budget;
    flipped = true;
  }
  return flipped;
}

// Triangulates `poly` without the lowest-index ear heuristic: reflex-vertex
// diagonals cut the polygon into convex pieces, each piece is fanned from a
// corner, and constrained Lawson flips repair the remaining slivers. Output
// triangles are counter-clockwise and index `poly.vertices`; rings after the first
// (holes) are not decomposed here, so a polygon with holes returns std::nullopt and
// the caller keeps the ear clipper. The area invariant of
// triangulate_polygon2 is re-checked before the result is returned.
inline std::optional<Triangulation2> triangulate_polygon2_monotone(const Polygon2d& poly) {
  if (validate_polygon2(poly) != Errc::none) return std::nullopt;
  if (poly.ring_count() == 0u) return std::nullopt;
  if (poly.ring_count() > 1u) return std::nullopt;
  if (poly.vertices.size() > static_cast<std::size_t>(std::numeric_limits<std::uint32_t>::max())) {
    return std::nullopt;
  }

  TriRing ring = dedup_ring(poly.ring(0), poly.ring_starts[0]);
  if (ring.size() < 3u) return std::nullopt;
  if (!remove_collinear_vertices(ring)) return std::nullopt;
  if (ring.size() < 3u) return std::nullopt;
  if (work_orientation(ring) == 0) return std::nullopt;
  normalize_orientation(ring, 1);

  std::vector<std::array<std::uint32_t, 3>> triangles;
  if (!trimmed_monotone_decompose(ring, triangles)) return std::nullopt;
  if (triangles.size() + 2u != ring.size()) return std::nullopt;

  std::size_t flip_budget = 4u * triangles.size() + 4u;
  for (int pass = 0; pass < 8 && flip_budget > 0u; ++pass) {
    if (!trimmed_monotone_flip_pass(poly.vertices, triangles, flip_budget)) break;
  }

  long double covered_area = 0.0L;
  for (const std::array<std::uint32_t, 3>& t : triangles) {
    const Point2d& a = poly.vertices[t[0]];
    const Point2d& b = poly.vertices[t[1]];
    const Point2d& c = poly.vertices[t[2]];
    if (sign_orient2d(a[0], a[1], b[0], b[1], c[0], c[1]) <= 0) return std::nullopt;
    covered_area += triangle_area2(a, b, c);
  }
  const long double target = static_cast<long double>(polygon_area2(poly));
  if (!(target > 0.0L)) return std::nullopt;
  const long double diff = covered_area > target ? covered_area - target : target - covered_area;
  if (diff > static_cast<long double>(kTriangulateAreaRelTol) * target) return std::nullopt;

  Triangulation2 result;
  result.triangles = std::move(triangles);
  result.ok = !result.triangles.empty();
  if (!result.ok) return std::nullopt;
  return result;
}

}  // namespace detail
}  // namespace v1
}  // namespace geom
