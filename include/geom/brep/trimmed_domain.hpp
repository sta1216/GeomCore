#pragma once

#include <geom/brep/face_uv.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/brep/trimmed_monotone.hpp>
#include <geom/cgeom/triangulate2.hpp>
#include <geom/core/result.hpp>
#include <geom/numeric/predicates2.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <span>
#include <utility>
#include <variant>
#include <vector>

namespace geom {
inline namespace v1 {

// A trimmed face boundary ring in the face's uv parameterization.
//
// The ring is implicitly closed: `points` does not repeat the first point.
// `arcs` is parallel to `points`; arcs[i] describes the segment from points[i]
// to points[(i + 1) % points.size()] and is disengaged when the segment is a
// straight edge (or a numerical correction of a resampled arc endpoint).
struct TrimmedBoundary {
  std::vector<Point2d> points;
  std::vector<std::optional<FaceUvArcRef>> arcs;
  bool outer = false;
};

// A triangulation of the trimmed uv domain. `points` holds every ring vertex,
// outer ring first, and `triangles` indexes into it.
struct TrimmedUvTriangulation {
  std::vector<Point2d> points;
  std::vector<std::array<std::uint32_t, 3>> triangles;
};

namespace detail {

inline constexpr double kTrimmedPi = 3.141592653589793238462643383279502884;
inline constexpr double kTrimmedTwoPi = 2.0 * kTrimmedPi;
inline constexpr std::size_t kTrimmedMaxSamples = 1000000u;
inline constexpr double kTrimmedTolerance = 1e-12;
// Angular contiguity between two arc spans is a difference of circle
// parameters (radians), so it is an absolute angle tolerance and must not be
// scaled by the circle radius.
inline constexpr double kTrimmedArcMergeTolerance = 1e-9;

// Above this many vertices the monotone decomposer is not worth its cost: it
// shaves one ear per split, so a non-convex ring costs about n^3 (measured
// 2026-12-08: 1 ms at 640 vertices, 39 s at 800, no return at 3508). Above the
// gate the ear clipper is the scalable path (3508 vertices in 3.8 s).
inline constexpr std::size_t kTrimmedMonotoneMaxVertices = 512u;

inline bool trimmed_point_finite(const Point2d& p) noexcept {
  return std::isfinite(p[0]) && std::isfinite(p[1]);
}

inline bool trimmed_points_close(const Point2d& a, const Point2d& b) noexcept {
  return std::abs(a[0] - b[0]) <= kTrimmedTolerance &&
         std::abs(a[1] - b[1]) <= kTrimmedTolerance;
}

// Slid by a multiple of 2*pi so the result is within pi of `reference`. The
// sampled arc points come back in (-pi, pi] from the cylinder/cone/torus
// projections, so each sample is unwrapped against the previous ring point.
inline double trimmed_unwrap_u(double value, double reference) noexcept {
  return value + kTrimmedTwoPi * std::round((reference - value) / kTrimmedTwoPi);
}

// Circle identity tolerance: scaled by the radius so it is safe for the unit
// and metre-sized circles the curved primitives produce, and for scaled copies
// of the same surface. Absolute comparison would be too tight for radii far
// from 1 and too loose for tiny radii.
inline bool trimmed_same_circle(const CircleCurve3& a, const CircleCurve3& b) noexcept {
  const double eps = 1e-12 * std::max({1.0, a.radius, b.radius});
  return std::abs(a.radius - b.radius) <= eps &&
         std::abs(a.center[0] - b.center[0]) <= eps &&
         std::abs(a.center[1] - b.center[1]) <= eps &&
         std::abs(a.center[2] - b.center[2]) <= eps &&
         std::abs(a.x_axis[0] - b.x_axis[0]) <= eps &&
         std::abs(a.x_axis[1] - b.x_axis[1]) <= eps &&
         std::abs(a.x_axis[2] - b.x_axis[2]) <= eps &&
         std::abs(a.y_axis[0] - b.y_axis[0]) <= eps &&
         std::abs(a.y_axis[1] - b.y_axis[1]) <= eps &&
         std::abs(a.y_axis[2] - b.y_axis[2]) <= eps;
}

// A maximal run of segments that share one analytic circle, are contiguous in
// its angle parameter, and traverse that circle in the same direction. Merging
// the upstream (usually very fine) chain keeps the resampled count tied to the
// requested deflection instead of the tessellation that produced the face; the
// direction check keeps a retracing arc (a cusp or a fold) in its own run.
struct TrimmedRingRun {
  std::size_t first_segment = 0;
  std::size_t last_segment = 0;
  bool arc = false;
  CircleCurve3 circle{};
  double t0 = 0.0;
  double t1 = 0.0;
};

inline std::vector<TrimmedRingRun> trimmed_ring_runs(
    const std::vector<std::optional<FaceUvArcRef>>& arcs) {
  const std::size_t n = arcs.size();
  std::vector<TrimmedRingRun> runs;
  runs.reserve(n);
  std::size_t i = 0;
  while (i < n) {
    TrimmedRingRun run;
    run.first_segment = i;
    if (!arcs[i]) {
      run.last_segment = i;
      runs.push_back(run);
      ++i;
      continue;
    }
    run.arc = true;
    run.circle = arcs[i]->circle;
    run.t0 = arcs[i]->t0;
    double t_end = arcs[i]->t1;
    double direction = t_end - run.t0;
    std::size_t last = i;
    while (last + 1 < n && arcs[last + 1] &&
           trimmed_same_circle(run.circle, arcs[last + 1]->circle)) {
      const double next_t0 = trimmed_unwrap_u(arcs[last + 1]->t0, t_end);
      if (std::abs(next_t0 - t_end) > kTrimmedArcMergeTolerance) break;
      const double next_t1 = trimmed_unwrap_u(arcs[last + 1]->t1, next_t0);
      const double sweep = next_t1 - next_t0;
      // Do not merge a span that retraces the run: the merged arc would have
      // to fold back on itself and the sample count/ordering assumptions fail.
      if (sweep != 0.0) {
        if (direction != 0.0 && ((sweep > 0.0) != (direction > 0.0))) break;
        if (direction == 0.0) direction = sweep;
      }
      t_end = next_t1;
      ++last;
    }
    run.last_segment = last;
    run.t1 = t_end;
    runs.push_back(run);
    i = last + 1;
  }
  return runs;
}

// Half of the angular step that keeps a chord within `deflection` of a circle
// of the given radius: 2 * acos(1 - deflection / radius), clamped.
inline double trimmed_arc_step(double radius, double deflection) noexcept {
  if (!(radius > 0.0) || !std::isfinite(radius)) return 0.0;
  double ratio = 1.0 - deflection / radius;
  ratio = std::clamp(ratio, -1.0, 1.0);
  return 2.0 * std::acos(ratio);
}

inline Error trimmed_cap_error(FaceId face) {
  return Error{Errc::numeric_failure,
               "trimmed_face_boundaries: sample cap exceeded on face", face.index(), 0u};
}

// Planned number of output points for one ring, computed before any ring
// storage is allocated. Each arc run contributes its segment samples plus one
// exact-endpoint correction at most; the closing duplicate is dropped later.
inline Result<std::size_t> trimmed_plan_ring(const std::vector<TrimmedRingRun>& runs,
                                             double deflection, FaceId face) {
  std::size_t total = 1u;  // the ring start point
  for (const TrimmedRingRun& run : runs) {
    if (!run.arc) {
      ++total;
      if (total > kTrimmedMaxSamples) return trimmed_cap_error(face);
      continue;
    }
    if (!std::isfinite(run.t0) || !std::isfinite(run.t1)) {
      return Error{Errc::numeric_failure, "trimmed_face_boundaries: arc parameter is not finite",
                   face.index(), 0u};
    }
    const double step = trimmed_arc_step(run.circle.radius, deflection);
    const double span = std::abs(run.t1 - run.t0);
    const double segments = std::ceil(span / step);
    if (!(segments >= 0.0) || !std::isfinite(segments) ||
        segments > static_cast<double>(kTrimmedMaxSamples)) {
      return trimmed_cap_error(face);
    }
    total += static_cast<std::size_t>(segments) + 1u;
    if (total > kTrimmedMaxSamples) return trimmed_cap_error(face);
  }
  return total;
}

// A sphere ring that passes through a pole, or a cone ring that ends on its
// apex row, projects that collapsed side onto one azimuth. The ring then closes
// with a chord that cuts the corner between the two meridians meeting there;
// insert the missing corners so the ring spans the whole chart window. Every
// inserted corner evaluates to the same 3D pole/apex, so no surface is invented.
inline bool trimmed_collapsed_v(const FaceUvProjection& projection, double v) {
  if (projection.surface == nullptr) return false;
  constexpr double kHalfPi = 1.57079632679489661923;
  if (std::get_if<Sphere3>(projection.surface) != nullptr) {
    return v == kHalfPi || v == -kHalfPi;
  }
  if (const auto* cone = std::get_if<Cone3>(projection.surface)) {
    return v == cone->radius / std::tan(cone->half_angle);
  }
  return false;
}

// A collapsed row (a cone apex, a sphere pole) is one 3D point for every
// azimuth, so a ring may carry the chart window's closing edge as an explicit
// full-period step between two copies of that point (u = 0 next to u = 2*pi).
// Unwrapping such a step lands exactly one period from its reference, which is
// the tie `trimmed_unwrap_u` resolves by folding, and folding the two copies
// onto each other collapses the whole window into a sliver along the seam: the
// ring then bounds the complement of the trimmed region and every area taken
// from it is wrong. Keep the loop's own branch across that step instead.
inline bool trimmed_collapsed_period_step(const FaceUvProjection& projection, const Point2d& from,
                                          const Point2d& to) noexcept {
  if (!trimmed_collapsed_v(projection, from[1]) || !trimmed_collapsed_v(projection, to[1])) {
    return false;
  }
  const double step = std::abs(to[0] - from[0]);
  const double periods = std::round(step / kTrimmedTwoPi);
  return periods >= 1.0 && std::abs(step - periods * kTrimmedTwoPi) <= kTrimmedArcMergeTolerance;
}

inline void trimmed_expand_collapsed_side(TrimmedBoundary& ring,
                                          const FaceUvProjection& projection) {
  struct Item {
    Point2d point;
    std::size_t source;  // kNoSource for an inserted corner
  };
  static constexpr std::size_t kNoSource = static_cast<std::size_t>(-1);
  const std::size_t n = ring.points.size();
  std::vector<Item> items;
  items.reserve(n + 2u);
  for (std::size_t i = 0; i < n; ++i) {
    const Point2d& point = ring.points[i];
    if (!trimmed_collapsed_v(projection, point[1])) {
      items.push_back(Item{point, i});
      continue;
    }
    const Point2d& previous = ring.points[(i + n - 1u) % n];
    const Point2d& next = ring.points[(i + 1u) % n];
    if (previous[1] != point[1] && std::fabs(previous[0] - point[0]) > 1e-12) {
      items.push_back(Item{Point2d{previous[0], point[1]}, kNoSource});
    }
    items.push_back(Item{point, i});
    if (next[1] != point[1] && std::fabs(next[0] - point[0]) > 1e-12) {
      items.push_back(Item{Point2d{next[0], point[1]}, kNoSource});
    }
  }
  const std::size_t m = items.size();
  if (m == n) return;

  std::vector<Point2d> points;
  std::vector<std::optional<FaceUvArcRef>> arcs;
  points.reserve(m);
  arcs.reserve(m);
  for (std::size_t k = 0; k < m; ++k) {
    points.push_back(items[k].point);
    const Item& from = items[k];
    const Item& to = items[(k + 1u) % m];
    if (from.source != kNoSource && to.source == (from.source + 1u) % n) {
      arcs.push_back(ring.arcs[from.source]);
    } else {
      arcs.push_back(std::nullopt);
    }
  }
  ring.points = std::move(points);
  ring.arcs = std::move(arcs);
}

inline void trimmed_reverse_ring(TrimmedBoundary& ring) {
  const std::size_t n = ring.points.size();
  std::vector<std::optional<FaceUvArcRef>> reversed(n);
  for (std::size_t j = 0; j < n; ++j) {
    const std::size_t source = (n - 2u - j + n) % n;
    const std::optional<FaceUvArcRef>& arc = ring.arcs[source];
    if (arc) {
      reversed[j] = FaceUvArcRef{arc->circle, arc->t1, arc->t0};
    }
  }
  std::reverse(ring.points.begin(), ring.points.end());
  ring.arcs = std::move(reversed);
}

inline Result<TrimmedBoundary> trimmed_build_ring(const FaceUvLoop& loop,
                                                  const FaceUvProjection& projection,
                                                  double deflection,
                                                  const std::vector<TrimmedRingRun>& runs,
                                                  std::size_t planned, bool outer,
                                                  FaceId face) {
  const std::size_t n = loop.points.size();
  if (n < 3 || loop.arcs.size() != n) {
    return Error{Errc::invalid_topology,
                 "trimmed_face_boundaries: loop buffers are inconsistent", face.index(), 0u};
  }

  TrimmedBoundary ring;
  ring.outer = outer;
  ring.points.reserve(planned + 1u);
  ring.arcs.reserve(planned);
  ring.points.push_back(loop.points[0]);
  double previous_u = loop.points[0][0];
  const bool periodic_u = projection.periodic_u();

  for (const TrimmedRingRun& run : runs) {
    if (!run.arc) {
      Point2d end = loop.points[(run.last_segment + 1u) % n];
      if (periodic_u && !trimmed_collapsed_period_step(projection, ring.points.back(), end)) {
        end[0] = trimmed_unwrap_u(end[0], previous_u);
      }
      ring.points.push_back(end);
      ring.arcs.push_back(std::nullopt);
      previous_u = end[0];
      continue;
    }

    if (!(run.circle.radius > 0.0) || !std::isfinite(run.circle.radius)) {
      return Error{Errc::numeric_failure, "trimmed_face_boundaries: arc radius is not positive",
                   face.index(), 0u};
    }
    const double step = trimmed_arc_step(run.circle.radius, deflection);
    const double span = std::abs(run.t1 - run.t0);
    const double segments = std::ceil(span / step);
    if (!(segments >= 0.0) || !std::isfinite(segments) ||
        segments > static_cast<double>(kTrimmedMaxSamples)) {
      return trimmed_cap_error(face);
    }
    const std::size_t count = static_cast<std::size_t>(segments);
    double t_previous = run.t0;
    for (std::size_t k = 1; k <= count; ++k) {
      const double fraction = static_cast<double>(k) / static_cast<double>(count);
      const double t = run.t0 + (run.t1 - run.t0) * fraction;
      const Result<Point2d> projected = face_uv_project(projection, run.circle.eval(t),
                                                        previous_u, true);
      if (!projected) return projected.error();
      Point2d sample = projected.value();
      if (!trimmed_point_finite(sample)) {
        return Error{Errc::non_finite, "trimmed_face_boundaries: projected sample is not finite",
                     face.index(), 0u};
      }
      if (periodic_u) sample[0] = trimmed_unwrap_u(sample[0], previous_u);
      ring.points.push_back(sample);
      ring.arcs.push_back(FaceUvArcRef{run.circle, t_previous, t});
      previous_u = sample[0];
      t_previous = t;
    }

    // Append the exact loop vertex when the last sample is not already it. The
    // vertex is unwrapped against the running branch before the closeness test,
    // so a raw loop u that sits 2*pi away cannot look like a distinct point.
    Point2d end = loop.points[(run.last_segment + 1u) % n];
    if (periodic_u && !trimmed_collapsed_period_step(projection, ring.points.back(), end)) {
      end[0] = trimmed_unwrap_u(end[0], previous_u);
    }
    if (!trimmed_points_close(ring.points.back(), end)) {
      ring.points.push_back(end);
      ring.arcs.push_back(std::nullopt);
      previous_u = end[0];
    }
  }

  if (ring.points.size() < 2u) {
    return Error{Errc::numeric_failure, "trimmed_face_boundaries: ring is degenerate",
                 face.index(), 0u};
  }
  // The ring is implicitly closed; a ring that wraps the periodic seam closes
  // with a 2*pi step in u but is still the same 3D point.
  bool closes = trimmed_points_close(ring.points.back(), ring.points.front());
  if (!closes && periodic_u) {
    Point2d wrapped = ring.points.back();
    wrapped[0] = trimmed_unwrap_u(wrapped[0], ring.points.front()[0]);
    closes = trimmed_points_close(wrapped, ring.points.front());
  }
  if (!closes) {
    return Error{Errc::numeric_failure, "trimmed_face_boundaries: ring did not close",
                 face.index(), 0u};
  }
  ring.points.pop_back();  // implicitly closed ring: drop the repeated first point

  // Re-unwrap the ring so no consecutive u step jumps across the periodic seam.
  // A collapsed-row period step is the window edge, not a seam jump.
  if (periodic_u) {
    for (std::size_t k = 1u; k < ring.points.size(); ++k) {
      if (trimmed_collapsed_period_step(projection, ring.points[k - 1u], ring.points[k])) {
        continue;
      }
      ring.points[k][0] = trimmed_unwrap_u(ring.points[k][0], ring.points[k - 1u][0]);
    }
  }

  // Drop consecutive duplicates (after unwrapping, so 2*pi-shifted copies of
  // the same point are caught); the arc that encoded the zero-length segment
  // is dropped with the duplicate point so arcs stays parallel to points.
  std::size_t i = 1u;
  while (i < ring.points.size()) {
    if (trimmed_points_close(ring.points[i], ring.points[i - 1u])) {
      ring.points.erase(ring.points.begin() + static_cast<std::ptrdiff_t>(i));
      ring.arcs.erase(ring.arcs.begin() + static_cast<std::ptrdiff_t>(i - 1u));
    } else {
      ++i;
    }
  }
  if (ring.points.size() < 3u) {
    return Error{Errc::invalid_topology,
                 "trimmed_face_boundaries: ring has fewer than three points", face.index(), 0u};
  }
  // A collapsed side (sphere pole or cone apex) projects onto one azimuth, so
  // the ring would otherwise close with a chord across the corner. Restore the
  // two zero-length meridians that meet there; every corner is the same 3D
  // point.
  trimmed_expand_collapsed_side(ring, projection);
  if (ring.points.size() < 3u) {
    return Error{Errc::invalid_topology,
                 "trimmed_face_boundaries: ring has fewer than three points", face.index(), 0u};
  }
  // Exact winding: the ring is normalized from a predicate sign, never from a
  // floating-point area that could round a sliver ring to the wrong side.
  const int winding = geom::ring_orientation2(ring.points);
  if (winding == 0) {
    return Error{Errc::degenerate, "trimmed_face_boundaries: ring has zero area", face.index(),
                 0u};
  }
  if ((outer && winding < 0) || (!outer && winding > 0)) trimmed_reverse_ring(ring);

  return ring;
}

// Even-odd ray cast along +u. A point on the ring's boundary counts as inside:
// the pinch vertex lies on both sub-rings a split produces, and a hole vertex
// touching the outer ring is refused by the caller before this test is reached.
inline bool trimmed_point_in_ring(const std::vector<Point2d>& ring, const Point2d& p) {
  const std::size_t n = ring.size();
  if (n < 3u) return false;
  bool inside = false;
  for (std::size_t i = 0; i < n; ++i) {
    const Point2d& a = ring[i];
    const Point2d& b = ring[(i + 1u) % n];
    if (p[0] >= std::min(a[0], b[0]) && p[0] <= std::max(a[0], b[0]) &&
        p[1] >= std::min(a[1], b[1]) && p[1] <= std::max(a[1], b[1])) {
      if (geom::sign_orient2d(a[0], a[1], b[0], b[1], p[0], p[1]) == 0) {
        return true;
      }
    }
    if ((a[1] > p[1]) != (b[1] > p[1])) {
      const double u = a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
      if (u > p[0]) inside = !inside;
    }
  }
  return inside;
}

// A trimmed ring whose boundary runs into another boundary vertex meets itself at
// that vertex: the ear clipper's simple-ring contract cannot describe it, and a
// clipper that tolerates the repeat drops the repeated vertices, which breaks the
// conforming seam with the neighbouring patch. Split at the first repeated vertex
// into two sub-rings that each close on a copy of the pinch point, and recurse on
// both: the copies keep identical coordinates so the caller can weld them.
inline bool trimmed_split_pinched_ring(const TrimmedBoundary& ring,
                                       std::vector<TrimmedBoundary>& out) {
  const std::size_t n = ring.points.size();
  if (n < 4u) return false;
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = i + 2u; j < n; ++j) {
      if (i == 0u && j == n - 1u) continue;  // the implicit closing segment
      if (!same_xy(ring.points[i], ring.points[j])) continue;
      // A piece keeps its source indices in walk order; a segment keeps the
      // source arc only while the walk follows consecutive ring vertices (the
      // closing segment of a piece is zero length at the pinch and has none).
      const auto build = [&](const std::vector<std::size_t>& indices) {
        TrimmedBoundary piece;
        piece.outer = ring.outer;
        const std::size_t m = indices.size();
        piece.points.reserve(m);
        piece.arcs.reserve(m);
        for (std::size_t k = 0; k < m; ++k) piece.points.push_back(ring.points[indices[k]]);
        for (std::size_t k = 0; k < m; ++k) {
          const std::size_t from = indices[k];
          const bool consecutive = indices[(k + 1u) % m] == (from + 1u) % n;
          piece.arcs.push_back(consecutive ? ring.arcs[from] : std::nullopt);
        }
        return piece;
      };
      std::vector<std::size_t> first;
      for (std::size_t k = i; k <= j; ++k) first.push_back(k);
      std::vector<std::size_t> second;
      for (std::size_t k = j; k < n; ++k) second.push_back(k);
      for (std::size_t k = 0; k <= i; ++k) second.push_back(k);
      const auto append = [&](TrimmedBoundary piece) {
        std::vector<TrimmedBoundary> deeper;
        if (trimmed_split_pinched_ring(piece, deeper)) {
          for (TrimmedBoundary& sub : deeper) out.push_back(std::move(sub));
        } else {
          out.push_back(std::move(piece));
        }
      };
      append(build(first));
      append(build(second));
      return true;
    }
  }
  return false;
}

// A proper crossing: both segments put their endpoints strictly on opposite
// sides of the other, so the intersection lies in the interior of both. The
// orientation predicates decide the sides exactly, and the point is then solved
// from the crossing pair the predicates have already certified.
inline std::optional<Point2d> trimmed_proper_crossing(const Point2d& a, const Point2d& b,
                                                      const Point2d& c, const Point2d& d) {
  const int o1 = sign_orient2d(a[0], a[1], b[0], b[1], c[0], c[1]);
  const int o2 = sign_orient2d(a[0], a[1], b[0], b[1], d[0], d[1]);
  const int o3 = sign_orient2d(c[0], c[1], d[0], d[1], a[0], a[1]);
  const int o4 = sign_orient2d(c[0], c[1], d[0], d[1], b[0], b[1]);
  if (!(o1 * o2 < 0 && o3 * o4 < 0)) return std::nullopt;
  const double rx = b[0] - a[0];
  const double ry = b[1] - a[1];
  const double sx = d[0] - c[0];
  const double sy = d[1] - c[1];
  const double denominator = rx * sy - ry * sx;
  if (!(denominator != 0.0)) return std::nullopt;
  const double t = ((c[0] - a[0]) * sy - (c[1] - a[1]) * sx) / denominator;
  Point2d out{};
  out[0] = a[0] + t * rx;
  out[1] = a[1] + t * ry;
  return out;
}

// ADR-0049: a trimmed ring can meet itself along a zero-width tangency, which in
// uv means one of its segments properly crosses another (typically the closing
// segment across the cut curve). Every consumer needs simple rings, so the ring
// is cut at the crossing: the crossing point is inserted after both crossed
// vertices, which makes the walk visit it twice, and `trimmed_split_pinched_ring`
// then separates the two loops. The pieces keep the caller's coordinates, so the
// contact points stay identical and the domain is their signed sum. Returns
// nullopt when a crossing cannot be resolved (a piece still crosses itself, or
// the recursion bound is reached), so the caller can refuse with its own message.
inline std::optional<std::vector<std::vector<Point2d>>> trimmed_split_self_intersections_impl(
    const std::vector<Point2d>& ring, int depth) {
  const std::size_t n = ring.size();
  if (n < 4u) return std::vector<std::vector<Point2d>>{ring};
  if (depth <= 0) return std::nullopt;
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = i + 1u; j < n; ++j) {
      const std::size_t next_i = (i + 1u) % n;
      const std::size_t next_j = (j + 1u) % n;
      if (next_i == j || next_j == i) continue;  // neighbour or closing segment
      const std::optional<Point2d> crossing =
          trimmed_proper_crossing(ring[i], ring[next_i], ring[j], ring[next_j]);
      if (!crossing.has_value()) continue;
      std::vector<Point2d> walk;
      walk.reserve(n + 2u);
      for (std::size_t k = 0; k < n; ++k) {
        walk.push_back(ring[k]);
        if (k == i || k == j) walk.push_back(*crossing);
      }
      TrimmedBoundary patch;
      patch.outer = true;
      patch.points = std::move(walk);
      patch.arcs.assign(patch.points.size(), std::nullopt);
      std::vector<TrimmedBoundary> pieces;
      if (!trimmed_split_pinched_ring(patch, pieces)) return std::nullopt;
      std::vector<std::vector<Point2d>> out;
      for (const TrimmedBoundary& piece : pieces) {
        std::optional<std::vector<std::vector<Point2d>>> deeper =
            trimmed_split_self_intersections_impl(piece.points, depth - 1);
        if (!deeper.has_value()) return std::nullopt;
        for (std::vector<Point2d>& sub : *deeper) out.push_back(std::move(sub));
      }
      return out;
    }
  }
  return std::vector<std::vector<Point2d>>{ring};
}

// A trimmed ring can carry hundreds of collinear chord samples and zero-width
// spikes where two branches meet (ADR-0049: the cone chart's base run against the
// cut curve). They do not change the region, but they hide the real crossing from
// the segment tests and inflate the piece count, so they are dropped before the
// split. Removing points never flips the ring's orientation.
inline std::vector<Point2d> trimmed_simplify_ring(const std::vector<Point2d>& ring) {
  std::vector<Point2d> dropped;
  dropped.reserve(ring.size());
  for (const Point2d& point : ring) {
    if (!dropped.empty() && same_xy(dropped.back(), point)) continue;
    dropped.push_back(point);
  }
  if (dropped.size() >= 2u && same_xy(dropped.front(), dropped.back())) dropped.pop_back();
  std::vector<Point2d> spikeless;
  spikeless.reserve(dropped.size());
  const std::size_t m = dropped.size();
  for (std::size_t i = 0; i < m; ++i) {
    if (m >= 3u && same_xy(dropped[(i + m - 1u) % m], dropped[(i + 1u) % m])) continue;
    spikeless.push_back(dropped[i]);
  }
  if (spikeless.size() < 3u) return spikeless;
  std::vector<Point2d> straight;
  straight.reserve(spikeless.size());
  const std::size_t k = spikeless.size();
  for (std::size_t i = 0; i < k; ++i) {
    const Point2d& previous = spikeless[(i + k - 1u) % k];
    const Point2d& current = spikeless[i];
    const Point2d& next = spikeless[(i + 1u) % k];
    if (sign_orient2d(previous[0], previous[1], current[0], current[1], next[0], next[1]) == 0) {
      continue;
    }
    straight.push_back(current);
  }
  return straight.size() >= 3u ? straight : spikeless;
}

inline std::optional<std::vector<std::vector<Point2d>>> trimmed_split_self_intersections(
    const std::vector<Point2d>& ring) {
  const std::vector<Point2d> simplified = trimmed_simplify_ring(ring);
  if (simplified.size() < 4u) return std::vector<std::vector<Point2d>>{simplified};
  return trimmed_split_self_intersections_impl(simplified, 16);
}

}  // namespace detail

// Extracts the trimmed uv boundary rings of `face`. The face must have exactly
// one outer loop. Circular segments are resampled at `deflection` and the
// sample count is capped at 1,000,000 per ring before any allocation.
inline Result<std::vector<TrimmedBoundary>> trimmed_face_boundaries(
    const Brep& brep, FaceId face, const detail::FaceUvProjection& projection,
    double deflection) {
  if (!std::isfinite(deflection) || !(deflection > 0.0)) {
    return Error{Errc::tolerance_violation,
                 "trimmed_face_boundaries: deflection must be finite and positive", face.index(),
                 0u};
  }

  Result<std::vector<FaceUvLoop>> loops =
      face_loops_uv(brep, face, projection.tolerance);
  if (!loops) return loops.error();

  std::size_t outer_count = 0u;
  for (const FaceUvLoop& loop : loops.value()) {
    if (loop.outer) ++outer_count;
  }
  if (outer_count != 1u) {
    return Error{Errc::invalid_topology,
                 "trimmed_face_boundaries: face must have exactly one outer loop", face.index(),
                 static_cast<std::uint32_t>(outer_count)};
  }

  std::vector<TrimmedBoundary> result;
  result.reserve(loops.value().size());

  const auto append_ring = [&](const FaceUvLoop& loop) -> Result<void> {
    const std::vector<detail::TrimmedRingRun> runs = detail::trimmed_ring_runs(loop.arcs);
    const Result<std::size_t> planned =
        detail::trimmed_plan_ring(runs, deflection, face);
    if (!planned) return planned.error();
    Result<TrimmedBoundary> ring = detail::trimmed_build_ring(loop, projection, deflection, runs,
                                                              planned.value(), loop.outer, face);
    if (!ring) return ring.error();
    result.push_back(std::move(ring.value()));
    return {};
  };

  // The outer ring is reported first, matching face_loops_uv.
  for (const FaceUvLoop& loop : loops.value()) {
    if (!loop.outer) continue;
    const Result<void> appended = append_ring(loop);
    if (!appended) return appended.error();
  }
  for (const FaceUvLoop& loop : loops.value()) {
    if (loop.outer) continue;
    const Result<void> appended = append_ring(loop);
    if (!appended) return appended.error();
  }
  return result;
}

// Triangulates the trimmed uv domain described by `boundaries`. The outer ring
// comes first in the output point pool. Duplicate, non-finite, or structurally
// invalid rings are rejected; a failed ear clipping is reported as
// Errc::degenerate. A ring that touches itself at a repeated vertex (a cut that
// ends on another boundary vertex) is split into simple pieces first, and the
// pieces are triangulated as separate domains that share the pinch vertex.
inline Result<TrimmedUvTriangulation> triangulate_trimmed_domain(
    std::span<const TrimmedBoundary> boundaries) {
  std::size_t outer_count = 0u;
  for (const TrimmedBoundary& ring : boundaries) {
    if (ring.outer) ++outer_count;
  }
  if (outer_count != 1u) {
    return Error{Errc::invalid_topology,
                 "triangulate_trimmed_domain: exactly one outer ring is required", 0u,
                 static_cast<std::uint32_t>(outer_count)};
  }

  std::size_t total = 0u;
  for (const TrimmedBoundary& ring : boundaries) {
    if (ring.points.size() < 3u) {
      return Error{Errc::degenerate,
                   "triangulate_trimmed_domain: ring has fewer than three points", 0u, 0u};
    }
    if (ring.arcs.size() != ring.points.size()) {
      return Error{Errc::invalid_topology,
                   "triangulate_trimmed_domain: ring buffers are inconsistent", 0u, 0u};
    }
    for (const Point2d& point : ring.points) {
      if (!detail::trimmed_point_finite(point)) {
        return Error{Errc::non_finite,
                     "triangulate_trimmed_domain: ring point is not finite", 0u, 0u};
      }
    }
    total += ring.points.size();
  }
  if (total > static_cast<std::size_t>(std::numeric_limits<std::uint32_t>::max())) {
    return Error{Errc::numeric_failure,
                 "triangulate_trimmed_domain: too many ring points", 0u, 0u};
  }
  for (std::size_t i = 0; i < boundaries.size(); ++i) {
    for (std::size_t j = i + 1u; j < boundaries.size(); ++j) {
      const TrimmedBoundary& a = boundaries[i];
      const TrimmedBoundary& b = boundaries[j];
      if (a.points.size() == b.points.size() && a.points.front()[0] == b.points.front()[0] &&
          a.points.front()[1] == b.points.front()[1]) {
        return Error{Errc::degenerate, "triangulate_trimmed_domain: duplicate ring", 0u, 0u};
      }
    }
  }

  // A pinched ring is normalised before assembly: each simple piece gets its own
  // polygon, and the pieces share the pinch vertex by identical coordinates.
  std::vector<TrimmedBoundary> rings;
  rings.reserve(boundaries.size());
  bool pinched = false;
  for (const TrimmedBoundary& ring : boundaries) {
    if (detail::trimmed_split_pinched_ring(ring, rings)) {
      pinched = true;
    } else {
      rings.push_back(ring);
    }
  }

  std::vector<std::size_t> outer_rings;
  std::vector<std::size_t> hole_rings;
  for (std::size_t i = 0; i < rings.size(); ++i) {
    (rings[i].outer ? outer_rings : hole_rings).push_back(i);
  }
  if (outer_rings.empty()) {
    return Error{Errc::invalid_topology,
                 "triangulate_trimmed_domain: exactly one outer ring is required", 0u, 0u};
  }

  // A hole may not touch the outer boundary: the contact is the same pinch, and
  // splitting a hole against the outer ring would need a bridging edge the
  // callers cannot represent today.
  if (pinched) {
    for (const std::size_t hole : hole_rings) {
      for (const std::size_t outer : outer_rings) {
        for (const Point2d& hole_point : rings[hole].points) {
          for (const Point2d& outer_point : rings[outer].points) {
            if (detail::same_xy(hole_point, outer_point)) {
              return Error{Errc::degenerate, "trimmed domain: hole touches the outer ring", 0u,
                           0u};
            }
          }
        }
      }
    }
  }

  struct Group {
    std::size_t outer = 0u;
    std::vector<std::size_t> holes;
  };
  std::vector<Group> groups(outer_rings.size());
  for (std::size_t g = 0; g < outer_rings.size(); ++g) groups[g].outer = outer_rings[g];
  bool unassigned = false;
  for (const std::size_t hole : hole_rings) {
    std::size_t target = groups.size();
    if (groups.size() == 1u) {
      target = 0u;
    } else {
      for (std::size_t g = 0; g < groups.size(); ++g) {
        if (detail::trimmed_point_in_ring(rings[groups[g].outer].points,
                                          rings[hole].points.front())) {
          target = g;
          break;
        }
      }
    }
    if (target == groups.size()) {
      unassigned = true;
      break;
    }
    groups[target].holes.push_back(hole);
  }
  if (unassigned) {
    return Error{Errc::invalid_topology, "triangulate_trimmed_domain: polygon is invalid", 0u,
                 0u};
  }

  TrimmedUvTriangulation out;
  std::vector<std::uint32_t> ring_base(rings.size(), 0u);
  std::map<std::pair<double, double>, std::uint32_t> pool;
  const auto pool_index = [&](const Point2d& p) {
    const std::pair<double, double> key{p[0] == 0.0 ? 0.0 : p[0], p[1] == 0.0 ? 0.0 : p[1]};
    const auto found = pool.find(key);
    if (found != pool.end()) return found->second;
    const auto index = static_cast<std::uint32_t>(out.points.size());
    pool.emplace(key, index);
    out.points.push_back(p);
    return index;
  };
  // The outer ring comes first in the output pool, matching the un-pinched layout
  // that callers have always received.
  std::vector<std::size_t> order;
  order.reserve(rings.size());
  order.insert(order.end(), outer_rings.begin(), outer_rings.end());
  order.insert(order.end(), hole_rings.begin(), hole_rings.end());
  for (const std::size_t r : order) {
    ring_base[r] = static_cast<std::uint32_t>(out.points.size());
    for (const Point2d& point : rings[r].points) {
      if (pinched) {
        pool_index(point);
      } else {
        out.points.push_back(point);
      }
    }
  }

  const auto map_vertex = [&](const Group& group, std::uint32_t local) -> std::uint32_t {
    const std::vector<Point2d>& outer_points = rings[group.outer].points;
    if (static_cast<std::size_t>(local) < outer_points.size()) {
      return pinched ? pool_index(outer_points[local])
                     : static_cast<std::uint32_t>(ring_base[group.outer] + local);
    }
    std::size_t offset = outer_points.size();
    for (const std::size_t hole : group.holes) {
      const std::vector<Point2d>& hole_points = rings[hole].points;
      if (static_cast<std::size_t>(local) < offset + hole_points.size()) {
        const std::size_t inside = static_cast<std::size_t>(local) - offset;
        return pinched ? pool_index(hole_points[inside])
                       : static_cast<std::uint32_t>(ring_base[hole] + inside);
      }
      offset += hole_points.size();
    }
    return 0u;  // unreachable: every local index is range-checked before use
  };

  for (const Group& group : groups) {
    Polygon2d polygon;
    polygon.ring_starts.push_back(0u);
    const auto append_ring = [&](const std::vector<Point2d>& points) {
      polygon.vertices.insert(polygon.vertices.end(), points.begin(), points.end());
      polygon.ring_starts.push_back(static_cast<std::uint32_t>(polygon.vertices.size()));
    };
    append_ring(rings[group.outer].points);
    for (const std::size_t hole : group.holes) append_ring(rings[hole].points);
    if (polygon.vertices.empty()) continue;

    // Translate by the group's first vertex: keeps the exact predicates in their
    // well-conditioned range. Output points are stored untranslated.
    const Point2d origin = polygon.vertices.front();
    for (Point2d& vertex : polygon.vertices) {
      vertex[0] -= origin[0];
      vertex[1] -= origin[1];
    }

    if (const Errc status = validate_polygon2(polygon); status != Errc::none) {
      return Error{status, "triangulate_trimmed_domain: polygon is invalid", 0u, 0u};
    }

    const std::optional<Triangulation2> monotone =
        polygon.vertices.size() <= detail::kTrimmedMonotoneMaxVertices
            ? detail::triangulate_polygon2_monotone(polygon)
            : std::nullopt;
    const Triangulation2 triangulation = monotone ? *monotone : triangulate_polygon2(polygon);
    if (!triangulation.ok) {
      return Error{Errc::degenerate, "triangulate_trimmed_domain: triangulation failed", 0u, 0u};
    }
    for (std::size_t i = 0; i < triangulation.triangles.size(); ++i) {
      const std::array<std::uint32_t, 3>& local = triangulation.triangles[i];
      if (local[0] >= polygon.vertices.size() || local[1] >= polygon.vertices.size() ||
          local[2] >= polygon.vertices.size()) {
        return Error{Errc::degenerate,
                     "triangulate_trimmed_domain: triangle index is out of range",
                     static_cast<std::uint32_t>(i), 0u};
      }
      const Point2d& a = polygon.vertices[local[0]];
      const Point2d& b = polygon.vertices[local[1]];
      const Point2d& c = polygon.vertices[local[2]];
      // Exact predicate: a thin-but-valid triangle must not be rejected because a
      // floating-point cross product rounded to zero or the wrong sign.
      if (geom::sign_orient2d(a[0], a[1], b[0], b[1], c[0], c[1]) <= 0) {
        return Error{Errc::degenerate,
                     "triangulate_trimmed_domain: triangle is not positively oriented",
                     static_cast<std::uint32_t>(i), 0u};
      }
      std::array<std::uint32_t, 3> triangle{};
      for (std::size_t k = 0; k < 3; ++k) triangle[k] = map_vertex(group, local[k]);
      out.triangles.push_back(triangle);
    }
  }
  return out;
}

}  // namespace v1
}  // namespace geom
