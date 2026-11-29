#pragma once

// The self-intersection certificate for faceted solids (sweeps and lofts).
//
// Two independent tests decide whether a faceted mesh is trustworthy:
//
//   * fold test: a facet whose geometric normal disagrees with the outward
//     direction its band should face means the profile pushed through itself
//     (a pipeline whose radius exceeds the path's curvature, a loft whose
//     sections cross). Cap facets carry a zero `expected` direction and are
//     exempt, but a zero-area facet is rejected everywhere.
//
//   * pair test: two facets that are not neighbours (owners further apart than
//     one band) must not intersect in a segment. `coplanar` and `touching` are
//     accepted: exactly coplanar bands are legal (a straight sweep of a polygon
//     with collinear vertices), and a shared edge is handled by the owner rule.
//
// This is a coarse certificate over the *faceted* geometry, not a proof over the
// ideal swept surface; it is exactly as strong as the facets the caller asked
// for, which is the contract the design records.
//
// Cost: owners are grouped first, so the pair test only visits owner pairs whose
// bounding boxes overlap; a well-formed sweep compares a handful of neighbour
// bands and the certificate stays linear in the facet count for practical shapes.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <span>
#include <utility>
#include <vector>

#include <geom/brep/detail/faceted_mesh.hpp>
#include <geom/brep/detail/ssi_tri_tri.hpp>
#include <geom/primitives/point.hpp>
#include <geom/primitives/vec.hpp>

namespace geom {
inline namespace v1 {
namespace detail {

struct FacetBox {
  Point3d lower{};
  Point3d upper{};
};

inline FacetBox facet_box(const FacetTriangle& facet) noexcept {
  FacetBox box{facet.points[0], facet.points[0]};
  for (int i = 1; i < 3; ++i) {
    for (int axis = 0; axis < 3; ++axis) {
      box.lower[axis] = std::min(box.lower[axis], facet.points[static_cast<std::size_t>(i)][axis]);
      box.upper[axis] = std::max(box.upper[axis], facet.points[static_cast<std::size_t>(i)][axis]);
    }
  }
  return box;
}

inline bool boxes_overlap(const FacetBox& first, const FacetBox& second,
                          double tolerance) noexcept {
  for (int axis = 0; axis < 3; ++axis) {
    if (first.upper[axis] + tolerance < second.lower[axis]) return false;
    if (second.upper[axis] + tolerance < first.lower[axis]) return false;
  }
  return true;
}

inline bool facet_folded(const FacetTriangle& facet) noexcept {
  const Vec3d normal = cross(facet.points[1] - facet.points[0],
                             facet.points[2] - facet.points[0]);
  if (!(norm2(normal) > 0.0)) return true;  // zero-area facet
  if (norm2(facet.expected) == 0.0) return false;  // cap: no direction to check
  return dot(normal, facet.expected) <= 0.0;
}

// Two triangles touch when they share a vertex: the two triangles of one quad,
// two quads of one band, and two bands that meet along a ring. Those pairs are
// construction neighbours, not self-intersections, and are skipped.
inline bool facets_share_vertex(const FacetTriangle& first, const FacetTriangle& second,
                                double tolerance) noexcept {
  const double tolerance2 = tolerance * tolerance;
  for (int a = 0; a < 3; ++a) {
    for (int b = 0; b < 3; ++b) {
      const Vec3d delta = first.points[static_cast<std::size_t>(a)] -
                          second.points[static_cast<std::size_t>(b)];
      if (dot(delta, delta) <= tolerance2) return true;
    }
  }
  return false;
}

inline bool faceted_self_intersects(std::span<const FacetTriangle> facets,
                                    double tolerance) {
  for (const FacetTriangle& facet : facets) {
    if (facet_folded(facet)) return true;
  }
  if (facets.size() < 2u) return false;

  // Group facet indices by owner. Owners are construction ids: a band index for a
  // sweep, a band-and-edge index for a loft (where two quads of one band can still
  // cross), `-1` and `count` for the caps. Facets of one owner never intersect
  // (they are the two triangles of one quad), so same-owner pairs are skipped.
  std::map<int, std::vector<std::size_t>> by_owner;
  for (std::size_t i = 0; i < facets.size(); ++i) {
    by_owner[facets[i].owner].push_back(i);
  }
  if (by_owner.size() < 2u) return false;

  std::vector<std::pair<int, FacetBox>> owner_boxes;
  owner_boxes.reserve(by_owner.size());
  for (const auto& entry : by_owner) {
    FacetBox box = facet_box(facets[entry.second.front()]);
    for (std::size_t index : entry.second) {
      const FacetBox facet = facet_box(facets[index]);
      for (int axis = 0; axis < 3; ++axis) {
        box.lower[axis] = std::min(box.lower[axis], facet.lower[axis]);
        box.upper[axis] = std::max(box.upper[axis], facet.upper[axis]);
      }
    }
    owner_boxes.emplace_back(entry.first, box);
  }

  for (std::size_t a = 0; a < owner_boxes.size(); ++a) {
    for (std::size_t b = a + 1u; b < owner_boxes.size(); ++b) {
      if (!boxes_overlap(owner_boxes[a].second, owner_boxes[b].second, tolerance)) {
        continue;
      }
      const std::vector<std::size_t>& first = by_owner[owner_boxes[a].first];
      const std::vector<std::size_t>& second = by_owner[owner_boxes[b].first];
      for (std::size_t i : first) {
        const FacetBox box_i = facet_box(facets[i]);
        for (std::size_t j : second) {
          if (facets_share_vertex(facets[i], facets[j], tolerance)) continue;
          const FacetBox box_j = facet_box(facets[j]);
          if (!boxes_overlap(box_i, box_j, tolerance)) continue;
          const TriTriResult result =
              tri_tri_intersect(facets[i].points[0], facets[i].points[1],
                                facets[i].points[2], facets[j].points[0],
                                facets[j].points[1], facets[j].points[2], tolerance);
          if (result.kind == TriTriKind::segment) return true;
        }
      }
    }
  }
  return false;
}

}  // namespace detail
}  // namespace v1
}  // namespace geom
