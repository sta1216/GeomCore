#pragma once

// Builds the faceted polyhedron of a swept or lofted profile: two cap faces and
// two triangles per profile edge per station pair. Everything downstream
// (assembly, booleans, volume, tessellation) sees an ordinary planar-faced Brep,
// which is why the sweep needs no surface geometry of its own.
//
// `faceted_mesh_core` takes the 3D points of every station, so the sweep (one
// profile mapped through a rotation-minimizing frame per station) and the loft
// (a different profile per section) share a single face builder. The public
// wrappers below cover both call shapes.
//
// Geometry contract: rings are normalized (outer ring counter-clockwise, holes
// clockwise) and `ring_sizes` lists their lengths in order, so a ring's points
// index the concatenated rings directly. The start cap reverses every ring so it
// winds about `-normal`, the end cap keeps the normalized order; the cap
// triangulations index the same concatenated rings and are used as the faces'
// reuse hints (the start cap mirrors its hint through
// `detail::extrude_reverse_triangulation`).
//
// `facets` is the geometry the self-intersection certificate consumes: one entry
// per triangle with the outward direction it is expected to face and an owner id
// (`-1` start cap, `0 .. bands-1` band, `bands` end cap) so neighbouring
// triangles can be skipped. Cap facets carry a zero `expected` direction; the
// certificate compares caps against bands only.

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

#include <geom/brep/assemble.hpp>
#include <geom/brep/detail/sweep_path.hpp>
#include <geom/brep/extrude.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/cgeom/triangulate2.hpp>
#include <geom/primitives/point.hpp>
#include <geom/primitives/vec.hpp>

namespace geom {
inline namespace v1 {
namespace detail {

struct FacetTriangle {
  std::array<Point3d, 3> points{};
  Vec3d expected{};  // outward direction the triangle should face; zero for caps
  int owner = 0;     // -1 start cap, 0..bands-1 band, bands end cap
};

struct FacetedMesh {
  std::vector<AssembledFace> faces;
  std::vector<FacetTriangle> facets;
};

inline Vec3d faceted_normalize(const Vec3d& v) noexcept {
  const double length = norm2(v);
  return Vec3d{v[0] / length, v[1] / length, v[2] / length};
}

inline Point3d faceted_point(const SectionFrame& frame, const Point2d& point) noexcept {
  return Point3d{frame.origin[0] + frame.u[0] * point[0] + frame.v[0] * point[1],
                 frame.origin[1] + frame.u[1] * point[0] + frame.v[1] * point[1],
                 frame.origin[2] + frame.u[2] * point[0] + frame.v[2] * point[1]};
}

// Appends the two triangles of one band quad and orients them along the expected
// outward direction. `a0`/`a1` are the lower section's points of the edge,
// `b0`/`b1` the upper section's, `tangent` the lower section's tangent and
// `owner` the band index.
inline void faceted_band(std::vector<AssembledFace>& faces,
                         std::vector<FacetTriangle>& facets,
                         const Point3d& a0, const Point3d& a1, const Point3d& b0,
                         const Point3d& b1, const Vec3d& tangent, int owner) {
  const Vec3d edge = a1 - a0;
  const Vec3d expected = cross(edge, tangent);

  const auto append = [&faces, &facets, &expected,
                       owner](std::array<Point3d, 3> points) {
    const Vec3d normal = cross(points[1] - points[0], points[2] - points[0]);
    if (dot(normal, expected) < 0.0) {
      std::swap(points[1], points[2]);
    }
    AssembledFace face;
    face.outer = {points[0], points[1], points[2]};
    face.normal = faceted_normalize(
        cross(points[1] - points[0], points[2] - points[0]));
    faces.push_back(std::move(face));
    facets.push_back(FacetTriangle{points, expected, owner});
  };

  append({a0, a1, b1});
  append({a0, b1, b0});
}

// A cap hint is only reusable when it indexes exactly the cap's ring vertices.
// `triangulate_polygon2` drops collinear vertices, so a profile with a collinear
// vertex produces a hint whose indices no longer match the caller's rings; the
// assembler notices through its vertex-count check and re-triangulates, and the
// certificate must do the same instead of reading a wrong triangulation.
inline bool cap_hint_matches(const Triangulation2& hint,
                             std::span<const std::uint32_t> ring_sizes) noexcept {
  if (!hint.ok || hint.triangles.empty()) return false;
  std::size_t total = 0;
  for (std::uint32_t size : ring_sizes) total += size;
  if (total < 3u) return false;
  const std::size_t expected_triangles = total + 2u * ring_sizes.size() - 4u;
  if (hint.triangles.size() != expected_triangles) return false;
  for (const std::array<std::uint32_t, 3>& triangle : hint.triangles) {
    for (std::uint32_t index : triangle) {
      if (index >= total) return false;
    }
  }
  return true;
}

// Core builder: `station_points[s][r][i]` is the 3D point of ring `r`, vertex `i`
// at station `s`. `start_hint` / `end_hint` are the cap triangulations (empty or
// `!ok` disables the reuse hint and the cap facets for that cap).
// `per_edge_owners` gives every band quad its own owner id, which the loft needs
// because two quads of one band can cross each other.
inline FacetedMesh faceted_mesh_core(
    std::span<const SectionFrame> sections,
    std::span<const std::vector<std::vector<Point3d>>> station_points,
    std::span<const std::uint32_t> ring_sizes, const Triangulation2& start_hint,
    const Triangulation2& end_hint, bool per_edge_owners) {
  FacetedMesh mesh;
  const std::size_t station_count = sections.size();
  const std::int64_t bands = static_cast<std::int64_t>(station_count) - 1;
  const std::size_t ring_count = ring_sizes.size();

  std::vector<std::uint32_t> sizes(ring_sizes.begin(), ring_sizes.end());

  // Caps: the start cap reverses every ring so it winds about -normal, the end
  // cap keeps the normalized order.
  AssembledFace start_cap;
  AssembledFace end_cap;
  const Vec3d& start_normal = sections.front().normal;
  end_cap.normal = sections.back().normal;
  start_cap.normal = Vec3d{-start_normal[0], -start_normal[1], -start_normal[2]};
  const bool has_start_hint = cap_hint_matches(start_hint, ring_sizes);
  const bool has_end_hint = cap_hint_matches(end_hint, ring_sizes);
  std::size_t edge_total = 0;
  for (std::uint32_t size : ring_sizes) edge_total += size;
  const int end_cap_owner =
      per_edge_owners ? static_cast<int>(bands) * static_cast<int>(edge_total)
                      : static_cast<int>(bands);
  const Triangulation2 start_mirror =
      has_start_hint ? extrude_reverse_triangulation(start_hint, sizes)
                      : Triangulation2{};
  if (has_end_hint) end_cap.triangulation = end_hint;
  if (has_start_hint) start_cap.triangulation = start_mirror;
  for (std::size_t r = 0; r < ring_count; ++r) {
    std::vector<Point3d> reversed(station_points.front()[r].rbegin(),
                                  station_points.front()[r].rend());
    if (r == 0u) {
      start_cap.outer = std::move(reversed);
      end_cap.outer = station_points.back()[r];
    } else {
      start_cap.holes.push_back(std::move(reversed));
      end_cap.holes.push_back(station_points.back()[r]);
    }
  }
  mesh.faces.push_back(std::move(start_cap));
  mesh.faces.push_back(std::move(end_cap));

  // Cap facets come from each cap's certificate triangulation mapped through its
  // 3D points. The start cap uses the mirrored triangulation (per-ring mirror plus
  // the winding swap), so the indices already match its reversed rings.
  const auto append_cap_facets = [&mesh, &station_points, &ring_sizes](
                                     std::size_t station, int owner,
                                     const Triangulation2& hint) {
    std::vector<Point3d> flat;
    for (std::size_t r = 0; r < ring_sizes.size(); ++r) {
      flat.insert(flat.end(), station_points[station][r].begin(),
                  station_points[station][r].end());
    }
    for (const std::array<std::uint32_t, 3>& triangle : hint.triangles) {
      std::array<Point3d, 3> triangle_points{};
      for (int k = 0; k < 3; ++k) {
        triangle_points[static_cast<std::size_t>(k)] =
            flat[triangle[static_cast<std::size_t>(k)]];
      }
      mesh.facets.push_back(FacetTriangle{triangle_points, Vec3d{}, owner});
    }
  };
  if (has_start_hint && ring_sizes.size() == 1u) {
    append_cap_facets(0u, -1, start_mirror);
  }
  if (has_end_hint && ring_sizes.size() == 1u) {
    append_cap_facets(station_count - 1u, end_cap_owner, end_hint);
  }

  // One band pair per profile edge per station pair.
  std::size_t ring_offset = 0;
  for (std::size_t r = 0; r < ring_count; ++r) {
    const std::size_t ring_size = station_points.front()[r].size();
    for (std::size_t s = 0; s + 1u < station_count; ++s) {
      const std::vector<Point3d>& lower = station_points[s][r];
      const std::vector<Point3d>& upper = station_points[s + 1u][r];
      for (std::size_t i = 0; i < ring_size; ++i) {
        const std::size_t next = (i + 1u) % ring_size;
        const int band_owner =
            per_edge_owners
                ? static_cast<int>(s) * static_cast<int>(edge_total) +
                      static_cast<int>(ring_offset + i)
                : static_cast<int>(s);
        faceted_band(mesh.faces, mesh.facets, lower[i], lower[next], upper[i],
                     upper[next], sections[s].normal, band_owner);
      }
    }
    ring_offset += ring_size;
  }

  return mesh;
}

// Sweep shape: one profile mapped through every station frame.
inline FacetedMesh faceted_mesh(std::span<const SectionFrame> sections,
                                const Polygon2d& profile,
                                const Triangulation2& cap_triangulation,
                                std::span<const std::uint32_t> ring_sizes) {
  std::vector<std::vector<std::vector<Point3d>>> station_points(sections.size());
  for (std::size_t s = 0; s < sections.size(); ++s) {
    station_points[s].resize(profile.ring_count());
    for (std::uint32_t r = 0; r < profile.ring_count(); ++r) {
      const std::span<const Point2d> ring = profile.ring(r);
      station_points[s][r].reserve(ring.size());
      for (const Point2d& point : ring) {
        station_points[s][r].push_back(faceted_point(sections[s], point));
      }
    }
  }
  return faceted_mesh_core(sections, station_points, ring_sizes, cap_triangulation,
                           cap_triangulation, false);
}

// Loft shape: one profile per station (both profiles share the same ring
// structure) and one cap triangulation per cap.
inline FacetedMesh faceted_mesh(std::span<const SectionFrame> sections,
                                std::span<const Polygon2d> station_profiles,
                                const Triangulation2& start_hint,
                                const Triangulation2& end_hint,
                                std::span<const std::uint32_t> ring_sizes) {
  std::vector<std::vector<std::vector<Point3d>>> station_points(sections.size());
  for (std::size_t s = 0; s < sections.size(); ++s) {
    const Polygon2d& profile = station_profiles[s];
    station_points[s].resize(profile.ring_count());
    for (std::uint32_t r = 0; r < profile.ring_count(); ++r) {
      const std::span<const Point2d> ring = profile.ring(r);
      station_points[s][r].reserve(ring.size());
      for (const Point2d& point : ring) {
        station_points[s][r].push_back(faceted_point(sections[s], point));
      }
    }
  }
  return faceted_mesh_core(sections, station_points, ring_sizes, start_hint, end_hint,
                           true);
}

}  // namespace detail
}  // namespace v1
}  // namespace geom
