#pragma once

// Builds the faceted polyhedron of a swept profile: two cap faces and two
// triangles per profile edge per station pair. Everything downstream (assembly,
// booleans, volume, tessellation) sees an ordinary planar-faced Brep, which is
// why the sweep needs no surface geometry of its own.
//
// Geometry contract: `profile` holds the NORMALIZED rings (outer ring
// counter-clockwise, holes clockwise) and `ring_sizes` lists their lengths in
// the same order, so a ring's points index `sections`-mapped stations directly.
// The start cap reverses every ring so it winds about `-normal`, the end cap
// keeps the normalized order; `cap_triangulation` indexes the concatenated
// rings and is used as the face hint for both caps (the start cap mirrors it
// through `detail::extrude_reverse_triangulation`).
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

// Appends the two triangles of one band quad and reports which one faces the
// expected outward direction. `a`/`b` are the 3D points of the lower and upper
// section, `tangent` the lower section's tangent, `owner` the band index.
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

inline FacetedMesh faceted_mesh(std::span<const SectionFrame> sections,
                                const Polygon2d& profile,
                                const Triangulation2& cap_triangulation,
                                std::span<const std::uint32_t> ring_sizes) {
  FacetedMesh mesh;
  const std::size_t station_count = sections.size();
  const std::int64_t bands = static_cast<std::int64_t>(station_count) - 1;

  // 3D points of every station and ring.
  std::vector<std::vector<std::vector<Point3d>>> points(station_count);
  for (std::size_t s = 0; s < station_count; ++s) {
    points[s].resize(profile.ring_count());
    for (std::uint32_t r = 0; r < profile.ring_count(); ++r) {
      const std::span<const Point2d> ring = profile.ring(r);
      points[s][r].reserve(ring.size());
      for (const Point2d& point : ring) {
        points[s][r].push_back(faceted_point(sections[s], point));
      }
    }
  }

  std::vector<std::uint32_t> sizes(ring_sizes.begin(), ring_sizes.end());

  // Caps: the start cap reverses every ring so it winds about -normal, the end
  // cap keeps the normalized order.
  AssembledFace start_cap;
  AssembledFace end_cap;
  const Vec3d& start_normal = sections.front().normal;
  end_cap.normal = sections.back().normal;
  start_cap.normal =
      Vec3d{-start_normal[0], -start_normal[1], -start_normal[2]};
  const bool has_cap_hint = cap_triangulation.ok && !cap_triangulation.triangles.empty();
  if (has_cap_hint) {
    end_cap.triangulation = cap_triangulation;
    start_cap.triangulation =
        extrude_reverse_triangulation(cap_triangulation, sizes);
  }
  for (std::uint32_t r = 0; r < profile.ring_count(); ++r) {
    std::vector<Point3d> reversed(points.front()[r].rbegin(),
                                  points.front()[r].rend());
    if (r == 0u) {
      start_cap.outer = std::move(reversed);
      end_cap.outer = points.back()[r];
    } else {
      start_cap.holes.push_back(std::move(reversed));
      end_cap.holes.push_back(points.back()[r]);
    }
  }
  mesh.faces.push_back(std::move(start_cap));
  mesh.faces.push_back(std::move(end_cap));

  // Cap facets come from the certificate triangulation mapped through each cap's
  // 3D points; the start cap mirrors the triangle winding like its rings.
  const auto append_cap_facets = [&mesh, &profile, &points, &cap_triangulation](
                                    std::uint32_t station, bool reversed,
                                    int owner) {
    std::vector<Point3d> flat;
    for (std::uint32_t r = 0; r < profile.ring_count(); ++r) {
      flat.insert(flat.end(), points[station][r].begin(), points[station][r].end());
    }
    const std::size_t total = flat.size();
    for (const std::array<std::uint32_t, 3>& triangle : cap_triangulation.triangles) {
      std::array<Point3d, 3> triangle_points{};
      for (int k = 0; k < 3; ++k) {
        std::size_t index = triangle[static_cast<std::size_t>(k)];
        if (reversed) index = total - 1u - index;
        triangle_points[static_cast<std::size_t>(k)] = flat[index];
      }
      if (reversed) std::swap(triangle_points[1], triangle_points[2]);
      mesh.facets.push_back(FacetTriangle{triangle_points, Vec3d{}, owner});
    }
  };
  if (has_cap_hint) {
    append_cap_facets(0u, true, -1);
    append_cap_facets(static_cast<std::uint32_t>(station_count - 1u), false,
                      static_cast<int>(bands));
  }

  // One band pair per profile edge per station pair.
  for (std::uint32_t r = 0; r < profile.ring_count(); ++r) {
    const std::size_t ring_size = points.front()[r].size();
    for (std::size_t s = 0; s + 1u < station_count; ++s) {
      const std::vector<Point3d>& lower = points[s][r];
      const std::vector<Point3d>& upper = points[s + 1u][r];
      for (std::size_t i = 0; i < ring_size; ++i) {
        const std::size_t next = (i + 1u) % ring_size;
        faceted_band(mesh.faces, mesh.facets, lower[i], lower[next], upper[i],
                     upper[next], sections[s].normal, static_cast<int>(s));
      }
    }
  }

  return mesh;
}

}  // namespace detail
}  // namespace v1
}  // namespace geom
