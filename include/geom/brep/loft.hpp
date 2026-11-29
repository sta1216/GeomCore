#pragma once

// Lofts between two parallel profile sections.
//
// The solid is faceted like `sweep_profile`: two cap faces keep the profiles'
// polygon-with-holes rings and every pair of corresponding profile edges is
// joined by two triangles. The result is watertight, booleanable and measurable
// by the existing machinery.
//
// Correspondence: both profiles are normalized (outer ring counter-clockwise,
// holes clockwise) and vertex `i` of ring `r` of the start profile is joined to
// vertex `i` of ring `r` of the end profile. A ring wound the other way is
// reversed around its first vertex, so the caller's first vertex always names
// the correspondence.
//
// Errors, in check order:
//   - non-finite or non-positive tolerance -> Errc::tolerance_violation
//     "loft_between: tolerance must be finite and positive";
//   - make_plane_frame failure -> that error unchanged;
//   - section normals not parallel and co-directed -> Errc::degenerate
//     "loft_between: section planes must be parallel and co-directed";
//   - section origins closer than `tolerance` along the normal ->
//     Errc::degenerate "loft_between: section planes must be distinct";
//   - different ring counts or ring sizes -> Errc::degenerate
//     "loft_between: section ring structures must match";
//   - profile coordinates non-finite -> Errc::non_finite
//     "loft_between: profile coordinates are not finite";
//   - undefined orientation of any ring -> Errc::degenerate
//     "loft_between: profile ring is degenerate";
//   - a profile that triangulate_polygon2 cannot triangulate -> Errc::degenerate
//     "loft_between: profile is not a simple polygon with holes";
//   - two distinct profile vertices closer than `tolerance` -> Errc::degenerate
//     "loft_between: profile feature is smaller than the tolerance";
//   - assemble_solid failure -> Errc::invalid_topology
//     "loft_between: solid could not be assembled".

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include <geom/brep/assemble.hpp>
#include <geom/brep/detail/faceted_certificate.hpp>
#include <geom/brep/detail/faceted_mesh.hpp>
#include <geom/brep/detail/sweep_path.hpp>
#include <geom/brep/plane_frame.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/cgeom/triangulate2.hpp>
#include <geom/core/result.hpp>
#include <geom/surfaces/plane.hpp>
#include <geom/primitives/point.hpp>

namespace geom {
inline namespace v1 {
namespace loft_detail {

// Reverses a ring around its first vertex, so the caller's first vertex keeps
// naming the same corner and the correspondence rule survives normalization.
inline std::vector<Point2d> reverse_keeping_first(const std::vector<Point2d>& ring) {
  std::vector<Point2d> reversed;
  reversed.reserve(ring.size());
  reversed.push_back(ring.front());
  for (std::size_t i = ring.size() - 1u; i > 0u; --i) {
    reversed.push_back(ring[i]);
  }
  return reversed;
}

inline Result<std::vector<std::vector<Point2d>>> normalize_rings(
    const Polygon2d& profile) {
  std::vector<std::vector<Point2d>> rings;
  rings.reserve(profile.ring_count());
  for (std::uint32_t r = 0; r < profile.ring_count(); ++r) {
    const std::span<const Point2d> source = profile.ring(r);
    const int orientation = ring_orientation2(source);
    if (orientation == 0) {
      return Error{Errc::degenerate, "loft_between: profile ring is degenerate"};
    }
    const bool wants_ccw = r == 0u;
    if ((orientation > 0) == wants_ccw) {
      rings.push_back(std::vector<Point2d>(source.begin(), source.end()));
    } else {
      rings.push_back(reverse_keeping_first(std::vector<Point2d>(
          source.begin(), source.end())));
    }
  }
  const auto same_point = [](const Point2d& first, const Point2d& second) noexcept {
    return first[0] == second[0] && first[1] == second[1];
  };
  for (const std::vector<Point2d>& ring : rings) {
    for (std::size_t i = 0; i < ring.size(); ++i) {
      if (same_point(ring[i], ring[(i + 1u) % ring.size()])) {
        return Error{Errc::degenerate,
                     "loft_between: profile ring has a repeated vertex"};
      }
    }
  }
  return rings;
}

inline Polygon2d concatenate(const std::vector<std::vector<Point2d>>& rings,
                             std::vector<std::uint32_t>& ring_sizes) {
  Polygon2d polygon;
  polygon.ring_starts.reserve(rings.size() + 1u);
  polygon.ring_starts.push_back(0u);
  ring_sizes.reserve(rings.size());
  for (const std::vector<Point2d>& ring : rings) {
    polygon.vertices.insert(polygon.vertices.end(), ring.begin(), ring.end());
    ring_sizes.push_back(static_cast<std::uint32_t>(ring.size()));
    polygon.ring_starts.push_back(
        static_cast<std::uint32_t>(polygon.vertices.size()));
  }
  return polygon;
}

}  // namespace loft_detail

inline Result<Brep> loft_between(const Plane3& start_plane,
                                 const Polygon2d& start_profile,
                                 const Plane3& end_plane,
                                 const Polygon2d& end_profile, double tolerance) {
  if (!std::isfinite(tolerance) || !(tolerance > 0.0)) {
    return Error{Errc::tolerance_violation,
                 "loft_between: tolerance must be finite and positive"};
  }

  const Result<PlaneFrame> start_frame_result = make_plane_frame(start_plane);
  if (!start_frame_result) return start_frame_result.error();
  const Result<PlaneFrame> end_frame_result = make_plane_frame(end_plane);
  if (!end_frame_result) return end_frame_result.error();
  const PlaneFrame& start_frame = start_frame_result.value();
  const PlaneFrame& end_frame = end_frame_result.value();

  if (std::fabs(dot(start_frame.normal, end_frame.normal) - 1.0) > 1e-12) {
    return Error{Errc::degenerate,
                 "loft_between: section planes must be parallel and co-directed"};
  }
  const Vec3d offset = end_frame.origin - start_frame.origin;
  if (!(std::fabs(dot(offset, start_frame.normal)) > tolerance)) {
    return Error{Errc::degenerate, "loft_between: section planes must be distinct"};
  }

  if (start_profile.ring_count() != end_profile.ring_count()) {
    return Error{Errc::degenerate,
                 "loft_between: section ring structures must match"};
  }
  for (std::uint32_t r = 0; r < start_profile.ring_count(); ++r) {
    if (start_profile.ring(r).size() != end_profile.ring(r).size()) {
      return Error{Errc::degenerate,
                   "loft_between: section ring structures must match"};
    }
  }

  const Errc start_status = validate_polygon2(start_profile);
  if (start_status == Errc::non_finite) {
    return Error{Errc::non_finite, "loft_between: profile coordinates are not finite"};
  }
  const Errc end_status = validate_polygon2(end_profile);
  if (end_status == Errc::non_finite) {
    return Error{Errc::non_finite, "loft_between: profile coordinates are not finite"};
  }

  const Result<std::vector<std::vector<Point2d>>> start_rings =
      loft_detail::normalize_rings(start_profile);
  if (!start_rings) return start_rings.error();
  const Result<std::vector<std::vector<Point2d>>> end_rings =
      loft_detail::normalize_rings(end_profile);
  if (!end_rings) return end_rings.error();

  std::vector<std::uint32_t> ring_sizes;
  const Polygon2d start_certificate_profile =
      loft_detail::concatenate(start_rings.value(), ring_sizes);
  std::vector<std::uint32_t> end_sizes;
  const Polygon2d end_certificate_profile =
      loft_detail::concatenate(end_rings.value(), end_sizes);
  const Triangulation2 certificate = triangulate_polygon2(start_certificate_profile);
  if (!certificate.ok) {
    return Error{Errc::degenerate,
                 "loft_between: profile is not a simple polygon with holes"};
  }
  const Triangulation2 end_certificate = triangulate_polygon2(end_certificate_profile);
  if (!end_certificate.ok) {
    return Error{Errc::degenerate,
                 "loft_between: profile is not a simple polygon with holes"};
  }

  const auto feature_error =
      [&tolerance](const std::vector<std::vector<Point2d>>& rings) -> const char* {
    for (const std::vector<Point2d>& ring : rings) {
      for (std::size_t i = 0; i < ring.size(); ++i) {
        for (std::size_t j = i + 1u; j < ring.size(); ++j) {
          const double dx = ring[i][0] - ring[j][0];
          const double dy = ring[i][1] - ring[j][1];
          if (std::sqrt(dx * dx + dy * dy) <= tolerance) {
            return "loft_between: profile feature is smaller than the tolerance";
          }
        }
      }
    }
    return nullptr;
  };
  if (const char* message = feature_error(start_rings.value())) {
    return Error{Errc::degenerate, message};
  }
  if (const char* message = feature_error(end_rings.value())) {
    return Error{Errc::degenerate, message};
  }

  // A section that twists far enough reverses the profile edges: the bands then
  // cross even though both caps are valid polygons. Rejecting an edge whose
  // direction flips keeps the correspondence honest (the caller still owns which
  // vertex joins which).
  {
    const std::vector<std::vector<Point2d>>& first = start_rings.value();
    const std::vector<std::vector<Point2d>>& second = end_rings.value();
    for (std::size_t r = 0; r < first.size(); ++r) {
      for (std::size_t i = 0; i < first[r].size(); ++i) {
        const std::size_t next = (i + 1u) % first[r].size();
        const double ax = first[r][next][0] - first[r][i][0];
        const double ay = first[r][next][1] - first[r][i][1];
        const double bx = second[r][next][0] - second[r][i][0];
        const double by = second[r][next][1] - second[r][i][1];
        if (ax * bx + ay * by <= 0.0) {
          return Error{Errc::degenerate, "loft_between: the loft self-intersects"};
        }
      }
    }
  }

  // Both sections share the start frame's (u, v) and normal, so vertex i of a
  // ring joins vertex i of the same ring in the other section.
  std::vector<detail::SectionFrame> sections(2);
  sections[0].origin = start_frame.origin;
  sections[1].origin = end_frame.origin;
  for (detail::SectionFrame& section : sections) {
    section.u = start_frame.u;
    section.v = start_frame.v;
    section.normal = start_frame.normal;
  }

  const std::array<Polygon2d, 2> station_profiles{start_certificate_profile,
                                                  end_certificate_profile};
  detail::FacetedMesh mesh =
      detail::faceted_mesh(sections, station_profiles, certificate, end_certificate,
                           ring_sizes);

  if (detail::faceted_self_intersects(mesh.facets, tolerance)) {
    return Error{Errc::degenerate, "loft_between: the loft self-intersects"};
  }

  Result<Brep> assembled = assemble_solid(mesh.faces, tolerance);
  if (!assembled) {
    return Error{Errc::invalid_topology,
                 "loft_between: solid could not be assembled"};
  }
  return assembled;
}

}  // namespace v1
}  // namespace geom
