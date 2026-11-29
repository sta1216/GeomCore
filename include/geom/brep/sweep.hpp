#pragma once

// Sweeps a profile along a NURBS path.
//
// The result is a faceted polyhedron: the path is reduced to a list of stations
// whose chords stay within `facet_tolerance` of the true path, each station gets
// a rotation-minimizing frame, and consecutive frames are joined by two triangles
// per profile edge. The caps keep the profile's polygon-with-holes rings, so the
// solid is watertight, booleanable and measurable by the existing machinery.
//
// `facet_tolerance` is the only facet-size knob: halving it halves the chord
// height and roughly doubles the station count, but never changes the face
// structure of a prism (a straight path always reduces to its two endpoints).
//
// Errors, in check order:
//   - non-finite or non-positive facet tolerance -> Errc::tolerance_violation
//     "sweep_profile: facet tolerance must be finite and positive";
//   - non-finite or non-positive tolerance -> Errc::tolerance_violation
//     "sweep_profile: tolerance must be finite and positive";
//   - path sampling failure -> that error unchanged (see detail/sweep_path.hpp);
//   - validate_polygon2 failure -> its Errc::non_finite or Errc::degenerate;
//   - undefined orientation of any ring -> Errc::degenerate;
//   - consecutive equal points in any normalized ring -> Errc::degenerate;
//   - a profile that triangulate_polygon2 cannot triangulate -> Errc::degenerate
//     "sweep_profile: profile is not a simple polygon with holes";
//   - two distinct profile vertices closer than `tolerance` -> Errc::degenerate
//     "sweep_profile: profile feature is smaller than the tolerance";
//   - assemble_solid failure -> Errc::invalid_topology (the assembler's internal
//     message is not exposed).

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include <geom/brep/assemble.hpp>
#include <geom/brep/detail/faceted_certificate.hpp>
#include <geom/brep/detail/faceted_mesh.hpp>
#include <geom/brep/detail/sweep_path.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/cgeom/triangulate2.hpp>
#include <geom/core/result.hpp>
#include <geom/curves/nurbs_curve.hpp>
#include <geom/primitives/point.hpp>

namespace geom {
inline namespace v1 {

inline Result<Brep> sweep_profile(const NurbsCurve& path, const Polygon2d& profile,
                                  double facet_tolerance, double tolerance) {
  if (!std::isfinite(facet_tolerance) || !(facet_tolerance > 0.0)) {
    return Error{Errc::tolerance_violation,
                 "sweep_profile: facet tolerance must be finite and positive"};
  }
  if (!std::isfinite(tolerance) || !(tolerance > 0.0)) {
    return Error{Errc::tolerance_violation,
                 "sweep_profile: tolerance must be finite and positive"};
  }

  const Result<std::vector<detail::SectionFrame>> sections =
      detail::sweep_sections(path, facet_tolerance, tolerance);
  if (!sections) return sections.error();

  const Errc profile_status = validate_polygon2(profile);
  if (profile_status == Errc::non_finite) {
    return Error{Errc::non_finite, "sweep_profile: profile coordinates are not finite"};
  }
  if (profile_status != Errc::none) {
    return Error{Errc::degenerate, "sweep_profile: profile is degenerate"};
  }

  std::vector<std::vector<Point2d>> rings;
  rings.reserve(profile.ring_count());
  for (std::uint32_t r = 0; r < profile.ring_count(); ++r) {
    const std::span<const Point2d> source = profile.ring(r);
    const int orientation = ring_orientation2(source);
    if (orientation == 0) {
      return Error{Errc::degenerate, "sweep_profile: profile ring is degenerate"};
    }
    const bool wants_ccw = r == 0u;
    std::vector<Point2d> ring;
    ring.reserve(source.size());
    if ((orientation > 0) == wants_ccw) {
      ring.assign(source.begin(), source.end());
    } else {
      ring.assign(source.rbegin(), source.rend());
    }
    rings.push_back(std::move(ring));
  }

  const auto same_point = [](const Point2d& first, const Point2d& second) noexcept {
    return first[0] == second[0] && first[1] == second[1];
  };
  for (const std::vector<Point2d>& ring : rings) {
    for (std::size_t i = 0; i < ring.size(); ++i) {
      if (same_point(ring[i], ring[(i + 1u) % ring.size()])) {
        return Error{Errc::degenerate,
                     "sweep_profile: profile ring has a repeated vertex"};
      }
    }
  }

  // Certificate and cap rings: the normalized rings concatenated in order. The
  // triangulation is reused as the caps' hint instead of triangulating twice
  // more (the same trick as extrude_profile).
  Polygon2d certificate_profile;
  std::vector<std::uint32_t> ring_sizes;
  ring_sizes.reserve(rings.size());
  certificate_profile.ring_starts.reserve(rings.size() + 1u);
  certificate_profile.ring_starts.push_back(0u);
  for (const std::vector<Point2d>& ring : rings) {
    certificate_profile.vertices.insert(certificate_profile.vertices.end(),
                                        ring.begin(), ring.end());
    ring_sizes.push_back(static_cast<std::uint32_t>(ring.size()));
    certificate_profile.ring_starts.push_back(
        static_cast<std::uint32_t>(certificate_profile.vertices.size()));
  }
  const Triangulation2 certificate = triangulate_polygon2(certificate_profile);
  if (!certificate.ok) {
    return Error{Errc::degenerate,
                 "sweep_profile: profile is not a simple polygon with holes"};
  }

  // A profile feature (the closest pair of distinct vertices, adjacent or not)
  // smaller than the assembly tolerance would weld the cap and the band into the
  // same vertex. The certificate runs first so a ring that touches itself is
  // reported as non-simple rather than as a zero-size feature.
  for (const std::vector<Point2d>& first_ring : rings) {
    for (std::size_t i = 0; i < first_ring.size(); ++i) {
      for (std::size_t j = i + 1u; j < first_ring.size(); ++j) {
        const double dx = first_ring[i][0] - first_ring[j][0];
        const double dy = first_ring[i][1] - first_ring[j][1];
        if (std::sqrt(dx * dx + dy * dy) <= tolerance) {
          return Error{Errc::degenerate,
                       "sweep_profile: profile feature is smaller than the tolerance"};
        }
      }
    }
  }

  detail::FacetedMesh mesh = detail::faceted_mesh(
      sections.value(), certificate_profile, certificate, ring_sizes);

  if (detail::faceted_self_intersects(mesh.facets, tolerance)) {
    return Error{Errc::degenerate, "sweep_profile: the sweep self-intersects"};
  }

  Result<Brep> assembled = assemble_solid(mesh.faces, tolerance);
  if (!assembled) {
    return Error{Errc::invalid_topology,
                 "sweep_profile: solid could not be assembled"};
  }
  return assembled;
}

}  // namespace v1
}  // namespace geom
