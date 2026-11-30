#include <doctest/doctest.h>

#include <geom/brep/curved_section.hpp>
#include <geom/brep/detail/curved_volume.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/validate.hpp>
#include <geom/cgeom/curved_profile2.hpp>
#include <geom/core/error.hpp>
#include <geom/core/result.hpp>
#include <geom/primitives/vec.hpp>
#include <geom/surfaces/plane.hpp>

#include <cmath>
#include <cstddef>
#include <string_view>

#include "../support/nurbs_patch_fixtures.hpp"

namespace {

using geom::Brep;
using geom::CurvedProfile2d;
using geom::Plane3;
using geom::Vec3d;

constexpr double kTolerance = 1e-7;
// The measured volume carries the assembler's pcurve chord error, which scales
// with the assembly tolerance (about 1e-7 relative here).
constexpr double kVolumeGap = 1e-6;

Plane3 section_plane(double offset) { return Plane3{Vec3d{0.0, 0.0, 1.0}, offset}; }

double solid_volume(const Brep& brep) {
  const geom::Result<double> volume =
      geom::detail::curved_solid_volume(brep, brep.solid_ids().front(), kTolerance);
  REQUIRE(volume.has_value());
  return volume.value();
}

double relative_gap(double actual, double expected) {
  return std::fabs(actual - expected) / std::fabs(expected);
}

}  // namespace

TEST_CASE("nurbs profile loft: two spline sections keep their volume") {
  const CurvedProfile2d start_profile = nurbs_fixtures::spline_teardrop_profile();
  const CurvedProfile2d end_profile = nurbs_fixtures::scaled_profile(start_profile, 1.5);
  const geom::Result<Brep> solid =
      geom::loft_curved_sections(section_plane(0.0), start_profile, section_plane(2.0),
                                 end_profile, kTolerance);
  REQUIRE(solid.has_value());

  CHECK(geom::validate_topology(solid.value()).ok());
  CHECK(solid.value().face_count() == 6u);

  // Ruled surface between a section and its homothety scaled copy: the frustum
  // volume is A0 * d * (1 + s + s^2) / 3 and its boundary is exactly these
  // patches, so the gap is sampling error only.
  const double expected =
      geom::curved_profile_area(start_profile) * 2.0 * (1.0 + 1.5 + 1.5 * 1.5) / 3.0;
  CHECK(relative_gap(solid_volume(solid.value()), expected) <= kVolumeGap);
}

TEST_CASE("nurbs profile loft: rejects mismatched weights") {
  const CurvedProfile2d start_profile = nurbs_fixtures::spline_teardrop_profile();
  CurvedProfile2d end_profile = nurbs_fixtures::scaled_profile(start_profile, 1.0);
  for (geom::ProfileSegment& segment : end_profile.segments) {
    if (segment.is_nurbs) {
      segment.curve = geom::NurbsCurve(segment.curve.degree(), segment.curve.knots(),
                                       segment.curve.control_points(),
                                       {2.0, 3.0, 2.0, 3.0});
      break;
    }
  }
  const geom::Result<Brep> solid =
      geom::loft_curved_sections(section_plane(0.0), start_profile, section_plane(1.0),
                                 end_profile, kTolerance);
  REQUIRE_FALSE(solid.has_value());
  CHECK(solid.error().code == geom::Errc::unsupported);
  CHECK(std::string_view(solid.error().message) ==
        "loft_curved_sections: section structures must match");
}

TEST_CASE("nurbs profile loft: rejects non-parallel planes") {
  const CurvedProfile2d profile = nurbs_fixtures::spline_teardrop_profile();
  const geom::Result<Brep> solid =
      geom::loft_curved_sections(section_plane(0.0), profile,
                                 Plane3{Vec3d{0.0, 0.2, 1.0}, 2.0}, profile, kTolerance);
  REQUIRE_FALSE(solid.has_value());
  CHECK(solid.error().code == geom::Errc::unsupported);
  CHECK(std::string_view(solid.error().message) ==
        "loft_curved_sections: section planes must be parallel and co-directed");
}

TEST_CASE("nurbs profile loft: rejects coincident sections") {
  const CurvedProfile2d profile = nurbs_fixtures::spline_teardrop_profile();
  const geom::Result<Brep> solid =
      geom::loft_curved_sections(section_plane(0.0), profile, section_plane(0.0),
                                 nurbs_fixtures::scaled_profile(profile, 1.5), kTolerance);
  REQUIRE_FALSE(solid.has_value());
  CHECK(solid.error().code == geom::Errc::degenerate);
  CHECK(std::string_view(solid.error().message) ==
        "loft_curved_sections: section planes must be distinct");
}

TEST_CASE("nurbs profile loft: rejects invalid tolerance") {
  const CurvedProfile2d profile = nurbs_fixtures::spline_teardrop_profile();
  const geom::Result<Brep> solid =
      geom::loft_curved_sections(section_plane(0.0), profile, section_plane(1.0), profile, 0.0);
  REQUIRE_FALSE(solid.has_value());
  CHECK(solid.error().code == geom::Errc::tolerance_violation);
  CHECK(std::string_view(solid.error().message) ==
        "loft_curved_sections: tolerance must be finite and positive");
}
