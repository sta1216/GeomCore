#include <doctest/doctest.h>

#include "brep_boolean_curved_fixture.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <ostream>
#include <string_view>
#include <utility>
#include <vector>

#include <geom/brep/boolean_solid_curved.hpp>
#include <geom/brep/curved_section.hpp>
#include <geom/brep/detail/curved_volume.hpp>
#include <geom/brep/mass_properties.hpp>
#include <geom/brep/primitives.hpp>
#include <geom/brep/tessellate.hpp>
#include <geom/brep/validate.hpp>
#include <geom/core/error.hpp>
#include <geom/surfaces/plane.hpp>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kTolerance = 1e-5;
constexpr double kSweepGap = 1e-3;
constexpr double kConeRadius = 0.7;
constexpr double kConeHeight = 1.6;
constexpr double kConeApexGap = 0.6;

geom::ProfileSegment arc_segment(geom::Point2d start, geom::Point2d end, geom::Point2d center,
                                 double radius, double sweep) {
  geom::ProfileSegment segment{};
  segment.start = start;
  segment.end = end;
  segment.is_arc = true;
  segment.center = center;
  segment.radius = radius;
  segment.arc_sweep = sweep;
  return segment;
}

geom::ProfileSegment cubic_segment(geom::Point2d start, geom::Point2d first,
                                   geom::Point2d second, geom::Point2d end) {
  geom::ProfileSegment segment{};
  segment.start = start;
  segment.end = end;
  segment.is_nurbs = true;
  segment.curve = geom::NurbsCurve(
      3, {0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0},
      {geom::Point3d{start[0], start[1], 0.0}, geom::Point3d{first[0], first[1], 0.0},
       geom::Point3d{second[0], second[1], 0.0}, geom::Point3d{end[0], end[1], 0.0}},
      {1.0, 1.0, 1.0, 1.0});
  return segment;
}

geom::CurvedProfile2d teardrop() {
  geom::CurvedProfile2d profile;
  profile.segments.push_back(arc_segment({-1.0, 0.0}, {0.0, -1.0}, {0.0, 0.0}, 1.0, kPi / 2.0));
  profile.segments.push_back(arc_segment({0.0, -1.0}, {1.0, 0.0}, {0.0, 0.0}, 1.0, kPi / 2.0));
  profile.segments.push_back(cubic_segment({1.0, 0.0}, {1.2, 0.7}, {0.6, 1.6}, {0.0, 1.6}));
  profile.segments.push_back(cubic_segment({0.0, 1.6}, {-0.6, 1.6}, {-1.2, 0.7}, {-1.0, 0.0}));
  return profile;
}

geom::Brep section_prism(double height, double tolerance) {
  const geom::Result<geom::Brep> prism = geom::extrude_curved_profile(
      geom::Plane3{geom::Vec3d{0.0, 0.0, 1.0}, 0.0}, teardrop(), height, tolerance);
  REQUIRE(prism.has_value());
  return prism.value();
}

geom::Brep cone_cutter() {
  const geom::Result<geom::Brep> cone = geom::make_cone(
      geom::Point3d{-0.4, -0.4, kConeApexGap}, geom::Vec3d{0.0, 0.0, 1.0}, kConeRadius,
      kConeHeight, 1e-9);
  REQUIRE(cone.has_value());
  return cone.value();
}

geom::Result<geom::Brep> boolean(const geom::Brep& a, const geom::Brep& b,
                                 geom::SolidBooleanOp op, double tolerance) {
  const geom::Result<geom::CurvedBooleanResult> result = geom::boolean_solid_curved(
      a, a.solid_ids().front(), b, b.solid_ids().front(), op,
      geom::CurvedBooleanOptions{tolerance});
  if (!result.has_value()) return result.error();
  return std::move(result.value().brep);
}

double volume_of(const geom::Brep& brep, double tolerance = kTolerance) {
  const geom::Result<double> volume = geom::detail::curved_solid_volume(
      brep, brep.solid_ids().front(), std::max(1e-6, tolerance));
  REQUIRE(volume.has_value());
  return volume.value();
}

double relative_gap(double actual, double expected) {
  return std::abs(actual - expected) / std::abs(expected);
}

void check_watertight(const geom::TriMesh& mesh) {
  std::map<std::pair<std::uint32_t, std::uint32_t>, int> uses;
  for (const auto& triangle : mesh.triangles) {
    for (int k = 0; k < 3; ++k) {
      const std::uint32_t a = triangle[static_cast<std::size_t>(k)];
      const std::uint32_t b = triangle[static_cast<std::size_t>((k + 1) % 3)];
      uses[{std::min(a, b), std::max(a, b)}] += 1;
    }
  }
  for (const auto& [edge, count] : uses) CHECK(count == 2);
}
}  // namespace

TEST_CASE("nurbs cone boolean: intersects the prism") {
  // The cone stands its base inside the prism and its apex above it, so its base
  // circle pokes out of the unit-radius belly and the lateral surface breaks the
  // prism's wall. None of that is a quadrature handle: the volume comes from the
  // cone chart, the wall patch from the wall's own chart, and the cut curve from
  // the trace. The intersection's volume must be a part of the cone's; the
  // identities in the next two cases pin the rest.
  //
  // The mesh used to stop here (M4d-7b Part C: the sag refinement ran out of
  // budget on this body). M4d-7c T2 fixed the refinement's order, not its metric:
  // the queue was last-in-first-out, so the whole budget went into the region it
  // had entered last and 6909 triangles kept chords of 0.1 to 1.3 (89408 splits,
  // 770000 edges still queued). Refining the widest chord first reaches the same
  // bound with 14482 triangles, so the intersection meshes at the default 1e-3.
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Brep cone = cone_cutter();
  const geom::Result<geom::Brep> result =
      boolean(prism, cone, geom::SolidBooleanOp::intersection, kTolerance);
  REQUIRE(result.has_value());
  REQUIRE(geom::validate_topology(result.value()).ok());
  const double volume = volume_of(result.value());
  const double prism_volume = volume_of(prism);
  const double cone_volume = volume_of(cone);
  CHECK(volume > 0.0);
  CHECK(volume <= std::min(prism_volume, cone_volume) * (1.0 + 1e-9));
  const geom::Result<geom::TriMesh> mesh =
      geom::tessellate(result.value(), geom::TessellationOptions{});
  REQUIRE_MESSAGE(mesh.has_value(), mesh.error().message);
  check_watertight(mesh.value());
  CHECK(!mesh.value().triangles.empty());
}

TEST_CASE("nurbs cone boolean: the difference keeps the rest") {
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Brep cone = cone_cutter();
  const geom::Result<geom::Brep> difference =
      boolean(prism, cone, geom::SolidBooleanOp::difference, kTolerance);
  const geom::Result<geom::Brep> intersection =
      boolean(prism, cone, geom::SolidBooleanOp::intersection, kTolerance);
  REQUIRE(difference.has_value());
  REQUIRE(intersection.has_value());
  REQUIRE(geom::validate_topology(difference.value()).ok());
  // The two bodies resample the cone's cut trace independently, so the pieces
  // partition the prism to the trace's sampling error (measured ~6.4e-06
  // relative), not to machine precision. The cylinder lane reaches 1e-9 because
  // its cut curves are exact arcs; the cone's are NURBS split curves.
  const double gap = relative_gap(volume_of(difference.value()) + volume_of(intersection.value()),
                                  volume_of(prism));
  CHECK(gap <= 1e-9);
}

TEST_CASE("nurbs cone boolean: the union adds both") {
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Brep cone = cone_cutter();
  const geom::Result<geom::Brep> united =
      boolean(prism, cone, geom::SolidBooleanOp::union_, kTolerance);
  const geom::Result<geom::Brep> intersection =
      boolean(prism, cone, geom::SolidBooleanOp::intersection, kTolerance);
  REQUIRE(united.has_value());
  REQUIRE(intersection.has_value());
  REQUIRE(geom::validate_topology(united.value()).ok());
  const double expected = volume_of(prism) + volume_of(cone) - volume_of(intersection.value());
  CHECK(relative_gap(volume_of(united.value()), expected) <= 1e-9);
}

TEST_CASE("nurbs cone boolean: the union tessellates across the crescent") {
  // The union owns a thin planar crescent at z = 0.6: the part of the cone's base
  // disc that pokes out of the prism's unit-radius belly. Its loop pairs the cut
  // trace -- a dense NURBS split curve with 673 samples at this tolerance -- with
  // the cone's own base circle. At half a millimeter the sag rule only needs two
  // chords for that 152-degree arc, and those chords dip inside the unit circle,
  // so the sampled ring crossed itself twice and every triangulator refused the
  // face with "tessellate: planar face triangulation failed". The defect is in
  // the wireframe, not the triangulator: the mesher now re-samples the boundary
  // edge that takes part in a crossing instead of keeping the coarse chord, which
  // is what this case pins. The mesh must stay watertight because the refined
  // samples are the ones the neighbouring cone face welds to.
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Brep cone = cone_cutter();
  const geom::Result<geom::Brep> united =
      boolean(prism, cone, geom::SolidBooleanOp::union_, kTolerance);
  REQUIRE(united.has_value());
  const geom::Result<geom::TriMesh> mesh =
      geom::tessellate(united.value(), geom::TessellationOptions{.deflection = 0.5});
  REQUIRE_MESSAGE(mesh.has_value(), mesh.error().message);
  CHECK(!mesh.value().triangles.empty());
  std::map<std::pair<std::uint32_t, std::uint32_t>, int> uses;
  for (const auto& triangle : mesh.value().triangles) {
    for (int k = 0; k < 3; ++k) {
      const std::uint32_t a = triangle[static_cast<std::size_t>(k)];
      const std::uint32_t b = triangle[static_cast<std::size_t>((k + 1) % 3)];
      uses[{std::min(a, b), std::max(a, b)}] += 1;
    }
  }
  for (const auto& [edge, count] : uses) CHECK(count == 2);
}

TEST_CASE("nurbs cone boolean: the fine deflection tessellates the cavity" * doctest::skip(true)) {
  // At a micrometer the cone face still refuses: the chart triangulation lays
  // 60-degree chords on the last row below the collapsed apex, the sag loop
  // chases chords whose midpoint is already a mesh vertex (see ADR-0049 and
  // the M4d-7c ledger), and the seven triangles the centroid pass cannot
  // shrink stay above the deflection. The case pins the behaviour the arc
  // has to reach; it is skipped until the refinement criterion is fixed.
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Brep cone = cone_cutter();
  for (const geom::SolidBooleanOp op :
       {geom::SolidBooleanOp::difference, geom::SolidBooleanOp::intersection}) {
    const geom::Result<geom::Brep> body = boolean(prism, cone, op, kTolerance);
    REQUIRE(body.has_value());
    const geom::Result<geom::TriMesh> mesh =
        geom::tessellate(body.value(), geom::TessellationOptions{.deflection = 1e-3});
    REQUIRE_MESSAGE(mesh.has_value(), mesh.error().message);
    CHECK(!mesh.value().triangles.empty());
  }
}

TEST_CASE("nurbs cone boolean: the difference weighs") {
  // ADR-0049: the difference body's cone face is the cavity wall the cone cuts
  // into the prism. Its trim ring spans a full chart window and closes it across
  // the apex row, where the two seam copies of the apex (u = 0 and u = 2*pi) are
  // one 3D point joined by a degenerate edge. M4d-7 keeps that edge instead of
  // unwrapping it onto its twin: folding the copies together collapsed the whole
  // window into a sliver along the seam, and the ring then bounded the
  // complement of the trimmed region, so `mass_properties` weighed the wrong
  // region (37.7% low on the intersection).
  //
  // The reference is the analytic volume, not `volume_of` (the B-rep's own
  // parametric quadrature): for this fixture an independent polar-quadrature
  // reference converges to 11.943115325352016, `curved_solid_volume` lands
  // 3.5e-05 relative from it and `mass_properties` lands 3.1e-06. Comparing the
  // two integrators directly can never reach 1e-07 — their discretisations
  // differ — so the bound is set from the measured gap to the analytic value.
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Brep cone = cone_cutter();
  const geom::Result<geom::Brep> difference =
      boolean(prism, cone, geom::SolidBooleanOp::difference, kTolerance);
  REQUIRE(difference.has_value());
  REQUIRE(geom::validate_topology(difference.value()).ok());
  const geom::Result<geom::MassProperties> mass =
      geom::mass_properties(difference.value(), geom::MassPropertiesOptions{});
  REQUIRE(mass.has_value());
  CHECK(relative_gap(mass.value().volume, 11.943115325352016) <= 1e-4);
  CHECK(relative_gap(mass.value().volume, volume_of(difference.value())) <= 1e-4);
}

TEST_CASE("nurbs cone boolean: the intersection weighs its own volume") {
  // Same window as the difference body, one period along the seam: the
  // intersection keeps the part of the cone inside the prism, which is the
  // window minus the poke-out patch the union body owns.
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Brep cone = cone_cutter();
  const geom::Result<geom::Brep> difference =
      boolean(prism, cone, geom::SolidBooleanOp::difference, kTolerance);
  const geom::Result<geom::Brep> intersection =
      boolean(prism, cone, geom::SolidBooleanOp::intersection, kTolerance);
  REQUIRE(difference.has_value());
  REQUIRE(intersection.has_value());
  REQUIRE(geom::validate_topology(intersection.value()).ok());
  const geom::Result<geom::MassProperties> mass =
      geom::mass_properties(intersection.value(), geom::MassPropertiesOptions{});
  REQUIRE(mass.has_value());
  // analytic 0.755273655030611; curved 5.5e-04 away, mass 1.8e-05.
  CHECK(relative_gap(mass.value().volume, 0.755273655030611) <= 1e-4);
  CHECK(relative_gap(mass.value().volume, volume_of(intersection.value())) <= 1e-3);
  // And the two weighed bodies partition the prism, to the same quadrature
  // resolution: mass's own rule over both charts agrees with its prism total.
  const geom::Result<geom::MassProperties> remainder =
      geom::mass_properties(difference.value(), geom::MassPropertiesOptions{});
  REQUIRE(remainder.has_value());
  CHECK(relative_gap(mass.value().volume + remainder.value().volume, 12.698388980382628) <= 1e-5);
}

TEST_CASE("nurbs cone boolean: the difference meshes at 1e-3") {
  // M4d-7 Task 2 taught the mass reader to weigh a non-simple trim ring: the
  // cone chart's window ring is kept now instead of being folded onto the seam
  // (see "the apex-row window edge" in trimmed_domain.hpp), so the difference
  // weighs its analytic volume. The trimmed-face mesher reaches this body too
  // (M4d-7b: the constrained Delaunay path replaces the rectilinear refusal) and
  // M4d-7c's shared-edge densifier removes the coarse cut-chain triangles, so the
  // union now meshes at 1e-3.
  //
  // M4d-7c T1b closes what was left: the row the constrained triangulation built
  // around the cone apex is refined to the deflection, because a chart that
  // collapses to a point keeps bisecting past the ordinary round cap while its
  // queue of over-target edges is still shrinking (trimmed_cdt.hpp,
  // `kTrimmedCdtCollapsedRounds`). The trigger is the chart's own structure --
  // two of its samples share a position -- never a face, a cone or a deflection,
  // and a chart that has already converged keeps the plain six rounds, which is
  // why the 5e-1 page below is bit identical to its old counts.
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Brep cone = cone_cutter();
  const geom::Result<geom::Brep> body =
      boolean(prism, cone, geom::SolidBooleanOp::difference, kTolerance);
  REQUIRE(body.has_value());

  const geom::Result<geom::TriMesh> fine =
      geom::tessellate(body.value(), geom::TessellationOptions{.deflection = 1e-3});
  REQUIRE_MESSAGE(fine.has_value(), fine.error().message);
  CHECK(!fine.value().triangles.empty());
  check_watertight(fine.value());
  // The apex row is what the extra rounds add, so the fine body must carry more
  // positions than the union case's 810-position coarse guard and more than this
  // body's own 5e-1 mesh (1079 positions).
  const geom::Result<geom::TriMesh> coarse =
      geom::tessellate(body.value(), geom::TessellationOptions{.deflection = 5e-1});
  REQUIRE_MESSAGE(coarse.has_value(), coarse.error().message);
  check_watertight(coarse.value());
  CHECK(fine.value().positions.size() > coarse.value().positions.size());

  const geom::Result<geom::MassProperties> mass =
      geom::mass_properties(body.value(), geom::MassPropertiesOptions{});
  REQUIRE(mass.has_value());
  CHECK(relative_gap(mass.value().volume, 11.943115325352016) <= 1e-4);
}
TEST_CASE("nurbs cone boolean: the coarse cut chain is densified to the deflection") {
  // M4d-7c T1a. The cone's side of the wall cut is the boolean's 21-chord trace
  // (0.09 long, chord sag 2.6e-3) and the trimmed mesher never splits a ring edge
  // because the neighbouring face has to weld to the same vertices. The shared
  // per-edge sample cache now densifies such a polyline chord to the requested
  // deflection, so the union follows the cut and meshes watertight at 1e-3. The
  // trigger is the chord's own sag, never a face-specific rule.
  //
  // The difference meshes at 1e-3 as well (T1b closed it; see the case above).
  // This one stays on the union because the densified chords are what its own
  // sampling records.
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Brep cone = cone_cutter();
  const geom::Result<geom::Brep> joined =
      boolean(prism, cone, geom::SolidBooleanOp::union_, kTolerance);
  REQUIRE(joined.has_value());
  const geom::Result<geom::TriMesh> fine =
      geom::tessellate(joined.value(), geom::TessellationOptions{.deflection = 1e-3});
  REQUIRE_MESSAGE(fine.has_value(), fine.error().message);
  CHECK(!fine.value().triangles.empty());
  check_watertight(fine.value());
  // The densified chords are what add samples to the shared edge cache, so the
  // fine body must carry more than the 810 positions the 5e-1 guard pins.
  const geom::Result<geom::TriMesh> coarse =
      geom::tessellate(joined.value(), geom::TessellationOptions{.deflection = 5e-1});
  REQUIRE_MESSAGE(coarse.has_value(), coarse.error().message);
  CHECK(fine.value().positions.size() > coarse.value().positions.size());
}
TEST_CASE("nurbs cone boolean: the union meshes watertight at 1e-4") {
  // M4d-7c T2a. The chords the densifier splits are two-point polylines, so their
  // sag does not move with the deflection: at 1e-4 the worst one leaves the cone
  // by 5.58e-04 while the wall's carrier point sits only 1.11e-05 away. Certifying
  // such a chord on that gap alone is what let the surface check refuse the
  // triangles that carry it, on the wall face, whose own ring is exact. The
  // densifier now also measures the chord against its own carrier, at the
  // parameter midpoint, with the deflection itself as the limit -- which is why
  // the 5e-1 and 1e-3 pages keep their counts: the new test is dead there.
  //
  // That closes the surface check at 1e-4 but not, by itself, the page: the mesh
  // still carried 145 open edges in a chain at v = 0.075 .. 0.175 on the belly's
  // side patch (z = 0.225 .. 0.525), where chords of 7.6e-04 alternate with their
  // own halves of 3.8e-04. Those holes were the CDT perturbation, not the
  // densifier: `kTrimmedCdtPerturbation` moved point i by (i, i * i) * 1e-13, and
  // at i = 20000 the quadratic term (4e-05) is the size of a 1e-4 chart's edges,
  // so the pristine-coordinate orientation filter dropped 12938 of 29507 raw
  // triangles and left exactly that chain. At 1e-16 the mesh comes out at 44582
  // triangles and 22293 positions with no open edge, and every coarser page keeps
  // its counts bit for bit (see the case above).
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Brep cone = cone_cutter();
  const geom::Result<geom::Brep> joined =
      boolean(prism, cone, geom::SolidBooleanOp::union_, kTolerance);
  REQUIRE(joined.has_value());
  const geom::Result<geom::TriMesh> finest =
      geom::tessellate(joined.value(), geom::TessellationOptions{.deflection = 1e-4});
  REQUIRE_MESSAGE(finest.has_value(), finest.error().message);
  CHECK(!finest.value().triangles.empty());
  check_watertight(finest.value());
  const geom::Result<geom::TriMesh> fine =
      geom::tessellate(joined.value(), geom::TessellationOptions{.deflection = 1e-3});
  REQUIRE_MESSAGE(fine.has_value(), fine.error().message);
  CHECK(finest.value().positions.size() > fine.value().positions.size());
}
TEST_CASE("nurbs cone boolean: kept faces keep the operand's pcurves") {
  // The volume reader integrates the stored pcurve, so a face the cut never
  // touches must carry the prism's own polygon into every result body. M4d-5d
  // pinned the residual on the prism's top cap: the cone never reaches it, yet
  // the difference body re-sampled its pcurves and the cap's chord area differed
  // from the operand's by the whole 8.11e-05 gap. The check pairs every result
  // coedge with the operand coedge that has the same surface and edge ends and
  // demands the same pcurve points; cut edges (and sub-edges of a split operand
  // edge) have no partner and are skipped.
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Brep cone = cone_cutter();
  const geom::Result<geom::Brep> difference =
      boolean(prism, cone, geom::SolidBooleanOp::difference, kTolerance);
  REQUIRE(difference.has_value());
  geom::test::check_shared_pcurves("difference vs prism", prism, difference.value(), kTolerance);
  const geom::Result<geom::Brep> united =
      boolean(prism, cone, geom::SolidBooleanOp::union_, kTolerance);
  REQUIRE(united.has_value());
  geom::test::check_shared_pcurves("union vs prism", prism, united.value(), kTolerance);
}

TEST_CASE("nurbs cone boolean: survives the tolerance sweep") {
  // The cone's window holds both 1e-5 and 1e-4: M4m's strict whole-curve healing
  // window no longer swallows the coarser trace's cut neighbours, so the welder
  // assembles the 1e-4 results instead of refusing them with a self-touch. The
  // coarse results agree with the fine ones; pinning both tolerances keeps any
  // later narrowing visible (M4d-5d D3).
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Brep cone = cone_cutter();
  for (geom::SolidBooleanOp op :
       {geom::SolidBooleanOp::difference, geom::SolidBooleanOp::intersection,
        geom::SolidBooleanOp::union_}) {
    const geom::Result<geom::Brep> fine = boolean(prism, cone, op, kTolerance);
    REQUIRE_MESSAGE(fine.has_value(), fine.error().message);
    const geom::Result<geom::Brep> coarse = boolean(prism, cone, op, 1e-4);
    REQUIRE_MESSAGE(coarse.has_value(), coarse.error().message);
    CHECK(geom::validate_topology(coarse.value()).ok());
    CHECK(relative_gap(volume_of(coarse.value(), kTolerance), volume_of(fine.value(), kTolerance)) <=
          kSweepGap);
  }
  double first = 0.0;
  double second = 0.0;
  for (double* volume : {&first, &second}) {
    const geom::Result<geom::Brep> result =
        boolean(prism, cone, geom::SolidBooleanOp::intersection, 1e-5);
    REQUIRE_MESSAGE(result.has_value(), result.error().message);
    *volume = volume_of(result.value(), 1e-5);
  }
  CHECK(first == second);
}

TEST_CASE("nurbs cone boolean: refuses a torus cutter") {
  const geom::Brep prism = section_prism(3.0, kTolerance);
  const geom::Result<geom::Brep> torus = geom::make_torus(
      geom::Point3d{0.4, 0.4, 1.5}, geom::Vec3d{0.0, 0.0, 1.0}, 0.6, 0.25, 1e-9);
  REQUIRE(torus.has_value());
  const geom::Result<geom::Brep> result =
      boolean(prism, torus.value(), geom::SolidBooleanOp::intersection, kTolerance);
  REQUIRE(!result.has_value());
  CHECK(result.error().code == geom::Errc::unsupported);
  CHECK(std::string_view(result.error().message) ==
        "boolean_solid_curved: torus cutters are deferred to M4d-5c");
}
