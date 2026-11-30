#include <doctest/doctest.h>

#include <geom/brep/assemble_curved.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/validate.hpp>
#include <geom/core/error.hpp>
#include <geom/core/result.hpp>
#include <geom/curves/nurbs_curve.hpp>
#include <geom/primitives/point.hpp>

#include <cmath>
#include <cstddef>
#include <optional>
#include <string_view>
#include <variant>
#include <vector>

#include "../support/nurbs_patch_fixtures.hpp"

namespace {

using geom::Brep;
using geom::CurvedAssembledFace;
using geom::NurbsCurve;
using geom::Point3d;

constexpr double kTolerance = 1e-9;

double distance(const Point3d& a, const Point3d& b) {
  const double dx = a[0] - b[0];
  const double dy = a[1] - b[1];
  const double dz = a[2] - b[2];
  return std::sqrt(dx * dx + dy * dy + dz * dz);
}

// The bowed A -> B edge both pillow faces carry, rebuilt from the same inputs so
// the assertions compare the stored edge against the caller's own curve.
NurbsCurve pillow_edge_curve() {
  return nurbs_fixtures::bowed_edge_curve(Point3d{0.0, 0.0, 0.0},
                                          Point3d{1.0, -1.0, 0.0},
                                          Point3d{2.0, 0.0, 0.0});
}

// The one quadratic edge of the pillow, or null when there is none.
const NurbsCurve* find_quadratic_edge(const Brep& brep, const geom::Edge** edge) {
  const NurbsCurve expected = pillow_edge_curve();
  for (const geom::EdgeId id : brep.edge_ids()) {
    const geom::Edge& candidate = brep.edge(id);
    const geom::CurveGeometry& geometry = brep.geometry().curves[candidate.curve];
    if (!std::holds_alternative<NurbsCurve>(geometry)) continue;
    const NurbsCurve& curve = std::get<NurbsCurve>(geometry);
    if (curve.degree() != expected.degree()) continue;
    *edge = &candidate;
    return &curve;
  }
  *edge = nullptr;
  return nullptr;
}

}  // namespace

TEST_CASE("nurbs edge solid: a shared NURBS edge assembles and validates") {
  const geom::Result<Brep> solid = nurbs_fixtures::nurbs_edge_pillow();
  REQUIRE(solid.has_value());
  CHECK(solid.value().vertex_count() == 3u);
  CHECK(solid.value().edge_count() == 3u);
  CHECK(solid.value().face_count() == 2u);
  CHECK(geom::validate_topology(solid.value()).ok());
}

TEST_CASE("nurbs edge solid: the shared edge stores the caller's spline, not its chord") {
  const geom::Result<Brep> solid = nurbs_fixtures::nurbs_edge_pillow();
  REQUIRE(solid.has_value());
  const Brep& brep = solid.value();
  const NurbsCurve expected = pillow_edge_curve();
  REQUIRE(expected.is_valid());

  // Straight edges are degree-1 polyline NURBS too, so the curved edge is the
  // one whose degree matches the caller's quadratic curve.
  const geom::Edge* stored_edge = nullptr;
  const NurbsCurve* stored = find_quadratic_edge(brep, &stored_edge);
  REQUIRE(stored != nullptr);
  REQUIRE(stored_edge != nullptr);
  const double t0 = stored_edge->t0;
  const double t1 = stored_edge->t1;
  CHECK(stored->is_valid());
  CHECK(stored->control_count() == expected.control_count());
  CHECK(t0 == expected.domain().first);
  CHECK(t1 == expected.domain().second);

  // Edge geometry runs from v0 to v1, so its ends sit on the bounding vertices.
  CHECK(distance(stored->eval(t0), brep.vertex(stored_edge->v0).point) <= kTolerance);
  CHECK(distance(stored->eval(t1), brep.vertex(stored_edge->v1).point) <= kTolerance);
  CHECK(distance(stored->eval(t0), Point3d{0.0, 0.0, 0.0}) <= kTolerance);
  CHECK(distance(stored->eval(t1), Point3d{2.0, 0.0, 0.0}) <= kTolerance);

  // The edge is parameterised by the curve's own domain, so this is exactly the
  // caller's eval(0.5); the chord's midpoint is (1, 0, 0) and cannot match it.
  const Point3d stored_middle = stored->eval(0.5 * (t0 + t1));
  const Point3d expected_middle = expected.eval(0.5);
  CHECK(std::abs(stored_middle[0] - expected_middle[0]) <= kTolerance);
  CHECK(std::abs(stored_middle[1] - expected_middle[1]) <= kTolerance);
  CHECK(std::abs(stored_middle[2] - expected_middle[2]) <= kTolerance);
  CHECK(std::abs(expected_middle[1] + 0.5) <= kTolerance);
}

TEST_CASE("nurbs edge solid: an edge first walked backwards still runs from v0 to v1") {
  // The A -> C -> B face comes first, so the first use walks B -> A even though
  // its payload stores the A -> B curve. The stored edge must be the reversed
  // curve, or its pcurve would start at the wrong vertex.
  const geom::Result<Brep> solid = nurbs_fixtures::nurbs_edge_pillow(true);
  REQUIRE(solid.has_value());
  const Brep& brep = solid.value();

  const geom::Edge* stored_edge = nullptr;
  const NurbsCurve* stored = find_quadratic_edge(brep, &stored_edge);
  REQUIRE(stored != nullptr);
  REQUIRE(stored_edge != nullptr);
  CHECK(distance(stored->eval(stored_edge->t0), Point3d{2.0, 0.0, 0.0}) <= kTolerance);
  CHECK(distance(stored->eval(stored_edge->t1), Point3d{0.0, 0.0, 0.0}) <= kTolerance);
  CHECK(distance(stored->eval(stored_edge->t0), brep.vertex(stored_edge->v0).point) <=
        kTolerance);
  CHECK(distance(stored->eval(stored_edge->t1), brep.vertex(stored_edge->v1).point) <=
        kTolerance);
  const double middle = 0.5 * (stored_edge->t0 + stored_edge->t1);
  CHECK(std::abs(stored->eval(middle)[1] + 0.5) <= kTolerance);
}

TEST_CASE("nurbs edge solid: a reversed copy of the shared curve is accepted") {
  std::vector<CurvedAssembledFace> faces = nurbs_fixtures::nurbs_edge_pillow_faces();
  REQUIRE(faces.size() == 2u);
  REQUIRE(faces[1].curve_spans.size() == 1u);
  REQUIRE(faces[1].curve_spans[0].size() == 3u);
  std::optional<NurbsCurve>& span = faces[1].curve_spans[0][2];
  REQUIRE(span.has_value());
  REQUIRE(span->is_valid());
  // The same spline, handed over the way the face walks it.
  span = span->reversed();

  const geom::Result<Brep> solid = geom::assemble_curved_solid(faces, kTolerance);
  REQUIRE(solid.has_value());
  CHECK(geom::validate_topology(solid.value()).ok());
}

TEST_CASE("nurbs edge solid: different curves on a shared edge are rejected") {
  std::vector<CurvedAssembledFace> faces = nurbs_fixtures::nurbs_edge_pillow_faces();
  REQUIRE(faces.size() == 2u);
  // The second face carries the bowed curve on segment 2 (B -> A). Give it a
  // curve whose middle control point sits 1e-3 away while its endpoints stay
  // put, so the two faces still weld the same vertices and meet on the same
  // edge key; only the curve comparison can tell them apart.
  REQUIRE(faces[1].curve_spans.size() == 1u);
  REQUIRE(faces[1].curve_spans[0].size() == 3u);
  std::optional<NurbsCurve>& span = faces[1].curve_spans[0][2];
  REQUIRE(span.has_value());
  span = nurbs_fixtures::bowed_edge_curve(Point3d{0.0, 0.0, 0.0},
                                          Point3d{1.0, -0.999, 0.0},
                                          Point3d{2.0, 0.0, 0.0});

  const geom::Result<Brep> solid = geom::assemble_curved_solid(faces, kTolerance);
  REQUIRE_FALSE(solid.has_value());
  CHECK(solid.error().code == geom::Errc::invalid_topology);
  CHECK(std::string_view(solid.error().message) ==
        "assemble_curved_solid: shared edge curve mismatch");
}
