#include <doctest/doctest.h>

#include <cmath>
#include <limits>

#include <geom/core/error.hpp>
#include <geom/curves/nurbs_curve.hpp>
#include <geom/curves/nurbs_curve_segment.hpp>

namespace {

using geom::Errc;
using geom::NurbsCurve;
using geom::Point3d;

// The quarter circle of radius 2 in the z = 0 plane, from (2, 0, 0) to (0, 2, 0).
NurbsCurve quarter_arc() {
  const double w = std::sqrt(2.0) / 2.0;
  return NurbsCurve(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                    {{2.0, 0.0, 0.0}, {2.0, 2.0, 0.0}, {0.0, 2.0, 0.0}}, {1.0, w, 1.0});
}

// A polyline through (0,0,0), (1,1,0), (2,0,0) with a knot at its corner.
NurbsCurve polyline() {
  return NurbsCurve(1, {0.0, 0.0, 0.5, 1.0, 1.0},
                    {{0.0, 0.0, 0.0}, {1.0, 1.0, 0.0}, {2.0, 0.0, 0.0}}, {1.0, 1.0, 1.0});
}

double distance(const Point3d& a, const Point3d& b) {
  return std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) +
                   (a[2] - b[2]) * (a[2] - b[2]));
}

void check_agrees(const NurbsCurve& segment, const NurbsCurve& original, double t0, double t1) {
  for (int i = 0; i <= 8; ++i) {
    const double t = t0 + (t1 - t0) * static_cast<double>(i) / 8.0;
    CHECK(distance(segment.eval(t), original.eval(t)) <= 1e-12);
  }
}

}  // namespace

TEST_CASE("nurbs_curve_segment extracts an inner segment of a circular arc") {
  const NurbsCurve arc = quarter_arc();
  const auto segment = geom::nurbs_curve_segment(arc, 0.3, 0.8);
  REQUIRE(segment.has_value());
  CHECK(segment.value().is_valid());
  CHECK(segment.value().degree() == arc.degree());
  check_agrees(segment.value(), arc, 0.3, 0.8);
}

TEST_CASE("nurbs_curve_segment touches both ends of the domain") {
  const NurbsCurve arc = quarter_arc();
  const auto front = geom::nurbs_curve_segment(arc, 0.0, 0.5);
  const auto back = geom::nurbs_curve_segment(arc, 0.4, 1.0);
  REQUIRE(front.has_value());
  REQUIRE(back.has_value());
  check_agrees(front.value(), arc, 0.0, 0.5);
  check_agrees(back.value(), arc, 0.4, 1.0);
}

TEST_CASE("nurbs_curve_segment keeps a polyline's corner exactly") {
  const NurbsCurve poly = polyline();
  const auto segment = geom::nurbs_curve_segment(poly, 0.25, 0.75);
  REQUIRE(segment.has_value());
  CHECK(distance(segment.value().eval(0.5), poly.eval(0.5)) <= 1e-12);
  check_agrees(segment.value(), poly, 0.25, 0.75);
}

TEST_CASE("nurbs_curve_segment of the whole domain is the same curve") {
  const NurbsCurve arc = quarter_arc();
  const auto segment = geom::nurbs_curve_segment(arc, 0.0, 1.0);
  REQUIRE(segment.has_value());
  CHECK(segment.value().degree() == arc.degree());
  CHECK(segment.value().control_points().size() == arc.control_points().size());
  check_agrees(segment.value(), arc, 0.0, 1.0);
}

TEST_CASE("nurbs_curve_segment_reversed traverses the same segment backwards") {
  const NurbsCurve arc = quarter_arc();
  const auto reversed = geom::nurbs_curve_segment_reversed(arc, 0.2, 0.9);
  REQUIRE(reversed.has_value());
  CHECK(reversed.value().is_valid());
  for (int i = 0; i <= 8; ++i) {
    const double t = 0.2 + 0.7 * static_cast<double>(i) / 8.0;
    CHECK(distance(reversed.value().eval(t), arc.eval(1.1 - t)) <= 1e-12);
  }
}

TEST_CASE("nurbs_curve_segment validates its arguments") {
  const NurbsCurve arc = quarter_arc();
  CHECK(geom::nurbs_curve_segment(arc, 0.5, 0.5).error().code == Errc::index_out_of_range);
  CHECK(geom::nurbs_curve_segment(arc, 0.6, 0.2).error().code == Errc::index_out_of_range);
  CHECK(geom::nurbs_curve_segment(arc, -0.1, 0.5).error().code == Errc::index_out_of_range);
  CHECK(geom::nurbs_curve_segment(arc, 0.5, 1.1).error().code == Errc::index_out_of_range);
  const NurbsCurve invalid(0, {0.0, 0.0}, {{0.0, 0.0, 0.0}}, {1.0});
  CHECK(geom::nurbs_curve_segment(invalid, 0.0, 1.0).error().code == Errc::degenerate);
}
