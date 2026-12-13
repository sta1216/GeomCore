#include <doctest/doctest.h>

#include <cmath>
#include <limits>

#include <geom/core/error.hpp>
#include <geom/curves/nurbs_curve.hpp>
#include <geom/curves/nurbs_distance.hpp>

namespace {

using geom::Errc;
using geom::NurbsCurve;
using geom::Point3d;

// The unit segment from (0, 0, 0) to (1, 0, 0).
NurbsCurve unit_segment() {
  return NurbsCurve(1, {0.0, 0.0, 1.0, 1.0}, {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}}, {1.0, 1.0});
}

// The quarter circle of radius 2 in the z = 0 plane, from (2, 0, 0) to (0, 2, 0).
NurbsCurve quarter_arc() {
  const double w = std::sqrt(2.0) / 2.0;
  return NurbsCurve(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                    {{2.0, 0.0, 0.0}, {2.0, 2.0, 0.0}, {0.0, 2.0, 0.0}}, {1.0, w, 1.0});
}

}  // namespace

TEST_CASE("nurbs_curve_nearest_point finds the foot on a straight segment") {
  const NurbsCurve curve = unit_segment();
  const auto result = geom::nurbs_curve_nearest_point(curve, {0.3, 0.7, 0.0}, 0.0, 1.0, 2.0, 1e-10);
  REQUIRE(result.has_value());
  CHECK(result.value() == doctest::Approx(0.3).epsilon(1e-8));
}

TEST_CASE("nurbs_curve_nearest_point clamps to the end of a segment") {
  const NurbsCurve curve = unit_segment();
  const auto result = geom::nurbs_curve_nearest_point(curve, {5.0, 0.0, 0.0}, 0.0, 1.0, 6.0, 1e-10);
  REQUIRE(result.has_value());
  CHECK(result.value() == doctest::Approx(1.0).epsilon(1e-10));
}

TEST_CASE("nurbs_curve_nearest_point solves a circular arc from its midpoint") {
  const NurbsCurve curve = quarter_arc();
  const auto result = geom::nurbs_curve_nearest_point(curve, {1.0, 1.0, 0.0}, 0.0, 1.0, 3.0, 1e-10);
  REQUIRE(result.has_value());
  CHECK(result.value() == doctest::Approx(0.5).epsilon(1e-6));
  const Point3d foot = curve.eval(result.value());
  const double distance = std::sqrt((foot[0] - 1.0) * (foot[0] - 1.0) +
                                    (foot[1] - 1.0) * (foot[1] - 1.0) +
                                    foot[2] * foot[2]);
  CHECK(distance == doctest::Approx(2.0 - std::sqrt(2.0)).epsilon(1e-6));
}

TEST_CASE("nurbs_curve_nearest_point respects the requested range") {
  const NurbsCurve curve = quarter_arc();
  const auto result = geom::nurbs_curve_nearest_point(curve, curve.eval(0.2), 0.6, 1.0, 3.0, 1e-10);
  REQUIRE(result.has_value());
  CHECK(result.value() == doctest::Approx(0.6).epsilon(1e-10));
}

TEST_CASE("nurbs_curve_nearest_point whole-domain overload agrees with the range form") {
  const NurbsCurve curve = quarter_arc();
  const Point3d point{2.5, 0.5, 0.0};
  const auto range = geom::nurbs_curve_nearest_point(curve, point, 0.0, 1.0, 3.0, 1e-10);
  const auto whole = geom::nurbs_curve_nearest_point(curve, point, 3.0, 1e-10);
  REQUIRE(range.has_value());
  REQUIRE(whole.has_value());
  CHECK(whole.value() == doctest::Approx(range.value()).epsilon(1e-12));
}

TEST_CASE("nurbs_curve_nearest_point validates its arguments") {
  const NurbsCurve curve = unit_segment();
  CHECK(geom::nurbs_curve_nearest_point(curve, {0.0, 0.0, 0.0}, 1.0, 1.0, 2.0, 1e-10).error().code ==
        Errc::index_out_of_range);
  CHECK(geom::nurbs_curve_nearest_point(curve, {0.0, 0.0, 0.0}, 0.5, 0.2, 2.0, 1e-10).error().code ==
        Errc::index_out_of_range);
  CHECK(geom::nurbs_curve_nearest_point(
            curve, {std::numeric_limits<double>::infinity(), 0.0, 0.0}, 0.0, 1.0, 2.0, 1e-10)
            .error()
            .code == Errc::non_finite);
  const NurbsCurve invalid(0, {0.0, 0.0}, {{0.0, 0.0, 0.0}}, {1.0});
  CHECK(geom::nurbs_curve_nearest_point(invalid, {0.0, 0.0, 0.0}, 2.0, 1e-10).error().code ==
        Errc::degenerate);
}
