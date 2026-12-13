#include <doctest/doctest.h>

#include <cmath>

#include <geom/brep/heal.hpp>
#include <geom/curves/analytic_curve.hpp>
#include <geom/curves/nurbs_curve.hpp>

using namespace geom;

namespace {
constexpr double kPi = 3.14159265358979323846;
}

namespace {

double evaluated(const Result<double>& result) {
  REQUIRE(result.has_value());
  return result.value();
}

}  // namespace

TEST_CASE("curve segment residual clamps a line to its covered segment") {
  const LineCurve3 line{Point3d{0.0, 0.0, 0.0}, Vec3d{1.0, 0.0, 0.0}};
  // On the infinite carrier but past the end of [0, 1]: the segment distance
  // adds the 1 unit of overshoot to the 1 unit of lateral offset.
  CHECK(evaluated(detail::heal_curve_segment_residual(
            line, Point3d{2.0, 1.0, 0.0}, 0.0, 1.0, 10.0)) ==
        doctest::Approx(std::sqrt(2.0)));
  CHECK(evaluated(detail::heal_curve_segment_residual(
            line, Point3d{0.5, 1.0, 0.0}, 0.0, 1.0, 10.0)) ==
        doctest::Approx(1.0));
  CHECK(evaluated(detail::heal_curve_segment_residual(
            line, Point3d{-3.0, 0.0, 0.0}, 0.0, 1.0, 10.0)) ==
        doctest::Approx(3.0));
}

TEST_CASE("curve segment residual clamps a circle to its arc") {
  const CircleCurve3 circle{};
  // Quarter arc from angle 0 to pi/2; the point at angle pi is a chord of
  // sqrt(2) away from the arc's far endpoint.
  CHECK(evaluated(detail::heal_curve_segment_residual(
            circle, Point3d{-1.0, 0.0, 0.0}, 0.0, kPi / 2.0, 10.0)) ==
        doctest::Approx(std::sqrt(2.0)));
  CHECK(evaluated(detail::heal_curve_segment_residual(
            circle, Point3d{std::sqrt(0.5), std::sqrt(0.5), 0.0}, 0.0,
            kPi / 2.0, 10.0)) == doctest::Approx(0.0).scale(1e-12));
}

TEST_CASE("curve segment residual honours a NURBS sub-range") {
  const NurbsCurve polyline(
      1, {0.0, 0.0, 0.5, 1.0, 1.0},
      {Point3d{0.0, 0.0, 0.0}, Point3d{1.0, 0.0, 0.0}, Point3d{1.0, 1.0, 0.0}},
      {1.0, 1.0, 1.0});
  // The whole curve reaches (1, 1, 0) at t = 1; the half range [0, 0.5] ends at
  // (1, 0, 0), so the distance is 1.
  CHECK(evaluated(detail::heal_curve_segment_residual(
            polyline, Point3d{1.0, 1.0, 0.0}, 0.0, 0.5, 10.0)) ==
        doctest::Approx(1.0));
  const double on_curve = evaluated(detail::heal_curve_segment_residual(
      polyline, Point3d{0.0, 0.0, 0.0}, 0.0, 1.0, 10.0));
  CHECK(on_curve <= 1e-9);
}
