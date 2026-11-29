#include <doctest/doctest.h>

#include <cmath>
#include <cstddef>
#include <string_view>
#include <vector>

#include <geom/brep/detail/sweep_path.hpp>
#include <geom/brep/plane_frame.hpp>
#include <geom/core/result.hpp>
#include <geom/curves/nurbs_curve.hpp>
#include <geom/primitives/point.hpp>

namespace {

using namespace geom;

// Quarter circle of radius 5 in the XY plane.
NurbsCurve quarter_circle() {
  return NurbsCurve(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                    {Point3d{5.0, 0.0, 0.0}, Point3d{5.0, 5.0, 0.0},
                     Point3d{0.0, 5.0, 0.0}},
                    {1.0, std::sqrt(0.5), 1.0});
}

NurbsCurve straight_line() {
  return NurbsCurve(1, {0.0, 0.0, 1.0, 1.0},
                    {Point3d{0.0, 0.0, 0.0}, Point3d{0.0, 0.0, 3.0}}, {1.0, 1.0});
}

}  // namespace

TEST_CASE("sweep stations refine a curved path by chord height") {
  const NurbsCurve path = quarter_circle();
  const Result<std::vector<double>> coarse = detail::sweep_stations(path, 0.5, 1e-9);
  const Result<std::vector<double>> fine = detail::sweep_stations(path, 0.01, 1e-9);
  REQUIRE(coarse.has_value());
  REQUIRE(fine.has_value());
  CHECK(fine.value().size() > coarse.value().size());
  for (std::size_t i = 1; i < fine.value().size(); ++i) {
    CHECK(fine.value()[i] > fine.value()[i - 1]);
  }
}

TEST_CASE("sweep stations keep a straight path at two stations") {
  const Result<std::vector<double>> stations =
      detail::sweep_stations(straight_line(), 1e-3, 1e-9);
  REQUIRE(stations.has_value());
  CHECK(stations.value().size() == 2u);
}

TEST_CASE("sweep stations reject endpoints closer than the tolerance") {
  // The start and end control points coincide: a closed loop, not an open pipe.
  const NurbsCurve loop(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                        {Point3d{5.0, 0.0, 0.0}, Point3d{0.0, 5.0, 0.0},
                         Point3d{5.0, 0.0, 0.0}},
                        {1.0, std::sqrt(0.5), 1.0});
  const Result<std::vector<double>> stations = detail::sweep_stations(loop, 1e-2, 1e-3);
  REQUIRE_FALSE(stations.has_value());
  CHECK(stations.error().code == Errc::degenerate);
  CHECK(std::string_view(stations.error().message) ==
        "sweep_profile: path endpoints must be farther apart than the tolerance");
}

TEST_CASE("sweep stations reject a zero tangent at a station") {
  // A repeated control point makes the derivative vanish at the start parameter.
  const NurbsCurve cusp(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                        {Point3d{0.0, 0.0, 0.0}, Point3d{0.0, 0.0, 0.0},
                         Point3d{1.0, 0.0, 0.0}},
                        {1.0, 1.0, 1.0});
  const Result<std::vector<double>> stations = detail::sweep_stations(cusp, 1e-2, 1e-9);
  REQUIRE_FALSE(stations.has_value());
  CHECK(stations.error().code == Errc::degenerate);
  CHECK(std::string_view(stations.error().message) == "sweep_profile: path tangent is degenerate");
}

TEST_CASE("sweep stations reject a path that needs more stations than the cap") {
  const Result<std::vector<double>> stations =
      detail::sweep_stations(quarter_circle(), 1e-30, 1e-9);
  REQUIRE_FALSE(stations.has_value());
  CHECK(stations.error().code == Errc::unsupported);
  CHECK(std::string_view(stations.error().message) ==
        "sweep_profile: path needs more stations than the cap allows");
}

TEST_CASE("sweep stations reject stations closer than the tolerance") {
  // A radius small enough that the chord-height rule forces stations below the
  // assembly tolerance: welding them would collapse the band.
  const NurbsCurve small(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                         {Point3d{0.05, 0.0, 0.0}, Point3d{0.05, 0.05, 0.0},
                          Point3d{0.0, 0.05, 0.0}},
                         {1.0, std::sqrt(0.5), 1.0});
  const Result<std::vector<double>> stations = detail::sweep_stations(small, 1e-6, 1e-3);
  REQUIRE_FALSE(stations.has_value());
  CHECK(stations.error().code == Errc::degenerate);
  CHECK(std::string_view(stations.error().message) ==
        "sweep_profile: facet tolerance is too small for the model tolerance");
}

TEST_CASE("sweep frames stay rotation-minimizing on a planar path") {
  const Result<std::vector<detail::SectionFrame>> sections =
      detail::sweep_sections(quarter_circle(), 0.05, 1e-9);
  REQUIRE(sections.has_value());
  REQUIRE(sections.value().size() >= 2u);
  for (const detail::SectionFrame& frame : sections.value()) {
    // The path lies in the XY plane, so the minimal-rotation frame keeps its
    // first axis (the plane binormal) at +Z and never spins around the tangent.
    CHECK(frame.u[2] == doctest::Approx(1.0).epsilon(1e-9));
    CHECK(dot(frame.u, frame.normal) == doctest::Approx(0.0).epsilon(1e-12));
    CHECK(dot(frame.v, frame.normal) == doctest::Approx(0.0).epsilon(1e-12));
    CHECK(norm2(frame.u) == doctest::Approx(1.0).epsilon(1e-12));
    CHECK(norm2(frame.v) == doctest::Approx(1.0).epsilon(1e-12));
    CHECK(norm2(frame.normal) == doctest::Approx(1.0).epsilon(1e-12));
  }
}
