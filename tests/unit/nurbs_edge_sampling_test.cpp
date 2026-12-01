#include <doctest/doctest.h>

#include <geom/brep/detail/nurbs_chord_sampling.hpp>
#include <geom/curves/nurbs_curve.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace {

using geom::NurbsCurve;
using geom::Point3d;
using geom::Vec3d;

NurbsCurve wide_cubic() {
  return NurbsCurve(3, {0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0},
                    {Point3d{0.0, 0.0, 0.0}, Point3d{1.0, 2.0, 0.0}, Point3d{3.0, -2.0, 0.0},
                     Point3d{4.0, 0.0, 0.0}, Point3d{5.0, 1.0, 0.0}},
                    {1.0, 1.0, 1.0, 1.0, 1.0});
}

double max_chord_deviation(const NurbsCurve& curve, const std::vector<double>& parameters) {
  double worst = 0.0;
  for (std::size_t i = 0; i + 1u < parameters.size(); ++i) {
    const double a = parameters[i];
    const double b = parameters[i + 1u];
    const Point3d first = curve.eval(a);
    const Point3d last = curve.eval(b);
    const Point3d middle = curve.eval(0.5 * (a + b));
    const Vec3d deviation{middle[0] - 0.5 * (first[0] + last[0]),
                          middle[1] - 0.5 * (first[1] + last[1]),
                          middle[2] - 0.5 * (first[2] + last[2])};
    worst = std::max(worst, std::sqrt(deviation[0] * deviation[0] +
                                      deviation[1] * deviation[1] +
                                      deviation[2] * deviation[2]));
  }
  return worst;
}

}  // namespace

TEST_CASE("nurbs chord sampling: a cubic is sampled within the deflection") {
  const NurbsCurve curve = wide_cubic();
  const std::vector<double> parameters =
      geom::detail::nurbs_chord_parameters(curve, 0.0, 1.0, 1e-3, 4096u);
  REQUIRE(parameters.size() >= 3u);
  CHECK(parameters.front() == 0.0);
  CHECK(parameters.back() == 1.0);
  CHECK(std::is_sorted(parameters.begin(), parameters.end()));
  CHECK(max_chord_deviation(curve, parameters) <= 1e-3);
}

TEST_CASE("nurbs chord sampling: a tighter deflection produces more samples") {
  const NurbsCurve curve = wide_cubic();
  const std::vector<double> coarse =
      geom::detail::nurbs_chord_parameters(curve, 0.0, 1.0, 1e-2, 4096u);
  const std::vector<double> fine =
      geom::detail::nurbs_chord_parameters(curve, 0.0, 1.0, 1e-4, 4096u);
  CHECK(fine.size() > coarse.size());
}

TEST_CASE("nurbs chord sampling: the sample cap is respected and stays uniform") {
  const NurbsCurve curve = wide_cubic();
  const std::vector<double> parameters =
      geom::detail::nurbs_chord_parameters(curve, 0.0, 1.0, 1e-12, 64u);
  CHECK(parameters.size() <= 64u);
  // A cap that binds must not starve the tail: the last interval may not be
  // more than twice the median interval.
  std::vector<double> widths;
  for (std::size_t i = 0; i + 1u < parameters.size(); ++i) {
    widths.push_back(parameters[i + 1u] - parameters[i]);
  }
  std::vector<double> sorted = widths;
  std::sort(sorted.begin(), sorted.end());
  const double median = sorted[sorted.size() / 2u];
  CHECK(widths.back() <= 2.0 * median);
}
