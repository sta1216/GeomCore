#include <doctest/doctest.h>

#include <geom/brep/assemble_curved.hpp>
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

// A quarter circle of radius 2 as one rational quadratic Bezier, domain [0, 1].
NurbsCurve quarter_arc_curve() {
  const double h = std::sqrt(0.5);
  return NurbsCurve(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                    {Point3d{2.0, 0.0, 0.0}, Point3d{2.0, 2.0, 0.0}, Point3d{0.0, 2.0, 0.0}},
                    {1.0, h, 1.0});
}

NurbsCurve wide_cubic() {
  return NurbsCurve(3, {0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0},
                    {Point3d{0.0, 0.0, 0.0}, Point3d{1.0, 2.0, 0.0}, Point3d{3.0, -2.0, 0.0},
                     Point3d{4.0, 0.0, 0.0}, Point3d{5.0, 1.0, 0.0}},
                    {1.0, 1.0, 1.0, 1.0, 1.0});
}

// An S-bend whose midpoint sits exactly on the chord: a midpoint-only deviation
// test sees zero sag here even though the curve leaves the chord by 0.75.
NurbsCurve s_bend_cubic() {
  return NurbsCurve(3, {0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0},
                    {Point3d{-1.0, 0.0, 0.0}, Point3d{-1.0, 2.0, 0.0}, Point3d{1.0, -2.0, 0.0},
                     Point3d{1.0, 0.0, 0.0}},
                    {1.0, 1.0, 1.0, 1.0});
}

// A polyline NURBS with `interior_knots` single knots, so the seed set alone
// exceeds any small sample cap.
NurbsCurve many_knot_polyline(std::size_t interior_knots) {
  std::vector<double> knots{0.0, 0.0};
  std::vector<Point3d> controls{Point3d{0.0, 0.0, 0.0}};
  for (std::size_t k = 1; k <= interior_knots; ++k) {
    knots.push_back(static_cast<double>(k));
    controls.push_back(Point3d{static_cast<double>(k), 0.0, 0.0});
  }
  knots.push_back(static_cast<double>(interior_knots + 1u));
  knots.push_back(static_cast<double>(interior_knots + 1u));
  controls.push_back(Point3d{static_cast<double>(interior_knots + 1u), 0.0, 0.0});
  return NurbsCurve(1, knots, controls, std::vector<double>(controls.size(), 1.0));
}

// Largest distance from the curve to the chords of `parameters`, sampled at 32
// points per interval so a midpoint-on-chord S-bend cannot hide.
double max_chord_deviation(const NurbsCurve& curve, const std::vector<double>& parameters) {
  double worst = 0.0;
  constexpr std::size_t kSteps = 32u;
  for (std::size_t i = 0; i + 1u < parameters.size(); ++i) {
    const double a = parameters[i];
    const double b = parameters[i + 1u];
    const Point3d first = curve.eval(a);
    const Point3d last = curve.eval(b);
    for (std::size_t step = 1; step < kSteps; ++step) {
      const double fraction = static_cast<double>(step) / static_cast<double>(kSteps);
      const Point3d sample = curve.eval(a + (b - a) * fraction);
      const Vec3d deviation{
          sample[0] - (first[0] + fraction * (last[0] - first[0])),
          sample[1] - (first[1] + fraction * (last[1] - first[1])),
          sample[2] - (first[2] + fraction * (last[2] - first[2]))};
      worst = std::max(worst, std::sqrt(deviation[0] * deviation[0] +
                                        deviation[1] * deviation[1] +
                                        deviation[2] * deviation[2]));
    }
  }
  return worst;
}

}  // namespace

TEST_CASE("assemble: a NURBS edge is sampled along the curve") {
  const NurbsCurve arc = quarter_arc_curve();
  REQUIRE(arc.is_valid());

  const std::vector<Point3d> samples =
      geom::detail::assemble_curved_detail::assemble_curved_sample_curve(arc, 0.0, 1.0, 1e-3);
  REQUIRE(samples.size() > 2u);

  // The bisection point is an actual evaluation of the curve, so the arc's
  // midpoint appears among the samples: a chord-only sampler would miss it by
  // two thirds of the sagitta.
  const Point3d middle = arc.eval(0.5);
  bool found = false;
  for (const Point3d& sample : samples) {
    const Vec3d delta{sample[0] - middle[0], sample[1] - middle[1], sample[2] - middle[2]};
    if (norm2(delta) <= 1e-9) found = true;
  }
  CHECK(found);
}

TEST_CASE("assemble: a coarse tolerance leaves the chord") {
  const NurbsCurve arc = quarter_arc_curve();
  const std::vector<Point3d> samples =
      geom::detail::assemble_curved_detail::assemble_curved_sample_curve(arc, 0.0, 1.0, 1e9);
  CHECK(samples.size() == 2u);
}

TEST_CASE("assemble: NURBS curve equality is structural") {
  const NurbsCurve arc = quarter_arc_curve();
  CHECK(geom::detail::assemble_curved_detail::assemble_curved_same_curve(arc, quarter_arc_curve(),
                                                                  1e-12));
  CHECK_FALSE(
      geom::detail::assemble_curved_detail::assemble_curved_same_curve(arc, arc.reversed(), 1e-12));

  const NurbsCurve invalid;
  CHECK_FALSE(geom::detail::assemble_curved_detail::assemble_curved_same_curve(arc, invalid, 1e-12));
}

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

TEST_CASE("nurbs chord sampling: an S-bend is not mistaken for its chord") {
  const NurbsCurve curve = s_bend_cubic();
  // The midpoint of the whole span is on the chord, so the old midpoint-only
  // test returned two parameters and emitted a straight chord for this curve.
  const std::vector<double> parameters =
      geom::detail::nurbs_chord_parameters(curve, 0.0, 1.0, 1e-2, 4096u);
  REQUIRE(parameters.size() > 2u);
  CHECK(max_chord_deviation(curve, parameters) <= 1e-2);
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

TEST_CASE("nurbs chord sampling: a knot seed set larger than the cap is thinned") {
  const NurbsCurve curve = many_knot_polyline(5000u);
  REQUIRE(curve.is_valid());
  const std::vector<double> parameters =
      geom::detail::nurbs_chord_parameters(curve, 0.0, 5001.0, 1e-9, 64u);
  CHECK(parameters.size() <= 64u);
  CHECK(parameters.front() == 0.0);
  CHECK(parameters.back() == 5001.0);
  CHECK(std::is_sorted(parameters.begin(), parameters.end()));
  CHECK(std::adjacent_find(parameters.begin(), parameters.end()) == parameters.end());
}

TEST_CASE("nurbs chord sampling: doubled interior knots are seeded once") {
  // A C0 chain as one clamped curve: the interior knot 0.5 has multiplicity 2.
  const NurbsCurve curve(2, {0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0},
                         {Point3d{0.0, 0.0, 0.0}, Point3d{1.0, 1.0, 0.0}, Point3d{2.0, 0.0, 0.0},
                          Point3d{3.0, -1.0, 0.0}, Point3d{4.0, 0.0, 0.0}},
                         {1.0, 1.0, 1.0, 1.0, 1.0});
  REQUIRE(curve.is_valid());
  const std::vector<double> parameters =
      geom::detail::nurbs_chord_parameters(curve, 0.0, 1.0, 1e-9, 4096u);
  CHECK(std::adjacent_find(parameters.begin(), parameters.end()) == parameters.end());
  CHECK(std::count(parameters.begin(), parameters.end(), 0.5) == 1);
}
