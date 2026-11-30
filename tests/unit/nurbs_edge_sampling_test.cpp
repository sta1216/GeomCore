#include <doctest/doctest.h>

#include <geom/brep/assemble_curved.hpp>
#include <geom/curves/nurbs_curve.hpp>

#include <cmath>
#include <cstddef>

using namespace geom;

namespace {

// A quarter circle of radius 2 as one rational quadratic Bezier, domain [0, 1].
NurbsCurve quarter_arc_curve() {
  const double h = std::sqrt(0.5);
  return NurbsCurve(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                    {Point3d{2.0, 0.0, 0.0}, Point3d{2.0, 2.0, 0.0}, Point3d{0.0, 2.0, 0.0}},
                    {1.0, h, 1.0});
}

}  // namespace

TEST_CASE("assemble: a NURBS edge is sampled along the curve") {
  const NurbsCurve arc = quarter_arc_curve();
  REQUIRE(arc.is_valid());

  const std::vector<Point3d> samples =
      detail::assemble_curved_detail::assemble_curved_sample_curve(arc, 0.0, 1.0, 1e-3);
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
      detail::assemble_curved_detail::assemble_curved_sample_curve(arc, 0.0, 1.0, 1e9);
  CHECK(samples.size() == 2u);
}

TEST_CASE("assemble: NURBS curve equality is structural") {
  const NurbsCurve arc = quarter_arc_curve();
  CHECK(detail::assemble_curved_detail::assemble_curved_same_curve(arc, quarter_arc_curve(), 1e-12));
  CHECK_FALSE(detail::assemble_curved_detail::assemble_curved_same_curve(arc, arc.reversed(), 1e-12));

  NurbsCurve moved = quarter_arc_curve();
  (void)moved;
  const NurbsCurve invalid;
  CHECK_FALSE(detail::assemble_curved_detail::assemble_curved_same_curve(arc, invalid, 1e-12));
}