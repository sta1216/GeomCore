#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include <geom/curves/nurbs_curve.hpp>
#include <geom/primitives/vec.hpp>

namespace geom {
inline namespace v1 {
namespace detail {

// Chooses NURBS parameters whose consecutive chords stay within `deflection` of
// the curve. The seed set is the range ends plus every interior knot, so C0
// joins and patch seams are never smoothed across. Each round collects every
// interval whose midpoint deviates from its chord and bisects them all, which
// keeps the density uniform; a round that would push the count past
// `max_samples` is skipped as a whole instead of spending the budget on one
// interval. A tiny interval floor stops refinement on degenerate spans.
inline std::vector<double> nurbs_chord_parameters(const NurbsCurve& curve, double t0, double t1,
                                                  double deflection, std::size_t max_samples) {
  std::vector<double> parameters;
  if (!curve.is_valid() || !(t1 > t0) || max_samples < 2u) {
    parameters.push_back(t0);
    parameters.push_back(t1);
    return parameters;
  }
  const double limit = std::max(deflection, 0.0);
  parameters.push_back(t0);
  for (double knot : curve.knots()) {
    if (knot > t0 && knot < t1) parameters.push_back(knot);
  }
  parameters.push_back(t1);

  const auto chord_deviates = [&curve, limit](double a, double b) {
    const Point3d first = curve.eval(a);
    const Point3d last = curve.eval(b);
    const Point3d middle = curve.eval(0.5 * (a + b));
    const Vec3d deviation{middle[0] - 0.5 * (first[0] + last[0]),
                          middle[1] - 0.5 * (first[1] + last[1]),
                          middle[2] - 0.5 * (first[2] + last[2])};
    return norm2(deviation) > limit && (b - a) > 1e-12;
  };
  for (;;) {
    std::vector<std::size_t> failing;
    for (std::size_t i = 0; i + 1u < parameters.size(); ++i) {
      if (chord_deviates(parameters[i], parameters[i + 1u])) failing.push_back(i);
    }
    if (failing.empty() || parameters.size() + failing.size() > max_samples) break;
    for (auto it = failing.rbegin(); it != failing.rend(); ++it) {
      const double a = parameters[*it];
      const double b = parameters[*it + 1u];
      parameters.insert(parameters.begin() + static_cast<std::ptrdiff_t>(*it) + 1, 0.5 * (a + b));
    }
  }
  return parameters;
}

}  // namespace detail
}  // namespace v1
}  // namespace geom
