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
// joins and patch seams are never smoothed across; doubled interior knots are
// seeded once, because a repeated parameter is a zero-length interval rather
// than a seam. Each interval is tested at its interior quarter points and its
// midpoint: an S-bend whose midpoint happens to sit on the chord still deviates
// at the quarters, so it is not mistaken for a straight span. Each round
// collects every interval that deviates and bisects them all, which keeps the
// density uniform; a round that would push the count past `max_samples` is
// skipped as a whole instead of spending the budget on one interval. A tiny
// interval floor stops refinement on degenerate spans. The result never exceeds
// `max_samples`: when the knot seeds alone would, the interior knots are thinned
// uniformly, and refinement can only add samples up to the same cap.
inline std::vector<double> nurbs_chord_parameters(const NurbsCurve& curve, double t0, double t1,
                                                  double deflection, std::size_t max_samples) {
  std::vector<double> parameters;
  parameters.push_back(t0);
  if (!curve.is_valid() || !(t1 > t0) || max_samples < 2u) {
    parameters.push_back(t1);
    return parameters;
  }
  for (double knot : curve.knots()) {
    if (knot > parameters.back() && knot < t1) parameters.push_back(knot);
  }
  parameters.push_back(t1);
  if (parameters.size() > max_samples) {
    std::vector<double> thinned;
    thinned.reserve(max_samples);
    thinned.push_back(t0);
    const std::size_t interior = parameters.size() - 2u;
    const std::size_t keep = max_samples - 2u;
    for (std::size_t k = 0; k < keep; ++k) {
      const std::size_t source = 1u + (k * interior) / keep;
      if (source + 1u >= parameters.size()) break;
      const double knot = parameters[source];
      if (knot > thinned.back()) thinned.push_back(knot);
    }
    if (t1 > thinned.back()) {
      thinned.push_back(t1);
    } else {
      thinned.back() = t1;
    }
    parameters.swap(thinned);
  }

  const double limit = std::max(deflection, 0.0);
  const auto chord_deviates = [&curve, limit](double a, double b) {
    if (!((b - a) > 1e-12)) return false;
    const Point3d first = curve.eval(a);
    const Point3d last = curve.eval(b);
    for (unsigned step = 1; step < 4u; ++step) {
      const double fraction = 0.25 * static_cast<double>(step);
      const Point3d sample = curve.eval(a + (b - a) * fraction);
      const Vec3d deviation{
          sample[0] - (first[0] + fraction * (last[0] - first[0])),
          sample[1] - (first[1] + fraction * (last[1] - first[1])),
          sample[2] - (first[2] + fraction * (last[2] - first[2]))};
      if (norm2(deviation) > limit) return true;
    }
    return false;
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
