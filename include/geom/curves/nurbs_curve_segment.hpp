#pragma once

// A sub-segment of a NURBS curve: the restriction of the curve to [t0, t1],
// re-expressed as its own clamped curve over [t0, t1]. heal_brep needs this to
// reverse an edge's carrier when it rewires an edge: the carrier of the edge
// must be the reverse of the carrier of the twin, and reversing a whole curve
// whose domain is wider than the edge would change the edge's other uses.
//
// The extraction is exact: the two endpoints are refined to knot multiplicity
// equal to the degree by Boehm insertion on the 4D homogeneous control points
// (so no approximation and no loss of rational shape), and the middle control
// points of the refined net then form the sub-segment. The knot vector of the
// segment keeps the original knot values clamped to [t0, t1]; a segment that
// covers the whole domain is returned unchanged.
//
// nurbs_curve_segment_reversed() returns the same geometry traversed backwards,
// with the knots mirrored into [t0, t1] so that the segment's parameter range
// is unchanged (the edge keeps its t0/t1; only its direction flips).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

#include <geom/core/error.hpp>
#include <geom/core/result.hpp>
#include <geom/curves/nurbs_curve.hpp>
#include <geom/primitives/point.hpp>

namespace geom {
inline namespace v1 {

namespace detail {

using Homogeneous4 = std::array<double, 4>;

inline std::vector<Homogeneous4> nurbs_homogeneous_net(const NurbsCurve& curve) {
  const std::vector<Point3d>& control = curve.control_points();
  const std::vector<double>& weights = curve.weights();
  std::vector<Homogeneous4> net(control.size());
  for (std::size_t i = 0; i < control.size(); ++i) {
    net[i] = {weights[i] * control[i][0], weights[i] * control[i][1],
              weights[i] * control[i][2], weights[i]};
  }
  return net;
}

inline NurbsCurve nurbs_curve_from_net(int degree, std::vector<double> knots,
                                       const std::vector<Homogeneous4>& net) {
  std::vector<Point3d> control(net.size());
  std::vector<double> weights(net.size());
  for (std::size_t i = 0; i < net.size(); ++i) {
    const double w = net[i][3];
    control[i] = Point3d{net[i][0] / w, net[i][1] / w, net[i][2] / w};
    weights[i] = w;
  }
  return NurbsCurve(degree, std::move(knots), std::move(control), std::move(weights));
}

inline std::size_t nurbs_knot_multiplicity(const std::vector<double>& knots, double t) {
  std::size_t multiplicity = 0;
  for (double knot : knots) {
    if (knot == t) ++multiplicity;
  }
  return multiplicity;
}

// Boehm's single knot insertion (Piegl & Tiller A5.1) on the homogeneous net:
// the knot `t` is inserted once, so its multiplicity grows by one. The caller
// enforces the target multiplicity.
inline void nurbs_insert_knot_once(int degree, const std::vector<double>& knots,
                                   const std::vector<Homogeneous4>& net, double t,
                                   std::vector<double>& refined_knots,
                                   std::vector<Homogeneous4>& refined_net) {
  const std::size_t p = static_cast<std::size_t>(degree);
  const std::size_t n = net.size() - 1;
  std::size_t k = n;
  for (std::size_t i = p; i <= n; ++i) {
    if (knots[i] <= t && t < knots[i + 1]) {
      k = i;
      break;
    }
  }
  if (t == knots[n + 1]) k = n;

  refined_knots = knots;
  refined_knots.insert(refined_knots.begin() + static_cast<std::ptrdiff_t>(k + 1), t);
  refined_net.assign(n + 2, Homogeneous4{0.0, 0.0, 0.0, 0.0});

  const std::size_t last_unaffected = (k >= p) ? k - p : 0;
  for (std::size_t i = 0; i <= last_unaffected && i <= k; ++i) refined_net[i] = net[i];
  for (std::size_t i = last_unaffected + 1; i <= k; ++i) {
    const double denominator = knots[i + p] - knots[i];
    const double alpha = denominator == 0.0 ? 1.0 : (t - knots[i]) / denominator;
    for (int c = 0; c < 4; ++c) {
      const double hi = net[i - 1][static_cast<std::size_t>(c)];
      const double lo = net[i][static_cast<std::size_t>(c)];
      refined_net[i][static_cast<std::size_t>(c)] = alpha * lo + (1.0 - alpha) * hi;
    }
  }
  for (std::size_t i = k + 1; i <= n + 1; ++i) refined_net[i] = net[i - 1];
}

}  // namespace detail

// The restriction of `curve` to [t0, t1], as a curve over the same [t0, t1].
inline Result<NurbsCurve> nurbs_curve_segment(const NurbsCurve& curve, double t0, double t1) {
  if (!curve.is_valid()) {
    return Error{Errc::degenerate, "NURBS curve segment: curve is not valid"};
  }
  const auto [domain_low, domain_high] = curve.domain();
  if (!std::isfinite(t0) || !std::isfinite(t1) || !(t0 < t1) || t0 < domain_low ||
      t1 > domain_high) {
    return Error{Errc::index_out_of_range,
                 "NURBS curve segment: range must be finite, non-empty and inside the domain"};
  }
  if (t0 <= domain_low && t1 >= domain_high) return curve;
  const int degree = curve.degree();
  const std::size_t p = static_cast<std::size_t>(degree);

  std::vector<double> knots = curve.knots();
  std::vector<detail::Homogeneous4> net = detail::nurbs_homogeneous_net(curve);
  for (const double endpoint : {t0, t1}) {
    std::size_t multiplicity = detail::nurbs_knot_multiplicity(knots, endpoint);
    while (multiplicity < p) {
      std::vector<double> refined_knots;
      std::vector<detail::Homogeneous4> refined_net;
      detail::nurbs_insert_knot_once(degree, knots, net, endpoint, refined_knots, refined_net);
      knots = std::move(refined_knots);
      net = std::move(refined_net);
      ++multiplicity;
    }
  }

  const auto first_index = [&](double knot) {
    return static_cast<std::size_t>(
        std::find(knots.begin(), knots.end(), knot) - knots.begin());
  };
  const std::size_t first = first_index(t0);

  std::vector<double> segment_knots;
  segment_knots.reserve(p * 2 + 2 + knots.size());
  for (std::size_t i = 0; i <= p; ++i) segment_knots.push_back(t0);
  for (double knot : knots) {
    if (knot > t0 && knot < t1) segment_knots.push_back(knot);
  }
  for (std::size_t i = 0; i <= p; ++i) segment_knots.push_back(t1);

  // The control point of the span that begins at t0 sits at `first - 1` in the
  // refined net (the span [knots[first-1], knots[first]] is the one whose left
  // end is t0); when t0 is the start of the domain the first point is index 0.
  // The count follows from the knot vector: n + p + 1 knots for n + 1 points.
  const std::size_t start = first == 0 ? 0 : first - 1;
  const std::size_t count = segment_knots.size() - p - 1;
  if (start + count > net.size()) {
    return Error{Errc::degenerate, "NURBS curve segment: the refined net does not cover the range"};
  }
  std::vector<detail::Homogeneous4> segment_net(
      net.begin() + static_cast<std::ptrdiff_t>(start),
      net.begin() + static_cast<std::ptrdiff_t>(start + count));

  return detail::nurbs_curve_from_net(degree, std::move(segment_knots), segment_net);
}

// The same segment traversed backwards, over the same parameter range [t0, t1].
inline Result<NurbsCurve> nurbs_curve_segment_reversed(const NurbsCurve& curve, double t0,
                                                       double t1) {
  Result<NurbsCurve> segment = nurbs_curve_segment(curve, t0, t1);
  if (!segment.has_value()) return segment;
  return segment.value().reversed();
}

}  // namespace v1
}  // namespace geom
