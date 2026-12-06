#pragma once

// Shared measurement and topology helpers for the curved boolean tests.
// `sphere_face_volume` sums the signed chart volumes of a solid's spherical
// faces; each face must be a polar cap (a whole-sphere boolean result is exactly
// two such caps sharing one rim). `check_one_shared_rim` checks that exactly one
// edge is used by two faces with opposite coedge senses, i.e. the rim stitch.
// The QA-16 corpus, the QA-17 arbitrary-placement lens and the 15-degree case
// all use them, so they live here rather than in one translation unit.

#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <optional>
#include <utility>
#include <variant>
#include <vector>

#include <geom/brep/assemble_curved.hpp>
#include <geom/brep/face_uv.hpp>
#include <geom/brep/topology.hpp>
#include <geom/primitives/point.hpp>
#include <geom/surfaces/analytic.hpp>

namespace geom::test {

// Signed chart volume of one spherical face, or nullopt when the face is not
// spherical or is not a polar cap in its own chart. The face must be a polar cap:
// its single uv loop has to reach a pole (v = +-pi/2), and the latitude range
// gives the cap height. The loop's signed shoelace area carries the orientation
// of the ring itself (+ outward, - reversed). The result does not consult the
// face's `reversed` flag; callers that need the flag's sign apply it themselves.
inline std::optional<double> sphere_face_cap_volume(const Brep& brep, FaceId face_id) {
  constexpr double kTolerance = 1e-9;
  const Face& face = brep.face(face_id);
  const SurfaceGeometry& surface = brep.geometry().surfaces[face.surface];
  const Sphere3* sphere = std::get_if<Sphere3>(&surface);
  if (sphere == nullptr) return std::nullopt;
  const Result<std::vector<FaceUvLoop>> loops =
      face_loops_uv(brep, face_id, kTolerance);
  if (!loops.has_value() || loops.value().size() != 1) return std::nullopt;
  const std::vector<Point2d>& ring = loops.value().front().points;
  if (ring.size() < 3) return std::nullopt;

  double twice_area = 0.0;
  double v_lo = 1e30;
  double v_hi = -1e30;
  for (std::size_t i = 0; i < ring.size(); ++i) {
    const Point2d& point = ring[i];
    const Point2d& next = ring[(i + 1) % ring.size()];
    twice_area += point[0] * next[1] - next[0] * point[1];
    v_lo = std::min(v_lo, point[1]);
    v_hi = std::max(v_hi, point[1]);
  }
  if (twice_area == 0.0) return std::nullopt;

  constexpr double kHalfPi = 0.5 * std::numbers::pi_v<double>;
  // An off-axis chart recovers the pole through asin(dot(offset, axis) / r),
  // which amplifies the |axis|^2 = 1 +/- 1e-16 rounding to about 2e-8 in v.
  // Accept poles within 1e-6; the induced cap-height error is O(1e-12), far
  // below the 1e-6 volume assertions.
  constexpr double kPoleTolerance = 1e-6;
  double height = 0.0;
  if (std::abs(v_lo + kHalfPi) <= kPoleTolerance) {
    // Southern cap: the pole is at v = -pi/2, so its axial extent is
    // r * (sin(v_hi) + 1).
    height = sphere->radius * (1.0 + std::sin(v_hi));
  } else if (std::abs(v_hi - kHalfPi) <= kPoleTolerance) {
    // Northern cap: r * (1 - sin(v_lo)).
    height = sphere->radius * (1.0 - std::sin(v_lo));
  } else {
    return std::nullopt;
  }
  const double sign = twice_area > 0.0 ? 1.0 : -1.0;
  const double radius = sphere->radius;
  return sign * std::numbers::pi_v<double> * height * height *
         (3.0 * radius - height) / 3.0;
}

// Signed chart volume of a solid built only from spherical faces. Each spherical
// face must be a polar cap; `sphere_face_cap_volume` owns the per-face sign and
// the cap geometry. A face without a pole at either v end is not a polar cap and
// is reported as nullopt rather than as zero.
inline std::optional<double> sphere_face_volume(const Brep& brep) {
  double volume = 0.0;
  bool any_sphere = false;
  for (const FaceId face_id : brep.face_ids()) {
    const Face& face = brep.face(face_id);
    const SurfaceGeometry& surface = brep.geometry().surfaces[face.surface];
    if (!std::holds_alternative<Sphere3>(surface)) continue;
    const std::optional<double> cap = sphere_face_cap_volume(brep, face_id);
    if (!cap.has_value()) return std::nullopt;
    volume += *cap;
    any_sphere = true;
  }
  if (!any_sphere) return std::nullopt;
  return volume;
}

// Exactly one edge may be used by two different faces, and those two coedges
// must walk it in opposite directions; every other edge is used twice by one
// face. For these lenses the shared edge is the rim circle.
inline void check_one_shared_rim(const char* name, const Brep& brep) {
  std::size_t rim_edges = 0;
  std::size_t edge_index = 0;
  for (const EdgeId edge_id : brep.edge_ids()) {
    const std::size_t current = edge_index++;
    std::vector<FaceId> users;
    std::vector<bool> senses;
    for (const CoedgeId coedge_id : brep.coedge_ids()) {
      const Coedge& coedge = brep.coedge(coedge_id);
      if (coedge.edge != edge_id) continue;
      senses.push_back(coedge.reversed);
      if (std::find(users.begin(), users.end(), coedge.face) == users.end()) {
        users.push_back(coedge.face);
      }
    }
    CHECK_MESSAGE(senses.size() == 2, name << ": edge " << current << " is not used twice");
    if (users.size() != 2) continue;
    ++rim_edges;
    REQUIRE(senses.size() == 2);
    CHECK_MESSAGE(senses[0] != senses[1], name << ": the rim coedges agree on orientation");
  }
  CHECK_MESSAGE(rim_edges == 1, name << ": expected one shared rim edge, saw " << rim_edges);
}

// ---------------------------------------------------------------------------
// pcurve sharing between a boolean result and the operand face it came from.
// ---------------------------------------------------------------------------
//
// The volume reader integrates the stored pcurve, not the surface, so an
// untouched operand face has to carry the operand's own polygon into every
// result body. The assembler may re-sample a boundary at its own tolerance, and
// a re-sampled polygon is a different polygon: the same cap then contributes two
// different areas to the two result bodies, and the identity
// volume(difference) + volume(intersection) == volume(operand) misses by the
// chord bias (M4d-5e).
//
// A result coedge is paired with the operand coedge that shares its face surface
// and its two 3D edge ends. The pair then has to hold the same number of pcurve
// points with every 3D-evaluated point equal within `tolerance`, in either
// traversal direction: the chart may be flipped between the operand and the
// result, but the polygon may not change. A result coedge with no such partner
// is a cut edge or a sub-edge of one and is skipped; at least one pair must
// exist or the fixture does not exercise the contract.
namespace pcurve_check_detail {

using geom::detail::FaceUvProjection;
using geom::detail::FaceUvRun;
using geom::detail::face_uv_coedge_run;
using geom::detail::face_uv_distance;
using geom::detail::face_uv_projection;

inline std::optional<std::vector<Point3d>> coedge_polyline(const Brep& brep,
                                                           const Coedge& coedge,
                                                           double tolerance) {
  const Result<FaceUvProjection> projection =
      face_uv_projection(brep, brep.face(coedge.face), tolerance);
  if (!projection.has_value()) return std::nullopt;
  double previous_u = 0.0;
  bool has_previous_u = false;
  const Result<FaceUvRun> run = face_uv_coedge_run(brep, coedge, projection.value(), tolerance,
                                                   previous_u, has_previous_u);
  if (!run.has_value()) return std::nullopt;
  return run.value().positions;
}

inline bool same_ends(const std::vector<Point3d>& a, const std::vector<Point3d>& b,
                      double tolerance) {
  if (a.empty() || b.empty()) return false;
  const bool forward = geom::detail::face_uv_distance(a.front(), b.front()) <= tolerance &&
                       geom::detail::face_uv_distance(a.back(), b.back()) <= tolerance;
  const bool backward = geom::detail::face_uv_distance(a.front(), b.back()) <= tolerance &&
                        geom::detail::face_uv_distance(a.back(), b.front()) <= tolerance;
  return forward || backward;
}

inline bool same_points(const std::vector<Point3d>& a, const std::vector<Point3d>& b,
                        double tolerance) {
  if (a.size() != b.size()) return false;
  bool forward = true;
  bool backward = true;
  for (std::size_t i = 0; i < a.size(); ++i) {
    if (geom::detail::face_uv_distance(a[i], b[i]) > tolerance) forward = false;
    if (geom::detail::face_uv_distance(a[i], b[b.size() - 1u - i]) > tolerance) backward = false;
    if (!forward && !backward) return false;
  }
  return forward || backward;
}

}  // namespace pcurve_check_detail

inline void check_shared_pcurves(const char* name, const Brep& operand, const Brep& result,
                                 double tolerance) {
  using geom::detail::assemble_curved_detail::assemble_curved_same_surface;
  std::size_t pairs = 0;
  for (const FaceId result_face : result.face_ids()) {
    const SurfaceGeometry& result_surface =
        result.geometry().surfaces[result.face(result_face).surface];
    std::vector<FaceId> source_faces;
    for (const FaceId operand_face : operand.face_ids()) {
      const SurfaceGeometry& operand_surface =
          operand.geometry().surfaces[operand.face(operand_face).surface];
      if (assemble_curved_same_surface(result_surface, operand_surface, tolerance)) {
        source_faces.push_back(operand_face);
      }
    }
    if (source_faces.empty()) continue;
    for (const CoedgeId result_coedge_id : result.coedge_ids()) {
      const Coedge& result_coedge = result.coedge(result_coedge_id);
      if (result_coedge.face != result_face) continue;
      const std::optional<std::vector<Point3d>> result_points =
          pcurve_check_detail::coedge_polyline(result, result_coedge, tolerance);
      REQUIRE_MESSAGE(result_points.has_value(), name << ": the result coedge has no uv run");
      std::vector<std::vector<Point3d>> candidates;
      for (const FaceId source_face : source_faces) {
        for (const CoedgeId operand_coedge_id : operand.coedge_ids()) {
          const Coedge& operand_coedge = operand.coedge(operand_coedge_id);
          if (operand_coedge.face != source_face || operand_coedge.pcurve == kNoGeometry) continue;
          std::optional<std::vector<Point3d>> operand_points =
              pcurve_check_detail::coedge_polyline(operand, operand_coedge, tolerance);
          if (!operand_points.has_value()) continue;
          if (pcurve_check_detail::same_ends(*result_points, *operand_points, tolerance)) {
            candidates.push_back(std::move(*operand_points));
          }
        }
      }
      if (candidates.empty()) continue;  // a cut edge, or a sub-edge of one
      CHECK_MESSAGE(candidates.size() == 1u,
                    name << ": an edge pairs with " << candidates.size()
                         << " operand coedges; extend the pairing key");
      bool kept = false;
      for (const std::vector<Point3d>& candidate : candidates) {
        if (pcurve_check_detail::same_points(*result_points, candidate, tolerance)) kept = true;
      }
      CHECK_MESSAGE(kept, name << ": a kept coedge carries " << result_points->size()
                               << " pcurve points, its operand coedge carries "
                               << candidates.front().size()
                               << "; the operand pcurve was re-sampled");
      if (kept) ++pairs;
    }
  }
  CHECK_MESSAGE(pairs > 0, name << ": no result coedge kept an operand pcurve");
}

}  // namespace geom::test
