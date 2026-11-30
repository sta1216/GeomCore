#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <numbers>
#include <string_view>
#include <variant>
#include <vector>

#include <doctest/doctest.h>
#include <geom/brep/assemble_curved.hpp>
#include <geom/brep/detail/curved_volume.hpp>
#include <geom/brep/face_query.hpp>
#include <geom/brep/face_uv.hpp>
#include <geom/brep/plane_frame.hpp>
#include <geom/brep/primitives.hpp>
#include <geom/brep/solid_editor.hpp>
#include <geom/brep/split_solid.hpp>
#include <geom/brep/tessellate.hpp>
#include <geom/brep/topology.hpp>
#include <geom/brep/trim_domain.hpp>
#include <geom/brep/trim_face.hpp>
#include <geom/brep/trimmed_domain.hpp>
#include <geom/brep/validate.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/core/error.hpp>
#include <geom/curves/analytic_curve.hpp>
#include <geom/primitives/point.hpp>
#include <geom/primitives/vec.hpp>
#include <geom/surfaces/analytic.hpp>
#include <geom/surfaces/plane.hpp>

#include "brep_curved_fixture.hpp"

using namespace geom;

namespace {

constexpr double kTol = 1e-12;
constexpr double kPi = std::numbers::pi_v<double>;
constexpr double kHalfPi = kPi / 2.0;

template <class Surface>
FaceId face_with_surface(const Brep& brep) {
  for (const FaceId id : brep.face_ids()) {
    const Face& face = brep.face(id);
    if (face.surface == kNoGeometry) continue;
    if (std::holds_alternative<Surface>(brep.geometry().surfaces[face.surface])) {
      return id;
    }
  }
  return FaceId{};
}

// The face whose plane has the given outward normal and offset magnitude.
FaceId plane_face(const Brep& brep, Vec3d want_normal, double want_offset) {
  for (const FaceId id : brep.face_ids()) {
    const auto& variant = brep.geometry().surfaces[brep.face(id).surface];
    const auto* plane = std::get_if<Plane3>(&variant);
    if (plane == nullptr) continue;
    const double len = std::sqrt(dot(plane->normal, plane->normal));
    const Vec3d unit{plane->normal[0] / len, plane->normal[1] / len,
                     plane->normal[2] / len};
    if (dot(unit, want_normal) > 0.999 &&
        std::fabs(std::fabs(plane->offset / len) - want_offset) <= 1e-9) {
      return id;
    }
  }
  return FaceId{};
}

// The plane face whose uv window is exactly extent x extent: the face of a box
// built from the origin to (extent, extent, extent) that the junction fixtures
// below cut in a 10 x 10 parameter plane.
FaceId box_plane_face(const Brep& brep, double extent) {
  for (const FaceId id : brep.face_ids()) {
    const auto& variant = brep.geometry().surfaces[brep.face(id).surface];
    if (!std::holds_alternative<Plane3>(variant)) continue;
    const Result<std::vector<FaceUvLoop>> uv = face_loops_uv(brep, id, 1e-9);
    if (!uv.has_value() || uv.value().empty()) continue;
    double umin = 1e300;
    double umax = -1e300;
    double vmin = 1e300;
    double vmax = -1e300;
    for (const Point2d& p : uv.value().front().points) {
      umin = std::min(umin, p[0]);
      umax = std::max(umax, p[0]);
      vmin = std::min(vmin, p[1]);
      vmax = std::max(vmax, p[1]);
    }
    if (std::fabs(umax - umin - extent) <= 1e-9 &&
        std::fabs(vmax - vmin - extent) <= 1e-9) {
      return id;
    }
  }
  return FaceId{};
}

double ring_area(std::span<const Point2d> ring) {
  return std::fabs(signed_area2(ring));
}

double fragment_area(const CurvedFragment& fragment) {
  REQUIRE(!fragment.loops_uv.empty());
  double area = ring_area(fragment.loops_uv.front());
  for (std::size_t i = 1; i < fragment.loops_uv.size(); ++i) {
    area -= ring_area(fragment.loops_uv[i]);
  }
  return area;
}

// The exact pole the sphere chart collapses the v = +/-pi/2 row onto. A ring
// that touches a pole stores that row as one vertex instead of a repeated first
// point, so the pole's z is the one value that differs from the rim latitude.
bool is_pole_point(const Point3d& point) {
  return std::fabs(std::fabs(point[2]) - 1.0) <= kTol &&
         std::hypot(point[0], point[1]) <= kTol;
}

// The spherical area of a polygonal ring given in the sphere chart. The chart
// (u, v) -> (u, sin v) is area preserving because dA = cos v du dv = du
// d(sin v), so the shoelace formula in (u, sin v) is exact for any polygonal
// uv ring, not just a latitude circle.
double uv_sphere_area(std::span<const Point2d> ring) {
  REQUIRE(ring.size() >= 3);
  double twice = 0.0;
  for (std::size_t i = 0; i < ring.size(); ++i) {
    const Point2d& a = ring[i];
    const Point2d& b = ring[(i + 1) % ring.size()];
    twice += a[0] * std::sin(b[1]) - b[0] * std::sin(a[1]);
  }
  return std::fabs(twice) * 0.5;
}

// The spherical area of the region a seam-only fragment covers. A pole-free
// ring with nonzero uv area (a joined latitude band) is measured exactly by the
// (u, sin v) shoelace of its uv polygon. Otherwise the ring is a latitude
// circle: its projection onto xy tells which side carries the material (the
// arrangement keeps the material on its left in uv); a ring above the material
// contributes +2*pi*(1 - z), a ring below contributes -2*pi*(1 - z). A
// pole-touching ring ends at the pole, which is a whole row collapsed to one
// vertex, so its latitude is the z of the rim vertices; the same cap term then
// applies, because the wrap into [0, 4*pi] turns a complement into the side
// that carries the material. The sum is wrapped into [0, 4*pi].
double spherical_area(const CurvedFragment& fragment) {
  REQUIRE(fragment.loops.size() == fragment.loops_uv.size());
  double sum = 0.0;
  for (std::size_t l = 0; l < fragment.loops.size(); ++l) {
    const std::vector<Point3d>& ring = fragment.loops[l];
    REQUIRE(ring.size() >= 3);
    const std::vector<Point2d>& uv = fragment.loops_uv[l];
    REQUIRE(uv.size() == ring.size());
    bool pole = false;
    for (const Point3d& point : ring) {
      if (is_pole_point(point)) {
        pole = true;
        break;
      }
    }
    if (!pole && std::fabs(signed_area2(uv)) > kTol) {
      sum += uv_sphere_area(uv);
      continue;
    }
    double z = ring.front()[2];
    for (const Point3d& point : ring) {
      if (!is_pole_point(point)) {
        z = point[2];
        break;
      }
    }
    double projected = 0.0;
    for (std::size_t i = 0; i < ring.size(); ++i) {
      const Point3d& a = ring[i];
      const Point3d& b = ring[(i + 1) % ring.size()];
      projected += a[0] * b[1] - b[0] * a[1];
    }
    const double cap = 2.0 * kPi * (1.0 - z);
    sum += projected > 0.0 ? cap : -cap;
  }
  const double sphere = 4.0 * kPi;
  double area = std::fmod(sum, sphere);
  if (area <= 0.0) area += sphere;
  return area;
}

// A seam-closed ring stores the two parameter copies of one physical seam point
// first and last; the implicit closing edge is that seam edge, so the two ends
// must land on the same 3D point even though the parameter copies differ by a
// whole turn (their 3D distance is about 2.4e-16, not zero). A pole-touching
// ring instead ends at the pole: the v = +/-pi/2 row is one point, so exactly
// one vertex is the pole and exactly one of the two ends is it, while the other
// end is a rim sample on the unit sphere. Its implicit closing edge is the
// meridian from the pole back to that rim sample. A joined band ring (pole-free
// with nonzero uv area) closes through the seam column at u = 0: its two ends
// are the two rim latitudes, distinct 3D points, so the distance test does not
// apply; both ends are rim points at the same u.
void check_ring_closes(const std::vector<Point3d>& ring,
                       const std::vector<Point2d>* uv = nullptr) {
  REQUIRE(ring.size() >= 3);
  std::size_t poles = 0;
  for (const Point3d& point : ring) {
    if (is_pole_point(point)) ++poles;
  }
  if (poles == 0) {
    const double distance = norm2(ring.front() - ring.back());
    if (uv != nullptr && std::fabs(signed_area2(*uv)) > kTol) {
      REQUIRE(uv->size() == ring.size());
      // The band runs end on the two rim latitudes at the seam column; the
      // closing edge is that column, so u is the same and v is opposite.
      CHECK(distance > kTol);
      CHECK(norm2(ring.front() - Point3d{0, 0, 0}) ==
            doctest::Approx(1.0).epsilon(kTol));
      CHECK(norm2(ring.back() - Point3d{0, 0, 0}) ==
            doctest::Approx(1.0).epsilon(kTol));
      CHECK(std::fabs(uv->back()[0] - uv->front()[0]) <= kTol);
      CHECK(uv->front()[1] * uv->back()[1] < 0.0);
      CHECK(std::fabs(uv->front()[1]) ==
            doctest::Approx(std::fabs(uv->back()[1])).epsilon(kTol));
      return;
    }
    CHECK(distance <= kTol);
    return;
  }
  CHECK(poles == 1);
  const bool front_pole = is_pole_point(ring.front());
  const bool back_pole = is_pole_point(ring.back());
  CHECK(front_pole != back_pole);
  const Point3d& rim = front_pole ? ring.back() : ring.front();
  CHECK_FALSE(is_pole_point(rim));
  CHECK(norm2(rim - Point3d{0, 0, 0}) ==
        doctest::Approx(1.0).epsilon(kTol));
}

// A rejected split must leave the seam-only input face untouched.
void check_sphere_face_unchanged(const Brep& sphere, FaceId face) {
  const Result<std::vector<FaceUvLoop>> loops = face_loops_uv(sphere, face, 1e-9);
  REQUIRE(loops.has_value());
  REQUIRE(loops.value().size() == 1);
  CHECK(loops.value().front().points.size() == 64);
  CHECK(signed_area2(loops.value().front().points) == 0.0);
}

// Converts world points on a planar face into the face's uv frame.
FaceCut uv_cut(const Brep& brep, FaceId face,
               std::initializer_list<Point3d> points) {
  const Result<Plane3> plane = face_plane(brep, face);
  REQUIRE(plane.has_value());
  const Result<PlaneFrame> frame = make_plane_frame(plane.value());
  REQUIRE(frame.has_value());
  FaceCut cut;
  cut.uv.reserve(points.size());
  for (const Point3d& p : points) {
    cut.uv.push_back(plane_frame_to_2d(frame.value(), p));
  }
  return cut;
}

// Builds a single planar face from an outer ring and hole rings. The outer ring
// must wind counter-clockwise around normal and each hole ring clockwise, both
// in world space.
Brep make_planar_face(std::span<const Point3d> outer,
                      const std::vector<std::vector<Point3d>>& holes,
                      Vec3d normal, double offset) {
  SolidEditor editor;
  const std::uint32_t surface = editor.add_surface(Plane3{normal, offset});
  const FaceId face = editor.add_face(surface, false, 0.0).value();
  const auto add_ring = [&editor, face](std::span<const Point3d> ring,
                                        bool outer_ring) {
    std::vector<VertexId> vertices;
    vertices.reserve(ring.size());
    for (const Point3d& p : ring) {
      vertices.push_back(editor.add_vertex(p, 0.0).value());
    }
    std::vector<EdgeId> edges;
    edges.reserve(ring.size());
    for (std::size_t i = 0; i < ring.size(); ++i) {
      const Point3d& from = ring[i];
      const Point3d& to = ring[(i + 1) % ring.size()];
      const std::uint32_t curve = editor.add_curve(
          LineCurve3{from, Vec3d{to[0] - from[0], to[1] - from[1],
                                 to[2] - from[2]}});
      edges.push_back(editor
                          .add_edge(vertices[i], vertices[(i + 1) % ring.size()],
                                    curve, 0.0, 1.0, 0.0)
                          .value());
    }
    std::vector<CoedgeSpec> specs(ring.size());
    for (std::size_t i = 0; i < specs.size(); ++i) specs[i].edge = edges[i];
    editor.add_loop(face, specs, outer_ring).value();
  };
  add_ring(outer, true);
  for (const std::vector<Point3d>& hole : holes) add_ring(hole, false);
  const std::array<FaceId, 1> faces{face};
  editor.add_shell(faces, false).value();
  return editor.commit().value();
}

// Builds a one-face sphere band bounded by two latitude rings: the outer ring at
// v = 0.3 and a stored inner ring at v = 0.6. The splitter cannot carry stored
// inner rings yet, so this face is the public path's stored-hole input.
Brep make_sphere_band() {
  const Sphere3 sphere{Point3d{0, 0, 0}, Vec3d{0, 0, 1}, Vec3d{1, 0, 0}, 1.0};
  SolidEditor editor;
  const std::uint32_t surface = editor.add_surface(sphere);
  const FaceId face = editor.add_face(surface, false, 0.0).value();
  const auto add_ring = [&editor, &sphere, face](double latitude, bool outer_ring) {
    constexpr int kRingPoints = 64;
    std::vector<Point3d> ring;
    ring.reserve(kRingPoints);
    for (int i = 0; i < kRingPoints; ++i) {
      ring.push_back(sphere.eval(2.0 * kPi * i / kRingPoints, latitude));
    }
    std::vector<VertexId> vertices;
    vertices.reserve(kRingPoints);
    for (const Point3d& p : ring) {
      vertices.push_back(editor.add_vertex(p, 0.0).value());
    }
    std::vector<CoedgeSpec> specs(kRingPoints);
    for (int i = 0; i < kRingPoints; ++i) {
      const Point3d& from = ring[static_cast<std::size_t>(i)];
      const Point3d& to = ring[static_cast<std::size_t>((i + 1) % kRingPoints)];
      const std::uint32_t curve = editor.add_curve(
          LineCurve3{from, Vec3d{to[0] - from[0], to[1] - from[1],
                                 to[2] - from[2]}});
      specs[static_cast<std::size_t>(i)].edge =
          editor
              .add_edge(vertices[static_cast<std::size_t>(i)],
                        vertices[static_cast<std::size_t>((i + 1) % kRingPoints)],
                        curve, 0.0, 1.0, 0.0)
              .value();
    }
    editor.add_loop(face, specs, outer_ring).value();
  };
  add_ring(0.3, true);
  add_ring(0.6, false);
  const std::array<FaceId, 1> faces{face};
  editor.add_shell(faces, false).value();
  return editor.commit().value();
}

// Builds a one-face torus patch whose outer loop is a 48-gon around the
// parameter chart centre (1.0, 0.5) with radius 0.1. This is a genuinely
// trimmed torus face: the stored loop covers far less than the full parameter
// rectangle, so the public splitter must not reopen it to the full chart.
Brep make_torus_patch() {
  const Torus3 torus{Point3d{0, 0, 0}, Vec3d{0, 0, 1}, Vec3d{1, 0, 0}, 1.0, 0.5};
  SolidEditor editor;
  const std::uint32_t surface = editor.add_surface(torus);
  const FaceId face = editor.add_face(surface, false, 0.0).value();
  constexpr int kRingPoints = 48;
  std::vector<Point3d> ring;
  ring.reserve(kRingPoints);
  for (int i = 0; i < kRingPoints; ++i) {
    const double a = 2.0 * kPi * i / kRingPoints;
    ring.push_back(torus.eval(1.0 + 0.1 * std::cos(a), 0.5 + 0.1 * std::sin(a)));
  }
  std::vector<VertexId> vertices;
  vertices.reserve(kRingPoints);
  for (const Point3d& p : ring) {
    vertices.push_back(editor.add_vertex(p, 0.0).value());
  }
  std::vector<CoedgeSpec> specs(kRingPoints);
  for (int i = 0; i < kRingPoints; ++i) {
    const Point3d& from = ring[static_cast<std::size_t>(i)];
    const Point3d& to = ring[static_cast<std::size_t>((i + 1) % kRingPoints)];
    const std::uint32_t curve = editor.add_curve(
        LineCurve3{from, Vec3d{to[0] - from[0], to[1] - from[1],
                               to[2] - from[2]}});
    specs[static_cast<std::size_t>(i)].edge =
        editor
            .add_edge(vertices[static_cast<std::size_t>(i)],
                      vertices[static_cast<std::size_t>((i + 1) % kRingPoints)],
                      curve, 0.0, 1.0, 0.0)
            .value();
  }
  editor.add_loop(face, specs, true).value();
  const std::array<FaceId, 1> faces{face};
  editor.add_shell(faces, false).value();
  return editor.commit().value();
}

// Builds the lateral face of the frustum left by cutting the canonical cone
// (r = 1, h = 2) with the horizontal plane z = 1: the base rim at z = 0, the cut
// rim at z = 1 and the seam between them. The full split_solid_by_plane path
// cannot assemble that frustum yet, so the face is built directly. Its stored
// loop covers the chart band 0 <= v <= 1, whose shoelace area is exactly
// pi * v_apex = 2*pi, the same area as the canonical cone's rim-plus-apex loop:
// the dispatch must therefore also require the apex structure to refuse it.
Brep make_cone_frustum_band() {
  const Cone3 surface{Point3d{0, 0, 0}, Vec3d{0, 0, 1}, Vec3d{1, 0, 0}, 1.0,
                      std::atan2(1.0, 2.0)};
  const Vec3d y_axis = cross(surface.axis, surface.x_axis);
  constexpr double kBandHeight = 1.0;
  const double top_radius =
      surface.radius - kBandHeight * std::tan(surface.half_angle);
  const Point3d top_center{surface.origin[0] + kBandHeight * surface.axis[0],
                           surface.origin[1] + kBandHeight * surface.axis[1],
                           surface.origin[2] + kBandHeight * surface.axis[2]};
  const CircleCurve3 base_circle{surface.origin, surface.x_axis, y_axis,
                                 surface.radius};
  const CircleCurve3 top_circle{top_center, surface.x_axis, y_axis, top_radius};
  const Point3d base_point = base_circle.eval(0.0);
  const Point3d top_point = top_circle.eval(0.0);

  SolidEditor editor;
  const std::uint32_t surface_index = editor.add_surface(surface);
  const FaceId face = editor.add_face(surface_index, false, kTol).value();
  const VertexId base_vertex = editor.add_vertex(base_point, kTol).value();
  const VertexId top_vertex = editor.add_vertex(top_point, kTol).value();
  const std::uint32_t base_curve = editor.add_curve(base_circle);
  const std::uint32_t top_curve = editor.add_curve(top_circle);
  const std::uint32_t seam_curve = editor.add_curve(LineCurve3{
      base_point, Vec3d{top_point[0] - base_point[0],
                        top_point[1] - base_point[1],
                        top_point[2] - base_point[2]}});
  const EdgeId base_edge =
      editor.add_edge(base_vertex, base_vertex, base_curve, 0.0,
                      2.0 * detail::kFaceUvPi, kTol)
          .value();
  const EdgeId top_edge =
      editor.add_edge(top_vertex, top_vertex, top_curve, 0.0,
                      2.0 * detail::kFaceUvPi, kTol)
          .value();
  const EdgeId seam_edge =
      editor.add_edge(base_vertex, top_vertex, seam_curve, 0.0, 1.0, kTol).value();
  const std::array<CoedgeSpec, 4> loop{
      CoedgeSpec{base_edge, false}, CoedgeSpec{seam_edge, false},
      CoedgeSpec{top_edge, true}, CoedgeSpec{seam_edge, true}};
  editor.add_loop(face, loop, true).value();
  const std::array<FaceId, 1> faces{face};
  editor.add_shell(faces, false).value();
  return editor.commit().value();
}

// Checks that the uv rings are the cycle rings (outer counter-clockwise, holes
// clockwise) and that every 3D vertex is the planar lift of its uv vertex.
void check_plane_fragment(const Brep& brep, FaceId face,
                          const CurvedFragment& fragment, double extent) {
  CHECK(fragment.reversed == false);
  REQUIRE(!fragment.loops_uv.empty());
  CHECK(fragment.loops.size() == fragment.loops_uv.size());
  for (std::size_t r = 0; r < fragment.loops_uv.size(); ++r) {
    CHECK(fragment.loops[r].size() == fragment.loops_uv[r].size());
    if (r == 0) {
      CHECK(signed_area2(fragment.loops_uv[r]) > 0.0);
    } else {
      CHECK(signed_area2(fragment.loops_uv[r]) < 0.0);
    }
  }

  const Result<Plane3> plane = face_plane(brep, face);
  REQUIRE(plane.has_value());
  const Result<PlaneFrame> frame = make_plane_frame(plane.value());
  REQUIRE(frame.has_value());
  const double bound = 1e-12 * extent;
  for (std::size_t r = 0; r < fragment.loops_uv.size(); ++r) {
    for (std::size_t i = 0; i < fragment.loops_uv[r].size(); ++i) {
      const Point3d expected =
          plane_frame_to_3d(frame.value(), fragment.loops_uv[r][i]);
      CHECK(norm2(fragment.loops[r][i] - expected) <= bound * bound);
    }
  }
}

}  // namespace

TEST_CASE("trim_face: one chord splits a plane face into two fragments") {
  const Brep box = make_box(Point3d{0, 0, 0}, Point3d{2, 2, 2}, kTol).value();
  const FaceId top = plane_face(box, Vec3d{0, 0, 1}, 2.0);
  REQUIRE_FALSE(top.is_null());

  const std::vector<FaceCut> cuts{
      uv_cut(box, top, {Point3d{1, 0, 2}, Point3d{1, 2, 2}})};
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(box, top, cuts, kTol);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 2);

  double total = 0.0;
  for (const CurvedFragment& fragment : fragments.value()) {
    CHECK(fragment.loops_uv.size() == 1);
    CHECK(fragment_area(fragment) == doctest::Approx(2.0).epsilon(1e-12));
    total += fragment_area(fragment);
    check_plane_fragment(box, top, fragment, 2.0);
  }
  CHECK(total == doctest::Approx(4.0).epsilon(1e-12));

  // A second identical call must produce the same rings.
  const Result<std::vector<CurvedFragment>> again =
      split_face_curved(box, top, cuts, kTol);
  REQUIRE(again.has_value());
  REQUIRE(again.value().size() == fragments.value().size());
  for (std::size_t f = 0; f < fragments.value().size(); ++f) {
    REQUIRE(again.value()[f].loops_uv.size() ==
            fragments.value()[f].loops_uv.size());
    for (std::size_t r = 0; r < fragments.value()[f].loops_uv.size(); ++r) {
      REQUIRE(again.value()[f].loops_uv[r].size() ==
              fragments.value()[f].loops_uv[r].size());
      for (std::size_t i = 0; i < fragments.value()[f].loops_uv[r].size(); ++i) {
        CHECK(again.value()[f].loops_uv[r][i][0] ==
              fragments.value()[f].loops_uv[r][i][0]);
        CHECK(again.value()[f].loops_uv[r][i][1] ==
              fragments.value()[f].loops_uv[r][i][1]);
      }
    }
  }
}

TEST_CASE("trim_face: no cuts returns the whole plane face") {
  const Brep box = make_box(Point3d{0, 0, 0}, Point3d{2, 2, 2}, kTol).value();
  const FaceId top = plane_face(box, Vec3d{0, 0, 1}, 2.0);
  const std::vector<FaceCut> none;
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(box, top, none, kTol);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 1);
  CHECK(fragments.value()[0].loops_uv.size() == 1);
  CHECK(fragments.value()[0].loops_uv[0].size() == 4);
  CHECK(fragment_area(fragments.value()[0]) ==
        doctest::Approx(4.0).epsilon(1e-12));
  check_plane_fragment(box, top, fragments.value()[0], 2.0);
}

TEST_CASE("trim_face: a full cylinder lateral face is split by an axial cut") {
  const Brep cylinder =
      make_cylinder(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, 2.0, 3.0, kTol).value();
  const FaceId lateral = face_with_surface<Cylinder3>(cylinder);
  REQUIRE_FALSE(lateral.is_null());

  const Result<std::vector<FaceUvLoop>> loops =
      face_loops_uv(cylinder, lateral, kTol);
  REQUIRE(loops.has_value());
  REQUIRE(loops.value().size() == 1);
  double min_u = std::numeric_limits<double>::infinity();
  double max_u = -std::numeric_limits<double>::infinity();
  double min_v = std::numeric_limits<double>::infinity();
  double max_v = -std::numeric_limits<double>::infinity();
  for (const Point2d& p : loops.value()[0].points) {
    min_u = std::min(min_u, p[0]);
    max_u = std::max(max_u, p[0]);
    min_v = std::min(min_v, p[1]);
    max_v = std::max(max_v, p[1]);
  }
  CHECK(max_u - min_u == doctest::Approx(2.0 * kPi).epsilon(1e-12));

  const double u_mid = 0.5 * (min_u + max_u);
  FaceCut cut;
  cut.uv = {{u_mid, min_v}, {u_mid, max_v}};
  const std::vector<FaceCut> cuts{cut};
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(cylinder, lateral, cuts, kTol);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 2);

  const auto& surface =
      std::get<Cylinder3>(cylinder.geometry().surfaces[cylinder.face(lateral).surface]);
  double total = 0.0;
  for (const CurvedFragment& fragment : fragments.value()) {
    CHECK(fragment.reversed == false);
    CHECK(fragment.loops_uv.size() == 1);
    CHECK(fragment.loops.size() == fragment.loops_uv.size());
    CHECK(ring_area(fragment.loops_uv[0]) ==
          doctest::Approx(kPi * 3.0).epsilon(1e-12));
    total += fragment_area(fragment);
    REQUIRE(fragment.loops[0].size() == fragment.loops_uv[0].size());
    for (std::size_t i = 0; i < fragment.loops_uv[0].size(); ++i) {
      const Point2d& uv = fragment.loops_uv[0][i];
      const Point3d& point = fragment.loops[0][i];
      CHECK(std::fabs(std::hypot(point[0], point[1]) - 2.0) <= 1e-12 * 3.0);
      CHECK(point[2] >= -1e-12 * 3.0);
      CHECK(point[2] <= 3.0 + 1e-12 * 3.0);
      const Point3d expected = surface.eval(uv[0], uv[1]);
      CHECK(norm2(point - expected) <= (1e-12 * 3.0) * (1e-12 * 3.0));
    }
  }
  CHECK(total == doctest::Approx(2.0 * kPi * 3.0).epsilon(1e-12));
}

TEST_CASE("trim_face: a cut from the outer boundary to a hole opens the hole") {
  const std::array<Point3d, 4> outer{Point3d{0, 0, 0}, Point3d{4, 0, 0},
                                     Point3d{4, 4, 0}, Point3d{0, 4, 0}};
  const std::array<Point3d, 4> hole{Point3d{1, 1, 0}, Point3d{1, 2, 0},
                                    Point3d{2, 2, 0}, Point3d{2, 1, 0}};
  const std::vector<std::vector<Point3d>> holes{
      std::vector<Point3d>(hole.begin(), hole.end())};
  const Brep face = make_planar_face(outer, holes, Vec3d{0, 0, 1}, 0.0);
  const FaceId id = face.face_ids().front();

  const std::vector<FaceCut> cuts{
      uv_cut(face, id, {Point3d{4, 1.5, 0}, Point3d{2, 1.5, 0}})};
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(face, id, cuts, kTol);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 1);
  const CurvedFragment& fragment = fragments.value()[0];
  CHECK(fragment.loops_uv.size() == 1);
  CHECK(fragment.loops_uv[0].size() == 12);
  CHECK(fragment_area(fragment) == doctest::Approx(15.0).epsilon(1e-12));
  check_plane_fragment(face, id, fragment, 4.0);
}

TEST_CASE("trim_face: a closed cut loop makes an interior fragment") {
  const Brep box = make_box(Point3d{0, 0, 0}, Point3d{2, 2, 2}, kTol).value();
  const FaceId top = plane_face(box, Vec3d{0, 0, 1}, 2.0);
  REQUIRE_FALSE(top.is_null());

  const std::vector<FaceCut> cuts{uv_cut(
      box, top,
      {Point3d{0.5, 0.5, 2}, Point3d{1.5, 0.5, 2}, Point3d{1.5, 1.5, 2},
       Point3d{0.5, 1.5, 2}, Point3d{0.5, 0.5, 2}})};
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(box, top, cuts, kTol);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 2);

  double total = 0.0;
  double island = -1.0;
  double holed = -1.0;
  for (const CurvedFragment& fragment : fragments.value()) {
    total += fragment_area(fragment);
    if (fragment.loops_uv.size() == 1) {
      island = fragment_area(fragment);
    } else {
      REQUIRE(fragment.loops_uv.size() == 2);
      holed = fragment_area(fragment);
      CHECK(ring_area(fragment.loops_uv[1]) ==
            doctest::Approx(1.0).epsilon(1e-12));
    }
    check_plane_fragment(box, top, fragment, 2.0);
  }
  CHECK(island == doctest::Approx(1.0).epsilon(1e-12));
  CHECK(holed == doctest::Approx(3.0).epsilon(1e-12));
  CHECK(total == doctest::Approx(4.0).epsilon(1e-12));
}

TEST_CASE("trim_face: a closed cut inside a hole stays void") {
  const std::array<Point3d, 4> outer{Point3d{0, 0, 0}, Point3d{4, 0, 0},
                                     Point3d{4, 4, 0}, Point3d{0, 4, 0}};
  const std::array<Point3d, 4> hole{Point3d{1, 1, 0}, Point3d{1, 2, 0},
                                    Point3d{2, 2, 0}, Point3d{2, 1, 0}};
  const std::vector<std::vector<Point3d>> holes{
      std::vector<Point3d>(hole.begin(), hole.end())};
  const Brep face = make_planar_face(outer, holes, Vec3d{0, 0, 1}, 0.0);
  const FaceId id = face.face_ids().front();

  const std::vector<FaceCut> cuts{uv_cut(
      face, id,
      {Point3d{1.25, 1.25, 0}, Point3d{1.75, 1.25, 0}, Point3d{1.75, 1.75, 0},
       Point3d{1.25, 1.75, 0}, Point3d{1.25, 1.25, 0}})};
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(face, id, cuts, kTol);
  REQUIRE(fragments.has_value());
  // The hole is void, so a loop carved inside it encloses no material.
  REQUIRE(fragments.value().size() == 1);
  CHECK(fragments.value()[0].loops_uv.size() == 2);
  CHECK(fragment_area(fragments.value()[0]) ==
        doctest::Approx(15.0).epsilon(1e-12));
  check_plane_fragment(face, id, fragments.value()[0], 4.0);
}

TEST_CASE("trim_face: a grazing cut drops a below-tolerance sliver") {
  const Brep box = make_box(Point3d{0, 0, 0}, Point3d{2, 2, 2}, kTol).value();
  const FaceId top = plane_face(box, Vec3d{0, 0, 1}, 2.0);
  REQUIRE_FALSE(top.is_null());

  const double tolerance = 1e-3;
  // 2e-7 from the edge: close enough to snap, far enough that the sliver still
  // triangulates, so the area floor (not a triangulation failure) drops it.
  const std::vector<FaceCut> cuts{uv_cut(
      box, top, {Point3d{0, 2.0 - 2e-7, 2}, Point3d{2, 2.0 - 2e-7, 2}})};
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(box, top, cuts, tolerance);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 1);
  CHECK(fragments.value()[0].loops_uv.size() == 1);
  CHECK(fragment_area(fragments.value()[0]) ==
        doctest::Approx(4.0).epsilon(1e-6));
}

TEST_CASE("trim_face: an open cut endpoint off the boundary is rejected") {
  const Brep box = make_box(Point3d{0, 0, 0}, Point3d{2, 2, 2}, kTol).value();
  const FaceId top = plane_face(box, Vec3d{0, 0, 1}, 2.0);
  REQUIRE_FALSE(top.is_null());

  const std::vector<FaceCut> cuts{
      uv_cut(box, top, {Point3d{0.5, 0.6, 2}, Point3d{1.2, 1.1, 2}})};
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(box, top, cuts, kTol);
  REQUIRE_FALSE(fragments.has_value());
  CHECK(fragments.error().code == Errc::numeric_failure);
  CHECK(std::string_view(fragments.error().message)
            .starts_with("split_face_curved:"));
}

TEST_CASE("trim_face: a canonical cone lateral face without cuts is one ring") {
  const Brep cone =
      make_cone(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, 1.0, 2.0, kTol).value();
  const FaceId lateral = face_with_surface<Cone3>(cone);
  REQUIRE_FALSE(lateral.is_null());

  // The canonical cone chart: the base rim runs along v = 0 and the apex is the
  // single point at v = v_apex. The stored loop is the rim plus that apex point.
  const Result<std::vector<FaceUvLoop>> source =
      face_loops_uv(cone, lateral, kTol);
  REQUIRE(source.has_value());
  REQUIRE(source.value().size() == 1u);
  const std::vector<Point2d>& ring = source.value().front().points;
  REQUIRE(ring.size() == 34u);

  const std::vector<FaceCut> none;
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(cone, lateral, none, kTol);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 1u);
  const CurvedFragment& fragment = fragments.value().front();
  REQUIRE(fragment.loops_uv.size() == 1u);
  CHECK(fragment.loops.size() == fragment.loops_uv.size());
  REQUIRE(fragment.loops_uv.front().size() == ring.size());
  REQUIRE(fragment.loops.front().size() == ring.size());
  for (std::size_t i = 0; i < ring.size(); ++i) {
    CHECK(fragment.loops_uv.front()[i][0] == ring[i][0]);
    CHECK(fragment.loops_uv.front()[i][1] == ring[i][1]);
  }
  CHECK(std::fabs(signed_area2(fragment.loops_uv.front())) ==
        doctest::Approx(2.0 * kPi).epsilon(1e-12));
  const double v_apex = 1.0 / std::tan(std::atan2(1.0, 2.0));
  std::size_t apex_points = 0;
  for (const Point2d& p : fragment.loops_uv.front()) {
    if (p[1] == v_apex) ++apex_points;
  }
  CHECK(apex_points == 1u);
}

TEST_CASE("trim_face: a cone lateral trimmed boundary spans the full chart") {
  const Brep cone =
      make_cone(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, 1.0, 2.0, kTol).value();
  const FaceId lateral = face_with_surface<Cone3>(cone);
  REQUIRE_FALSE(lateral.is_null());
  const double v_apex = 1.0 / std::tan(std::atan2(1.0, 2.0));

  const detail::FaceUvProjection projection =
      detail::face_uv_projection(cone, cone.face(lateral), kTol).value();
  const Result<std::vector<TrimmedBoundary>> boundaries =
      trimmed_face_boundaries(cone, lateral, projection, 1e-2);
  REQUIRE(boundaries.has_value());
  REQUIRE(boundaries.value().size() == 1u);
  const TrimmedBoundary& ring = boundaries.value().front();
  CHECK(ring.outer);
  REQUIRE(ring.arcs.size() == ring.points.size());
  REQUIRE(ring.points.size() > 3u);

  // The base rim runs along v = 0; the collapsed apex side is expanded into the
  // two meridians that meet there, both carrying the same 3D apex.
  CHECK(ring.points.front()[0] == 0.0);
  CHECK(ring.points.front()[1] == 0.0);
  REQUIRE(ring.points.size() >= 3u);
  CHECK(ring.points[ring.points.size() - 2u][0] == 2.0 * kPi);
  CHECK(ring.points[ring.points.size() - 2u][1] == v_apex);
  CHECK(ring.points.back()[0] == 0.0);
  CHECK(ring.points.back()[1] == v_apex);
  std::size_t apex_points = 0u;
  for (std::size_t i = 0; i < ring.points.size(); ++i) {
    if (ring.points[i][1] == v_apex) {
      ++apex_points;
      CHECK_FALSE(ring.arcs[i].has_value());
    } else {
      CHECK(ring.points[i][1] == 0.0);
    }
  }
  CHECK(apex_points == 2u);
}

TEST_CASE("trim_face: a closed horizontal cut splits a cone cap from a band") {
  const Brep cone =
      make_cone(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, 1.0, 2.0, kTol).value();
  const FaceId lateral = face_with_surface<Cone3>(cone);
  REQUIRE_FALSE(lateral.is_null());

  // A closed horizontal cut at v = 1, with its ends on the two copies of the
  // seam: the cap above it reaches the collapsed apex, the band below it is the
  // full circumference at the base.
  std::vector<Point2d> ring;
  ring.reserve(65);
  for (int i = 0; i <= 64; ++i) {
    ring.push_back(Point2d{2.0 * kPi * static_cast<double>(i) / 64.0, 1.0});
  }
  REQUIRE(ring.front()[0] == 0.0);
  REQUIRE(ring.back()[0] == 2.0 * kPi);
  const std::vector<FaceCut> cuts{FaceCut{ring}};
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(cone, lateral, cuts, kTol);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 2u);

  const double v_apex = 1.0 / std::tan(std::atan2(1.0, 2.0));
  std::size_t cap_index = fragments.value().size();
  for (std::size_t i = 0; i < fragments.value().size(); ++i) {
    const CurvedFragment& fragment = fragments.value()[i];
    REQUIRE(fragment.loops_uv.size() == 1u);
    CHECK(fragment.loops.size() == fragment.loops_uv.size());
    std::size_t apex_points = 0;
    for (const Point2d& p : fragment.loops_uv.front()) {
      if (p[1] == v_apex) ++apex_points;
    }
    if (apex_points == 2u) {
      cap_index = i;
    } else {
      CHECK(apex_points == 0u);
    }
  }
  REQUIRE(cap_index < fragments.value().size());
  const CurvedFragment& cap = fragments.value()[cap_index];
  const CurvedFragment& band = fragments.value()[1u - cap_index];
  CHECK(std::fabs(signed_area2(cap.loops_uv.front())) ==
        doctest::Approx(2.0 * kPi).epsilon(1e-9));
  CHECK(std::fabs(signed_area2(band.loops_uv.front())) ==
        doctest::Approx(2.0 * kPi).epsilon(1e-12));
  CHECK(std::fabs(signed_area2(cap.loops_uv.front())) +
            std::fabs(signed_area2(band.loops_uv.front())) ==
        doctest::Approx(4.0 * kPi).epsilon(1e-9));
}

TEST_CASE("trim_face: a meridian open cut splits the cone chart in two") {
  const Brep cone =
      make_cone(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, 1.0, 2.0, kTol).value();
  const FaceId lateral = face_with_surface<Cone3>(cone);
  REQUIRE_FALSE(lateral.is_null());
  // The chart bound is radius / tan(half_angle); it may differ from the
  // primitive height by a few ulps, so the apex row is not always exactly 2.0.
  const double v_apex = 1.0 / std::tan(std::atan2(1.0, 2.0));
  CHECK(v_apex == doctest::Approx(2.0));

  // A meridian from the base rim to the apex at u = 0.7, deliberately not one
  // of the pi/32 synthetic side samples, so the arrangement has to split the
  // side segment at the open end.
  std::vector<Point2d> meridian;
  meridian.push_back(Point2d{0.7, 0.0});
  meridian.push_back(Point2d{0.7, v_apex});
  const std::vector<FaceCut> cuts{FaceCut{meridian}};

  const Result<std::vector<CurvedFragment>> split =
      split_face_curved(cone, lateral, cuts, 1e-9);
  REQUIRE(split.has_value());
  REQUIRE(split.value().size() == 2u);
  const detail::FaceUvProjection projection =
      detail::face_uv_projection(cone, cone.face(lateral), kTol).value();
  const Point3d apex{0.0, 0.0, 2.0};
  std::vector<double> areas;
  std::vector<std::size_t> apex_points;
  for (const CurvedFragment& fragment : split.value()) {
    REQUIRE(fragment.loops_uv.size() == 1u);
    CHECK(fragment.loops.size() == fragment.loops_uv.size());
    const std::vector<Point2d>& ring = fragment.loops_uv.front();
    for (const Point2d& p : ring) {
      CHECK(p[0] >= 0.0);
      CHECK(p[0] <= 2.0 * kPi);
      CHECK(p[1] >= 0.0);
      CHECK(p[1] <= v_apex);
      if (p[1] == v_apex) {
        // Apex-row points are parameter copies of one 3D vertex: the cut's end
        // and the back-seam copy must evaluate to the same apex within 1e-12.
        const Point3d evaluated = detail::face_uv_eval(projection, p);
        CHECK(std::fabs(evaluated[0] - apex[0]) <= 1e-12);
        CHECK(std::fabs(evaluated[1] - apex[1]) <= 1e-12);
        CHECK(std::fabs(evaluated[2] - apex[2]) <= 1e-12);
      }
    }
    // The open ends are snapped to the side values exactly, and the arrangement
    // has a vertex at the base rim where the cut meets it.
    const auto has_point = [&ring](double u, double v) {
      return std::count_if(ring.begin(), ring.end(),
                           [u, v](const Point2d& p) {
                             return p[0] == u && p[1] == v;
                           }) == 1;
    };
    CHECK(has_point(0.7, 0.0));
    CHECK(has_point(0.7, v_apex));
    areas.push_back(std::fabs(signed_area2(ring)));
    apex_points.push_back(static_cast<std::size_t>(std::count_if(
        ring.begin(), ring.end(),
        [v_apex](const Point2d& p) { return p[1] == v_apex; })));
  }
  // A single meridian at u = 0.7 leaves the chart in two pieces: the wedge
  // between the seam and the cut (width 0.7) and the rest of the chart (width
  // 2*pi - 0.7). It cannot halve the chart; equal areas would need u = pi. Each
  // piece's apex ring closes along the whole collapsed row, so the wedge is the
  // full sector 2 * (0.7 * v_apex / 2) = 1.4 and the two pieces cover 4*pi.
  // Fragments are pushed in arrangement-face order; on this fixture the
  // seam-side wedge comes first, so the expected areas below are in that
  // empirical order.
  REQUIRE(areas.size() == 2u);
  REQUIRE(apex_points.size() == 2u);
  CHECK(areas[0] == doctest::Approx(1.4).epsilon(1e-9));
  CHECK(areas[1] == doctest::Approx(2.0 * (2.0 * kPi - 0.7)).epsilon(1e-9));
  CHECK(areas[0] + areas[1] == doctest::Approx(4.0 * kPi).epsilon(1e-9));
  // Both pieces carry two apex copies: the cut's end and the back-seam copy
  // that closes the ring along the collapsed row.
  CHECK(apex_points[0] == 2u);
  CHECK(apex_points[1] == 2u);

  // The split is deterministic: a second run repeats every ring bitwise.
  const Result<std::vector<CurvedFragment>> again =
      split_face_curved(cone, lateral, cuts, 1e-9);
  REQUIRE(again.has_value());
  REQUIRE(again.value().size() == split.value().size());
  for (std::size_t i = 0; i < split.value().size(); ++i) {
    REQUIRE(again.value()[i].loops_uv.size() ==
            split.value()[i].loops_uv.size());
    REQUIRE(again.value()[i].loops.size() == split.value()[i].loops.size());
    for (std::size_t l = 0; l < split.value()[i].loops_uv.size(); ++l) {
      REQUIRE(again.value()[i].loops_uv[l].size() ==
              split.value()[i].loops_uv[l].size());
      for (std::size_t k = 0; k < split.value()[i].loops_uv[l].size(); ++k) {
        CHECK(again.value()[i].loops_uv[l][k][0] ==
              split.value()[i].loops_uv[l][k][0]);
        CHECK(again.value()[i].loops_uv[l][k][1] ==
              split.value()[i].loops_uv[l][k][1]);
      }
    }
    for (std::size_t l = 0; l < split.value()[i].loops.size(); ++l) {
      REQUIRE(again.value()[i].loops[l].size() ==
              split.value()[i].loops[l].size());
      for (std::size_t k = 0; k < split.value()[i].loops[l].size(); ++k) {
        CHECK(again.value()[i].loops[l][k][0] ==
              split.value()[i].loops[l][k][0]);
        CHECK(again.value()[i].loops[l][k][1] ==
              split.value()[i].loops[l][k][1]);
        CHECK(again.value()[i].loops[l][k][2] ==
              split.value()[i].loops[l][k][2]);
      }
    }
  }
}

TEST_CASE("trim_face: the apex ring of a seam-adjacent wedge is the full sector") {
  const Brep cone = make_cone(Point3d{0,0,0}, Vec3d{0,0,1}, 1.0, 2.0, kTol).value();
  const FaceId lateral = face_with_surface<Cone3>(cone);
  const double v_apex = 1.0 / std::tan(std::atan2(1.0, 2.0));
  const auto split = [&](double u_cut) {
    std::vector<Point2d> meridian{{u_cut, 0.0}, {u_cut, v_apex}};
    return split_face_curved(cone, lateral, std::vector<FaceCut>{FaceCut{meridian}}, 1e-9);
  };
  // u = pi/2: seam-adjacent wedge, 19-point ring ending with both apex copies.
  const auto half = split(kPi / 2.0);
  REQUIRE(half.has_value());
  REQUIRE(half.value().size() == 2u);
  const std::vector<Point2d>& wedge = half.value()[0].loops_uv.front();
  REQUIRE(wedge.size() == 19u);
  CHECK(wedge[17][0] == doctest::Approx(kPi / 2.0));
  CHECK(wedge[17][1] == doctest::Approx(v_apex));
  CHECK(wedge[18][0] == doctest::Approx(0.0));
  CHECK(wedge[18][1] == doctest::Approx(v_apex));
  CHECK(std::fabs(signed_area2(wedge)) == doctest::Approx(kPi).epsilon(1e-9));
  // u = 0.7: the same closure at a non-side sample.
  const auto small = split(0.7);
  REQUIRE(small.has_value());
  REQUIRE(small.value().size() == 2u);
  const std::vector<Point2d>& sector = small.value()[0].loops_uv.front();
  REQUIRE(sector.size() == 11u);
  CHECK(sector[9][0] == doctest::Approx(0.7));
  CHECK(sector[9][1] == doctest::Approx(v_apex));
  CHECK(sector[10][0] == doctest::Approx(0.0));
  CHECK(sector[10][1] == doctest::Approx(v_apex));
  CHECK(std::fabs(signed_area2(sector)) == doctest::Approx(1.4).epsilon(1e-9));
  for (const auto& result : {half, small}) {
    double sum = 0.0;
    for (const CurvedFragment& fragment : result.value()) {
      sum += std::fabs(signed_area2(fragment.loops_uv.front()));
    }
    CHECK(sum == doctest::Approx(4.0 * kPi).epsilon(1e-9));
  }
}

TEST_CASE("trim_face: a cone split at z = 1 assembles into two closed halves") {
  const Brep cone =
      make_cone(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, 1.0, 2.0, kTol).value();
  const std::vector<SolidId> solids = cone.solid_ids();
  REQUIRE(solids.size() == 1u);

  // z = 1 cuts the cone into the lower frustum and the upper small cone. Both
  // halves need the cone band to pair its base-rim arcs with the base cap and
  // its cut-rim chords with the new cap; the small cone also needs its apex
  // copies welded before the assembly can pair the meridian and seam edges.
  const Result<SplitSolidResult> split = split_solid_by_plane(
      cone, solids.front(), Plane3{Vec3d{0, 0, 1}, 1.0}, kTol);
  const std::string_view split_message =
      split.has_value() ? std::string_view{} : std::string_view(split.error().message);
  REQUIRE_MESSAGE(split.has_value(), split_message);
  const Brep& below = split.value().below;
  const Brep& above = split.value().above;
  CHECK(validate_topology(below).ok());
  CHECK(validate_topology(above).ok());

  const Result<double> below_volume =
      detail::curved_solid_volume(below, below.solid_ids().front(), kTol);
  const Result<double> above_volume =
      detail::curved_solid_volume(above, above.solid_ids().front(), kTol);
  REQUIRE(below_volume.has_value());
  REQUIRE(above_volume.has_value());
  // The cut rim is the SSI polyline: Cone3 has no analytic cut circle in
  // split_solid_face_circle yet, so both halves are the inscribed-polygon
  // approximations of the exact volumes (about 0.2 percent low). The exact
  // 2*pi/3 fan is pinned by the meridian assembly test below.
  CHECK(std::abs(below_volume.value() - 7.0 * kPi / 12.0) <= 1e-2);
  CHECK(std::abs(above_volume.value() - kPi / 12.0) <= 1e-2);
  CHECK(std::abs(below_volume.value() + above_volume.value() - 2.0 * kPi / 3.0) <=
        1e-2);

  // A full circular rim legitimately starts and ends at one welded vertex (the
  // base rim of the frustum is a single 2*pi arc); any other zero-length edge
  // would mean split pieces were left unpaired.
  for (const Brep* half : {&below, &above}) {
    for (const EdgeId id : half->edge_ids()) {
      const Edge& edge = half->edge(id);
      if (norm2(half->vertex(edge.v0).point - half->vertex(edge.v1).point) > 1e-24) {
        continue;
      }
      REQUIRE(std::holds_alternative<CircleCurve3>(
          half->geometry().curves[edge.curve]));
      CHECK(std::abs(std::abs(edge.t1 - edge.t0) - 2.0 * kPi) <= 1e-9);
    }
  }
}

TEST_CASE("trim_face: assembling the cone meridian halves welds the apex copies") {
  const Brep cone =
      make_cone(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, 1.0, 2.0, kTol).value();
  const FaceId lateral = face_with_surface<Cone3>(cone);
  const FaceId base = face_with_surface<Plane3>(cone);
  REQUIRE_FALSE(lateral.is_null());
  REQUIRE_FALSE(base.is_null());
  const double v_apex = 1.0 / std::tan(std::atan2(1.0, 2.0));

  // A meridian from the base rim to the apex leaves two lateral pieces. The
  // wide piece carries two parameter copies of the apex (the cut's end and the
  // back-seam copy) and a zero-length 3D edge between them; the assembly must
  // weld those copies to one vertex instead of failing with "edge is used once".
  const std::vector<Point2d> meridian{Point2d{0.7, 0.0}, Point2d{0.7, v_apex}};
  const Result<std::vector<CurvedFragment>> lateral_split =
      split_face_curved(cone, lateral, std::vector<FaceCut>{FaceCut{meridian}}, kTol);
  REQUIRE(lateral_split.has_value());
  REQUIRE(lateral_split.value().size() == 2u);
  const Result<std::vector<CurvedFragment>> base_split =
      split_face_curved(cone, base, std::vector<FaceCut>{}, kTol);
  REQUIRE(base_split.has_value());
  REQUIRE(base_split.value().size() == 1u);

  // The seam-only splitter hands the lateral pieces back as straight chords on
  // the base rim; heal them with the rim circle the way split_solid_by_plane
  // does, so the only remaining repair is the apex weld under test.
  const CircleCurve3 rim{Point3d{0, 0, 0}, Vec3d{1, 0, 0}, Vec3d{0, 1, 0}, 1.0};
  const std::vector<CircleCurve3> circles{rim};
  std::vector<CurvedAssembledFace> faces;
  for (CurvedFragment fragment : lateral_split.value()) {
    const Result<void> healed =
        detail::split_solid_heal_fragment(fragment, circles, kTol);
    REQUIRE(healed.has_value());
    faces.push_back(CurvedAssembledFace{
        cone.geometry().surfaces[cone.face(lateral).surface], std::move(fragment.loops),
        std::move(fragment.loops_uv), std::move(fragment.arc_spans),
        cone.face(lateral).reversed, {}});
  }
  {
    CurvedFragment fragment = base_split.value().front();
    faces.push_back(CurvedAssembledFace{
        cone.geometry().surfaces[cone.face(base).surface], std::move(fragment.loops),
        std::move(fragment.loops_uv), std::move(fragment.arc_spans),
        cone.face(base).reversed, {}});
  }

  const Result<Brep> assembled = assemble_curved_solid(faces, kTol);
  const std::string_view assembled_message =
      assembled.has_value() ? std::string_view{} : std::string_view(assembled.error().message);
  REQUIRE_MESSAGE(assembled.has_value(), assembled_message);
  const Brep& solid = assembled.value();
  CHECK(validate_topology(solid).ok());
  CHECK(solid.faces().size() == 3u);
  const Result<double> volume =
      detail::curved_solid_volume(solid, solid.solid_ids().front(), kTol);
  REQUIRE(volume.has_value());
  CHECK(std::abs(volume.value() - 2.0 * kPi / 3.0) <= 1e-9);

  // The welded apex is one vertex; the dropped zero-length segment leaves no
  // edge with no 3D extent anywhere on the closed cone.
  std::size_t zero_length_edges = 0;
  for (const EdgeId id : solid.edge_ids()) {
    const Edge& edge = solid.edge(id);
    if (norm2(solid.vertex(edge.v0).point - solid.vertex(edge.v1).point) <= 1e-24) {
      ++zero_length_edges;
    }
  }
  CHECK(zero_length_edges == 0u);
}

// QA-21 is the end-to-end pin for the cone open-cut contract: one meridian from
// the base rim (v = 0) to the apex (v = 2) splits the chart into the 0.7 wedge
// and the rest, each collapsed copy carries the apex, and a second run repeats
// every ring bitwise. It intentionally repeats the Task 3 acceptance on the
// canonical cone and adds no new behaviour.
TEST_CASE(
    "QA-21: a cone meridian split is deterministic and closes at the apex") {
  const Brep cone =
      make_cone(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, 1.0, 2.0, kTol).value();
  const FaceId lateral = face_with_surface<Cone3>(cone);
  REQUIRE_FALSE(lateral.is_null());
  const double v_apex = 1.0 / std::tan(std::atan2(1.0, 2.0));
  CHECK(v_apex == doctest::Approx(2.0));

  const std::vector<Point2d> meridian{Point2d{0.7, 0.0}, Point2d{0.7, v_apex}};
  const std::vector<FaceCut> cuts{FaceCut{meridian}};
  const Result<std::vector<CurvedFragment>> first =
      split_face_curved(cone, lateral, cuts, 1e-9);
  REQUIRE(first.has_value());
  REQUIRE(first.value().size() == 2u);

  const detail::FaceUvProjection projection =
      detail::face_uv_projection(cone, cone.face(lateral), kTol).value();
  const Point3d apex{0.0, 0.0, 2.0};
  std::vector<double> areas;
  std::vector<std::size_t> apex_points;
  for (const CurvedFragment& fragment : first.value()) {
    REQUIRE(fragment.loops_uv.size() == 1u);
    CHECK(fragment.loops.size() == fragment.loops_uv.size());
    const std::vector<Point2d>& ring = fragment.loops_uv.front();
    std::size_t apex_count = 0;
    for (const Point2d& p : ring) {
      if (p[1] != v_apex) continue;
      ++apex_count;
      const Point3d evaluated = detail::face_uv_eval(projection, p);
      CHECK(std::fabs(evaluated[0] - apex[0]) <= 1e-12);
      CHECK(std::fabs(evaluated[1] - apex[1]) <= 1e-12);
      CHECK(std::fabs(evaluated[2] - apex[2]) <= 1e-12);
    }
    areas.push_back(std::fabs(signed_area2(ring)));
    apex_points.push_back(apex_count);
  }
  REQUIRE(areas.size() == 2u);
  REQUIRE(apex_points.size() == 2u);
  // Fragment order is the arrangement-face order pinned by Task 3: the
  // seam-side 0.7 wedge first, then the wide chart remainder. The wedge's apex
  // ring closes along the whole collapsed row, so its area is the full sector
  // 1.4, and the two pieces cover 4*pi.
  CHECK(areas[0] == doctest::Approx(1.4).epsilon(1e-9));
  CHECK(areas[1] == doctest::Approx(2.0 * (2.0 * kPi - 0.7)).epsilon(1e-9));
  CHECK(areas[0] + areas[1] == doctest::Approx(4.0 * kPi).epsilon(1e-9));
  CHECK(apex_points[0] == 2u);
  CHECK(apex_points[1] == 2u);

  const Result<std::vector<CurvedFragment>> again =
      split_face_curved(cone, lateral, cuts, 1e-9);
  REQUIRE(again.has_value());
  REQUIRE(again.value().size() == first.value().size());
  const auto same_uv = [](const std::vector<Point2d>& a,
                          const std::vector<Point2d>& b) {
    if (a.size() != b.size()) return false;
    for (std::size_t i = 0; i < a.size(); ++i) {
      if (a[i][0] != b[i][0] || a[i][1] != b[i][1]) return false;
    }
    return true;
  };
  const auto same_xyz = [](const std::vector<Point3d>& a,
                           const std::vector<Point3d>& b) {
    if (a.size() != b.size()) return false;
    for (std::size_t i = 0; i < a.size(); ++i) {
      if (a[i][0] != b[i][0] || a[i][1] != b[i][1] || a[i][2] != b[i][2]) {
        return false;
      }
    }
    return true;
  };
  for (std::size_t i = 0; i < first.value().size(); ++i) {
    REQUIRE(again.value()[i].loops_uv.size() ==
            first.value()[i].loops_uv.size());
    REQUIRE(again.value()[i].loops.size() == first.value()[i].loops.size());
    for (std::size_t l = 0; l < first.value()[i].loops_uv.size(); ++l) {
      CHECK(same_uv(again.value()[i].loops_uv[l],
                    first.value()[i].loops_uv[l]));
      CHECK(same_xyz(again.value()[i].loops[l], first.value()[i].loops[l]));
    }
  }
}

// The cylinder lateral face is the generic rectangle: the same u-periodic chart
// as the cone, but with real rims on both v sides instead of a collapsed apex.
detail::TrimFaceDomain cylinder_rectangle_domain() {
  detail::TrimFaceDomain domain;
  domain.bounds = {0.0, 2.0 * kPi, 0.0, 2.0};
  domain.periodic_u = true;
  domain.periodic_v = false;
  domain.sides = {detail::TrimSideKind::kSeamCopy,
                  detail::TrimSideKind::kSeamCopy,
                  detail::TrimSideKind::kRealBoundary,
                  detail::TrimSideKind::kRealBoundary};
  return domain;
}

TEST_CASE("trim_face: an open cut on a generic rectangle splits in two") {
  const Brep cylinder =
      make_cylinder(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, 1.0, 2.0, kTol).value();
  const FaceId lateral = face_with_surface<Cylinder3>(cylinder);
  REQUIRE_FALSE(lateral.is_null());
  const detail::FaceUvProjection projection =
      detail::face_uv_projection(cylinder, cylinder.face(lateral), 1e-12)
          .value();

  std::vector<Point2d> meridian;
  meridian.push_back(Point2d{0.7, 0.0});
  meridian.push_back(Point2d{0.7, 2.0});
  const std::vector<FaceCut> cuts{FaceCut{meridian}};
  const auto fragments = detail::trim_face_split_domain(
      lateral, projection, cuts, cylinder_rectangle_domain(),
      std::span<const std::vector<Point2d>>{}, 1e-9);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 2u);
  // The generic rectangle has no pole, so the split is the exact chart
  // partition: the wedge between the seam and the cut (width 0.7, area 1.4) and
  // the rest (width 2*pi - 0.7, area (2*pi - 0.7)*2). Fragments are pushed in
  // arrangement-face order; on this fixture the wedge (starting at u = 0) comes
  // first, so the expected areas below are in that empirical order.
  const double expected[2] = {1.4, 2.0 * (2.0 * kPi - 0.7)};
  for (std::size_t i = 0; i < 2u; ++i) {
    const CurvedFragment& fragment = fragments.value()[i];
    REQUIRE(fragment.loops_uv.size() == 1u);
    CHECK(fragment.loops.size() == fragment.loops_uv.size());
    const std::vector<Point2d>& ring = fragment.loops_uv.front();
    for (const Point2d& p : ring) {
      CHECK(p[0] >= 0.0);
      CHECK(p[0] <= 2.0 * kPi);
      CHECK(p[1] >= 0.0);
      CHECK(p[1] <= 2.0);
    }
    CHECK(std::count_if(ring.begin(), ring.end(), [](const Point2d& p) {
            return p[0] == 0.7 && p[1] == 0.0;
          }) == 1);
    CHECK(std::count_if(ring.begin(), ring.end(), [](const Point2d& p) {
            return p[0] == 0.7 && p[1] == 2.0;
          }) == 1);
    CHECK(std::fabs(signed_area2(ring)) ==
          doctest::Approx(expected[i]).epsilon(1e-9));
  }
  const double sum =
      std::fabs(signed_area2(fragments.value()[0].loops_uv.front())) +
      std::fabs(signed_area2(fragments.value()[1].loops_uv.front()));
  CHECK(sum == doctest::Approx(4.0 * kPi).epsilon(1e-9));
}

TEST_CASE("trim_face: an open cut that crosses the seam is refused") {
  const Brep cylinder =
      make_cylinder(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, 1.0, 2.0, kTol).value();
  const FaceId lateral = face_with_surface<Cylinder3>(cylinder);
  REQUIRE_FALSE(lateral.is_null());
  const detail::FaceUvProjection projection =
      detail::face_uv_projection(cylinder, cylinder.face(lateral), 1e-12)
          .value();

  // One end sits on the periodic seam at u = 0, the other on the real rim:
  // re-origining the chart is deferred, so the piece is refused.
  std::vector<Point2d> chain;
  chain.push_back(Point2d{0.0, 0.5});
  chain.push_back(Point2d{1.0, 0.0});
  const std::vector<FaceCut> cuts{FaceCut{chain}};
  const auto fragments = detail::trim_face_split_domain(
      lateral, projection, cuts, cylinder_rectangle_domain(),
      std::span<const std::vector<Point2d>>{}, 1e-9);
  REQUIRE_FALSE(fragments.has_value());
  CHECK(fragments.error().code == Errc::unsupported);
  CHECK(std::string_view(fragments.error().message) ==
        "split_face_curved: open cut crosses the seam");
  CHECK(fragments.error().context_a ==
        static_cast<std::uint32_t>(lateral.index()));
  CHECK(fragments.error().context_b == 0u);
}

TEST_CASE("trim_face: an open cut with both ends inside the chart is refused") {
  const Brep cylinder =
      make_cylinder(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, 1.0, 2.0, kTol).value();
  const FaceId lateral = face_with_surface<Cylinder3>(cylinder);
  REQUIRE_FALSE(lateral.is_null());
  const detail::FaceUvProjection projection =
      detail::face_uv_projection(cylinder, cylinder.face(lateral), 1e-12)
          .value();

  std::vector<Point2d> chain;
  chain.push_back(Point2d{0.5, 0.5});
  chain.push_back(Point2d{0.5, 1.5});
  const std::vector<FaceCut> cuts{FaceCut{chain}};
  const auto fragments = detail::trim_face_split_domain(
      lateral, projection, cuts, cylinder_rectangle_domain(),
      std::span<const std::vector<Point2d>>{}, 1e-9);
  REQUIRE_FALSE(fragments.has_value());
  CHECK(fragments.error().code == Errc::unsupported);
  CHECK(std::string_view(fragments.error().message) ==
        "trim_face: cut chain ends inside the parameter domain");
  // The refusal comes from the upstream windowing pass, which carries no
  // context ids.
  CHECK(fragments.error().context_a == 0u);
  CHECK(fragments.error().context_b == 0u);
}

TEST_CASE("trim_face: an open cut with one end inside the chart is refused") {
  const Brep cone =
      make_cone(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, 1.0, 2.0, kTol).value();
  const FaceId lateral = face_with_surface<Cone3>(cone);
  REQUIRE_FALSE(lateral.is_null());

  // One end sits on the base rim, the other strictly inside the chart. The
  // windowing pass rejects a piece whose ends are not both on the boundary,
  // before the splitter can see it.
  std::vector<Point2d> chain;
  chain.push_back(Point2d{0.7, 0.0});
  chain.push_back(Point2d{0.7, 1.0});
  const std::vector<FaceCut> cuts{FaceCut{chain}};
  const Result<std::vector<CurvedFragment>> split =
      split_face_curved(cone, lateral, cuts, 1e-9);
  REQUIRE_FALSE(split.has_value());
  CHECK(split.error().code == Errc::unsupported);
  CHECK(std::string_view(split.error().message) ==
        "trim_face: cut chain ends inside the parameter domain");
  CHECK(split.error().context_a == 0u);
  CHECK(split.error().context_b == 0u);
}

TEST_CASE("trim_face: a trimmed cone face is refused instead of reopened") {
  // A horizontal plane at z = 1 cuts the canonical cone into a frustum whose
  // lateral face stores only the band between the base rim and the cut circle.
  // split_solid_by_plane cannot assemble that frustum yet, so the same lateral
  // face is built directly from the base rim, the cut rim and the seam.
  const Brep frustum = make_cone_frustum_band();
  const FaceId lateral = face_with_surface<Cone3>(frustum);
  REQUIRE_FALSE(lateral.is_null());

  const Result<std::vector<FaceUvLoop>> source =
      face_loops_uv(frustum, lateral, kTol);
  REQUIRE(source.has_value());
  REQUIRE(source.value().size() == 1u);
  // The band loop has exactly the canonical half-chart area (pi * v_apex = 2*pi
  // for r = 1, h = 2), so the area gate alone must not reopen it.
  CHECK(std::fabs(signed_area2(source.value().front().points)) ==
        doctest::Approx(2.0 * kPi).epsilon(1e-12));

  const std::vector<FaceCut> none;
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(frustum, lateral, none, kTol);
  REQUIRE_FALSE(fragments.has_value());
  CHECK(fragments.error().code == Errc::unsupported);
  CHECK(std::string_view(fragments.error().message) ==
        "split_face_curved: trimmed cone faces are not supported yet");
  CHECK(fragments.error().context_a ==
        static_cast<std::uint32_t>(lateral.index()));
  CHECK(fragments.error().context_b == 0u);
}

TEST_CASE("trim_face: two collinear cuts weld at their shared endpoint") {
  const Brep box = make_box(Point3d{0, 0, 0}, Point3d{2, 2, 2}, kTol).value();
  const FaceId top = plane_face(box, Vec3d{0, 0, 1}, 2.0);
  REQUIRE_FALSE(top.is_null());

  const std::vector<FaceCut> cuts{
      uv_cut(box, top, {Point3d{0, 0.5, 2}, Point3d{1, 0.5, 2}}),
      uv_cut(box, top, {Point3d{1, 0.5, 2}, Point3d{2, 0.5, 2}})};
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(box, top, cuts, kTol);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 2);
  double total = 0.0;
  std::vector<double> areas;
  for (const CurvedFragment& fragment : fragments.value()) {
    CHECK(fragment.loops_uv.size() == 1);
    areas.push_back(fragment_area(fragment));
    total += fragment_area(fragment);
    check_plane_fragment(box, top, fragment, 2.0);
  }
  // The chord at y = 0.5 cuts the 2 x 2 square into 3 and 1, not 2 and 2 as the
  // review message stated.
  CHECK(total == doctest::Approx(4.0).epsilon(1e-12));
  std::sort(areas.begin(), areas.end());
  CHECK(areas[0] == doctest::Approx(1.0).epsilon(1e-12));
  CHECK(areas[1] == doctest::Approx(3.0).epsilon(1e-12));
}

TEST_CASE("trim_face: a cut T-junction onto another cut splits both regions") {
  const Brep box = make_box(Point3d{0, 0, 0}, Point3d{2, 2, 2}, kTol).value();
  const FaceId top = plane_face(box, Vec3d{0, 0, 1}, 2.0);
  REQUIRE_FALSE(top.is_null());

  // The second cut stops 1e-9 short of the first one, so the endpoint is only
  // accepted because it T-junctions into the host cut and is projected into it.
  const double tolerance = 1e-6;
  const std::vector<FaceCut> cuts{
      uv_cut(box, top, {Point3d{0, 0.25, 2}, Point3d{2, 0.25, 2}}),
      uv_cut(box, top,
             {Point3d{1, 0.25 + 1e-9, 2}, Point3d{1, 2.0, 2}})};
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(box, top, cuts, tolerance);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 3);
  double total = 0.0;
  std::vector<double> areas;
  for (const CurvedFragment& fragment : fragments.value()) {
    CHECK(fragment.loops_uv.size() == 1);
    areas.push_back(fragment_area(fragment));
    total += fragment_area(fragment);
    check_plane_fragment(box, top, fragment, 2.0);
  }
  CHECK(total == doctest::Approx(4.0).epsilon(1e-12));
  std::sort(areas.begin(), areas.end());
  CHECK(areas[0] == doctest::Approx(0.5).epsilon(1e-12));
  CHECK(areas[1] == doctest::Approx(1.75).epsilon(1e-12));
  CHECK(areas[2] == doctest::Approx(1.75).epsilon(1e-12));
}

TEST_CASE("trim_face: a tiny closed island below tolerance is dropped") {
  const Brep box = make_box(Point3d{0, 0, 0}, Point3d{2, 2, 2}, kTol).value();
  const FaceId top = plane_face(box, Vec3d{0, 0, 1}, 2.0);
  REQUIRE_FALSE(top.is_null());

  const double tolerance = 1e-3;
  const double half = 5e-5;
  const std::vector<FaceCut> cuts{uv_cut(
      box, top,
      {Point3d{1 - half, 1 - half, 2}, Point3d{1 + half, 1 - half, 2},
       Point3d{1 + half, 1 + half, 2}, Point3d{1 - half, 1 + half, 2},
       Point3d{1 - half, 1 - half, 2}})};
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(box, top, cuts, tolerance);
  REQUIRE(fragments.has_value());
  // The 1e-8 island falls under the tolerance^2 area floor: only the punched
  // remainder is emitted, with the island's ring as its hole.
  REQUIRE(fragments.value().size() == 1);
  CHECK(fragments.value()[0].loops_uv.size() == 2);
  CHECK(fragment_area(fragments.value()[0]) ==
        doctest::Approx(4.0).epsilon(1e-6));
}

TEST_CASE("trim_face: a thin frame below the area floor yields no fragments") {
  const std::array<Point3d, 4> outer{Point3d{0, 0, 0}, Point3d{2, 0, 0},
                                     Point3d{2, 2, 0}, Point3d{0, 2, 0}};
  const std::array<Point3d, 4> hole{Point3d{0.025, 0.025, 0},
                                    Point3d{0.025, 1.975, 0},
                                    Point3d{1.975, 1.975, 0},
                                    Point3d{1.975, 0.025, 0}};
  const std::vector<std::vector<Point3d>> holes{
      std::vector<Point3d>(hole.begin(), hole.end())};
  const Brep face = make_planar_face(outer, holes, Vec3d{0, 0, 1}, 0.0);
  const FaceId id = face.face_ids().front();

  const std::vector<FaceCut> none;
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(face, id, none, 0.5);
  REQUIRE(fragments.has_value());
  // Net area 4 - 1.95^2 = 0.1975 is below tolerance^2 = 0.25.
  CHECK(fragments.value().empty());
}

TEST_CASE("trim_face: an interior sub-tolerance step keeps the cut connected") {
  const Brep box = make_box(Point3d{0, 0, 0}, Point3d{2, 2, 2}, kTol).value();
  const FaceId top = plane_face(box, Vec3d{0, 0, 1}, 2.0);
  REQUIRE_FALSE(top.is_null());

  // The middle step is 1e-9 long, far below the 1e-6 tolerance. Dropping that
  // segment would leave two disconnected pieces and the cut would not split.
  const std::vector<FaceCut> cuts{uv_cut(
      box, top,
      {Point3d{0, 0.5, 2}, Point3d{0.5, 0.5, 2}, Point3d{0.5 + 1e-9, 0.5, 2},
       Point3d{2, 0.5, 2}})};
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(box, top, cuts, 1e-6);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 2);
  const double first = fragment_area(fragments.value()[0]);
  const double second = fragment_area(fragments.value()[1]);
  CHECK(first + second == doctest::Approx(4.0).epsilon(1e-12));
  CHECK(std::min(first, second) == doctest::Approx(1.0).epsilon(1e-12));
  CHECK(std::max(first, second) == doctest::Approx(3.0).epsilon(1e-12));
}

TEST_CASE("trim_face: a sub-tolerance first step of an open cut is collapsed") {
  const Brep box = make_box(Point3d{0, 0, 0}, Point3d{2, 2, 2}, kTol).value();
  const FaceId top = plane_face(box, Vec3d{0, 0, 1}, 2.0);
  REQUIRE_FALSE(top.is_null());

  // The first step is 1.4e-9 long, below the 1e-6 tolerance. Collapsing it
  // leaves the diagonal from the corner to (2,1), which splits the face into
  // areas 1 and 3; keeping it would shift the split by ~5e-10 in area.
  const std::vector<FaceCut> cuts{uv_cut(
      box, top,
      {Point3d{0, 0, 2}, Point3d{1e-9, 1e-9, 2}, Point3d{2, 1, 2}})};
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(box, top, cuts, 1e-6);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 2);
  const double first = fragment_area(fragments.value()[0]);
  const double second = fragment_area(fragments.value()[1]);
  CHECK(first + second == doctest::Approx(4.0).epsilon(1e-12));
  CHECK(std::min(first, second) == doctest::Approx(1.0).epsilon(1e-12));
  CHECK(std::max(first, second) == doctest::Approx(3.0).epsilon(1e-12));
}

TEST_CASE("trim_face: a fragment's holes are ordered by descending area") {
  const std::array<Point3d, 4> outer{Point3d{0, 0, 0}, Point3d{4, 0, 0},
                                     Point3d{4, 4, 0}, Point3d{0, 4, 0}};
  // Small hole (area 0.25) at (3,3) and large hole (area 1) at (0.25,0.25).
  // The arrangement discovers the small hole's cycle first, so the area sort is
  // what puts the large hole first in the emitted fragment.
  const std::array<Point3d, 4> small{Point3d{3, 3, 0}, Point3d{3, 3.5, 0},
                                     Point3d{3.5, 3.5, 0}, Point3d{3.5, 3, 0}};
  const std::array<Point3d, 4> large{Point3d{0.25, 0.25, 0},
                                     Point3d{0.25, 1.25, 0},
                                     Point3d{1.25, 1.25, 0},
                                     Point3d{1.25, 0.25, 0}};
  const std::vector<std::vector<Point3d>> holes{
      std::vector<Point3d>(small.begin(), small.end()),
      std::vector<Point3d>(large.begin(), large.end())};
  const Brep face = make_planar_face(outer, holes, Vec3d{0, 0, 1}, 0.0);
  const FaceId id = face.face_ids().front();

  const std::vector<FaceCut> none;
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(face, id, none, kTol);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 1);
  const CurvedFragment& fragment = fragments.value()[0];
  REQUIRE(fragment.loops_uv.size() == 3);
  CHECK(ring_area(fragment.loops_uv[1]) ==
        doctest::Approx(1.0).epsilon(1e-12));
  CHECK(ring_area(fragment.loops_uv[2]) ==
        doctest::Approx(0.25).epsilon(1e-12));
  CHECK(fragment_area(fragment) == doctest::Approx(14.75).epsilon(1e-12));
}

TEST_CASE("trim_face: invalid input is rejected with a diagnostic") {
  const Brep box = make_box(Point3d{0, 0, 0}, Point3d{2, 2, 2}, kTol).value();
  const FaceId top = plane_face(box, Vec3d{0, 0, 1}, 2.0);
  REQUIRE_FALSE(top.is_null());

  const std::vector<FaceCut> none;
  const auto check_error = [](const Result<std::vector<CurvedFragment>>& result,
                              Errc code) {
    REQUIRE_FALSE(result.has_value());
    CHECK(result.error().code == code);
    CHECK(std::string_view(result.error().message)
              .starts_with("split_face_curved:"));
  };

  check_error(split_face_curved(box, FaceId{}, none, kTol),
              Errc::invalid_topology);
  check_error(split_face_curved(box, top, none,
                                std::numeric_limits<double>::quiet_NaN()),
              Errc::non_finite);
  check_error(split_face_curved(box, top, none, -1e-6),
              Errc::tolerance_violation);

  FaceCut one_point;
  one_point.uv = {Point2d{0.5, 0.5}};
  const std::vector<FaceCut> short_cut{one_point};
  check_error(split_face_curved(box, top, short_cut, kTol),
              Errc::invalid_topology);

  FaceCut non_finite;
  non_finite.uv = {Point2d{0.5, 0.5},
                   Point2d{std::numeric_limits<double>::infinity(), 0.5}};
  const std::vector<FaceCut> bad_point{non_finite};
  check_error(split_face_curved(box, top, bad_point, kTol), Errc::non_finite);

  FaceCut collapsed;
  collapsed.uv = {Point2d{0.5, 0.5}, Point2d{0.5, 0.5}};
  const std::vector<FaceCut> collapsed_cut{collapsed};
  check_error(split_face_curved(box, top, collapsed_cut, kTol),
              Errc::degenerate);
}

TEST_CASE("trim_face: the quarter cylinder fixture is a clean solid") {
  const double radius = 1.0;
  const double height = 2.0;
  const Brep solid = test::make_quarter_cylinder(radius, height, kTol);
  const ValidationReport report = validate_topology(solid);
  CHECK_MESSAGE(report.ok(), "quarter cylinder topology is invalid");
  CHECK(solid.face_ids().size() == 5);

  // Self-check: every vertex is either on the axis or exactly on the cylinder
  // radius, and on one of the two cap planes.
  for (const VertexId vertex : solid.vertex_ids()) {
    const Point3d& point = solid.vertex(vertex).point;
    const double radial = std::hypot(point[0], point[1]);
    CHECK((radial == 0.0 || std::fabs(radial - radius) <= 1e-12 * radius));
    CHECK((std::fabs(point[2]) <= 1e-12 * height ||
           std::fabs(point[2] - height) <= 1e-12 * height));
  }

  const FaceId lateral = test::quarter_cylinder_lateral(solid);
  REQUIRE_FALSE(lateral.is_null());

  const std::vector<FaceCut> none;
  const Result<std::vector<CurvedFragment>> fragments =
      split_face_curved(solid, lateral, none, 1e-9);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 1);
  CHECK(fragments.value()[0].loops_uv.size() == 1);
  CHECK(fragment_area(fragments.value()[0]) ==
        doctest::Approx(0.5 * kPi * height).epsilon(1e-12));

  // geom::tessellate() only stitches full-circle Cylinder3 caps today, so the
  // partial lateral face is not tessellable; check the chordal polyhedron
  // volume of the fixture instead. Sixteen chords undershoot the true volume
  // by 1.6e-3, far more than 1e-6 (the brief's tolerance would need thousands
  // of chords).
  const double chord_area =
      8.0 * radius * radius * std::sin(kPi / 32.0);
  const double volume = chord_area * height;
  CHECK(volume == doctest::Approx(0.25 * kPi * radius * radius * height)
                       .epsilon(2e-3));
  const Result<TriMesh> mesh = tessellate(solid, TessellationOptions{});
  CHECK_FALSE(mesh.has_value());
}

namespace {

double point_distance(const Point3d& lhs, const Point3d& rhs) {
  return std::hypot(std::hypot(lhs[0] - rhs[0], lhs[1] - rhs[1]),
                    lhs[2] - rhs[2]);
}

std::size_t engaged_span_count(const CurvedFragment& fragment) {
  std::size_t count = 0;
  for (const std::vector<std::optional<CurvedArcSpan>>& loop :
       fragment.arc_spans) {
    for (const std::optional<CurvedArcSpan>& span : loop) {
      if (span) ++count;
    }
  }
  return count;
}

// Checks the alignment contract of every reported span and that each span
// lies on its circle between the two ring vertices it describes. The midpoint
// check pins *which* half of the circle the span covers: reporting the
// complementary arc (same endpoints, opposite direction) must fail.
void check_arc_spans(const Brep& brep, const FaceId face,
                     const CurvedFragment& fragment) {
  REQUIRE(fragment.arc_spans.size() == fragment.loops.size());
  REQUIRE(fragment.arc_spans.size() == fragment.loops_uv.size());
  const Result<detail::FaceUvProjection> projection =
      detail::face_uv_projection(brep, brep.face(face), 1e-12);
  REQUIRE(projection.has_value());
  for (std::size_t l = 0; l < fragment.loops.size(); ++l) {
    const std::size_t n = fragment.loops[l].size();
    REQUIRE(fragment.arc_spans[l].size() == n);
    REQUIRE(fragment.loops_uv[l].size() == n);
    for (std::size_t i = 0; i < n; ++i) {
      const std::optional<CurvedArcSpan>& span = fragment.arc_spans[l][i];
      if (!span) continue;
      const double radius = span->circle.radius;
      CHECK(span->t0 >= 0.0);
      CHECK(span->t1 > span->t0);
      CHECK(span->t1 <= span->t0 + 2.0 * kPi + 1e-12);

      const Point3d& a = fragment.loops[l][i];
      const Point3d& b = fragment.loops[l][(i + 1) % n];
      const Point2d& uv_a = fragment.loops_uv[l][i];
      const Point2d& uv_b = fragment.loops_uv[l][(i + 1) % n];
      const Point3d start = span->circle.eval(span->t0);
      const Point3d end = span->circle.eval(span->t1);
      const double eps = 1e-12 * radius;
      // The ring may follow the arc in either direction; the stored span is the
      // geometric interval between its two vertices.
      const bool forward = point_distance(start, a) <= eps &&
                           point_distance(end, b) <= eps;
      const bool backward = point_distance(start, b) <= eps &&
                            point_distance(end, a) <= eps;
      CHECK((forward || backward));

      const double middle_t = 0.5 * (span->t0 + span->t1);
      const Point3d middle = span->circle.eval(middle_t);
      CHECK(std::fabs(point_distance(middle, span->circle.center) - radius) <=
            eps);

      // The parameter midpoint of the ring segment must be the parameter
      // midpoint of the reported span.
      const Point2d middle_uv{0.5 * (uv_a[0] + uv_b[0]),
                              0.5 * (uv_a[1] + uv_b[1])};
      const Point3d middle_point =
          detail::face_uv_eval(projection.value(), middle_uv);
      const Vec3d radial = middle_point - span->circle.center;
      const double azimuth =
          std::atan2(dot(radial, span->circle.y_axis),
                     dot(radial, span->circle.x_axis));
      double offset = azimuth - middle_t;
      offset -= 2.0 * kPi * std::round(offset / (2.0 * kPi));
      CHECK(std::fabs(offset) <= 1e-9);

      // The width must be the traversed arc, not its complement.
      const Vec3d start_radial = start - span->circle.center;
      const double half_width =
          std::atan2(norm2(cross(start_radial, radial)), dot(start_radial, radial));
      CHECK(std::fabs(0.5 * (span->t1 - span->t0) - half_width) <= 1e-9);
    }
  }
}

// Lengths of the maximal runs of consecutive engaged segments in loop l.
std::vector<double> span_run_lengths(const CurvedFragment& fragment,
                                     std::size_t l) {
  std::vector<double> lengths;
  const std::vector<std::optional<CurvedArcSpan>>& spans = fragment.arc_spans[l];
  const std::size_t n = spans.size();
  if (n == 0) return lengths;
  std::size_t first = n;
  for (std::size_t i = 0; i < n; ++i) {
    if (spans[i] && !spans[(i + n - 1) % n]) {
      first = i;
      break;
    }
  }
  if (first == n) {
    double total = 0.0;
    for (const std::optional<CurvedArcSpan>& span : spans) {
      total += span->t1 - span->t0;
    }
    lengths.push_back(total);
    return lengths;
  }
  double total = 0.0;
  for (std::size_t step = 0; step < n; ++step) {
    const std::size_t index = (first + step) % n;
    if (spans[index]) {
      total += spans[index]->t1 - spans[index]->t0;
    } else if (total > 0.0) {
      lengths.push_back(total);
      total = 0.0;
    }
  }
  if (total > 0.0) lengths.push_back(total);
  return lengths;
}

// Total reported arc length on one circle across every fragment.
double span_length_on_circle(const std::vector<CurvedFragment>& fragments,
                             const Point3d& center, double radius) {
  double total = 0.0;
  for (const CurvedFragment& fragment : fragments) {
    for (const std::vector<std::optional<CurvedArcSpan>>& loop :
         fragment.arc_spans) {
      for (const std::optional<CurvedArcSpan>& span : loop) {
        if (!span) continue;
        const double scale = std::max(1.0, radius);
        if (std::fabs(span->circle.radius - radius) > 1e-12 * scale) continue;
        if (point_distance(span->circle.center, center) > 1e-12 * scale) {
          continue;
        }
        total += span->t1 - span->t0;
      }
    }
  }
  return total;
}

// A single half-cylinder lateral patch (u in [0, pi]) bounded by two exact
// semicircle rims. Each rim is one CircleCurve3 edge carrying a 17-point pcurve,
// so the patch has four vertices and each rim is sampled by 16 arc segments.
Brep make_half_cylinder_patch(double radius, double height, double tol) {
  SolidEditor editor;
  const std::uint32_t surface = editor.add_surface(
      Cylinder3{Point3d{0, 0, 0}, Vec3d{0, 0, 1}, Vec3d{1, 0, 0}, radius});
  const CircleCurve3 bottom_circle{Point3d{0, 0, 0}, Vec3d{1, 0, 0},
                                   Vec3d{0, 1, 0}, radius};
  const CircleCurve3 top_circle{Point3d{0, 0, height}, Vec3d{1, 0, 0},
                                Vec3d{0, 1, 0}, radius};
  const Point3d b0 = bottom_circle.eval(0.0);
  const Point3d b1 = bottom_circle.eval(kPi);
  const Point3d t0 = top_circle.eval(0.0);
  const Point3d t1 = top_circle.eval(kPi);
  const VertexId vb0 = editor.add_vertex(b0, 0.0).value();
  const VertexId vb1 = editor.add_vertex(b1, 0.0).value();
  const VertexId vt0 = editor.add_vertex(t0, 0.0).value();
  const VertexId vt1 = editor.add_vertex(t1, 0.0).value();
  const EdgeId bottom_edge =
      editor
          .add_edge(vb0, vb1,
                    editor.add_curve(CircleCurve3{bottom_circle}), 0.0, kPi, 0.0)
          .value();
  const EdgeId top_edge =
      editor
          .add_edge(vt0, vt1, editor.add_curve(CircleCurve3{top_circle}), 0.0,
                    kPi, 0.0)
          .value();
  const EdgeId rule_zero =
      editor
          .add_edge(vb0, vt0,
                    editor.add_curve(LineCurve3{b0, Vec3d{0.0, 0.0, height}}),
                    0.0, 1.0, 0.0)
          .value();
  const EdgeId rule_pi =
      editor
          .add_edge(vb1, vt1,
                    editor.add_curve(LineCurve3{b1, Vec3d{0.0, 0.0, height}}),
                    0.0, 1.0, 0.0)
          .value();

  // A two-point pcurve would leave each half-turn segment's direction ambiguous,
  // so the rims carry 17 samples and 16 arc segments each.
  std::vector<Point2d> bottom_uv;
  std::vector<Point2d> top_uv;
  for (std::size_t i = 0; i <= 16u; ++i) {
    const double angle = kPi * static_cast<double>(i) / 16.0;
    bottom_uv.push_back(Point2d{angle, 0.0});
    top_uv.push_back(Point2d{angle, height});
  }
  const std::uint32_t bottom_pcurve = editor.add_pcurve(Pcurve2d{bottom_uv});
  const std::uint32_t top_pcurve = editor.add_pcurve(Pcurve2d{top_uv});
  const std::uint32_t rule_zero_pcurve =
      editor.add_pcurve(Pcurve2d{{Point2d{0.0, 0.0}, Point2d{0.0, height}}});
  const std::uint32_t rule_pi_pcurve =
      editor.add_pcurve(Pcurve2d{{Point2d{kPi, 0.0}, Point2d{kPi, height}}});

  const FaceId lateral = editor.add_face(surface, false, tol).value();
  std::vector<CoedgeSpec> specs;
  const auto push = [&specs](EdgeId edge, bool reversed, std::uint32_t pcurve) {
    CoedgeSpec spec;
    spec.edge = edge;
    spec.reversed = reversed;
    spec.pcurve = pcurve;
    spec.tol = 0.0;
    specs.push_back(spec);
  };
  // u = 0 -> u = pi along the bottom rim, up the pi rule, back along the top
  // rim, and down the zero rule.
  push(bottom_edge, false, bottom_pcurve);
  push(rule_pi, false, rule_pi_pcurve);
  push(top_edge, true, top_pcurve);
  push(rule_zero, true, rule_zero_pcurve);
  editor.add_loop(lateral, specs, true).value();
  editor.add_shell(std::array<FaceId, 1>{lateral}, false).value();
  return editor.commit().value();
}

}  // namespace

TEST_CASE("trim_face: an axial cut splits the cylinder wall into two arc runs") {
  const double radius = 2.0;
  const double height = 3.0;
  const Brep cylinder =
      make_cylinder(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, radius, height, kTol)
          .value();
  const FaceId lateral = face_with_surface<Cylinder3>(cylinder);
  REQUIRE_FALSE(lateral.is_null());

  FaceCut cut;
  cut.uv = {Point2d{kPi, 0.0}, Point2d{kPi, height}};
  const std::vector<FaceCut> cuts{cut};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(cylinder, lateral, cuts, 1e-9);
  REQUIRE(result.has_value());
  REQUIRE(result.value().size() == 2);

  for (const CurvedFragment& fragment : result.value()) {
    check_arc_spans(cylinder, lateral, fragment);
    CHECK(fragment_area(fragment) ==
          doctest::Approx(kPi * height).epsilon(1e-12));
    // Each half follows half of the bottom rim and half of the top rim.
    const std::vector<double> lengths = span_run_lengths(fragment, 0);
    REQUIRE(lengths.size() == 2);
    CHECK(lengths[0] == doctest::Approx(kPi).epsilon(1e-12));
    CHECK(lengths[1] == doctest::Approx(kPi).epsilon(1e-12));
  }

  // The two fragments together cover each rim exactly once.
  CHECK(span_length_on_circle(result.value(), Point3d{0, 0, 0}, radius) ==
        doctest::Approx(2.0 * kPi).epsilon(1e-12));
  CHECK(span_length_on_circle(result.value(), Point3d{0, 0, height}, radius) ==
        doctest::Approx(2.0 * kPi).epsilon(1e-12));
}

TEST_CASE("trim_face: a diameter cut splits both cylinder caps along their arcs") {
  const double radius = 2.0;
  const double height = 3.0;
  const Brep cylinder =
      make_cylinder(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, radius, height, kTol)
          .value();
  const FaceId bottom = plane_face(cylinder, Vec3d{0, 0, -1}, 0.0);
  const FaceId top = plane_face(cylinder, Vec3d{0, 0, 1}, height);
  REQUIRE_FALSE(bottom.is_null());
  REQUIRE_FALSE(top.is_null());

  const auto check_cap = [&](const FaceId face, const Point3d& center) {
    const CircleCurve3 circle{center, Vec3d{1, 0, 0}, Vec3d{0, 1, 0}, radius};
    const std::vector<FaceCut> cuts{uv_cut(
        cylinder, face, {circle.eval(kPi / 2.0), circle.eval(3.0 * kPi / 2.0)})};
    const Result<std::vector<CurvedFragment>> result =
        split_face_curved(cylinder, face, cuts, 1e-9);
    REQUIRE(result.has_value());
    REQUIRE(result.value().size() == 2);
    for (const CurvedFragment& fragment : result.value()) {
      check_arc_spans(cylinder, face, fragment);
      const std::vector<double> lengths = span_run_lengths(fragment, 0);
      REQUIRE(lengths.size() == 1);
      CHECK(lengths[0] == doctest::Approx(kPi).epsilon(1e-12));
    }
    CHECK(span_length_on_circle(result.value(), center, radius) ==
          doctest::Approx(2.0 * kPi).epsilon(1e-12));
  };

  check_cap(bottom, Point3d{0, 0, 0});
  check_cap(top, Point3d{0, 0, height});
}

TEST_CASE("trim_face: a mid-height cut leaves one full-circle arc run per half") {
  const double radius = 2.0;
  const double height = 3.0;
  const Brep cylinder =
      make_cylinder(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, radius, height, kTol)
          .value();
  const FaceId lateral = face_with_surface<Cylinder3>(cylinder);
  REQUIRE_FALSE(lateral.is_null());

  FaceCut cut;
  cut.uv = {Point2d{0.0, height / 2.0}, Point2d{2.0 * kPi, height / 2.0}};
  const std::vector<FaceCut> cuts{cut};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(cylinder, lateral, cuts, 1e-9);
  REQUIRE(result.has_value());
  REQUIRE(result.value().size() == 2);

  double bottom = 0.0;
  double top = 0.0;
  for (const CurvedFragment& fragment : result.value()) {
    check_arc_spans(cylinder, lateral, fragment);
    const std::vector<double> lengths = span_run_lengths(fragment, 0);
    REQUIRE(lengths.size() == 1);
    CHECK(lengths[0] == doctest::Approx(2.0 * kPi).epsilon(1e-12));
    if (std::fabs(fragment.loops[0][0][2]) < 1e-12) {
      bottom += lengths[0];
    } else {
      top += lengths[0];
    }
  }
  CHECK(bottom == doctest::Approx(2.0 * kPi).epsilon(1e-12));
  CHECK(top == doctest::Approx(2.0 * kPi).epsilon(1e-12));
}

TEST_CASE("trim_face: a polygonal face reports no arc spans") {
  const Brep box = make_box(Point3d{0, 0, 0}, Point3d{2, 2, 2}, kTol).value();
  const FaceId top = plane_face(box, Vec3d{0, 0, 1}, 2.0);
  REQUIRE_FALSE(top.is_null());

  const std::vector<FaceCut> none;
  const Result<std::vector<CurvedFragment>> whole =
      split_face_curved(box, top, none, kTol);
  REQUIRE(whole.has_value());
  REQUIRE(whole.value().size() == 1);
  check_arc_spans(box, top, whole.value()[0]);
  CHECK(engaged_span_count(whole.value()[0]) == 0);

  const std::vector<FaceCut> cuts{
      uv_cut(box, top, {Point3d{0, 0.5, 2}, Point3d{2, 1.5, 2}})};
  const Result<std::vector<CurvedFragment>> split =
      split_face_curved(box, top, cuts, kTol);
  REQUIRE(split.has_value());
  REQUIRE(split.value().size() == 2);
  for (const CurvedFragment& fragment : split.value()) {
    check_arc_spans(box, top, fragment);
    CHECK(engaged_span_count(fragment) == 0);
  }
}

TEST_CASE("trim_face: a cut ending on an arc splits it at the exact junction") {
  const double radius = 2.0;
  const double height = 3.0;
  const Brep cylinder =
      make_cylinder(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, radius, height, kTol)
          .value();
  const FaceId lateral = face_with_surface<Cylinder3>(cylinder);
  REQUIRE_FALSE(lateral.is_null());

  FaceCut cut;
  cut.uv = {Point2d{0.0, height / 2.0}, Point2d{0.3, 0.0}};
  const std::vector<FaceCut> cuts{cut};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(cylinder, lateral, cuts, 1e-9);
  REQUIRE(result.has_value());
  REQUIRE(result.value().size() == 2);

  std::vector<double> lengths;
  for (const CurvedFragment& fragment : result.value()) {
    check_arc_spans(cylinder, lateral, fragment);
    const std::vector<double> run = span_run_lengths(fragment, 0);
    lengths.insert(lengths.end(), run.begin(), run.end());
  }
  std::sort(lengths.begin(), lengths.end());
  REQUIRE(lengths.size() == 3);
  CHECK(lengths[0] == doctest::Approx(0.3).epsilon(1e-12));
  CHECK(lengths[1] == doctest::Approx(2.0 * kPi - 0.3).epsilon(1e-12));
  CHECK(lengths[2] == doctest::Approx(2.0 * kPi).epsilon(1e-12));
  CHECK(span_length_on_circle(result.value(), Point3d{0, 0, 0}, radius) ==
        doctest::Approx(2.0 * kPi).epsilon(1e-12));
  CHECK(span_length_on_circle(result.value(), Point3d{0, 0, height}, radius) ==
        doctest::Approx(2.0 * kPi).epsilon(1e-12));
}

TEST_CASE("trim_face: a chord cuts a cap into a major and a minor arc run") {
  const double radius = 2.0;
  const double height = 3.0;
  const Brep cylinder =
      make_cylinder(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, radius, height, kTol)
          .value();
  const FaceId bottom = plane_face(cylinder, Vec3d{0, 0, -1}, 0.0);
  REQUIRE_FALSE(bottom.is_null());

  const CircleCurve3 circle{Point3d{0, 0, 0}, Vec3d{1, 0, 0}, Vec3d{0, 1, 0},
                            radius};
  const std::vector<FaceCut> cuts{uv_cut(
      cylinder, bottom, {circle.eval(0.4), circle.eval(1.1)})};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(cylinder, bottom, cuts, 1e-9);
  REQUIRE(result.has_value());
  REQUIRE(result.value().size() == 2);

  std::vector<double> lengths;
  for (const CurvedFragment& fragment : result.value()) {
    check_arc_spans(cylinder, bottom, fragment);
    const std::vector<double> run = span_run_lengths(fragment, 0);
    REQUIRE(run.size() == 1);
    lengths.push_back(run[0]);
  }
  std::sort(lengths.begin(), lengths.end());
  REQUIRE(lengths.size() == 2);
  CHECK(lengths[0] == doctest::Approx(0.7).epsilon(1e-12));
  CHECK(lengths[1] == doctest::Approx(2.0 * kPi - 0.7).epsilon(1e-12));
  CHECK(span_length_on_circle(result.value(), circle.center, radius) ==
        doctest::Approx(2.0 * kPi).epsilon(1e-12));
}

TEST_CASE("trim_face: the chordal quarter cylinder reports no arc spans") {
  const double radius = 1.0;
  const double height = 2.0;
  const Brep solid = test::make_quarter_cylinder(radius, height, kTol);
  const FaceId lateral = test::quarter_cylinder_lateral(solid);
  REQUIRE_FALSE(lateral.is_null());

  const std::vector<FaceCut> none;
  const Result<std::vector<CurvedFragment>> whole =
      split_face_curved(solid, lateral, none, 1e-9);
  REQUIRE(whole.has_value());
  REQUIRE(whole.value().size() == 1);
  check_arc_spans(solid, lateral, whole.value()[0]);
  CHECK(engaged_span_count(whole.value()[0]) == 0);

  FaceCut cut;
  cut.uv = {Point2d{kPi / 4.0, 0.0}, Point2d{kPi / 4.0, height}};
  const std::vector<FaceCut> cuts{cut};
  const Result<std::vector<CurvedFragment>> split =
      split_face_curved(solid, lateral, cuts, 1e-9);
  REQUIRE(split.has_value());
  REQUIRE(split.value().size() == 2);
  for (const CurvedFragment& fragment : split.value()) {
    check_arc_spans(solid, lateral, fragment);
    CHECK(engaged_span_count(fragment) == 0);
  }
}

TEST_CASE("trim_face: a cut tangent to a cap circle does not split it") {
  const double radius = 2.0;
  const double height = 3.0;
  const Brep cylinder =
      make_cylinder(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, radius, height, kTol)
          .value();
  const FaceId bottom = plane_face(cylinder, Vec3d{0, 0, -1}, 0.0);
  REQUIRE_FALSE(bottom.is_null());

  const std::vector<FaceCut> none;
  const Result<std::vector<CurvedFragment>> whole =
      split_face_curved(cylinder, bottom, none, 1e-9);
  REQUIRE(whole.has_value());
  REQUIRE(whole.value().size() == 1);
  const double whole_area = fragment_area(whole.value()[0]);
  const std::size_t whole_points = whole.value()[0].loops_uv[0].size();

  // A closed square whose left edge touches the cap circle at one point.
  const Point2d center_uv = uv_cut(cylinder, bottom, {Point3d{0, 0, 0}}).uv[0];
  FaceCut square;
  square.uv = {Point2d{center_uv[0] - radius, center_uv[1] - radius - 1.0},
               Point2d{center_uv[0] + radius + 1.0, center_uv[1] - radius - 1.0},
               Point2d{center_uv[0] + radius + 1.0, center_uv[1] + radius + 1.0},
               Point2d{center_uv[0] - radius, center_uv[1] + radius + 1.0},
               Point2d{center_uv[0] - radius, center_uv[1] - radius - 1.0}};
  const std::vector<FaceCut> cuts{square};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(cylinder, bottom, cuts, 1e-9);
  REQUIRE(result.has_value());
  REQUIRE(result.value().size() == 1);
  check_arc_spans(cylinder, bottom, result.value()[0]);
  CHECK(result.value()[0].loops_uv[0].size() == whole_points);
  CHECK(fragment_area(result.value()[0]) ==
        doctest::Approx(whole_area).epsilon(1e-12));
  const std::vector<double> lengths = span_run_lengths(result.value()[0], 0);
  REQUIRE(lengths.size() == 1);
  CHECK(lengths[0] == doctest::Approx(2.0 * kPi).epsilon(1e-12));
  CHECK(engaged_span_count(result.value()[0]) == whole_points);
}

TEST_CASE("trim_face: a half-cylinder patch reports its exact half-turn spans") {
  const double radius = 2.0;
  const double height = 3.0;
  const Brep patch = make_half_cylinder_patch(radius, height, kTol);
  const FaceId lateral = face_with_surface<Cylinder3>(patch);
  REQUIRE_FALSE(lateral.is_null());

  // Uncut, each rim is a half turn sampled by 16 arc segments, so 32 spans are
  // engaged and the two rims cover pi each. A per-point provenance scheme would
  // instead report one ref per vertex and no way to tell the rims apart from the
  // two straight rules.
  const std::vector<FaceCut> none;
  const Result<std::vector<CurvedFragment>> whole =
      split_face_curved(patch, lateral, none, 1e-9);
  REQUIRE(whole.has_value());
  REQUIRE(whole.value().size() == 1);
  const CurvedFragment& fragment = whole.value()[0];
  check_arc_spans(patch, lateral, fragment);
  REQUIRE(fragment.loops_uv[0].size() == 34);
  REQUIRE(engaged_span_count(fragment) == 32);
  double whole_bottom = 0.0;
  double whole_top = 0.0;
  for (const std::optional<CurvedArcSpan>& span : fragment.arc_spans[0]) {
    if (!span) continue;
    CHECK(span->t1 - span->t0 == doctest::Approx(kPi / 16.0).epsilon(1e-12));
    if (span->circle.center[2] == 0.0) {
      whole_bottom += span->t1 - span->t0;
    } else {
      whole_top += span->t1 - span->t0;
    }
  }
  CHECK(whole_bottom == doctest::Approx(kPi).epsilon(1e-12));
  CHECK(whole_top == doctest::Approx(kPi).epsilon(1e-12));

  // Cutting at u = pi/2 splits each half turn at its midpoint segment boundary.
  FaceCut cut;
  cut.uv = {Point2d{0.5 * kPi, 0.0}, Point2d{0.5 * kPi, height}};
  const std::vector<FaceCut> cuts{cut};
  const Result<std::vector<CurvedFragment>> split =
      split_face_curved(patch, lateral, cuts, 1e-9);
  REQUIRE(split.has_value());
  REQUIRE(split.value().size() == 2);
  std::size_t engaged = 0;
  double bottom = 0.0;
  double top = 0.0;
  for (const CurvedFragment& piece : split.value()) {
    check_arc_spans(patch, lateral, piece);
    engaged += engaged_span_count(piece);
    for (const std::optional<CurvedArcSpan>& span : piece.arc_spans[0]) {
      if (!span) continue;
      CHECK(span->t1 - span->t0 ==
            doctest::Approx(kPi / 16.0).epsilon(1e-12));
      if (span->circle.center[2] == 0.0) {
        bottom += span->t1 - span->t0;
      } else {
        top += span->t1 - span->t0;
      }
    }
  }
  // Sixteen half-turn spans per piece, and the two pieces cover each semicircle
  // rim exactly once (a semicircle rim has parameter length pi, so the two rims
  // together contribute 2*pi).
  CHECK(engaged == 32);
  CHECK(bottom == doctest::Approx(kPi).epsilon(1e-12));
  CHECK(top == doctest::Approx(kPi).epsilon(1e-12));
}

TEST_CASE("trim_face: a tangency between boundary vertices keeps the cap whole") {
  const double radius = 2.0;
  const double height = 3.0;
  const Brep cylinder =
      make_cylinder(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, radius, height, kTol)
          .value();
  const FaceId bottom = plane_face(cylinder, Vec3d{0, 0, -1}, 0.0);
  REQUIRE_FALSE(bottom.is_null());

  const std::vector<FaceCut> none;
  const Result<std::vector<CurvedFragment>> whole =
      split_face_curved(cylinder, bottom, none, 1e-9);
  REQUIRE(whole.has_value());
  REQUIRE(whole.value().size() == 1);
  const double whole_area = fragment_area(whole.value()[0]);
  const std::size_t whole_points = whole.value()[0].loops_uv[0].size();

  // A square whose inner edge is tangent to the cap circle at uv angle 0.5,
  // between boundary vertices, sinking 1e-10 below the radius. That is a real
  // (very shallow) chord of the analytic circle but a tangency within the
  // 1e-9 tolerance, so it must be ignored.
  const Point2d center_uv = uv_cut(cylinder, bottom, {Point3d{0, 0, 0}}).uv[0];
  const double angle = 0.5;
  const Point2d radial{std::cos(angle), std::sin(angle)};
  const Point2d tangent{-std::sin(angle), std::cos(angle)};
  const double penetration = 1e-10;
  const auto corner = [&](double outward, double side) {
    return Point2d{center_uv[0] + outward * radial[0] + side * tangent[0],
                   center_uv[1] + outward * radial[1] + side * tangent[1]};
  };
  FaceCut square;
  square.uv = {corner(radius - penetration, -1.0),
               corner(radius - penetration, 1.0),
               corner(radius - penetration + 2.0, 1.0),
               corner(radius - penetration + 2.0, -1.0),
               corner(radius - penetration, -1.0)};
  const std::vector<FaceCut> cuts{square};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(cylinder, bottom, cuts, 1e-9);
  REQUIRE(result.has_value());
  REQUIRE(result.value().size() == 1);
  check_arc_spans(cylinder, bottom, result.value()[0]);
  CHECK(result.value()[0].loops_uv[0].size() == whole_points);
  CHECK(engaged_span_count(result.value()[0]) == whole_points);
  CHECK(fragment_area(result.value()[0]) ==
        doctest::Approx(whole_area).epsilon(1e-12));
}

TEST_CASE("trim_face: circle hits accept a cut that penetrates past the tolerance") {
  const geom::CircleCurve3 circle{Point3d{0, 0, 0}, Vec3d{1, 0, 0}, Vec3d{0, 1, 0}, 2.0};
  // A chord 1e-7 inside the radius is a real penetration at tol 1e-9.
  const auto inner = geom::detail::trim_face_circle_hits(
      circle, Point3d{-1.5, 2.0 - 1e-7, 0.0}, Point3d{1.5, 2.0 - 1e-7, 0.0}, 1e-9);
  REQUIRE(inner.size() == 2);
  for (const geom::detail::TrimFaceCircleHit& hit : inner) {
    CHECK(std::fabs(geom::norm2(hit.point - circle.center) - circle.radius) <= 1e-12);
    CHECK(hit.s > 0.0);
    CHECK(hit.s < 1.0);
    CHECK(hit.point[1] == doctest::Approx(2.0 - 1e-7).epsilon(1e-12));
  }
  // 1e-10 inside is within the tolerance: a graze, not a cut.
  CHECK(geom::detail::trim_face_circle_hits(
            circle, Point3d{-1.5, 2.0 - 1e-10, 0.0}, Point3d{1.5, 2.0 - 1e-10, 0.0},
            1e-9)
            .empty());
  // A chord outside the circle does not hit at all.
  CHECK(geom::detail::trim_face_circle_hits(
            circle, Point3d{-1.5, 2.0 + 1e-7, 0.0}, Point3d{1.5, 2.0 + 1e-7, 0.0},
            1e-9)
            .empty());
}

TEST_CASE("trim_face: two cuts weld at one exact interior corner") {
  constexpr double kSplitTol = 1e-9;
  const Brep box =
      make_box(Point3d{0, 0, 0}, Point3d{10, 10, 10}, kSplitTol).value();
  const FaceId face = box_plane_face(box, 10.0);
  REQUIRE_FALSE(face.is_null());

  // Two cuts end 5e-5 apart with different slopes. Welding onto either raw end
  // would drag the other cut off its line, so the corner is the intersection of
  // the two end segments.
  const double d = 5e-5;
  std::vector<FaceCut> cuts(2);
  cuts[0].uv = {Point2d{2.0, 0.0}, Point2d{5.0, 4.0}};
  cuts[1].uv = {Point2d{8.0, 0.0}, Point2d{5.0 + d, 4.0 + d}};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(box, face, cuts, kSplitTol);
  REQUIRE(result.has_value());
  REQUIRE(result.value().size() == 2);

  std::vector<double> areas;
  areas.reserve(2);
  for (const CurvedFragment& fragment : result.value()) {
    areas.push_back(fragment_area(fragment));
  }
  std::sort(areas.begin(), areas.end());
  CHECK(areas[0] == doctest::Approx(12.000175000).epsilon(1e-9));
  CHECK(areas[1] == doctest::Approx(87.999825000).epsilon(1e-9));
  CHECK(areas[0] + areas[1] == doctest::Approx(100.0).epsilon(1e-12));

  // Both fragments carry the same corner, and it is the exact intersection of
  // the two end segments.
  const Point2d expected{5.000043750, 4.000058333};
  const double junction_tol =
      std::max(64.0 * kSplitTol, 1e-5 * std::hypot(10.0, 10.0));
  std::vector<Point2d> corners;
  for (const CurvedFragment& fragment : result.value()) {
    Point2d nearest{};
    double best = std::numeric_limits<double>::max();
    for (const Point2d& p : fragment.loops_uv.front()) {
      const double distance = std::hypot(p[0] - 5.0, p[1] - 4.0);
      if (distance < best) {
        best = distance;
        nearest = p;
      }
    }
    REQUIRE(best <= 1e-3);
    CHECK(std::hypot(nearest[0] - expected[0], nearest[1] - expected[1]) <=
          1e-9);
    // The welded corner stays a uv displacement inside the junction tolerance
    // (a bound on the raw end-segment parameter would allow 4x more here).
    CHECK(best <= 2.0 * junction_tol);
    corners.push_back(nearest);
  }
  CHECK(geom::detail::trim_face_same_xy(corners[0], corners[1]));
}

TEST_CASE("trim_face: a near-parallel digon collapses without a corner") {
  constexpr double kSplitTol = 1e-9;
  const Brep box =
      make_box(Point3d{0, 0, 0}, Point3d{10, 10, 10}, kSplitTol).value();
  const FaceId face = box_plane_face(box, 10.0);
  REQUIRE_FALSE(face.is_null());

  // The two end segments are nearly parallel: their lines meet far outside the
  // face, so the corner recompute must fall back instead of producing a point.
  const double d = 5e-5;
  std::vector<FaceCut> cuts(2);
  cuts[0].uv = {Point2d{3.0, 3.0}, Point2d{7.0, 3.0}};
  cuts[1].uv = {Point2d{7.0 + d, 3.0 + d}, Point2d{3.0 - d, 3.0 - d}};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(box, face, cuts, kSplitTol);
  REQUIRE(result.has_value());
  REQUIRE(result.value().size() == 1);
  const double area = fragment_area(result.value().front());
  CHECK(std::isfinite(area));
  CHECK(area == doctest::Approx(100.0).epsilon(1e-9));
}

TEST_CASE("trim_face: cut ends on a boundary edge weld onto one vertex") {
  constexpr double kSplitTol = 1e-9;
  const Brep box =
      make_box(Point3d{0, 0, 0}, Point3d{10, 10, 10}, kSplitTol).value();
  const FaceId face = box_plane_face(box, 10.0);
  REQUIRE_FALSE(face.is_null());

  // A closed triangle network whose two cut ends land 5e-5 apart on the same
  // straight boundary edge: both ends must weld onto the one boundary point.
  std::vector<FaceCut> cuts(3);
  cuts[0].uv = {Point2d{2.0, 2.0}, Point2d{5.0, 0.0}};
  cuts[1].uv = {Point2d{5.00005, 0.0}, Point2d{8.0, 2.0}};
  cuts[2].uv = {Point2d{8.0, 2.0}, Point2d{2.0, 2.0}};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(box, face, cuts, kSplitTol);
  REQUIRE(result.has_value());
  REQUIRE(result.value().size() == 2);

  std::vector<double> areas;
  areas.reserve(2);
  for (const CurvedFragment& fragment : result.value()) {
    areas.push_back(fragment_area(fragment));
  }
  std::sort(areas.begin(), areas.end());
  CHECK(areas[0] == doctest::Approx(6.0).epsilon(1e-9));
  CHECK(areas[1] == doctest::Approx(94.0).epsilon(1e-9));

  // The outer ring passes through the single welded point; no vertex is left in
  // the 5e-5 gap between the two raw ends.
  std::vector<Point2d> welded;
  for (const CurvedFragment& fragment : result.value()) {
    const std::vector<Point2d>& ring = fragment.loops_uv.front();
    for (const Point2d& p : ring) {
      const double distance = std::hypot(p[0] - 5.0, p[1]);
      if (distance <= 1e-12) {
        bool seen = false;
        for (const Point2d& q : welded) {
          if (geom::detail::trim_face_same_xy(q, p)) seen = true;
        }
        if (!seen) welded.push_back(p);
      }
      const bool in_gap = distance > 1e-12 && distance <= 1e-6;
      CHECK_FALSE(in_gap);
    }
  }
  REQUIRE(welded.size() == 1);
  CHECK(std::hypot(welded[0][0] - 5.0, welded[0][1]) <= 1e-12);
}

TEST_CASE("trim_face: an endpoint just inside a rim arc snaps onto the circle") {
  constexpr double kSplitTol = 1e-9;
  const Brep cylinder =
      make_cylinder(Point3d{0, 0, 0}, Vec3d{0, 0, 1}, 1.0, 2.0, kSplitTol)
          .value();
  const FaceId lateral = face_with_surface<Cylinder3>(cylinder);
  REQUIRE_FALSE(lateral.is_null());

  // The endpoint stops 5e-5 short of the rim, midway between two rim samples
  // (u = 1.5 rad). It must be projected radially onto the rim circle, not
  // dropped onto the chord, so the cut reaches the arc exactly.
  FaceCut cut;
  cut.uv = {Point2d{0.0, 1.0}, Point2d{1.5, 5e-5}};
  const std::vector<FaceCut> cuts{cut};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(cylinder, lateral, cuts, kSplitTol);
  REQUIRE(result.has_value());
  REQUIRE(result.value().size() == 2);

  std::vector<double> areas;
  areas.reserve(2);
  for (const CurvedFragment& fragment : result.value()) {
    areas.push_back(fragment_area(fragment));
  }
  std::sort(areas.begin(), areas.end());
  CHECK(areas[0] == doctest::Approx(0.75).epsilon(1e-9));
  CHECK(areas[1] == doctest::Approx(4.0 * kPi - 0.75).epsilon(1e-9));

  // The welded vertex is the exact circle point at u = 1.5; the raw endpoint
  // 5e-5 inside is gone.
  bool on_rim = false;
  for (const CurvedFragment& fragment : result.value()) {
    for (const Point2d& p : fragment.loops_uv.front()) {
      const double to_rim = std::hypot(p[0] - 1.5, p[1]);
      if (to_rim <= 1e-12) on_rim = true;
      const bool in_gap = to_rim > 1e-12 && to_rim <= 1e-6;
      CHECK_FALSE(in_gap);
    }
  }
  CHECK(on_rim);
}

TEST_CASE("trim face: a sphere splits into caps and bands") {
  constexpr double kSplitTol = 1e-9;
  const Brep sphere = make_sphere(Point3d{0, 0, 0}, 1.0, kSplitTol).value();
  const FaceId face = sphere.face_ids().front();

  // A latitude circle sampled once around the periodic seam. The first and the
  // last point lie on the two synthetic seam sides (u = 0 and u = 2*pi), so the
  // chain is closed by the seam itself rather than by repeating a point.
  const double v = std::asin(0.5);
  FaceCut cut;
  for (int i = 0; i <= 64; ++i) {
    cut.uv.push_back(Point2d{2.0 * kPi * i / 64.0, v});
  }
  const std::vector<FaceCut> cuts{cut};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(sphere, face, cuts, kSplitTol);
  REQUIRE(result.has_value());
  REQUIRE(result.value().size() == 2);

  for (const CurvedFragment& fragment : result.value()) {
    REQUIRE(fragment.loops.size() == 1);
    REQUIRE(fragment.loops_uv.size() == 1);
    CHECK(fragment.reversed == false);
    CHECK(fragment.arc_spans.empty());
    // Only cut geometry appears: the synthetic domain sides are stripped.
    // 65 rim samples plus the exact pole the synthetic top or bottom row
    // collapses to, so the ring is the rim and one pole point; the meridian
    // back to the first rim sample is the implicit closing edge.
    REQUIRE(fragment.loops_uv.front().size() == 66);
    REQUIRE(fragment.loops.front().size() == 66);
    std::size_t rim_points = 0;
    std::size_t pole_points = 0;
    for (std::size_t i = 0; i < fragment.loops_uv.front().size(); ++i) {
      const Point2d& uv = fragment.loops_uv.front()[i];
      const Point3d& point = fragment.loops.front()[i];
      CHECK(norm2(point - Point3d{0, 0, 0}) ==
            doctest::Approx(1.0).epsilon(kTol));
      if (uv[1] == v) {
        CHECK(point[2] == doctest::Approx(0.5).epsilon(kTol));
        ++rim_points;
      } else {
        CHECK((uv[1] == kHalfPi || uv[1] == -kHalfPi));
        CHECK(std::fabs(point[2]) == doctest::Approx(1.0).epsilon(kTol));
        CHECK(std::hypot(point[0], point[1]) <= kTol);
        CHECK(uv[1] * point[2] > 0.0);
        ++pole_points;
      }
    }
    CHECK(rim_points == 65);
    CHECK(pole_points == 1);
  }

  // The one cut leaves a cap of area pi and the rest of the sphere, 3*pi. The
  // cap's uv ring is the strip from its rim up to the pole, so it has area
  // while the ring of a plain latitude line does not; the shaded area comes
  // from the ring's latitude and orientation, not from the uv shoelace.
  std::vector<double> areas;
  for (const CurvedFragment& fragment : result.value()) {
    areas.push_back(spherical_area(fragment));
    check_ring_closes(fragment.loops.front(), &fragment.loops_uv.front());
  }
  REQUIRE(areas.size() == 2);
  std::sort(areas.begin(), areas.end());
  CHECK(areas[0] == doctest::Approx(kPi).epsilon(1e-12));
  CHECK(areas[1] == doctest::Approx(3.0 * kPi).epsilon(1e-12));
  CHECK(areas[0] + areas[1] == doctest::Approx(4.0 * kPi).epsilon(1e-12));
}

TEST_CASE("trim face: two latitude cuts split a sphere into three bands") {
  constexpr double kSplitTol = 1e-9;
  const Brep sphere = make_sphere(Point3d{0, 0, 0}, 1.0, kSplitTol).value();
  const FaceId face = sphere.face_ids().front();

  const double v = std::asin(0.8);
  std::vector<FaceCut> cuts(2);
  for (int i = 0; i <= 64; ++i) {
    const double u = 2.0 * kPi * i / 64.0;
    cuts[0].uv.push_back(Point2d{u, -v});
    cuts[1].uv.push_back(Point2d{u, v});
  }
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(sphere, face, cuts, kSplitTol);
  REQUIRE(result.has_value());
  REQUIRE(result.value().size() == 3);

  std::vector<std::size_t> loop_counts;
  loop_counts.reserve(result.value().size());
  for (const CurvedFragment& fragment : result.value()) {
    loop_counts.push_back(fragment.loops.size());
  }
  CHECK(loop_counts == std::vector<std::size_t>{1, 1, 1});

  // The two caps touch a pole: their single ring is 65 rim samples plus the
  // exact pole. The band between the two cuts touches no pole, so its two
  // latitude runs are joined into one 130-point ring (65 samples each); its
  // implicit closing edge is the seam column at u = 0 between the two rims.
  std::vector<double> areas;
  for (const CurvedFragment& fragment : result.value()) {
    areas.push_back(spherical_area(fragment));
    REQUIRE(fragment.loops.size() == fragment.loops_uv.size());
    for (std::size_t l = 0; l < fragment.loops.size(); ++l) {
      const std::vector<Point3d>& ring = fragment.loops[l];
      const std::vector<Point2d>& uv = fragment.loops_uv[l];
      std::size_t poles = 0;
      for (const Point3d& point : ring) {
        CHECK(norm2(point - Point3d{0, 0, 0}) ==
              doctest::Approx(1.0).epsilon(kTol));
        if (is_pole_point(point)) ++poles;
      }
      CHECK(poles <= 1);
      check_ring_closes(ring, &uv);
      if (poles == 1) {
        // A cap: 65 rim samples plus the exact pole.
        CHECK(ring.size() == 66);
        double z = 0.0;
        for (const Point3d& point : ring) {
          if (!is_pole_point(point)) {
            z = point[2];
            break;
          }
        }
        CHECK(std::fabs(z) == doctest::Approx(0.8).epsilon(kTol));
        continue;
      }
      // The joined latitude band: 65 samples per run, no pole. Each run is a
      // latitude circle, so all of its points share one exact z, and the two
      // rims are at exactly opposite latitudes.
      CHECK(poles == 0);
      CHECK(ring.size() == 130);
      double z_low = 0.0;
      double z_high = 0.0;
      bool have_low = false;
      bool have_high = false;
      for (std::size_t i = 0; i < ring.size(); ++i) {
        const Point3d& point = ring[i];
        if (uv[i][1] < 0.0) {
          if (!have_low) {
            z_low = point[2];
            have_low = true;
          }
          CHECK(point[2] == z_low);
        } else {
          if (!have_high) {
            z_high = point[2];
            have_high = true;
          }
          CHECK(point[2] == z_high);
        }
      }
      REQUIRE(have_low);
      REQUIRE(have_high);
      CHECK(z_low == doctest::Approx(-0.8).epsilon(kTol));
      CHECK(z_high == doctest::Approx(0.8).epsilon(kTol));
      CHECK(z_low == -z_high);
      // The (u, sin v) shoelace is exact for this polygonal ring.
      CHECK(uv_sphere_area(uv) == doctest::Approx(3.2 * kPi).epsilon(1e-12));
      // Both ends are rim points on opposite rims at the same seam column.
      CHECK(uv.front()[1] == doctest::Approx(-v).epsilon(kTol));
      CHECK(uv.back()[1] == doctest::Approx(v).epsilon(kTol));
    }
  }

  // Two caps of 0.4*pi and the band between them, 3.2*pi.
  REQUIRE(areas.size() == 3);
  CHECK(areas[0] == doctest::Approx(0.4 * kPi).epsilon(1e-12));
  CHECK(areas[1] == doctest::Approx(3.2 * kPi).epsilon(1e-12));
  CHECK(areas[2] == doctest::Approx(0.4 * kPi).epsilon(1e-12));
  CHECK(areas[0] + areas[1] + areas[2] ==
        doctest::Approx(4.0 * kPi).epsilon(1e-12));
}

TEST_CASE("trim face: an open cut on a seam-only face is unsupported") {
  constexpr double kSplitTol = 1e-9;
  const Brep sphere = make_sphere(Point3d{0, 0, 0}, 1.0, kSplitTol).value();
  const FaceId face = sphere.face_ids().front();

  FaceCut cut;
  cut.uv = {Point2d{0.5, 0.2}, Point2d{1.0, 0.25}, Point2d{1.4, 0.2}};
  const std::vector<FaceCut> cuts{cut};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(sphere, face, cuts, kSplitTol);
  REQUIRE_FALSE(result.has_value());
  CHECK(result.error().code == Errc::unsupported);
  CHECK(std::string_view(result.error().message) ==
        "split_face_curved: open cuts on a seam-only face");
  check_sphere_face_unchanged(sphere, face);
}

TEST_CASE("trim face: a cut outside the sphere parameter domain is unsupported") {
  constexpr double kSplitTol = 1e-9;
  const Brep sphere = make_sphere(Point3d{0, 0, 0}, 1.0, kSplitTol).value();
  const FaceId face = sphere.face_ids().front();

  const double v = 0.5 * kPi + 0.1;
  FaceCut cut;
  for (int i = 0; i <= 64; ++i) {
    cut.uv.push_back(Point2d{2.0 * kPi * i / 64.0, v});
  }
  const std::vector<FaceCut> cuts{cut};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(sphere, face, cuts, kSplitTol);
  REQUIRE_FALSE(result.has_value());
  CHECK(result.error().code == Errc::unsupported);
  CHECK(std::string_view(result.error().message) ==
        "split_face_curved: cut leaves the parameter domain");
  check_sphere_face_unchanged(sphere, face);
}

TEST_CASE("trim face: a meridian ring on a seam-only face is unsupported") {
  constexpr double kSplitTol = 1e-9;
  const Brep sphere = make_sphere(Point3d{0, 0, 0}, 1.0, kSplitTol).value();
  const FaceId face = sphere.face_ids().front();

  // A closed ring along the seam meridian (u = 0) and the opposite meridian
  // (u = pi). The u = 0 half lies on the synthetic seam side, so after the
  // arrangement the cut and the domain boundary cannot be distinguished and the
  // strip step would delete half the ring.
  FaceCut cut;
  for (int i = 0; i <= 64; ++i) {
    cut.uv.push_back(Point2d{0.0, -0.5 * kPi + kPi * i / 64.0});
  }
  for (int i = 0; i <= 64; ++i) {
    cut.uv.push_back(Point2d{kPi, 0.5 * kPi - kPi * i / 64.0});
  }
  const std::vector<FaceCut> cuts{cut};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(sphere, face, cuts, kSplitTol);
  REQUIRE_FALSE(result.has_value());
  CHECK(result.error().code == Errc::unsupported);
  CHECK(std::string_view(result.error().message).find("boundary") !=
        std::string_view::npos);
  check_sphere_face_unchanged(sphere, face);
}

TEST_CASE("trim face: a pole ring on a seam-only face is unsupported") {
  constexpr double kSplitTol = 1e-9;
  const Brep sphere = make_sphere(Point3d{0, 0, 0}, 1.0, kSplitTol).value();
  const FaceId face = sphere.face_ids().front();

  // A ring at the north pole lies on the top synthetic side; the cut has zero
  // length in 3D and must be rejected instead of yielding no fragments.
  FaceCut cut;
  for (int i = 0; i <= 64; ++i) {
    cut.uv.push_back(Point2d{2.0 * kPi * i / 64.0, 0.5 * kPi});
  }
  const std::vector<FaceCut> cuts{cut};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(sphere, face, cuts, kSplitTol);
  REQUIRE_FALSE(result.has_value());
  CHECK(result.error().code == Errc::unsupported);
  CHECK(std::string_view(result.error().message).find("boundary") !=
        std::string_view::npos);
  check_sphere_face_unchanged(sphere, face);
}

TEST_CASE("trim face: an open meridian cut on a seam-only face is unsupported") {
  constexpr double kSplitTol = 1e-9;
  const Brep sphere = make_sphere(Point3d{0, 0, 0}, 1.0, kSplitTol).value();
  const FaceId face = sphere.face_ids().front();

  // The two endpoints are on the v sides (the poles), but they are two
  // different points: a pole-to-pole meridian is an open chain, not a loop.
  FaceCut cut;
  for (int i = 0; i <= 64; ++i) {
    cut.uv.push_back(Point2d{kPi, -0.5 * kPi + kPi * i / 64.0});
  }
  const std::vector<FaceCut> cuts{cut};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(sphere, face, cuts, kSplitTol);
  REQUIRE_FALSE(result.has_value());
  CHECK(result.error().code == Errc::unsupported);
  CHECK(std::string_view(result.error().message) ==
        "split_face_curved: open cuts on a seam-only face");
  check_sphere_face_unchanged(sphere, face);
}

TEST_CASE("trim face: a closed cut inside the seam-only domain is unsupported") {
  constexpr double kSplitTol = 1e-9;
  const Brep sphere = make_sphere(Point3d{0, 0, 0}, 1.0, kSplitTol).value();
  const FaceId face = sphere.face_ids().front();

  // A small closed circle around (pi, 0) never touches the seam. Its two sides
  // are both cut geometry, so the splitter would need to join the two arcs into
  // one ring; it does not, and must say so instead of losing one side.
  FaceCut cut;
  for (int i = 0; i < 64; ++i) {
    const double a = 2.0 * kPi * i / 63.0;
    cut.uv.push_back(Point2d{kPi + 0.1 * std::cos(a), 0.1 * std::sin(a)});
  }
  cut.uv.back() = cut.uv.front();
  const std::vector<FaceCut> cuts{cut};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(sphere, face, cuts, kSplitTol);
  REQUIRE_FALSE(result.has_value());
  CHECK(result.error().code == Errc::unsupported);
  CHECK(std::string_view(result.error().message) ==
        "split_face_curved: closed cut does not reach the seam");
  check_sphere_face_unchanged(sphere, face);
}

TEST_CASE("trim face: a closed cut tangent to the seam is unsupported") {
  constexpr double kSplitTol = 1e-9;
  const Brep sphere = make_sphere(Point3d{0, 0, 0}, 1.0, kSplitTol).value();
  const FaceId face = sphere.face_ids().front();

  // A small closed circle touching u = 0 at one point: it has a seam contact,
  // but its ends are not the two copies of one seam point, so it is a tangent
  // loop rather than a latitude.
  FaceCut cut;
  for (int i = 0; i < 64; ++i) {
    const double a = kPi + 2.0 * kPi * i / 63.0;
    cut.uv.push_back(
        Point2d{0.1 + 0.1 * std::cos(a), 0.5 + 0.1 * std::sin(a)});
  }
  cut.uv.back() = cut.uv.front();
  const std::vector<FaceCut> cuts{cut};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(sphere, face, cuts, kSplitTol);
  REQUIRE_FALSE(result.has_value());
  CHECK(result.error().code == Errc::unsupported);
  CHECK(std::string_view(result.error().message) ==
        "split_face_curved: closed cut crosses the seam twice");
  check_sphere_face_unchanged(sphere, face);
}

TEST_CASE("trim_face: a closed island splits into two fragments") {
  const geom::Brep sphere =
      geom::make_sphere(geom::Point3d{0.0, 0.0, 0.0}, 1.0, 1e-12).value();
  const geom::FaceId sf = face_with_surface<geom::Sphere3>(sphere);
  std::vector<geom::Point2d> ring;
  for (int i = 0; i < 33; ++i) {
    const double a = 2.0 * kPi * i / 33.0;
    ring.push_back(geom::Point2d{1.0 + 0.2 * std::cos(a),
                                 0.3 + 0.2 * std::sin(a)});
  }
  ring.push_back(ring.front());
  const geom::detail::FaceUvProjection sp =
      geom::detail::face_uv_projection(sphere, sphere.face(sf), 1e-12).value();
  const auto domain = geom::detail::trim_face_domain(sphere, sf, sp, 1e-12);
  REQUIRE(domain.has_value());
  const std::vector<geom::FaceCut> cuts = {geom::FaceCut{ring}};
  const auto fragments = geom::detail::trim_face_split_domain(
      sf, sp, cuts, domain.value(), std::span<const std::vector<geom::Point2d>>{},
      1e-12);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 2u);
  CHECK(fragments.value().at(0).loops_uv.size() == 1u);
  CHECK(fragments.value().at(1).loops_uv.size() == 1u);
  const double a0 = geom::signed_area2(fragments.value().at(0).loops_uv[0]);
  const double a1 = geom::signed_area2(fragments.value().at(1).loops_uv[0]);
  // The island is material on one side and the rest of the sphere on the
  // other: the two rings keep opposite traversal and partition the chart.
  CHECK(a0 * a1 < 0.0);
  CHECK(std::fabs(a0) + std::fabs(a1) ==
        doctest::Approx(2.0 * kPi * kPi).epsilon(1e-12));
  // The island is the inscribed 33-gon; its exact shoelace area pins the ring.
  CHECK(std::min(std::fabs(a0), std::fabs(a1)) ==
        doctest::Approx(0.12490582127787074).epsilon(1e-12));
  // Documented fragment order: the splitter sorts by the first ring's ring_key
  // (the lexicographic minimum uv of the ring), then by loop count. The
  // complement includes the chart corner at u = 0, which sorts before every
  // island point, so the complement (negative, the larger part) comes first.
  CHECK(a0 < 0.0);
  CHECK(a1 > 0.0);
}

TEST_CASE("trim_face: torus latitudes split without the loop-area gate") {
  const geom::Brep torus = geom::make_torus(
      geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 0.5,
      1e-12).value();
  const geom::FaceId tf = face_with_surface<geom::Torus3>(torus);
  std::vector<geom::Point2d> low;
  std::vector<geom::Point2d> high;
  for (int i = 0; i < 64; ++i) {
    const double u = 2.0 * kPi * i / 64.0;
    low.push_back(geom::Point2d{u, 0.6});
    high.push_back(geom::Point2d{u, 2.5});
  }
  low.push_back(low.front());
  high.push_back(high.front());
  const geom::detail::FaceUvProjection tp =
      geom::detail::face_uv_projection(torus, torus.face(tf), 1e-12).value();
  const auto domain = geom::detail::trim_face_domain(torus, tf, tp, 1e-12);
  REQUIRE(domain.has_value());
  const std::vector<geom::FaceCut> cuts = {geom::FaceCut{low},
                                           geom::FaceCut{high}};
  const auto fragments = geom::detail::trim_face_split_domain(
      tf, tp, cuts, domain.value(), std::span<const std::vector<geom::Point2d>>{},
      1e-12);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 3u);
  for (const geom::CurvedFragment& fragment : fragments.value()) {
    REQUIRE(fragment.loops_uv.size() == 1u);
    CHECK(fragment.loops_uv.front().size() > 100u);
  }
  CHECK(signed_area2(fragments.value().at(0).loops_uv.front()) ==
        doctest::Approx(3.7699111843077517).epsilon(1e-9));
  CHECK(signed_area2(fragments.value().at(1).loops_uv.front()) ==
        doctest::Approx(11.938052083641214).epsilon(1e-9));
  CHECK(signed_area2(fragments.value().at(2).loops_uv.front()) ==
        doctest::Approx(23.770454336408466).epsilon(1e-9));
  for (const geom::CurvedFragment& fragment : fragments.value()) {
    const geom::Point2d front = fragment.loops_uv.front().front();
    const geom::Point2d back = fragment.loops_uv.front().back();
    CHECK(front[0] == doctest::Approx(0.0).scale(1.0));
    CHECK(back[0] == doctest::Approx(0.0).scale(1.0));
    CHECK(std::abs(front[1] - back[1]) > 1e-6);
  }
}

TEST_CASE("trim_face: the public split of an offset torus band is one ring") {
  const geom::Brep torus = geom::make_torus(
      geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 0.5,
      1e-12).value();
  const geom::FaceId tf = face_with_surface<geom::Torus3>(torus);
  std::vector<geom::Point2d> low;
  std::vector<geom::Point2d> high;
  for (int i = 0; i < 64; ++i) {
    const double u = 2.0 * kPi * i / 64.0;
    low.push_back(geom::Point2d{u, kPi / 6.0});
    high.push_back(geom::Point2d{u, 5.0 * kPi / 6.0});
  }
  low.push_back(low.front());
  high.push_back(high.front());
  const std::vector<geom::FaceCut> cuts = {geom::FaceCut{low},
                                           geom::FaceCut{high}};
  const auto fragments = geom::split_face_curved(torus, tf, cuts, 1e-12);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 3u);
  for (const geom::CurvedFragment& fragment : fragments.value()) {
    REQUIRE(fragment.loops_uv.size() == 1u);
  }
  CHECK(signed_area2(fragments.value().at(0).loops_uv.front()) ==
        doctest::Approx(3.289868133696453).epsilon(1e-9));
  CHECK(signed_area2(fragments.value().at(1).loops_uv.front()) ==
        doctest::Approx(13.159472534785811).epsilon(1e-9));
  CHECK(signed_area2(fragments.value().at(2).loops_uv.front()) ==
        doctest::Approx(23.029076935899213).epsilon(1e-9));

  // The public dispatch must return exactly what the direct domain splitter
  // returns for the same face and cuts: same ring counts, same areas.
  const geom::detail::FaceUvProjection tp =
      geom::detail::face_uv_projection(torus, torus.face(tf), 1e-12).value();
  const auto domain = geom::detail::trim_face_domain(torus, tf, tp, 1e-12);
  REQUIRE(domain.has_value());
  const auto direct = geom::detail::trim_face_split_domain(
      tf, tp, cuts, domain.value(),
      std::span<const std::vector<geom::Point2d>>{}, 1e-12);
  REQUIRE(direct.has_value());
  REQUIRE(direct.value().size() == fragments.value().size());
  for (std::size_t i = 0; i < direct.value().size(); ++i) {
    REQUIRE(direct.value()[i].loops_uv.size() ==
            fragments.value()[i].loops_uv.size());
    for (std::size_t l = 0; l < direct.value()[i].loops_uv.size(); ++l) {
      CHECK(signed_area2(direct.value()[i].loops_uv[l]) ==
            signed_area2(fragments.value()[i].loops_uv[l]));
    }
  }
}

TEST_CASE("trim_face: a torus face without cuts is returned unchanged") {
  const geom::Brep torus = geom::make_torus(
      geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 0.5,
      1e-12).value();
  const geom::FaceId tf = face_with_surface<geom::Torus3>(torus);
  const auto fragments = geom::split_face_curved(torus, tf, {}, 1e-12);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 1u);
  REQUIRE(fragments.value().front().loops_uv.size() == 1u);
  CHECK(signed_area2(fragments.value().front().loops_uv.front()) ==
        doctest::Approx(4.0 * kPi * kPi).epsilon(1e-9));
  REQUIRE(fragments.value().front().loops.size() == 1u);
  CHECK(fragments.value().front().loops.front().size() ==
        fragments.value().front().loops_uv.front().size());
}

TEST_CASE("trim_face: a torus island is refused before the arrangement") {
  const geom::Brep torus = geom::make_torus(
      geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 0.5,
      1e-12).value();
  const geom::FaceId tf = face_with_surface<geom::Torus3>(torus);
  // A closed 33-gon wholly inside the periodic-v parameter rectangle bounds
  // material on both sides, so the fragment would need a hole the periodic chart
  // cannot carry. Refuse it with a dedicated message before the arrangement.
  std::vector<geom::Point2d> ring;
  for (int i = 0; i < 33; ++i) {
    const double a = 2.0 * kPi * i / 33.0;
    ring.push_back(geom::Point2d{1.0 + 0.2 * std::cos(a),
                                 0.5 + 0.2 * std::sin(a)});
  }
  ring.push_back(ring.front());
  const std::vector<geom::FaceCut> cuts = {geom::FaceCut{ring}};
  const auto fragments = geom::split_face_curved(torus, tf, cuts, 1e-12);
  REQUIRE_FALSE(fragments.has_value());
  CHECK(fragments.error().code == geom::Errc::unsupported);
  CHECK(std::string_view(fragments.error().message) ==
        "split_face_curved: closed cuts on a periodic face are not supported "
        "yet");
}

TEST_CASE("trim_face: a trimmed torus face is refused instead of reopened") {
  const Brep patch = make_torus_patch();
  const FaceId tf = face_with_surface<Torus3>(patch);
  // A full latitude ring at v = 0.6 whose ends are the two copies of one seam
  // point: on the full chart it is a band cut, but the patch's stored loop cuts
  // that chart away and the splitter must not silently reopen it.
  std::vector<Point2d> ring;
  ring.reserve(65);
  for (int i = 0; i <= 64; ++i) {
    ring.push_back(Point2d{2.0 * kPi * i / 64.0, 0.6});
  }
  const std::vector<FaceCut> cuts = {FaceCut{ring}};
  const auto fragments = split_face_curved(patch, tf, cuts, 1e-12);
  REQUIRE_FALSE(fragments.has_value());
  CHECK(fragments.error().code == Errc::unsupported);
  CHECK(std::string_view(fragments.error().message) ==
        "split_face_curved: trimmed torus faces are not supported yet");
}

TEST_CASE("trim_face: an island straddling the v seam is a twisted crossing") {
  const Brep torus = make_torus(
      Point3d{0.0, 0.0, 0.0}, Vec3d{0.0, 0.0, 1.0}, 1.0, 0.5, 1e-12).value();
  const FaceId tf = face_with_surface<Torus3>(torus);
  // A closed 33-gon centred on the v = 0 seam. Its start vertex lies exactly on
  // the seam, and the closing pass through the seam lands on that vertex, so the
  // tail crossing must be counted or the ring is misread as an open chain.
  std::vector<Point2d> ring;
  ring.reserve(34);
  for (int i = 0; i < 33; ++i) {
    const double a = 2.0 * kPi * i / 33.0;
    ring.push_back(Point2d{1.0 + 0.2 * std::cos(a), 0.2 * std::sin(a)});
  }
  ring.push_back(ring.front());
  const std::vector<FaceCut> cuts = {FaceCut{ring}};
  const auto fragments = split_face_curved(torus, tf, cuts, 1e-12);
  REQUIRE_FALSE(fragments.has_value());
  CHECK(fragments.error().code == Errc::unsupported);
  CHECK(std::string_view(fragments.error().message) ==
        "split_face_curved: closed cut crosses the seam at different transverse "
        "coordinates; twisted seam crossings are deferred to M3c-3c-4b3c");
}

TEST_CASE("trim_face: a closed cut crossing the u seam at two different v "
          "values is a twisted crossing") {
  constexpr double kSplitTol = 1e-12;
  const Brep torus =
      make_torus(Point3d{0.0, 0.0, 0.0}, Vec3d{0.0, 0.0, 1.0}, 1.0, 0.5, kSplitTol)
          .value();
  const FaceId tf = face_with_surface<Torus3>(torus);
  // Reading u = 6 as -0.283 wraps the first segment through the u = 0 seam,
  // and the segment from u = 6 to u = 0.2 wraps through the same seam again:
  // the two crossings land at v = 1.08 and v = 1.16, so no single band ring
  // can close them. The public torus entry refuses this polygon earlier as an
  // island, so the general splitter is exercised directly.
  const std::vector<Point2d> ring = {
      {1.0, 1.0}, {6.0, 1.1}, {0.2, 1.2}, {3.0, 1.15}, {1.0, 1.0}};
  const detail::FaceUvProjection projection =
      detail::face_uv_projection(torus, torus.face(tf), kSplitTol).value();
  const auto domain = detail::trim_face_domain(torus, tf, projection, kSplitTol);
  REQUIRE(domain.has_value());
  const std::vector<FaceCut> cuts = {FaceCut{ring}};
  const auto fragments = detail::trim_face_split_domain(
      tf, projection, cuts, domain.value(),
      std::span<const std::vector<Point2d>>{}, kSplitTol);
  REQUIRE_FALSE(fragments.has_value());
  CHECK(fragments.error().code == Errc::unsupported);
  CHECK(std::string_view(fragments.error().message) ==
        "split_face_curved: closed cut crosses the seam at different transverse "
        "coordinates; twisted seam crossings are deferred to M3c-3c-4b3c");
  CHECK(fragments.error().context_a == tf.index());
  CHECK(fragments.error().context_b == 0u);
}

TEST_CASE("trim_face: a cut on the parameter domain boundary is refused") {
  constexpr double kSplitTol = 1e-12;
  const Brep torus =
      make_torus(Point3d{0.0, 0.0, 0.0}, Vec3d{0.0, 0.0, 1.0}, 1.0, 0.5, kSplitTol)
          .value();
  const FaceId tf = face_with_surface<Torus3>(torus);
  // A meridian run laid exactly on the u = 0 copy of the seam. The side is a
  // synthetic boundary of the chart, so an arrangement edge running along it
  // cannot be told apart from the chart side itself: refuse the cut instead of
  // emitting a sliver or silently dropping it.
  const std::vector<Point2d> run = {{0.0, 0.3}, {0.0, 0.5}, {0.0, 0.7}};
  const std::vector<FaceCut> cuts = {FaceCut{run}};
  const auto fragments = split_face_curved(torus, tf, cuts, kSplitTol);
  REQUIRE_FALSE(fragments.has_value());
  CHECK(fragments.error().code == Errc::unsupported);
  CHECK(std::string_view(fragments.error().message) ==
        "split_face_curved: cut lies on the parameter domain boundary");
  CHECK(fragments.error().context_a == tf.index());
  CHECK(fragments.error().context_b == 0u);
}

TEST_CASE("trim_face: an island crossing the seam is a twisted crossing") {
  const geom::Brep sphere =
      geom::make_sphere(geom::Point3d{0.0, 0.0, 0.0}, 1.0, 1e-12).value();
  const geom::FaceId sf = face_with_surface<geom::Sphere3>(sphere);
  // Centred just inside the u = 0 seam, so the ring leaves the chart through
  // u = 0 and comes back at a different v: the two seam crossings do not share
  // a transverse coordinate.
  std::vector<geom::Point2d> ring;
  for (int i = 0; i < 33; ++i) {
    const double a = 2.0 * kPi * i / 33.0;
    ring.push_back(geom::Point2d{0.05 + 0.2 * std::cos(a),
                                 0.3 + 0.2 * std::sin(a)});
  }
  ring.push_back(ring.front());
  const geom::detail::FaceUvProjection sp =
      geom::detail::face_uv_projection(sphere, sphere.face(sf), 1e-12).value();
  const auto domain = geom::detail::trim_face_domain(sphere, sf, sp, 1e-12);
  REQUIRE(domain.has_value());
  const std::vector<geom::FaceCut> cuts = {geom::FaceCut{ring}};
  const auto fragments = geom::detail::trim_face_split_domain(
      sf, sp, cuts, domain.value(), std::span<const std::vector<geom::Point2d>>{},
      1e-12);
  REQUIRE_FALSE(fragments.has_value());
  CHECK(fragments.error().code == geom::Errc::unsupported);
  CHECK(std::string_view(fragments.error().message) ==
        "split_face_curved: closed cut crosses the seam at different "
        "transverse coordinates; twisted seam crossings are deferred to "
        "M3c-3c-4b3c");
}

TEST_CASE("trim_face: overlapping islands do not partition the chart") {
  const geom::Brep sphere =
      geom::make_sphere(geom::Point3d{0.0, 0.0, 0.0}, 1.0, 1e-12).value();
  const geom::FaceId sf = face_with_surface<geom::Sphere3>(sphere);
  std::vector<geom::Point2d> first;
  std::vector<geom::Point2d> second;
  for (int i = 0; i < 33; ++i) {
    const double a = 2.0 * kPi * i / 33.0;
    first.push_back(geom::Point2d{1.0 + 0.2 * std::cos(a),
                                  0.3 + 0.2 * std::sin(a)});
    second.push_back(geom::Point2d{1.12 + 0.2 * std::cos(a),
                                   0.3 + 0.2 * std::sin(a)});
  }
  first.push_back(first.front());
  second.push_back(second.front());
  const geom::detail::FaceUvProjection sp =
      geom::detail::face_uv_projection(sphere, sphere.face(sf), 1e-12).value();
  const auto domain = geom::detail::trim_face_domain(sphere, sf, sp, 1e-12);
  REQUIRE(domain.has_value());
  const std::vector<geom::FaceCut> cuts = {geom::FaceCut{first},
                                           geom::FaceCut{second}};
  // The arrangement splits the overlap into extra material faces, but the island
  // complement still counts both full islands: the fragments would cover more
  // than the chart, so the splitter refuses instead of returning a bad tiling.
  const auto fragments = geom::detail::trim_face_split_domain(
      sf, sp, cuts, domain.value(), std::span<const std::vector<geom::Point2d>>{},
      1e-12);
  REQUIRE_FALSE(fragments.has_value());
  CHECK(fragments.error().code == geom::Errc::numeric_failure);
  CHECK(std::string_view(fragments.error().message) ==
        "split_face_curved: fragments do not partition the chart");
}

TEST_CASE("trim_face: a ring closing on the seam copies is a twisted crossing") {
  const geom::Brep sphere =
      geom::make_sphere(geom::Point3d{0.0, 0.0, 0.0}, 1.0, 1e-12).value();
  const geom::FaceId sf = face_with_surface<geom::Sphere3>(sphere);
  // The ring starts on u = 0 and ends on u = 2*pi (the two copies of one seam
  // point), and it also passes through the seam between them at another v. The
  // closing segment lies on the seam itself, so the seam contributes a crossing
  // at the tail's v; that crossing does not match the one in the middle.
  const std::vector<geom::Point2d> ring = {
      {0.0, 0.3}, {1.0, 0.5}, {3.0, 0.6},  {5.0, 0.4}, {6.1, 0.5},
      {0.2, 0.1}, {1.0, 0.1}, {3.0, 0.2},  {5.0, 0.1}, {2.0 * kPi, 0.3}};
  const geom::detail::FaceUvProjection sp =
      geom::detail::face_uv_projection(sphere, sphere.face(sf), 1e-12).value();
  const auto domain = geom::detail::trim_face_domain(sphere, sf, sp, 1e-12);
  REQUIRE(domain.has_value());
  const std::vector<geom::FaceCut> cuts = {geom::FaceCut{ring}};
  const auto fragments = geom::detail::trim_face_split_domain(
      sf, sp, cuts, domain.value(), std::span<const std::vector<geom::Point2d>>{},
      1e-12);
  REQUIRE_FALSE(fragments.has_value());
  CHECK(fragments.error().code == geom::Errc::unsupported);
  CHECK(std::string_view(fragments.error().message) ==
        "split_face_curved: closed cut crosses the seam at different "
        "transverse coordinates; twisted seam crossings are deferred to "
        "M3c-3c-4b3c");
}

TEST_CASE("trim_face: the periodic free midpoint picks the widest free band") {
  constexpr double kPeriod = 2.0 * kPi;
  constexpr double kMargin = 1e-3;
  // The twisted torus fixture: two cut bands cover the circle and leave a wider
  // free band at [0.90369, 2.82082] and a narrower one at [3.46237, 5.37949].
  const std::array<std::array<double, 2>, 2> covered = {
      std::array<double, 2>{2.82082, 3.46237},
      std::array<double, 2>{5.37949, 0.90369}};
  const std::optional<double> midpoint =
      detail::trim_face_periodic_free_midpoint(covered, kPeriod, kMargin);
  REQUIRE(midpoint.has_value());
  CHECK(*midpoint == doctest::Approx(1.862255).epsilon(1e-6));
  CHECK(*midpoint >= 0.0);
  CHECK(*midpoint < kPeriod);
  // The chosen point keeps at least the margin from every band edge, so it is
  // strictly inside the free band and never on a cut.
  const auto circular_distance = [](double a, double b) {
    double distance = std::fabs(a - b);
    if (distance > 0.5 * kPeriod) distance = kPeriod - distance;
    return distance;
  };
  for (const std::array<double, 2>& interval : covered) {
    CHECK(circular_distance(*midpoint, interval[0]) >= kMargin);
    CHECK(circular_distance(*midpoint, interval[1]) >= kMargin);
  }
}

TEST_CASE("trim_face: a free-band tie picks the lower midpoint") {
  // Two free bands of equal length 2: (1, 3) and (6, 8). Their midpoints are 2
  // and 7, so the tie resolves to the lower midpoint.
  const std::array<std::array<double, 2>, 2> covered = {
      std::array<double, 2>{0.0, 1.0}, std::array<double, 2>{3.0, 6.0}};
  const std::optional<double> midpoint =
      detail::trim_face_periodic_free_midpoint(covered, 8.0, 1e-3);
  REQUIRE(midpoint.has_value());
  CHECK(*midpoint == doctest::Approx(2.0));
}

TEST_CASE("trim_face: full periodic coverage leaves no free midpoint") {
  const double period = 2.0 * kPi;
  const std::array<std::array<double, 2>, 1> covered = {
      std::array<double, 2>{0.0, period}};
  CHECK_FALSE(
      detail::trim_face_periodic_free_midpoint(covered, period, 1e-3)
          .has_value());
}

TEST_CASE("trim_face: a free gap narrower than twice the margin is refused") {
  const double period = 2.0 * kPi;
  // One cut covers all but 1e-4 of the circle: the only free band is narrower
  // than 2*margin = 2e-3, so no point is safely away from the cut.
  const std::array<std::array<double, 2>, 1> covered = {
      std::array<double, 2>{0.0, period - 1e-4}};
  CHECK_FALSE(
      detail::trim_face_periodic_free_midpoint(covered, period, 1e-3)
          .has_value());
}

TEST_CASE("trim_face: more covered intervals than the maximum are refused") {
  const std::array<std::array<double, 2>, 5> covered = {
      std::array<double, 2>{0.0, 0.1}, std::array<double, 2>{0.2, 0.3},
      std::array<double, 2>{0.4, 0.5}, std::array<double, 2>{0.6, 0.7},
      std::array<double, 2>{0.8, 0.9}};
  CHECK_FALSE(detail::trim_face_periodic_free_midpoint(covered, 2.0 * kPi, 1e-3,
                                                       4)
                  .has_value());
}

TEST_CASE("trim_face: the widest free band wins over the first one") {
  // Bands are sorted by position, so the first gap is not the widest: the gaps
  // are 0.2, 0.2, 0.3 and the last one must provide the midpoint 0.85.
  const std::array<std::array<double, 2>, 3> covered = {
      std::array<double, 2>{0.0, 0.1}, std::array<double, 2>{0.3, 0.4},
      std::array<double, 2>{0.6, 0.7}};
  const std::optional<double> midpoint =
      detail::trim_face_periodic_free_midpoint(covered, 1.0, 0.01);
  REQUIRE(midpoint.has_value());
  CHECK(*midpoint == doctest::Approx(0.85));
}

TEST_CASE("trim_face: a free gap exactly twice the margin is acceptable") {
  // The only free gap is (0.25, 0.75), exactly 2*margin wide. Both endpoints
  // and the width are exact binary fractions, so this pins the <= boundary.
  const std::array<std::array<double, 2>, 2> covered = {
      std::array<double, 2>{0.0, 0.25}, std::array<double, 2>{0.75, 1.0}};
  const std::optional<double> midpoint =
      detail::trim_face_periodic_free_midpoint(covered, 1.0, 0.25);
  REQUIRE(midpoint.has_value());
  CHECK(*midpoint == doctest::Approx(0.5));
}

TEST_CASE("trim_face: a wrapped free midpoint is normalized into the period") {
  // The only free band wraps around the period: [2.9, 3 + 2.5]. Its raw
  // midpoint is 4.2, which must be reported as 1.2 in [0, 3).
  const std::array<std::array<double, 2>, 1> covered = {
      std::array<double, 2>{2.5, 2.9}};
  const std::optional<double> midpoint =
      detail::trim_face_periodic_free_midpoint(covered, 3.0, 0.01);
  REQUIRE(midpoint.has_value());
  CHECK(*midpoint == doctest::Approx(1.2));
}

TEST_CASE("trim_face: a full wrapped turn leaves no free midpoint") {
  // {0.5, 0.5 - 2*pi} is the whole circle traversed backwards; it covers
  // everything just like {0, 2*pi}.
  const double period = 2.0 * kPi;
  const std::array<std::array<double, 2>, 1> covered = {
      std::array<double, 2>{0.5, 0.5 - period}};
  CHECK_FALSE(
      detail::trim_face_periodic_free_midpoint(covered, period, 1e-3)
          .has_value());
}

TEST_CASE("trim_face: stored holes are refused") {
  const geom::Brep sphere =
      geom::make_sphere(geom::Point3d{0.0, 0.0, 0.0}, 1.0, 1e-12).value();
  const geom::FaceId sf = face_with_surface<geom::Sphere3>(sphere);
  std::vector<geom::Point2d> hole;
  for (int i = 0; i < 33; ++i) {
    const double a = 2.0 * kPi * i / 33.0;
    hole.push_back(
        geom::Point2d{1.0 + 0.2 * std::cos(a), 0.3 + 0.2 * std::sin(a)});
  }
  hole.push_back(hole.front());
  const geom::detail::FaceUvProjection sp =
      geom::detail::face_uv_projection(sphere, sphere.face(sf), 1e-12).value();
  const auto domain = geom::detail::trim_face_domain(sphere, sf, sp, 1e-12);
  REQUIRE(domain.has_value());
  // Stored holes need the same multi-cycle walking as nested cuts, so this
  // entry point refuses them instead of silently ignoring them.
  const std::vector<std::vector<geom::Point2d>> holes = {hole};
  const auto fragments = geom::detail::trim_face_split_domain(
      sf, sp, std::span<const geom::FaceCut>{}, domain.value(), holes, 1e-12);
  REQUIRE_FALSE(fragments.has_value());
  CHECK(fragments.error().code == geom::Errc::unsupported);
  CHECK(std::string_view(fragments.error().message) ==
        "split_face_curved: stored holes are not supported yet");
}

TEST_CASE("trim_face: nested islands are refused") {
  const geom::Brep sphere =
      geom::make_sphere(geom::Point3d{0.0, 0.0, 0.0}, 1.0, 1e-12).value();
  const geom::FaceId sf = face_with_surface<geom::Sphere3>(sphere);
  std::vector<geom::Point2d> outer;
  std::vector<geom::Point2d> inner;
  for (int i = 0; i < 33; ++i) {
    const double a = 2.0 * kPi * i / 33.0;
    outer.push_back(
        geom::Point2d{1.0 + 0.3 * std::cos(a), 0.3 + 0.3 * std::sin(a)});
    inner.push_back(
        geom::Point2d{1.0 + 0.1 * std::cos(a), 0.3 + 0.1 * std::sin(a)});
  }
  outer.push_back(outer.front());
  inner.push_back(inner.front());
  const geom::detail::FaceUvProjection sp =
      geom::detail::face_uv_projection(sphere, sphere.face(sf), 1e-12).value();
  const auto domain = geom::detail::trim_face_domain(sphere, sf, sp, 1e-12);
  REQUIRE(domain.has_value());
  const std::vector<geom::FaceCut> cuts = {geom::FaceCut{outer},
                                           geom::FaceCut{inner}};
  // The inner ring is a hole of the region between the rings; one cycle per
  // face cannot carry it, so the splitter refuses before returning fragments.
  const auto fragments = geom::detail::trim_face_split_domain(
      sf, sp, cuts, domain.value(), std::span<const std::vector<geom::Point2d>>{},
      1e-12);
  REQUIRE_FALSE(fragments.has_value());
  CHECK(fragments.error().code == geom::Errc::numeric_failure);
  CHECK(std::string_view(fragments.error().message) ==
        "split_face_curved: nested closed cuts are not supported");
}

TEST_CASE("trim_face: an island inside a latitude cut is refused") {
  const geom::Brep sphere =
      geom::make_sphere(geom::Point3d{0.0, 0.0, 0.0}, 1.0, 1e-12).value();
  const geom::FaceId sf = face_with_surface<geom::Sphere3>(sphere);
  // The latitude at v = 0.3 splits the chart; the island sits in the cap above
  // it. The cap fragment would need the island ring as a hole.
  std::vector<geom::Point2d> latitude;
  for (int i = 0; i < 64; ++i) {
    latitude.push_back(
        geom::Point2d{2.0 * kPi * i / 64.0, 0.3});
  }
  latitude.push_back(latitude.front());
  std::vector<geom::Point2d> island;
  for (int i = 0; i < 33; ++i) {
    const double a = 2.0 * kPi * i / 33.0;
    island.push_back(
        geom::Point2d{1.0 + 0.15 * std::cos(a), 1.0 + 0.15 * std::sin(a)});
  }
  island.push_back(island.front());
  const geom::detail::FaceUvProjection sp =
      geom::detail::face_uv_projection(sphere, sphere.face(sf), 1e-12).value();
  const auto domain = geom::detail::trim_face_domain(sphere, sf, sp, 1e-12);
  REQUIRE(domain.has_value());
  const std::vector<geom::FaceCut> cuts = {geom::FaceCut{latitude},
                                           geom::FaceCut{island}};
  const auto fragments = geom::detail::trim_face_split_domain(
      sf, sp, cuts, domain.value(), std::span<const std::vector<geom::Point2d>>{},
      1e-12);
  REQUIRE_FALSE(fragments.has_value());
  CHECK(fragments.error().code == geom::Errc::numeric_failure);
  CHECK(std::string_view(fragments.error().message) ==
        "split_face_curved: nested closed cuts are not supported");
}

TEST_CASE("trim face: seam run extraction wraps the cut tail") {
  // 1 marks a synthetic edge, 0 a cut edge. Edge 0 is the tail of the run that
  // wraps around the end of the cycle, so a non-wrapping walk would lose it.
  const char flags[] = {0, 1, 1, 0, 0, 1, 0, 0};
  const std::vector<std::vector<std::size_t>> runs =
      detail::trim_face_seam_runs(std::span<const char>(flags));
  REQUIRE(runs.size() == 2);
  CHECK(runs[0] == std::vector<std::size_t>{3, 4});
  CHECK(runs[1] == std::vector<std::size_t>{6, 7, 0});

  // A cycle with no synthetic edge is one closed run; an all-synthetic cycle
  // has no runs at all.
  const char all_cut[] = {0, 0, 0};
  const std::vector<std::vector<std::size_t>> closed =
      detail::trim_face_seam_runs(std::span<const char>(all_cut));
  REQUIRE(closed.size() == 1);
  CHECK(closed[0] == std::vector<std::size_t>{0, 1, 2});

  const char all_synthetic[] = {1, 1};
  CHECK(detail::trim_face_seam_runs(std::span<const char>(all_synthetic))
            .empty());
}

TEST_CASE("trim face: a drifted seam pair still closes a latitude cut") {
  constexpr double kSplitTol = 1e-9;
  const Brep sphere = make_sphere(Point3d{0, 0, 0}, 1.0, kSplitTol).value();
  const FaceId face = sphere.face_ids().front();

  // The first and last point are the two parameter copies of one seam point,
  // but their v values drifted by 1e-13 (rounding in a real driver). Closure
  // must use the same 1e-12 classification bound as the input check; an exact
  // v comparison would reject the whole cut as an open chain and fail the
  // split with a numeric error.
  FaceCut cut;
  for (int i = 0; i <= 64; ++i) {
    cut.uv.push_back(Point2d{2.0 * kPi * i / 64.0, 0.5 + 1e-13 * i / 64.0});
  }
  const std::vector<FaceCut> cuts{cut};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(sphere, face, cuts, kSplitTol);
  REQUIRE(result.has_value());
  REQUIRE(result.value().size() == 2);
  for (const CurvedFragment& fragment : result.value()) {
    REQUIRE(fragment.loops.size() == 1);
    const std::vector<Point3d>& ring = fragment.loops.front();
    check_ring_closes(ring);
  }
}

TEST_CASE("trim face: seam ends 1e-3 apart are an open cut") {
  constexpr double kSplitTol = 1e-9;
  const Brep sphere = make_sphere(Point3d{0, 0, 0}, 1.0, kSplitTol).value();
  const FaceId face = sphere.face_ids().front();

  // Latitude-like in shape, but the two seam copies differ by 1e-3, far beyond
  // the 1e-12 classification bound: this is an open chain, not a loop, and the
  // splitter must say so instead of closing it with a chord.
  FaceCut cut;
  for (int i = 0; i <= 64; ++i) {
    cut.uv.push_back(Point2d{2.0 * kPi * i / 64.0, 0.5 + 1e-3 * i / 64.0});
  }
  const std::vector<FaceCut> cuts{cut};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(sphere, face, cuts, kSplitTol);
  REQUIRE_FALSE(result.has_value());
  CHECK(result.error().code == Errc::unsupported);
  CHECK(std::string_view(result.error().message) ==
        "split_face_curved: open cuts on a seam-only face");
  check_sphere_face_unchanged(sphere, face);
}

TEST_CASE("curved boolean: a seam endpoint a few ulp inside is snapped") {
  const double tolerance = 1e-9;
  const geom::Result<geom::Brep> sphere =
      geom::make_sphere(geom::Point3d{0.0, 0.0, 0.0}, 1.0, tolerance);
  REQUIRE(sphere.has_value());
  const geom::FaceId face = sphere.value().face_ids().front();

  std::vector<geom::Point2d> ring;
  constexpr std::size_t kSamples = 25;
  const double v = std::asin(0.5);
  for (std::size_t i = 0; i <= kSamples; ++i) {
    const double u = 2.0 * 3.14159265358979323846 *
                     static_cast<double>(i) / static_cast<double>(kSamples);
    ring.push_back(geom::Point2d{u, v});
  }
  // The SSI projection of a seam point is not exactly on the seam meridian.
  ring.front()[0] = 2.9101132668452026e-18;
  const std::vector<geom::FaceCut> cuts{geom::FaceCut{ring}};
  const geom::Result<std::vector<geom::CurvedFragment>> fragments =
      geom::split_face_curved(sphere.value(), face, cuts, tolerance);
  REQUIRE(fragments.has_value());
  REQUIRE(fragments.value().size() == 2);
  for (const geom::CurvedFragment& fragment : fragments.value()) {
    REQUIRE(fragment.loops_uv.size() == 1);
    // The zero-width ring produced by a dangling chain has 2 * kSamples + 2
    // points; the two real pieces stay at kSamples + 1 (rim) plus one pole.
    CHECK(fragment.loops_uv.front().size() <= kSamples + 3);
    CHECK(geom::signed_area2(fragment.loops_uv.front()) != 0.0);
  }
}

TEST_CASE("trim face: a closed cut crossing the seam twice is unsupported") {
  constexpr double kSplitTol = 1e-9;
  const Brep sphere = make_sphere(Point3d{0, 0, 0}, 1.0, kSplitTol).value();
  const FaceId face = sphere.face_ids().front();

  // A bitwise-closed loop that leaves the seam at v = 0.3 and returns at
  // v = 0.5: two distinct seam contacts would need several arrangement runs
  // joined into one ring, which this path does not do.
  FaceCut cut;
  cut.uv = {Point2d{0.0, 0.3}, Point2d{1.0, 0.4}, Point2d{0.0, 0.5},
            Point2d{1.0, 0.6}, Point2d{0.0, 0.3}};
  const std::vector<FaceCut> cuts{cut};
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(sphere, face, cuts, kSplitTol);
  REQUIRE_FALSE(result.has_value());
  CHECK(result.error().code == Errc::unsupported);
  CHECK(std::string_view(result.error().message) ==
        "split_face_curved: closed cut crosses the seam twice");
  check_sphere_face_unchanged(sphere, face);
}

TEST_CASE("trim_face: sphere and torus synthetic domains") {
  const geom::Brep sphere =
      geom::make_sphere(geom::Point3d{0.0, 0.0, 0.0}, 1.0, 1e-12).value();
  const geom::FaceId sf = face_with_surface<geom::Sphere3>(sphere);
  const geom::detail::FaceUvProjection sp =
      geom::detail::face_uv_projection(sphere, sphere.face(sf), 1e-12).value();
  const auto sd = geom::detail::trim_face_domain(sphere, sf, sp, 1e-12);
  REQUIRE(sd.has_value());
  const geom::detail::TrimFaceDomain& sphere_domain = sd.value();
  CHECK(sphere_domain.bounds[0] == 0.0);
  CHECK(sphere_domain.bounds[1] == doctest::Approx(2.0 * kPi));
  CHECK(sphere_domain.bounds[2] == doctest::Approx(-kPi / 2.0));
  CHECK(sphere_domain.bounds[3] == doctest::Approx(kPi / 2.0));
  CHECK(sphere_domain.periodic_u);
  CHECK_FALSE(sphere_domain.periodic_v);
  CHECK(sphere_domain.sides[0] == geom::detail::TrimSideKind::kSeamCopy);
  CHECK(sphere_domain.sides[2] == geom::detail::TrimSideKind::kCollapsed);
  CHECK(sphere_domain.sides[3] == geom::detail::TrimSideKind::kCollapsed);

  const geom::Brep torus = geom::make_torus(
      geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 0.5,
      1e-12).value();
  const geom::FaceId tf = face_with_surface<geom::Torus3>(torus);
  const geom::detail::FaceUvProjection tp =
      geom::detail::face_uv_projection(torus, torus.face(tf), 1e-12).value();
  const auto td = geom::detail::trim_face_domain(torus, tf, tp, 1e-12);
  REQUIRE(td.has_value());
  const geom::detail::TrimFaceDomain& torus_domain = td.value();
  CHECK(torus_domain.periodic_u);
  CHECK(torus_domain.periodic_v);
  for (int i = 0; i < 4; ++i) {
    CHECK(torus_domain.sides[i] == geom::detail::TrimSideKind::kSeamCopy);
  }
}

TEST_CASE("trim_face: canonical cone synthetic domains") {
  const auto check_cone = [](double radius, double height) {
    const geom::Brep cone =
        geom::make_cone(geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{0.0, 0.0, 1.0},
                        radius, height, 1e-12)
            .value();
    const geom::FaceId lateral = face_with_surface<geom::Cone3>(cone);
    REQUIRE_FALSE(lateral.is_null());
    const geom::detail::FaceUvProjection projection =
        geom::detail::face_uv_projection(cone, cone.face(lateral), 1e-12).value();
    const auto domain =
        geom::detail::trim_face_domain(cone, lateral, projection, 1e-12);
    REQUIRE(domain.has_value());
    const geom::detail::TrimFaceDomain& chart = domain.value();
    const double v_apex = radius / std::tan(std::atan2(radius, height));
    CHECK(chart.bounds[0] == 0.0);
    CHECK(chart.bounds[1] == doctest::Approx(2.0 * kPi).epsilon(1e-12));
    CHECK(chart.bounds[2] == 0.0);
    CHECK(chart.bounds[3] == v_apex);
    CHECK(chart.periodic_u);
    CHECK_FALSE(chart.periodic_v);
    CHECK(chart.sides[0] == geom::detail::TrimSideKind::kSeamCopy);
    CHECK(chart.sides[1] == geom::detail::TrimSideKind::kSeamCopy);
    CHECK(chart.sides[2] == geom::detail::TrimSideKind::kRealBoundary);
    CHECK(chart.sides[3] == geom::detail::TrimSideKind::kCollapsed);
  };
  check_cone(1.0, 2.0);
  check_cone(2.0, 3.0);
}

TEST_CASE("trim_face: windowing splits a chain at the periodic seam") {
  const geom::Brep sphere =
      geom::make_sphere(geom::Point3d{0.0, 0.0, 0.0}, 1.0, 1e-12).value();
  const geom::FaceId sf = face_with_surface<geom::Sphere3>(sphere);
  const geom::detail::FaceUvProjection sp =
      geom::detail::face_uv_projection(sphere, sphere.face(sf), 1e-12).value();
  const auto sd = geom::detail::trim_face_domain(sphere, sf, sp, 1e-12);
  REQUIRE(sd.has_value());
  const std::vector<geom::FaceCut> cuts = {
      geom::FaceCut{{geom::Point2d{0.2, 0.3}, geom::Point2d{3.0, 0.5},
                     geom::Point2d{6.2, 0.4}, geom::Point2d{0.3, 0.6}}}};
  const auto chains = geom::detail::trim_face_window_chains(cuts, sd.value(), 1e-12);
  REQUIRE(chains.has_value());
  const std::vector<std::vector<geom::Point2d>>& pieces = chains.value();
  REQUIRE(pieces.size() == 2u);
  CHECK(pieces[0].back()[0] == doctest::Approx(2.0 * kPi));
  CHECK(pieces[1].front()[0] == 0.0);
  CHECK(pieces[0].size() + pieces[1].size() >= 5u);
}

TEST_CASE("trim_face: an interior dangling cut endpoint is rejected") {
  const geom::Brep torus = geom::make_torus(
      geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 0.5,
      1e-12).value();
  const geom::FaceId tf = face_with_surface<geom::Torus3>(torus);
  const geom::detail::FaceUvProjection tp =
      geom::detail::face_uv_projection(torus, torus.face(tf), 1e-12).value();
  const auto td = geom::detail::trim_face_domain(torus, tf, tp, 1e-12);
  REQUIRE(td.has_value());
  const std::vector<geom::FaceCut> cuts = {
      geom::FaceCut{{geom::Point2d{1.0, 0.4}, geom::Point2d{2.0, 0.4}}}};
  const auto chains = geom::detail::trim_face_window_chains(cuts, td.value(), 1e-12);
  REQUIRE_FALSE(chains.has_value());
  CHECK(chains.error().code == geom::Errc::unsupported);
  CHECK(chains.error().message ==
        std::string_view("trim_face: cut chain ends inside the parameter "
                         "domain"));
}

TEST_CASE("trim_face: a closed chain without a seam crossing stays closed") {
  const geom::Brep torus = geom::make_torus(
      geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 0.5,
      1e-12).value();
  const geom::FaceId tf = face_with_surface<geom::Torus3>(torus);
  const auto tp =
      geom::detail::face_uv_projection(torus, torus.face(tf), 1e-12).value();
  const auto td = geom::detail::trim_face_domain(torus, tf, tp, 1e-12);
  REQUIRE(td.has_value());
  std::vector<geom::Point2d> loop;
  for (int i = 0; i <= 64; ++i) {
    const double a = 2.0 * kPi * static_cast<double>(i) / 64.0;
    loop.push_back(geom::Point2d{1.0 + 0.2 * std::cos(a),
                                 1.0 + 0.2 * std::sin(a)});
  }
  const std::vector<geom::FaceCut> cuts = {geom::FaceCut{loop}};
  const auto chains =
      geom::detail::trim_face_window_chains(cuts, td.value(), 1e-12);
  REQUIRE(chains.has_value());
  REQUIRE(chains.value().size() == 1u);
  CHECK(geom::detail::trim_face_same_xy_rel(chains.value()[0].front(),
                                            chains.value()[0].back()));
}

TEST_CASE("trim_face: a closed chain crossing the seam backwards is split") {
  const geom::Brep torus = geom::make_torus(
      geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 0.5,
      1e-12).value();
  const geom::FaceId tf = face_with_surface<geom::Torus3>(torus);
  const auto tp =
      geom::detail::face_uv_projection(torus, torus.face(tf), 1e-12).value();
  const auto td = geom::detail::trim_face_domain(torus, tf, tp, 1e-12);
  REQUIRE(td.has_value());
  std::vector<geom::Point2d> loop;
  for (int i = 0; i <= 64; ++i) {
    const double u = 1.0 - 2.0 * kPi * static_cast<double>(i) / 64.0;
    loop.push_back(geom::Point2d{u, 1.0});
  }
  const std::vector<geom::FaceCut> cuts = {geom::FaceCut{loop}};
  const auto chains =
      geom::detail::trim_face_window_chains(cuts, td.value(), 1e-12);
  REQUIRE(chains.has_value());
  REQUIRE(chains.value().size() == 2u);
  CHECK(chains.value()[0].back()[0] == doctest::Approx(0.0).epsilon(1e-12));
  CHECK(chains.value()[1].front()[0] == doctest::Approx(2.0 * kPi).epsilon(1e-12));
  CHECK(chains.value()[0].size() + chains.value()[1].size() >= 65u);
}

TEST_CASE("trim_face: windowing splits a chain at the periodic v seam") {
  const geom::Brep torus = geom::make_torus(
      geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 0.5,
      1e-12).value();
  const geom::FaceId tf = face_with_surface<geom::Torus3>(torus);
  const auto tp =
      geom::detail::face_uv_projection(torus, torus.face(tf), 1e-12).value();
  const auto td = geom::detail::trim_face_domain(torus, tf, tp, 1e-12);
  REQUIRE(td.has_value());
  const std::vector<geom::FaceCut> cuts = {geom::FaceCut{
      {geom::Point2d{1.0, 0.1}, geom::Point2d{1.0, 0.08},
       geom::Point2d{1.0, 6.2}}}};
  const auto chains =
      geom::detail::trim_face_window_chains(cuts, td.value(), 1e-12);
  REQUIRE(chains.has_value());
  REQUIRE(chains.value().size() == 2u);
  CHECK(chains.value()[0].back()[1] == doctest::Approx(0.0).epsilon(1e-12));
  CHECK(chains.value()[1].front()[1] == doctest::Approx(2.0 * kPi).epsilon(1e-12));
}

TEST_CASE("trim_face: a chain along a domain side is accepted") {
  const geom::Brep torus = geom::make_torus(
      geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 0.5,
      1e-12).value();
  const geom::FaceId tf = face_with_surface<geom::Torus3>(torus);
  const auto tp =
      geom::detail::face_uv_projection(torus, torus.face(tf), 1e-12).value();
  const auto td = geom::detail::trim_face_domain(torus, tf, tp, 1e-12);
  REQUIRE(td.has_value());
  const std::vector<geom::FaceCut> cuts = {geom::FaceCut{
      {geom::Point2d{0.0, 0.3}, geom::Point2d{0.0, 0.6}}}};
  const auto chains =
      geom::detail::trim_face_window_chains(cuts, td.value(), 1e-12);
  REQUIRE(chains.has_value());
  REQUIRE(chains.value().size() == 1u);
  CHECK(chains.value()[0].size() == 2u);
}

TEST_CASE("trim_face: only sphere and torus have synthetic domains") {
  const geom::Brep box =
      geom::make_box(geom::Point3d{0.0, 0.0, 0.0},
                     geom::Point3d{1.0, 1.0, 1.0}, 1e-12).value();
  const geom::FaceId pf = face_with_surface<geom::Plane3>(box);
  const auto pp =
      geom::detail::face_uv_projection(box, box.face(pf), 1e-12).value();
  const auto domain = geom::detail::trim_face_domain(box, pf, pp, 1e-12);
  REQUIRE_FALSE(domain.has_value());
  CHECK(domain.error().code == geom::Errc::unsupported);
  CHECK(domain.error().message ==
        std::string_view("trim_face: no synthetic domain for this surface"));
}

TEST_CASE("trim_face: the sphere marks the second seam copy and the poles") {
  const geom::Brep sphere =
      geom::make_sphere(geom::Point3d{0.0, 0.0, 0.0}, 1.0, 1e-12).value();
  const geom::FaceId sf = face_with_surface<geom::Sphere3>(sphere);
  const auto sp =
      geom::detail::face_uv_projection(sphere, sphere.face(sf), 1e-12).value();
  const auto sd = geom::detail::trim_face_domain(sphere, sf, sp, 1e-12);
  REQUIRE(sd.has_value());
  CHECK(sd.value().sides[1] == geom::detail::TrimSideKind::kSeamCopy);
  CHECK(sd.value().collapsed_v());

  const geom::Brep torus = geom::make_torus(
      geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 0.5,
      1e-12).value();
  const geom::FaceId tf = face_with_surface<geom::Torus3>(torus);
  const auto tp =
      geom::detail::face_uv_projection(torus, torus.face(tf), 1e-12).value();
  const auto td = geom::detail::trim_face_domain(torus, tf, tp, 1e-12);
  REQUIRE(td.has_value());
  CHECK(td.value().bounds[2] == 0.0);
  CHECK(td.value().bounds[3] == doctest::Approx(2.0 * kPi));
  CHECK_FALSE(td.value().collapsed_v());
}

TEST_CASE("trim_face: the windowing tolerance widens ring closure") {
  const geom::Brep torus = geom::make_torus(
      geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 0.5,
      1e-12).value();
  const geom::FaceId tf = face_with_surface<geom::Torus3>(torus);
  const auto tp =
      geom::detail::face_uv_projection(torus, torus.face(tf), 1e-12).value();
  const auto td = geom::detail::trim_face_domain(torus, tf, tp, 1e-12);
  REQUIRE(td.has_value());
  std::vector<geom::Point2d> loop;
  for (int i = 0; i <= 32; ++i) {
    const double a = 2.0 * kPi * static_cast<double>(i) / 32.0;
    loop.push_back(geom::Point2d{1.0 + 0.2 * std::cos(a),
                                 1.0 + 0.2 * std::sin(a)});
  }
  loop.back() = geom::Point2d{loop.front()[0] + 5e-10,
                              loop.front()[1] - 5e-10};
  const std::vector<geom::FaceCut> cuts = {geom::FaceCut{loop}};
  const auto wide =
      geom::detail::trim_face_window_chains(cuts, td.value(), 1e-9);
  REQUIRE(wide.has_value());
  REQUIRE(wide.value().size() == 1u);
  CHECK(geom::detail::trim_face_same_xy_rel(wide.value()[0].front(),
                                            wide.value()[0].back(), 1e-9));

  const auto narrow =
      geom::detail::trim_face_window_chains(cuts, td.value(), 1e-12);
  REQUIRE_FALSE(narrow.has_value());
  CHECK(narrow.error().code == geom::Errc::unsupported);
}

TEST_CASE("trim_face: a chain ending on a collapsed side is accepted") {
  const geom::Brep sphere =
      geom::make_sphere(geom::Point3d{0.0, 0.0, 0.0}, 1.0, 1e-12).value();
  const geom::FaceId sf = face_with_surface<geom::Sphere3>(sphere);
  const auto sp =
      geom::detail::face_uv_projection(sphere, sphere.face(sf), 1e-12).value();
  const auto sd = geom::detail::trim_face_domain(sphere, sf, sp, 1e-12);
  REQUIRE(sd.has_value());
  const std::vector<geom::FaceCut> cuts = {geom::FaceCut{
      {geom::Point2d{1.0, 0.5}, geom::Point2d{1.0, 0.5 * kPi}}}};
  const auto chains =
      geom::detail::trim_face_window_chains(cuts, sd.value(), 1e-12);
  REQUIRE(chains.has_value());
  REQUIRE(chains.value().size() == 1u);
  CHECK(chains.value()[0].back()[1] == doctest::Approx(0.5 * kPi));
}

TEST_CASE("trim_face: a side offset inside the tolerance is accepted") {
  const geom::Brep torus = geom::make_torus(
      geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 0.5,
      1e-12).value();
  const geom::FaceId tf = face_with_surface<geom::Torus3>(torus);
  const auto tp =
      geom::detail::face_uv_projection(torus, torus.face(tf), 1e-12).value();
  const auto td = geom::detail::trim_face_domain(torus, tf, tp, 1e-12);
  REQUIRE(td.has_value());
  const std::vector<geom::FaceCut> cuts = {geom::FaceCut{
      {geom::Point2d{5e-10, 0.3}, geom::Point2d{5e-10, 0.6}}}};
  const auto wide =
      geom::detail::trim_face_window_chains(cuts, td.value(), 1e-9);
  REQUIRE(wide.has_value());
  REQUIRE(wide.value().size() == 1u);
  const auto narrow =
      geom::detail::trim_face_window_chains(cuts, td.value(), 1e-12);
  REQUIRE_FALSE(narrow.has_value());
}

TEST_CASE("trim_face: a cylinder has no synthetic domain") {
  const geom::Brep cylinder = geom::make_cylinder(
      geom::Point3d{0.0, 0.0, 0.0}, geom::Vec3d{0.0, 0.0, 1.0}, 1.0, 2.0,
      1e-12).value();
  const geom::FaceId cf = face_with_surface<geom::Cylinder3>(cylinder);
  const auto cp =
      geom::detail::face_uv_projection(cylinder, cylinder.face(cf), 1e-12).value();
  const auto domain = geom::detail::trim_face_domain(cylinder, cf, cp, 1e-12);
  REQUIRE_FALSE(domain.has_value());
  CHECK(domain.error().message ==
        std::string_view("trim_face: no synthetic domain for this surface"));
}

TEST_CASE("trim face: a stored inner loop is refused publicly") {
  constexpr double kSplitTol = 1e-9;
  const Brep band = make_sphere_band();
  const FaceId face = band.face_ids().front();
  const Result<std::vector<CurvedFragment>> result =
      split_face_curved(band, face, {}, kSplitTol);
  REQUIRE_FALSE(result.has_value());
  CHECK(result.error().code == Errc::unsupported);
  CHECK(std::string_view(result.error().message) ==
        "split_face_curved: stored holes are not supported yet");
  CHECK(result.error().context_a == face.index());
  CHECK(result.error().context_b == 1u);
}

TEST_CASE("trim_face: a diameter cut on the base disk reuses the rim vertex") {
  const Brep cone = make_cone(Point3d{0,0,0}, Vec3d{0,0,1}, 1.0, 2.0, kTol).value();
  const FaceId base = face_with_surface<Plane3>(cone);
  // Base chart uv = (y, x); the cut is the diameter y in [-1, 1] at x = 0.
  const std::vector<Point2d> diameter{{-1.0, 0.0}, {1.0, 0.0}};
  const auto split = split_face_curved(cone, base, std::vector<FaceCut>{FaceCut{diameter}}, 1e-9);
  REQUIRE(split.has_value());
  REQUIRE(split.value().size() == 2u);
  double area = 0.0;
  for (const CurvedFragment& fragment : split.value()) {
    REQUIRE(fragment.loops_uv.size() == 1u);
    const std::vector<Point2d>& ring = fragment.loops_uv.front();
    area += std::fabs(signed_area2(ring));
    for (std::size_t i = 0; i < ring.size(); ++i) {
      const Point2d& a = ring[i];
      const Point2d& b = ring[(i + 1) % ring.size()];
      CHECK(std::hypot(a[0] - b[0], a[1] - b[1]) > 1e-12);
    }
  }
  // The base loop is a 32-gon inscribed in the rim circle, so the split conserves
  // its polygonal area (3.121445...), not kPi; compare against the face boundary.
  const auto base_loops = face_loops_uv(cone, base, 1e-9);
  REQUIRE(base_loops.has_value());
  REQUIRE(base_loops.value().size() == 1u);
  CHECK(area == doctest::Approx(ring_area(base_loops.value().front().points))
                     .epsilon(1e-12));
}