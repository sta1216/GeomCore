#pragma once

// Shared fixtures for the M4d-3 NURBS surface tests. Everything here is test
// scaffolding: the library never depends on this header.

#include <geom/brep/assemble_curved.hpp>
#include <geom/brep/solid_editor.hpp>
#include <geom/brep/topology.hpp>
#include <geom/cgeom/curved_profile2.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/core/error.hpp>
#include <geom/curves/analytic_curve.hpp>
#include <geom/primitives/point.hpp>
#include <geom/primitives/vec.hpp>
#include <geom/surfaces/nurbs_surface.hpp>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>

namespace nurbs_fixtures {

using geom::CurvedProfile2d;
using geom::NurbsSurface;
using geom::Point2d;
using geom::Point3d;
using geom::Polygon2d;
using geom::ProfileSegment;
using geom::Vec3d;

// Axis-aligned square [0, side] x [0, side], counter-clockwise, one ring.
inline Polygon2d square_profile2d(double side) {
  Polygon2d polygon;
  polygon.vertices = {Point2d{0.0, 0.0}, Point2d{side, 0.0}, Point2d{side, side},
                      Point2d{0.0, side}};
  polygon.ring_starts = {0u, 4u};
  return polygon;
}

inline ProfileSegment line_segment(Point2d start, Point2d end) {
  return ProfileSegment{start, end, false, Point2d{0.0, 0.0}, 0.0, 0.0};
}

inline ProfileSegment arc_segment(Point2d start, Point2d end, Point2d center, double radius,
                                  double sweep) {
  return ProfileSegment{start, end, true, center, radius, sweep};
}

// Rectangle of w x h with two half-circle caps of radius h/2, counter-clockwise.
// Area = w*h + pi*(h/2)^2.
inline CurvedProfile2d capsule_profile(double w, double h) {
  const double r = 0.5 * h;
  CurvedProfile2d profile;
  profile.segments.push_back(line_segment(Point2d{0.0, 0.0}, Point2d{w, 0.0}));
  profile.segments.push_back(arc_segment(Point2d{w, 0.0}, Point2d{w, h}, Point2d{w, r}, r,
                                         std::acos(-1.0)));
  profile.segments.push_back(line_segment(Point2d{w, h}, Point2d{0.0, h}));
  profile.segments.push_back(arc_segment(Point2d{0.0, h}, Point2d{0.0, 0.0}, Point2d{0.0, r}, r,
                                         std::acos(-1.0)));
  return profile;
}

// Square of side a with four quarter-circle corners of radius r, counter-clockwise.
// Area = a^2 - (4 - pi)*r^2.
inline CurvedProfile2d rounded_square_profile(double a, double r) {
  const double pi = std::acos(-1.0);
  CurvedProfile2d profile;
  profile.segments.push_back(line_segment(Point2d{r, 0.0}, Point2d{a - r, 0.0}));
  profile.segments.push_back(arc_segment(Point2d{a - r, 0.0}, Point2d{a, r}, Point2d{a - r, r}, r,
                                        0.5 * pi));
  profile.segments.push_back(line_segment(Point2d{a, r}, Point2d{a, a - r}));
  profile.segments.push_back(arc_segment(Point2d{a, a - r}, Point2d{a - r, a}, Point2d{a - r, a - r},
                                         r, 0.5 * pi));
  profile.segments.push_back(line_segment(Point2d{a - r, a}, Point2d{r, a}));
  profile.segments.push_back(arc_segment(Point2d{r, a}, Point2d{0.0, a - r}, Point2d{r, a - r}, r,
                                        0.5 * pi));
  profile.segments.push_back(line_segment(Point2d{0.0, a - r}, Point2d{0.0, r}));
  profile.segments.push_back(arc_segment(Point2d{0.0, r}, Point2d{r, 0.0}, Point2d{r, r}, r,
                                        0.5 * pi));
  return profile;
}

// Mirror across the y axis and walk the loop backwards: same shape, opposite
// orientation. Mirroring reverses each arc's traversal, and reversing the loop
// order reverses it again, so the signed sweep is unchanged.
inline CurvedProfile2d mirrored_profile(const CurvedProfile2d& profile) {
  CurvedProfile2d mirrored;
  const std::size_t n = profile.segments.size();
  mirrored.segments.reserve(n);
  for (std::size_t i = 0; i < n; ++i) {
    const ProfileSegment& source = profile.segments[n - 1 - i];
    ProfileSegment segment;
    segment.start = Point2d{-source.end[0], source.end[1]};
    segment.end = Point2d{-source.start[0], source.start[1]};
    segment.is_arc = source.is_arc;
    segment.center = Point2d{-source.center[0], source.center[1]};
    segment.radius = source.radius;
    segment.arc_sweep = source.arc_sweep;
    mirrored.segments.push_back(segment);
  }
  return mirrored;
}

// NURBS patches and single-face solids for the M4d-3 pipeline tests. The
// bilinear patches are really planes typed as NURBS; they exist so the
// projection, domain and assembly code paths run through the NURBS branch
// without depending on curved geometry.

// Bilinear patch over the unit square in the z = 0 plane: eval(u, v) = (u, v, 0).
inline NurbsSurface fixture_bilinear_patch() {
  return NurbsSurface(
      1, 1, {0.0, 0.0, 1.0, 1.0}, {0.0, 0.0, 1.0, 1.0},
      {Point3d{0.0, 0.0, 0.0}, Point3d{0.0, 1.0, 0.0}, Point3d{1.0, 0.0, 0.0},
       Point3d{1.0, 1.0, 0.0}},
      {1.0, 1.0, 1.0, 1.0});
}

// Bilinear patch over [0, width] x [0, 1]: used to violate the u-domain limit.
inline NurbsSurface fixture_wide_patch(double width) {
  return NurbsSurface(1, 1, {0.0, 0.0, width, width}, {0.0, 0.0, 1.0, 1.0},
                      {Point3d{0.0, 0.0, 0.0}, Point3d{0.0, 1.0, 0.0}, Point3d{width, 0.0, 0.0},
                       Point3d{width, 1.0, 0.0}},
                      {1.0, 1.0, 1.0, 1.0});
}

// Quarter-arc rational quadratic Bezier in the xy plane, chained until it spans
// `sweep` radians, extruded linearly along z. u runs over the arc, v over the
// linear extrusion.
inline NurbsSurface fixture_arc_patch(double radius, double sweep) {
  const double pi = std::acos(-1.0);
  const double quarter = 0.5 * pi;
  int segments = static_cast<int>(std::ceil(std::fabs(sweep) / quarter - 1e-9));
  if (segments < 1) segments = 1;
  const double delta = sweep / static_cast<double>(segments);
  const double middle_weight = std::cos(0.5 * delta);

  std::vector<Point3d> arc;   // one row per control point, z = 0
  std::vector<double> weight; // one weight per row
  std::vector<double> ku;
  ku.push_back(0.0);
  ku.push_back(0.0);
  ku.push_back(0.0);
  // Interior knots carry multiplicity two (degree two, C1 joins between the
  // quadratic arcs); the two end knots are clamped with multiplicity three.
  for (int s = 1; s < segments; ++s) {
    const double t = static_cast<double>(s) / static_cast<double>(segments);
    ku.push_back(t);
    ku.push_back(t);
  }
  for (int s = 0; s < segments; ++s) {
    const double a = delta * static_cast<double>(s);
    const double b = a + delta;
    if (s == 0) {
      arc.push_back(Point3d{radius * std::cos(a), radius * std::sin(a), 0.0});
      weight.push_back(1.0);
    }
    const double m = 0.5 * (a + b);
    const double reach = radius / middle_weight;
    // The middle control point lies at the intersection of the end tangents.
    arc.push_back(Point3d{reach * std::cos(m), reach * std::sin(m), 0.0});
    weight.push_back(middle_weight);
    arc.push_back(Point3d{radius * std::cos(b), radius * std::sin(b), 0.0});
    weight.push_back(1.0);
  }
  ku.push_back(1.0);
  ku.push_back(1.0);
  ku.push_back(1.0);

  const std::size_t rows = arc.size();
  std::vector<Point3d> control;
  std::vector<double> weights;
  control.reserve(2u * rows);
  weights.reserve(2u * rows);
  for (std::size_t i = 0; i < rows; ++i) {
    control.push_back(arc[i]);
    control.push_back(Point3d{arc[i][0], arc[i][1], 1.0});
    weights.push_back(weight[i]);
    weights.push_back(weight[i]);
  }
  return NurbsSurface(2, 1, ku, {0.0, 0.0, 1.0, 1.0}, control, weights);
}

// Bilinear patch whose du and dv are parallel at the domain centre, so the
// domain centre is a singular point.
inline NurbsSurface fixture_centre_singular_patch() {
  return NurbsSurface(
      1, 1, {0.0, 0.0, 1.0, 1.0}, {0.0, 0.0, 1.0, 1.0},
      {Point3d{0.0, 0.0, 0.0}, Point3d{0.0, 1.0, 0.0}, Point3d{1.0, 0.0, 0.0},
       Point3d{0.0, 0.0, 0.0}},
      {1.0, 1.0, 1.0, 1.0});
}

// A NURBS surface that fails is_valid() (u degree zero).
inline NurbsSurface fixture_invalid_patch() {
  return NurbsSurface(0, 1, {0.0, 1.0}, {0.0, 0.0, 1.0, 1.0},
                      {Point3d{0.0, 0.0, 0.0}, Point3d{0.0, 1.0, 0.0}}, {1.0, 1.0});
}

// The parameter rectangle [0, 1]^2, counter-clockwise, as a single loop.
inline std::vector<std::vector<Point2d>> loops_uv_rectangle() {
  return {{Point2d{0.0, 0.0}, Point2d{1.0, 0.0}, Point2d{1.0, 1.0}, Point2d{0.0, 1.0}}};
}

// Builds a one-face solid on `patch`. Every loop is a closed polyline: each
// corner is the patch value at its parameter pair, each edge is the straight
// segment between consecutive corners, and each coedge carries the parameter
// segment as its pcurve. The 3D geometry is therefore exact for patches whose
// parameter lines are straight, and the pcurve keeps the parameter values
// exact for every patch.
inline geom::Brep make_single_face_solid(const NurbsSurface& patch,
                                         const std::vector<std::vector<Point2d>>& loops) {
  geom::SolidEditor editor;
  const std::uint32_t surface = editor.add_surface(patch);
  std::vector<geom::CoedgeSpec> coedges;
  for (const std::vector<Point2d>& loop : loops) {
    const std::size_t n = loop.size();
    std::vector<geom::VertexId> vertices;
    vertices.reserve(n);
    for (const Point2d& uv : loop) {
      vertices.push_back(editor.add_vertex(patch.eval(uv[0], uv[1]), 0.0).value());
    }
    for (std::size_t i = 0; i < n; ++i) {
      const Point2d& from = loop[i];
      const Point2d& to = loop[(i + 1) % n];
      const Point3d start = patch.eval(from[0], from[1]);
      const Point3d end = patch.eval(to[0], to[1]);
      const Vec3d direction{end[0] - start[0], end[1] - start[1], end[2] - start[2]};
      const std::uint32_t curve = editor.add_curve(geom::LineCurve3{start, direction});
      const geom::EdgeId edge = editor
                                    .add_edge(vertices[i], vertices[(i + 1) % n], curve, 0.0, 1.0,
                                              0.0)
                                    .value();
      const std::uint32_t pcurve = editor.add_pcurve(geom::Pcurve2d{from, to});
      coedges.push_back(geom::CoedgeSpec{edge, false, pcurve, 0.0});
    }
  }
  const geom::FaceId face = editor.add_face(surface, false, 0.0).value();
  editor.add_loop(face, coedges, true).value();
  return editor.brep();
}

// Bilinear patch through four corners given in uv order (0,0), (1,0), (1,1),
// (0,1). The surface is degree 1x1 over the unit parameter square.
inline NurbsSurface bilinear_patch(const Point3d& p00, const Point3d& p10, const Point3d& p11,
                                   const Point3d& p01) {
  return NurbsSurface(1, 1, {0.0, 0.0, 1.0, 1.0}, {0.0, 0.0, 1.0, 1.0}, {p00, p01, p10, p11},
                      {1.0, 1.0, 1.0, 1.0});
}

// One assembled face on a bilinear patch, wound in the order given.
inline geom::CurvedAssembledFace bilinear_face(const Point3d& p00, const Point3d& p10,
                                               const Point3d& p11, const Point3d& p01) {
  geom::CurvedAssembledFace face;
  face.surface = bilinear_patch(p00, p10, p11, p01);
  face.loops = {{p00, p10, p11, p01}};
  face.loops_uv = loops_uv_rectangle();
  face.arc_spans = {{std::nullopt, std::nullopt, std::nullopt, std::nullopt}};
  face.reversed = false;
  return face;
}

// The six outward-wound bilinear faces of the unit cube. Each patch's du x dv
// points out of the solid, so the assembled shell is consistently oriented.
inline std::vector<geom::CurvedAssembledFace> fixture_bilinear_box_faces() {
  const Point3d o{0.0, 0.0, 0.0};
  const Point3d x{1.0, 0.0, 0.0};
  const Point3d y{0.0, 1.0, 0.0};
  const Point3d z{0.0, 0.0, 1.0};
  const Point3d xy{1.0, 1.0, 0.0};
  const Point3d xz{1.0, 0.0, 1.0};
  const Point3d yz{0.0, 1.0, 1.0};
  const Point3d xyz{1.0, 1.0, 1.0};
  std::vector<geom::CurvedAssembledFace> faces;
  faces.push_back(bilinear_face(o, y, xy, x));     // z = 0, outward -z
  faces.push_back(bilinear_face(z, xz, xyz, yz));  // z = 1, outward +z
  faces.push_back(bilinear_face(o, x, xz, z));     // y = 0, outward -y
  faces.push_back(bilinear_face(xy, y, yz, xyz));  // y = 1, outward +y
  faces.push_back(bilinear_face(y, o, z, yz));     // x = 0, outward -x
  faces.push_back(bilinear_face(x, xy, xyz, xz));  // x = 1, outward +x
  return faces;
}

// The assembled unit cube, or the assembler error.
inline geom::Result<geom::Brep> fixture_bilinear_box(double tolerance = 1e-9) {
  return geom::assemble_curved_solid(fixture_bilinear_box_faces(), tolerance);
}
}  // namespace nurbs_fixtures
