#pragma once

// Shared fixtures for the M4d-3 NURBS surface tests. Everything here is test
// scaffolding: the library never depends on this header.

#include <geom/brep/assemble_curved.hpp>
#include <geom/brep/plane_frame.hpp>
#include <geom/brep/solid_editor.hpp>
#include <geom/brep/topology.hpp>
#include <geom/cgeom/curved_profile2.hpp>
#include <geom/cgeom/polygon2.hpp>
#include <geom/core/error.hpp>
#include <geom/curves/analytic_curve.hpp>
#include <geom/curves/nurbs_curve.hpp>
#include <geom/primitives/point.hpp>
#include <geom/primitives/vec.hpp>
#include <geom/surfaces/nurbs_surface.hpp>
#include <geom/surfaces/plane.hpp>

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
  return ProfileSegment{start, end, false, Point2d{0.0, 0.0}, 0.0, 0.0, false,
                        geom::NurbsCurve{}};
}

inline ProfileSegment arc_segment(Point2d start, Point2d end, Point2d center, double radius,
                                  double sweep) {
  return ProfileSegment{start, end, true, center, radius, sweep, false, geom::NurbsCurve{}};
}

// Rectangle of w x h with two half-circle caps of radius h/2, counter-clockwise.
// Area = w*h + pi*(h/2)^2.
//
// Each half circle is stored as two quarter arcs. A single half-turn span has
// antipodal endpoints, and the assembler cannot recover its traversal direction
// from those endpoints alone (it wraps the angle difference into (-pi, pi]), so
// the sampled half would depend on the wrap convention. Quarter turns are
// unambiguous and assemble exactly.
inline CurvedProfile2d capsule_profile(double w, double h) {
  const double r = 0.5 * h;
  const double quarter = 0.5 * std::acos(-1.0);
  CurvedProfile2d profile;
  profile.segments.push_back(line_segment(Point2d{0.0, 0.0}, Point2d{w, 0.0}));
  profile.segments.push_back(
      arc_segment(Point2d{w, 0.0}, Point2d{w + r, r}, Point2d{w, r}, r, quarter));
  profile.segments.push_back(
      arc_segment(Point2d{w + r, r}, Point2d{w, h}, Point2d{w, r}, r, quarter));
  profile.segments.push_back(line_segment(Point2d{w, h}, Point2d{0.0, h}));
  profile.segments.push_back(arc_segment(Point2d{0.0, h}, Point2d{-r, r}, Point2d{0.0, r}, r,
                                         quarter));
  profile.segments.push_back(
      arc_segment(Point2d{-r, r}, Point2d{0.0, 0.0}, Point2d{0.0, r}, r, quarter));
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
    segment.is_nurbs = source.is_nurbs;
    if (source.is_nurbs) {
      std::vector<Point3d> points = source.curve.control_points();
      for (Point3d& point : points) point[0] = -point[0];
      const geom::NurbsCurve mirrored_curve(source.curve.degree(), source.curve.knots(),
                                            std::move(points), source.curve.weights());
      segment.curve = mirrored_curve.reversed();
    }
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

// One extruded arc wall: a rational quadratic arc in xy centred at `center`,
// starting at `start_angle` and sweeping `sweep`, extruded from z0 to z1. The
// arc is split into quarter arcs exactly like `fixture_arc_patch`.
inline NurbsSurface arc_wall_patch(const Point2d& center, double radius, double start_angle,
                                   double sweep, double z0, double z1) {
  const double quarter = 0.5 * std::acos(-1.0);
  int segments = static_cast<int>(std::ceil(std::fabs(sweep) / quarter - 1e-9));
  if (segments < 1) segments = 1;
  const double delta = sweep / static_cast<double>(segments);
  const double middle_weight = std::cos(0.5 * delta);

  std::vector<Point3d> arc;
  std::vector<double> weight;
  std::vector<double> ku{0.0, 0.0, 0.0};
  for (int s = 1; s < segments; ++s) {
    const double t = static_cast<double>(s) / static_cast<double>(segments);
    ku.push_back(t);
    ku.push_back(t);
  }
  const auto place = [&](double angle, double reach, double z) {
    return Point3d{center[0] + reach * std::cos(angle), center[1] + reach * std::sin(angle), z};
  };
  for (int s = 0; s < segments; ++s) {
    const double a = start_angle + delta * static_cast<double>(s);
    const double b = a + delta;
    if (s == 0) {
      arc.push_back(place(a, radius, z0));
      weight.push_back(1.0);
    }
    arc.push_back(place(0.5 * (a + b), radius / middle_weight, z0));
    weight.push_back(middle_weight);
    arc.push_back(place(b, radius, z0));
    weight.push_back(1.0);
  }
  ku.push_back(1.0);
  ku.push_back(1.0);
  ku.push_back(1.0);

  std::vector<Point3d> control;
  std::vector<double> weights;
  for (std::size_t i = 0; i < arc.size(); ++i) {
    control.push_back(arc[i]);
    control.push_back(Point3d{arc[i][0], arc[i][1], z1});
    weights.push_back(weight[i]);
    weights.push_back(weight[i]);
  }
  return NurbsSurface(2, 1, ku, {0.0, 0.0, 1.0, 1.0}, control, weights);
}

// A circle whose parameter zero is the arc's start point. The assembler samples
// a shared arc edge as `circle.eval(t)` for `t` in `[0, sweep]`, so the circle
// frame has to be anchored at the end the wall patch is built from; anchoring it
// at a world axis would sample the complementary half of the circle.
inline geom::CircleCurve3 arc_circle(const Point2d& center, double radius, double start_angle,
                                     double sweep, double z) {
  const double sign = sweep >= 0.0 ? 1.0 : -1.0;
  return geom::CircleCurve3{
      Point3d{center[0], center[1], z},
      Vec3d{std::cos(start_angle), std::sin(start_angle), 0.0},
      Vec3d{-sign * std::sin(start_angle), sign * std::cos(start_angle), 0.0}, radius};
}

// A capsule section (two straight sides, two half-circle caps) extruded along z.
// Each section segment becomes one wall patch, and both caps are planar faces
// whose loops carry the arc provenance, so the planar area is exact.
inline std::vector<geom::CurvedAssembledFace> curved_section_prism_faces(
    const CurvedProfile2d& profile, double height) {

  std::vector<geom::CurvedAssembledFace> faces;

  // Caps: both planes point along +z. The bottom cap is flagged reversed, which
  // is how a closed shell expresses "this face's outward side is -z" without
  // reversing the loop and its arcs.
  const geom::Plane3 bottom_plane{Vec3d{0.0, 0.0, 1.0}, 0.0};
  const geom::Plane3 top_plane{Vec3d{0.0, 0.0, 1.0}, height};
  for (int cap = 0; cap < 2; ++cap) {
    const geom::Plane3& plane = cap == 0 ? bottom_plane : top_plane;
    const double z = cap == 0 ? 0.0 : height;
    const geom::PlaneFrame frame = geom::make_plane_frame(plane).value();
    geom::CurvedAssembledFace face;
    face.surface = plane;
    face.reversed = cap == 0;
    std::vector<Point3d> points;
    std::vector<Point2d> uv;
    std::vector<std::optional<geom::CurvedArcSpan>> arcs;
    // The bottom cap walks the section backwards: a closed shell needs adjacent
    // faces to traverse their shared edge in opposite directions, and the
    // outward side of the bottom cap is -z.
    const std::size_t count = profile.segments.size();
    for (std::size_t j = 0; j < count; ++j) {
      // `p` is the loop point (a segment start), `q` the segment that leaves it.
      // In the backward walk the point is the segment's start and the leaving
      // segment is the previous one, walked from its end back to its start.
      const std::size_t p = cap == 0 ? (count - j) % count : j;
      const std::size_t q = cap == 0 ? (count - 1 - j) % count : j;
      const ProfileSegment& segment = profile.segments[q];
      const double first_angle =
          std::atan2(segment.start[1] - segment.center[1], segment.start[0] - segment.center[0]);
      points.push_back(Point3d{profile.segments[p].start[0], profile.segments[p].start[1], z});
      uv.push_back(geom::plane_frame_to_2d(frame, points.back()));
      if (segment.is_arc) {
        const geom::CircleCurve3 circle =
            arc_circle(segment.center, segment.radius, first_angle, segment.arc_sweep, z);
        arcs.push_back(
            geom::CurvedArcSpan{circle, 0.0, std::fabs(segment.arc_sweep)});
      } else {
        arcs.push_back(std::nullopt);
      }
    }
    face.loops.push_back(std::move(points));
    face.loops_uv.push_back(std::move(uv));
    face.arc_spans.push_back(std::move(arcs));
    faces.push_back(std::move(face));
  }

  // Walls: one patch per section segment; du x dv points out of the solid.
  for (const ProfileSegment& segment : profile.segments) {
    if (!segment.is_arc) {
      faces.push_back(bilinear_face(Point3d{segment.start[0], segment.start[1], 0.0},
                                    Point3d{segment.end[0], segment.end[1], 0.0},
                                    Point3d{segment.end[0], segment.end[1], height},
                                    Point3d{segment.start[0], segment.start[1], height}));
      continue;
    }
    const double start_angle =
        std::atan2(segment.start[1] - segment.center[1], segment.start[0] - segment.center[0]);
    geom::CurvedAssembledFace face;
    face.surface = arc_wall_patch(segment.center, segment.radius, start_angle, segment.arc_sweep,
                                  0.0, height);
    std::vector<Point3d> points{Point3d{segment.start[0], segment.start[1], 0.0},
                                Point3d{segment.end[0], segment.end[1], 0.0},
                                Point3d{segment.end[0], segment.end[1], height},
                                Point3d{segment.start[0], segment.start[1], height}};
    face.loops.push_back(points);
    face.loops_uv.push_back({Point2d{0.0, 0.0}, Point2d{1.0, 0.0}, Point2d{1.0, 1.0},
                             Point2d{0.0, 1.0}});
    // The two horizontal boundary segments are the same circles as the cap arcs,
    // so the shared edges describe the same curve on both faces.
    const double first_angle =
        std::atan2(segment.start[1] - segment.center[1], segment.start[0] - segment.center[0]);
    const double sweep = std::fabs(segment.arc_sweep);
    const geom::CircleCurve3 bottom_circle =
        arc_circle(segment.center, segment.radius, first_angle, segment.arc_sweep, 0.0);
    const geom::CircleCurve3 top_circle =
        arc_circle(segment.center, segment.radius, first_angle, segment.arc_sweep, height);
    face.arc_spans.push_back({geom::CurvedArcSpan{bottom_circle, 0.0, sweep}, std::nullopt,
                              geom::CurvedArcSpan{top_circle, 0.0, sweep}, std::nullopt});
    face.reversed = false;
    faces.push_back(std::move(face));
  }
  return faces;
}

// The assembled capsule prism, or the assembler error.
inline geom::Result<geom::Brep> capsule_prism(double w, double h, double height,
                                              double tolerance = 1e-9) {
  return geom::assemble_curved_solid(curved_section_prism_faces(capsule_profile(w, h), height),
                                     tolerance);
}

// The same construction for any mixed line/arc section: a rounded square prism
// mixes four straight walls with four convex quarter-circle corners.
inline geom::Result<geom::Brep> rounded_square_prism(double side, double radius, double height,
                                                     double tolerance = 1e-9) {
  return geom::assemble_curved_solid(
      curved_section_prism_faces(rounded_square_profile(side, radius), height), tolerance);
}

// A concave polygon prism (a reflex corner exercises the wall orientation rule on
// a concave loop): the L-shaped hexagon with a 2 x 2 notch.
inline Polygon2d concave_hexagon_profile(double side) {
  const double notch = 0.5 * side;
  Polygon2d polygon;
  polygon.vertices = {Point2d{0.0, 0.0},
                      Point2d{side, 0.0},
                      Point2d{side, notch},
                      Point2d{notch, notch},
                      Point2d{notch, side},
                      Point2d{0.0, side}};
  polygon.ring_starts = {0u, static_cast<std::uint32_t>(polygon.vertices.size())};
  return polygon;
}

inline geom::Result<geom::Brep> concave_hexagon_prism(double side, double height,
                                                      double tolerance = 1e-9) {
  return geom::assemble_curved_solid(
      curved_section_prism_faces(curved_profile_from_polygon2(concave_hexagon_profile(side)),
                                 height),
      tolerance);
}

// A regular hexagonal prism: planar polygon caps and one bilinear NURBS patch per
// side. Because every cap boundary is a straight segment, the boundary is a
// chord-exact polygon and the volume is `area * height` up to rounding, which is
// what the measuring tests need from a NURBS-bounded solid without arcs.
inline std::vector<geom::CurvedAssembledFace> hexagon_prism_faces(double side, double height) {
  constexpr int kSides = 6;
  constexpr double kTwoPi = 6.283185307179586476925286766559;
  std::vector<Point2d> ring;
  ring.reserve(kSides);
  for (int i = 0; i < kSides; ++i) {
    const double angle = kTwoPi * static_cast<double>(i) / kSides;
    ring.push_back(Point2d{side * std::cos(angle), side * std::sin(angle)});
  }

  std::vector<geom::CurvedAssembledFace> faces;

  // Caps. The bottom loop runs backwards so that adjacent faces traverse every
  // shared edge in opposite directions.
  for (int cap = 0; cap < 2; ++cap) {
    const double z = cap == 0 ? 0.0 : height;
    // The stored plane normal is the outward one: the bottom cap points down and
    // keeps a counter-clockwise loop in that frame, which is also what the planar
    // mass and volume integrators expect.
    const geom::Plane3 plane = cap == 0 ? geom::Plane3{Vec3d{0.0, 0.0, -1.0}, 0.0}
                                        : geom::Plane3{Vec3d{0.0, 0.0, 1.0}, height};
    const geom::PlaneFrame frame = geom::make_plane_frame(plane).value();
    geom::CurvedAssembledFace face;
    face.surface = plane;
    face.reversed = false;
    std::vector<Point3d> points;
    std::vector<Point2d> uv;
    std::vector<std::optional<geom::CurvedArcSpan>> spans;
    for (int j = 0; j < kSides; ++j) {
      const Point2d& corner = cap == 0 ? ring[(kSides - j) % kSides] : ring[j];
      points.push_back(Point3d{corner[0], corner[1], z});
      uv.push_back(geom::plane_frame_to_2d(frame, points.back()));
      spans.push_back(std::nullopt);
    }
    face.loops.push_back(std::move(points));
    face.loops_uv.push_back(std::move(uv));
    face.arc_spans.push_back(std::move(spans));
    faces.push_back(std::move(face));
  }

  // Walls: du runs along the ring, dv up the prism, so du x dv points outward.
  for (int i = 0; i < kSides; ++i) {
    const Point2d& start = ring[i];
    const Point2d& end = ring[(i + 1) % kSides];
    faces.push_back(bilinear_face(Point3d{start[0], start[1], 0.0},
                                  Point3d{end[0], end[1], 0.0},
                                  Point3d{end[0], end[1], height},
                                  Point3d{start[0], start[1], height}));
  }
  return faces;
}

inline geom::Result<geom::Brep> hexagon_prism(double side, double height,
                                              double tolerance = 1e-9) {
  return geom::assemble_curved_solid(hexagon_prism_faces(side, height), tolerance);
}

// Quadratic NURBS curve from `start` to `end`, pulled towards `bulge`. All
// weights are one, so eval(0.5) is the quadratic midpoint (start + 2*bulge +
// end) / 4 and the curve leaves the straight chord: an edge built from it is a
// genuine spline rather than a polyline.
inline geom::NurbsCurve bowed_edge_curve(Point3d start, Point3d bulge, Point3d end) {
  return geom::NurbsCurve(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0}, {start, bulge, end},
                          {1.0, 1.0, 1.0});
}

// Two faces over the same three-corner loop, closed like a flat pillow: the
// shared edge A -> B is one genuine quadratic NURBS curve, the other two
// segments are chords. Both surfaces are the z = 0 plane, which contains every
// loop point and the bowed edge, so both faces are geometrically exact.
//
// The first face walks A -> B -> C and carries the curve on segment 0; the
// second walks A -> C -> B and carries the same curve on segment 2 (B -> A), so
// the two faces traverse all three shared edges in opposite directions.
//
// The curve's midpoint is (1, -0.5, 0) and the chord's midpoint is (1, 0, 0), so
// a chord-shaped edge could never report the curve value the test pins.
//
// With `reverse_order` the A -> C -> B face comes first, so the edge is first
// defined by a face that walks B -> A while its payload still stores the A -> B
// curve: the assembler then has to orient the edge's copy against v0.
inline std::vector<geom::CurvedAssembledFace> nurbs_edge_pillow_faces(
    bool reverse_order = false) {
  const geom::Plane3 plane{Vec3d{0.0, 0.0, 1.0}, 0.0};
  const geom::PlaneFrame frame = geom::make_plane_frame(plane).value();
  const Point3d a{0.0, 0.0, 0.0};
  const Point3d b{2.0, 0.0, 0.0};
  const Point3d c{1.0, 1.0, 0.0};
  const geom::NurbsCurve curve = bowed_edge_curve(a, Point3d{1.0, -1.0, 0.0}, b);

  std::vector<geom::CurvedAssembledFace> faces;
  faces.reserve(2);
  for (int slot = 0; slot < 2; ++slot) {
    const int side = reverse_order ? 1 - slot : slot;
    // points[0] starts segment 0, matching the assembler's segment layout.
    const std::vector<Point3d> points =
        side == 0 ? std::vector<Point3d>{a, b, c} : std::vector<Point3d>{a, c, b};
    std::vector<Point2d> uv;
    uv.reserve(points.size());
    for (const Point3d& point : points) uv.push_back(geom::plane_frame_to_2d(frame, point));

    std::vector<std::optional<geom::NurbsCurve>> curves(points.size());
    // Segment 0 is A -> B on the first face, segment 2 is B -> A on the second.
    curves[side == 0 ? 0u : 2u] = curve;

    geom::CurvedAssembledFace face;
    face.surface = plane;
    face.loops.push_back(points);
    face.loops_uv.push_back(std::move(uv));
    face.arc_spans.push_back(std::vector<std::optional<geom::CurvedArcSpan>>(points.size()));
    face.curve_spans.push_back(std::move(curves));
    // The two loops run oppositely, so the second face's outward normal is -z.
    face.reversed = side == 1;
    faces.push_back(std::move(face));
  }
  return faces;
}

// The assembled pillow, or the assembler error.
inline geom::Result<geom::Brep> nurbs_edge_pillow(bool reverse_order = false,
                                                  double tolerance = 1e-9) {
  return geom::assemble_curved_solid(nurbs_edge_pillow_faces(reverse_order), tolerance);
}

// ---------------------------------------------------------------------------
// M4d-4 section fixtures: curved sections for the profile prism and loft.
// ---------------------------------------------------------------------------

constexpr double kSectionHalfPi = 1.5707963267948966192313216916398;

// One cubic Bezier section segment in the section plane (z = 0 in profile
// space), stored as a genuine NURBS curve with unit weights. The control points
// are start -> first_control -> second_control -> end.
inline ProfileSegment spline_segment(Point2d start, Point2d first_control, Point2d second_control,
                                     Point2d end) {
  ProfileSegment segment;
  segment.start = start;
  segment.end = end;
  segment.is_nurbs = true;
  segment.curve = geom::NurbsCurve(
      3, {0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0},
      {Point3d{start[0], start[1], 0.0}, Point3d{first_control[0], first_control[1], 0.0},
       Point3d{second_control[0], second_control[1], 0.0}, Point3d{end[0], end[1], 0.0}},
      {1.0, 1.0, 1.0, 1.0});
  return segment;
}

// A teardrop section, counter-clockwise: a half circle bottom made of two
// quarter arcs and a pointed top made of two cubic splines. Area = pi/2 plus the
// area the two splines enclose above the chord y = 0.
inline CurvedProfile2d spline_teardrop_profile() {
  CurvedProfile2d profile;
  profile.segments = {
      arc_segment(Point2d{-1.0, 0.0}, Point2d{0.0, -1.0}, Point2d{0.0, 0.0}, 1.0,
                  kSectionHalfPi),
      arc_segment(Point2d{0.0, -1.0}, Point2d{1.0, 0.0}, Point2d{0.0, 0.0}, 1.0,
                  kSectionHalfPi),
      spline_segment(Point2d{1.0, 0.0}, Point2d{1.2, 0.7}, Point2d{0.6, 1.6},
                     Point2d{0.0, 1.6}),
      spline_segment(Point2d{0.0, 1.6}, Point2d{-0.6, 1.6}, Point2d{-1.2, 0.7},
                     Point2d{-1.0, 0.0})};
  return profile;
}

// A 4 x 4 square whose right side carries a two-spline notch, counter-clockwise.
// Eight segments, so its prism has eight wall faces.
inline CurvedProfile2d spline_notch_profile() {
  CurvedProfile2d profile;
  profile.segments = {
      line_segment(Point2d{0.0, 0.0}, Point2d{4.0, 0.0}),
      line_segment(Point2d{4.0, 0.0}, Point2d{4.0, 1.0}),
      spline_segment(Point2d{4.0, 1.0}, Point2d{3.5, 1.3}, Point2d{3.0, 1.6},
                     Point2d{3.0, 2.0}),
      spline_segment(Point2d{3.0, 2.0}, Point2d{3.0, 2.4}, Point2d{3.5, 2.7},
                     Point2d{4.0, 3.0}),
      line_segment(Point2d{4.0, 3.0}, Point2d{4.0, 4.0}),
      line_segment(Point2d{4.0, 4.0}, Point2d{2.0, 4.0}),
      line_segment(Point2d{2.0, 4.0}, Point2d{0.0, 4.0}),
      line_segment(Point2d{0.0, 4.0}, Point2d{0.0, 0.0})};
  return profile;
}

// A closed loop whose middle two chords cross: a bowtie, so the sampled section
// polygon is not simple. validate_curved_profile still accepts it (the loop is
// closed and continuous); the generator's sample certificate must reject it.
inline CurvedProfile2d self_intersecting_profile() {
  CurvedProfile2d profile;
  profile.segments = {
      line_segment(Point2d{0.0, 0.0}, Point2d{1.0, 1.0}),
      line_segment(Point2d{1.0, 1.0}, Point2d{1.0, 0.0}),
      line_segment(Point2d{1.0, 0.0}, Point2d{0.0, 1.0}),
      line_segment(Point2d{0.0, 1.0}, Point2d{0.0, 0.0})};
  return profile;
}

// The same section scaled by `factor` about the profile frame origin: points and
// radii multiply, sweeps and knot vectors do not change.
inline CurvedProfile2d scaled_profile(const CurvedProfile2d& profile, double factor) {
  const auto scale2 = [factor](Point2d p) {
    return Point2d{p[0] * factor, p[1] * factor};
  };
  CurvedProfile2d scaled;
  scaled.reversed_ok = profile.reversed_ok;
  scaled.segments.reserve(profile.segments.size());
  for (const ProfileSegment& segment : profile.segments) {
    ProfileSegment out = segment;
    out.start = scale2(segment.start);
    out.end = scale2(segment.end);
    out.center = scale2(segment.center);
    out.radius = segment.radius * factor;
    if (segment.is_nurbs) {
      std::vector<Point3d> points = segment.curve.control_points();
      for (Point3d& point : points) {
        point[0] *= factor;
        point[1] *= factor;
      }
      out.curve = geom::NurbsCurve(segment.curve.degree(), segment.curve.knots(),
                                   std::move(points), segment.curve.weights());
    }
    scaled.segments.push_back(out);
  }
  return scaled;
}

// Scales every NURBS segment's knot vector by `factor`, which moves the caller's
// parameter domain from [0,1] to [0,factor] without moving the geometry. The
// generators must renormalise that domain onto [0,1] to keep the wall patch and
// the `face_uv_projection` u limit happy.
inline CurvedProfile2d scaled_knots(const CurvedProfile2d& profile, double factor) {
  CurvedProfile2d out = profile;
  for (ProfileSegment& segment : out.segments) {
    if (!segment.is_nurbs) continue;
    std::vector<double> knots = segment.curve.knots();
    for (double& knot : knots) knot *= factor;
    segment.curve = geom::NurbsCurve(segment.curve.degree(), std::move(knots),
                                     segment.curve.control_points(), segment.curve.weights());
  }
  return out;
}
}  // namespace nurbs_fixtures
