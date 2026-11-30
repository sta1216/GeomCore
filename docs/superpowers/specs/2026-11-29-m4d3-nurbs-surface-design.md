# M4d-3: NURBS surface pipeline for sections with straight and arc edges (design)

Status: draft for approval (revision 4)
Date: 2026-11-29
Related: ADR-0046 (faceted sweep/loft), architecture §8.7 / §16.4,
`docs/superpowers/plans/2026-11-29-m4d2-faceted-sweep-loft.md`.

## Intent

Pipes and loft transitions must become surfaces instead of facets, for the
sections the user actually has: closed loops whose edges are **straight segments
and circular arcs** (rounded corners, slots, capsule outlines), not just
circles and not just polygons. Later these solids must boolean.

The kernel already stores `NurbsSurface` in `SurfaceGeometry`
(`include/geom/brep/topology.hpp:113`) and SSI already evaluates it
(`include/geom/brep/detail/ssi_surface.hpp:132-177`), but every consumer rejects
it. This milestone makes a NURBS-surfaced solid a first-class object for
everything except booleans.

## The section type this milestone adds

`Polygon2d` is straight-only. This milestone adds a section type for mixed
loops, and it is the input the fixtures use:

```cpp
// include/geom/cgeom/curved_profile2.hpp
struct ProfileSegment {
  // straight: from `start` to `end`; arc: circle `center`/`radius` from the
  // azimuth of `start` to the azimuth of `end`, signed sweep `arc_sweep`
  // (|arc_sweep| <= 2*pi - 1e-12).
  Point2d start;
  Point2d end;
  bool is_arc = false;
  Point2d center;
  double radius = 0.0;
  double arc_sweep = 0.0;
};
struct CurvedProfile2d {
  std::vector<ProfileSegment> segments;   // closed: last end == first start
  bool reversed_ok = false;               // winding normalized internally
};
// Exact area by Green's theorem (straight edges: trapezoid sum; arc edges:
// the closed-form circular segment), CCW positive.
inline double curved_profile_area(const CurvedProfile2d& profile);
```

`Polygon2d` keeps working: `curved_profile_from_polygon2` converts one by
turning every edge into a straight segment.

## What a swept/lofted solid looks like here

One NURBS wall patch per profile segment, spanning the section parameter u and
the path parameter v:

- straight segment: degree 1 in u, degree p in v (a ruled patch whose boundary
  at v = const is exactly the straight edge);
- arc segment: degree 2 rational in u (the exact circle chart), degree p in v,
  same control-point row lifted along the path.

The two ends are planar caps whose loops mix straight segments and arcs; the
assembler already models exactly that (`arc_spans` /
`include/geom/brep/assemble_curved.hpp:41-50`), and the volume integrator
already integrates arc boundaries exactly
(`include/geom/brep/detail/curved_volume.hpp:151-199`).

Consequences:

- any mix of lines and arcs works, including concave outlines and rounded
  corners;
- the path direction is a real surface (the thing the faceted version fakes);
- section corners stay as sharp as the caller's section;
- every boundary segment is a straight chord or a `CircleCurve3` arc — the only
  two kinds every consumer already supports.

## Roadmap

| Milestone | Delivers |
| --- | --- |
| **M4d-3** (this spec) | NURBS *surface* pipeline + the section type: projection, assembly, tessellation, volume, mass properties; straight and arc boundaries only |
| M4d-4 | Smoothing of section corners (spline through the loop), closed single-patch charts, and the `sweep_surface` / `loft_surface` generators |
| M4d-5 | NURBS operands in `boolean_solid_curved` |

The split is forced by evidence: a full builder check of the first draft found
that curved boundary spans, closed single-edge curves and non-2π parameter
domains each break a different consumer (edge sampler at
`include/geom/brep/tessellate.hpp:226-235`, closed-span deletion at
`include/geom/brep/assemble_curved.hpp:611-626`, 32 period-aware unwrap sites).
M4d-3 keeps the boundary kinds every consumer already supports and makes only
the *surface* new.

## Goal

Given a `Brep` whose faces carry `NurbsSurface` and whose boundaries are
straight chords or `CircleCurve3` arcs:

1. `face_uv_projection` / `face_loops_uv` return loops in the patch parameter
   domain.
2. `assemble_curved_solid` accepts such faces and builds a valid solid.
3. `tessellate` returns a watertight mesh within the deflection.
4. `curved_solid_volume` and `mass_properties` return volume, centroid and area
   accurate to the requested tolerance.
5. `validate_topology` accepts the result; `heal_brep` keeps refusing NURBS with
   its existing message (pinned, unchanged).

## Non-goals

- NURBS booleans (M4d-5); NURBS generation/fitting (`sweep_surface` /
  `loft_surface`) and smoothing section corners (M4d-4).
- Boundary segments that are NURBS curves and closed single-edge curves
  (M4d-4). A NURBS-bounded cap is out of scope here.
- Periodic NURBS charts: a face whose u domain wraps 0..2π is M4d-4. M4d-3
  patches are open in u.
- Poles and other singular parameter lines: rejected up front, not handled.
- `boolean_solid` (planar driver), `heal_brep`, export, knot editing.

## Hard constraints (validated, not assumed)

- **C1 — u domain.** `u_max - u_min` must be at most `pi`, so the existing
  half-turn unwrap (`include/geom/brep/face_uv.hpp:77-83`) can never fire on a
  M4d-3 patch. A wider domain is `Errc::unsupported`,
  `"face_loops_uv: NURBS patch u domain must be at most pi"`. (One patch per
  segment has `u in [0, 1]`; a straight or an arc chart both fit.)
- **C2 — v domain.** Arbitrary, finite, non-degenerate. v is never periodic.
- **C3 — validity.** `surface.is_valid()` must hold (`Errc::degenerate`,
  `"face_loops_uv: NURBS surface is not valid"`), mirroring
  `ssi_surface.hpp:132-146`.
- **C4 — loops inside the domain.** Every projected uv point must lie in the
  closed parameter rectangle; a point outside is `Errc::unsupported`,
  `"face_loops_uv: loop leaves the NURBS parameter domain"`.
- **C5 — no singular points** on the sampled boundary or at the domain centre
  (`"face_loops_uv: NURBS patch has a singular point"`).

`FaceUvProjection` gains one field, `bool is_nurbs = false`, and
`periodic_u()`/`periodic_v()` return **false** when it is set
(`include/geom/brep/face_uv.hpp:93-102`). That is correct for open patches and
keeps the 32 period-aware consumers from applying 2π healing to a domain they do
not understand.

## D1 — Point inversion

New header `include/geom/surfaces/nurbs_projection.hpp`:

```cpp
// Solves S(u,v) = point by damped Gauss-Newton. The residual tolerance is
// relative to the patch size, so a 1e3-sized patch does not need 1e-12.
inline Result<Point2d> nurbs_project_point(const NurbsSurface& surface,
                                           const Point3d& point,
                                           const Point2d& guess,
                                           double scale,
                                           double tolerance,
                                           int max_iterations = 32);
```

- Jacobian `J = [S_u, S_v]` (3x2). Solve the least-squares step directly with a
  hand-written 3x2 modified Gram-Schmidt (`d` from `J d = -r`), **not** normal
  equations: `cond(J^T J) = cond(J)^2` and a rational arc chart is badly
  conditioned near the arc ends.
- Damped: halve the step until `|r|` decreases; clamp `(u,v)` to the domain every
  iteration.
- Converged when `|r| <= scale * tolerance`. On failure the helper returns
  `Errc::unsupported` with the neutral message `"NURBS projection did not converge"`;
  each caller wraps it into its own contract (`face_loops_uv:`, `tessellate:`,
  `assemble_curved_solid:`).
- The caller supplies the guess: `face_uv_read_loop` threads the previous
  sample's uv through a new overload
  `face_uv_project(projection, point, Point2d guess, bool has_guess)`; the old
  4-argument overload stays and seeds from the domain centre. The pcurve
  sampling in `assemble_curved_add_pcurve`
  (`include/geom/brep/assemble_curved.hpp:411-428`) passes the recorded uv of
  the sample it is projecting.

`face_uv_eval` gains the NURBS branch (`surface->eval(u,v)`), replacing the
silent `Point3d{}` fallthrough (`include/geom/brep/face_uv.hpp:261-271`).

## D2 — Assembly

`assemble_curved_projection` currently rejects NURBS
(`include/geom/brep/assemble_curved.hpp:430-448`). It gets a branch that runs
C1-C5 and projects with `nurbs_project_point`.

`assemble_curved_same_surface` (`:103-151`) gains a NURBS comparison. The net is
private, so this milestone adds read-only accessors to `NurbsSurface`:
`degree_u()`, `degree_v()`, `knots_u()`, `knots_v()`, `control(i,j)`,
`weight(i,j)` (`include/geom/surfaces/nurbs_surface.hpp`), compared within
tolerance.

Boundary segments stay straight or arc; `arc_spans` is unchanged, so the step-4
slot match keeps its `arc == arc` rule (`:655`). Arc spans on a cap must satisfy
the existing same-circle/same-sweep checks — the fixtures build them from the
section's own arcs, so they do.

## D3 — Volume and mass properties

The quadrature is already surface-agnostic where it counts: the integrand is
`dot(position - reference, cross(du, dv)) / 3` and `surface_eval` evaluates any
`SurfaceGeometry` through `eval/du/dv` (`include/geom/brep/detail/ssi_surface.hpp:132-146`).
The planar cap branch is arc-aware (`include/geom/brep/detail/curved_volume.hpp:151-199`),
so a cap with straight edges and circular arcs keeps the exact area.

- Remove the gate at `include/geom/brep/detail/curved_volume.hpp:296-300`.
- Replace the parameter-space subdivision level with a sagitta-driven one: split
  each uv triangle edge until the midpoint deviation `|S(mid) - (p0+p1)/2|` is
  below the tolerance, floor 1, existing cap 8
  (`curved_volume_subdivision_level`, `:52-65`).
- `mass_properties` does **not** dispatch to `curved_solid_volume`
  (`include/geom/brep/mass_properties.hpp:811-931`). It gets an explicit NURBS
  branch: the templated `mass_integrate_trimmed_parametric<NurbsSurface>`.
  Unlike the first draft, the boundary is **not** a polyline in general (arc
  segments are `CircleCurve3`), so the `tessellate_face_has_polyline_edge` gate
  (`:441`) has to accept the arc boundary too — the same relaxation the
  analytic curved faces already rely on. Volume, centroid and area come from
  that path.

## D4 — Tessellation

The gate to remove is `tessellate_supported_surface`
(`include/geom/brep/tessellate.hpp:2460-2464`, checked at `:2737-2740`), not the
`sample_curved_face` fallthrough at `:2439`. A NURBS branch goes into
`sample_curved_face` **before** the polyline-edge gate (`:2451`):

- Boundary vertices come from `tessellate_edge_positions` for every coedge
  (lines and circles are supported there, `:134-310`), so the face shares the
  exact index sequence with its neighbours and watertightness is a construction
  invariant.
- The interior is the uv polygon triangulated by `triangulate_trimmed_domain`
  (`:2291-2299`), each triangle split until the sag at the triangle centroid is
  below the deflection — the predicate analytic faces already use
  (`:2338-2356`). `kMaxNurbsTessellationSplits = 64` per edge; exceeding it is
  `Errc::tolerance_violation`, `"tessellate: NURBS patch needs a finer tolerance"`.
- The new test carries a local `check_watertight` helper (every undirected mesh
  edge used exactly twice), copied from
  `tests/unit/tessellate_trimmed_test.cpp:42`.

## Error contract (exact messages)

| Condition | `Errc` | Message |
| --- | --- | --- |
| u domain wider than π | `unsupported` | `face_loops_uv: NURBS patch u domain must be at most pi` |
| invalid surface | `degenerate` | `face_loops_uv: NURBS surface is not valid` |
| loop leaves the domain | `unsupported` | `face_loops_uv: loop leaves the NURBS parameter domain` |
| singular parameter line | `unsupported` | `face_loops_uv: NURBS patch has a singular point` |
| projection does not converge | `unsupported` | `face_loops_uv: point is off the NURBS surface` (wrapped helper text) |
| tessellation split cap | `tolerance_violation` | `tessellate: NURBS patch needs a finer tolerance` |
| section loop is open / degenerate | `degenerate` | `curved_profile: section loop is not closed` |
| section arc count or sweep invalid | `degenerate` | `curved_profile: section arc is degenerate` |
| `heal_brep` on NURBS (unchanged) | `unsupported` | `heal_brep: surface type is not supported yet` |

## Tests — `tests/unit/nurbs_pipeline_test.cpp` (+ `curved_profile_test.cpp`)

Section-type tests:

0. `curved_profile_area`: a capsule (2 lines + 2 half-circles) equals
   `w*h + pi*r^2`; a rounded square (4 lines + 4 quarter arcs) equals
   `a^2 - (4 - pi) r^2`; a straight-only pentagon equals the shoelace area;
   a reversed loop gives the same absolute area and a malformed loop is
   rejected with the exact message.

Pipeline tests:

1. **Projection round trip**: bilinear patch, a bicubic patch, and a rational
   quadratic arc patch; `eval(u,v)` -> `nurbs_project_point` -> uv within
   `1e-9`, sampled on the domain border, near the arc ends and at the centre.
2. **Off-surface point**: one unit off a flat patch -> neutral helper failure;
   `face_loops_uv` wraps it into `"face_loops_uv: point is off the NURBS surface"`.
3. **Domain rules**: u width `1.5*pi` -> C1 (exact message); invalid surface ->
   C3; loop crossing the v border -> C4.
4. **Bilinear cube**: six degree-1x1 patches, straight edges, volume `1` within
   `1e-12`, 12 triangles at the default deflection, watertight,
   `validate_topology` ok.
5. **Capsule prism** (arc edges, straight path): a capsule section swept along
   a straight path, `h = 3`; four wall patches (two degree-1, two rational
   degree-2 in u) plus two capsule caps whose loops mix lines and arcs; volume
   `A * h` within `1e-10` (the cap area is exact by the arc branch); watertight;
   `mass_properties` centroid at the section centroid `+ h/2` within `1e-9`.
6. **Rounded-square sweep along a spline** (the real pipe case): a section with
   4 lines + 4 quarter arcs swept along a degree-3 spline; eight wall patches,
   degree 1 in u for the lines and rational degree 2 for the arcs, degree 3 in
   v; volume cross-checked against the M4d-2 faceted sweep fed a 16x tessellated
   section (relative `1e-6`), watertight mesh, deterministic across two runs.
7. **Loft between two different rounded sections** on parallel planes (linear in
   v): volume cross-checked against the M4d-2 faceted loft on the tessellated
   sections; both caps are the caller's section exactly (arc radii and centres
   unchanged, no smoothing).
8. **Straight-only polygon** (regression of the general case): a concave
   6-gon prism; volume from `curved_profile_area` within `1e-12`.
9. **Existing pins**: `tests/unit/brep_face_uv_test.cpp:317-336` (NURBS face
   rejected) is rebuilt as a proper closed loop and now asserts loops are
   returned; `tests/unit/brep_curved_volume_test.cpp:796-802` is replaced by a
   closed solid fixture (the old one is an open sheet);
   `tests/unit/brep_coverage_test.cpp:1270-1291` (mass properties) and
   `:1348-1359` (tessellate) are updated to the new behaviour;
   `tests/unit/brep_boolean_curved_test.cpp:567-582` and the heal pins stay as
   they are.

## What is left to the builder

- The `scale` passed to `nurbs_project_point` (patch diagonal) and the sample
  count used by C5.
- Whether the old 4-argument `face_uv_project` overload stays public (the
  builder check counted 22 internal call sites plus one test helper).
- The exact wall-patch construction in the fixtures (tests, not library code in
  this milestone): the rational quadratic arc chart (weights `{1, cos(sweep/2), 1}`
  scaled to the segment parameter), the v knot vector (interpolating stations or
  degree-1 rule), and the cap loop assembly with `arc_spans`.
- Whether `curved_profile_area` needs to reject self-intersecting sections or
  leave that to the existing simplicity certificate.
- The sag-driven level formula in `curved_solid_volume` and the numeric
  tolerance the fixtures can hold (start at `1e-9` relative for prisms,
  `1e-6` for the spline cross-checks).
- Whether `mass_properties` pins area/inertia or only volume and centroid.
- Task splitting, ADR-0047, benchmark and doc updates (architecture §8.7/§16.4,
  `PROJECT_STATUS.md`).
