# M4d-4 — section boundaries as NURBS curves

- Status: proposed (awaiting approval)
- Date: 2026-11-30
- Related: ADR-0047 (NURBS surface pipeline), ADR-0046 (faceted sweep and
  loft), `include/geom/cgeom/curved_profile2.hpp`,
  `include/geom/brep/assemble_curved.hpp`, `tests/support/nurbs_patch_fixtures.hpp`

## Intent

M4d-3 made a `NurbsSurface` a usable bounding surface, but every section is
still limited to straight segments and circular arcs, so spline outlines must
be converted by the caller. M4d-4 lets a section's boundary be any
`NurbsCurve`, so a profile drawn as splines extrudes and lofts into exact
NURBS-bounded solids.

## Goals

- One closed section may mix straight segments, arcs and NURBS curves.
- `extrude_curved_profile(plane, profile, height, tolerance)` builds the prism
  over such a section.
- `loft_curved_sections(start_plane, start_profile, end_plane, end_profile,
  tolerance)` builds the linear loft between two such sections.
- Volumes and mass properties agree with independent estimates tightly, and
  sections that are entirely straight or circular behave exactly as in M4d-3.
- Every rejection is a specific message; a section that would wall itself is
  refused.

## Non-goals

- Sweeping along a curved path (`sweep_profile` stays faceted, M4d-2).
- Fitting or repairing a caller's curve.
- More than two loft sections, unequal structures, twist or guide curves.
- Booleans, splitting, trimming or filleting of NURBS-bounded solids, and
  `heal_brep` (M4d-5 and later).
- Periodic sections that wrap a full turn of one patch.

## Anti-goals

- A section that silently becomes faceted.
- A wall boundary that drifts from the caller's curve (chord substitution).
- `unsupported` where a precise message is possible.

## Constraints

- Header-only; MSVC `/W4 /WX` and GCC/Clang
  `-Wall -Wextra -Wconversion -Wshadow -Wpedantic -Werror`.
- A prism over a NURBS section is exactly a tensor-product NURBS surface; the
  wall patch is degree `p` in u, degree 1 in v.
- The cap loop uses the caller's curves as B-rep edges, so the assembler's
  pcurve builder must sample a `NurbsCurve` edge; today it samples only arcs and
  otherwise joins two endpoints (`include/geom/brep/assemble_curved.hpp:858-876`).
- `face_uv_projection` rejects a NURBS patch whose u domain exceeds pi
  (`include/geom/brep/face_uv.hpp:321`), so wall patches renormalise u to
  `[0,1]` (a reparameterisation, not a reshape).
- Simplicity is certified on a sampled polygon, not exactly.

## Approaches

A. **Extend `ProfileSegment`** with `is_nurbs` and a `NurbsCurve`. **Chosen.**
B. **A separate `NurbsProfile2d`** whose loop is one curve: duplicates
   validation, area and cap logic, and cannot express mixed outlines.
C. **Convert segments to rational quadratics at entry**: only exact for conics.

## Design

### Section type

```cpp
struct ProfileSegment {
  Point2d start;
  Point2d end;
  bool is_arc = false;
  Point2d center;
  double radius = 0.0;
  double arc_sweep = 0.0;
  bool is_nurbs = false;
  NurbsCurve curve;             // invalid/empty when !is_nurbs
};
```

`is_arc` and `is_nurbs` are mutually exclusive; both false is a straight
segment. A NURBS segment always covers the curve's full `domain()`, traversed
in increasing parameter; `start`/`end` must equal `curve.eval(t0)`/`eval(t1)`
within `1e-9 * extent`, where `extent` is the profile's bounding-box diagonal.
The curve's control points are used for x and y only; a non-zero z is ignored
(documented).

`NurbsCurve` gains a default constructor (empty, `is_valid()` false),
`knots()`, `control_points()`, `weights()` accessors and `NurbsCurve reversed()`
(reverse knots, controls and weights; geometry unchanged). The accessors are
needed by the wall builder, the area quadrature and `sample_curve`; they mirror
what M4d-3 added to `NurbsSurface`.

### Area

`curved_profile_area` accumulates `2 * area` as today
(`include/geom/cgeom/curved_profile2.hpp:132-150`), so the NURBS term is
`∫ (x·y' - y·x') dt` over the domain (not `0.5 *`). Composite Gauss-Legendre,
7 points per knot span, split until two successive estimates agree to `1e-13`
relative or 12 levels. An invalid NURBS segment contributes 0; callers validate
first.

### Wall patches

`nurbs_wall_patch(segment, plane, height)`:

- u: degree `p`, knots and control points from the curve, knots scaled
  affinely to `[0,1]`;
- v: degree 1, knots `{0,0,1,1}`, rows at `v = 0` (section plane) and `v = 1`
  (plane offset by `height` along the normal);
- weights `w_i` on both rows.

`du` follows the curve's traversal, `dv` the plane normal, so
`cross(du, dv)` is the wall's outward direction as in M4d-3. A clockwise section
is normalised by replacing the segment with `curve.reversed()` and swapping
`start`/`end`, never by flipping v.

### Loft

A linear loft of rational segments is a tensor-product surface only when the two
sections' corresponding segments have the same degree, knots and per-control
weights: with matched weights the rows interpolate exactly,
`S(u,v) = (1-v) C0(u) + v C1(u)`; with unequal weights the rational patch is a
projective blend, not a linear one. Rule: the two sections must match segment by
segment in kind, degree, knot vector and weights; distances may differ. A
mismatch is rejected with `loft_curved_sections: section structures must match`.

### Generators

```cpp
inline Result<Brep> extrude_curved_profile(const Plane3& plane,
                                           const CurvedProfile2d& profile,
                                           double height, double tolerance);
inline Result<Brep> loft_curved_sections(const Plane3& start_plane,
                                         const CurvedProfile2d& start_profile,
                                         const Plane3& end_plane,
                                         const CurvedProfile2d& end_profile,
                                         double tolerance);
```

Pipeline: validate → normalise windings → sample-certify the section (2D
polygon simple, at least three distinct points) → one wall patch per segment →
two planar caps carrying the caller's curves as edges → `assemble_curved_solid`
→ errors mapped.

### Assembler changes

- Step 4 (`:793-835`) gains a NURBS case: `add_curve(CurveGeometry{curve})` with
  `t0 = domain().first`, `t1 = domain().second` (an arc keeps its own case; a
  straight edge keeps the two-endpoint polyline).
- New `assemble_curved_same_curve(a, b, tolerance)` compares two `NurbsCurve`s
  by degree, knot vectors, control points and weights; it is used where
  `assemble_curved_same_circle` decides shared edges, and a mismatch keeps the
  existing `assemble_curved_solid: shared edge curve mismatch` error.
- Step 6 (`:858-876`) gains `sample_curve(curve, t0, t1, tolerance)`: per knot
  span, insert the span ends plus interior samples by chord-height refinement
  (at least `degree + 1` points per span, at most 4096 per coedge).

### Rejection contract

| Condition | Error | Message |
| --- | --- | --- |
| non-finite section coordinate | `non_finite` | `curved_profile: section coordinate is not finite` |
| loop not closed | `degenerate` | `curved_profile: section loop is not closed` |
| arc degenerate | `degenerate` | `curved_profile: section arc is degenerate` |
| NURBS curve invalid | `degenerate` | `curved_profile: section curve is not a valid NURBS curve` |
| NURBS endpoints disagree | `degenerate` | `curved_profile: section curve does not match its endpoints` |
| sampled section self-intersects | `degenerate` | `curved_profile: section is not a simple loop` |
| sampled section has too few points | `degenerate` | `curved_profile: section is not a simple loop` |
| height not finite/positive | `tolerance_violation` | `extrude_curved_profile: height must be finite and positive` |
| plane normal not finite | `non_finite` | `extrude_curved_profile: plane normal is not finite` |
| tolerance not finite/positive | `tolerance_violation` | `<operator>: tolerance must be finite and positive` |
| loft planes not parallel/co-directed | `unsupported` | `loft_curved_sections: section planes must be parallel and co-directed` |
| loft structures differ | `unsupported` | `loft_curved_sections: section structures must match` |
| assembly fails | `invalid_topology` | `<operator>: solid could not be assembled` |

## Tests

- `curved_profile_test.cpp`: NURBS segment validates; a closed NURBS stadium's
  area equals the arc stadium to `1e-9`; endpoint mismatch rejected; invalid
  curve rejected; a clockwise NURBS loop is normalised.
- `nurbs_profile_prism_test.cpp` (new): teardrop section (two quarter arcs + two
  cubic splines) prism volume `A*h` within `1e-9` of dense polygon sampling;
  spline-notched square with 8 wall faces assembles and measures at `1e-8`;
  determinism; `validate_topology` ok.
- `nurbs_profile_loft_test.cpp` (new): loft between two differently sized NURBS
  sections, volume agrees with `mass_properties` at `1e-9` and with a faceted
  estimate at `1e-6`; coincident, non-parallel and structurally different
  sections rejected with exact messages.
- Regression: M4d-3's capsule, hexagon and rounded-square fixtures unchanged.

## What is left to the builder

- Sampling density/refinement constants in `sample_curve` within the 4096 cap.
- Location of `nurbs_wall_patch` and the shared cap/winding helper.
- Whether the generators reuse `nurbs_fixtures` construction or a new internal
  builder (M4d-3's fixture builder stays untouched).
- Task splitting, ledger, ADR-0048, benchmark if measurable, architecture
  paragraphs.

## Calls made during the builder check

1. Loft weights must match per control point; otherwise reject.
2. Wall u is renormalised to `[0,1]` rather than rejected for a wide domain.
3. `NurbsCurve` gains a default constructor and accessors instead of the
   optional-holder alternative, so `ProfileSegment` stays an aggregate.
4. A single closed NURBS curve is a legal one-segment section; the sampled
   polygon still enforces three distinct points.
5. Simplicity is certified per section before assembly; a twisting loft is out
   of scope by construction (parallel, matched sections).
6. Clockwise sections are normalised by reversing the curve, not by flipping v.
7. Shared NURBS edges are proven equal by a new curve comparison; the arc-span
   provenance field is unchanged.
