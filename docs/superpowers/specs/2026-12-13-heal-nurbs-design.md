# M4e design: `heal_brep` accepts NURBS carriers

2026-12-13, revision 2 (after the builder check of revision 1). Status: implemented
(commits 21c976d, 93d511d, 36fa97e, 036dd66, 0d0fc9d, 673fee6).

Revision 2 fixes four blocking findings: the nearest-point kernel's stopping rule was
dimensionally wrong; the coincidence test could weld different carriers; sub-domain curve
reversal did not specify the homogeneous/multiplicity cases; and the heal-side gaps
(the on-surface guard, the sub-range residual, the pcurve u-domain limit, a constructible
torn fixture) were missing.

## Intent and why

`heal_brep` is the repair entry point for a solid that was built, split or merged and needs its gaps
welded, its pcurves rebuilt or its topology validated. It refuses any solid whose faces are carried by
a NURBS chart or whose edges are carried by a NURBS curve: `include/geom/brep/heal.hpp:1523-1531` and
`:1562-1568` return `Errc::unsupported`. A solid produced by `assemble_curved_solid` -- the assembler
that M4d-3 through M4d-7c made the standard path for NURBS-bounded geometry -- therefore cannot be
healed at all, even when it is watertight.

Every other stage already treats the NURBS chart and the NURBS curve as first-class carriers
(`boolean_solid_curved`, `tessellate`, `mass_properties`, `trim_face`, `trimmed_domain`,
`face_uv_project`). Heal is the last stage that still enumerates concrete carrier kinds.

## Goals

- G1 `heal_brep` accepts solids whose faces use `NurbsSurface` and whose edges use `NurbsCurve`.
- G2 Every helper that dispatches on carrier kind gains a NURBS branch with the analytic semantics.
- G3 Coincidence between two NURBS carriers is decided so that "coincident" implies the two carriers
  agree along the surface that matters -- the weld path -- within the check tolerance.
- G4 The analytic behaviour stays bit-identical.
- G5 Tests: the pins that assert the refusals flip to positives, and new tests cover kernels, healing
  and the torn-shell path.

## Non-goals

- N1 No refitting of NURBS carriers into analytic ones and no approximation of a carrier.
- N2 No new healing policy and no `allow_nurbs` switch.
- N3 `nurbs_project_point` keeps its strict contract. The healer gets separate kernels.
- N4 `HealOptions`, `HealReport`, `HealIssue` keep their public shape.

## Anti-goals

- A carrier-kind rejection coming back under another name.
- A coincidence test whose failure mode is welding different carriers: when the kernel cannot certify
  agreement, the answer is "not coincident".
- Cost paid by the analytic path: no NURBS kernel runs unless a NURBS carrier is involved.

## Constraints

- C++20, header-only, no new dependencies, MSVC 2022 Release; repo files keep CRLF; tests are doctest.
- Errors: `Error{Errc::..., "heal_brep: ...", entity, 0}` through `Result<T>`; the entity index differs
  per site (face index at the surface gate, surface index inside it, 0 at the curve gate).
- Heal is single-threaded and not a hot path; allocations per helper call are acceptable.
- Carriers expose `eval`, `du`/`dv` (surface) or `derivative` (curve), `domain_u`/`domain_v` or
  `domain`, degrees, knots, control points and weights; there is no shared nearest-point kernel.
- `HealOptions::tolerance = 1e-9`, `max_gap = 1e-6`, `max_tolerance = 1e-6`, all absolute lengths.
- The pcurve projection rejects a NURBS chart whose `u` domain exceeds pi
  (`include/geom/surfaces/face_uv.hpp:315-323`), and the strict projection rejects a point that is off
  the chart (`:261-277`). Both limits are part of what heal must respect, not bypass.

## Approaches considered

- **A. Structural coincidence only.** Cheapest, and wrong: two carriers that describe the same points
  with different nets stay unreachable.
- **B. Structural fast path plus geometric confirmation along the weld path (chosen).**
- **C. Fit NURBS carriers to analytic surfaces and heal the fit.** Excluded by N1.

## Design

### D1. The two gates

The `heal_brep` pre-pass (`:1511-1579`) accepts `NurbsSurface` in the face loop and `NurbsCurve` in the
edge loop. Validity uses the carriers' own `is_valid()`; a failing NURBS carrier reports
`"heal_brep: surface is invalid"` / `"heal_brep: curve is invalid"`, matching the analytic branches.

### D2. Surface scale

`heal_surface_scale` gains a NURBS branch: `max(1.0, max |control point|)` over the control net. The
floor of 1.0 matters: a patch around the origin would otherwise have scale 0, and every relative
tolerance derived from it would be 0.

### D3. Nearest-point kernels (new: `include/geom/surfaces/nurbs_distance.hpp`,
`include/geom/curves/nurbs_distance.hpp`)

    struct NurbsNearestPoint { Point2d uv; double distance; };
    Result<NurbsNearestPoint> nurbs_surface_nearest_point(
        const NurbsSurface& surface, const Point3d& point);
    struct NurbsNearestParameter { double t; double distance; };
    Result<NurbsNearestParameter> nurbs_curve_nearest_point(
        const NurbsCurve& curve, const Point3d& point);

The kernel derives its own scale (`max(1.0, max |control point|)`) and stops on the **distance**, never
on a parameter step alone: accept the iterate when `|S(p) - point|` changes by less than
`1e-14 * scale` between iterations, or when the parameter step is below `1e-12 * span` and the
residual is still improving. That is the same rule `nurbs_project_point` uses
(`include/geom/surfaces/nurbs_projection.hpp:62` targets `scale * tolerance`); a parameter-step rule
alone mis-scales with the surface size (a `1e-12` parameter error on a radius-`1e6` surface is a
distance error of order 1).

Seeding and refinement, reused from the projection kernel rather than reinvented:

1. Evaluate a 5x5 grid over `domain_u` x `domain_v`; keep the best.
2. Damped Gauss-Newton on `|S(p) - point|^2`, clamping `p` to the domain every step; the boundary is
   handled by the projection kernel's freeze rule (`nurbs_projection.hpp:98-99`): a parameter sitting on
   a domain boundary does not step outward.
3. If the best residual stalls above the target, retry from an 8x8 grid and from the knot midpoints
   (`nurbs_projection.hpp:126-144`).

A point far from the patch therefore returns a large finite distance; the kernel errors only on an
invalid surface or a non-finite point. The curve kernel is the same with one parameter and one seed per
knot span, capped at 65 seeds.

### D4. Surface, curve and on-surface residuals

- `heal_surface_residual` gains a NURBS branch returning `nurbs_surface_nearest_point(...).distance`;
  a kernel error maps to `std::numeric_limits<double>::infinity()`.
- `heal_curve_residual` gains a NURBS branch, and it gains **range parameters**:
  `heal_curve_residual(const CurveGeometry&, const Point3d&, double t0, double t1)` with a
  two-argument overload defaulting to the carrier's full domain. A split NURBS edge is a strict
  sub-range, and the whole-carrier distance would accept a point that lies on the carrier but outside
  the edge. The call sites at `heal.hpp:1877-1880` pass `edge.t0`/`edge.t1`.
- `heal_edge_lies_on_surface` (`:1077-1099`) gains a NURBS eval branch: the three samples are taken
  with `NurbsCurve::eval` and checked with the NURBS-aware surface residual. Today the function
  `return true` for a kind it does not know, which would silently skip the guard for every NURBS edge.

### D5. Coincidence, in two layers

    inline bool heal_surfaces_coincide(const SurfaceGeometry& a, const SurfaceGeometry& b, double tolerance);

Layer 1, exact structure: same degrees, **bitwise equal knot vectors** (knots are parameters, not
lengths; comparing them to a length tolerance is a unit error, and a re-split copy of a carrier keeps
its knots bitwise equal), same control counts, every control point and weight within `tolerance`. True
on match.

Layer 2, geometric confirmation -- only when a weld path exists:

    inline bool heal_surfaces_coincide_along(const SurfaceGeometry& a, const SurfaceGeometry& b,
                                             const std::vector<Point3d>& path, double tolerance);

Every point of `path` must be within `tolerance` of both carriers (nearest-point distance, not signed
height). The planner (`heal.hpp:1708-1732`) calls layer 1 first and layer 2 on the pair's rim path
before it treats two carriers as one. A grid sample alone is not a certificate: a surface differing by
`eps * sin(4 pi u) * sin(4 pi v)` vanishes at `u, v in {0, 1/4, 1/2, 3/4, 1}` and differs elsewhere, so
a grid-only test can weld two different carriers; the gap path is the only set of points for which
agreement is actually claimed.

Two different carrier kinds are never coincident, matching the existing rule. Analytic pairs keep
their exact predicates (planes stay always compatible).

### D6. Coedge path sampling

`heal_coedge_path` gains a NURBS branch before the `circle == nullptr` gate: samples from `edge.t0` to
`edge.t1` (reversed coedge: `t1` to `t0`) at one sample per knot span of the range times four, clamped
to `[3, 257]`, endpoints from the vertices as today. NURBS carriers are never periodic
(`face_uv.hpp:100-102`), so the 2*pi wrap (`:1129-1135`) and the run-join (`:1338-1340`) are bypassed,
not applied with a zero span.

### D7. Curve reversal over a sub-domain

    include/geom/curves/nurbs_curve_segment.hpp
    Result<NurbsCurve> nurbs_curve_segment(const NurbsCurve& curve, double t0, double t1);
    Result<NurbsCurve> nurbs_curve_segment_reversed(const NurbsCurve& curve, double t0, double t1);

- Boehm insertion runs on the **4D homogeneous** control points `(w*x, w*y, w*z, w)`; inserting on the
  3D points alone corrupts a rational curve.
- `[t0, t1]` equal to the full domain short-circuits to `curve` / `curve.reversed()`. That is the
  common case: the assembler stores edge ranges equal to the domain
  (`include/geom/brep/detail/assemble_curved.hpp:1090-1093`).
- `t0` or `t1` at a domain end needs no insertion on that end; a knot already at the target with
  multiplicity `s` needs `max(0, p - s)` insertions.
- `t0 < t1` is required; anything else is `Errc::invalid_argument`.
- The caller keeps `edge.t0`/`edge.t1` unchanged; the new carrier evaluates over the same range
  (`heal.hpp:1189` builds the sum `t0 + t1` the analytic branches use).

### D8. Singular samples

`heal_is_singular_sample` gains a NURBS branch: project with the kernel and report singular when
`|du x dv| <= 1e-12 * |du| * |dv|`; a projection failure reports false. Analytic branches untouched.

### D9. Pcurve runs

`run.curved` (`:1286-1289`) becomes true for a circle and for a NURBS carrier **unless the curve is a
degree-1 NURBS with exactly two control points** (a straight segment). A straight NURBS edge keeps a
two-point pcurve; a test asserts that shape for a straight edge
(`tests/unit/brep_heal_curved_test.cpp:245-248`), and a 3-point pcurve would break it without adding
geometry.

### D10. The pcurve `u`-domain limit

`face_uv_projection` rejects a NURBS chart whose `u` domain exceeds pi
(`face_uv.hpp:315-323`). `heal_brep`'s pre-pass therefore pre-checks every NURBS face and returns
`Errc::unsupported`, `"heal_brep: NURBS patch u domain must be at most pi"`, face index in `context_a`,
so the limitation is explicit and does not surface as a projection error mid-heal. Lifting it means
extending the pcurve projection, which is a separate milestone (N4 scope).

### D11. Planar classification

`adjacent_face_is_planar` (`:372-382`) classifies a NURBS face as non-planar, which routes its
tie-break through the curved path. That is the correct default (a NURBS patch is not certified planar);
it is documented at the function.

## Interaction with the rest of the tree

- `heal_split_closed_rims` needs no change: `split_edge` is carrier-generic.
- `validate_topology` and `mass_properties` already handle NURBS (`mass_properties.hpp:962-967`).
- New includes in `heal.hpp`: `<geom/curves/nurbs_distance.hpp>`,
  `<geom/curves/nurbs_curve_segment.hpp>`, `<geom/surfaces/nurbs_distance.hpp>`.

## Tests

Pins (six cases, four files):

- `tests/unit/nurbs_assemble_test.cpp:93` -> a closed NURBS box heals to a no-op report
  (`changed == false`, no issues, topology valid).
- `tests/unit/brep_heal_test.cpp:1052` -> the closed cube with a NURBS bottom heals to a no-op.
- `tests/unit/brep_heal_test.cpp:1326` (same fixture) -> becomes the invalid-surface rail: a broken
  NURBS carrier is rejected with `"heal_brep: surface is invalid"` and the surface index.
- `tests/unit/brep_heal_test.cpp:1339` -> becomes a torn **planar** solid carrying NURBS edges, so the
  curve carriers are exercised through weld, pcurve rebuild and reversal.
- `tests/unit/brep_heal_curved_test.cpp:255` -> a NURBS face heals successfully; the `context_a`
  assertion and the two message constants that assert refusals are deleted.
- `tests/unit/brep_heal_curved_test.cpp:306` -> a NURBS edge on planar faces heals successfully.

New `tests/unit/nurbs_heal_test.cpp`:

- no-op heal of `nurbs_fixtures::fixture_bilinear_box()`;
- heal of `nurbs_fixtures::rounded_square_prism(...)` whose mass is unchanged and topology valid;
- a hand-built torn shell: `SolidEditor` creates two faces of one NURBS box with a gap at one corner;
  heal welds it, reports `sewn_edges > 0`, leaves no open edge and the closed shell's volume matches the
  untorn box. This fixture is built by hand because `assemble_curved_solid` requires every edge used
  twice and `split_solid` of a closed solid yields two closed solids, so neither can produce a torn
  NURBS shell.

New `tests/unit/nurbs_distance_test.cpp`: distance to a plane patch and to a curved patch against
analytic answers; a far point returns a large distance instead of an error; a boundary point returns
the boundary parameter.

New `tests/unit/nurbs_curve_segment_test.cpp`: full-domain short-circuit equals `reversed()`;
`[t0,t1]`-restricted segment endpoints and interior points match the original; the reversed segment
traverses backwards with matching tangents; a knot insertion at an interior parameter leaves the curve
evaluations bit-equal within 1e-14.

New `tests/unit/nurbs_coincide_test.cpp`: identical, knot-inserted (coincident), translated (not),
NURBS-vs-cylinder (not), and `heal_surfaces_coincide_along` rejecting a path point that only the grid
would miss.

## What is left to the builder

- Exact Boehm bookkeeping (multiplicity recurrence, homogeneous weights) and the segment's knot vector.
- The 8x8 fallback and the knot-midpoint restarts: reuse the projection kernel's code if it factors out
  cleanly; otherwise copy its rules.
- The torn-shell fixture layout (which corner, which gap size) as long as it straddles `max_gap`.
- Whether `heal_curve_residual`'s range overload should replace the two-argument form at every call
  site or only the NURBS-aware ones.

## Open questions for the owner

None. The owner's m03031 directive settles cost and root-cause questions.
