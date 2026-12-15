# M4j - Partial NURBS run healing in curved booleans

Status: implemented; verified.

Branch: `sdd/m4j-partial-nurbs-runs`.

## Problem

M4i left thin slab cuts on the closed-section prism slow and self-touching at
the 1e-5 working tolerance. Two probes isolate the failure:

```
prism section_prism()            // closed rational circle r=1, h=2, tolerance 1e-5
box {0, -0.5, -1}..{2, 0.5, 3}   // x = 0 slab
box {0.5, -0.5, -1}..{2, 0.5, 3} // through-knot slab
boolean_solid_curved(prism, box, difference)
  -> boolean_solid_curved: result touches itself along an edge
```

`extrude_curved_profile` stores dense pcurves for the prism cap boundary: at
tolerance 1e-5 the cap fragment loop has 10726 points, and the cap arcs are
sampled as thousands of short chords. The box slab trims the cap arcs inside
their quarter-arc edges (at `y = +/-0.5`) and trims the wall faces, so the
surviving pieces are partial runs of the original NURBS boundary curves.

`split_solid_heal_fragment_curves` only collapsed runs that covered a whole
source curve. Partial runs stayed as chord polylines, and the two faces meeting
at a trimmed edge disagreed on its representation (one carried a NURBS edge,
the other thousands of chords). The assembler then found an edge used once or a
mismatch, and the cap loops alone took tens of seconds to assemble.

An initial fix that replaced the whole-curve pass by a strict partial-run pass
regressed the cone fixture: a curved cut chain is sampled coarsely (one corner
per chain segment), while its curve payload is the interpolated 673-control
NURBS polyline. The chord midpoints of the coarse chain are not on the curve
within the tight subcurve tolerance, so those full-curve runs stopped healing.
At 5e-6 the cone intersection failed with a self-touch, and the 1e-4 window
started succeeding instead of being refused.

## Design

D1. **Collapse whole-curve runs first.** The first pass keeps the original
healing algorithm: a run whose endpoints coincide with the curve's own ends is
matched with the welding slack `max(8 * tolerance, 1e-12)`, walking adjacent
points that lie on the curve. It collapses to the whole `source` (or
`source.reversed()`) and snaps both corners to the curve's endpoints. This is
the only reliable match for coarse cut-chain polylines, whose chord interiors
are not near the interpolated curve.

D2. **Collapse trimmed runs to exact subcurves.** When no whole-curve run
matches, a second pass finds a maximal run of chords whose endpoints and
midpoint are on the source curve within the strict `curve_slack =
max(tolerance / 16, 1e-12)`. The parameter at each trimmed corner is recovered
with `split_solid_curve_fraction` for degree-1 sources and
`nurbs_curve_nearest_point` otherwise, then `nurbs_curve_segment(source, low,
high)` builds the exact subcurve payload (reversed when the loop walks the run
backwards). The assembler therefore sees the same trimmed NURBS edge on both
faces. The strict midpoint test rejects a straight boundary chord whose two
ends merely happen to lie on the same curved edge.

D3. **Keep distance queries cheap and accurate.** `split_solid_curve_distance`
uses the control polygon directly for degree-1 curves, a convex-hull box
prefilter before sampling, 24 refinement rounds for higher-degree curves, and
an optional `limit` that returns early once a point is known to be within
tolerance. `on_source` passes `curve_slack` as that limit, which keeps the
dense cap loops tractable. Collapsed corners are evaluated from the payload so
both sides carry bit-identical endpoint coordinates.

D4. **Leave circle healing unchanged.** A loop that already contains a NURBS
curve span still skips analytic-circle healing, as in M4i. A mixed-loop
circle-healing experiment was reverted: after the two-phase curve pass the
M4h, M4i, cone, and slab probes all pass without changing the circle contract.

## Verification

- New regression case `a box slab trims NURBS boundary runs and heals the
  survivors` in `tests/unit/boolean_nurbs_closed_nurbs_chain_test.cpp`:
  `x0_slab` and `through_knot` boxes; difference / intersection / union produce
  9 / 7 / 13 faces and 21 / 15 / 33 edges; volumes match `2*pi - I`, `I`, and
  `2*pi + box - I` where `I = sqrt(3)/2 + pi/3` (minus 1 for through-knot),
  within relative `1e-6`; topology is valid and all meshes are watertight at
  deflection `1e-2`.
- Cone probe teardrop prism/cone: intersection, difference, and union succeed at
  1e-5; the tolerance sweep still refuses 1e-4 with
  `result touches itself along an edge`, succeeds at 5e-5, 1e-5, and 5e-6, and
  refuses 2e-6 and 1e-6 at the open cut endpoint, matching the M4i baseline.
- Slab and through-knot probes: all three operations succeed at 1e-5 with
  watertight meshes and volumes matching the expected formulas.
- Targeted suites: the new case passes 1 / 1 (89,379 assertions); the closed
  NURBS chain file passes 6 / 6 (205,368); the cone file passes 12 / 12
  (136,449); boolean NURBS files pass 41 / 41 (345,353); the trim / split /
  assemble / trimmed-tessellation selection passes 287 / 287 (219,268).
- Full Release suite: 1,401 cases / 1,033,507 assertions, 2 skipped, 0 failed
  (`build-rel\verify-full-m4j.log`).

## Limits

- Coplanar box caps are still refused (`coplanar face contact is not supported
  yet`), and tangent cuts still fail to converge.
- The coarse `1e-3` tolerance is not part of this fix; the slab fixtures are
  checked at the 1e-5 working tolerance and their meshes at deflection 1e-2.
- At boolean tolerance `1e-7` the slab probes still refuse with
  `boolean_solid_curved: result touches itself along an edge`; the working
  fixture tolerance is `1e-5`.
- The whole-curve pass retains the old welding-slack chord rule, so a curved
  cut chain is matched at its corners and needs its curve payload to be valid.
  Only the partial-run pass uses the strict midpoint check.
