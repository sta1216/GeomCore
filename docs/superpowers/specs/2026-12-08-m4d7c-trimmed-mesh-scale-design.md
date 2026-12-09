# M4d-7c: the trimmed mesher's scale - design

Status: proposed (2026-12-08). Predecessor: M4d-7b (periodic trim windows,
delivered through `f0ae2d4`). M4d-7b's Part C (mesh every body at `1e-3` and
`1e-4`) is split out here, because the measured blocker is the mesher's cost,
not its geometry.

## Intent

Make `tessellate` mesh the trimmed curved faces that `mass_properties` weighs,
at the deflections the cone lane uses, on the ring sizes the section already
produces. M4d-7b landed the correctness half: the collapsed chart window, the
sliver rule, the unperturbed-point domain filter, and the sliver-free wall. What
is left is that the mesher does not finish in reasonable time on the difference
body.

## What M4d-7b delivered, for reference

- Mass numbers that must not move: `difference 11.943078304435467` against the
  independent analytic `11.943115325352016`, `intersection 0.75528732779898622`
  against `0.755273655030611`, `union 12.764081183345537` against
  `12.764118205490149`.
- The intersection body is watertight at `5e-1`: `1560` triangles, `782`
  positions, `0` open edges, `0` non-manifold edges.
- The wall mesh tiles its ring exactly: `698 -> 691` triangles, area equal to
  the ring's area, no doubled chords.
- Full Release suite green at `1350` cases, one skipped.

## Measured state (2026-12-08)

Three facts, measured with `probe_tess3`, `probe_poly`, `probe_poly2` and
`probe_cdtscale` on the cone-lane bodies:

1. **The ring is large and cannot shrink.** The difference body's two cap faces
   carry `3508`-point rings, twice-area `8.465586909`, `u[-1.039230, 1.039230]`,
   `v[-1.000000, 1.600000]`. The ring is simple (no consecutive duplicates, no
   proper crossings) and is identical at deflection `5e-1` and `1e-3`, because
   its samples come from the teardrop section's own pcurves, not from the mesh
   deflection. Those samples are shared with the neighbouring wall faces (the
   M4d-5e pcurve invariant), so they may not simply be dropped.
2. **The monotone decomposer is the slow path, with a cliff.**
   `detail::triangulate_polygon2_monotone` in `include/geom/brep/trimmed_monotone.hpp`
   takes `0.001 s` at `n = 640` and `39.1 s` at `n = 800`; at `n = 3508` the
   `1e-3` plain fallback burned `508 s` of CPU without finishing. The cliff is
   the first reflex vertex: the decomposer splits at the nearest visible vertex,
   which shaves one ear at a time, so cost grows about `n^3` once the ring is not
   convex. The ear clipper alone tiles the same ring correctly in `3.844 s`
   (`3506` triangles, covered twice-area `8.465586910` against the analytic
   `8.465592654`, `6.8e-7` relative), with clean `n^2` scaling.
3. **The CDT path over-refines by multiplying needles.** A synthetic `200`-point
   unit circle with `max_edge_uv = 0.1` returns `16200` triangles and `8201`
   points in `19.3 s`, where `h = 0.1` over area `pi` needs about `725`
   triangles. The counts follow `81 * n` triangles and `41 * n + 1` points for
   every density, the median edge is `h/1.6`, and the median triangle is a needle
   `0.005` wide and `0.063` long (`probe_h.cpp`): the refinement queues the
   circumcentre of near-degenerate wedges, and splitting one at its circumcentre
   makes two, so the count doubles per round until the round cap. On the
   `3508`-point cap ring it had not returned after `240 s`, at `max_edge` `0.5`
   and at `sqrt(8 * 1e-3) = 0.0894`. The point cap it must respect is
   `kTrimmedCdtMaxPoints = 200000`, which is large enough that over-refinement
   becomes minutes rather than an early error.

4. **The over-refinement is worst when the ring is far finer than the target.**
   Measured 2026-12-09 after the circumcentre queue was replaced by longest-edge
   bisection (`probe_tess3.cpp`, difference body, `1e-3`, `h = 0.0894`): the
   nurbs patch with `526` ring points over a `1.0 x 1.0` uv domain returns
   `12189` triangles and `6490` points in `34 s` against an ideal of about `289`
   triangles, the plane face `9147` / `4930` / `20.8 s`, and the cone window
   `5987` / `3036` / `2.3 s`. Halving from the boundary fan plus the un-re-split
   last round accounts for about four times; the rest is the ring's own density
   propagating inward. On a disc whose chords are comparable to `h` the same
   code lands at `3.4x` the ideal.

Consequence: `difference 1e-3` cannot be tessellated today, and
`difference 5e-1` falls back to the ear clipper, which then fails on the
assembled body even though the same face's ring tiles fine on its own
(`probe_tess3` with the plain path succeeds on every difference face: caps
`3506` triangles in `2.8 s`, nurbs `256` to `826`, cone `24`).

## Part A: ring size is a performance contract

The samples are the shared wireframe and stay. The mesher may only drop a run
that is collinear with its neighbours in SPACE (`ring_points` already carries
that decision), and it must otherwise work at the ring's own scale.

- No decimation of the ring, no change to `tessellate_edge_positions`, no change
  to the section sampling.
- The `interior_edge` the mesher receives is the only length it may refine to:
  `mesher_edge = clamp(sqrt(8 * deflection), 1e-2, 0.5)` at
  `include/geom/brep/tessellate.hpp:2613`. No second, hidden scale factor.

## Part B: refinement that hits the requested h

- Refine by bisecting the longest INTERIOR edge of a triangle when that edge is
  longer than `h`, where `h` is the caller's `interior_edge`; a ring chord is
  never bisected. Never queue a thin triangle's circumcentre. Measured
  2026-12-08 (`probe_h.cpp`, unit disc): the
  circumcentre of a near-degenerate triangle splits it into two near-degenerate
  triangles, so each round doubles the needle count, and the result is `81 * n`
  triangles at the six-round cap (16200 against an ideal 725, median edge
  `h/1.6`, median triangle a needle 0.005 wide and 0.063 long). Every interior
  edge was already inside `1.05 * h`, so the count, not the length, is the failing
  contract.
- The target stays explicit, at what halving can promise: a unit disc at
  `h = 0.1` must land within a factor of four of `area / (sqrt(3)/4 * h^2)`
  triangles, and every interior edge must be at most `1.15 * h`. Halving an edge
  lands it in `[h/2, h]`, and the last round's midpoints are not re-split, so a
  halo edge just over the target survives; the measured disc at 40 boundary
  samples is 3.4x the ideal with a longest interior edge of `1.11 * h`
  (2026-12-09). Reaching two times would need Ruppert-style encroachment
  handling, which is not in scope. A boundary chord may exceed `h` (the ring is
  sampled by the section, not by the mesher).
- Make the sweep pass-based, as M4d-7b already recorded: repeat a full sweep over
  the alive edges splitting every edge whose sag exceeds the target, until a
  sweep splits nothing or the predicted point count would exceed
  `kTrimmedCdtMaxPoints`. A sweep cannot starve coarse edges behind newly
  created ones, and the pass count is bounded by the triangulation's own halving
  rate.
- Budget in predicted points, not in splits: `8 * triangles.size() + 64` (the
  post-refinement budget at `include/geom/brep/tessellate.hpp:2100`) is a count
  of splits, not of points, so it neither predicts the cost nor stops runaway
  refinement.
- Keep the `is_boundary` sag guard: boundary samples are the shared wireframe and
  may legitimately sit above the interior target.
- Budget in predicted points, not in splits: `8 * triangles.size() + 64` (the
  post-refinement budget at `include/geom/brep/tessellate.hpp:2100`) is a count
  of splits, not of points, so it neither predicts the cost nor stops runaway
  refinement.
- Keep the `is_boundary` sag guard: boundary samples are the shared wireframe and
  may legitimately sit above the interior target.

## Part C: triangulation that scales to the ring

Implemented on 2026-12-09 as two routing gates, both already in the tree:

- `detail::kTrimmedMonotoneMaxVertices = 512` in
  `include/geom/brep/trimmed_domain.hpp`: above that vertex count
  `triangulate_trimmed_domain` no longer tries the monotone decomposer and goes
  straight to the ear clipper. Rationale: `n = 640` costs `1 ms` and `n = 800`
  costs `39 s`, so the gate sits in the fast range. The ear clipper is the
  documented `O(n^2)` fallback and stays correct: it tiles the `3508`-point cap
  ring in `2.85 s` with a `6.8e-7` area error.
- `detail::kTrimmedCdtSizeGate = 1024` in `include/geom/brep/trimmed_cdt.hpp`:
  above that many pool points the CDT refuses with
  `"trimmed_cdt: the ring exceeds the mesher size gate"` and the caller falls
  back to the ear clipper, because the CDT's cost is superlinear in ring size
  (a `3508`-point ring had not returned after `240 s`).
- Where the gate bites, prefer the CDT (Part B) and keep the ear clip as the
  fallback, so a large ring is meshed once by the CDT instead of twice.
- If the gate plus Part B still leaves a body too slow, the decomposer's next
  step is a balanced split (choose the visible diagonal that halves the pieces)
  instead of the nearest-visible one, which turns the `n^3` shaving into
  `O(n^2 log n)` and also gives better fans. Do not start there: the gate is
  cheaper and already bounded.

## Part D: the tessellation's ring must open the chart window

Found on 2026-12-09 while testing the difference at `5e-1`. The mass path's ring for
its cone face was already the chart window (`probe_win`: `27` points, twice-area
`17.887`, both seam corners, no crossings, `24` triangles), but the tessellation's own
ring builder refused the same face at every deflection. Two defects, both fixed:

- **The far seam corner was never sampled.** The cone's trim loop traverses the seam
  edge twice, up and back, and every sample of that edge is the same 3D vertex, so the
  loop never emits a sample at `u = 2 pi` on the apex row; the ring closed through the
  seam and bounded the trim lens. `tessellate_trimmed_rings` now detects the seam return
  (same edge, opposite direction, landing on a collapsed row) and unwraps the returning
  copy one period away from the ring's first point
  (`away = |apex_u - front_u| > pi ? -1 : +1`). The direction cannot be fixed: always
  adding a period makes a bare cone's ring span two periods, always subtracting puts the
  difference body's lens three periods below its base row. The corner is a real sample
  of the returning edge, unwrapped to the far copy - not a synthesized point.
- **The half-period split cut across the trim.** `tessellate_trimmed_face` splits every
  periodic outer ring at half a period so each half stays on one side of the weld, and on
  the window ring that chord grazes the trim curve: on the real ring `piece 0` (20
  points) has one proper crossing and fails, `piece 1` (10 points) is fine, the whole
  ring triangulates in `26` triangles. The split is now tried first and, when a piece
  cannot be triangulated, the whole ring is retried once - a ring carrying both seam
  copies spans exactly one period and is simple, and the mass path triangulates it whole.

Measured after both fixes: `difference 5e-1 ok` (`2154` triangles, `1079` positions,
`0` open, `0` non-manifold), `difference 1e-3` refuses only in
`tessellate: trimmed face refinement budget is exhausted`; the intersection is unchanged
at `5e-1` (`1996` triangles, `0` open) and refuses in the same budget at `1e-3`; the
union still stops at `5e-1` on its planar face and at `1e-3` in the sag check.
## Rejected alternatives

- **Drop samples to make the ring small** (decimate, merge collinear-in-uv
  runs): breaks the shared wireframe, which is the M4d-5e invariant and the
  watertightness mechanism. Rejected.
- **Raise the refinement budget**: tried in M4d-7b (`64 * T + 4096`, then
  `8 * T + 64`); the loop exhausts any budget without meeting the bound.
  Rejected.
- **Accept coarse meshes at `5e-1`**: the acceptance criterion is the deflection
  bound, and the coarse cap mesh is exactly what fails the sag check. Rejected.
- **Make the ear clipper the primary path**: it is `O(n^2)` and its fans are the
  slivers M4d-6 and M4d-7b exist to remove. Rejected as primary; kept as the
  fallback.

## Acceptance criteria

- `tessellate` at `1e-3` and `1e-4` succeeds for the difference, the intersection
  and the union, each with zero open edges, zero non-manifold edges, and the
  per-triangle sag check passing.
- The `3508`-point cap ring triangulates in under a second, and
  `triangulate_trimmed_domain` does not exceed twice the ear clipper's cost for
  any ring above the gate.
- A unit disc at `h = 0.1` refines within a factor of four of the analytic
  triangle count, with every interior edge at most `1.15 * h`.
- The mass numbers above do not move, and the full Release suite stays green.
- The deferred case (`nurbs cone boolean: the mesh is still deferred`) flips to
  `REQUIRE(tessellate(...).has_value())` for the difference and the union. The
  difference must reach `1e-3` first: after Part D it meshes at `5e-1` (`2154`
  triangles, `1079` positions) and stops at `1e-3` on
  `tessellate: trimmed face refinement budget is exhausted`, which is Part B's
  remaining over-refinement.

## Tasks

1. Confirm the two root causes, one probe each, and write the failing tests. Done
   for the refinement on 2026-12-08: `probe_h.cpp` showed `81 * n` triangles and
   `41 * n + 1` points for every boundary density, median edge `h/1.6`, median
   triangle a needle, so the cause is the circumcentre queue and not a lost
   scale factor. Still to confirm: the decomposer's cliff at the first reflex
   vertex. Failing tests: the unit disc at `h = 0.1` (written, watched fail at
   `3240 <= 1445.08`), a `3508`-point ring via `triangulate_trimmed_domain`
   (correct area, returns without the decomposer), and the deferred case still
   refused.
2. Part C: the size gate; ear clip unchanged otherwise. DONE 2026-12-09
   (`kTrimmedMonotoneMaxVertices`, `kTrimmedCdtSizeGate`; the `probe_tess` hang at
   `5e-1` became a `156 s` run, and the per-face plain triangulation succeeds on
   every difference face).
3. Part B: bisect the longest interior edge instead of queueing circumcentres.
   DONE 2026-12-09 for the operator and the edge bound: the disc at `h = 0.1`
   moved from `3240` triangles (81 per boundary sample) to `2436` at 40 samples,
   every interior edge inside `1.11 h`, and the `trimmed cdt` lane is green.
   REMAINING: the over-refinement when the ring is far finer than the target
   (face 4 at `1e-3`: `12189` triangles against an ideal `289`). The next step is
   to stop halving once the ring's own spacing is below `h` (the boundary fan is
   already finer than the target and inward propagation cannot help), or to split
   at spacing `h` instead of halving; measure with `probe_h` and `probe_tess3`.
4. Part A: verify the pipeline passes `mesher_edge` as the only length, and that
   spatially collinear runs are the only samples the mesher drops.
4b. Part D (added 2026-12-09): open the chart window in the tessellation's ring.
   DONE 2026-12-09 - the seam-return corner and the whole-window split skip, with
   the `2154`-triangle `5e-1` difference mesh as the evidence; the unit case
   `tessellate: an open window ring is triangulated in one piece` pins the helper.
5. Re-measure `probe_mesh`, `probe_tess`, `probe_weld` at `5e-1`, `1e-3` and
   `1e-4`; flip the deferred case; run the cone lane and the trimmed-sampling
   lane; full Release suite; ADR-0049 resolution paragraph; plan
   `## Status as delivered`; push `sdd/m4d5b`.

## Out of scope

- Reducing the section sampling or changing `tessellate_edge_positions`.
- Mesh quality beyond the deflection bound (no angle or aspect target).
- Sphere or torus cutters, NURBS vs NURBS cuts, closed cut chains.
- The mass path: M4d-7 delivered it, and its numbers are a regression guard here.

## Effort

About one and a half sessions: two probe runs and three tests, roughly 150 lines
across `include/geom/brep/trimmed_cdt.hpp`, `include/geom/brep/trimmed_domain.hpp`
and `include/geom/brep/trimmed_monotone.hpp`, one ADR paragraph.
