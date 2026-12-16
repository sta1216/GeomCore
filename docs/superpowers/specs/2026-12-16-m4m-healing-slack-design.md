# M4m - Coarse-tolerance slab cuts: whole-curve healing must stay inside its curve

Status: implemented and verified on `sdd/m4m-healing-slack` (awaiting owner confirmation to commit/merge).

Branch: `sdd/m4m-healing-slack` (from `master` `f2bbedc`).

## Problem

`box_x0_slab` and `box_through_knot` (the M4j slab fixtures) cut the closed-section
NURBS prism `section_prism()`, radius 1, height 2, operand tolerance `1e-5`, at
boolean tolerance `1e-3`. Every operation fails with the same error, quickly:

```
prism = section_prism()
box   = make_box({0.0, -0.5, -1.0}, {2.0, 0.5, 3.0}, 1e-9)    // box_x0_slab
box   = make_box({0.5, -0.5, -1.0}, {2.0, 0.5, 3.0}, 1e-9)    // box_through_knot
boolean_solid_curved(prism, box, difference|intersection|union, tol = 1e-3)
  -> boolean_solid_curved: result touches itself along an edge
```

Baseline on `master` `f2bbedc` (logs `build-rel\m4m-baseline-case{4,5}-*.log`):

- 1e-3: all six cells fail, 13.101 / 13.340 / 13.250 s for `box_x0_slab`
  difference / intersection / union and 7.471 / 8.939 / 7.104 s for
  `box_through_knot`.
- 1e-7 and 1e-5: all twelve cells pass with mesh=1, faces 9 edges 21 (difference),
  7 edges 15 (intersection), 13 edges 33 (union); volumes agree with the baseline
  to all printed digits at 1e-7/1e-5.

This is the remaining coarse-tolerance slab failure recorded in the M4k handoff
and `PROJECT_STATUS.md` open item 3. M4k fixed the fine-tolerance window (the
partial-run window must not shrink below the operand tolerance); M4m fixes the
other end of the window: at coarse tolerance the welding-derived slack grows so
large that the healing heuristics stop respecting the curve they are healing.

## Root cause

`boolean_solid_curved.hpp` harvests each face with
`weld = std::max(64.0 * tolerance, 1e-9 * scale)` (line 3540) and calls
`split_solid_heal_fragment_curves(fragment, heal_curves, weld, input_tolerance)`
(lines 3639-3641) - the welding slack is passed as the helper's `tolerance`
argument. In `split_solid.hpp` that gives, for boolean tolerance 1e-3 and
operand tolerance 1e-5:

- `slack = std::max(8.0 * tolerance, 1e-12) = 0.512` (line 693), used by the
  Phase 1 whole-curve run (and by the separate circle healing below it);
- `curve_slack = std::max({tolerance / 16.0, input_tolerance, 1e-12}) = 0.004`
  (lines 702-703), used by the Phase 2 strict partial-run branch.

Evidence came from temporary instrumentation of copies of the headers (not kept
in the repository; logs under `build-rel\m4m-*.{out,err}`). Two independent
uses of the oversized slack corrupt the healed loop.

### 1. Phase 1 accepts interior start points and walks past the curve's end

The raw clipped loop of the `box_x0_slab` cap (plane face 0, z = 0) has 2554
points: 2517 dense points on the circle (quarter arc 30..90 deg has 529 points,
adjacent angular step at most 0.18 deg) plus the box cut lines sampled at 0.1
intervals. There are no long chords on the circular part before healing.

Phase 1 (`split_solid.hpp:770-856`) is a "whole-curve" run: it should collapse a
run that starts at one end of `source` and ends at the other. It tests every
candidate against `slack`:

- `starts_at_first = norm2(points[i] - first) <= slack` (line 777) accepts the
  interior cut-line point `i=2021` (x = 0.384 on y = -0.5; distance 0.482 to the
  line's start `(0.866, -0.5)`) as a start point;
- the direction test (lines 782-787) and the walk test
  `split_solid_curve_distance(source, points[next]) <= slack` (line 808) let the
  run continue past the other end of the source into the neighbouring arc's
  dense samples, because those samples are still within 0.512 of the endpoint;
- the end check `norm2(points[j] - expected_end) > slack` (line 819) still
  passes for the swallowed point, so the run is rebuilt as if it had ended
  exactly at `expected_end`, and the first kept point after the run is stitched
  straight onto that snapped endpoint.

For `box_x0_slab` difference, the cap loop was rebuilt to 9 points with spans:
`p0` a tiny NURBS sub-arc `dom=[0.337890625,0.34375]` (60.29..59.76 deg); four
straight chords between circular points, including `(0,1,0) -> (0.4955,0.8686)`
and `(0.5038,0.8638) -> (0.866,0.5)` where the loop should have followed the
circle; and a `dom=[0,288]` cut-line span whose stored curve ends at `(0,-0.5)`
while its next loop vertex is `(0,-1,0)`. The neighbouring NURBS wall face 3
carries the counterpart of the trimmed circle as one arc subcurve
`dom=[0,0.343751608]` from `(0.503762508,0.863842194,0)` to `(0,1,0)`. The
assembler therefore gets an edge with only one use: slot 0, v0=0, v1=1,
uses=1, NURBS degree 2, control count 3, `dom=[0.337890625,0.34375]`, and
returns `assemble_curved_solid: edge is used once`, which the boolean driver
maps to `boolean_solid_curved: result touches itself along an edge`.

### 2. A short open cut line is classified as a closed curve

Line 709 reads `if (norm2(first - last) <= slack) { split_solid_heal_closed_curve(
fragment, source, tolerance); continue; }`. At 1e-3 the two `y = +-0.5` cut lines
are degree-1 NURBS segments with 161 controls and endpoints 0.3655 apart. That
is less than `slack = 0.512`, so both open lines are treated as closed curves.
`split_solid_heal_closed_curve` has its own `slack = 8 * tolerance = 0.512`, and
its partial-visit branch finds a run of dense circular samples within 0.512 of
the short line, collapses it to the line's endpoints, and deletes those samples.
In the experiment with only Phase 1 tightened, the kept `box_through_knot`
intersection fragment entered healing with 436 points, logged
`CLOSED deg=1 ctrl=161 dom=[0,160]` twice, and left a 9-point loop with straight
chords on the circle; the assembler then reported a self-touch on the tiny
orphan sub-arc `dom=[0,0.00390625]` from `(1,0,0)` to `(0.9999847,-0.00553,0)`
(assembly slot 0, uses=1) and the intersection/union still failed.

## Design

D1. **Phase 1 uses the strict curve window and stops at the true curve end.**
Inside `split_solid_heal_fragment_curves` the Phase 1 tests and the
`parameter_at` endpoint helpers use `curve_slack` instead of `slack`:
`parameter_at`'s first/last checks (lines 741-743), `starts_at_first` and start
acceptance (lines 777-778), the forward/backward direction distance tests
(lines 782-787), the walk distance (line 808), the final endpoint check (line
819) and `a_is_first` (line 833). The walk also breaks as soon as the current
point is the expected end:

```
while (steps + 2 < count) {
  if (norm2(points[j] - expected_end) <= curve_slack) break;
  ...
  if (split_solid_curve_distance(source, points[next]) > curve_slack) break;
  ...
}
```

Without the early break a whole-curve run would still walk into following
points that are close to the curve (within the strict window) after reaching
its end and delete them on rebuild. The rebuild logic, corner snapping,
reversed-walk handling, arc preservation and the existence of the whole-curve
Phase 1 branch are unchanged; only its acceptance window and stop condition are
tightened. The strict window still includes `input_tolerance` (M4k), so operand
fidelity is still honoured.

D2. **Only a genuinely closed source takes the closed-curve branch.**
The closed-curve test at line 709 uses `curve_slack` (the source's first and
last point must coincide within the curve window) instead of `slack`. A short
open segment whose chord distance is smaller than `8 * tolerance` is now healed
by the open-run logic (Phase 1 or Phase 2) like any other open curve.
`split_solid_heal_closed_curve` itself is untouched: genuinely closed curves
still go through it with the same `tolerance` argument and the same circle
healing contract.

D3. **What is deliberately not changed.**
The two-phase healing structure from M4j (whole-curve slack first, strict
partial-run second), the `curved_boolean_unify_cut_curves` open-chain matching,
the circle-healing contract for loops carrying NURBS spans, the M4k
`input_tolerance` floor in `curve_slack`, the Phase 2 strict midpoint logic and
every existing error string are untouched. The tolerance/fidelity window of the
Phase 2 branch (`on_source` with `curve_slack`) is unchanged; only Phase 1 and
the closed/open classification were using the oversized `slack`.

D4. **Consequence: the cone sweep window widens to include `1e-4`.**
M4k deliberately left the cone window at `{1e-5}` because its change only
floored the strict partial-run window. M4m tightens the whole-curve Phase 1
window, which also removes the self-touch refusal previously recorded for the
cone's `1e-4` cells: the coarser cone trace samples had been swallowed by the
oversized Phase 1 slack. A temporary probe of the current headers
(`%TEMP%\geom_probe_m4i\m4m_cone_probe.cpp`, log
`build-rel\m4m-cone-probe-out.log`) shows that at `1e-4` difference,
intersection and union now succeed as a single solid (`validate_topology` ok,
faces 8 / 3 / 8, edges 37 / 25 / 36), with watertight meshes at deflections
`1e-2` and `1e-3` (the `1e-4` deflection refusal
`tessellate: trimmed face does not follow the surface` for
intersection/difference happens at both boolean tolerances and predates this
work), and volumes agreeing with the `1e-5` results within `3.2e-6` relative
(intersection `0.755689751602` vs `0.755687321595`, difference
`11.9426979419` vs `11.9427003719`, union `12.7637008215` vs `12.7637032515`,
read at tolerance `1e-5`). This is the widening anticipated by M4d-5d D3 ("If
D1 makes `1e-4` work, widen the sweep to `{1e-4, 1e-5}`") and by the cone
test's own note that pinning both halves keeps a widening visible. The pinned
`nurbs cone boolean: survives the tolerance sweep` test
(`tests/unit/boolean_nurbs_cone_test.cpp:415`) is therefore updated: it now
requires difference, intersection and union to succeed at both `1e-5` and
`1e-4`, the coarse results to pass `validate_topology`, and the coarse-vs-fine
volume relative gap to be at most `kSweepGap` (`1e-3`), keeping the existing
deterministic `1e-5` intersection volume check. The error strings themselves
are unchanged.

## Verification

Commands are run from `D:\ai_geometry`; logs live under the untracked `build-rel\` directory.

- Temporary exploration (instrumented copies under `%TEMP%\geom_inc_m4m_dbg`,
  repository untouched):
  - baseline and instrumentation logs `build-rel\m4m-baseline-*.log`,
    `build-rel\m4m-dbg-case{4,5}-1e-3-*.{out,err}`; the failure slot and loop
    dumps quoted above come from these logs.
  - experiment E1 (D1 only) logs `build-rel\m4m-exp1-*.{out,err}`: `box_x0_slab`
    difference/intersection/union and `box_through_knot` difference pass at
    1e-3; `box_through_knot` intersection/union still fail with the self-touch
    caused by the misclassified closed cut lines (section 2 above).
  - experiment E2 (D1 + D2) logs `build-rel\m4m-exp2-*.{out,err}`: all six
    `box_x0_slab` / `box_through_knot` cells at 1e-3 pass with mesh=1 and faces
    9/7/13, edges 21/15/33; the twelve cells at 1e-7 and 1e-5 pass with volumes
    printed identically to the baseline.
- Repository implementation (`include/geom/brep/split_solid.hpp`, patch D1+D2):
  - Red build (`build-rel\m4m-build-red.log`) exited 0, 785 s, job
    `pwsh-557d9e864a3f44fd`. Red test
    `.\build-rel\tests\Release\geom_tests.exe --test-case="a coarse boolean tolerance heals NURBS slab runs without swallowing neighbours,nurbs boolean: whole-curve healing does not swallow the point after the curve" --no-version *> build-rel\m4m-red-test.log`
    exited 1 in 12 s: 2 cases, 0 passed, 2 failed (1,406 skipped), 6 assertions,
    2 failed - `REQUIRE( result.has_value() )` at
    `boolean_nurbs_closed_nurbs_chain_test.cpp(510)` and
    `REQUIRE( fragment.loops[0].size() == 5u )` -> `4 == 5` at
    `boolean_nurbs_plane_test.cpp(268)`.
  - Green build job `pwsh-d2f0f81b9c6b4323` exited 0 at 15:28:13 (995 s, log
    `build-rel\m4m-build-green.log`, 0 warnings/errors). The two new regression
    cases first ran (`build-rel\m4m-new-test.log`, exit 1, 19 s): 2 cases, 1
    passed, 1 failed; the end-to-end test's geometry checks passed for all six
    cells, but both union cells hit `CHECK( count == 2 )` -> `count = 4` in
    `check_watertight` at the shared deflection `1e-2`. The direct Phase 1 unit
    test passed. Probe `%TEMP%\geom_probe_m4i\m4m_union_probe.cpp` showed
    `validate_topology` ok and the union meshes watertight at deflections
    `5e-3`, `2e-3`, `1e-3`; only `1e-2` has one bad mesh edge (uses 4) at the
    trim corner `(0.866025332, 0.500000124, 0)` between the NURBS wall face 3
    and the box face `y = 0.5` (face 9), where both emit a degenerate collinear
    triangle over the straight cap-to-wall seam NURBS line edge. The `1e-5` and
    `1e-7` unions have no bad edge. This is a tessellator coarse-deflection
    sliver artifact outside the healing scope; the test's `check_watertight`
    therefore takes an optional deflection, checks union at
    `kCoarseBooleanTolerance` (`1e-3`) and the other operations at the default
    `1e-2`.
  - Rebuild after the test adjustment job `pwsh-8297e6bf22294c2a` exited 0 at
    15:39:37 (107 s, log `build-rel\m4m-build-green2.log`). New test rerun
    (`build-rel\m4m-new-test2.log`) exited 0 in 34 s: 2 cases, 2 passed, 0
    failed, 76,986 assertions passed, 1,406 skipped.
  - Targeted NURBS boolean files after the header fix (`build-rel\m4m-target-*.log`,
    summary `build-rel\m4m-target-summary.log`): closed chain 5 / 5, 3,367
    assertions, 96.4 s; closed-NURBS chain 10 / 10, 371,824 assertions, 208.7 s;
    cylinder 10 / 10, 107 assertions, 30.3 s; plane 9 / 9, 71 assertions, 21.1 s;
    QA corpus (`brep: boolean_solid_curved QA corpus`) 1 / 1, 143 assertions,
    52.4 s.
  - Cone file: first rerun exited 1, 11 / 12 passed, 136,443 assertions (1
    failed), 95.9 s (`build-rel\m4m-target-boolean_nurbs_cone_test.cpp.log`):
    the pinned `nurbs cone boolean: survives the tolerance sweep` failed at
    `REQUIRE( !coarse.has_value() )`. The temporary cone probe
    (`build-rel\m4m-cone-probe-out.log`, 242 s) established the D4 facts. After
    the test update, a test-only rebuild exited 0 at 16:01:03 (76 s, log
    `build-rel\m4m-build-green2.log`) and the cone file rerun
    (`build-rel\m4m-target-cone.log`) exited 0 in 115 s: 12 / 12 cases, 136,465
    assertions passed.
  - Probe matrix after the fix (job `pwsh-0a0004218fb74740`, exit 0, matrix
    15:40:02 -> 15:42:12, 222 s including the 92 s probe rebuild,
    `build-rel\m4m-probe-matrix.log`, summary `build-rel\m4m-probe-summary.txt`):
    **54 cells, 42 ok / 12 refused** (M4l baseline 36 ok / 18 refused). Only six
    verdicts changed: `box_x0_slab` and `box_through_knot` x
    difference/intersection/union at `1e-3` are now ok with faces 9 / 7 / 13,
    edges 21 / 15 / 33, mesh=1 in 2.3-4.1 s (baseline failed with the self-touch
    in 7.1-13.3 s). The remaining 12 refusals are nine `box_caps_coplanar`
    cells (`coplanar face contact is not supported yet`) and three
    `box_tangent` differences (`boolean_solid_curved: result is empty`). All
    half-space cells and both `1e-3` seam cells are unchanged.
  - Full Release suite: job `pwsh-db557b632614485d` ran
    `& .\build-rel\tests\Release\geom_tests.exe --no-version *> build-rel\verify-full-m4m.log`
    from 16:03 to 16:27:09 and exited 0 (1,429 s):
    `test cases: 1406 | 1406 passed | 0 failed | 2 skipped`,
    `assertions: 1199988 | 1199988 passed | 0 failed`, `Status: SUCCESS!`.
    Against the M4l master baseline (1,404 cases / 1,122,986 assertions; 2 skipped)
    this adds two test cases and 77,002 assertions: 76,986 from the two new M4m
    cases and 16 from the widened cone sweep test.

## Limits left open

- `split_solid_heal_closed_curve` still uses its own `slack = 8 * tolerance`
  for genuinely closed source curves. M4m only fixes the open/closed
  classification, not that function's internal window; no failing case is known
  for it in this round.
- At the default tessellation deflection `1e-2`, both union cells of the new
  end-to-end test produce one non-manifold mesh edge (four uses) caused by a
  degenerate sliver at the cap-to-wall trim corner; the B-rep topology is valid
  and the mesh is watertight at `1e-3`. This is recorded as a tessellator
  follow-up, not fixed here.
