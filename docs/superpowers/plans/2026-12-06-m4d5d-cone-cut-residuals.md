# M4d-5d - Cone-cut residuals: trace refinement, general trimmed tessellation, 1e-4 window

> **For agentic workers:** execute task by task with `executing-plans` (native, in-session). Steps use checkbox syntax. The sdd ledger `.superpowers/sdd/m4d5d-cone-cut-residuals/progress.md` carries the history; this plan is the spec.

**Goal:** close the three M4d-5c deviations - the trace-chord identity gap (`6.4e-06` relative), the non-rectilinear trimmed-mesh refusal, and the `1e-4` window refusal - without regressing the plane and cylinder lanes.

**Architecture:** (1) refine the traced cut curve to a sag bound tied to the volume tolerance instead of subdividing chords in a face chart; (2) give the trimmed mesher per-vertex uv and a pre-subdivided domain so non-rectilinear trims mesh watertight; (3) diagnose and, if honest, widen the tolerance window.

**Tech stack:** C++20 header-only library (`include/geom`), doctest tests on the Debug lane, CMake Release lane `build-rel`, bench tree `build-bench`.

## Global constraints

- PowerShell only for commands (no bash constructs).
- TDD: watch each new assertion fail (RED) before making it pass (GREEN); record the RED output in the ledger.
- One branch `sdd/m4d5b`, main checkout; check `git status` before each commit.
- The plane and cylinder lanes and the full Release gate are the regression guard: `--test-case="nurbs cylinder boolean:*"`, `--test-case="nurbs boolean:*"`, `--test-case="trimmed tessellation:*"`, and the full suite.
- Do not touch the volume quadrature (`curved_volume.hpp` integration); only the sampling of its inputs.
- Release full-suite runtime is ~13 minutes from the exe and a full rebuild after a header change is ~25-40 minutes; plan builds accordingly.

## Review focus

1. The trace-refinement bound is a parameter tied to the volume tolerance, not a magic constant.
2. The rectilinear fast path in `tessellate_trimmed_face` keeps byte-identical output.
3. The rectilinear-refusal message and the ADR-0027 contract change only where a test proves the new behaviour.

## Task 1: diagnostic - where the identity gap scales from

**Files:**
- Read: `include/geom/brep/boolean_solid_curved.hpp:1721-1764` (chain payload), `include/geom/brep/detail/curved_volume.hpp` (volume reader input), `%TEMP%\geom_probe_m4d5c\probe_cone2.cpp`.
- Modify (temp, not committed): the probe's tolerance list.

**Interfaces:**
- Consumes: `boolean_solid_curved`, `detail::curved_solid_volume`.
- Produces: a measured scaling law, recorded in the ledger; a `Ruling:` if D1's premise fails.

- [ ] **Step 1: measure the gap at finer tolerances**

  Change the probe's tolerance list to `{1e-5, 2e-6, 1e-6}` for intersection, difference and union; rebuild with `%TEMP%\geom_probe_m4d5c\build2.bat` and run `.\probe_cone2.exe`. Record `V_inter`, `V_diff`, `V_union` and the two gaps per tolerance.

  Expected if D1 is right: the absolute gap falls roughly proportionally to the tolerance (or faster); at `1e-6` the gap should be near `1e-8` and the relative gap near `1e-9`. If the gap is flat, stop and re-plan (the residual is not trace sampling).

- [ ] **Step 2: measure the gap against the trace sample count**

  Temporarily change `kCutChainSubdivision` (32) to `8` and to `256`, rebuild, and run at `1e-5`.

  Expected: the gap does **not** move (the subdivision points lie on the uv chord, not on the trace). That separates "more points on the chord" from "closer to the trace" and justifies D1's refinement instead of a density knob.

- [ ] **Step 3: locate the volume reader's input**

  Read how `face_uv_read_loop` consumes a curve payload (`detail::curved_volume.hpp` and `include/geom/brep/face_uv.hpp`) and record whether it samples the payload's control points or re-projects them; the answer decides whether D1's refinement alone is enough.

- [ ] **Step 4: append the ledger entry**

  Record the numbers, the scaling law, the subdivision experiment, and the reader finding in `.superpowers/sdd/m4d5d-cone-cut-residuals/progress.md`; update the design's evidence section if the law is different from the assumption.

## Task 2: share one cut payload across the faces of a cut edge (identities back to 1e-9)

**Outcome (2026-12-06): stopped per D1's own rule - the trace is not the mechanism.**
Payload refinement from 22 to 80958 trace points (38908 curve points) moved the volumes by ~3.5e-05 and left the identity at `-6.387e-06` relative; the reader tolerance `{1e-5, 1e-6, 1e-7}` gives byte-identical volumes; forcing `pcurve_tolerance = tolerance/8` changes nothing. The wall's uv polygons are exactly complementary (`|uv_area| 0.117490214288` in both bodies), so the residual sits in the fragment ring construction at the cone chart's seam, not in the cut sampling. Step 1 landed as written (RED at `6.3873e-06` / `6.35465e-06`; reverted before commit because the fix does not land in this milestone). Steps 3-6 are superseded: identities stay at `1e-5` (design D4 updated) and the seam work is its own task. A real bug found on the way, to fix with the mesher: `curved_boolean_chain_curve` closes open pieces (its wrap segment appends `chain[0]`), so every payload ends one chord off and the heal rejects it (`enderr = 3.019e-03`).

**Why (Task 1 result, 2026-12-06):** the payload density is not the lever. The reader integrates the split's cut polygon, and the intersection and difference calls build *different* polygons for the same cut (22 cut coedges carrying 85 pcurve points in the patch body vs 275 in the hole body), so the two chord approximations do not cancel; the defect is `V_inter - (V_prism - V_diff) = -8.111e-05` (rel -6.387e-06). Refining the payload (`max(1e-9, tolerance*1e-3)` bisection) moved volumes by ~3.6e-05 and left the identity untouched, which is recorded in the ledger Task 1 section.

**Files:**
- Modify: `include/geom/brep/boolean_solid_curved.hpp` (where the cut pieces and payload curves are pushed) and, only if the asymmetry lives there, `include/geom/brep/split_solid.hpp` (`split_solid_heal_fragment_curves`, :452-571).
- Test: `tests/unit/boolean_nurbs_cone_test.cpp` (identity assertions), `tests/unit/boolean_nurbs_cylinder_test.cpp` (unchanged, the guard), `tests/unit/brep_boolean_curved_test.cpp` (unchanged, the guard).

**Interfaces:**
- Consumes: the split's cut polygons (`cuts_a`/`cuts_b`) and the per-piece payload curves (`cut_curves_a`/`cut_curves_b`).
- Produces: for every shared cut edge, both faces' pcurves sampled from the same curve with the same parameter list, so a shared chord biases the two bodies oppositely and cancels in the identity.

- [ ] **Step 1: write the failing identity assertion**

  In `boolean_nurbs_cone_test.cpp`, change the two `CHECK(relative_gap(...) <= 1e-5)`-style assertions (the difference and union identities) to `<= 1e-9` and add a comment naming the M4d-5c measurement. Run `.\build-rel\tests\Release\geom_tests.exe --test-case="nurbs cone boolean:*"` and record the RED output.

  Expected: the difference and union cases fail at `6.3873e-06` / `6.35465e-06` (measured).

- [ ] **Step 2: measure the polygon asymmetry per body**

  In the probe, print for each NURBS-surface face of the intersection and of the difference body: number of coedges, for each cut coedge its pcurve point count and its edge's curve point count, and the sum of `|hypot(x,y) - radius_at_z|` over the trim points (a direct measure of which body uses the coarser chord).

  Expected: the difference's hole edges carry the fine payload while the intersection's patch carries the 4-point trace; the two sums differ by about the sliver that explains `-8.111e-05`.

- [ ] **Step 3: make both faces share one payload**

  The healing pass collapses a run only when it covers a whole source curve (slack `8*tolerance`). Find why one body's run fails to collapse (orientation handling in `split_solid_heal_fragment_curves:477-527`, or the piece list handed to it) and fix it so both bodies collapse the same run onto the same curve spans. Requirement: for every shared cut edge, both coedges' pcurves sample one curve over one parameter range.

- [ ] **Step 4: run the cone lane**

  Rebuild `build-rel` target `geom_tests` and run `--test-case="nurbs cone boolean:*"`. Expected: 5 cases / 0 failed, identities `<= 1e-9`; record the measured values in the ledger. If the residual remains, report the numbers and stop - do not change anything else in the same step.

- [ ] **Step 5: guard the neighbouring lanes**

  Run `--test-case="nurbs cylinder boolean:*"` and `--test-case="nurbs boolean:*"` and `--test-case="brep: boolean_solid_curved*"`.

  Expected: green, and the cylinder identities unchanged (`2.05e-12` / `6.11e-11`).

- [ ] **Step 6: commit**

  `git commit -m "fix(brep): share one cut payload across the faces of a cut edge"`.

## Task 3: per-vertex uv in the trimmed mesher (watertight cone results)

**Files:**
- Modify: `include/geom/brep/tessellate.hpp` (`tessellate_refine_trimmed_edges`, the generic fallback in `tessellate_trimmed_face`).
- Test: `tests/unit/tessellate_trimmed_test.cpp` (regain the positive slanted-trim case), `tests/unit/boolean_nurbs_cone_test.cpp` (watertight assertion replaces the refusal pin).

**Interfaces:**
- Consumes: the trimmed uv polygon and the face's `FaceUvProjection`; nothing new public.
- Produces: watertight trimmed meshes for non-rectilinear trims; the rectilinear path unchanged.

- [ ] **Step 1: re-add the positive slanted-trim test (RED)**

  In `tests/unit/tessellate_trimmed_test.cpp`, add `TEST_CASE("trimmed tessellation: a slanted trim is meshed by the generic domain path")` for deflections `{1e-2, 1e-3}`: `REQUIRE_MESSAGE(mesh.has_value(), mesh.error().message)`, watertight, every vertex within `1e-6` of the cylinder or the slanted plane, and `|mesh_volume - exact| <= 2*deflection*exact`. Run `--test-case="trimmed tessellation:*"` and record the RED (currently `has_value()` fails with the refinement-budget message).

- [ ] **Step 2: carry uv through the refinement**

  In `tessellate_refine_trimmed_edges`, stop re-projecting the split point from the chord midpoint: keep a uv per vertex (the ring vertices' uv are already known at loop build). When splitting an edge, compute the midpoint uv, insert the surface point at that uv, and store it; the sag stays `|chord_middle - midpoint_point|`. The constrained boundary edges must stay constrained (the refinement must not split them, or must split both neighbours if it does).

- [ ] **Step 3: pre-subdivide the generic domain**

  When the fallback triangulation is used (non-rectilinear), insert interior grid points at a spacing derived from the deflection and the face's uv extent (or split triangles whose uv area exceeds the spacing), so the sag contract is met without relying on boundary edge splits. Keep `kTrimmedMaxTriangles`.

- [ ] **Step 4: run the lanes**

  Rebuild `build-rel` `geom_tests`; run `--test-case="trimmed tessellation:*"` (all 15 cases, including the strip controls) and then the cone lane.

  Expected: trimmed lane green; cone "intersects" now meshes watertight (3 faces / 25 edges, `mesh_of` succeeds), volume within `2*deflection` of the B-rep volume; identities `<= 1e-9` still hold. Update the cone test: replace the refusal pin with `CHECK(watertight(mesh_of(result.value().brep)))` and a mesh-volume agreement.

- [ ] **Step 5: commit**

  `git commit -m "fix(brep): mesh non-rectilinear trims with per-vertex uv"`.

## Task 4: the 1e-4 window, bench, docs, ledger, Release gate

**Files:**
- Modify (only if the diagnosis succeeds): `include/geom/brep/boolean_solid_curved.hpp` (the self-contact / welded-edge thresholds), `tests/unit/boolean_nurbs_cone_test.cpp` (sweep list), `docs/adr/0048-nurbs-section-boundaries.md`, `docs/benchmarks/m4d5-nurbs-booleans.md`, `docs/architecture/geometry-library-architecture.md` (the M4d-5d paragraph).
- Test: the full Release suite.

**Interfaces:**
- Consumes: nothing new.
- Produces: the final cone lane (watertight, `1e-9` identities), the measured window, refreshed bench numbers, the M4d-5d docs.

- [ ] **Step 1: diagnose the 1e-4 refusal**

  Run the probe at `1e-4` with the refined trace (Task 2) and the mesher (Task 3) in place. If the three operations now succeed, go to Step 2. If not, instrument `assemble_curved_solid`'s self-contact check (`result touches itself along an edge`) to print the pair, the gap and the tolerance band, and compare with the cone chart's scale. Decide: a scale-aware threshold fix, or a recorded narrowed window.

- [ ] **Step 2: update the sweep**

  If `1e-4` works: assert it in the cone test's sweep case and delete the refusal pin. If not: update the driver comment and ADR-0048 to say the cone window is `{1e-5}` here, with the measured reason, and keep the refusal pin (mark it as the recorded window).

- [ ] **Step 3: refresh the bench and docs**

  Rebuild `%TEMP%...` none; build `build-bench` `geom_bench_m4d5`, run it, append the M4d-5d numbers to `docs/benchmarks/m4d5-nurbs-booleans.md`, update the architecture `§8.7`/`§16.4` entries and ADR-0048 if the window or the tessellation statement changes.

- [ ] **Step 4: full Release gate**

  `cmake --build build-rel --config Release --target geom_tests` then `.\build-rel\tests\Release\geom_tests.exe`; expect `1,330` cases (1,329 + the new slanted-trim positive) with `0 failed`.

- [ ] **Step 5: ledger handoff and commit**

  Append the M4d-5d section to the ledger (numbers, rejected experiments, leftover risks) and commit `docs(brep): record the cone-cut residual work (M4d-5d)` and `perf(brep): refresh the M4d-5 bench rows` as appropriate.

## Results

**Executed 2026-12-06, closed with a verdict instead of a fix.**

- Commits: `6928697` (design + plan), `ee862c0` (ledger diagnosis, Task 2 re-target), `99d4317` (design D4 + Task 2 outcome).
- Task 1/2 verdict: the identity residual is not trace sampling. Refining the trace from 22 to 80958 points (38908 curve points) moved the volumes by ~3.5e-05 and left the identity at `-6.387e-06` relative (union identity `-8.111e-05` absolute); reader tolerance `{1e-5, 1e-6, 1e-7}` is byte-identical; `pcurve_tolerance = tolerance/8` changes nothing. The wall's uv polygons are exactly complementary (`|uv_area| 0.117490214288` in both bodies), so the residual sits in the fragment ring construction at the cone chart's seam. Design D4 lowered the identity pins to `1e-5` accordingly (the M4d-5c pins stay), and D1's own stop rule fired.
- Real bug found: `curved_boolean_chain_curve` closes open cut pieces (its wrap segment appends `chain[0]`), so a payload's domain end sits one trace chord from the loop's end (`enderr = 3.019e-03`) and `split_solid_heal_fragment_curves` rejects every run - the wall's cut edges keep 4-point polylines. Fix written, measured (no identity change), reverted; it belongs to the seam work.
- Task 3 (mesher): deferred. Measured in M4d-5c: the generic trimmed path converges for slanted plane trims (15/15 trimmed cases) but not for the cone-cut teardrop wall (budget exhaustion, then the 2M cap) because the ear-clipped start fans into slivers from the cusp; a convergent mesher needs a design pass.
- Task 4 window: `1e-4` is not the weld slack (`weld = max(64*tolerance, 1e-9*scale) = 6.4e-3` there vs ~2.5e-05 trace sag); it is a topological non-manifold trace, so the window stays `{1e-5}` (ADR-0048 and the driver comment already say so).
- Gate: the tree has no code change since the M4d-5c gate (`877d479`, 1,329/1,329 cases; the M4d-5d commits are docs only), so that gate result still describes this tree.