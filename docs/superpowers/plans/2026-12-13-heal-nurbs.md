# M4e: `heal_brep` accepts NURBS carriers — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make `heal_brep` heal, weld and rebuild pcurves for solids whose faces are `NurbsSurface` and whose edges are `NurbsCurve`, with no change to the analytic paths.

**Architecture:** Separate numerical kernels (nearest point on a NURBS surface/curve, sub-domain curve segment) live in new headers. `heal.hpp` gets NURBS branches in its nine carrier-dispatching helpers, two way of coincidence (exact structure plus path confirmation), and the two refusal gates become acceptance gates with one explicit remaining limitation (pcurve u-domain ≤ pi).

**Tech Stack:** C++20 header-only, MSVC 2022 Release, doctest, CMake. No new dependencies.

**Spec:** `docs/superpowers/specs/2026-12-13-heal-nurbs-design.md` (revision 2).

## Global Constraints

- Header-only; every new header starts with `#pragma once` and lives under `include/geom/`.
- No new third-party dependency. Tests are doctest; repo files keep CRLF line endings.
- `HealOptions`, `HealReport`, `HealIssue` keep their public shape; the analytic behaviour must stay bit-identical.
- Relative tolerances are relative to `heal_surface_scale` (floored at 1.0 for NURBS). Knot vectors are compared bitwise, never to a length tolerance.
- Errors: `Result<T>` with `Error{code, "heal_brep: ...", entity, 0}`; the entity index per site is face index at the surface gate, surface index inside it, 0 at the curve gate.
- Fast test loop (not a repo change): `cl /nologo /std:c++20 /O1 /EHsc /Iinclude /Ibuild\_deps\doctest-src /Itests tests\unit\<test>.cpp tests\support\test_main.cpp /Fe:%TEMP%\probe.exe` then `%TEMP%\probe.exe`. Full builds (`cmake --build build-rel --config Release --target geom_tests`) take ~27 minutes because every change touches headers; run them once per wave boundary, not per step.
- Commits: `feat(surfaces):`, `feat(curves):`, `feat(brep):`, `test(...)`, `docs(...)` as the subject prefix.

## Review Focus

1. A NURBS face whose `u` domain exceeds pi: heal must reject it explicitly with its own message and face index, not fail inside the pcurve projection.
2. A point far from a NURBS patch: the nearest-point kernel must return a large finite distance (never an error), because every residual guard treats "not certified" as distance infinity and would otherwise report the wrong failure.
3. A NURBS edge over a strict sub-range of its carrier: the curve residual must measure the range `[edge.t0, edge.t1]`, not the whole carrier, or a point on the carrier outside the edge passes.
4. A straight NURBS edge (degree 1, two control points) that needs new pcurves: it must keep a two-point pcurve.
5. Two NURBS charts that agree on a 5x5 grid but differ between samples: coincidence must say "not coincident".

## File Structure

| File | Responsibility |
|---|---|
| `include/geom/surfaces/nurbs_distance.hpp` (new) | nearest point on a NURBS surface |
| `include/geom/curves/nurbs_distance.hpp` (new) | nearest point on a NURBS curve over a range |
| `include/geom/curves/nurbs_curve_segment.hpp` (new) | restrict a NURBS curve to `[t0,t1]`; reversed form |
| `include/geom/brep/heal.hpp` (modify) | NURBS branches in the nine helpers, two coincidence layers, gates |
| `tests/unit/nurbs_distance_test.cpp` (new) | surface kernel |
| `tests/unit/nurbs_curve_distance_test.cpp` (new) | curve kernel |
| `tests/unit/nurbs_curve_segment_test.cpp` (new) | segment utility |
| `tests/unit/nurbs_coincide_test.cpp` (new) | coincidence layers |
| `tests/unit/nurbs_heal_helpers_test.cpp` (new) | detail-level heal helpers on hand-built breps |
| `tests/unit/nurbs_heal_test.cpp` (new) | end-to-end healing, pins, torn shell |
| `tests/unit/nurbs_assemble_test.cpp`, `tests/unit/brep_heal_test.cpp`, `tests/unit/brep_heal_curved_test.cpp` (modify) | flips and rails |

---

### Task 1: Nearest point on a NURBS surface

**Files:**
- Create: `include/geom/surfaces/nurbs_distance.hpp`
- Create: `tests/unit/nurbs_distance_test.cpp`

**Interfaces:**
- Consumes: `NurbsSurface` (`include/geom/surfaces/nurbs_surface.hpp:37-110`: `eval`, `du`, `dv`, `domain_u`, `domain_v`, `knots_u`, `knots_v`, `control`, `weight`, `is_valid`), `Point2d`, `Point3d`.
- Produces: `struct geom::NurbsNearestPoint { Point2d uv; double distance; };` and `geom::Result<NurbsNearestPoint> geom::nurbs_surface_nearest_point(const NurbsSurface& surface, const Point3d& point);`

- [ ] **Step 1: Write the failing tests.** In `tests/unit/nurbs_distance_test.cpp`: a bilinear unit patch in `z = 0`; the nearest point of `(0.25, 0.75, 2.0)` is `(0.25, 0.75)` at distance 2.0; of `(1e6, 1e6, 0)` is `(1.0, 1.0)` at distance `hypot(1e6-1, 1e6-1)` within 1e-6; of a boundary point `(-1, 0.5, 0)` has `uv[0] == 0.0`; of a point exactly on the patch is 0 within 1e-12; a surface with a non-finite control point makes the result an error with `Errc::invalid_argument`.
- [ ] **Step 2: Compile the probe and confirm it fails** (the function does not exist).
- [ ] **Step 3: Implement the kernel.** 5x5 grid seed, damped Gauss-Newton on `|S(p)-point|^2` clamped to the domain with the projection kernel's boundary freeze (`include/geom/surfaces/nurbs_projection.hpp:98-99`), stop when the distance changes by less than `1e-14 * max(1.0, |control|_max)` or the step is below `1e-12 * span` while still improving; retry from an 8x8 grid and the knot midpoints when stalled; always return the best iterate. Errors only on invalid input.
- [ ] **Step 4: Run the probe tests; PASS.**
- [ ] **Step 5: Commit** `feat(surfaces): add the nearest-point kernel for a NURBS patch`.

---

### Task 2: Nearest point on a NURBS curve over a range

**Files:**
- Create: `include/geom/curves/nurbs_distance.hpp`
- Create: `tests/unit/nurbs_curve_distance_test.cpp`

**Interfaces:**
- Consumes: `NurbsCurve` (`include/geom/curves/nurbs_curve.hpp:80-158`: `eval`, `derivative`, `domain`, `knots`, `control`, `weights`).
- Produces: `struct geom::NurbsNearestParameter { double t; double distance; };` and `Result<NurbsNearestParameter> geom::nurbs_curve_nearest_point(const NurbsCurve& curve, const Point3d& point, double t0, double t1);` — the 2-argument overload defaults to `[domain.lo, domain.hi]`.

- [ ] **Step 1: Write the failing tests.** A degree-1 curve from `(0,0,0)` to `(2,0,0)`: nearest point of `(0.5, 3, 0)` is `t = 0.25` at distance 3; of `(-5, 0, 0)` is `t = 0.0` at distance 5; of `(5, 0, 0)` is `t = 1.0`; over the range `[0.25, 0.75]` the point `(0, 0, 0)` returns `t = 0.25` at distance 0.5; a non-finite point errors.
- [ ] **Step 2: Compile the probe, confirm FAIL.**
- [ ] **Step 3: Implement** one seed per knot span of `[t0,t1]` (cap 65), the same damped Newton and the same distance-based stopping rule as Task 1; clamp to `[t0,t1]`.
- [ ] **Step 4: Probe tests PASS.**
- [ ] **Step 5: Commit** `feat(curves): add the nearest-point kernel for a NURBS curve`.

---

### Task 3: Sub-domain segment and reversal

**Files:**
- Create: `include/geom/curves/nurbs_curve_segment.hpp`
- Create: `tests/unit/nurbs_curve_segment_test.cpp`

**Interfaces:**
- Consumes: `NurbsCurve`, `nurbs_curve_nearest_point` is not needed here.
- Produces: `Result<NurbsCurve> geom::nurbs_curve_segment(const NurbsCurve& curve, double t0, double t1);` and `Result<NurbsCurve> geom::nurbs_curve_segment_reversed(const NurbsCurve& curve, double t0, double t1);`

- [ ] **Step 1: Write the failing tests.** A quadratic curve; `segment(full domain)` returns the same curve's evaluations at 11 samples (1e-14); `segment(0.25, 0.75)` matches `curve.eval(0.25 + 0.5 s)` for `s in [0,1]` at 11 samples, and its knot count equals the original's interior-count logic; `segment_reversed` matches `curve.eval(0.25 + 0.75 - t)` and its tangents are negated; `t0 > t1` returns `Errc::invalid_argument`; `t0 == domain.lo` and `t1 == domain.hi` each work without extra insertion.
- [ ] **Step 2: Compile the probe, confirm FAIL.**
- [ ] **Step 3: Implement** Boehm insertion on the 4D homogeneous points `(w*x, w*y, w*z, w)` with `r = max(0, p - s)` insertions per end, then extract the `[t0,t1]` control block (domain `[t0,t1]`); full-domain short-circuit; reversal maps knots `k -> t0 + t1 - k` and reverses points and weights.
- [ ] **Step 4: Probe tests PASS.**
- [ ] **Step 5: Commit** `feat(curves): add NURBS sub-domain segment and reversal`.

---

### Task 4: Coincidence for two NURBS carriers

**Files:**
- Modify: `include/geom/brep/heal.hpp` (`heal_surfaces_coincide` at `:961-1020`, planner pair loop at `:1708-1732`, includes at the top)
- Create: `tests/unit/nurbs_coincide_test.cpp`

**Interfaces:**
- Consumes: Task 1 and Task 2 kernels.
- Produces: the existing `bool geom::detail::heal_surfaces_coincide(const SurfaceGeometry&, const SurfaceGeometry&, double tolerance)` gains a NURBS branch; new `bool geom::detail::heal_surfaces_coincide_along(const SurfaceGeometry& a, const SurfaceGeometry& b, const std::vector<Point3d>& path, double tolerance);`

- [ ] **Step 1: Write the failing tests.** Identical bilinear patches coincide; the same patch re-parameterised by inserting one knot (bitwise-equal control net evaluations) coincides; a translated copy does not; NURBS vs `Cylinder3` does not; `coincide_along` with a path point lying on exactly one carrier returns false.
- [ ] **Step 2: Compile the probe, confirm FAIL.**
- [ ] **Step 3: Implement** layer 1 (degrees equal, bitwise-equal knots, control counts equal, points and weights within `tolerance`) and layer 2 (`coincide_along`: every path point's nearest-point distance to both carriers ≤ tolerance, kernel error ⇒ false). Wire the planner: carriers are shared only when layer 1 holds **and** layer 2 holds on the pair's rim path.
- [ ] **Step 4: Probe tests PASS**; the analytic coincidence tests still pass in the probe TU (include them or re-run `brep_heal_test.cpp` subset at the wave build).
- [ ] **Step 5: Commit** `feat(brep): decide NURBS carrier coincidence by structure and weld path`.

---

### Task 5: The heal helpers

**Files:**
- Modify: `include/geom/brep/heal.hpp`: `heal_surface_scale` `:930-955`, `heal_surface_residual` `:1024-1054`, `heal_curve_residual` `:1058-1072`, `heal_edge_lies_on_surface` `:1077-1099`, `heal_coedge_path` `:1106-1153`, `heal_is_singular_sample` `:1157-1172`, `heal_reverse_curve` `:1179-1206`, `run.curved` `:1286-1289`, `adjacent_face_is_planar` `:372-382` (documentation), includes at the top
- Create: `tests/unit/nurbs_heal_helpers_test.cpp`

**Interfaces:**
- Produces: `heal_surface_scale` NURBS = `max(1.0, max |control|)`; `heal_surface_residual` NURBS branch; `heal_curve_residual(const CurveGeometry&, const Point3d&, double t0, double t1)` plus a 2-argument overload defaulting to the full domain, NURBS branch restricting to the range; `heal_edge_lies_on_surface` NURBS eval branch; `heal_coedge_path` NURBS branch (knot-span sampling x4, clamp `[3,257]`, no 2*pi wrap); `heal_is_singular_sample` NURBS branch (cross-product test on `du`/`dv`); `heal_reverse_curve` NURBS branch calling `nurbs_curve_segment_reversed(edge.t0, edge.t1)`; `run.curved` true for circle or NURBS unless degree 1 with two control points.

- [ ] **Step 1: Write failing detail tests** on hand-built breps (`SolidEditor` + `Brep`): a NURBS face's scale equals its control-net max; a residual of a point 0.5 off a flat NURBS patch is 0.5; the range overload of the curve residual rejects a point on the carrier but outside `[t0,t1]` and accepts a point inside; `heal_coedge_path` on a degree-2 NURBS edge returns ≥ 3 samples whose first and last are the vertex points; `heal_is_singular_sample` is true at a collapsed pole patch and false elsewhere; `heal_reverse_curve` on a sub-range NURBS edge produces a carrier with `eval(t) == original.eval(t0 + t1 - t)` at 5 samples, and a straight NURBS edge keeps a two-point pcurve through `heal_rebuild_face_pcurves` (with `run.curved` false).
- [ ] **Step 2: Compile the probe, confirm FAIL.**
- [ ] **Step 3: Implement the branches** exactly as listed, adding `#include <geom/curves/nurbs_distance.hpp>`, `<geom/curves/nurbs_curve_segment.hpp>`, `<geom/surfaces/nurbs_distance.hpp>`.
- [ ] **Step 4: Probe tests PASS.**
- [ ] **Step 5: Commit** `feat(brep): heal helpers handle NURBS carriers`.

---

### Task 6: Gates, the u-domain rail, the pins and end-to-end healing

**Files:**
- Modify: `include/geom/brep/heal.hpp` (gates `:1523-1531`, `:1562-1568`; pre-check loop in the same pre-pass)
- Modify: `tests/unit/nurbs_assemble_test.cpp:93`, `tests/unit/brep_heal_test.cpp:1052`, `:1326`, `:1339`, `tests/unit/brep_heal_curved_test.cpp:255`, `:306`
- Create: `tests/unit/nurbs_heal_test.cpp`

**Interfaces:**
- Consumes: Tasks 4 and 5.
- Produces: `heal_brep` accepting NURBS carriers, and the explicit `"heal_brep: NURBS patch u domain must be at most pi"` rail.

- [ ] **Step 1: Write the failing tests.** The six pins flip as specified in the spec's Tests section (closed NURBS box no-op; closed NURBS-bottom cube no-op; invalid NURBS surface rail with `"heal_brep: surface is invalid"`; torn planar solid with NURBS edges heals; `brep_heal_curved_test.cpp:255`/`:306` no-op success with the refusal constants deleted). New `nurbs_heal_test.cpp`: no-op `fixture_bilinear_box()`; `rounded_square_prism` heal keeps mass within 1e-9 and `validate_topology` clean; a hand-built torn NURBS shell (two faces of one NURBS box, one corner apart by 1e-7) heals with `sewn_edges > 0`, no open edges, and volume equal to the closed box within 1e-6.
- [ ] **Step 2: Compile the probe, confirm FAIL.**
- [ ] **Step 3: Flip the gates** to accept; add the u-domain pre-check with the face index; delete the dead message constants.
- [ ] **Step 4: Probe tests PASS.**
- [ ] **Step 5: Commit** `feat(brep): heal_brep accepts NURBS carriers`.

---

### Task 7: Documentation and whole-branch verification

**Files:**
- Modify: `docs/superpowers/specs/2026-12-13-heal-nurbs-design.md` (status line to "implemented")
- Modify: `.superpowers/sdd/m4d7-non-simple-trim-rings/progress.md` (new dated section), `D:\ai_geometry\HANDOFF.md`, `D:\ai_geometry\PROJECT_STATUS.md`
- No code change.

- [ ] **Step 1: Full build** `cmake --build build-rel --config Release --target geom_tests -j 4` (both variants as the repo does), expect `0` warnings.
- [ ] **Step 2: Curved lanes** (all argv list) expect 0 failed, then the full suite (`--test-case-exclude=*benchmark*`) expect 0 failed.
- [ ] **Step 3: Update the docs** with the measured numbers, the six flipped pins, and the u-domain limitation; keep CRLF.
- [ ] **Step 4: Rebuild once after the docs-only edit is not needed (docs do not affect the binary); verify `git status` shows only the intended files.**
- [ ] **Step 5: Commit** `docs: record M4e NURBS heal support`.

## Self-review notes

- Spec coverage: D1→Task 6, D2/D4/D6/D8/D9/D11→Task 5, D3→Tasks 1-2, D5→Task 4, D7→Task 3, D10→Task 6.
- Every Review Focus line has a test in the owning task: (1) Task 6 pre-check rail, (2) Task 1 far-point test, (3) Task 5 range test, (4) Task 5 two-point pcurve test, (5) Task 4 `coincide_along` test.
