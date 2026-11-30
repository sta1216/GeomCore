# M4d-4 — NURBS Section Boundaries Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use subagent-driven-development
> (recommended) or executing-plans to implement this plan task-by-task. Steps
> use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Let a `CurvedProfile2d` section be bounded by NURBS curves, and add
prism and linear-loft generators that build exact NURBS-bounded solids over it.

**Architecture:** Extend `ProfileSegment` with a `NurbsCurve` kind; the prism
wall over a NURBS segment is the tensor-product surface `C(u) + v·h·n`, so the
existing M4d-3 pipeline (assembly, tessellation, volume, mass) works once the
assembler can sample and compare NURBS edges.

**Tech Stack:** C++20, header-only `geom` library, doctest, CMake, MSVC
`/W4 /WX` and GCC/Clang `-Wall -Wextra -Wconversion -Wshadow -Wpedantic -Werror`.

**Spec:** `docs/superpowers/specs/2026-11-30-m4d4-nurbs-section-boundaries-design.md`

## Global Constraints

- Header-only; every new header includes what it uses and compiles standalone
  under both warning sets above.
- Branch `sdd/m4d4`, cut from `master` at `2245230`.
- Wall patches renormalise the curve's knots affinely to `[0,1]`.
- A loft requires matching segment kind, degree, knots and per-control weights.
- Clockwise sections are normalised with `NurbsCurve::reversed()`, never by
  flipping v.
- Simplicity is certified on a sampled polygon; document that limit.
- Every error is `Errc` plus an exact message from the spec's table.

## Review Focus

- A NURBS segment whose `start`/`end` disagree with the curve by more than
  `1e-9 * extent`: must be rejected, not silently re-anchored.
- A curve whose parameter domain is wider than pi (`[0,10]`): must assemble
  (u renormalised), not fail downstream with `NURBS patch u domain must be at
  most pi`.
- A clockwise NURBS loop: volume must come out positive, not negative.
- A loft between sections with unequal weights: must be rejected, not blended.
- A cap edge that the assembler samples as a chord: the wall boundary must
  follow the curve (pin with a mid-edge sample distance).

---

### Task 1: `NurbsCurve` accessors, section type, area

**Files:**
- Modify: `include/geom/curves/nurbs_curve.hpp`
- Modify: `include/geom/cgeom/curved_profile2.hpp`
- Test: `tests/unit/curved_profile_test.cpp` (extend)
- Test: `tests/unit/nurbs_curve_test.cpp` (extend)

**Interfaces:**
- Produces: `NurbsCurve()` (empty, `is_valid() == false`);
  `const std::vector<double>& knots() const`, `const std::vector<Point3d>&
  control_points() const`, `const std::vector<double>& weights() const`,
  `NurbsCurve reversed() const`;
  `struct ProfileSegment { ...; bool is_nurbs = false; NurbsCurve curve; };`
  `validate_curved_profile` accepts NURBS segments; `curved_profile_area`
  integrates them.

- [x] **Step 1: Write the failing tests**

In `tests/unit/nurbs_curve_test.cpp`, add `nurbs curve: default is invalid`
(`NurbsCurve c; CHECK_FALSE(c.is_valid());`), `nurbs curve: reversal keeps the
geometry` (for the half-circle fixture: `rev.eval(rev.domain().first)` equals
`c.eval(c.domain().second)` within `1e-12`), and `nurbs curve: accessors expose
the net` (knots size, control count and weights size consistent).

In `tests/unit/curved_profile_test.cpp`, add
`curved_profile: a nurbs segment is valid` (a closed stadium built from two
quarter arcs and two cubic spline chords validates with `ok`),
`curved_profile: a nurbs stadium matches the arc area` (the same outline built
entirely from arcs versus splines: areas equal within `1e-9` relative),
`curved_profile: a nurbs segment must match its endpoints` (`degenerate`,
`"curved_profile: section curve does not match its endpoints"`) and
`curved_profile: an invalid nurbs segment is rejected` (`degenerate`,
`"curved_profile: section curve is not a valid NURBS curve"`).

- [x] **Step 2: Run them and watch them fail**

Run: `.\build\tests\Debug\geom_tests.exe --test-case="*nurbs curve*,*nurbs segment*,*nurbs stadium*"`
Expected: build error `C2039: 'knots': is not a member of 'geom::v1::NurbsCurve'`,
then after the type edits the endpoint and invalid-curve cases fail with
`CHECK( ... ) is NOT correct!`.

- [x] **Step 3: Implement**

`NurbsCurve`: add a default constructor that leaves the curve invalid, the three
accessors, and `reversed()` (reverse knots via `k_high + k_low - k`, reverse the
control net and ``weights``; keep degree).

`curved_profile2.hpp`: extend `ProfileSegment` with `is_nurbs`/`curve`; in
`validate_curved_profile` check, for a NURBS segment, `curve.is_valid()`, degree
>= 1, and `|curve.eval(t0) - start|` and `|curve.eval(t1) - end|` within
`1e-9 * extent`; in `curved_profile_area` add the term
`∫ (x·y' - y·x') dt` per NURBS segment by composite Gauss-Legendre (7 points per
knot span, split until `1e-13` relative agreement or 12 levels).

- [x] **Step 4: Run the tests, then the profile lane**

Run: `*nurbs curve*,*curved_profile*` -> all pass; `*curved_profile*` stays at
its previous count plus 4.

- [x] **Step 5: Commit**

`feat(cgeom): accept NURBS-curve section boundaries`

---

### Task 2: assembler — NURBS edges, equality, sampling

**Files:**
- Modify: `include/geom/brep/assemble_curved.hpp`
- Test: `tests/unit/nurbs_assemble_test.cpp` (extend)

**Interfaces:**
- Consumes: `NurbsCurve::knots()/control_points()/weights()`, `domain()`.
- Produces: `assemble_curved_detail::assemble_curved_same_curve(const
  NurbsCurve&, const NurbsCurve&, double tolerance) -> bool`;
  `assemble_curved_detail::assemble_curved_sample_curve(const NurbsCurve&,
  double t0, double t1, double tolerance) -> std::vector<Point3d>`.

- [x] **Step 1: Write the failing tests**

In `tests/unit/nurbs_assemble_test.cpp`, add
`nurbs assemble: a NURBS-curve wall edge keeps its curve` (build a one-wall
solid from a NURBS-boundary fixture: the assembled brep has one `NurbsCurve` in
its edge curves, and `face_uv_edge_samples` of that edge contains a point within
`tolerance` of the curve's midpoint) and
`nurbs assemble: mismatched NURBS edges are rejected`
(`Errc::invalid_topology`, `"assemble_curved_solid: shared edge curve mismatch"`).

- [x] **Step 2: Run and watch them fail**

Run: `--test-case="*NURBS-curve wall*"`.
Expected: FAIL — the edge curve is a polyline (two endpoints), so the midpoint
sample is a chord point, and the mismatch case does not reach that message.

- [x] **Step 3: Implement**

Step 4 (`:793-835`): when a piece's slot carries a NURBS curve, add
`CurveGeometry{NurbsCurve}` and set `t0 = domain().first`, `t1 = domain().second`.
Shared-edge comparison where `assemble_curved_same_circle` is used: for two
NURBS slots compare degree, knot vectors, control points and weights within
`tolerance` through `assemble_curved_same_curve`.
Step 6 (`:858-876`): add the `sample_curve` branch — per knot span, insert span
ends plus interior points by chord-height refinement, at least `degree + 1` per
span, at most 4096 per coedge.

- [x] **Step 4: Run the lane**

Run: `--test-case="*nurbs assemble*,*assemble*"` -> all pass.

- [x] **Step 5: Commit**

`feat(brep): sample NURBS curve edges when assembling`

---

### Task 3: generators — `extrude_curved_profile`, `loft_curved_sections`

**Files:**
- Create: `include/geom/brep/curved_section.hpp`
- Test: `tests/unit/nurbs_profile_prism_test.cpp` (new)
- Test: `tests/unit/nurbs_profile_loft_test.cpp` (new)
- Modify: `tests/CMakeLists.txt`

**Interfaces:**
- Consumes: `validate_curved_profile`, `curved_profile_area`,
  `assemble_curved_solid`, `detail::assemble_curved_same_curve`.
- Produces: `Result<Brep> extrude_curved_profile(const Plane3&, const
  CurvedProfile2d&, double height, double tolerance)`;
  `Result<Brep> loft_curved_sections(const Plane3&, const CurvedProfile2d&,
  const Plane3&, const CurvedProfile2d&, double tolerance)`;
  `detail::curved_section_wall_patch(const ProfileSegment&, const Plane3&,
  double z0, double z1) -> NurbsSurface`.

- [x] **Step 1: Write the failing tests**

`nurbs_profile_prism_test.cpp`: `nurbs profile prism: a spline teardrop keeps
its volume` (volume equals `curved_profile_area(profile) * height` within
`1e-9` relative, `validate_topology().ok()`), `nurbs profile prism: a spline
notch assembles` (eight wall faces), `nurbs profile prism: is deterministic`
(two runs: equal counts and volume), `nurbs profile prism: rejects a
self-intersecting section` (`degenerate`, `"curved_profile: section is not a
simple loop"`).

`nurbs_profile_loft_test.cpp`: `nurbs profile loft: two spline sections keep
their volume` (against `mass_properties` at `1e-9` and a faceted estimate at
`1e-6`), `nurbs profile loft: rejects mismatched weights` (`unsupported`,
`"loft_curved_sections: section structures must match"`), `nurbs profile loft:
rejects non-parallel planes` (`unsupported`, `"loft_curved_sections: section
planes must be parallel and co-directed"`).

- [x] **Step 2: Run and watch them fail**

Expected: `C1083: Cannot open include file: 'geom/brep/curved_section.hpp'`.

- [x] **Step 3: Implement**

`curved_section_wall_patch`: build the tensor-product patch (u: curve degree,
accessors, knots scaled to `[0,1]`; v: degree 1, `{0,0,1,1}`, rows at `z0`/`z1`;
weights on both rows).
`extrude_curved_profile`: validate tolerance/height/plane; `validate_curved_profile`;
sample-certify the loop (simple polygon, >= 3 distinct points); normalise windings
(reverse NURBS segments with `reversed()`, swap start/end); one wall patch per
segment; two planar caps carrying the caller's curves as edges; `assemble_curved_solid`.
`loft_curved_sections`: tolerance; both frames; parallel co-directed; distinct;
equal segment counts and kinds; per-segment degree/knots/weights equal; two
`SectionFrame`s from the start plane; rows `C0`/`C1` per segment; caps from both
sections; assembly.

- [x] **Step 4: Run the lanes**

`*nurbs profile*` -> all pass; `*nurbs*,*curved_profile*,*volume*` unchanged
counts plus the new cases.

- [x] **Step 5: Commit**

`feat(brep): extrude and loft NURBS-curve sections`

---

### Task 4: docs, benchmark, gate

**Files:**
- Create: `bench/bench_m4d4.cpp`
- Create: `docs/adr/0048-nurbs-section-boundaries.md`
- Create: `docs/benchmarks/m4d4-nurbs-sections.md`
- Modify: `CMakeLists.txt`, `.github/workflows/ci.yml`,
  `docs/architecture/geometry-library-architecture.md`,
  `docs/superpowers/plans/2026-11-30-m4d4-nurbs-section-boundaries.md`

- [x] **Step 1: Benchmark** — a spline teardrop prism: assemble, tessellate and
  volume medians over five samples, analytic volume cross-check, exit 2 on
  mismatch; `geom_bench_m4d4` target and CI step `tee bench-m4d4.txt`.
- [x] **Step 2: ADR-0048** — context, decision, rejection table (spec's table
  verbatim), alternatives rejected (separate profile type, conic conversion,
  fitted loft), known limits (sampled certificate, no booleans, weights must
  match), consequences.
- [x] **Step 3: Benchmark doc** — header bullets, workload, results, test
  evidence, reproduce.
- [x] **Step 4: Architecture** — §8.7 and §16.4 paragraphs.
- [x] **Step 5: Full Release gate** — record cases/assertions verbatim; update
  the plan's Results table, the ledger and the task report.
- [x] **Step 6: Commit** `docs(brep): record the NURBS section contract and
  benchmark`

## Self-Review

- Spec coverage: section type + area (Task 1), assembler edge/sampling/equality
  (Task 2), both generators and the certificates (Task 3), docs and gate
  (Task 4). The spec's "what is left to the builder" items are decisions inside
  Tasks 2 and 3.
- Type consistency: `SectionFrame` is not reused (the generators use
  `NurbsSurface` rows directly); `curved_section_wall_patch` is the only new
  helper name referenced twice.
- Review Focus: each line has a test — endpoint mismatch (Task 1), wide domain
  (Task 3 prism with `[0,10]` knots), clockwise loop (Task 3 prism normalises),
  unequal loft weights (Task 3 loft), chord sampling (Task 2 midpoint test).

## Results

| Task | Commit | Evidence |
| --- | --- | --- |
| 1 | `2ffa393` | `*curved_profile*,*nurbs curve*` 11 cases / 26 assertions, exit 0 |
| 2 | `936ec88`, `28a8172`, `2bdad94` | `*nurbs edge solid*` 5 cases / 43 assertions; `*nurbs*` 63 / 655, exit 0 |
| 3 | `e924880`, `d5dc05b`, `8663780` | `*nurbs profile*` 13 cases / 69 assertions (68 s); `*nurbs*,*curved_profile*,*volume*` 110 / 1,540 (174 s), exit 0 |
| 4 | this commit | Release bench: assemble `496.688/517.247/675.160 ms`, volume `1,425.958/1,477.206/1,868.691 ms`, `12.698388638812` vs `12.698388980385` (`2.7e-8`); full Release gate 1,296 cases / 686,369 assertions, 0 failed, 0 skipped, exit 0 (827.7 s) |
