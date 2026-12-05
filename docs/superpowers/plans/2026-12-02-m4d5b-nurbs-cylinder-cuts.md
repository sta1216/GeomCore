# M4d-5b - NURBS-walled operands cut by cylinder operands: implementation plan

Design: `docs/superpowers/specs/2026-12-02-m4d5b-nurbs-cylinder-cuts-design.md`
Branch: `sdd/m4d5b`, one branch in the main checkout (no worktree).
Ledger: `.superpowers/sdd/m4d5b-nurbs-cylinder-cuts/progress.md`.

## Global constraints

- PowerShell only. The executing-plans helper scripts are bash and are hand-substituted.
- Header-only C++20; Debug lane build `cmake --build build --config Debug --target geom_tests`
  then `.\build\tests\Debug\geom_tests.exe --test-case="..."`.
- Full Release gate before merge: `cmake --build build --config Release --target geom_tests`
  then `.\build\tests\Release\geom_tests.exe`.
- Tolerances: `kTolerance = 1e-5` for the main cases, sweep `{1e-4, 1e-5}`, volume
  reference `max(1e-6, tolerance)`, lattice reference `1e-3` relative.
- Commit style: `test(brep): ...`, `feat(brep): ...`, `fix(brep): ...`, `docs(brep): ...`.
- Ledger appends: `[System.IO.File]::AppendAllText(path, text, [System.Text.UTF8Encoding]::new($false))`.
  Never rewrite Markdown with `Get-Content | Set-Content`.
- Every task leaves the tree compiling; the lane must be run before each commit.

## Task 1: diagnostic - confirm H1 before writing any fix

Purpose: the design ranks "cut chains ending on a curved boundary edge are not
split into the adjacent loop" first, but that is a hypothesis. Prove it first.

- [x] **Step 1: reproduce**

  `.\build\tests\Debug\geom_tests.exe --test-case="nurbs boolean:*"` must still be
  green (M4d-5a baseline). Then rebuild the probe
  `$env:TEMP\geom_probe_m4d5b` (`cmd /c build.bat`, vcvars64 Enterprise) and run
  `.\probe.exe 1e-5 cylinder nurbs`; expect
  `boolean_solid_curved: result touches itself along an edge`.

- [x] **Step 2: instrument**

  Temporary prints only, all removed before the task ends:
  - in `curved_boolean_boundary_crossing` (`include/geom/brep/boolean_solid_curved.hpp:985`):
    print `face.id`, the cut segment `p0`/`p1`, whether a crossing was found, and
    the chosen point;
  - in `curved_boolean_chain_curve`: print the chain's first/last uv and 3D points
    and its point count;
  - in `assemble_curved_solid`'s `slot.uses.size() != 2u` branch
    (`include/geom/brep/assemble_curved.hpp:808`): print the edge's `v0`/`v1`,
    `has_nurbs`, and the two faces that use it (if any).

- [x] **Step 3: record findings**

  Append a `Task 1: diagnostic` section to the ledger with: the unpaired edge's
  3D endpoints, the faces that should have used it, whether each crossing point
  was found on a straight chord, an arc span or a NURBS boundary edge, and the
  point counts of the two chains. State whether H1 holds. If it does not, stop
  and revise the design before Task 4.

- [x] **Step 4: revert the prints**

  `git diff` must be empty at the end of this task. No commit.

## Task 2: failing tests

Create `tests/unit/boolean_nurbs_cylinder_test.cpp` and register it in
`tests/CMakeLists.txt` after `unit/boolean_nurbs_plane_test.cpp`.

Helpers (mirror `tests/unit/boolean_nurbs_plane_test.cpp`):
`teardrop()` (the 4-segment profile), `section_prism(tolerance)` =
`extrude_curved_profile(Plane3{{0,0,1},0}, teardrop(), 3.0, tolerance)`,
`cutter()` = `make_cylinder(Point3d{-0.4,-0.4,0.8}, Vec3d{0,0,1}, 0.7, 1.6, 1e-9)`,
`boolean(a, b, op, tolerance)`, `volume_of(brep, tolerance)`,
`lattice_volume(a, b, tolerance)` (deterministic 64^3 midpoint lattice over the
joint bounding box: count points inside both `point_in_tessellation` meshes,
multiply by cell volume), and `relative_gap`.

- [ ] **Step 1: write the failing cases**

  1. `nurbs cylinder boolean: intersects the prism` - intersection, tolerance
     `kTolerance`; expect `validate_topology` ok, `face_count() > 0`,
     `tessellate` ok and watertight, and volume within `1e-3` relative of
     `lattice_volume`.
  2. `... leaves the rest on difference` - difference; volume within `1e-3`
     relative of `prism_volume - intersection_volume`.
  3. `... keeps the union volume` - union; volume within `1e-3` relative of
     `prism + cylinder - intersection`.
  4. `... is deterministic` - two intersection runs: equal face/edge/vertex
     counts and exactly equal volume.
  5. `... survives the tolerance sweep` - `{1e-4, 1e-5}`: both succeed and their
     volumes differ by at most `1e-3` relative.
  6. `... refuses a cone cutter` - `Errc::unsupported`,
     `boolean_solid_curved: cone cutters are deferred to M4d-5c`.
  7. `... refuses a sphere cutter` - `Errc::unsupported`,
     `boolean_solid_curved: sphere cutters are deferred to M4d-5c`.
  8. `... refuses a torus cutter` - `Errc::unsupported`,
     `boolean_solid_curved: torus cutters are deferred to M4d-5c`.
  9. `... keeps cylinder x box exact` - box `[-1.2,-1.2,0]..[1.7,1.2,3]` x
     `cutter()`: 3 faces, 3 edges, volume `pi * 0.7^2 * 1.6` within `1e-12`
     relative.

- [ ] **Step 2: RED**

  `.\build\tests\Debug\geom_tests.exe --test-case="nurbs cylinder boolean:*"` -
  cases 1-5 fail (gate message or the `result touches itself` error), cases 6-8
  fail on the old messages, case 9 passes.

- [ ] **Step 3: commit**

  `git add tests/CMakeLists.txt tests/unit/boolean_nurbs_cylinder_test.cpp` and
  `git commit -m "test(brep): pin NURBS operands against cylinder cutters"`.

## Task 3: cutter scope and messages

- [ ] **Step 1: widen the operand gate**

  In `boolean_solid_curved`'s operand gate (`include/geom/brep/boolean_solid_curved.hpp:2290`):
  NURBS operands are accepted when the other operand has no `NurbsSurface` and
  at most one distinct cutter kind (plane-only or cylinder-only). New helpers
  next to `curved_boolean_operand_is_planar`:
  `inline bool curved_boolean_operand_is_planar(const Brep&, SolidId);`
  (exists) and
  `inline bool curved_boolean_operand_is_planar_or_cylindrical(const Brep&, SolidId);`
  returning false for `Cone3`/`Sphere3`/`Torus3`/`NurbsSurface` faces and true for
  `Plane3`/`Cylinder3`.
  Message becomes `boolean_solid_curved: NURBS operands need a plane or cylinder operand`.

- [ ] **Step 2: explicit cutter refusals**

  Before the pair loop, when the pair is (NURBS operand, other operand):
  - any `Cone3` face in the other operand -> `Errc::unsupported`
    `boolean_solid_curved: cone cutters are deferred to M4d-5c`;
  - any `Sphere3` face -> `... sphere cutters are deferred to M4d-5c`;
  - any `Torus3` face -> `... torus cutters are deferred to M4d-5c`.
  Keep the existing cone/torus pair checks for analytic pairs untouched.

- [ ] **Step 3: update pinned expectations**

  `tests/unit/brep_boolean_curved_test.cpp`: the NURBS QA-corpus row and any test
  that pins `NURBS operands need a plane operand` now expects the new message.
  `grep -n "need a plane operand" tests include docs` and update every hit that
  describes the *message*.

- [ ] **Step 4: run and commit**

  `--test-case="nurbs boolean:*,nurbs cylinder boolean:*"` -> cases 6-8 green,
  cases 1-5 still failing on the geometry. Commit
  `feat(brep): accept cylinder cutters for NURBS operands`.

## Task 4: shared 3D cut chains (D1 - confirmed primary)

Evidence: the Task 1 diagnostic found the whole z = 2.4 arc used once, because the
wall and the cylinder's top disk build that chain independently. Sharing one
degree-one curve per traced cut fixes the pairing.

- [ ] **Step 1: fail first**

  Run cases 1 (intersection), 2 (difference) and 5 (sweep) and record the current
  message (`boolean_solid_curved: result touches itself along an edge` or
  `assemble_curved_solid: edge is used once`).

- [ ] **Step 2: tag each cut with its SSI curve**

  Add `std::size_t chain = 0;` to `FaceCut` (`include/geom/brep/trim_domain.hpp:24`).
  `curved_boolean_push_cut` gains a `std::size_t chain` argument and both clip
  loops pass the index of the `SsiCurve` currently being cut (the per-pair loop
  variable). `split_face_curved` copies the tag onto each fragment's cut run -
  add `std::vector<std::vector<std::size_t>> cut_chains;` to `CurvedFragment`
  (per loop, per loop point, sentinel `kNoChain`), filled wherever `arc_spans`
  is filled.

- [ ] **Step 3: build the payload from the trace**

  Keep `std::vector<NurbsCurve> pair_chains` per face pair: for every `SsiCurve`,
  build one degree-one curve from the trace endpoints
  (`segments[0].a`, then every `segments[i].b`), clamped knots
  `{0,0,1,1,...,n-1,n-1}`, weights 1. Replace the per-face
  `curved_boolean_chain_curve` result for these runs with `pair_chains[chain]`, so
  both faces heal against the same curve object. Keep the per-face uv chain only
  for placing the fragment loop.

- [ ] **Step 4: verify and commit**

  Cases 1-5 green; the analytic subset
  `--test-case="curved boolean: torus*,brep: boolean_solid_curved*"` still green.
  Commit `feat(brep): carry one traced cut curve across both faces`.

## Task 5: curved-edge boundary crossings (D2 - only if still needed)

- [ ] **Step 1: decide from evidence**

  With Task 4 in, rerun the diagnostic print for the remaining failures. If every
  unpaired edge now pairs, mark this task skipped in the ledger with the evidence
  (`no case ends on a curved boundary edge after shared chains`) and continue.
  If a cut still ends on a NURBS boundary edge, implement the step below.

- [ ] **Step 2: crossing on a NURBS boundary edge**

  In `curved_boolean_boundary_crossing` (`boolean_solid_curved.hpp:985`) add the
  NURBS boundary branch: sample the boundary edge's `NurbsCurve` at 64
  parameters, refine the best by 8 bisection rounds, accept when the point is
  within `tolerance` of the cut segment, and build the crossing by evaluating the
  edge curve at that parameter so both adjacent faces get bit-identical
  coordinates.

- [x] **Step 3: verify and commit**

  The remaining cases green; commit
  `feat(brep): close cylinder cuts on NURBS boundary edges`.
## Task 6: sliver policy and sweep

- [x] **Step 1: failing sweep**

  Run case 5: at `1e-4` the failure is expected to be either a sliver fragment or
  a crossing residual; record the exact message.

- [x] **Step 2: sliver policy**

  Before classification, drop a fragment when every loop's `curved_boolean_uv_area`
  is `<= tolerance * tolerance` **and** none of its loop points coincides
  (within `tolerance`) with a point of an already kept fragment; otherwise keep it
  and let assembly decide. `report.dropped` counts the drops.

- [ ] **Step 3: verify and commit**

  Case 5 green at both tolerances; if `1e-4` cannot pass, narrow the documented
  window to `1e-5` and record the deviation in the ledger and the ADR. Commit
  `fix(brep): keep cylinder cuts pair-complete at coarse tolerances`.

## Task 7: bench, docs, ledger, Release gate

- [x] **Step 1: bench**

  `bench/bench_m4d5.cpp`: add a second workload row (prism x cylinder intersection,
  same five samples) and a second print line; keep the volume-lattice-free check
  (volume positive and within `1e-3` of the prism volume, plus determinism).

- [x] **Step 2: docs**

  - `docs/benchmarks/m4d5-nurbs-booleans.md`: M4d-5b update bullet, second table
    row, mechanism paragraph, limits paragraph, refreshed test evidence.
  - `docs/adr/0048-nurbs-section-boundaries.md`: known limits now say cylinders
    are supported and cone/sphere/torus are M4d-5c.
  - `docs/architecture/geometry-library-architecture.md`: append an M4d-5b
    paragraph to section 8.7 and one to section 16.4 (insert after the M4d-5a
    paragraph, which is the *last* occurrence of the M4d-5a marker - check with
    `LastIndexOf`).
  - this plan's Results table.

- [x] **Step 3: Release gate**

  `cmake --build build --config Release --target geom_tests` then
  `.\build\tests\Release\geom_tests.exe`; record cases/assertions verbatim in the
  plan Results row and the ledger.

- [x] **Step 4: commit**

  `git commit -m "docs(brep): record NURBS cylinder-cut booleans"`.

## Results

Landed on `sdd/m4d5b` on 2026-12-05, on top of `3022838`:

| Commit | Scope |
| --- | --- |
| `47b55c5` | reference-free volume (`normal_integral` correction), canonical junction `uv`, NURBS pcurve endpoint re-solve, chord-plus-segment planar arcs |
| `184d84b` | rational-quadratic arc recognition for the planar volume read (`detect_nurbs_arcs`, opt-in) |
| `fad2fc1` | planar pcurves sampled at `tolerance/8` (retuned from `tolerance/64`) |
| `a13b2dd` | Neumaier compensated summation for the flux and the normal integral |
| `1ea2d41` | cleanup (unused uv buffer, call alignment) |

Numbers, all measured (derivation in the sdd ledger):

- cut identity `V(difference) + V(intersection) = V(prism)`: `2.05e-12` relative,
  against the `1e-9` gate and a starting value of `1.50e-08`;
- union identity: `6.11e-11` relative (was `1.22e-08`);
- plane half-prism volume: `2.79e-07` relative (was `-4.41e-06` against `2e-06`);
- QA-16 sphere lens: `5.6e-14` relative (was `1.07e-11` against `1e-12`);
- Release gate: `1,325 cases / 1,325 passed / 0 failed`, `687,954` assertions.

The plane half-prism row used to pass while its own two caps disagreed by
`2.5e-05` in area: the reference-dependent volume carried an `R · eps / 3` term
worth `+2.6e-05` that cancelled the cap chord bias, so the row was green at
`1.48e-06` against a `2e-06` limit. Making the volume reference-free exposed the
real error (`-4.41e-06`); sampling planar pcurves at `tolerance/8` brought it to
`1.26e-07`, and `nurbs cylinder boolean: the prism volume matches the profile
integral` now pins the underlying property (`<= 1e-6` relative against the
analytic profile integral, which the pre-change sampling missed by `2.6e-06`).

Bench (`docs/benchmarks/m4d5-nurbs-booleans.md`): the cylinder row is
`7,925.073 / 8,142.123 / 8,426.226 ms` boolean and `649.338 / 677.311 /
811.390 ms` volume over five samples (five faces, ten edges); the plane row
median is `6,644.853 ms`, 2.1x the M4d-5a figure because of the planar pcurve
density.

Deviations:

- **Task 6 is moot.** No sliver policy was needed:
  `nurbs cylinder boolean:survives the tolerance sweep` sweeps `{1e-4, 1e-5}` and
  passes, and `nurbs boolean:survives every tolerance` passes as well. The `1e-3`
  refusal is already documented as the window floor.
- **Task 7 Step 1 guard.** The bench asserts `0 < volume < section_area * height`
  (a cut cannot exceed the prism) plus determinism, instead of "within `1e-3` of
  the prism volume", because the cylinder row has no closed-form expectation.
- The residual was never the shared cut curve: the sdd ledger had already proven
  the chains bit-identical. It was the divergence reference multiplying the
  trim-domain sliver, then a loop-rotation-dependent arc term, and finally
  floating-point accumulation noise in the quadrature sum.

## Review focus

- The crossing vertex must be shared bit-identically; a tolerance-only match is
  the bug this milestone exists to remove.
- Analytic cylinder pairs (box x cylinder, cylinder x plane) must keep their
  current numbers; the 24-case analytic subset is the guard.
- The lattice reference must be deterministic (fixed sample lattice, no RNG).
- Sliver dropping must not leave a hole: every dropped fragment's boundary points
  must be absent from the kept set.
- Case 9 (cylinder x box exactness) must stay at 1e-12.