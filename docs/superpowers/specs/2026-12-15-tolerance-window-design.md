# M4k - Tolerance window for partial NURBS run healing

Status: implemented; verification in progress.

Branch: `sdd/m4k-tolerance-window`.

## Problem

M4j healed partial NURBS boundary runs at the 1e-5 working tolerance. At the
tighter boolean tolerance 1e-7 the thin slab cuts on the closed-section prism
still failed, all three operations, with the same error:

```
prism section_prism()             // closed rational circle r=1, h=2, tolerance 1e-5
box {0, -0.5, -1}..{2, 0.5, 3}    // x = 0 slab
box {0.5, -0.5, -1}..{2, 0.5, 3}  // through-knot slab
boolean_solid_curved(prism, box, difference|intersection|union, tol = 1e-7)
  -> boolean_solid_curved: result touches itself along an edge
```

The full probe matrix on `91fa5d2` shows the failure is specific to the
tolerance window, not to the prism fixture's 1e-5 working tolerance:

| case | 1e-7 | 1e-5 | 1e-3 |
| --- | --- | --- | --- |
| `box_x0_half` | ok, mesh=1 | ok, mesh=1 | ok, mesh=1 (46-51 s) |
| `box_y0_half` | ok, mesh=1 | ok, mesh=1 | ok, mesh=1 (46-51 s) |
| `box_x0_slab` | all three fail, self-touch | all three ok, mesh=1 | all three fail, self-touch (15-22 s) |
| `box_through_knot` | all three fail, self-touch | all three ok, mesh=1 | all three fail, self-touch (12-16 s) |
| `box_caps_coplanar` | coplanar contact refused | coplanar contact refused | coplanar contact refused |
| `box_tangent` | cut curve did not converge | cut curve did not converge | cut curve did not converge |

The 1e-3 results replace the stale `PROJECT_STATUS.md` claim that the seam case
stalls: the six half-space cuts pass at 1e-3, while the slab cuts fail there
quickly with self-touch. That 1e-3 slab failure is a separate regime and stays
open. `PROJECT_STATUS.md` open item 3 was updated from this matrix.

## Root cause

Instrumenting a temporary copy of the headers (not kept in the repository)
isolated the failure to the strict partial-run gate of
`split_solid_heal_fragment_curves`:

- At boolean tolerance 1e-7 the driver computes `weld = max(64 * tol, 1e-9 * scale)`
  = 6.4e-6. The curve healer then uses `slack = 8 * weld = 5.12e-5` for the
  whole-curve pass and `curve_slack = weld / 16 = 4e-7` for the strict
  partial-run midpoint test.
- The wall NURBS arcs are trimmed by the slab box into partial runs. Phase 1
  rejects them because they no longer cover the whole source curve. Phase 2
  scans them but finds zero qualifying segments: the 340-point wall loop has
  170 vertices on the source curve and none of its chords passes the midpoint
  test; the 178-point loop is the same. The chord midpoints lie 2.37e-6 to
  5.24e-6 from the source arc (another loop: 5.06e-7 to 5.05e-6), all above the
  4e-7 window.
- The chord deviation is not a numeric error of the boolean: it is the sampling
  error of the input prism, which was built with recorded tolerance 1e-5. At
  boolean tolerance 1e-5 the same healer gets `curve_slack = 4e-5`, heals the
  same chords, and produces the expected topology. Raising only the strict
  window floor to 4e-5 in the temporary copy made all six 1e-7 slab and
  through-knot operations pass with the expected faces, edges and watertight
  meshes.
- Without healing, both assembly attempts (strict `tolerance` and relaxed
  `weld`) fail at `assemble_curved.hpp` with
  `assemble_curved_solid: edge is used once`: slot 0 has a single use, 1289
  edge slots carry 1302 uses over 9 faces. The driver maps that to the
  public error `boolean_solid_curved: result touches itself along an edge`.

The root cause is that the strict window was tied only to the boolean
tolerance, as if the input boundary sampling were as fine as that tolerance.
The boolean tolerance governs a new cut; it cannot refine pcurves already
stored in the input B-rep.

## Design

D1. **Recorded operand tolerance is the fidelity floor.** Geometry builders
stamp the tolerance they sampled and snapped the B-rep at on its entities.
`harvest` in `boolean_solid_curved.hpp` computes the largest recorded solid
tolerance of the operand whose faces are being split (`input_tolerance`, zero
when no solid records one) and passes it to `split_solid_heal_fragment_curves`.
The donor operand's tolerance does not enter: its straight seam payloads are
exact and its trimmed faces are harvested separately with its own tolerance.

D2. **Only the strict partial-run window gets the floor.** The signature becomes
`split_solid_heal_fragment_curves(fragment, curves, tolerance, double
input_tolerance = 0.0)` and

```
curve_slack = max({tolerance / 16.0, input_tolerance, 1e-12})
```

where `tolerance` is the welding tolerance passed by the driver. The whole-curve
Phase 1 slack, the corner snapping radius, the midpoint requirement itself, the
two-phase order, open-chain curve unification, circle healing for loops with
NURBS spans, and every error string are unchanged. With the default
`input_tolerance = 0.0` the existing three-argument callers (including direct
unit tests) behave exactly as before.

D3. **Why this does not widen the cone window.** A coarse chain is still
matched by Phase 1 with the welding slack first; Phase 2 still requires a chord
whose midpoint is within the window. For an operand built at 1e-5 the floor is
1e-5, far below the cone's coarse chain sag (about 2.6e-3), so Phase 2 still
cannot swallow coarse cut-chain chords; Phase 1 keeps that job. The floor only
lets partial runs of the operand's own sampled boundary be recognised when the
caller asks for a boolean tolerance finer than the input was built at.

## Verification

All commands were run from `D:\ai_geometry`; logs live under the untracked
`build-rel\` directory.

- Red, on master headers after adding the fixed test first:
  `.\build-rel\tests\Release\geom_tests.exe --test-case="a fine boolean tolerance heals NURBS slab runs sampled at the operand tolerance" --no-version *> build-rel\m4k-red-test.log`
  exited 1 with `[doctest] test cases: 1 | 0 passed | 1 failed | 1403 skipped`
  and a fatal `REQUIRE( result.has_value() )` at
  `tests/unit/boolean_nurbs_closed_nurbs_chain_test.cpp(386)`.
- Build: `cmake --build build-rel --config Release --target geom_tests -j 8 *> build-rel\m4k-build-green.log`
  exited 0.
- New regression after the fix:
  `.\build-rel\tests\Release\geom_tests.exe --test-case="a fine boolean tolerance heals NURBS slab runs sampled at the operand tolerance" --no-version *> build-rel\m4k-new-test.log`
  exited 0: 1/1 test case, 88,803 assertions passed. All six operations
  (`difference`/`intersection`/`union` on `x0_slab` and `through_knot`) at boolean
  tolerance 1e-7 have faces 9/7/13, edges 21/15/33, valid topology, volume
  within `kPartialRunVolumeGap`, and a watertight tessellation.
- Targeted NURBS boolean files
  (`.\build-rel\tests\Release\geom_tests.exe --source-file="*<file>" --no-version *> build-rel\m4k-target-<file>.log`):

  | file | test cases | assertions | time |
  | --- | --- | --- | --- |
  | `boolean_nurbs_closed_chain_test.cpp` | 5/5 | 3,367 | 64.6 s |
  | `boolean_nurbs_closed_nurbs_chain_test.cpp` | 7/7 | 294,171 | 116.8 s |
  | `boolean_nurbs_cone_test.cpp` | 12/12 | 136,449 | 77.9 s |
  | `boolean_nurbs_cylinder_test.cpp` | 10/10 | 107 | 30.8 s |
  | `boolean_nurbs_plane_test.cpp` | 8/8 | 62 | 13.7 s |

  Total 42/42 test cases and 434,156 assertions passed, each run exited 0. The
  cone file pins the coarse-chain behavior this change must not widen: the
  1e-4 intersection still fails with
  `boolean_solid_curved: result touches itself along an edge`, while the two
  1e-5 runs succeed with equal volume.
- Full Release suite:
  `.\build-rel\tests\Release\geom_tests.exe --no-version *> build-rel\verify-full-m4k.log`
  exited 0 in 973.9 s with `test cases: 1402 | 1402 passed | 0 failed | 2 skipped`,
  `assertions: 1122310 | 1122310 passed | 0 failed`, `Status: SUCCESS!`.
  Against M4j master (`build-rel\verify-full-m4j.log`: 1401 passed, 0 failed,
  2 skipped, 1,033,507 assertions) this adds exactly one test case and its
  88,803 assertions; the two skipped cases are pre-existing skips.
- Probe matrix re-run after the fix
  (`m4j_probe_m4k.exe *> build-rel\m4k-probe-matrix.log`, exit 0, 294.7 s;
  one line per cell in `build-rel\m4k-probe-summary.txt`): 54 cells, 30 ok /
  24 refused, against 24 ok / 30 refused on M4j master
  (`build-rel\m4j-probe-summary.txt`). The six verdict changes are exactly
  `x0_slab` and `through_knot` x difference/intersection/union at `1e-7`:
  all now ok with faces 9/7/13 and edges 21/15/33, watertight mesh, in
  1.520-2.251 s (baseline: fail with `result touches itself along an edge` in
  2.433-3.790 s). The `1e-5` slab and through-knot cells are unchanged ok with
  the same faces/edges (~1.6-1.8 s). All half-space probe cells pass at every
  tolerance (`x0_half` at `1e-3` 28.8-35.8 s, `y0_half` 29.4-29.6 s, mesh=1).
  The remaining 24 refusals are 9 coplanar caps, 9 tangent cuts, and the 6
  `1e-3` slab/through-knot cells (`result touches itself along an edge`, slab
  10.4-14.6 s, through-knot 6.1-7.5 s).

## Limits

- The 1e-3 slab and through-knot failures remain: they fail all three
  operations with self-touch in about 6-15 s. They are a different regime from
  the strict 4e-7 window and are not addressed here.
- Coplanar box caps (`coplanar face contact is not supported yet`) and tangent
  cuts (`cut curve did not converge`) remain refused as before.
- A B-rep with no recorded tolerance (all solid tolerances zero) keeps the old
  window `max(weld / 16, 1e-12)`.
