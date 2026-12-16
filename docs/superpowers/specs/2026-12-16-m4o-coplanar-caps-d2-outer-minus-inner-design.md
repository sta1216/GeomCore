# M4o-D2a — coplanar outer-minus-inner cap contact

Date: 2026-12-16
Status: proposed; awaiting owner approval before any branch or code change
Parent: M4o coplanar cap contact (D1, merged at `bd5f768`)

## 1. Why this increment exists

M4o D1 gives a whole-face answer for same-facing, strictly nested, coplanar plane
pairs: union keeps the outer cap, intersection keeps the inner cap, and
`difference` drops both caps only when the first operand is the inner solid
(returning the existing `result is empty` diagnostic). That covers
`prism − box` (empty), but not the complementary direction `box − prism`, nor a
nested `symmetric_difference`.

A temporary 13-fixture probe measured 13 × 4 operations × 3 tolerances = 156
cells on current master. The relevant results are:

- nested `prism − box` and `box − box`: union/intersection already work at all
  three tolerances, inner-minus-outer difference is already empty, while
  outer-minus-inner difference and nested symmetric difference still return
  `boolean_solid_curved: coplanar face contact is not supported yet`;
- partial overlap, identical boxes and opposite-facing coplanar faces still
  return that same coplanar error;
- a prism whose coplanar cap exposes a NURBS surface to a plane currently fails
  earlier with `NURBS operands need a plane, cylinder or cone operand`.

The owner selected **D2a**: support the strict nested outer-minus-inner cap pair
for `difference` and `symmetric_difference`. It is the first increment that must
cut an outer cap along the inner cap boundary. Partial overlap, opposite-facing
coplanar faces, identical faces, curved-planar pairs and NURBS-profile prisms
stay outside this design.

## 2. Scope and acceptance

### 2.1 Accepted pairs

A pair is eligible for the new trim path only if it already passes the existing
D1 acceptance predicate unchanged:

- both faces are plane faces, neither face is reversed, and their outward
  normals point the same way (positive dot product);
- normals differ by at most `max(1e-12, tolerance / (2 * scale))`, every sampled
  boundary point of each face is within `tolerance` of the other face's plane,
  and the projected boundary loops are strictly nested with the existing margin
  `max(8 * tolerance, 1e-9 * scale)`.

The D1 action computation remains the single source of acceptance. The new path
does not loosen or duplicate those geometric predicates.

The trim path adds conservative structural requirements:

- each participating cap has exactly one boundary loop (an outer cap with an
  existing hole, or an inner cap with islands, stays unsupported);
- a face may be the outer member of at most one trim pair and the inner member
  of at most one trim pair; any conflicting assignment keeps the old error;
- every boundary coedge of the inner cap has a valid `LineCurve3` or a valid
  `NurbsCurve` carrier whose edge parameter interval covers the carrier's full
  domain. `CircleCurve3`, partial-domain carriers and all other carriers stay
  unsupported;
- every control point of every participating NURBS carrier is within
  `tolerance` of the outer cap's plane. This also covers the near-coplanar
  pairs admitted by D1 and makes the projected hole curve compare equal to the
  inner wall's rim within the assembler's tolerance.

Violations of any structural requirement leave the pair on the existing
`boolean_solid_curved: coplanar face contact is not supported yet` path.

### 2.2 Action table

| context | `difference` | `symmetric_difference` | `union` | `intersection` |
| --- | --- | --- | --- | --- |
| D1 whole-face pairs | unchanged (inner − outer drops both) | unchanged (unsupported) | unchanged (keep outer) | unchanged (keep inner) |
| D2a: outer − inner, strict nested | outer **trim**, inner **drop** | outer **trim**, inner **drop** | unchanged | unchanged |

`inner − outer` `difference` keeps the D1 result: both faces drop and the
operation returns the existing `boolean_solid_curved: result is empty` error.
Nested `symmetric_difference` keeps the outer solid with the inner cavity in
either operand order. Non-nested and opposite-facing pairs continue to return
the existing coplanar error.

No public API, diagnostic string, report field, or option is added.

## 3. Design

### 3.1 Action classification

Extend the private D1 action enum with one value: `trim` (meaning "keep this
outer cap after cutting the inner footprint out of it"). The prepass records a
trim partner for each side and rejects conflicting or duplicate partners with
the same recorded-failure path the D1 code already uses for conflicting
actions.

The existing D1 whole-face handling remains in force for `keep`/`drop` and for
all `union`/`intersection` pairs. Faces with a D1 or D2a action still skip SSI
in the main pair loop.

### 3.2 Cut construction

For every trim pair, after the prepass and before SSI, build cuts on the outer
cap from the inner cap's unique boundary loop:

1. Walk the inner cap loop's coedges in loop order. For each coedge, orient its
   carrier: take `nurbs_curve_segment` for a NURBS edge (the full-domain check
   turns this into the original curve) and reverse it when the coedge is
   reversed. For a `LineCurve3`, create a degree-1, two-control-point
   `NurbsCurve` through the oriented endpoints.
2. Sample the oriented carrier with the existing curve/chord sampling rules at
   the boolean tolerance and project every sample into the outer cap's plane
   chart with `face_uv_project`. This is one open `FaceCut` per inner-boundary
   coedge; adjacent cuts share their inner vertices within tolerance.
3. Create the matching exact `cut_curves` payload by projecting the carrier's
   control points onto the outer plane (drop the outer-normal component relative
   to the outer plane origin), preserving degree, knots and weights. A line
   becomes a degree-1 NURBS between the projected endpoints. For exactly
   coplanar faces this projection is the identity. For pairs accepted only
   within tolerance, the projected payload and samples lie exactly on the outer
   plane, so the fragment healer's first whole-curve phase sees zero gap, while
   the retained inner wall's original rim is within the assembler's tolerance
   and its vertices are welded by the normal weld slack.
4. Append the cuts and aligned payloads to the outer cap's existing per-face
   `cuts` and `cut_curves` entries, using the existing cut-count convention.

The per-coedge open cuts close through vertex welding inside
`split_face_curved`. A closed cut as one polyline is not used: the feasibility
probe showed that the sampled `loop.points` polyline repeats neither its first
point nor its closing vertex, and feeding it as one closed cut is rejected as
an open cut whose endpoints are off the boundary.

No cut is added to the inner cap; it is dropped. No cut is added for D1
whole-face actions.

### 3.3 Fragment selection on the outer cap

The outer cap goes through the complete existing healing and splitting
pipeline:

- collect the inner boundary, its NURBS carriers and the new cut payloads into
  `heal_curves` through the existing harvest path;
- call `split_face_curved` and both healing phases
  (`split_solid_heal_fragment_curves` then `split_solid_heal_fragment`) exactly
  as every other curved face does;
- for the resulting fragments, take interior representative UV points with
  `curved_boolean_representatives`, ignoring candidates within tolerance of the
  inner boundary ring. Map each candidate through `face_uv_eval` on the outer
  cap and `face_uv_project` into the inner cap's chart, and test it against the
  inner cap region with `trim_face_uv_inside`;
- a fragment whose representative is inside the inner footprint is the island
  cut out of the solid: count it as dropped and discard it. Every other
  fragment is kept with the outer orientation (no point-membership
  classification, because points on the coincident boundary are ambiguous);
- if no unambiguous representative exists, fail with the existing
  `boolean_solid_curved: fragment representative lies on the other solid`
  diagnostic rather than guessing.

The trimmed outer cap is still a planar face. Its kept and hole boundary loops
come from the split fragments, so no special assembly or pcurve code is added.

### 3.4 Deliberately unchanged

- D1 whole-face behavior for union/intersection and inner-minus-outer
  difference.
- The M4j circle-healing contract, including two-phase healing order and strict
  partial-run semantics.
- The open-chain matching rule in `curved_boolean_unify_cut_curves`.
- All existing error strings, including the coplanar unsupported diagnostic and
  the empty-result diagnostic.
- M4l tangent-contour handling, M4n NURBS-span subdivision and the circle
  healing contract for NURBS span loops.
- SSI; no change to `SsiDiagnostic::coincident` mapping beyond the already
  handled pre-pass pairs.

### 3.5 Implementation map (expected)

All production logic belongs in `include/geom/brep/boolean_solid_curved.hpp`:

- extend the private coplanar action enum and prepass result records with trim
  partners and carrier validation;
- construct and append the trim cuts/payloads after the D1 prepass;
- teach the harvest dispatch to run the normal healing/split path for `trim`
  and use inner-footprint classification for its outer fragments;
- keep the existing D1 `keep` path (heal, then skip classification).

Implemented details worth recording:

- the existing flipped-curved-fragment pre-check now runs after the coplanar
  pre-pass. This keeps the old coplanar error for an unsupported trim carrier
  (for example a `CircleCurve3`-bounded inner cap) instead of letting a
  flipped-wall refusal mask it; pairs with no handled coplanar action are
  unchanged;
- trim cuts are appended only when `curved_boolean_push_cut` accepts each cut,
  so `cuts` and `cut_curves` stay aligned; the cut count follows the existing
  report convention;
- the existing weld retry is also attempted when a trim contact exists, so
  near-coplanar trim vertices use the same weld slack as the rest of assembly.

No changes are expected in `split_face_curved`, the healer, the assembler,
SSI, or any public header.

## 4. Feasibility evidence

A temporary program in `%TEMP%` (not part of the repository) called
`split_face_curved` directly on the cap faces of the probe fixtures:

- outer box top minus prism: four open cuts (65 points each) produced two
  fragments: a ring loop with two loops (area 9 with a −π hole) and the inner
  disk (+π);
- outer box top minus inner box: four straight open cuts produced the ring
  (area 16 with a −4 hole) and the inner square (+4);
- using a single closed cut built from the full `loop.points` failed with
  "open cut endpoint is not on the face boundary";
- outer surfaces other than the top showed the expected mirrored result with
  the same construction.

This establishes the geometric splitting assumption only; it is not a test of
the boolean pipeline. Green boolean validation still has to prove pcurves,
shared-edge identity, validity and watertight assembly.

## 5. Tests and verification plan

Tests are added to
`tests/unit/boolean_nurbs_closed_nurbs_chain_test.cpp` beside the M4o D1 cases:

- D2a positive cases at tolerances `1e-7`, `1e-5`, `1e-3`: `box − prism` and
  `box − inner_box` difference, and nested symmetric difference in both operand
  orders. Expected results are valid, watertight, 10 faces, 24 edges, and
  volumes `18 − 2π` / `10`; reports keep the existing topology conventions.
- `prism − box` (inner − outer) difference still returns the exact existing
  `boolean_solid_curved: result is empty` message at all three tolerances.
- Existing D1 union/intersection results must be unchanged (6 faces, 12 edges,
  volumes 18 / 2π).
- Existing D1 negative contracts stay: partial overlap (both operand orders),
  touching boxes, below/opposite-facing boxes (both orders). The three old D1
  assertions that expected the coplanar error for the now-supported
  outer-minus-inner difference and two symmetric-difference orders move out of
  the unsupported test into the new positive cases.
- Additional negative cases at `1e-5`: partial overlap with a new offset,
  identical boxes, a cap with more than one inner partner, and an unsupported
  curved carrier where reachable; all keep the exact coplanar error string.

Verification sequence after owner approval:

1. create branch `sdd/m4o-d2-outer-minus-inner` from `master` (`bd5f768`), keep
   the worktree otherwise clean;
2. add the tests first and confirm the new positive cases fail with the old
   coplanar diagnostic;
3. implement, rebuild `geom_tests` in Release, and pass the new cases;
4. run the 11 targeted test files plus the new filter, rebuild and run the
   official 54-cell probe matrix (expected to remain 48 OK / 6 empty), and run
   the temporary D2 matrix (nested outer-minus-inner cases become positive,
   unsupported cases keep their old diagnostics);
5. run the full Release suite (D1 baseline: 1,409 cases, 1,212,524 assertions,
   2 skipped) and record actual commands, exit codes and log paths;
6. update `PROJECT_STATUS.md`, `progress.md` and `handoff.md`, report evidence
   to the owner, and obtain a second confirmation before any local commit or
   merge. Do not push without a separate owner instruction.

## 6. Limits left open

D2a intentionally leaves general coplanar overlap, non-nested cap overlap,
opposite-facing coplanar caps, identical caps, multiple inner islands, caps with
pre-existing holes, arc/circle boundary carriers and general NURBS-profile
prisms unsupported. They keep the current coplanar error; any future increment
needs its own acceptance scope and design. The `inner − outer` difference stays
empty as agreed with the owner.

## 7. Verification results

Actual runs on 2026-12-16/17 (Asia/Shanghai); logs are under
`D:\ai_geometry\build-rel\`.

- Red test after adding the tests and before implementation
  (`m4o-d2-red-build.log`, `m4o-d2-red-test.log`):
  `geom_tests.exe --test-case="coplanar box caps*" --no-version` exited 1 with
  3 cases (1 passed, 2 failed) and 928 assertions (926 passed). The new positive
  case failed at its first tolerance check; the unsupported-carrier negative
  case still returned the old flipped-fragment error because the pre-existing
  flipped pre-check ran before coplanar handling.
- Green build (`m4o-d2-green-build.log`, job `pwsh-198ceaaca91a497d`, exit 0 at
  2026-12-17 00:19:53) and green filter (`m4o-d2-new-test.log`): exit 0,
  3 / 3 cases, 3,465 assertions passed, 1,409 skipped.
- The temporary `%TEMP%\m4o_d2_smoke.cpp` covers both operand orders at
  `1e-7`/`1e-5`/`1e-3`: the supported difference and both symmetric differences
  produce 10 faces / 24 edges / watertight valid meshes with volumes
  `18 - 2*pi` and 10; inner-minus-outer difference returns exactly
  `boolean_solid_curved: result is empty`; partial, identical, opposite-facing
  and circle-carrier cases keep the exact old coplanar error. Logs:
  `%TEMP%\m4o_d2_smoke_run.log`.
- Targeted files (`m4o-d2-target-summary.log`, per-target
  `m4o-d2-target-*.log`), all exit 0: `tessellate_trimmed` 19/19 (42,129
  assertions), `tessellate_planar` 19/19 (315), `tessellate_curved` 11/11
  (6,810), `nurbs_tessellate` 7/7 (1,483), `boolean_nurbs_closed_chain` 5/5
  (3,367), `boolean_nurbs_closed_nurbs_chain` 13/13 (386,899),
  `boolean_nurbs_cone` 12/12 (136,465), `boolean_nurbs_cylinder` 10/10 (107),
  `boolean_nurbs_plane` 9/9 (71), QA corpus
  `brep: boolean_solid_curved QA corpus` 1/1 (143),
  `brep_boolean_curved` 64/64 (4,919; 1,007.4 s), and the new filter 3/3
  (3,465; 23.4 s). The QA case lives in `brep_boolean_curved_test.cpp`; the
  summary's `CORRECTION` line records the corrected filter.
- Official 54-cell probe (`m4o-d2-probe-build.log`,
  `m4o-d2-probe-matrix.log`, `m4o-d2-probe-summary.log`), rebuilt from
  `%TEMP%\m4l_build_official.bat` and `%TEMP%\m4j_build_official.bat`:
  48 ok / 6 refused, same as D1; every refusal is exactly
  `boolean_solid_curved: result is empty` (three `box_caps_coplanar`
  differences and three `box_tangent` differences). The case-2 probes at
  `1e-7`/`1e-5`/`1e-3` also exit 0 (`m4o-d2-case2-*.log`).
- D2 matrix (`%TEMP%\m4o_d2_probe.cpp`, rebuilt with
  `%TEMP%\m4o_d2_build_probe.bat`, exit 0; `m4o-d2-probe.log`): 156 cells =
  13 fixtures x 4 operations x 3 tolerances. At each tolerance: 14 OK, 38 ERR;
  overall 42 OK / 114 ERR. The nested outer-minus-inner difference and both
  nested symmetric differences are OK (10 faces / 24 edges / `valid=1`;
  volumes `18 - 2*pi` or 24); inner-minus-outer difference is
  `result is empty`; all other unsupported, partial, identical and
  opposite-facing cases keep their previous errors (84 coplanar,
  24 NURBS-operand and 6 empty in total).
- Full Release suite (job `pwsh-c7da8874e26344ca`, 2026-12-17 00:41:50-01:06:44,
  about 1,494 s): `& D:\ai_geometry\build-rel\tests\Release\geom_tests.exe --no-version *> build-rel\verify-full-m4o-d2.log`
  exited 0: 1,410 cases / 1,215,069 assertions, 2 skipped, 0 failed,
  `Status: SUCCESS!`. Against the D1 baseline (1,409 cases / 1,212,524
  assertions, 2 skipped): +1 case and +2,545 assertions, exactly the one new
  D2a positive case.
