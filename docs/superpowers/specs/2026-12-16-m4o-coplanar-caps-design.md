# M4o - Coplanar box caps: strictly nested, same-direction planar contact

Status: D1 accepted by owner; implemented and verified on `sdd/m4o-coplanar-caps` (awaiting owner confirmation to commit/merge).

Branch: `sdd/m4o-coplanar-caps` (from `master` `8bcf5e1`).

## Problem

The official 54-cell probe matrix (`%TEMP%\geom_probe_m4i\m4l_probe_official.exe`, baseline
log `build-rel\m4o-baseline-matrix.log`) reports 42 accepted cells and 12 refused cells. Nine of
the twelve refusals are the `box_caps_coplanar` family: all three operations
(`union`, `intersection`, `difference`) at `tol = 1e-7, 1e-5, 1e-3` fail quickly
(0.071-0.116 s) with

```
boolean_solid_curved: coplanar face contact is not supported yet
```

The timing is independent of the tolerance, so this is not a numerical convergence failure.
The fixture is the closed-section prism (`radius = 1`, `z = 0..2`) and the box
(`[-1.5, 1.5]^2`, `z = 0..2`). Their bottom caps both lie on `z = 0` with outward normal `-z`,
and their top caps both lie on `z = 2` with outward normal `+z`. The prism cap is strictly inside
the box cap, with the same orientation. The expected regularized results are:

| operation | expected result |
| --- | --- |
| `prism union box` | the box: volume 18, 6 faces, 12 edges |
| `prism intersection box` | the prism: volume `2*pi`, 6 faces, 12 edges |
| `prism difference box` | empty (`boolean_solid_curved: result is empty`) |

## Root cause

For a coplanar pair of planar caps the surface/surface intersector returns
`SsiDiagnostic::coincident`. `boolean_solid_curved` maps every such diagnostic unconditionally to
`Errc::unsupported` in the face-pair loop
(`include/geom/brep/boolean_solid_curved.hpp:3364-3372`). The temporary instrumentation log
`build-rel\m4o-probe-dbg-1e-5.log` shows the first failing pair at `tol = 1e-5` is
`ia = 0, id = 0, ib = 0, id = 0`, code 2, both outward normals `-z`, with UV domains
`[-1, 1]^2` (prism cap) and `[-1.5, 1.5]^2` (box cap). The `z = 2` pair fails the same way.

The ordinary cut/split/classify pipeline cannot handle this contact: a cut curve does not exist
(the overlap is a two-dimensional region), and representatives on the coincident cap lie on the
other solid's shell, where the numeric membership test is ambiguous. The supported topology is
therefore a whole-face decision: the cap that forms the boundary of the regularized result is
kept unchanged and the other cap is dropped.

## Owner decision

The owner accepted D1: support only same-direction, strictly nested planar-on-planar coplanar
pairs. For `union` keep the outer face and drop the inner face; for `intersection` keep the inner
face and drop the outer face; for `difference` in the `prism - box` direction (A is the inner
face, B is the outer face) drop both faces. The owner also confirmed that `prism - box` returning
the existing `Errc::numeric_failure` with the exact message
`boolean_solid_curved: result is empty` is the expected result. All unsupported coplanar cases
keep the existing `boolean_solid_curved: coplanar face contact is not supported yet` error.

## Design

### D1 acceptance

A planar face pair is handled only when all of the following hold:

1. Both surfaces are `Plane3`, both projections are plane charts, and neither input `Face` carries
   `Face::reversed`.
2. Their outward plane normals have positive dot product and their sine angle is at most
   `angle_limit = max(1e-12, tolerance / (2 * scale))`, where `scale` is the maximum extent of all
   operand face bounds along the three axes (the same `scale` the driver already computes).
3. They are coplanar within `tolerance`: every boundary sample of A, evaluated to 3D with
   `face_uv_eval`, is within `tolerance` of B's unit plane, and every boundary sample of B is
   within `tolerance` of A's unit plane.
4. Exactly one face region strictly contains the other. Containment is tested in the UV chart of
   the containing plane after mapping the other face's boundary samples through 3D
   (`face_uv_eval` then `plane_frame_to_2d`), so the UV distance is an exact 3D distance.
   Strict containment requires all of the following with
   `margin = max(8 * tolerance, 1e-9 * scale)`:
   - every vertex of every inner loop is inside the outer region
     (`trim_face_uv_inside(outer_loops, point, 0.0)`);
   - every vertex of every outer loop (including its hole rings) is outside the inner region
     (the same test returns false);
   - no boundary segment of the outer face comes within `margin` of, or intersects, any boundary
     segment of the inner face. Segment/segment intersection counts as distance zero; otherwise
     the distance is the minimum of the four point-to-segment distances. A touching or partially
     overlapping boundary therefore fails strict containment.

If any check fails, the pair is left entirely to the existing pair path, so SSI still produces the
old diagnostic for partial overlap, boundary contact, opposite or oblique normals, reversed input
flags, coincident NURBS/plane contacts, and outer-minus-inner differences.

When the checks pass, the face-level action is:

| operation | A/B relation | action on A | action on B |
| --- | --- | --- | --- |
| `union_` | one is outer, one is inner | keep the outer face, drop the inner face | same |
| `intersection` | one is outer, one is inner | keep the inner face, drop the outer face | same |
| `difference` | A is inner, B is outer | drop | drop |
| `difference` | A is outer, B is inner | not handled (old coplanar error) | not handled |
| `symmetric_difference` | any | not handled (old coplanar error) | not handled |

### Implementation shape

The new helpers live in `namespace detail` before the driver in
`include/geom/brep/boolean_solid_curved.hpp`:

- `CurvedBooleanCoplanarAction { none, keep, drop }` and a pair decision carrying the two actions.
- A 2D boundary-segment distance helper that returns zero for a proper crossing and otherwise the
  minimum of the four point-to-segment distances (using `face_query_point_segment_distance`).
- A mapping helper that evaluates a chart point to 3D with `plane_frame_to_3d` and projects it into
  the other plane's `PlaneFrame` with `plane_frame_to_2d`.
- The acceptance helper implementing the checks above and returning the two actions.

Before the SSI pair loop the driver makes one prepass over bounds-overlapping pairs and fills
`coplanar_a` / `coplanar_b` action vectors. If two accepted pairs give the same face conflicting
actions, the driver returns the existing coplanar unsupported error rather than guessing. In the
main SSI loop `report.face_pairs` is still incremented for every bounds-overlapping pair, then any
pair touching a face that already has an action is skipped. This is load-bearing: the outer cap
(for example the box bottom) would otherwise be cut by the inner prism's cylindrical wall, and
 classification of the coincident cap fragment would then fail. A handled cap is decided as a
 whole face and must not receive cuts or fragments; its own boundary-healing path still runs.

The `harvest` lambda gains the action vector as a parameter:

- `drop`: increment `report.dropped` and skip the face before any split/heal/classification.
- `keep`: skip the representative classification and keep the face on the minus side of its own
  outward normal (`keep_plus = false`, `keep_minus = true`), which is true for an unreversed planar
  face whose solid lies behind it. The face still goes through the existing split/heal path with
  empty cuts (and the normal boundary heal candidates). This is load-bearing: skipping
  `heal_circles` / `heal_curves` for a kept cap removes the exact NURBS/circle arc provenance that
  the retained walls still carry, and assembly then rejects the intersection with
  `boolean_solid_curved: result touches itself along an edge`. The existing assembly path still
  adopts pcurves, canonicalizes the face, and records the candidate, so the result keeps the
  original face geometry and orientation with arcs that match the walls.

`cuts`, `circles`, `cut_curves`, and the existing harvest/assembly mechanics are unchanged for
all other faces. No cut curve or pcurve is invented for a coplanar cap. If all candidates are
dropped (the expected `prism - box` case), the driver reaches its existing `kept.empty()` return
and emits `boolean_solid_curved: result is empty`.

### Deliberately unchanged

- SSI itself; only the loop's response to `SsiDiagnostic::coincident` changes for accepted D1
  pairs. Every other coincident pair still returns the original error.
- M4j two-phase healing (`curved_boolean_unify_cut_curves` and
  `split_solid_heal_fragment_curves`), M4l's NURBS/plane tangent prefilter, and M4n's
  tessellation code.
- Circle-healing contracts involving NURBS span loops, open-chain curve matching, and every
  existing error string.
- No new public API, options, report fields, or persisted state; no temporary instrumentation in
  the repository.

## Regression tests

`tests/unit/boolean_nurbs_closed_nurbs_chain_test.cpp` gets the new M4o cases:

- For `tol = 1e-7, 1e-5, 1e-3`, with the prism as A and the box as B:
  - `union` succeeds with 6 faces, 12 edges, valid topology, volume 18 within
    `kPartialRunVolumeGap`, and is watertight at the default test deflection;
  - `intersection` succeeds with 6 faces, 12 edges, valid topology, volume `2*pi` within
    `kPartialRunVolumeGap`, and is watertight;
  - `difference` fails with `Errc::numeric_failure` and the exact message
    `boolean_solid_curved: result is empty`.
- At `tol = 1e-5`, the reversed operand order (`box` as A, `prism` as B) also succeeds for
  `union` and `intersection` with the same topology and volumes, exercising the case where the
  outer face belongs to A.
- Boundary negatives keep the existing contract:
  - box-minus-prism `difference` (outer minus inner) and `symmetric_difference` (both orders)
    return `Errc::unsupported` with the exact coplanar error;
  - a box whose bottom cap partially overlaps the prism bottom cap (both orders) and a box whose
    bottom cap is exactly inscribed in the prism bottom cap with boundary contact return the same
    coplanar error;
  - a box below `z = 0` whose top cap meets the prism bottom cap with opposite normals returns the
    same coplanar error.

The red run (new tests before the header change) must fail only the new positive union /
intersection cells with the old coplanar message; all boundary negatives already expect the old
message. The green run rebuilds and reruns the same filter.

## Verification

- Red test on `8bcf5e1` plus the new tests (before the driver change):
  `build-rel\tests\Release\geom_tests.exe --test-case="coplanar box caps*" --no-version`
  exited 1 (`build-rel\m4o-red-test.log`): 2 cases, 1 passed, 1 failed; 32 assertions,
  31 passed, 1 failed. The positive union / intersection case failed at its first
  `REQUIRE(result.has_value())` with the old coplanar unsupported error; all boundary
  negatives already passed.
- Green build with the D1 driver change:
  `cmake --build D:\ai_geometry\build-rel --config Release --target geom_tests -j 8`
  exited 0 at 2026-12-16 21:54:32 (`build-rel\m4o-green-build.log`). The same new-test
  filter then exited 0 (`build-rel\m4o-new-test.log`): 2 cases, 2 passed; 920 assertions,
  920 passed, 0 failed.
- Standalone smoke (compiled from the header in `%TEMP%`, not part of the repository)
  exposed the keep-whole healing trap before the project test rebuild: skipping
  `heal_circles` / `heal_curves` made the intersection fail with
  `boolean_solid_curved: result touches itself along an edge`; restoring normal healing
  and skipping only classification made all union / intersection cells pass at all three
  tolerances (6 faces, 12 edges, volumes 18 and `2*pi`, valid topology), kept the empty
  difference contract, and kept every unsupported boundary negative on the old error.
- Targeted tests (`build-rel\m4o-target-summary.log` and `build-rel\m4o-target-*.log`), all
  exit 0: `tessellate_trimmed` 19/19 (42,129 assertions), `tessellate_planar` 19/19 (315),
  `tessellate_curved` 11/11 (6,810), `nurbs_tessellate` 7/7 (1,483),
  `boolean_nurbs_closed_chain` 5/5 (3,367), `boolean_nurbs_closed_nurbs_chain` 12/12
  (384,354), `boolean_nurbs_cone` 12/12 (136,465), `boolean_nurbs_cylinder` 10/10 (107),
  `boolean_nurbs_plane` 9/9 (71), QA corpus `brep: boolean_solid_curved QA corpus` 1/1 (143),
  and `brep_boolean_curved` 64/64 (4,919).
- Official probes were rebuilt from the current headers (`build-rel\m4o-probe-build.log`: the
  `m4l_build_official.bat` and `m4j_build_official.bat` compiles both exited 0). The 54-cell
  matrix (`build-rel\m4o-probe-matrix.log`) reports 48 ok / 6 refused; every refusal is the
  expected `boolean_solid_curved: result is empty` (three `box_caps_coplanar` differences and
  three `box_tangent` differences). The six `box_caps_coplanar` union / intersection cells
  are now ok, each with 6 faces, 12 edges and `mesh=1`; its three differences keep the exact
  empty message. The dedicated case-2 runs at `1e-7`, `1e-5` and `1e-3` agree
  (`build-rel\m4o-case2-1e-7.log`, `build-rel\m4o-case2-1e-5.log`,
  `build-rel\m4o-case2-1e-3.log`).
- Full Release suite (job `pwsh-a65ad6940e134f5d`, 2026-12-16 22:22:19-22:45:24):
  `& D:\ai_geometry\build-rel\tests\Release\geom_tests.exe --no-version *> build-rel\verify-full-m4o.log`
  exited 0 in 1,385 s: 1,409 cases, 1,409 passed, 0 failed, 2 skipped; 1,212,524 assertions,
  1,212,524 passed, 0 failed; `Status: SUCCESS!`. Against the M4n merged-tree baseline
  (1,407 cases / 1,211,604 assertions, 2 skipped), this adds exactly the two new M4o cases
  and 920 assertions.

## Limits left open

- Only same-direction, strictly nested planar-on-planar pairs with canonical unreversed faces are
  handled. Partial overlap, boundary contact, opposite normals, outer-minus-inner difference,
  symmetric difference, and any NURBS/plane coplanar pair still use the old unsupported error.
- A coplanar cap is handled as a whole face. The strict nesting plus skipping every pair that
  touches a handled face is what makes that sound; a cap that would also need trimming by another
  operand face remains out of scope.
- No cut curve, seam, or pcurve is added for the coincident caps; the result reuses the kept
  operand face.
