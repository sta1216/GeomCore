# M4l - Tangent box cuts on a closed-section NURBS prism

Status: implemented and verified on `sdd/m4l-tangent-box`; awaiting owner confirmation
for local commit and merge into `master`.

Branch: `sdd/m4l-tangent-box`.

## Problem

A box that circumscribes the closed-section prism touches its four NURBS walls
along vertical lines and touches the two circular caps at the four cardinal
points. `boolean_solid_curved` refused every operation on that pair at every
tolerance in the window with the same error:

```
prism = section_prism()            // closed rational circle r=1, h=2, tolerance 1e-5
box   = make_box({-1,-1,-1}, {1,1,3}, 1e-9)   // inscribed tangents: y=1, y=-1, x=1, x=-1
boolean_solid_curved(prism, box, difference|intersection|union, tol = 1e-7 / 1e-5 / 1e-3)
  -> boolean_solid_curved: cut curve did not converge
```

The M4k probe matrix on `88f25a5` confirms the failure is independent of the
tolerance window (all nine cells fail in 0.3-0.6 s; log
`build-rel\m4l-baseline-tangent.log`). The intersection is the prism itself
(volume 2*pi) and the union is the box (volume 16), so both operations have a
regular result; the two differences are legitimately rejected: `prism - box`
is empty and `box - prism` is four disconnected corner columns.

## Root cause

Instrumenting a temporary copy of the headers (not kept in the repository)
isolated two separate mechanisms on the same fixture.

### 1. A NURBS patch and a tangent plane are never classified as tangent

`ssi()` classifies contacts with `patches_tangent`, which returns false when
either surface is a `NurbsSurface`. For the eight plane/NURBS pairs
(`prism` NURBS walls, faces 2..5 x box side planes, faces 2..5) the driver therefore enters the
tracer. Every pair is tangent: the four side planes touch the walls along a
vertical generator, so the surface normals are parallel along the contact and
`ssi_trace_frame` cannot build a frame (`cross(n_a, n_b)` vanishes). All 16
seeds at 1e-7/1e-5 (8 at 1e-3) are skipped and `trace_ssi_curves` returns
`trace_ssi_curves: seed has no traceable extent`. `ssi()` swallows that message
when no curve came out, reports `no_convergence` ("ssi: no intersection curve
could be certified at this tolerance"), and the driver maps any SSI error to
`boolean_solid_curved: cut curve did not converge`.

The control points of the extruded rational circle patch show the geometry in
one line: for the wall patch between the cardinal points with tangents the
control points lie at

```
(1, 0, z)  (1, 1, z)  (0, 1, z)          plane y = 1: signed distances -1, 0, 0
```

so the whole patch lies in the closed half-space `y <= 1` and meets the plane
only at the curve's own boundary point `(0, 1, z)`. A rational B-spline with
positive weights is contained in the convex hull of its control points.

### 2. At 1e-3 the clip band turns a grazing line into a fake cut

The prism caps (`z = 0`, `z = 2`) are planes too, so the eight plane/plane
pairs (cap 0/1 x box side 2..5) are traced normally. Their line intersection is
tangent to the circular trim boundary of the cap. `curved_boolean_clip_pair`
decides membership with `trim_face_uv_inside`, which counts a sample within
`tolerance` of a ring as inside (the boundary counts as part of the face).

At tolerance 1e-3 the band reaches far enough to catch three trace samples
near each tangent point (a piece about 0.076 long on a cap whose UV extent is
2 x 2). The sample sequence is `outside, band-inside, band-inside, band-inside,
outside`; the two crossings are snapped to the circle and the result is pushed
as a cut on both faces of the pair. On the box side face the line runs through
the middle of a planar face whose rectangle is 4 x 2 (u = -z in [-2, 2],
v = x in [-1, 1]): the piece's ends sit at `(u=0, v≈0.0023)` and
`(u=0, v≈-0.0735)` in the interior of the rectangle, not on its boundary, and
`split_face_curved` refuses with
`split_face_curved: an open cut endpoint is not on the face boundary`. On the
prism caps the same pieces sit on the circle loop and survive as a no-op trim.

At 1e-5 the band is sqrt(2 * tol) ≈ 0.0045 wide and no sample near the tangent
point passes `trim_face_uv_inside`; the pair yields no piece at all and the
operation succeeds. This is why the failure disappears at 1e-5 while the
tangent classification failure stays at every tolerance.

## Design

D1. **Control-hull certificate: the plane must support the whole NURBS operand.**
A new helper
`curved_boolean_nurbs_plane_tangent_contact(face_a, face_b, infos_a, infos_b, tolerance)`
detects one NURBS patch and one `Plane3` (either order), requires a valid NURBS
patch and a finite, non-zero plane normal with finite offset, and collects the
plane's signed distance over the **whole operand that owns the NURBS patch**:
every control point of every NURBS face of that operand, and all eight corners
of the bounding box of every other face (a conservative enclosure). It is true
when all collected points lie in one closed half-space (up to `tolerance` on
the near side) and at least one lies strictly beyond `tolerance` on the other
side:

```
(lowest >= -tolerance && highest >  tolerance) ||
(highest <=  tolerance && lowest < -tolerance)
```

A rational NURBS patch with positive weights lies in the convex hull of its
control points and a face lies in its bounding box, so the collected points
enclose the operand and a true answer proves that the plane cannot cut it.
The certificate is purely structural: it does not trace, does not depend on
the face's trim and adds no new error. Pairs where the operand straddles the
plane, pairs where an input is invalid or non-finite, pairs coplanar within
tolerance on both sides, and pairs where a NURBS face of the operand lies in
the plane return false and still go to `ssi()` unchanged. The last exclusion
is the coplanar-NURBS guard: while collecting a NURBS face's control points
the helper also records that face's own `face_lowest` / `face_highest`; if all
of them lie within `tolerance` of the plane (`face_lowest >= -tolerance &&
face_highest <= tolerance`) the face is coplanar with the plane, not touching
it tangentially, so the plane is not certified. Coplanar contact has its own
existing contract and diagnostics (see the QA regression below). The plane may
be on either side of the pair. A NURBS patch is never certified
against a cylinder, cone, torus or another NURBS patch, so the existing "cut
curve did not converge" rejection for a NURBS box against a tangent cylinder
(and every other supported contact diagnostic) is untouched.

Why the whole operand and not just the patch: the first implementation checked
only the paired NURBS patch, and the M4i regression test
`plane through a NURBS seam cuts the closed-section prism` (box face `x = 0`)
then failed at every tolerance with
`split_face_curved: an open cut endpoint is not on the face boundary`. The box
plane `x = 0` cuts that prism through its interior, but each of the four NURBS
wall patches is by itself one-sided towards the plane (the cylinder's walls
touch the plane only at the two vertical seams `(0, ±1, z)`). Skipping those
pairs dropped the seam-hugging cut chains the M4i handling needs on the box
face, leaving the cut loop open. Disabling the skip in an ablation restored
`difference/intersection` (faces 5, edges 9) and `union` (faces 10, edges 21)
at 1e-7, 1e-5 and 1e-3 (`build-rel\m4l-seam-ablateA.log`). With the supporting
operand requirement, the same seam probe passes at all three tolerances
(`build-rel\m4l-seam-probe.log`).

Why coplanar NURBS faces are excluded from the certificate: the second full
Release run found one failure in `brep: boolean_solid_curved QA corpus`
(`build-rel\verify-full-m4l.log`, 1404 cases, 1 failed, 2 failed assertions).
The QA rejection `"NURBS box"` is `make_nurbs_box({0,0,0},{1,1,1})` (whose bottom
face is a planar degree-1 NURBS patch and whose other five faces are planes)
united with a cylinder; it expects `Errc::numeric_failure` with
`boolean_solid_curved: cut curve did not converge` at tolerance 1e-9. The
whole-operand certificate skipped its first face pair (NURBS bottom face at
`z = 0` against the cylinder bottom cap plane at `z = 0`) because the plane
supports the whole box and the box rises to `z = 1` (`highest > tolerance`).
That pair is coplanar NURBS/plane contact, not tangent contact: SSI has no
coplanar classification for NURBS and its unchanged trace failure is where the
`cut curve did not converge` diagnostic came from. After skipping it the loop
reached the later `y = 1` plane / cylinder side pair, which reports
`ssi: patches touch tangentially`, and the rejection became
`boolean_solid_curved: tangent face contact is not supported yet`
(`Errc::unsupported`). With the coplanar-NURBS guard the first pair goes to SSI
again: temporary probe logs `build-rel\m4l-qa-official.log` (code 4, message
`boolean_solid_curved: cut curve did not converge`, faces 0/0) and
`build-rel\m4l-qa-dbg.log` (pair `ia=0, ib=0`, certificate 0, SSI issue
`no_convergence`); the tangent and seam probes still pass
(`build-rel\m4l-official-probe-1e-7/-1e-5/-1e-3.log`,
`build-rel\m4l-seam-probe.log`).

D2. **Skip the certified pairs in the face-pair loop.**
After `++report.face_pairs;` and before the `SsiPatch` objects are built:

```
if (detail::curved_boolean_nurbs_plane_tangent_contact(face_a, face_b, infos_a,
                                                       infos_b, tolerance)) {
  continue;
}
```

Only NURBS/plane pairs certified by D1 skip the SSI call; every other pair,
including NURBS/NURBS, plane/plane contacts and every pair of a plane that
crosses the NURBS operand, takes the old path unchanged. Limitation: for a
plane that supports the NURBS operand and touches one of its patches
tangentially, the contact is a boundary curve of both solids; the skip assumes
the surrounding boolean still builds the right topology without that
boundary-hugging chain (true for the enclosed-prism tangent box: intersection
is the prism, union is the box).

D3. **Keep only clipped pieces with a strictly interior vertex.**
`curved_boolean_clip_pair` already produces pieces using
`trim_face_uv_inside` (parity plus the tolerance band). After the pieces are
flushed and before the circle-end snapping, drop every piece that has no
vertex strictly inside both regions:

```
strict_inside(loops, uv): ring parity with face_query_point_in_ring, no tolerance band
for each piece: keep it iff some vertex is strict_inside(face) and its
                projection to the other face is strict_inside(other)
```

The strict test is `face_query_point_in_ring` parity with no tolerance. It is
evaluated on each piece vertex in the face's own UV loops; the same vertex is
lifted with `face_uv_eval(face.projection, uv)` and projected to the other
face with `face_uv_project(other.projection, point, uv[0], true)`, then wrapped
with `trim_face_wrap_periodic` into the other face's u/v domain exactly as the
membership loop does. A vertex whose elevation or projection fails is skipped.
A vertex found strictly inside both regions certifies that the piece is a real
interior cut; a grazing piece whose every vertex is inside only through the
tolerance band cannot keep one. The all-inside case is filtered by the same
rule, so a fully band-grazing chain is dropped as well. The circle snapping,
NURBS corner refinement, seam windowing and `curved_boolean_push_cut` are
unchanged. Normal cuts (which cross the interior for at least a vertex
spacing) are unaffected; in the baseline probe the filter drops nothing at
1e-7 or 1e-5 and drops exactly the 16 grazing pieces at 1e-3.

D4. **What is deliberately not changed.**
The two-phase healing in `split_solid_heal_fragment_curves` (whole-curve slack
first, strict partial-run second), the open-chain `curved_boolean_unify_cut_curves`
matching and the circle-healing contract for loops carrying NURBS spans are
untouched. No existing error string changes. `curved_boolean_clip_pair`'s
crossing, snapping and windowing logic is untouched.

## Verification

Commands are run from `D:\ai_geometry`; logs live under the untracked `build-rel\` directory.

- Red (new tests added to `tests/unit/boolean_nurbs_closed_nurbs_chain_test.cpp` before the
  header change, run against master `88f25a5` headers):
  `& .\build-rel\tests\Release\geom_tests.exe --test-case="tangent box contact*" --no-version *> build-rel\m4l-red-test.log`
  exited 1: `test cases: 2 | 0 passed | 2 failed | 1404 skipped`, `assertions: 17 | 10 passed | 7 failed`
  (the intersection/union `REQUIRE( result.has_value() )` failed at every tolerance where it was
  reached, and both difference message checks failed).
- Green, third build (header with the coplanar-NURBS guard): job `pwsh-9e85e60537c049b0`
  exit 0 at 01:03:23; `build-rel\m4l-build-green.log` 16 lines, 0 warnings/errors;
  `build-rel\tests\Release\geom_tests.exe` timestamp 01:03:23.
  - `& .\build-rel\tests\Release\geom_tests.exe --test-case="tangent box contact*" --no-version *> build-rel\m4l-new-test.log`
    exit 0: `test cases: 2 | 2 passed | 0 failed | 1404 skipped`,
    `assertions: 676 | 676 passed | 0 failed`.
  - Five targeted NURBS boolean files (each `--source-file="*<file>" --no-version`, logs
    `build-rel\m4l-target-<file>.log`, summary `build-rel\m4l-target-summary.log`): all exit 0,
    SUCCESS! — closed chain 5/5 (3367 assertions), closed-NURBS chain 9/9 (294847), cone 12/12
    (136449), cylinder 10/10 (107), plane 8/8 (62): 44 cases / 434,832 assertions, 0 failed.
  - QA corpus case `--test-case="brep: boolean_solid_curved QA corpus" --no-version *>
    build-rel\m4l-target-qa-corpus.log` exit 0 (50.1 s): 1 case / 143 assertions passed.
  - Full Release suite `& .\build-rel\tests\Release\geom_tests.exe --no-version *>
    build-rel\verify-full-m4l.log` exit 0, 01:11:09-01:32:16 (21 min 7 s):
    `test cases: 1404 | 1404 passed | 0 failed | 2 skipped`,
    `assertions: 1122986 | 1122986 passed | 0 failed`, `Status: SUCCESS!`.
- Intermediate failure that motivated the coplanar-NURBS guard: the second full Release run with
  the unguarded whole-operand certificate (`build-rel\verify-full-m4l.log` at that time) ended
  `test cases: 1404 | 1403 passed | 1 failed | 2 skipped`, `assertions: 1122986 | 1122984 passed | 2 failed`;
  the only failing case was `brep: boolean_solid_curved QA corpus` (`brep_boolean_curved_test.cpp:358`
  code `6 == 4`, line 361 message became `boolean_solid_curved: tangent face contact is not supported yet`).
  See the coplanar paragraph above for the mechanism and `build-rel\m4l-qa-official.log`,
  `build-rel\m4l-qa-dbg.log` for the before/after probe evidence.
- `box_x0_half` / `box_y0_half` seam probe (M4i regression), `build-rel\m4l-seam-probe.log`:
  all three tolerances x three operations exit 0 (`mesh=1`; diff/int faces 5 edges 9, union faces 10
  edges 21).
- Probe matrix after the fix: in `%TEMP%\geom_probe_m4i`,
  `.\m4l_probe_official.exe *> D:\ai_geometry\build-rel\m4l-probe-matrix.log` (official headers,
  no instrumentation), exit 0, 01:32:29-01:38:19 (350 s). 54 cells: 36 ok / 18 refused
  (`build-rel\m4l-probe-summary.txt`; M4k after-fix matrix was 30 ok / 24 refused). Only the nine
  `box_tangent` cells changed: intersection and union at each of 1e-7, 1e-5, 1e-3 are now ok with
  faces 6, edges 12, mesh=1 in 0.675-0.857 s; difference at all three tolerances changes from
  `boolean_solid_curved: cut curve did not converge` to `boolean_solid_curved: result is empty`
  (0.707-0.748 s) - the pinned, legitimate rejection of an empty intersection, not a successful
  boolean (the probe prints FAIL for any Err). All half-space cells pass (including the 1e-3 seam
  cases, 33.6-41.1 s), all nine coplanar-cap cells keep `coplanar face contact is not supported yet`,
  and the six 1e-3 slab/through-knot cells keep
  `boolean_solid_curved: result touches itself along an edge` (13.2-13.5 s for slab, 7.6-10.9 s for
  through-knot).

## Limits left open after M4l

- Coplanar cap contacts (M4f-style box caps coplanar with the prism caps) still fail with
  `coplanar face contact is not supported yet`: coplanar box cutters are out of scope, and the
  coplanar-NURBS guard keeps the old SSI/driver diagnostic for NURBS coplanar contact.
- `box_x0_slab` and `box_through_knot` at tolerance `1e-3` still fail all three operations with
  `boolean_solid_curved: result touches itself along an edge` (not a stall; M4k open item).
- The certificate only treats NURBS patch vs plane with a supporting plane (a plane that bounds the
  whole operand on one side with strict separation on the other). A plane that cuts the operand
  keeps going through SSI/tracing unchanged.
