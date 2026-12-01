# M4d-5b - NURBS-walled operands cut by cylinder operands

Status: proposed (design review)
Date: 2026-12-02
Scope: second half of milestone M4d-5. Cylinder cutters only; cone, sphere,
torus, NURBS x NURBS pairs and smooth cut-curve fitting are deferred to M4d-5c.

## Context

M4d-5a admits a NURBS-walled operand when the other operand is plane-only
(`curved_boolean_operand_is_planar`, message
`boolean_solid_curved: NURBS operands need a plane operand`). Curved cutters are
still refused, and three of them are refused explicitly deeper in the file:
`cone operands only support plane cutters`, `torus operands only support plane
cuts; torus/torus and torus/curved pairs are deferred to M3c-3`, and the sphere
seam-only chart fails inside `split_face_curved` with
`split_face_curved: open cuts on a seam-only face`.

The roadmap's M4d-5 is "NURBS operands in `boolean_solid_curved`". The cylinder
is the smallest curved cutter that exercises the missing machinery, so it is the
M4d-5b scope.

## Evidence gathered before this design

All measured on this checkout with a throwaway probe
(`%TEMP%\geom_probe_m4d5b`, recipe in the Appendix). The teardrop prism is the
M4d-4 fixture (quarter arcs r=1 about the origin from (-1,0) to (0,-1) to (1,0),
cubics to (0,1.6) and back), height 3.

1. **A cylinder cutting a plane-walled solid already works.** Box [-1.2,-1.2,0] ..
   [1.7,1.2,3] intersected with a cylinder (base (-0.4,-0.4,0.8), axis +z,
   r=0.7, h=1.6) at tolerance 1e-5 gives `faces=3 edges=3 verts=2`,
   `validate_topology` ok, `volume=2.463008640414` (exactly pi * 0.7^2 * 1.6),
   tessellation ok (350 triangles). So the analytic cylinder path is healthy.
2. **The same cylinder against the NURBS prism fails.** At 1e-5 and 1e-3 the
   boolean returns `boolean_solid_curved: result touches itself along an edge`;
   at 1e-4 it returns `face_loops_uv: coedge chain is not continuous` (ctx 10).
3. **The curve payload is not the only cause.** With the degree-one chain payload
   disabled for the experiment (chains stay polylines, `nurbs_chains = false`),
   the identical `result touches itself along an edge` appears. So the cut edges
   fail to pair for a reason upstream of the payload.
4. **Other cutters fail for their own reasons**: sphere
   `split_face_curved: open cuts on a seam-only face`; cone and torus hit the
   explicit plane-only refusals quoted above.
5. **Fragment dump** (temporary `DSH_DEBUG_FRAG` print in the harvest): the wall
   faces 2..5 of the prism produce 24-, 25-, 85-, 281-, 514- and 526-point
   fragments, several of them narrow bands at z = 0.8 and z = 2.4 (the cylinder's
   end planes), while the cylinder faces produce 35-, 41-, 50- and 71-point
   fragments whose vertices sit at z = 0.800008652 - i.e. 8.6e-6 off the wall's
   own band, inside the 1e-5 welding tolerance but not bit-identical.

## Diagnostic result (2026-12-02, Task 1)

The plan's Task 1 instrumented the assembler's unpaired-edge branch and printed
every edge used once. The unpaired edges form a **single contiguous chain at
z = 2.4** (the cylinder's top plane): `(-0.038232, -0.999269, 2.399991) ->
(-0.062541, -0.998042, 2.400000)`, then `(-0.132541, -0.991177, 2.400000) ->
(-0.202541, -0.979274, 2.400000)`, and so on around the arc; every one has
`has_nurbs = 0` and `uses = 1`. The wall fragment carries that arc as many chord
points, the cylinder's top disk carries its own version built from the disk's
chart crossing the wall's projected boundary, and the two runs never collapse to
the same two vertices. **H2 (per-face chains) is confirmed; H1 (curved boundary
crossings) is not.** D1 is therefore the primary fix and moves ahead of D2.

## Root-cause analysis (ordered hypotheses)

H1 (most likely): **cut chains that terminate on a curved boundary edge are not
split into the adjacent face's loop.** Boundary-crossing insertion is
`trim_face_circle_hits`-based (circle arcs only), so a cylinder cut that ends on
a NURBS top/bottom edge of a wall inserts no crossing vertex into the cap's loop.
The wall's cut edge then has no partner - exactly "edge used once" surfacing as
`result touches itself along an edge`. This is consistent with the polyline-only
result (evidence 3) and with the caps' 1036-point loops versus the walls' small
fragments.
H2: the two faces of a cut build their chains independently (each projects its
own uv chain), so point counts/ordering can differ even when endpoints agree,
defeating the assembler's exact shared-edge equality.
H3: cylinder grazing leaves sliver fragments (evidence 5) that cannot be paired
either way.

## Decisions

D1 (confirmed primary) - **One 3D cut chain per SSI curve.** Build each cut chain once per
`SsiCurve` in 3D from the trace segments, then project it into each face's chart
for that face's fragment loop. Both faces carry one identical payload (clamped
degree-one NURBS, knots {0,0,1,1,...}), which removes H2 for new cuts and
replaces the `4*tolerance` endpoint matching. Interior loop sampling stays in the
face chart as today.
D2 (only if a case still ends on a curved edge after D1) - **Boundary crossings on curved edges.** Generalize crossing insertion: for
each cut-chain endpoint that lands on a face boundary, locate the boundary edge
parameter (NURBS: 1D minimization of the point-to-curve distance along the edge
curve; circles: the existing hits) and split that edge, inserting the same 3D
vertex into both adjacent loops. This is the H1 fix. The plan opens with a
diagnostic task that must show the unpaired edge and its neighbouring loops
before any of this is written.
D3 - **Sliver policy.** A fragment is dropped only when every loop area is below
`tolerance^2` and it shares no boundary vertex with a kept fragment; otherwise
the boolean refuses rather than guessing. The coarse-tolerance refusal stays.
D4 - **Scope: cylinder cutters only.** Cone, sphere and torus keep explicit
refusals whose messages now name M4d-5c. The NURBS-operand gate message becomes
`boolean_solid_curved: NURBS operands need a plane or cylinder operand`.
D5 - **Tolerance window 1e-4 .. 1e-5**, same as M4d-5a; both must pass.

## Error table additions

- `unsupported` `boolean_solid_curved: NURBS operands need a plane or cylinder operand`
  (replaces the M4d-5a message).
- `unsupported` `boolean_solid_curved: cone cutters are deferred to M4d-5c`
  (replaces `cone operands only support plane cutters`).
- `unsupported` `boolean_solid_curved: sphere cutters are deferred to M4d-5c`
  (new; the seam-only chart path).
- `unsupported` `boolean_solid_curved: torus cutters are deferred to M4d-5c`
  (replaces the M3c-3 message for the NURBS pairing only; analytic torus pairs
  keep their current behaviour).
- `numeric_failure` `boolean_solid_curved: cut chain crosses a seam without a chart`
  (new, if a cylinder cut meets a seam that has no charted side).

## Tests

New `tests/unit/boolean_nurbs_cylinder_test.cpp`:
1. intersection of the teardrop prism with the cylinder above, tolerance 1e-5:
   `validate_topology` ok, tessellation watertight, volume within 1e-3 relative of
   a deterministic 64^3 lattice estimate over both operands' tessellations;
2. difference: volume = prism volume - intersection volume within the same bound;
3. union: volume = sum - intersection within the same bound;
4. determinism: two runs, equal counts and exactly equal volume;
5. tolerance sweep {1e-4, 1e-5}: both succeed, volume gap between them within
   1e-3 relative;
6. cylinder x box regression: 3 faces / 3 edges / volume pi*r^2*h within 1e-12
   relative;
7. refusals: cone, sphere, torus cutters against the prism each return the new
   messages above.

## Bench

`bench/bench_m4d5.cpp` gains a second workload row (prism x cylinder, same five
samples), so the doc's table and the CI bench cover the new path. Renaming the
target is out of scope.

## Non-goals

Cone, sphere and torus cutters; NURBS x NURBS; smooth (degree >= 2) cut-curve
fitting; closed cut chains; booleans where the cylinder axis is tangent to the
wall.

## Risks

- H1 may be wrong. The plan's first task is a diagnostic that prints the unpaired
  edge together with both adjacent loops; if it shows something else, D2 is
  revised before implementation.
- Grazing geometry yields many small fragments; if the sweep cannot pass at 1e-4
  even with D3, the window narrows to 1e-5 and the ADR records it.
- The lattice reference is coarse; acceptance uses 1e-3 relative plus monotone
  convergence between 1e-4 and 1e-5.

## Verification

`nurbs boolean:*` and the new cylinder lane green; the analytic boolean subset
green (24 cases / 619 assertions today); full Release gate green; bench numbers
recorded; ADR-0048, `docs/benchmarks/m4d5-nurbs-booleans.md` and architecture
sections 8.7 / 16.4 updated; a fresh whole-branch review before the PR.

## Appendix - probe recipe

`%TEMP%\geom_probe_m4d5b\build.bat` calls
`C:\Program Files\Microsoft Visual Studio\2022\Enterprise\VC\Auxiliary\Build\vcvars64.bat`
and then
`cl /nologo /std:c++20 /EHsc /O2 /I D:\ai_geometry\include probe.cpp /Fe:probe.exe >build.log 2>&1`.
`probe.exe <tolerance> <cylinder|sphere|torus|cone> <nurbs|box>` builds the
teardrop prism with `extrude_curved_profile`, the cutter with `make_cylinder` /
`make_sphere` / `make_torus` / `make_cone`, runs `boolean_solid_curved` with
`SolidBooleanOp::intersection`, and prints counts, `validate_topology`,
`detail::curved_solid_volume` and a deflection-1e-3 tessellation result. The
plane-gate bypass used for the experiment was two `false &&` prefixes in
`boolean_solid_curved.hpp` around the operand gate, reverted afterwards.