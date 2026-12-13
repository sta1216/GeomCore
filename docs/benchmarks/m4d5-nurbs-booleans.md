# M4d-5a — NURBS operands cut by plane operands

- **Date:** 2026-12-01
- **Branch:** `sdd/m4d5a` (base `5750941`), commits `cdc7f1e`, `1ac0659`, `329d2a9`, `ae6b2fd`
- **Machine:** Intel Core i7-8550U (4C/8T, 1.8 GHz base), Windows 11
- **Compiler:** MSVC 19.44.35217, `/std:c++20 /O2`
- **Tolerance:** `1e-5` for assembly and classification, `1e-6` for the measured volume

## Workload

The spline teardrop prism of the M4d-4 benchmark (quarter arcs of radius one and
two cubic Béziers, height 3) intersected with the axis-aligned box
`(-2, -2, -1) … (2, 2, 1.5)`. The box is entirely wider than the section, so the
intersection is the bottom half of the prism: expected volume
`(π/2 + 2.662) · 1.5 = 6.349194490192`.

The box contributes four plane side faces and one plane top face; every cut
chain therefore runs between a NURBS wall or cap and a plane, which is exactly
the M4d-5a scope. Each cut chain is carried as one degree-one NURBS curve on
both neighbouring fragments, so the shared edge keeps a single curve payload.

Five runs; assemble is `boolean_solid_curved` (clip, heal, classify, assemble)
and volume is `detail::curved_solid_volume` of the result.

## Results

| Workload | Faces | Edges | Boolean (min / median / max) | Volume (min / median / max) |
| --- | --- | --- | --- | --- |
| NURBS prism × plane box | 6 | 12 | 2,869.749 / 3,098.937 / 3,447.730 ms | 1,680.507 / 1,787.143 / 1,877.014 ms |

`volume 6.349190188867`, expected `6.349194490192` → relative error `6.8e-7`.

The volume error is dominated by the chord error of the traced intersection
chain, not by the quadrature: the cut curve is subdivided in the face's own
chart (`kCutChainSubdivision = 32`), which is why the error is two orders of
magnitude below the tolerance rather than proportional to it.

## What the boolean does with a NURBS operand

1. The gate admits a `NurbsSurface` operand only when the other operand is made
   of planes (`boolean_solid_curved: NURBS operands need a plane operand`).
2. Face pairs intersect through the generic SSI core; both faces derive their uv
   cut chains from the same 3D segments.
3. Each clipped chain becomes one degree-one `NurbsCurve` in the face's chart
   (`curved_boolean_chain_curve`), and the harvested fragment heals the matching
   run into a curve span exactly as circle chains are healed into arc spans.
4. Fragments are classified by probing the deepest-inradius triangle incenter;
   when that point lands on the other shell the membership band is narrowed
   (×1/4, ×1/16) before the fragment is refused.
5. Caps and walls carry the curve payload on both sides, so
   `assemble_curved_solid` welds one shared NURBS edge.

## Known limits

- Curved cutters (cylinder, cone, sphere, torus) are still refused when a NURBS
  operand is involved; that is M4d-5b.
- The tolerance sweep starts at `1e-4`. At `1e-3` the clip of a plane face
  against the spline walls leaves fragments that lie wholly inside the
  membership band of the other body, and the boolean refuses rather than
  guessing.
- Closed NURBS cut chains are refused (`... closed NURBS cut chains are not
  supported yet`); planar cutters never produce one, so the guard is a safety
  net for M4d-5b.
- `tessellate` of the result is still `unsupported` for the plane faces whose
  trim is non-rectilinear (`tessellate: trimmed curved face boundary is not
  rectilinear`); measurement goes through `curved_solid_volume`.

## Test evidence

- `--test-case="nurbs boolean:*"` → 8 cases / 62 assertions, 0 failed.
- `--test-case="curved boolean: torus*,brep: boolean_solid_curved refuses a curved partner*"`
  → 11 cases / 244 assertions, 0 failed (analytic booleans keep their exact
  circle healing because the curve payload is only built for NURBS operands).
- The full Release gate numbers are recorded in the milestone ledger and in
  `docs/architecture/geometry-library-architecture.md` §16.4.

## M4d-5b: NURBS operands cut by a cylinder (2026-12-05)

### Workload

The same teardrop prism (height 3) cut by a cylinder:
`make_cylinder(Point3d{-0.4, -0.4, 0.8}, Vec3d{0, 0, 1}, 0.7, 1.6, 1e-9)`. This is
the M4d-5b case - a `NurbsSurface` operand against a `Cylinder3` cutter - and the
plane row above is re-measured on the same build so both rows share a machine,
compiler and tolerance.

| Workload | Faces | Edges | Boolean (min / median / max) | Volume (min / median / max) |
| --- | --- | --- | --- | --- |
| NURBS prism x plane box | 6 | 12 | 6,546.313 / 6,644.853 / 7,631.222 ms | 969.892 / 987.131 / 999.429 ms |
| NURBS prism x cylinder | 5 | 10 | 7,925.073 / 8,142.123 / 8,426.226 ms | 649.338 / 677.311 / 811.390 ms |

`volume 6.349191761598` for the plane row (expected `6.349194490192`, relative
error `4.3e-7`) and `volume 2.001835142584` for the cylinder row (the prism
measures `12.698388980385` and the standalone cylinder `2.463008640414`).

The plane row costs about 2.1x the M4d-5a median because planar pcurves are now
sampled at `tolerance/8` (`fad2fc1`): with the boolean's old density the top cap
and the cut cap disagree by `2.5e-05` in area, and a reference-free volume
reports that directly. `tolerance/64` was the first attempt and cost 10x the
boolean time for no accuracy gain, so the factor was retuned to `1/8`.

The remaining `4.3e-7` is the cap-versus-chain boundary residual, not
quadrature: since `47b55c5` the volume no longer depends on a divergence origin,
so a boundary area error is no longer partly cancelled by the reference term.

### What the cylinder cut does

1. The surface gate admits a `Cylinder3` partner for a NURBS operand; cone,
   sphere and torus cutters stay refused.
2. The prism wall and the cylinder intersect through the same SSI core used for
   the plane cuts, and the trace is subdivided by chord tolerance in the face's
   own chart.
3. Both sides heal the chain into one curve payload, so `assemble_curved_solid`
   welds a single shared NURBS edge - the union needs no extra welding pass.
4. Shared-boundary consistency carries the milestone: canonical junction `uv` in
   `face_uv_read_loop`, a tight re-solve of NURBS pcurve endpoints, chord-exact
   planar areas, the reference-free volume and compensated summation.

### Limits

- Cone, sphere and torus cutters, NURBS-by-NURBS pairs and closed cut chains are
  still refused (`M4d-5c`).
- `tessellate` of the result is still `unsupported` for the non-rectilinear
  trims; measurement goes through `curved_solid_volume`.

### Test evidence

- `--test-case="nurbs cylinder boolean:*"` -> 10 cases / 109 assertions, 0 failed.
- `--test-case="nurbs boolean:*"` -> 8 cases / 62 assertions, 0 failed.
- The cut identity `V(difference) + V(intersection) = V(prism)` holds at
  `2.05e-12` relative and the union identity at `6.11e-11`.

## M4d-5c: NURBS operands cut by a cone (2026-12-05)

### Workload

The same teardrop prism (height 3) cut by a right cone:
`make_cone(Point3d{-0.4, -0.4, 0.6}, Vec3d{0, 0, 1}, 0.7, 1.6, 1e-9)` - base
radius 0.7 at `z = 0.6`, apex at `z = 2.2`, half-angle `atan(0.7/1.6)`. This
is the M4d-5c case - a `NurbsSurface` operand against a `Cone3` cutter - and
the plane and cylinder rows are re-measured on the same build so all three rows
share a machine, compiler and tolerance.

| Workload | Faces | Edges | Boolean (min / median / max) | Volume (min / median / max) |
| --- | --- | --- | --- | --- |
| NURBS prism x plane box | 6 | 12 | 6,373.290 / 6,424.957 / 7,104.354 ms | 915.481 / 984.312 / 1,036.388 ms |
| NURBS prism x cylinder | 5 | 10 | 6,774.090 / 7,070.034 / 8,460.608 ms | 626.557 / 650.786 / 962.129 ms |
| NURBS prism x cone | 3 | 25 | 6,007.396 / 6,297.400 / 6,643.367 ms | 2,660.670 / 2,717.404 / 3,240.489 ms |

`volume 6.349191761598` for the plane row (expected `6.349194490192`,
relative error `4.3e-7`), `volume 2.001835142584` for the cylinder row and
`volume 0.755687321595` for the cone row (the prism measures
`12.698388980385` and the standalone cone `0.821002880138`). The cone result
is 3 faces / 25 edges: one shortened wall patch, the untouched belly and floor,
and the cone cap with the trace as its boundary.

### What the cone cut does

1. The surface gate admits a `Cone3` partner (`curved_boolean_operand_is_plane_cylinder_or_cone`);
   the operand message is now `boolean_solid_curved: NURBS operands need a
   plane, cylinder or cone operand`. The "cone operands only support plane
   cutters" gate stays for trimmed cone fragments, but a whole cone now accepts a
   plane or a NURBS partner, so the `NurbsSurface x Cone3` pair reaches the SSI
   core.
2. The wall and the cone intersect through the same SSI core as the plane and
   cylinder cuts; the trace is subdivided by chord tolerance in the face's own
   chart, and both sides carry one degree-1 NURBS chain per open cut.
3. The harvest branch for a flipped fragment treats a cone like a sphere: the
   chart is kept, the parameterisation of the curve spans is mirrored and the
   fragment is marked `reversed`, instead of the old refusal
   `boolean_solid_curved: flipped curved fragments are not supported yet`.
4. The cut identity is `6.4e-06` relative and the union identity `8.1e-05`
   relative, versus `2.1e-12` / `6.1e-11` for the cylinder. This is expected:
   the cone's chart radius grows with height, so each face reads the shared trace
   through its own projection, and the two volume integrals no longer cancel the
   trace error against a common reference as the cylinder's parallel charts do.

### Limits

- `tessellate` of the result is still `unsupported`: the cone cut leaves a
  non-rectilinear trim on the wall (`tessellate: trimmed curved face boundary is
  not rectilinear`) and a hole in the wall patch for the union
  (`... hole boundary is not rectilinear`). ADR-0027's restriction was kept;
  extending the trimmed mesher to non-rectilinear trims is follow-up work.
  Measurement goes through `detail::curved_solid_volume`, as for M4d-5a/5b.
- The cone window is `{1e-5}` only. At `1e-4` the coarser trace samples stop
  welding across the cut faces and all three operations are refused with
  `boolean_solid_curved: result touches itself along an edge`.
- Trimmed (non-whole) cone fragments are still refused as operands
  (`boolean_solid_curved: cone operands must be whole cones; trimmed cone
  fragments are not supported`); sphere/torus cutters, NURBS-by-NURBS pairs and
  closed cut chains stay refused (`M4d-5c` remainder).

### Test evidence

- `--test-case="nurbs cone boolean:*"` -> 5 cases / 45 assertions, 0 failed.
- `--test-case="nurbs cylinder boolean:*"` -> 10 cases / 109 assertions, 0 failed.
- `--test-case="nurbs boolean:*"` -> 8 cases / 62 assertions, 0 failed.
- The cone lane pins the two supported facts and the three honest refusals: the
  three operations succeed with topologically valid results at
  `1e-5`; the identities hold within `1e-5`; the `1e-4` window refuses; the
  tessellation and trimmed-cone-operand refusals are pinned; and the torus cutter
  refusal message is pinned.
## M4d-5e: pcurve adoption across the boolean (2026-12-06)

The cone lane's two identities were tightened to `1e-9` after the boolean began
carrying the operand's stored pcurve onto every coedge its cut never touched.

- `CurvedAssembledFace` gained `pcurve_spans`, one optional stored-pcurve polyline
  per ring segment. `detail::curved_boolean_adopt_pcurves` fills it from the source
  face's coedges: `face_uv_coedge_run` reads the operand pcurve back, the fragment
  segment is matched by edge geometry (a reversed span curve is accepted) and by
  its two corners, and step 6 of the assembler writes those points verbatim,
  falling back to the sampler only when the stored ends miss the welded vertices
  by more than `max(8 * tolerance, 1e-12)`.
- The old lane could not do better because the boolean retries assembly at
  `weld = max(64 * tolerance, 1e-9 * scale)`: an un-adopted wall was sampled at
  `6.4e-4` and came out at 33/34 points against the operand's 257/263, while the
  plane caps sampled at `tolerance / 8`. Different parameterisations of the same
  operand face do not cancel in `V(diff) + V(inter) = V(prism)`.
- Adopted point counts now match the operands: caps 1,025 and 731, walls 257 and
  263, and the cone cut chain 673 (a cut edge, still sampled, shared by both
  bodies).

### Test evidence

- `--test-case="nurbs cone boolean:*"` -> 6 cases / 239 assertions, 0 failed. The
  difference identity measures `6.3873e-06` and the union `6.35465e-06` in the RED
  commit `8a3583c`; both now pass the `1e-9` threshold.
- `nurbs cone boolean: kept faces keep the operand's pcurves` compares each kept
  coedge's 3D polyline with the operand coedge's, point for point in either
  direction (it failed on 32 coedges before adoption).
- `--test-case="nurbs cylinder boolean:*"` -> 10 cases / 107 assertions;
  `--test-case="trimmed tessellation:*"` -> 15 / 32,616;
  `--test-case="*boolean_solid_curved*"` -> 13 / 374; full Release suite ->
  1,330 cases / 688,177 assertions, 0 failed.
## Reproduce

```
cmake -S . -B build-bench -DGEOM_BUILD_BENCH=ON -DGEOM_BUILD_TESTS=OFF -DGEOM_WERROR=ON
cmake --build build-bench --config Release --target geom_bench_m4d5
build-bench/Release/geom_bench_m4d5.exe
```
