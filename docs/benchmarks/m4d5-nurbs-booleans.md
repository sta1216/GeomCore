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

## Reproduce

```
cmake -S . -B build-bench -DGEOM_BUILD_BENCH=ON -DGEOM_BUILD_TESTS=OFF -DGEOM_WERROR=ON
cmake --build build-bench --config Release --target geom_bench_m4d5
build-bench/Release/geom_bench_m4d5.exe
```
