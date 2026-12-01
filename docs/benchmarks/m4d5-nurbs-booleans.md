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

- `--test-case="nurbs boolean:*"` → 7 cases / 51 assertions, 0 failed.
- `--test-case="curved boolean: torus*,brep: boolean_solid_curved refuses a curved partner*"`
  → 11 cases / 244 assertions, 0 failed (analytic booleans keep their exact
  circle healing because the curve payload is only built for NURBS operands).
- The full Release gate numbers are recorded in the milestone ledger and in
  `docs/architecture/geometry-library-architecture.md` §16.4.

## Reproduce

```
cmake -S . -B build-bench -DGEOM_BUILD_BENCH=ON -DGEOM_BUILD_TESTS=OFF -DGEOM_WERROR=ON
cmake --build build-bench --config Release --target geom_bench_m4d5
build-bench/Release/geom_bench_m4d5.exe
```
