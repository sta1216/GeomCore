# M4d-3 — NURBS-bounded solids

- **Date**: 2026-11-29
- **Commit**: `sdd/m4d3` (`dba8434` … this commit)
- **Compiler**: MSVC 19.44.35217 /std:c++20 /O2 GEOM_WERROR=ON
- **Machine**: Windows 10 Enterprise 22H2 / Intel i7-8550U 4C/8T
- **Benchmark**: `bench/bench_m4d3.cpp`, `geom_bench_m4d3.exe`

## Workload

A regular hexagonal prism, side 2, height 3, bounded by NURBS patches: two planar
caps and one bilinear patch per side (20 triangles in the tessellation). Its
volume is `1.5*sqrt(3)*side^2*height`, so the measurement checks the quadrature
against a closed form. Five samples per column, min/median/max in milliseconds.

The second, slower workload used in the ADR is the capsule prism: a section of
four straight segments and four quarter arcs, built from `capsule_profile`
(volume `33.424777960738`). Its walls are curved, so it takes the full sagitta
refinement; it is reported below as a single measurement rather than a bench
target, because it needs the section fixture from the test support headers.

## Results

| Workload | Assemble (ms) | Tessellate (ms) | Volume (ms) |
| --- | --- | --- | --- |
| Hexagon prism, side 2, h 3 | 0.650 / 0.667 / 0.973 | 0.787 / 0.808 / 0.912 | 0.503 / 0.548 / 0.853 |

Volume: measured `31.176914536176`, expected `31.176914536240`, relative error
`2.0e-12`.

Arc-walled cost (capsule prism, `curved_solid_volume`, tolerance `1e-9`): about
**3.4 s** per call, volume `33.424777960738` against the analytic
`curved_profile_area(capsule) * 3`, relative error `9.3e-13`.

Numbers move by up to ~30% when the machine is busy (a measurement taken while a
Release build was running came out `1,102 ms` for the hexagon volume before the
refinement rule changed), so only idle measurements are quoted.

## Test evidence

- `*nurbs measure*`: 4 cases / 27 assertions, exit 0 — bilinear cube (volume 1,
  centroid 0.5), hexagonal prism (`1.5*sqrt(3)*4*3` at 1e-10), capsule prism
  (`A*h` at 1e-10), concave L-shaped hexagon prism (`0.75*side^2*height` at
  1e-10).
- `*nurbs projection*`: 9 cases / 102 assertions — round trips on a bilinear and
  a rational arc patch, far-seed corner, and the five rejection paths.
- `*nurbs assemble*`: 6 cases — bilinear cube (8 vertices / 12 edges / 6 faces),
  six retained patches, same-surface comparison, edge misuse, `heal_brep`
  rejection, rounded square prism (10 surfaces).
- `*nurbs tessellate*`: 3 cases / 64 assertions — watertight cube, triangle count
  monotone in the deflection, no unsupported-surface rejection.
- `*curved_profile*`: 6 cases / 11 assertions — closed loop, contiguity, arc
  degeneracy and the exact capsule / rounded-square / mirrored areas.
- Full Release (the gate): 1,270 cases / 686,235 assertions, 0 failed, exit 0.

## Scope

M4d-3 makes a NURBS patch a bounding surface: point inversion, uv projection with
domain and singularity checks, assembly, tessellation, volume and mass
properties, plus the mixed line/arc section type used to build the fixtures.
Generators (`sweep_surface`, `loft_surface` over NURBS), periodic charts, NURBS
section boundaries and healing stay out; see
[ADR-0047](../adr/0047-nurbs-surface-pipeline.md).

## Reproduce

```bash
cmake -S . -B build-bench -DGEOM_BUILD_BENCH=ON -DGEOM_BUILD_TESTS=OFF -DGEOM_WERROR=ON
cmake --build build-bench --config Release --target geom_bench_m4d3
./build-bench/Release/geom_bench_m4d3
```
