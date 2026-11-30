# M4d-4 — NURBS-curve section boundaries

- **Date**: 2026-11-30
- **Commit**: `sdd/m4d4` (`e924880` … this commit)
- **Compiler**: MSVC 19.44.35217 /std:c++20 /O2 GEOM_WERROR=ON
- **Machine**: Windows 10 Enterprise 22H2 / Intel i7-8550U 4C/8T
- **Benchmark**: `bench/bench_m4d4.cpp`, `geom_bench_m4d4.exe`

## Workload

A spline teardrop prism: a section of four segments — two quarter arcs of
radius 1 centred at the origin, from `(-1, 0)` through `(0, -1)` to `(1, 0)`, and
two cubic Bézier sides closing the loop through `(0, 1.6)` — extruded by 3 along
`+z` at a tolerance of `1e-7`.

The section area is `pi/2 + 2.662` (half disk plus the two cubic Green terms),
rounded to `4.232796326795`, so the prism volume is `(pi/2 + 2.662) * 3 =
12.698388980385`. The benchmark asserts the section area to `1e-12` relative,
validates the assembled topology, and measures the volume with
`detail::curved_solid_volume` at volume tolerance `1e-6`, which must match the
closed form to `1e-6` relative. Five samples per column, min/median/max in
milliseconds; any failure exits with code 2.

The solid has 6 faces and 12 edges (prism over a 4-segment loop). Both caps carry
NURBS curve edges, the walls are tensor-product NURBS patches.

## Results

| Workload | Assemble (ms) | Volume (ms) |
| --- | --- | --- |
| Spline teardrop prism, h 3, tol `1e-7` | 496.688 / 517.247 / 675.160 | 1,425.958 / 1,477.206 / 1,868.691 |

Volume: measured `12.698388638812`, expected `12.698388980385`, relative error
`2.7e-8`.

There is no tessellation column: `tessellate` rejects the solid with
`unsupported "tessellate: only line and circle edges are supported"`, because
the edge sampler only consumes lines, circles and degree-1 polyline NURBS, and
the NURBS walls go through the trimmed path, which requires a rectilinear `uv`
boundary that a spline cap never has. `mass_properties` fails with the same
message for the same reason. Volume is the only closed-form measurement that
works on this shape; that gap is recorded in ADR-0048 as follow-up work.

The `2.7e-8` residual is the pcurve chord error, not a quadrature error: the cap
boundary is stored as sampled chords, so the measured cap area is short by about
`6.7 * tolerance` per unit of boundary length. At `1e-7` that is `2.7e-8`
relative on the volume; at `1e-9` the same solid measures `2.4e-9` relative but
costs about 60 s per extrude-plus-volume in the Debug diagnostics run (14.5 s
extrude, 4.7 s `face_loops_uv`, 43.9 s volume), against about 20 s at `1e-7` and
13 s at `1e-6`. Most of that cost is a fixed `4^6`-panel quadrature per wall
triangle in `curved_solid_volume`, independent of the sample count, so the tests
and this benchmark sit at `1e-7` assembly / `1e-6` volume tolerance.

A straight rectangle section extruded through the same generator measures
`1.98e-12` relative, which is what isolates the residual to curved-boundary
sampling rather than to the generator or the integrator.

## Test evidence

- `*nurbs profile*`: 13 cases / 69 assertions, exit 0 — teardrop and notch
  prisms, clockwise section normalisation, wide `[0, 10]` knot range
  renormalisation, straight rectangle exactness, determinism and the rejection
  paths.
- `*nurbs*,*curved_profile*,*volume*`: 110 cases / 1,540 assertions, exit 0.
- Full Release (the gate): 1,296 cases / 686,369 assertions, 0 failed, 0 skipped,
  exit 0 (827.7 s).

## Scope

M4d-4 lets a section segment be an exact NURBS curve: `curved_profile_area`
integrates the spline Green term, `assemble_curved_solid` carries NURBS edge
payloads with a fixed `v0 -> v1` orientation and matching in either direction,
the pcurve sampler refines every failing interval per round, and
`extrude_curved_profile` / `loft_curved_sections` build solids from such sections
with a closed rejection contract. Out of scope: booleans on these solids
(M4d-5), tessellation and mass properties of degree-2-or-higher NURBS edges,
single closed NURBS curve sections, unequal-weight lofts and periodic sections.
See [ADR-0048](../adr/0048-nurbs-section-boundaries.md).

## Reproduce

```bash
cmake -S . -B build-bench -DGEOM_BUILD_BENCH=ON -DGEOM_BUILD_TESTS=OFF -DGEOM_WERROR=ON
cmake --build build-bench --config Release --target geom_bench_m4d4
./build-bench/Release/geom_bench_m4d4
```
