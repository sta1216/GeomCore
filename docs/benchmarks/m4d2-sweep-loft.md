# M4d-2 faceted sweep and loft

- Date: 2026-11-29
- Commit: `sdd/m4d2` (`9ae7a34`, `b1d57dd`, `56b7944`, `eb1d2a8`, plus the docs commit)
- Compiler: MSVC 19.44.35217, `/std:c++20 /O2`, `GEOM_WERROR=ON`
- Machine: Windows 10 Enterprise 22H2, Intel Core i7-8550U (4C/8T), 16 GB
- Benchmark: `bench/bench_m4d2.cpp` (`geom_bench_m4d2`)

## Workload

- **Sweep**: 128-gon profile of radius 1 swept along a degree-3 NURBS path that
  turns a quarter circle in XY while rising 5 units in Z, total length ~20.
  `facet_tolerance = 0.01`, `tolerance = 1e-9`. The sampler produced 47 stations.
- **Loft**: a 2×2 square at `z = 0` to a 1×1 square shifted to `(0.5, 0.5)` at
  `z = 2`, `tolerance = 1e-9`.
- Five samples per workload; each sample is validated (topology, positive volume,
  non-empty tessellation) and any failure exits 2.

## Results

| Workload | min (ms) | median (ms) | max (ms) |
| --- | ---: | ---: | ---: |
| sweep 128-gon, 47 stations | 853.428 | 920.875 | 940.076 |
| loft 2×2 → 1×1 square | 0.144 | 0.154 | 0.225 |

Sweep volume: `65.131432`. One run of the benchmark:

```
sweep 128-gon on a spline path: min 853.428 ms, median 920.875 ms, max 940.076 ms
  stations 47, volume 65.131432
loft square to square: min 0.144 ms, median 0.154 ms, max 0.225 ms
```

Numbers are one machine, one run; treat them as an order of magnitude. Three
consecutive runs on an idle machine gave sweep medians of 920.875, 957.783 and
889.015 ms (loft medians 0.154, 0.193, 0.178 ms), so the run-to-run spread is
about 8%. The sweep is dominated by the station count (47 stations × 128 edges ×
2 triangles ≈ 12k facets) and by the self-intersection certificate, which
pre-filters owner pairs by bounding box before the triangle classifier. Lowering
`facet_tolerance` to `0.1` cuts the station count and the cost roughly linearly.

## Test evidence

- Debug `*sweep*,*loft*,*faceted*`: 36 cases / 353 assertions, 0 failed, exit 0.
- Debug M4d-1 lane `*extrude*,assemble:*,*triangulate2*`: 50 cases / 10,467
  assertions, 0 failed, exit 0 (the new members and the certificate did not
  regress the extrusion path).
- Full Release (the gate): 1,242 cases / 685,998 assertions, 0 failed, exit 0
  (`.\build\tests\Release\geom_tests.exe`).

## Scope

Planar-faceted pipe sweeps over arbitrary NURBS paths, and lofts between two
parallel profile sections with matching ring structures. Exact NURBS wall
surfaces, more than two loft sections, twist control, unequal ring counts and
edge-chain sweeps are out of scope (ADR-0046).

## Reproduce

```powershell
cmake -S . -B build-bench -DGEOM_BUILD_BENCH=ON -DGEOM_BUILD_TESTS=OFF -DGEOM_WERROR=ON
cmake --build build-bench --config Release --target geom_bench_m4d2
.\build-bench\Release\geom_bench_m4d2.exe
```
