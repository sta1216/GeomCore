# M4n - Default-deflection union: canonical ring runs must close on the same parameter

Status: implemented and verified on `sdd/m4n-tessellation-sliver` (awaiting owner confirmation to commit/merge).

Branch: `sdd/m4n-tessellation-sliver` (from `master` `577b49f`).

## Problem

M4m fixed the coarse-tolerance (1e-3) healing of the NURBS slab cuts
`box_x0_slab` and `box_through_knot`. Its end-to-end test then found that the
union meshes at the default tessellation deflection (`1e-2`) contain one
non-manifold mesh edge even though the B-rep is valid:

```
prism = section_prism()
box   = make_box({0.0, -0.5, -1.0}, {2.0, 0.5, 3.0}, 1e-9)    // box_x0_slab
box   = make_box({0.5, -0.5, -1.0}, {2.0, 0.5, 3.0}, 1e-9)    // box_through_knot
boolean_solid_curved(prism, box, union, tol = 1e-3)
  -> faces 13, edges 33, validate_topology ok, volume within 1e-4 relative
  -> tessellate(deflection = 1e-2): one mesh edge is used four times
     x0_slab: (24, 4513); through_knot: (24, 4001)
```

The mesh is watertight at deflections `5e-3`, `2e-3` and `1e-3`; the issue is
specific to the coarsest sampling. At the time M4m temporarily checked the union
at deflection `1e-3` instead of weakening the watertightness contract. M4n fixes
the tessellator root cause and restores the default-deflection check.

Baseline 72-cell matrix (`%TEMP%\geom_probe_m4i\m4n_exp_probe.cpp`, 2 boxes x
tolerance {1e-3, 1e-5, 1e-7} x operation {difference, intersection, union} x
deflection {1e-2, 5e-3, 2e-3, 1e-3}; log `build-rel\m4n-base-matrix.log`):
`SUMMARY bad_cells=2 ok_cells=70`. The only bad cells are the two
`tol=1e-3 op=union defl=1e-2` cells (both `validate=1 bad=1 over=1 under=0`).

## Root cause

Instrumentation of temporary copies of `tessellate.hpp`
(`%TEMP%\m4n_dbg\geom\brep\tessellate.hpp`, not kept in the repository; logs
`build-rel\m4n-probe-stderr.log`, `build-rel\m4n-probe2-stderr.log`) on the
`x0_slab` union mesh gives the following chain.

1. The NURBS wall face 3 has a rectilinear outer ring of 681 points. Its trim
   follows the cylinder chart in three near-vertical segments
   `4512 -> 4513 -> 4514 -> 24`. `tessellate_canonicalise_ring_runs`
   (`include/geom/brep/tessellate.hpp:2026`) classifies them as one vertical
   run, computes the mean `u = 0.341067396897` of the start vertices
   4512/4513/4514 and writes it back to those three vertices only. The closing
   vertex 24 (the start of the next horizontal run) keeps its sampled
   `u = 0.341081465244`.
2. The last segment `4514 -> 24` therefore has `du = 1.4068e-5`,
   `dv = 8.863e-4`, both above `strip_eps = max(1e-12, 1e-6 * max(u_span,
   v_span)) = 2e-6`. `tessellate_trimmed_strip_triangles_impl` rejects the ring
   at its non-flat edge check (`tessellate.hpp:2158`, instrumented as
   `[m4n strip-viol] face 3 edge i=675 ...`).
3. `tessellate_trimmed_face` clears the strip output and falls back to
   `tessellate_trimmed_polygon_triangles` with the CDT path
   (`interior_edge = 0.282843`; instrumented as
   `[m4n poly-tri] face 3 cdt has_value=1`), using the canonicalised ring. The
   CDT keeps the thin triangles `(4514, 24, 4513)` and `(23, 4513, 24)`
   (`[m4n trimmed-poly]`, `[m4n trimmed-refined]`): the uv area ratio at the
   near-collinear boundary point is about `1e-4`, far above
   `kTrimmedCdtSliver = 1e-12`, and the point is not exactly collinear so the
   run expansion does not merge it.
4. The planar box face 9 (`y = 0.5`) ear-clips its outer ring with
   `triangulate_polygon2`. Starting from vertex 24 it accepts the tiny positive
   ear at the next boundary samples and emits `(24, 4514, 4513)`
   (`[m4n planar-raw] tri#0`). The two faces therefore share the same 3D
   triangle edge `(24, 4513)`: each face uses the diagonal twice on its own
   side, four uses in total. The B-rep topology (`validate_topology`) is valid;
   the defect is only the tessellator emitting a duplicate sliver on both
   faces.

## Design

D1. **The closing vertex of a canonical run takes the run's parameter too.**
In `tessellate_canonicalise_ring_runs`, after the run's start vertices have
been assigned `mean`, the vertex `cursor` that closes the run is assigned the
same coordinate on the run's axis (`u` for a vertical run, `v` for a
horizontal run). The mean itself is still computed over the start vertices
only. This is the only production change; it does not move any ring vertex in
3D (the ring positions are the shared vertex pool). A run judged rectilinear by
the canonicaliser now has the same coordinate on every vertex of the run,
including the far end of its last segment.

D2. **What is deliberately not changed.**
`tessellate_ring_rectilinear`, the strip decomposition and its `kStripEps`
classification, the CDT / ear-clip fallback, the exact-collinearity run
expansion, and the planar face path are unchanged. The sliver triangles are not
patched or filtered out after the fact; the strip path simply succeeds because
the ring's last segment is flat like the rest of the run. No boolean, healing,
open-chain curve matching, circle-healing contract, tolerance window or error
string is touched; the M4j two-phase healing and the M4k/M4l/M4m behaviour are
preserved.

D3. **Regression coverage.**
The M4m end-to-end test
`a coarse boolean tolerance heals NURBS slab runs without swallowing neighbours`
(`tests/unit/boolean_nurbs_closed_nurbs_chain_test.cpp`) checks all three
operations, both boxes, at the default `kTessellationDeflection = 1e-2` again;
the temporary `1e-3` union workaround and its comment are removed. A direct
test `trimmed tessellation: canonical ring runs include the closing vertex`
(`tests/unit/tessellate_trimmed_test.cpp`) calls
`tessellate_canonicalise_ring_runs` on a ring with drifting vertical and
horizontal runs and checks that the closing vertex of each run shares the
run's parameter. The baseline evidence for the end-to-end failure is the M4m
first-run log `build-rel\m4m-new-test.log` (union cells `count = 4` at the
default deflection) and the 72-cell matrix above.

## Verification

Commands are run from `D:\ai_geometry`; logs live under the untracked `build-rel\` directory.

- Temporary exploration (instrumented copies under `%TEMP%\m4n_dbg`, repository
  untouched):
  - `build-rel\m4n-probe2-stdout.log` / `m4n-probe2-stderr.log`: baseline probe
    `positions=4604 triangles=9204`, `bad edge (24,4513) uses=4 tris:
    t5177(f=3) t5357(f=3) t6669(f=9) t6670(f=9)`; face 3 `stripped 0` then CDT
    fallback; face 9 planar raw fan from 24.
  - Experiment exp2 (temporary header sets the closing vertex to the mean):
    `build-rel\m4n-exp2-stdout.log` / `m4n-exp2-stderr.log`:
    `positions=5196 triangles=10388 bad edges=0`; face 3 `stripped 1 triangles
    679`, no CDT; the planar face still fans from 24 but face 3 no longer emits
    the matching diagonal.
  - 72-cell matrix after exp2 (`build-rel\m4n-exp2-matrix.log`):
    `SUMMARY bad_cells=0 ok_cells=72`; baseline
    (`build-rel\m4n-base-matrix.log`): `SUMMARY bad_cells=2 ok_cells=70`.
- Repository implementation (`include/geom/brep/tessellate.hpp`, D1):
  - Green build: the first build (`build-rel\m4n-build-green.log`, job
    `pwsh-3f9b37d75a964966`) exited 1 after 1,579 s because the new direct test
    called `geom::tessellate_canonicalise_ring_runs` without the
    `geom::detail::` namespace (C2039/C3861); the header change and the other
    translation units had compiled. After the test fix, the test-only rebuild
    (job `pwsh-2f3208ae4a994d1f`, `build-rel\m4n-build-green2.log`) exited 0 at
    18:51:03, 74 s.
  - New tests (`build-rel\m4n-new-test.log`):
    `.\build-rel\tests\Release\geom_tests.exe --test-case="a coarse boolean tolerance heals NURBS slab runs without swallowing neighbours,trimmed tessellation: canonical ring runs include the closing vertex" --no-version *> build-rel\m4n-new-test.log`
    exited 0 in 23 s: 2 cases passed, 88,593 assertions passed, 0 failed,
    1,407 skipped.
  - Official-header 72-cell matrix (`m4n_exp_probe_official.exe`, build 45 s,
    run 70 s, `build-rel\m4n-official-matrix.log`): `SUMMARY bad_cells=0
    ok_cells=72` (baseline `build-rel\m4n-base-matrix.log`: `bad_cells=2
    ok_cells=70`).
  - Official-header 54-cell probe matrix (`m4l_probe_official.exe`, build 47 s,
    run 89 s, `build-rel\m4n-probe-build.log`, `build-rel\m4n-probe-matrix.log`):
    54 cells, 42 ok / 12 refused, unchanged from M4m; the remaining 12 are the
    nine `box_caps_coplanar` cells (`coplanar face contact is not supported yet`)
    and the three `box_tangent` differences (`boolean_solid_curved: result is
    empty`).
  - Targeted files (`build-rel\m4n-target-summary.log`, per-file logs
    `build-rel\m4n-target-*.log`), all exit 0: tessellate_trimmed 19/19
    (42,129 assertions, 4.2 s), tessellate_planar 19/19 (315, 0.1 s),
    tessellate_curved 11/11 (6,810, 0.1 s), nurbs_tessellate 7/7 (1,483,
    1.9 s), boolean_nurbs_closed_chain 5/5 (3,367, 66.5 s),
    boolean_nurbs_closed_nurbs_chain 10/10 (383,434, 175 s), cone 12/12
    (136,465, 109.8 s), cylinder 10/10 (107,27.8 s), plane 9/9 (71, 18.1 s),
    QA corpus `brep: boolean_solid_curved QA corpus` 1/1 (143, 45.8 s).
- Full Release suite (job `pwsh-aa5a71f6063d46af`, 2026-12-16
  19:04:22-19:25:32):
  `& .\build-rel\tests\Release\geom_tests.exe --no-version *> build-rel\verify-full-m4n.log`
  exited 0 in 1,270 s:
  `test cases: 1407 | 1407 passed | 0 failed | 2 skipped`,
  `assertions: 1211604 | 1211604 passed | 0 failed`, `Status: SUCCESS!`.
  Against the M4m master baseline (1,406 cases / 1,199,988 assertions, 2
  skipped) this is +1 case and +11,616 assertions: the new direct canonicalise
  case plus the tightened end-to-end test (all three operations at the default
  deflection, including the union cells).
- Red evidence before the fix: `build-rel\m4m-new-test.log` (the M4m first run,
  exit 1, union cells `count = 4` at default deflection) and
  `build-rel\m4n-base-matrix.log` (2 bad cells of 72).

## Limits left open

- The canonicaliser still averages only the start vertices of each run; the
  closing vertex inherits that mean rather than participating in it. This keeps
  the existing numerical behaviour for the rest of the run (and matches the
  exp2 experiment) at the cost of a one-sample asymmetry at run joints.
- `tessellate_canonicalise_ring_runs` deliberately accepts charts where
  segments drift by at most `kSlantRatio = 1e-2`; geometry that is genuinely
  slanted beyond that still returns false and takes the CDT / ear-clip path.
  M4n does not add a general near-collinearity filter to the ear clipper or
  CDT.
