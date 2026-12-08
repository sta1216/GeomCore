# M4d-7b: periodic trim windows and the mesher's convergence - design

Status: proposed (2026-12-07). Predecessors: M4d-7 Tasks 1-2 (delivered),
M4d-6 (trimmed curved-face mesher, partially delivered), ADR-0049.

## Intent

Close the deferred half of M4d-6: make `tessellate` mesh the same trimmed curved
faces that `mass_properties` now weighs, so the cone lane's deferred case
("nurbs cone boolean: the mesh is still deferred") can require a mesh instead of
a refusal.

M4d-7 split into two halves during execution. The mass half (Part 1 ring
splitting and the diagnosis of the 19.5% residual) shipped in `c31696c`,
`8d27c55`, `e5243c6`. The mesh half was found to be blocked by a different
defect than the design assumed, and that defect is what this spec covers.

## What M4d-7 already settled

- The 19.5% mass residual was not a mis-signed piece and not the step floor. It
  was a folded chart window: `trimmed_build_ring` unwrapped a loop vertex across
  the cone's collapsed apex row with `trimmed_unwrap_u`, whose whole-period tie
  rounds to `-1`, folding `(2*pi, v_apex)` onto `(0, v_apex)`. The duplicate
  erase then dropped it, and the ring bounded the seam sliver instead of the
  cavity wall. `trimmed_collapsed_period_step` now preserves that step, the ring
  is `n=365 twice_area=+17.887450558`, and mass weighs
  `difference 11.943078304435467` against the independent analytic
  `11.943115325352016` (3.1e-6 relative).
- Acceptance for mass is the analytic reference at `1e-4`, not
  `detail::curved_solid_volume` at `1e-7`: the two integrators differ by 5.5e-4
  on the small intersection body, so the original bound was unreachable in
  principle. `curved_solid_volume` is right to its own deflection, which the
  tests keep as a `1e-3` cross-check.
- The Part 1 self-intersection the M4d-7 design saw - between edge 1
  `(-1.027673, 0) -> (-1.052914, 0.026211)` and edge 21
  `(-3.641443, 0.044500) -> (2.598469, 0)` - was that folded sliver's closing
  chord, not a real tangency in the trim ring. The splitter is
  still useful (a genuinely pinched ring reaches it) and its unit tests are
  valid, but it is not what blocked the mesher.

## What blocks the mesh path

Measured on the cone lane at deflection `1e-3`, with the constrained-Delaunay
mesher (`detail::triangulate_trimmed_domain_cdt`, written and validated during
M4d-7 but not yet committed) wired into `tessellate_trimmed_polygon_triangles`:

1. The mesher itself works. The difference body's holed NURBS wall
   (66-sample outer ring plus a 693-sample hole) meshes to 685 triangles whose
   area equals the ring area to 1e-9; the intersection body's cone chart
   (693-sample ring) meshes to 681 triangles. Collinear ring runs are dropped
   from the CDT input and fanned back by `tessellate_expand_trimmed_runs`, so the
   boundary stays the shared wireframe and no constraint edge is ever split.
2. The difference body's cone-chart ring at `1e-3` is not a simple polygon:
   `53 samples, 30 kept, raw_pieces=4, crossings=3`, and `cdt2` refuses with
   `cdt2: constraints intersect`. The ring spans `u [-3.6414, +2.5985]` = 6.2399
   (one period minus 0.0437) and its closing edge runs the whole chart, so the
   edge `(-1.0277, 0) -> (-1.0529, 0.0262)` crosses it. At `1e-5` the same ring
   has 365 samples and is simple, which is why the direct-CDT probe was clean.
3. Root cause of (2): the window's top row is the collapsed cone apex, a single
   3D point. `tessellate_trimmed_face` builds rings from
   `tessellate_edge_positions` and skips a sample whose position index repeats
   the previous one (`if (!ring.positions.empty() && ring.positions.back() ==
   index) continue;`), so the apex row's second copy - the one at the far seam -
   is discarded and the ring closes across the chart. The ring trace matches
   that mechanism: the ring holds the apex once (`(0, 1.6)`) and has no
   `u = 2*pi` column at all, although the face's loop carries the apex segment
   `(0, 1.6) -> (2*pi, 1.6)` (`probe_runs`, run 2). The mass path already
   handles this case (`trimmed_expand_collapsed_side` inserts
   `Point2d{previous[0], apex_v}` and `Point2d{next[0], apex_v}` copies);
   `tessellate_trimmed_face` has no equivalent, and
   `tessellate_split_periodic_ring` only fires when a position index repeats,
   which a collapsed row never does.
4. Refinement does not converge yet. After the ring is simple the sag loop still
   exhausts its budget (`splits=56768 budget=56768`), and the union body meshes
   at `1e-3` with `open=114` edges, i.e. it is not watertight. Both are open and
   cannot be judged until every ring is simple.

## Part A: collapsed-row window expansion

In `tessellate_trimmed_face`, stop treating a repeated position as a duplicate
when the sample sits on a collapsed chart row, and give the row its two seam
copies:

- A repeated position index is kept when `detail::trimmed_collapsed_v(projection,
  sample[1])` holds, so the apex row's far copy survives with its unwrapped `u`.
- After the loop is walked, run a `tessellate_expand_collapsed_row(ring,
  projection)` pass mirroring `trimmed_expand_collapsed_side`: for every sample
  on a collapsed row, insert `Point2d{previous[0], v}` before it and
  `Point2d{next[0], v}` after it, both carrying the apex sample's position
  index. The window then closes inside the chart, the apex stays one welded
  vertex, and the ring is a simple polygon spanning exactly one period.
- The expansion is vertical-only, i.e. it assumes the collapsed row is a line of
  constant `v`: a cone apex and a sphere pole. A hypothetical collapsed column
  is out of scope (Part B's seam cut covers the wrapping rings that remain).

## Part B: periodic seam cut for rings that still wrap

After Part A a ring can still wrap the chart when the trim curve itself crosses
the seam (a window whose apex row is not part of the loop). Then:

- Detect the wrap from the u drift, not from repeated positions: a ring wraps
  when the sum of its positive u steps is within a quarter period of a whole
  period (`tessellate_collapsed_period_step`'s tolerance is the model).
- Cut the ring along a seam column: the two ring samples with equal u that span
  the ring's v range (the same column `tessellate_split_periodic_ring` looks for,
  but located from the u drift instead of a repeated index). Both cut endpoints
  are duplicated so both pieces close, and the second piece's u coordinates are
  shifted by one period so both pieces live in the same chart window.
- The two pieces share the cut wall's position indices, so the weld stays
  exact and the seam edge keeps two incident triangles.

## Part C: refinement convergence and watertightness

- The queue drains oldest-first (`queue[head++]`), which was a real bug fix
  (the LIFO stack split the newest short edges while the coarse seed edges
  waited); keep it.
- The sag test skips constrained edges (`is_boundary` guard at the top of the
  loop) because boundary samples are the shared wireframe and may legitimately
  sit 1.4% above the `0.9 * deflection` interior target.
- Replace the fixed `64 * triangles.size() + 4096` budget with a pass-based
  sweep: repeat a full sweep over the alive edges splitting every edge whose
  sag exceeds the target, until a sweep splits nothing or `kTrimmedMaxTriangles`
  is reached. A sweep cannot starve coarse edges behind newly created ones, and
  the pass count is bounded by the triangulation's own halving rate.
- Watertightness: `tessellate` must return a mesh with zero open edges for all
  three bodies at `1e-3` and `1e-4`. The `open=114` edges observed at `1e-3`
  are T-junction mismatches where the cone face's chart re-sampled the cut curve
  at a different density than the neighbouring wall. Part A fixes the apex
  case; if mismatches remain, the ring builder must use the neighbour's samples
  (`tessellate_edge_positions` already returns one array per solid edge, so both
  faces of a shared edge sample it identically - a mismatch means a face is
  re-sampling a pcurve instead of reading the edge array).

### Measured state (2026-12-08)

After the mesher landed and the previous Part C attempt was abandoned, the
failures were measured again and are three distinct defects, not one:

1. The mesher path is not watertight even when refinement is skipped. At
   deflection `5e-1` the intersection body meshes (1690 triangles, 782
   positions) with 189 edges used once and 135 edges used more than twice.
2. Refinement still exhausts its budget at `1e-3` and `1e-4` on all three
   bodies, and the intersection body now fails the final centroid sag check
   (`tessellate: trimmed face does not follow the surface`) instead, which means
   refinement terminated on a mesh that does not meet the deflection.
3. At coarse deflection the ear clipper is reached and refuses: the difference
   body with `triangulate_trimmed_domain: triangulation failed`, the union body
   with `tessellate: planar face triangulation failed`.

The first defect is now localised exactly. Grouping the intersection body's
coarse mesh by face gives three coherent shells (`821` triangles of wall patch,
`674` of cap, `195` of cone, volumes `+0.189456`, `-0.215126`, `+0.736112`,
summing to `0.710442` against the analytic `0.755273`), so no face is duplicated
and every face is oriented correctly. Not one vertex is welded twice and every
open edge ends at positions that exist once. All 324 bad edges sit on the cap's
plane `z = 0.6`, where the cap meets the wall patch and the cone, and every one
of them is covered by a triangle of the neighbouring group: the seam is sewn at
the corner vertices and not between them.

Measured with one shared `TessellateState` (the real path), the two sides already
share `673` of the wall's `693` sample ids, so this is not a welding problem: the
wall's ring carries `17` cut-curve samples the cap never gets, and a run the cap
chords as `(a, b)` is `(a, m, b)` on the wall. The two sides draw one curve from
two sources - the cut curve at the boolean's `1e-5` sampling, the real coedges
through `tessellate_edge_positions` at the current deflection (`676` samples at
`5e-1`, `707` at `1e-3`) - so the seam agrees at the corners and disagrees
between them. Part C's first task is therefore to give the cut run one source:
snap a cut sample onto a pool position within a weld tolerance and drop it
otherwise, or build the cut run from the edge samples it lies on, or split the
longer chord at the neighbouring vertex. None of those touch the mesher.

One mechanism is confirmed. `constrained` is built from consecutive ring
samples (`include/geom/brep/tessellate.hpp`, the `add_ring_uvs` lambda), but the
mesher collapses every straight run to its endpoints, so the chords that
actually bound the mesh join two samples that are not ring neighbours. Those
chords are not in `constrained`, so refinement splits them and puts a vertex on
the shared wireframe that the neighbouring face never sampled. A dump of the
surviving over-limit edges shows exactly this: several have one live adjacent
triangle and run between two samples of the same boundary row.

Protecting every edge with a single adjacent triangle (an edge that appears
once in a closed trimmed triangulation is on its boundary, whatever the ring
says) is the candidate fix and is necessary, but it was measured on its own and
did not make the bodies mesh, so it lands together with the watertightness work
rather than before it.


## Rejected alternatives

- **Mesh the window in one chart piece** (today's fallback): the ear clipper and
  the CDT both require a simple ring, and a wrapping ring is not simple in the
  chart by construction. Rejected.
- **Duplicate the apex point in 3D** to make the ring simple: that breaks the
  weld and the watertight requirement. Rejected.
- **Raise the refinement budget** (tried: `64 * T + 4096`, `splits=56768`): the
  loop then exhausts the budget without meeting the bound. Rejected.
- **Island-based deflection check**, i.e. accept the mesh if every triangle's
  sag passes but stop refining on a budget: it cannot be verified from the
  outside and hides the divergence. Rejected.
- **Perturb the ring to remove the crossing** (snap or jitter): the boundary is
  the shared wireframe; perturbing it moves the neighbouring face's vertices.
  Rejected.

## Acceptance criteria

- The deferred case flips to `REQUIRE(tessellate(...).has_value())` for the
  difference and the union, and its mesh has zero open edges, zero non-manifold
  edges, and every boundary position of the solid present in the mesh.
- The mesher's unit tests cover: a simple rectangle, a ring with a collinear
  run (dropped from the CDT input and restored by the fan), a tangent-pair ring,
  the cone window at `1e-3` (Part A), and a wrapping ring (Part B).
- `tessellate` at `1e-3` and `1e-4` succeeds for all three bodies, and the
  result respects the deflection bound through the existing per-triangle sag
  check.
- The mass path is untouched (`11.943078304435467`, `0.75528732779898622`,
  `12.764081183345537`) and the full Release suite stays green.

## Tasks

1. Land the constrained-Delaunay mesher
   (`include/geom/brep/trimmed_cdt.hpp`) and its `tessellate.hpp` wiring from
   the M4d-7 stash, with RED unit tests for the simple and collinear-run rings
   and the deferred case left refused. The wiring keeps
   `triangulate_trimmed_domain` as the fallback and never splits a constraint
   edge.
2. Part A: keep the collapsed row's far copy and expand the row
   (`tests/unit/trimmed_domain_test.cpp` or a new `tessellate` test pins the
   cone window ring at `1e-3` as a simple ring of one period).
3. Part B: the seam cut for rings that still wrap.
4. Part C: pass-based refinement and the watertightness assertion.
5. Flip the deferred case; run the cone and trimmed-sampling lanes.
6. Full Release suite, ADR-0049 resolution paragraph, plan status, push.

## Out of scope

- Sphere and torus cutters (the pole case is covered by Part A's mechanism but
  has no test fixture yet); NURBS x NURBS trims; closed cut chains; rings that
  span more than one period; mesh quality beyond the deflection bound.
