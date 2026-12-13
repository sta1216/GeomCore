# M4d-7b: periodic trim windows and the mesher's convergence - design

Status: proposed (2026-12-07); Part C split to M4d-7c (2026-12-08).
Predecessors: M4d-7 Tasks 1-2 (delivered), M4d-6 (trimmed curved-face mesher,
partially delivered), ADR-0049.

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
share `673` of the wall's `693` sample ids, so this is not a welding problem. The
body's edge `0` carries the whole cap seam as `673` samples, all at `z = 0.6`, and
every one of the `324` bad edges has both endpoints on it: `135` join
non-consecutive ranks (all chording to the same far rank) and `189` join
consecutive ones, so one side of the seam triangulates the run as consecutive
triangles and the other keeps only chords. No triangle is degenerate.

The cause is the collinear-sample drop: the constrained-Delaunay mesher (and the
ear clipper) remove a ring sample that is exactly collinear with its neighbours
in the FACE's uv space. Collinearity in uv is face-dependent - a run straight in
the plane's chart is curved in the wall's chart - so the cap drops the run and
re-fans it from one endpoint while the wall keeps every sample, and the two
triangulations no longer share their chords. Part C's first task is therefore to
decide the drop in 3D, where both faces agree, either by handing the mesher the
3D points alongside the uv ones or by doing the drop in the caller where
`state.mesh.positions` is available.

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

### Part C splits into M4d-7c (2026-12-08)

The convergence work stops on cost, not on geometry: the difference body's cap
rings carry 3508 samples from the teardrop section (they may not be dropped,
they are the shared wireframe), the monotone decomposer in
`trimmed_monotone.hpp` costs 0.001 s at n=640 and 39.1 s at n=800 (508 s of CPU
at n=3508 without finishing), and the CDT over-refines a 200-point unit disc at
`h=0.1` to 16200 triangles and 8201 points where about 725 are due. The ear
clipper alone tiles the 3508-point ring in 3.844 s with a 6.8e-7 area error, so
the ring is sound and only the paths are slow.

Those numbers, the size gate, the h-targeted refinement and the acceptance
budgets are the subject of
`docs/superpowers/specs/2026-12-08-m4d7c-trimmed-mesh-scale-design.md`. What
stays here is delivered: Parts A and B, the sliver rule, the unperturbed-point
filter, and the mass numbers. Task 4 of this spec (Part C) and Task 5's flip of
the deferred case move to M4d-7c.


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

### The intersection body's wall triangles its island (2026-12-08)

Measured on the cone-lane intersection body at `5e-1` with one shared
`TessellateState`: the NURBS wall face arrives with ONE ring of 693 samples, of
which 673 sit on the seam at `z = 0.6000` and one at the top rim
`z = 1.207154` (`probe_face`). That ring is the CUT CURVE, not the face's
domain: the patch's own boundary is its parametric square, which is not in the
loop. The constrained-Delaunay mesher therefore triangulates the island the
curve encloses (698 triangles for a 693-gon, seven of them overlapping), which
in three dimensions is a patch lying flat in the cap's plane. Every boundary
chord of that island is then shared by three triangles - one flat island
triangle, one wall triangle - plus the cap's own triangle, which is exactly the
`open=189 nonmanifold=135` signature at `5e-1` and the 19 seam edges that were
left after the 3D collinear drop.

So the last watertightness defect is not in the refinement and not in the
collinear drop: the mesher's domain has to be the patch's parametric square
with the ring as an ISLAND (a hole), not the ring itself, whenever the ring
does not bound the patch. The ear-clip path has the same gap, and it also drops
43 wall samples by simplifying a straight seam in uv, so it cannot be the
watertight fallback either.

Task 3 therefore needs a domain rule before Part C's convergence work can mean
anything:

- the domain's outer boundary is the surface's parametric rectangle (`u`, `v`
  in `[0, 1]` for a NURBS patch, the chart window for a periodic analytic
  surface);
- each ring becomes a hole unless it already spans that window;
- the winding of each ring decides which side is kept, so a ring that winds the
  other way is the domain's own boundary and the window must not be added.

Cost if wrong: a face meshed over a region larger than its trim, which shows up
as a mass or watertightness failure, not as a silent pass. A flood-fill domain
filter was tried instead of the centroid test and changed nothing on this face
(the island is simply connected, so both filters keep the same triangles),
which is the measurement that pointed here.


### The doubled chords were slivers, and the hull filter never ran (2026-12-08)

The nine doubled boundary chords on the wall of the intersection body were not
pocket triangles: they were the edges of a fan of slivers along the seam row,
whose samples are collinear in the patch chart (all at `v = 0.2`) but curved in
space (an arc at `z = 0.6000`). Such a triangle passes the orientation test with
an area around `1e-20` once the mesh points are symbolically perturbed, so the
wall mesh had 698 triangles for a 693-gon that admits 691, and each chord of the
row was used twice.

The domain filter now reads unperturbed geometry (`pristine_points`, kept in step
with `mesh_points`) and drops a triangle whose height is under
`kTrimmedCdtSliver` of its own longest edge. The perturbation is left with its
one honest job: deciding a cocircular tie inside `cdt2`.

The hull-side filter that was supposed to remove pocket triangles never fired: a
counter showed it kept 0 of 759, 674 and 49 triangles, and the function always
fell through to the centroid test. Its premise fails on a convex ring, whose
chords are its own hull edges, so the flood seeds every boundary triangle and
covers the whole mesh. It was reverted rather than kept as dead code.

Measured after the change:

- `probe_mesh`: wall `693 samples -> 691 triangles` (exactly `n - 2`), cap
  `676 -> 674`, cone `28 -> 26`, every one with `ring_area == mesh_area` and no
  ring sample missing from the mesh.
- `probe_weld` on the intersection body at `5e-1`: `1560 triangles`,
  `782 positions`, `open edges: 0`, `non-manifold: 0` (19 open after the 3D drop,
  324 before it).
- `probe_tess` at `5e-1`: the intersection body now meshes (`ok tris=1560
  open=0`); the difference still stops in the ear-clip fallback
  (`triangulate_trimmed_domain: triangulation failed`) and the union on a planar
  face (`tessellate: planar face triangulation failed`); at `1e-3` the
  intersection stops in refinement (`budget is exhausted`) and the union in the
  sag check (`does not follow the surface`).

A row that is collinear in the chart is also exercised by
`TEST_CASE("trimmed cdt: a row collinear in the chart keeps its samples and
tiles")`: eleven vertices, exactly nine triangles, area one. The sliver rule has
to leave that tiling alone, and it does - the case passes before and after the
rule, which is why it guards the threshold rather than the fix.

## Out of scope

- Sphere and torus cutters (the pole case is covered by Part A's mechanism but
  has no test fixture yet); NURBS x NURBS trims; closed cut chains; rings that
  span more than one period; mesh quality beyond the deflection bound.

### Measured per-face charts (2026-12-08)

Projecting every face's ring in its own chart with its own real tolerance:

- wall (NURBS patch): `n=693 area=0.1175 crossings=0 bbox=[0.0268,0.9732]x[0.2,0.4024]`
  - a simple closed curve strictly inside the patch, so the trimmed region is
  the patch minus the island, and the mesher currently triangulates the island
  (698 triangles for a 693-gon, seven of them overlapping).
- cap (plane): `n=676 area=1.07563 crossings=0` - the ring is the domain.
- cone: `n=28 area=1.66057 crossings=3 bbox=[-3.0245,3.1191]x[0,1.6]` - the
  intersection body's chart window ring still crosses itself, so Part A fixed
  the difference and union charts but not this one.

The window rule therefore needs one more constraint the earlier text did not
have: the window's samples must equal the samples the neighbouring faces take
on the same shell edges (they come from `tessellate_edge_positions`), or the
fix trades one open edge for another. Four invented corners are not enough.
### Correction: the wall's ring is the band, not an island (2026-12-08)

The side patch spans the whole prism side in `v` (`[0, 1]` over `z` in
`[0, 3]`), so the ring's `v` in `[0.200000, 0.402385]` is the band between
`z = 0.6000` and `z = 1.2072` and its `u` in `[0.026831, 0.973169]` is the two
vertical side edges: the ring is the band's own boundary and no window rule
applies to this face. The open edges come from the triangle count instead - a
693-gon has 691 triangles, the constrained mesh returns 698 with nine boundary
chords used twice, and the flood-fill filter returned the same 698, so the extra
triangles originate inside `cdt2` or in the input handling of
`include/geom/brep/trimmed_cdt.hpp`, not in the domain filter. Three
measurements move to the top of Task 3: the summed area of the CDT output
against the ring polygon's area, the triangles that overlap (a boundary chord
used twice is the fingerprint), and the intersection body's cone chart, whose
ring still crosses itself three times.