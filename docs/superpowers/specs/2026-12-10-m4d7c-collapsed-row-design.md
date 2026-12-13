# M4d-7c: the collapsed trim row (design note)

**Status:** proposal, 2026-12-10. Nothing here is implemented.
**Scope:** the last blocker of M4d-7c, the 1e-3 refusal of the boolean bodies
(`tessellate: trimmed face refinement budget is exhausted` on the difference and the
intersection, `tessellate: trimmed face does not follow the surface` on the union).
**Supersedes:** none. **Superseded by:** —

## 1. What is measured

Every number below comes from the committed `2959a4b` tree, measured with a probe that
builds the boolean fixtures of `tests/unit/boolean_nurbs_cone_test.cpp` (teardrop prism,
`make_cone` at `(-0.4, -0.4, 0.6)` with `r = 0.7`, `h = 1.6`) and tessellates the results.

| quantity | difference @1e-3, face 7 | intersection @1e-3, face 2 |
| --- | --- | --- |
| triangles at refinement entry | 7017 | 6823 |
| interior edges failing the sag test | 9 of 10495 | 9 of 10204 |
| splits performed before the budget error | 56200 (`8 * 7017 + 64`) | 54648 |
| **distinct split-point positions** | **67** | 73 |
| splits whose midpoint coincides with a third vertex | 56164 | 54321 |
| created pieces that are degenerate | 112328 | — |
| positions in the pool at entry | 7390 | 4883 |
| coincident positions at entry (1e-12) | 0 | 0 |
| centroid-pass triangles still above the deflection | — | — |

The union at 1e-3 never reaches the budget: its cone face enters with 880 triangles and
`failing = 0`; it fails afterwards, on 7 triangles of the final centroid check whose
measured error is 1.15e-3 to 1.38e-3.

The sag test itself was verified against an independent measure: for the chords where the
chord midpoint can be projected back onto the surface, the reported sag and the
re-projected distance agree to every printed digit. The test is not lying.

## 2. Diagnosis

The cone chart maps `(u, v)` to a point at radius `r(v) = 0.7 * (1 - v / 1.6)`. The apex
row `v = 1.6` is a full circle in `u` and a single point in space. One row below it,
`v = 1.5687`, the radius is `0.0137`, and a chord spanning `1.045 rad` (60 degrees of
azimuth) deviates from the surface by `r * (1 - cos 30) = 1.83e-3`, twice the internal
limit `0.9 * deflection = 9e-4`. At that radius the limit admits at most 41.7 degrees per
chord.

Chords there cannot be refined by the bisection the loop uses. Two long-lived vertices sit
90 degrees apart, and the midpoint of every failing chord lands on a point that is 30
degrees from one of them and therefore 60 degrees from the other: each split feeds the
next failure, and the same 67 geometric chords are split 56200 times with fresh vertex
indices. The mesh is entirely degenerate by the end (112328 of ~224800 pieces have two
vertices at the same point). Welding the mesh, reordering the queue, rewriting the loop
into conforming batched rounds, splitting at one third instead of the midpoint, a 3D CDT
target and loosening the sag limit were all measured and none of them change the outcome.

So the loop is not the defect. The defect is that the chart hands the refinement a row of
triangles whose vertices are already collapsed onto the apex: the split point is the apex
vertex itself, and bisection cannot separate what the chart has already merged.

## 3. Proposal

> Placement note (2026-12-10, after measurement): R1 as placed here turned out inert
> (0 candidates rejected) and the ring collapse described as R2 is already done upstream
> (the apex row is welded to one position). Section 7 replaces both with a measured
> change in the refinement pass; sections 1, 2 and 5 still stand.

Two rules, both inside the CDT path, no public signature change.

**R1 — never place an interior point on top of an existing one.** In
`detail::triangulate_trimmed_domain_cdt` (`include/geom/brep/trimmed_cdt.hpp:151`), when a
round would insert the midpoint of an edge, compute its 3D lift through the caller's
`ring_points` pool and skip the edge when that lift coincides with an existing point of the
triangulation within `1e-9 * face_scale`. Such a split cannot change the mesh; it only
creates the degenerate pairs measured in section 1. The round stops making progress on
those edges, which is the honest signal.

**R2 — give the collapsed row its own vertices.** When the ring contains a run of samples
that all lift to the same 3D point (the apex), the mesh must not keep one vertex per
sample: the run becomes a single vertex, and the fan below it is refined by azimuth on the
row *below* the collapse, where the radius is non-zero and a chord's sag can be driven
under the limit by ordinary bisection. This is the same collapse the mass path already
applies when it builds its own rings.

R1 must live in the CDT, not in the refinement loop: the same test performed at the top of
`tessellate_refine_trimmed_edges` (skip an edge whose projected midpoint coincides with the
third vertex of an adjacent triangle) was measured and changed nothing, because the loop
only sees the degenerate input the CDT already produced. R1 should land first because it
is small and it makes R2 measurable.

Expected effect, stated honestly: R1 alone probably converts the budget error into a
centroid-check error, i.e. it turns 56200 useless splits into an immediate, well-defined
failure. It is not expected to clear 1e-3 by itself; R2 is.

## 4. Affected code

- `include/geom/brep/trimmed_cdt.hpp:151` — the CDT driver; R1 lives in the round loop
  (`:318`), next to the existing sliver (`:354`), domain (`:356`) and target (`:397`)
  filters. `ring_points` is already threaded in for exactly this kind of space test.
- `include/geom/brep/trimmed_cdt.hpp:296` — `target`; unchanged.
- `include/geom/brep/tessellate.hpp:1489` — `tessellate_trimmed_polygon_triangles` builds
  the ring pool and passes `ring_points`; R2 needs the collapse detected here, before the
  CDT call at `:1523`.
- `include/geom/brep/tessellate.hpp:2221` — `tessellate_refine_trimmed_edges`; expected to
  need no change, and the budget stays as the failure of last resort.
- `include/geom/brep/tessellate.hpp:2816` — `mesher_edge` stays
  `clamp(sqrt(8 * deflection), 1e-2, 0.5)`; R1/R2 do not touch the metric.

## 5. Acceptance

- `geom::tessellate` succeeds at deflection `1e-3` and `1e-4` for the difference, the
  intersection and the union; every mesh is watertight (no edge with one or three
  triangles) and every triangle passes the centroid check.
- The 5e-1 meshes do not move: difference 2154 triangles / 1079 positions, intersection
  1996 / 1000, union 1616 / 810, masses `11.9430783044355`, `0.755287327798986`,
  `12.7640811833456`.
- Four lanes green, full suite green, the deferred case in
  `tests/unit/boolean_nurbs_cone_test.cpp` flips from refusal to a mesh.

## 6. Risks

- R2 changes the topology of every face with a collapsed row (cones, spheres, and the
  trimmed prism's corner where the teardrop meets the plane). The 5e-1 counts above are
  the guard: if they move, R2 is over-reaching and must be restricted to rows whose
  collapsed run is longer than two samples.
- Both rules can change the CDT's output ordering, so `hash_mesh` determinism tests must
  be re-run.
- The union's 7 centroid-failure triangles are a separate, smaller defect: they are
  triangles whose edges hug the surface while the middle bulges. R1/R2 do not obviously
  fix them; if they survive, the arc stays open for the union only.

## 7. R2 mini-spec (measured 2026-12-10; supersedes section 3 for placement)

### 7.1 What the probes changed

**R1 as written is inert.** An instrumented `triangulate_trimmed_domain_cdt` (temporary,
reverted) ran 69 rounds across the three 1e-3 meshes, rejected 0 midpoint candidates, and
produced bit-identical output. The failing chord is 0.0143 long at `r = 0.0137`, below
`mesher_edge = sqrt(8 * 1e-3) = 0.0894`, so the round loop - which only splits edges longer
than `max_edge_uv` - never considers it. All 56164 coincidences are created by
`tessellate_refine_trimmed_edges`, after the CDT.

**The coincident point is a structural T-junction.** DUPLOC on the first ten duplicates
(face 7 splits 36..45) shows exactly two adjacent triangles, with `jvertex = 1` on one of
them: the coincident point is that triangle's third vertex, that triangle is a uv sliver
(`|det|` 1e-12..1e-15), and the uv midpoint of the split chord lies on its long edge
(barycentrics outside the triangle, weights ~1.05). Distance to the existing vertex
7.451e-13 on split 36, shrinking to 1.450e-15 by split 45.

**The mesh enters refinement with zero-area triangles, but they are not the source.**
Face 7 at 1e-3 has 4 triangles with 3D area^2 < 1e-24 at entry (2 with the welded apex
index twice, `tri=(800,800,1048)` with `pos0 = pos1 = (-0.4,-0.4,2.2)`; 2 as apex plus two
same-azimuth points of different rows, `tri=(800,1050,1062)` with sides
`d01 = 1.173, d12 = 0.873, d20 = 0.3002`). Face 2 has 5. The counts stay constant through
the first six splits, and the accepted 5e-1 mesh already carries 2 such triangles on face 7.
Entry face 7 has 7390 positions and 0 coincidences at 1e-12, so nothing is duplicated yet:
the collapse of the apex row has already happened upstream (one position index), and the
damage is refinement's.

**What the cascade actually is.** The CDT bisects the apex-to-row-below edges; the midpoint
of `(0, 1.6)`-`(1.047197551197, 1.5374)` is `(0.523598775598, 1.5687)`, i.e. it creates an
interior row at `r = 0.0137` sampled every 30 degrees. On that row the mesh carries 60-degree
chords whose 30-degree midpoint is already a vertex of the neighbouring triangle. Such a
chord is non-conforming, so the loop's split at that midpoint cannot change the mesh: it
appends a duplicate, the children have zero uv area, and the next 60-degree chord appears.
That is the 56200-split budget blow-up, reproduced at any scale.

### 7.2 Decision: reuse the existing vertex at the point of append

R2 is **not** a ring-run collapse (reason 1 of the previous draft still holds: the apex row is
already one vertex, and collapsing the 1.5687 row would change a mesh that is correct in uv).
It is also **not** a pre-pass T-junction repair, which was built and measured this session:

- the pre-pass repaired the synthetic four-triangle fan, but the refined mesh still carried two
  coincident positions (`0` and `1.7e-18` apart): the chords `(a,c)` and `(m,d)` are the two
  diagonals of a chart rectangle and share the uv midpoint `(0.25*step, 1.5494)`, so both splits
  append the same surface point; neither existed when the pre-pass ran;
- in production one chord's midpoint can coincide with a vertex that only appears during the
  run, and several chords in one round can land on the same 3D point; the only place that sees
  every appended point is the append itself.

The change therefore lives inside `tessellate_refine_trimmed_edges` and reuses a vertex the mesh
already has at the moment of the split. It is selective by construction: it fires only when the
split point is within `1e-9 * extent` of an entry vertex, and an entry vertex on a straight
ruling (the 5e-1 face 7 T-junction `tri=(800,1050,1062)`, sag 0) is never a split point, so the
5e-1 meshes keep their topology (guard: the explicit counts in 7.5).

### 7.3 The change

Inside `detail::tessellate_refine_trimmed_edges` (`include/geom/brep/tessellate.hpp:2264`),
before the sweep:

- `entry_positions = state.mesh.positions.size()`; `entry_extent` = the largest distance from
  `positions[0]`; `duplicate_tolerance = 1e-9 * entry_extent`; `duplicate_cell =
  max(2 * duplicate_tolerance, 1e-12)`;
- a `std::map<std::uint64_t, std::vector<std::uint32_t>> position_grid` over the entry
  vertices, keyed by `cell_hash(ix, iy, iz) = ix*73856093 ^ iy*19349663 ^ iz*83492791` with
  `ix = floor(x / duplicate_cell)`; `existing_vertex(point)` scans the 27 neighbouring cells
  and returns the index within tolerance (`std::optional<std::uint32_t>`). The grid is kept
  current: every point appended later in the same pass is inserted, because in the production
  cascade the coincident partner is itself created during the run (DUPLOC `j=7424` is past
  the 7390 entry positions, and the trace shows one uv point split 90 times).

At the split point (replacing the unconditional `tessellate_append_point` at `:2391`):

- if `existing_vertex(surface_middle)` has a value, `mid = *existing`; otherwise append as
  before. The existing `0.999 * edge_length` degenerate guard then runs unchanged;
- in the `added` loop, a piece with a repeated index (`piece[0]==piece[1]`, `piece[1]==piece[2]`
  or `piece[2]==piece[0]`) is skipped: it is the zero-width remnant of the triangle that spanned
  the reused vertex.

The dropped piece is the repair, not a side effect: when `mid` is the third vertex of one of
the two adjacent triangles (the chart-degenerate T-junction partner, measured `det` 1e-12), that
triangle's two pieces both carry a repeated index, so both disappear, while the other triangle
of the pair is split at `mid` into two conforming pieces. The pair is replaced by that split,
and nothing is lost: the partner has zero chart area. A vertex shared by more than two
triangles needs no special case: every triangle that spans it is split along the same edge and
its zero-width piece is dropped, and the remaining pieces still share the reused vertex.

### 7.4 RED test

`tests/unit/tessellate_trimmed_test.cpp`, case "trimmed tessellation: a near-apex chord splits
at its existing vertex (M4d-7c)":

- cone `geom::make_cone(Point3d{0,0,0}, Vec3d{0,0,1}, 1.0, 1.6, 1e-9)` (include
  `<geom/brep/primitives.hpp>`); projection `face_uv_projection(cone, cone.face(lateral),
  1e-9)`;
- positions from `face_uv_eval(projection, ...)`: near-apex row `a = (0, 1.568731773947)`,
  `m = (0.523598775598, 1.568731773947)`, `b = (1.047197551197, 1.568731773947)`; row below
  `d = (0, 1.5374)`, `e = (0.523598775598, 1.5374)`, `f = (1.047197551197, 1.5374)`;
- triangles `{(a,m,b), (a,e,b), (a,d,e), (e,b,f)}`: `(a,m,b)` is the chart-degenerate
  T-junction partner of the chord `(a,b)` and `(a,e,b)` is the real triangle that spans it (a
  first draft used a rectangle with `m` below the row, which made two diagonals share one uv
  midpoint - an artifact of the test, fixed by keeping the patch manifold);
  `TessellateState` built as in the existing projection-failure case (`:330-357`); call
  `tessellate_refine_trimmed_edges(state, projection.value(), triangles, {}, 1e-3, lateral)`;
- assertions, all of which fail before the change: no error; no two positions within
  `1e-9 * scale`; no triangle with a repeated index; no triangle with 3D area below `1e-30`.

Confirmed 2026-12-10: the case fails before the change with `tessellate: trimmed face
refinement budget is exhausted` (9 assertions, only `refined.has_value()` failing), i.e. the
four-triangle fan reproduces the production failure, not a projection or watertightness error.

**The synthetic fan is the minimal reproduction, not the acceptance target.** It has four
triangles and one coincident vertex; production (7.5) has thousands and a vertex can be shared
by several triangles and appear on several rings. The unit test locks the mechanism; the probe
locks the behaviour.

### 7.5 Acceptance (production first)

Run the production probe `C:\Users\Vince\AppData\Local\Temp\geom_probe_pinch\probe_tess.cpp`
(teardrop profile of two arcs and two cubics extruded to height 3.0, booleaned with
`make_cone(Point3d{-0.4,-0.4,0.6}, Vec3d{0,0,1}, 0.7, 1.6, 1e-9)` under
`CurvedBooleanOptions{1e-5}`):

1. `difference`, `intersection` and `union` tessellate at `deflection = 1e-3` **and** `1e-4`
   (no REFUSED);
2. each mesh is watertight: `open = 0`, `nonmanifold = 0` (no edge used once or three times),
   and every triangle passes the final centroid check (the probe's `longest` stays at or below
   the deflection; no "does not follow the surface");
3. the 5e-1 meshes are unchanged bit for bit: triangles/positions `2154/1079`, `1996/1000`,
   `1616/810`; masses `11.9430783044355`, `0.755287327798986`, `12.7640811833456`;
4. four lanes (56 cases) and the full suite (1353 cases) pass;
5. the three pinned tests flip: `tests/unit/boolean_nurbs_cone_test.cpp:105`, `:278`, and
   `:202` unskipped.

Do not reach acceptance by relaxing the centroid check, the split budget or the deflection; a
remaining refusal is a new finding to record at 1e-3/1e-4.

### 7.6 Stop rules and rollback

- If the reuse fires on any 5e-1 mesh (counts move), the tolerance is too wide: stop and
  report; do not widen it.
- If 1e-3 still refuses, record which check fails (centroid or watertight) and stop for design
  review. The union's 7 centroid failures (1.15e-3..1.38e-3 on face 7) are a separate defect
  and are not part of R2.
- Rollback: `git revert` of one commit; the change is one function, no header or ABI change.

## 8. Measured outcome of R2 (2026-12-10; code reverted, this specification kept)

The mechanism of 7.3 was implemented and measured end to end. It is correct and it is
not sufficient:

- **Unit level: correct.** The case of 7.4 passes with 61 assertions (no duplicate
  positions, no repeated index, no degenerate triangle) once the reuse, the
  repeated-index piece drop and the `collapsed == 2` guard are in place.
- **Production: unchanged.** At 1e-3 the probe still reports
  `difference REFUSED (4) face=7 refinement budget is exhausted`,
  `intersection REFUSED (4) face=2 refinement budget is exhausted` and
  `union REFUSED (6) face=7 does not follow the surface`. The 5e-1 counts
  (`2154/1079`, `1996/1000`, `1616/810`) and the three masses are bit-identical, so the
  reuse does not touch the accepted meshes.
- **Trace.** With `GEOM_TRACE` on face 7 (entry `pos = 7390`, `tris = 7017`) the last
  splits are alternating pairs:
  `s=56187 a=7193 b=7415 mid=35496 reused=0 sag=1.833e-03 len=1.368e-02` - it appends
  the missing 30-degree sample of the near-apex row - followed by
  `s=56188 a=5106 b=35496 mid=7415 reused=1 coll=1 duv=3.8e-10` - it reuses the sample
  at u = 2.6046 that the first chord needed (the T-junction repair of 7.3 firing). Each
  pair inserts one genuine sample and repairs one T-junction, so the duplicates are
  gone, yet the budget still runs out: 56200 splits, one new position and six triangles
  per pair, because each repair is followed by another over-limit chord at the same row.
- **No projection bug.** `face_uv_eval` at u = -3.155 and u = 3.128 agrees to 4e-9, and
  `face_uv_project` returns 3.128185 for every hint, so the uv midpoint machinery of
  `tessellate_chord_sag_square` is sound; the wrapped uv in the trace is the seam's
  period, not an error.
- **Rejected variants.** A reuse gated on the chord's uv segment failed on the
  intersection face: it accepted 3D-coincident vertices that were not on the chord and
  the triangle count grew to 225411 with positions constant (overlapping triangles).
  A reuse gated only on the chord's uv midpoint (`|duv| <= 1e-6`) is the variant that
  removed the duplicates; it still refuses.

**What this leaves for the next session.** The loop repairs one T-junction at a time
correctly, but near the collapsed apex row it cannot converge: the over-limit chord there
needs a vertex that is also its endpoint's neighbour, and every repair exposes the next
such chord at a neighbouring azimuth. The next question is therefore not how to split
these chords but why the CDT's apex-edge bisection creates an interior row at
`v = 1.5687` (`r = 0.0137`) whose chords exceed `0.9 * deflection` at all. The concrete
next diagnostic is a queue-level dump after the first few hundred repairs: print both
endpoints' uv and v of every remaining over-limit chord instead of one split at a time.

Code reverted with `git checkout -- include/geom/brep/tessellate.hpp
tests/unit/tessellate_trimmed_test.cpp`; only this note and the ledger changed. Probe
artifacts: `g2_run.log` (uv-midpoint gate), `g3_run.log`, `probe_uv.cpp` in
`C:\Users\Vince\AppData\Local\Temp\geom_probe_pinch`.


## 9 Where the refinement budget goes (2026-12-11)

### 9.1 The queue dump

`GEOM_QUEUE_DUMP=<n>` (temporary, removed afterwards) walks the refinement adjacency when
the n-th split is about to run and reports every edge whose chord sag still exceeds
`sag_limit`, with `cnst` = "is this edge in the constrained list". For the difference at
`deflection = 1e-3`, face 7:

| splits | triangles | positions | over-limit | constrained | free |
| --- | --- | --- | --- | --- | --- |
| 1000 | 11013 | 8390 | 56 | 48 | 8 |
| 5000 | 27013 | 12390 | 56 | 48 | 8 |
| 20000 | 87013 | 27390 | 56 | 48 | 8 |
| 40000 | 167013 | 47390 | 56 | 48 | 8 |

The free set is **frozen at eight edges** while the loop runs forty thousand splits, and
every split adds two triangles. The eight hang off vertex 688 (chart v = 0.3345) with
lengths 0.100 to 1.072 and sags 1.3e-3 to 1.155e-1; they are popped once, fail the
"strictly inside" guard (`0.999 * length`) and are never re-queued. The 48 constrained
edges are trim-ring chords (sag 9.24e-4 to 1.99e-3); the loop skips them by design.
The intersection face 2 at the same deflection grows instead: 331 over-limit edges at
1000 splits (48 constrained + 283 free), 1219 at 5000, 8948 at 40000.

### 9.2 The trace: a chart T-junction at the seam

`GEOM_TR2=<from>` prints the first 200 splits from that number. At split 20000 the
difference face repeats

    T2 s=20000 a=5106 b=27388 mid=27389 len=1.368e-02 sag=1.833e-03
       ua=(2.080996,1.568732) ub=(3.128193,1.568732) mu=(2.604594,1.568732)
    T2 s=20001 a=7193 b=27389 mid=27390 len=1.368e-02 sag=1.833e-03
       ua=(-2.631393,1.568732) ub=(2.604594,1.568732) mu=(-3.154992,1.568732)

The row at `v = 1.568732` (`r = 0.0137`) carries samples every 30 degrees, so a 60-degree
chord (`len = 1.368e-2`, sag `r * (1 - cos 30) = 1.833e-3`) has its chart midpoint on an
existing sample - in another 2-pi copy of the seam (`3.128193 - 2*pi = -3.154992`). The
loop appends that midpoint anyway, producing a vertex 7.5e-13 from the existing one, and
the copy then forms the same 60-degree chord with the sample on the other side, whose
midpoint is the first vertex again. That is a chart T-junction: the mid-vertex the chord
needs already exists as the apex of an adjacent chart-cap triangle, so the chord can never
be split conformingly and no amount of budget resolves it.

### 9.3 The repair and its measured outcome (uncommitted in this checkout)

`tessellate_refine_trimmed_edges` now builds a 3D hash grid of the entry vertices
(`tolerance = 1e-9 * extent`, `cell = max(2 * tolerance, 1e-12)`, 27-cell lookup), adds
every appended point to the grid, and before appending a surface point checks the grid:
when the point coincides with an existing vertex the edge is **retired** (inserted into a
`settled` set and never split) instead of inserting a duplicate. Nothing is dropped, so
the mesh stays closed.

Measured with the production probe:

| body | 5e-1 | 1e-3 |
| --- | --- | --- |
| difference | 2154 tris, open 0 | centroid check: 2 triangles at 1.149e-3 and 1.143e-3 |
| intersection | 1996 tris, open 0 | still the refinement budget (face 2) |
| union | 1616 tris, open 0 | centroid check (as before) |

The duplicate-vertex growth is gone and the difference moved from "budget exhausted" to a
two-triangle centroid failure. Both failing triangles are boundary-limited: their long edge
is a trim-ring chord (ring samples 936/937 plus one appended point 6675), and the loop may
not split constrained edges. The ring step on that cone (`r ~ 0.375`) is 0.238 rad, whose
chord sag is 2.6e-3, so the trim curve itself is sampled too coarsely for a 1e-3
deflection - that has to be fixed in the boolean's curve sampler, not in the mesher.

### 9.4 Intersection's remaining runaway

At split 40000 the intersection face alternates between two vertices (chart u 2.4725 and
2.2479) and appends one new midpoint per split while the chord length stays near 0.0963
and the sag near 1.2e-3: the reported sag does not shrink with the chord, so it cannot be
a chord sag. The next diagnostic is to print both candidate measures for those splits -
the plain `|chord_middle - face_uv_eval(middle_uv)|` and the cone radial override - and
see which one refuses to converge.

### 9.5 Settled facts

- The duplicate vertex is a chart T-junction at the seam, not a CDT filter choice, not a
  projection bug (`face_uv_eval` agrees to 4e-9 across the seam, `face_uv_project` is
  hint-stable) and not a tolerance choice.
- Keeping degenerate CDT triangles breaks the 5e-1 open/nonmanifold guards (measured:
  difference 2155 tris with open = 1, intersection 2003 with open = 10), so the CDT filter
  stays as it is.
- The 5e-1 meshes and the three masses are untouched by the repair.
## 10. The trimmed mesh at 1e-3 (2026-12-12)

Status: the shared-edge chord densifier landed (`9eb74a8`).  With it, `union` meshes at
1e-3 and both 5e-1 meshes plus the three masses are untouched; `difference` is still
refused by seven triangles on face 7, and `intersection` still exhausts its refinement
budget on face 2.

### 10.1 What the densifier does

A boolean cut curve is stored as a chain of degree-1 polyline edges whose control points
are the SSI patch-mesh vertices (`ssi.hpp:365`, `chord_tolerance = max(1e-3 * diagonal,
64 * tolerance)`), so a 1e-3 deflection mesh inherits chords with sag up to 2.6e-3.  The
mesher now densifies those chords inside `tessellate_edge_positions`, the per-edge sample
cache both adjacent faces read, so a weld never depends on the inserted point: the chord is
split when the section, measured in the carrier face's chart, is more than
`0.35 * deflection` away from the chord midpoint, and the split point comes from a
two-parameter damped descent on that chart (`tessellate_section_parameter`).  Measured:
all 21 cut chords reach a chart gap of 2.3e-6 or less; `union` at 1e-3 meshes watertight at
8838 triangles / 4421 positions.

### 10.2 Why `difference` still fails

Seven triangles on face 7 are caps over the collapsed apex (`v = 1.6`, the cone tip): every
vertex sits within 0.02 of the tip and the 3D centroid lands on the axis (measured
`c = (-0.400000,-0.400000,2.189577258)`), so the radial metric reports the local radius
(1.2e-3 to 4.6e-3).  Their chords hug the surface (a chord test measures 7e-6), so no
refinement rule can see them; they exist because the chart's parameterisation is singular at
the tip, and the triangulator places its Steiner points around that singular sample instead
of fanning to it.

### 10.3 Where the fix belongs

`include/geom/brep/trimmed_cdt.hpp`.  Its mesh input drops ring samples that lie between
their neighbours in uv and on the 3D segment (`:229-250`); the ring's two seam copies are
the same 3D point, so the collapsed sample is not usable as a fan apex and the hull-seeded
CDT encircles it.  Measured negatives that must not be retried: fanning the caps through the
existing collapse vertex (produces non-manifold edges, 106 at 5e-1, and does not fix 1e-3),
boundary densification along the seam generator (the periodic ring split then produces two
non-triangulable pieces, `TRIFAIL id=7 rings=1 25/41`), forcing splits on the triangle metric
(cascades into face 3's budget), and refining on any check-derived metric (moves the 5e-1
counts).

### 10.4 Acceptance for the next task

`difference` and `union` tessellate at 1e-3 and 1e-4 watertight and pass their own sag
check; both 5e-1 meshes stay watertight and pass theirs (their counts may change -- the
bit-identical guard was retired on 2026-12-12); the three mass values stay bit-identical
(`11.9430783044355`, `0.755287327798986`, `12.7640811833456`); no face- or cone-specific
special case.

## 11. The trimmed mesh at 1e-3, measured: where the ten remaining cells live

Task T1b was re-opened with four direct probes on `difference` face 7 at 1e-3 (the cone's
lateral chart, whose collapsed sample is the apex at (-0.4,-0.4,2.2)).  Their result
overturns the placement recorded in section 10.

*Nothing is dropped.*  Calling `triangulate_trimmed_domain_cdt` directly on the 72-sample
ring prints `kept=72` and no dropped sample.  The droppable rule at `trimmed_cdt.hpp:229-250`
is not the defect: it has nothing to drop.  The four coincident-in-3D samples are the seam
copies of the base circle and of the apex, and they are kept.

*The CDT already fans through the apex.*  The apex carries 26 and 21 incident triangles,
13 of them inside a 0.02 ball around the axis point; two of those are exactly degenerate in
3D because both apex copies are vertices of them.  Those caps are not what fails: the sag
check runs before the 3D-degeneracy filter, and the failing cells are elsewhere.

*Refinement makes face 7 worse.*  Instrumenting the final check non-fatally gives
`PREREFINE tris=9226 fail=9` then `POSTREFINE tris=11002 fail=66` then the refusal, while
the same refinement repairs face 3 (`6714 fail=11` to `6774 fail=0`).  `union` at 1e-3 is
untouched by every experiment in this section (`tris=8838 pos=4421 open=0 nonmanifold=0
longest=3.000829`).

*The sag has a closed form.*  On a row of radius r a chord of azimuth step du carries sag
`r(1-cos(du/2))`.  The failing cells sit on the rows at `v=1.568731774` (r=0.0137) and
`v=1.584365887` (r=0.0068) with du up to 1.047 rad, which gives exactly the measured 1.83e-3.
At du=0.52 the same row sags 4.6e-4, under `0.9*defl`.

*No cell encloses another vertex.*  Every failing triangle reports `inside=0` when asked how
many nearby vertices fall inside its uv span, so the mesh is conforming: the cells are
ordinary chart cells that simply carry no sample between their ends.

The refinement cannot add one, for two structural reasons, both measured.  Retiring a chord
whose surface midpoint already is a vertex (the existing `existing_vertex` rule) leaves the
cell unrefinable, which is the original refusal.  Splicing at that vertex instead makes the
four vertices 5638, 8358, 8599, 8600 a closed tetrahedron (each of its six edges in exactly
two triangles), so the split rebuilds the same patch every round and the face burns its
`8*triangles+64` budget with an identical `sag=1.832752e-03 len=0.013679849` print.  A
centroid-driven split pass fails the same way, on face 3 first and on face 7 as soon as the
split is retargeted at the failing triangle's longest edge.

Consequence: the ten remaining cells cannot be closed by any change to the connectivity of
the mesh built over the sampled rows.  The near-collapse rows have to reach `du <= 0.5 rad`
at `r <= 0.014` by construction -- graded rows whose azimuth step shrinks with the radius --
so that no chart cell over them exceeds `0.9*defl` however it is triangulated.  That work
belongs to the ring expansion that produces the rows, not to `trimmed_cdt.hpp` (neither its
drop rule nor its bisection) and not to `tessellate_refine_trimmed_edges`.  T2 stays
untouched and unmixed.

## 12. What section 11 got wrong, and the rule that closed the 1e-3 page

Section 11 concluded that the cells at 1e-3 and 1e-4 could only be closed by grading the
rows themselves.  That conclusion was correct about the *refinement* and about the *drop
rule*, and wrong about the *bisection*: the chart was never refined to its target.

`triangulate_trimmed_domain_cdt` bisects once per round for `round <= kTrimmedCdtRounds`,
and on the cone chart at 1e-3 that cap is hit with 779 edges still over target.  The
instrumented round table is in the ledger; the shape is `kept` 70, 208, 538, 1344, 3246,
7668, 9226 triples and `queued` 69, 165, 403, 951, 2211, 779 -- the queue is still
4000-strong in the last improving round and the surviving chords sag 1.8e-3.

A chart that collapses to a point reaches its target through many small bisections
instead of one.  Its rows are short in one direction and long in the other, so a single
halving buys a quarter of the sag.  It therefore keeps bisecting past the ordinary cap
*while the queue is still shrinking*, and the first round that does not shrink the queue
ends the extension: past that point the remaining edges are the ones the collapse itself
keeps short, splitting them only adds triangles, and `cdt2` eventually fails.  Measured:
24 unconditional rounds degenerate (the queue sticks at 147 edges from round 10, every
round adds 294 triangles, orientation rejections climb 1 -> 238, `cdt2` gives up at round
19 and the driver falls back to the ear clipper); the shrink rule stops at round 9 and
passes.

That is the whole change: `kTrimmedCdtCollapsedRounds = 24`,
`kTrimmedCdtCollapsedSample = 1e-12`, `collapsed` when two ring samples share a position,
`round_cap = collapsed ? 24 : 6`, and `break` when `round >= kTrimmedCdtRounds` and the
queue did not shrink.  No face, no cone, no deflection in the rule -- it keys on the
chart's structure, which is the shape this note asked for, and it is the reason every
already-converged chart stays bit identical (the 5e-1 page's queue is constant at the cap,
so it still stops on round 6).

Measured with the production headers:

    difference 1e-3  ok 19104/9554  open 0  nonmanifold 0   (was REFUSED (6) face 7)
    union      1e-3  ok  8838/4421  open 0  nonmanifold 0   (unchanged)
    difference 5e-1  ok  2154/1079  (unchanged)
    union      5e-1  ok  1616/810   (unchanged)
    intersection 5e-1 ok 1996/1000  (unchanged)
    intersection 1e-3 REFUSED (4) face 2 -- T2, untouched and unmixed

## 13. 1e-4 is a different defect: the target's units

At 1e-4 all three bodies still refuse, and the failures moved to face 3 (difference,
union) and face 0 (intersection).  The eight cells sit on the hole ring, whose chords run
to 0.103 against a median of 0.0024, and their sags are 1.04e-4 .. 3.88e-4.  The CDT's
target is `mesher_edge = clamp(sqrt(8*defl), 1e-2, 0.5)`, which is a number in *uv*; the
final check measures sag in space.  On face 3 the uv scale is roughly 7:1, so the interior
is refined to a 3D edge of ~0.2 while the check wants ~0.03.

So the next task is the target, not the mesher: either measure the target in 3D (a chord
long enough that its sag exceeds the deflection) or scale `mesher_edge` by the chart's
uv-to-space jacobian.  Nothing about collapse is involved in that page, and the collapse
rule above must not be extended to cover it.

## 14. 1e-4 was the boundary, not the target

Section 13 guessed the target's units.  The measurement says otherwise: at 1e-4 the cone
chart's own trim ring is already over the limit before any triangle exists.  Every ring
chord is constrained, so the mesher can never split one; a ring chord over the deflection
is unfixable downstream.

    defl 1e-3  face 3 max_sag=2.16e-13 (772 chords)   face 7 max_sag=9.45e-04 over=0 over0.9=36
    defl 1e-4  face 3 max_sag=2.16e-13 (904 chords)   face 7 max_sag=5.58e-04 over=8 over0.9=117

The wall face is clean at both deflections, and every chord that curves measures 0 or
1e-13 elsewhere, including the 3.0-long straight ones.  The eight bad chords are the
boolean's own cut: face 7's ring is a chain of twenty-one degree-1 polylines
(`control=2 samples=2`) whose sag is identical at 1e-3 and 1e-4 (1.6e-4 .. 2.0e-3), because
a two-point edge cannot respond to a deflection, plus two circle edges that do respond.

Those polylines are densified in production -- `tessellate_densify_polyline` in the shared
per-edge sample cache, so both faces keep welding -- and the densifier decides on

    seed_gap = tessellate_chart_gap(carrier, other, seed) > 0.35 * deflection

the distance from the carrier point at the parameter midpoint to the OTHER surface.  On a
near-tangent pair the two surfaces almost meet along the cut, so that gap says nothing
about how far the chord leaves its own carrier:

    defl 1e-4  edge=31 length=0.103046600 gap=1.113789e-05 limit=3.500000e-05 keep
    defl 1e-4  edge=30 length=0.110644124 gap=8.530818e-05 split -> halves keep

Edge 31 is the chord with a 5.58e-04 sag: the wall is 1.1e-05 away, its own surface is 5.58e-04
away.  The densifier certified it because it only ever asked about the wall, and the surface
check then refused the triangles that carry it -- on face 3, whose ring is otherwise perfect.

The rule is now two distances: split when the neighbouring surface is further than the sag
allowance, or when the chord's midpoint leaves its own surface by more than the deflection.
Both are measured at the parameter midpoint, the same quantity the interior refinement
already uses, and the new test's limit is the deflection itself rather than a fraction of it,
so the rule is dead wherever the page already passed.  Measured with the production headers:

    difference 5e-1  ok  2154/1079   (unchanged)
    difference 1e-3  ok 19104/9554   (unchanged)
    difference 1e-4  REFUSED (4) face 7  refinement budget exhausted  (was face 3, sag)
    union      5e-1  ok  1616/810    (unchanged)
    union      1e-3  ok  8838/4421   (unchanged)
    union      1e-4  ok 44455/22289  (was REFUSED (6) face 3)
    intersection 5e-1 ok 1996/1000   (unchanged)
    intersection 1e-3 REFUSED (4) face 2   T2, untouched and unmixed

Union's 1e-4 page passes the surface check because of that one rule, though its mesh still has 145 open edges (next paragraph).  Difference's 1e-4 page now fails further in,
on the collapsed chart again: the ring fix lets the fine mesh start, and at 1e-4 the CDT
already emits ~56k triangles on face 7 (9226 at 1e-3), after which refinement wants more than
its `8 * triangles + 64` split budget -- 451,864 splits, every one on a different edge, so it
is a cascade and not a cycle.  Raising the budget 64-fold turns it into
`tessellate: trimmed face exceeds the triangle limit`.  That page is the collapsed chart's
scale, not its rule, and it is where the next task starts.

## 15. What T2a leaves open

Two walls remain on the 1e-4 page, and neither is the boundary:

  * difference, face 7 -- the collapsed cone chart.  With the ring fixed the page gets
    past the surface check and then refinement wants `451,864` splits on a mesh the CDT
    already refined to ~56k triangles (`8 * triangles + 64` is 451,864 at that size).  Every
    split is on a different edge, so it is a cascade and not the re-split cycle of section
    11; a 64-fold budget turns the refusal into `tessellate: trimmed face exceeds the
    triangle limit`.  The collapsed rule is not the lever here.
  * union, 1e-4 -- the surface check passes (44455 triangles, 22289 positions) but the mesh
    has 145 open edges, all in one chain: v = 0.075 .. 0.175 on the belly's side patch,
    z = 0.225 .. 0.525, radius 0.685 .. 0.699 about the cone axis, with xy on the unit
    circle near (0, -0.999).  The chain's edge lengths alternate between 7.6e-04 and its
    own half, 3.8e-04, which is the signature of a T-junction rather than a missing face --
    the two belly side patches share the vertical line x = 0, y = -1, and their interior
    vertices are independent by construction, so the weld has to come from the shared ring
    samples.  That chain is the next task, and it is the reason the union's 1e-4 case is
    pinned as a skipped test instead of a passing one.

## 16. The coverage guarantee, and what the pages mean now

After the measurements above, the guarantee the operations offer is this one, and it is the
one the tests now encode:

| page | difference | union | intersection |
|---|---|---|---|
| 5e-1 | watertight, 2154 triangles | watertight, 1616 | watertight, 1996 |
| 1e-3 | watertight, 19104 triangles | watertight, 8838 | watertight, 14482 |
| 1e-4 | refused, reason 6 (sag) | watertight, 44582 | refused, reason 6 (sag) |

`difference` guarantees a watertight mesh down to `deflection = 1e-3`.  The 1e-4 page is a
documented limit, not a defect being worked on: section 15 measures that the face would need
of order 450000 triangles, and the owner's decision of 2026-12-13 fixes the floor at 1e-3.

`union` guarantees 1e-4 as of T2b (section 14b).  `intersection` at 1e-3 is closed by T2
(section 17); its 1e-4 page is the same sag floor as the difference's, so the documented limit
applies to both.

The four merged commits of this series are T1b (`0f3a5bd`, the collapsed row keeps bisecting),
T2a (`932af01`, a densified chord is tested against its own surface), T2b (`62190a2`, the CDT
perturbation stays below every edge -- the perturbation was 1e-13 with a quadratic growth that
reached 4e-05 at the point counts of the 1e-4 charts and left 145 single-use edges in the union's
belly mesh) and T2 (2efaf93, the refinement queue is ordered by chord length).

## 17. T2: the refinement was starved, not diverging

The order only matters where a page would otherwise starve.  Measured on the production tree with
the order selectable (chord length, the old stack, chord midpoint sag), the difference at 1e-3 comes
out bit identical from all three -- 19104 triangles, 30 splits on face 3 and none on face 7, the same
sag distribution -- and the union at 1e-4 is 44582 both before and after.  The intersection at 1e-3
is the only page the order moves, from a refusal to 14482 triangles.  The page sizes themselves are
set by the section polyline's 1e-5 samples, which the mesher may not split; that is T2a's contract
with the union's 1e-4 page (ledger section 28).


Section 16 asked why the intersection's cone wanted more than 2e6 triangles at 1e-3 where the
same cone on the difference body wanted 13397.  The answer is that it did not: the refinement
was spending its budget in the wrong place.

Counting every decision of the loop (`POPSTAT`) gives `pops=889693 splits=89408 retires=11460
okays=640326 queue=199918`, and the triangles still over the bound when the budget died
(`STUCK`) are 6909 strong, with chords from 0.088 to 1.341, one of them spanning the apex.  Their
edges are neither protected nor retired: every edge of the sampled stuck triangles reports
`adj=1 settled=0 queued=1`.  The queue was a `std::vector` used last-in-first-out, so the walk
descended into the region it entered last and burned all 89408 splits inside it while 769957
edges waited; 640326 of the pops were re-checks of chords that already met the bound.

The fix is the order, not the metric: the queue is a max-heap on chord length, so the widest
deviation is refined first and the bound is reached with the fewest splits.  The intersection at
1e-3 now needs 14482 triangles instead of 368800 and meshes watertight; every other page is bit
identical to section 16's table, and the intersection at 1e-4 now refuses on the sag bound like
the difference body rather than on the budget.

Two options were measured dead on the way.  Retriangulating the 1-ring of an interior point
(the owner's first choice) is conforming by construction but cannot shorten the parent's long
edge, so it converges to a floor set by that edge (`sag=9.018443e-04 longest=1.254336e-01` on
face 3) and then manufactures slivers.  Splicing a chord at the existing vertex that blocks its
midpoint, instead of retiring it, still exhausted the budget, because most retirements were not
the blocker.
