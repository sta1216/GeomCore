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

### 7.2 Decision: repair the T-junctions, selected by sag

R2 becomes a **conforming repair of near-edge vertices inside the refinement pass**, not a
ring-run collapse. Three reasons, all measured:

1. A ring collapse has nothing left to do: the apex samples are already one vertex, and a
   collapse of the 1.5687 row would change a mesh that is correct in uv.
2. An unconditional T-junction repair is not allowed: the accepted 5e-1 face 7 also has one
   (`tri=(800,1050,1062)`, where 1050 lies on 800-1062), so repairing every T-junction
   would move the 5e-1 counts. The repair must be selected by the same sag criterion the
   loop uses; those 5e-1 rulings are straight, sag 0, and are not selected.
3. A pre-pass is simpler than a per-split repair: the T-junctions exist at entry, so
   repairing them once leaves the loop's adjacency bookkeeping untouched.

### 7.3 The change

New `detail::tessellate_repair_near_edge_vertices(state, projection, triangles, deflection,
face, &repairs)` in `include/geom/brep/tessellate.hpp`, called at the top of
`tessellate_refine_trimmed_edges` (`:2221`) before the adjacency map is built. It returns
the number of repairs (expected 0 on every 5e-1 mesh). For every interior edge `a-b` of the
alive mesh:

- compute the chord sag exactly as the loop does (uv midpoint, `face_uv_eval`, the
  `tessellate_cone_radial_sag_square` override for cones); skip unless
  `sag > 0.9 * deflection`;
- take the two adjacent triangles; let `m` be the third vertex of the partner triangle, so
  the pair is `t0 = (a,b,c)` and `t1 = (b,m,a)`;
- skip unless `m`'s 3D lift is within `1e-9 * scale` of the uv midpoint of `a-b` (the R1
  test, now with the loop's own adjacency);
- require `t1`'s 3D area to be at most `1e-24`; otherwise count it as unexpected and leave
  the pair alone;
- delete `t1` and replace `t0` by `(a,m,c)` and `(m,b,c)`. `m` is an existing vertex, so no
  position is appended.

Iterate until no repair fires (one repair can expose another). Positions never change;
triangles shrink by one per repair. The repaired chords disappear, and the 60-degree chords
of that row become 30-degree ones with `sag = r (1 - cos 15) = 4.7e-4 < 9e-4`. If a chord is
still over the limit and its midpoint coincides with a vertex but no degenerate partner
exists, leave it unsplit: the final centroid check then reports "trimmed face does not
follow the surface" instead of exhausting the budget.

### 7.4 RED test

`tests/unit/tessellate_trimmed_test.cpp`, new case "trimmed tessellation: a near-apex chord
splits at its existing vertex (M4d-7c)":

- cone `geom::make_cone(Point3d{0,0,0}, Vec3d{0,0,1}, 1.0, 1.6, 1e-9)` (include
  `<geom/brep/primitives.hpp>`); projection `face_uv_projection(cone, cone.face(lateral),
  1e-9)`;
- positions from `face_uv_eval(projection, ...)`: `a = (0, 1.568731773947)`,
  `b = (1.047197551197, 1.568731773947)`, `m = (0.523598775598, 1.568731773947)`,
  `c = (0.523598775598, 1.53)`, `d = (0, 1.53)`, `e = (1.047197551197, 1.53)`;
- triangles `{(a,b,c), (b,m,a), (m,a,d), (b,m,e)}` - the sliver `(b,m,a)` is the partner
  whose edge `a-b` the chord uses; `TessellateState` built as in the existing
  projection-failure case (`:330-357`); call `tessellate_refine_trimmed_edges(state,
  projection.value(), triangles, {}, 1e-3, lateral)`;
- assertions, all of which fail today: no error; no two positions within
  `1e-9 * scale`; every edge used by exactly two triangles; no triangle with a repeated
  index; no triangle with 3D area below `1e-30`.

Today the split appends a seventh position 7e-13 from `m` and the fan opens up - the
section 1 cascade at small scale.

### 7.5 Acceptance and guardrails

- `probe_tess.cpp`: 1e-3 and 1e-4 tessellate for difference, intersection and union; the
  repair count is greater than 0 on difference face 7 and intersection face 2; the 5e-1
  repair count is 0 and counts `2154/1079`, `1996/1000`, `1616/810` and masses
  `11.9430783044355`, `0.755287327798986`, `12.7640811833456` do not move.
- The three pinned tests flip: `tests/unit/boolean_nurbs_cone_test.cpp:105`, `:278`, and
  `:202` unskipped.
- Four lanes plus the full suite. `hash_mesh` will change for the repaired meshes: the
  guard is the explicit counts above, not the hash.

### 7.6 Stop rules and rollback

- If the repair fires on any 5e-1 mesh, the selection criterion is wrong: stop and report,
  do not widen the tolerance.
- If 1e-3 still refuses after the repair, record the new failure (centroid or watertight)
  and stop for design review. The union's 7 centroid failures (1.15e-3..1.38e-3 on face 7)
  are a separate defect and are not part of R2.
- Rollback: one `git revert`. The change is one function plus one call, no header or ABI
  change.
