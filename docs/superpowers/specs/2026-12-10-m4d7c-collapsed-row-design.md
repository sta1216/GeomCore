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
