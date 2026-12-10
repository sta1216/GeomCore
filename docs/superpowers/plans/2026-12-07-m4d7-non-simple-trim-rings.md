# M4d-7: non-simple trim rings and the trimmed-face mesher - plan

Design: `docs/superpowers/specs/2026-12-06-m4d7-non-simple-trim-rings-design.md`.
Evidence: ADR-0049, M4d-6 ledger, `probe_split` (2026-12-07).

Carrier branch: `sdd/m4d5b` (continues M4d-6). One commit per task, ledger
`.superpowers/sdd/m4d7-non-simple-trim-rings/progress.md` updated before each
commit. TDD: every task starts with a failing test, run and recorded.

## Task 1: RED tests for the split and the two missing identities

Files: `tests/unit/trimmed_domain_test.cpp`, `tests/unit/boolean_nurbs_cone_test.cpp`.

1. Unit pin for `detail::trimmed_split_self_intersections`: a synthetic proper
   crossing (ring `(0,0),(2,2),(2,0),(0,2)`), expecting two pieces whose signed
   twice-areas sum to the parent's (zero) and whose absolute areas are equal
   (`4` twice-area each). Today the helper does not exist, so this pin is RED by
   compilation.
2. Cone lane: `nurbs cone boolean: the difference weighs` and `: the intersection
   weighs` - `mass_properties` volume within `1e-7` relative of
   `detail::curved_solid_volume`, for the cone-cut difference and intersection
   bodies. Today both refuse with `triangulate_trimmed_domain: triangulation
   failed`.
3. Keep `the mesh and the weight are still deferred` unchanged for now (Task 4
   flips it).

Run: `.\build-rel\tests\Release\geom_tests.exe --test-case="trimmed domain:*,nurbs cone boolean:*"`.
Record the failing values in the ledger.

## Task 2: split self-intersecting rings inside the domain triangulator

Files: `include/geom/brep/trimmed_domain.hpp`, `tests/unit/trimmed_domain_test.cpp`.

1. Add `detail::trimmed_split_self_intersections(const std::vector<Point2d>& ring)`
   returning the simple pieces: find a proper crossing with the `predicates2`
   orientation predicates, insert the computed intersection point after each
   crossed vertex, restart (bounded by `ring.size()` iterations), then reuse
   `trimmed_pinch_pieces`. Refuse (return the ring unchanged plus a flag) when a
   proper crossing remains.
2. In `triangulate_trimmed_domain`, before the one-outer-ring check: if any ring
   has a proper self-intersection, split it and continue with the pieces - the
   largest piece with the parent's winding is the outer ring, the others become
   holes (winding inverted to hole orientation), so the existing multi-ring path
   runs unchanged.
3. Run the Task 1 pins and the cone lane; the two identities must weigh.

## Task 3: the trimmed-face mesher (B1, band-clipped layout)

Files: `include/geom/brep/tessellate.hpp` (band layout), `tests/unit/tessellate_trimmed_test.cpp`.

1. Pin the mesher: the deferred cone case's mesh must exist, be watertight
   (`tessellate` validates boundary neighbours) and every triangle within the
   deflection bound, for difference, intersection and union.
2. Band-clip the trimmed uv domain: slabs between consecutive ring-vertex v
   values, ring clipped per slab, triangulated per slab, band-line points shared
   between neighbours; keep `tessellate_refine_trimmed_edges` as the final sag
   insurance (it now starts from short chords).
3. Flip `nurbs cone boolean: the result is meshed and weighed` to
   `REQUIRE(mesh)` + `REQUIRE(mass)`.

## Task 4: lanes, suite, docs, push

1. Lanes: `nurbs cone boolean:*`, `nurbs cylinder boolean:*`,
   `trimmed tessellation:*`, `*boolean_solid_curved*`, `trimmed domain:*`.
2. Full Release suite (expect 1337 + new cases). ADR-0049 gains the resolution
   paragraph; this plan gains `## Status as delivered`; M4d-6's plan gets a
   pointer.
3. Commit, ledger completion lines, push `sdd/m4d5b`.
## Status as delivered (2026-12-07)

Task 1 and Task 2 are delivered on `sdd/m4d5b`:

- `c31696c` accepts the M4d-7 design and records this plan.
- `8d27c55` is the RED commit: the splitter tests fail with C2039 at
  `tests/unit/trimmed_domain_test.cpp:587` and `:606`.
- `e5243c6` fixes the real cause of the mass residual. The residual was not a
  mis-signed piece and not the step floor: `trimmed_build_ring` unwrapped a loop
  vertex across the cone's collapsed apex row, where a whole-period tie rounds
  the wrong way, so the ring folded onto the seam sliver and bounded the
  poke-out patch instead of the cavity wall. `trimmed_collapsed_period_step`
  keeps that step, the cone ring is `n=365 twice_area=+17.887450558`, and the
  lane reports `30 cases | 30 passed | 561 assertions`.
- Mass now agrees with the independent analytic reference to `3.1e-6` on the
  difference and `1.8e-5` on the intersection. The tests pin those analytic
  values at `1e-4` and keep `curved_solid_volume` as a `1e-3` cross-check, because
  the two integrators differ by `5.5e-4` on the small body and the original
  `1e-7` mass-vs-curved bound was unreachable in principle.

Tasks 3 and 4 are **not** delivered here. The Part 2 mesher was written and
validated (a constrained-Delaunay mesher in `include/geom/brep/trimmed_cdt.hpp`,
685- and 681-triangle exact-area meshes of the holed wall and the cone chart),
but wiring it into `tessellate` exposed a different blocker than this plan
assumed: the tessellator builds the cone chart's window ring with its collapsed
apex row merged, so the ring wraps the chart and is not a simple polygon. That
work, plus the refinement convergence and watertightness it needs, is scoped in
`docs/superpowers/specs/2026-12-07-m4d7b-periodic-trim-windows-design.md`
(M4d-7b). The M4d-7 Task 3/4 text above stays as the record of what was planned.

## Status as delivered (2026-12-10)

M4d-7b and M4d-7c are delivered as far as the mesher arc goes:

- **M4d-7b landed** (`289977d`, `304903d`): the tessellation opens the cone
  chart's window ring in its own periodic layout, so the ring of a full chart
  window is a simple polygon again, and both seam copies of the collapsed apex
  stay on the ring.
- **M4d-7c landed for planar faces** (`e74ff8a`): a planar ring that crosses
  itself is repaired by re-sampling the boundary edge that takes part in the
  crossing, bounded to two rounds. The prism x cone union tessellates at `5e-1`
  (watertight, 1616 triangles, mass unchanged) instead of failing with
  `tessellate: planar face triangulation failed`.
- **M4d-7c is open for the curved faces at `1e-3`.** `difference` and
  `intersection` still refuse, and the measured reason is not the refinement
  budget: the sag loop chases circumferential chords whose midpoint is already a
  mesh vertex, and the triangles that remain above the deflection are the
  chart's own chord error (`h^2/(8R)` against a target that assumes `R = 1`).
  Closing it needs anisotropic u spacing on the cone chart. See the 2026-12-10
  update in `docs/adr/0049-non-simple-trim-rings.md` and the M4d-7c ledger.
- The deferred case `nurbs cone boolean: the mesh is still deferred` stays; the
  target behaviour is pinned by the skipped case `nurbs cone boolean: the fine
  deflection tessellates the cavity`.