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
