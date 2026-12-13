# M4d-7b: periodic trim windows and the trimmed-face mesher

Design: `docs/superpowers/specs/2026-12-07-m4d7b-periodic-trim-windows-design.md`.
Ledger: `.superpowers/sdd/m4d7-non-simple-trim-rings/progress.md` (gitignored).

## Goal

Mesh a trimmed curved face through a uv-limited constrained Delaunay mesh so a
non-rectilinear trim (a cone chart window, a slanted cylinder cap) meshes to the
deflection instead of being refused, and so the deferred M4d-6 case flips from
"the mesh is refused" to "the mesh exists and is watertight".

Two facts carry over from M4d-7 and must not be re-litigated:

* The mass residual that motivated M4d-7 was a folded chart window, not a bad
  ring split; it is fixed in `e5243c6` and accepted against the analytic
  volumes at `1e-4`.
* The constrained-Delaunay mesher itself works. Measured on the cone-chart
  faces at `deflection 1e-3`: 104 triangles for the 365-sample difference ring,
  mesh area exactly equal to ring area, every constraint edge present. The
  blocker is that the tessellator builds the window ring with the collapsed apex
  row merged, so the ring wraps the chart and is not a simple polygon.

## Constraints

* Boundary samples are never split. They are the wireframe the neighbouring
  faces see (M4d-5e pcurve invariants), so every Steiner point stays at least a
  quarter of its target length off every ring segment.
* `triangulate_trimmed_domain` (monotone / ear clip) stays the fallback. Any
  mesher error is a reason to mesh the simple way, not a reason to fail.
* The output `points` prefix stays one entry per ring sample in boundary order;
  `tessellate_expand_trimmed_runs` maps it back to the shared position pool.
* Red/green per task, one commit per task, ledger line before each commit, no
  `task-done`, ASCII only in repo files.
* Fast loop while iterating: build a single test file against the headers with
  `cl` and the fetched doctest, instead of the 20-25 minute `geom_tests` build.
  `geom` is header-only, so this runs the real `TEST_CASE`s.

```
cl /nologo /std:c++20 /EHsc /O2 /DNDEBUG /I D:\ai_geometry\include
   /I D:\ai_geometry\build-rel\_deps\doctest-src
   tests\support\test_main.cpp <one test file> /Fe:<name>.exe
```

`/DNDEBUG` matters: CI builds `RelWithDebInfo` and Release, where `delaunay2`'s
general-position assertions are compiled out, so a fast loop without it would
abort on input the real build accepts.

The full build and the lanes are still required before each commit:

```
cmake --build build-rel --config Release --target geom_tests
.\build-rel\tests\Release\geom_tests.exe --test-case="trimmed domain:*,trimmed cdt:*,trimmed tessellation:*,nurbs cone boolean:*"
```

## Task 1: land the mesher and its wiring

Files: new `include/geom/brep/trimmed_cdt.hpp`, `include/geom/brep/tessellate.hpp`,
new `tests/unit/trimmed_cdt_test.cpp`, `tests/CMakeLists.txt`.

1. RED. Write `trimmed_cdt_test.cpp` with the five domain tests (a square that
   meshes with every constraint edge present once; a straight boundary run whose
   middle samples stay in the prefix but not in the mesh; a hole that is
   excluded; the refinement adding interior points without moving the boundary;
   the three refusal cases). Compile it with the fast loop while
   `trimmed_cdt.hpp` is absent and watch `error C2039:
   'triangulate_trimmed_domain_cdt': is not a member of 'geom::v1::detail'`.
   Commit the tests.
2. GREEN. Bring the header and the wiring back from the stash with all
   `GW_TESS_TRACE` instrumentation deleted, then run the new test file through
   the fast loop.
3. The wiring tries `detail::triangulate_trimmed_domain_cdt(boundaries,
   kMesherInteriorEdge)` in `tessellate_trimmed_polygon_triangles` before
   `triangulate_trimmed_domain`, and the rectilinear-only refusal in
   `tessellate_trimmed_face` becomes a `strips` decision instead of an error.
   The outer ring is restored to its unsimplified samples when a hole
   disqualifies the strip path.
4. Run the lanes. A previously refused case may now mesh; the affected tests are
   updated in this task, each with the measurement in its comment. The deferred
   cone case must still be refused here (its ring is the periodic window, which
   is Part A), so the test keeps its refusal assertion.
5. Commit.

## Task 2: Part A, the collapsed row keeps its far copy

Files: `include/geom/brep/tessellate.hpp`, `tests/unit/trimmed_domain_test.cpp`.

1. RED. A test that tessellates the cone-lane difference body at `1e-3` and
   asserts the cone face's ring is a simple polygon spanning about one period
   (no repeated position on the apex row, no proper self-crossing).
2. GREEN. Stop dropping a sample whose position repeats the previous one when
   the sample sits on a collapsed row, and expand the row after the ring is
   built (`tessellate_expand_collapsed_row`), mirroring
   `trimmed_expand_collapsed_side`.
3. Commit.

## Task 3: Part B, the seam cut

1. RED. A unit test on a ring that still wraps one period and touches a
   collapsed row on both ends: the mesher must cut it at a seam and produce two
   simple domains.
2. GREEN. Cut by u drift with duplicated cut endpoints, shift the far copy by
   one period.
3. Lanes: the cone boolean meshes; `trimmed tessellation: a slanted trim ...`
   is re-measured.
4. Commit.

## Task 4: Part C, refinement convergence and watertightness

1. RED. `open == 0` and `nonmanifold == 0` for the three cone-lane bodies at
   `1e-3` and `1e-4`, and the same for the slanted cylinder.
2. GREEN. Replace the split counter with pass-based sweeps; test the re-sampling
   hypothesis for the 114 open edges.
3. Commit.

## Task 5: flip the deferred case

Files: `tests/unit/boolean_nurbs_cone_test.cpp`.

1. `TEST_CASE("nurbs cone boolean: the mesh is still deferred")` becomes the
   mesh case: `REQUIRE(tessellate(...).has_value())`, triangle and position
   counts positive, `open == 0`, and the mass values of M4d-7 unchanged.
2. Lanes plus the full suite.
3. Commit.

## Task 6: close out

ADR-0049 resolution paragraph, this plan's `## Status as delivered`, the M4d-7
plan pointer, ledger completion lines, push `sdd/m4d5b`.
