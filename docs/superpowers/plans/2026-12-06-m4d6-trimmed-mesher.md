# M4d-6 Trimmed Curved-Face Mesher Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use subagent-driven-development (recommended) or executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make the trimmed curved faces that `boolean_solid_curved` already produces tessellable and mass-integrable, by replacing the rectilinear-only gates with one shared, linear-time uv triangulation kernel that handles weakly simple rings.

**Architecture:** `triangulate_trimmed_domain` (the seam both consumers already call) gains pinch normalisation and a monotone-decomposition triangulator with a constrained Lawson flip pass; `tessellate` and `mass_properties` drop their two rectilinear refusals and keep their fast paths for genuinely rectilinear rings only, so existing lanes stay bit-identical.

**Tech Stack:** C++20, header-only `include/geom`, doctest, CMake Release build in `build-rel`.

**Spec:** `docs/superpowers/specs/2026-12-06-m4d6-trimmed-mesher-design.md`

## Global Constraints

- Header-only library: all new code lives under `include/geom/`, namespace `geom::v1` (helpers in `geom::v1::detail`); no new dependencies.
- Determinism: identical inputs must produce identical triangles and point order; every sort/tie-break must be a total order (lexicographic on (v, u), then index).
- Boundary vertices are fixed by the neighbouring faces: the kernel may add interior vertices, never split, drop, or move a boundary vertex or boundary edge.
- Rectilinear lanes (`trimmed tessellation:*`, `mass properties:*`, `tessellate:*`, `nurbs tessellate:*`) keep their current case/assertion counts and numbers; strips stay the rectilinear fast path.
- Exact error strings: existing messages must not change; new failures are `Errc::degenerate` / `Errc::numeric_failure` with the face id in the first payload field.
- Build: `cd D:\ai_geometry\build-rel; cmake --build . --target geom_tests --config Release` (test-only change ≈ 12 min, header change ≈ 4-12 min).
- Test: `cd D:\ai_geometry; .\build-rel\tests\Release\geom_tests.exe --test-case="<wildcard>"`; a bare name runs all 1330 cases.
- Spec decision carried in: no interior Steiner points in this milestone — a monotone polygon is always triangulable without Steiner points, and deflection refinement already inserts interior vertices where the sag demands them. Record this in the ledger when Task 3 lands.

## Review Focus

- **A ring whose repeated vertex is equal only to 1e-12, not bitwise.** Expected: it triangulates or is refused with `Errc::degenerate` — never an infinite loop, never a silently self-overlapping mesh. Test in Task 2.
- **A hole that touches the outer ring at a vertex.** Expected: explicit `trimmed domain: hole touches the outer ring` error, not a crash or a hang. Test in Task 2.
- **A periodic (u-wrapped) trimmed face whose cut crosses the seam.** Expected: meshed watertight, no crack between the two pieces — the periodic pieces path must survive the new kernel. Covered by the existing `QA-13: trimmed tessellation is watertight, finite and deterministic` and `QA-20: the holed window cylinder meshes and weighs consistently`, which Task 4 re-runs in its lane step; these faces stay rectilinear and therefore keep the strip path, so the seam test is a regression, not a new kernel path.
- **A deflection coarser than the boundary sampling** (e.g. 1e-3 with 1e-5 rings). Expected: a watertight mesh within deflection, no refinement exhaustion. Test in Task 4.
- **A triangle whose centroid sag exceeds the deflection after refinement.** Expected: the centroid sag check at `tessellate.hpp:2513+` still rejects it with the exact current message. The check is untouched by this plan; Task 4's cone acceptance case exercises it at 1e-3 (a mesh that broke the bound would fail there), and Task 4 Step 6 re-runs the existing `trimmed tessellation:*` lane that owns the message.

---

### Task 1: RED — the acceptance tests that fail today

**Files:**
- Modify: `tests/unit/boolean_nurbs_cone_test.cpp` (add one TEST_CASE and three includes)
- Modify: `tests/unit/trimmed_domain_test.cpp` (add one TEST_CASE and two local helpers)

**Interfaces:**
- Consumes: `tessellate(const Brep&, const TessellationOptions&) -> Result<TriMesh>` with `TessellationOptions{.deflection, .angle_tolerance}` and `TriMesh{.positions, .triangles, .triangle_face}` (`tessellate.hpp:37-52`, `:3005`); `mass_properties(const Brep&, const MassPropertiesOptions&) -> Result<MassProperties>` with `MassProperties{.volume, .centroid, .inertia}` and `MassPropertiesOptions{.sampling_deflection = 1e-9, .quadrature_order = 24, .curved_sampling_deflection = 1e-5}` (`mass_properties.hpp:76-95`, `:923`); the cone test's existing helpers `section_prism(height, tolerance)`, `cone_cutter()`, `boolean(a, b, op, tolerance) -> Result<Brep>`, `volume_of(brep)`; `triangulate_trimmed_domain(std::span<const TrimmedBoundary>) -> Result<TrimmedUvTriangulation>` with `TrimmedBoundary{.points, .arcs, .outer}` and `TrimmedUvTriangulation{.points, .triangles}` (`trimmed_domain.hpp:30-41`, `:463`).
- Produces: two failing tests that later tasks must turn green.

- [ ] **Step 1: Write the failing cone-lane acceptance test**

Add to `tests/unit/boolean_nurbs_cone_test.cpp`, after the existing "the union adds both" case, with new includes `<geom/brep/mass_properties.hpp>`, `<geom/brep/tessellate.hpp>` and `<map>`:

```cpp
TEST_CASE("nurbs cone boolean: the result is meshed and weighed") {
  const Result<Brep> prism = section_prism(3.0, kTolerance);
  REQUIRE(prism.has_value());
  const Result<Brep> cone = cone_cutter();
  REQUIRE(cone.has_value());

  const auto mesh_is_watertight = [](const TriMesh& mesh) {
    std::map<std::pair<std::uint32_t, std::uint32_t>, std::uint32_t> uses;
    for (const std::array<std::uint32_t, 3>& triangle : mesh.triangles) {
      for (int k = 0; k < 3; ++k) {
        std::uint32_t a = triangle[static_cast<std::size_t>(k)];
        std::uint32_t b = triangle[static_cast<std::size_t>((k + 1) % 3)];
        if (a > b) std::swap(a, b);
        ++uses[{a, b}];
      }
    }
    if (uses.empty()) return false;
    for (const auto& entry : uses) {
      if (entry.second != 2u) return false;
    }
    return true;
  };

  for (const SolidBooleanOp op : {SolidBooleanOp::difference, SolidBooleanOp::union_}) {
    Result<Brep> body = boolean(prism.value(), cone.value(), op, kTolerance);
    REQUIRE(body.has_value());
    const Brep& solid = body.value();

    const Result<TriMesh> coarse =
        tessellate(solid, TessellationOptions{.deflection = 1e-3});
    REQUIRE(coarse.has_value());
    CHECK(mesh_is_watertight(coarse.value()));
    for (const double deflection : {2e-4, 1e-4}) {
      const Result<TriMesh> fine = tessellate(solid, TessellationOptions{.deflection = deflection});
      CHECK(fine.has_value());
    }

    const Result<MassProperties> mass = mass_properties(solid, MassPropertiesOptions{});
    REQUIRE(mass.has_value());
    const double expected = volume_of(solid);
    CHECK(std::fabs(mass.value().volume - expected) <= 1e-7 * expected);
  }
}
```

- [ ] **Step 2: Write the failing weak-simplicity test**

Add to `tests/unit/trimmed_domain_test.cpp` in its anonymous namespace:

```cpp
double pinched_ring_area(const std::vector<Point2d>& points) {
  double twice = 0.0;
  for (std::size_t i = 0; i < points.size(); ++i) {
    const Point2d& a = points[i];
    const Point2d& b = points[(i + 1) % points.size()];
    twice += a[0] * b[1] - b[0] * a[1];
  }
  return 0.5 * twice;
}

double pinched_mesh_area(const TrimmedUvTriangulation& mesh) {
  double total = 0.0;
  for (const std::array<std::uint32_t, 3>& triangle : mesh.triangles) {
    const Point2d& a = mesh.points[triangle[0]];
    const Point2d& b = mesh.points[triangle[1]];
    const Point2d& c = mesh.points[triangle[2]];
    total += 0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]));
  }
  return total;
}
```

and the case:

```cpp
TEST_CASE("trimmed domain: a ring that touches itself at a repeated vertex triangulates") {
  // Two unit squares sharing the edge from (1, 0) to (1, 1), written as one ring
  // of eight points: the shared edge is walked once in each direction, so the
  // ring touches itself at (1, 0) and at (1, 1).
  TrimmedBoundary ring;
  ring.outer = true;
  ring.points = {{1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}, {0.0, 0.0},
                 {1.0, 0.0}, {2.0, 0.0}, {2.0, 1.0}, {1.0, 1.0}};
  ring.arcs.resize(ring.points.size());

  const Result<TrimmedUvTriangulation> mesh =
      triangulate_trimmed_domain(std::span<const TrimmedBoundary>(&ring, 1));
  REQUIRE(mesh.has_value());
  CHECK(mesh.value().triangles.size() == 4u);  // two triangles per unit square
  CHECK(pinched_mesh_area(mesh.value()) == doctest::Approx(pinched_ring_area(ring.points)));
}
```

- [ ] **Step 3: Run both tests to verify they fail**

Run: `.\build-rel\tests\Release\geom_tests.exe --test-case="nurbs cone boolean:*,trimmed domain: a ring that touches itself at a repeated vertex*"`
Expected: the cone case fails on `REQUIRE(coarse.has_value())` with `tessellate: trimmed curved face boundary is not rectilinear`; the domain case fails on `REQUIRE(mesh.has_value())` with `triangulate_trimmed_domain: triangulation failed`. Record both messages in the ledger.

- [ ] **Step 4: Commit the RED tests**

```bash
git add tests/unit/boolean_nurbs_cone_test.cpp tests/unit/trimmed_domain_test.cpp
git commit -m "test(brep): demand a mesh and a weight for trimmed curved faces (M4d-6 RED)"
```

Task 1's completion line is recorded after Task 2 turns it green (the RED run cannot be recorded by `task-done`).

---

### Task 2: Pinch normalisation in `triangulate_trimmed_domain`

**Files:**
- Modify: `include/geom/brep/trimmed_domain.hpp` (before `triangulate_trimmed_domain` at `:463`, plus its ring-append section at `:521-547`)
- Test: `tests/unit/trimmed_domain_test.cpp`

**Interfaces:**
- Consumes: `TrimmedBoundary`, `detail::FaceUvProjection`, `Polygon2d`, `Triangulation2`, `detail::same_xy`, `detail::splice_hole`-independent helpers from `include/geom/cgeom/triangulate2.hpp`.
- Produces: `geom::v1::detail::trimmed_split_pinched_ring(const TrimmedBoundary& ring, std::vector<TrimmedBoundary>& out) -> bool` (true when the ring was split at least once; `out` receives simple sub-rings with the pinch coordinates duplicated) and `geom::v1::detail::trimmed_point_in_ring(const std::vector<Point2d>& ring, const Point2d& p) -> bool` (ray casting along +u with `sign_orient2d`; a point exactly on an edge counts as inside). `triangulate_trimmed_domain` keeps its signature and now handles pinched outer rings.

- [ ] **Step 1: Write the failing tests for the split helpers and the hole-on-pinch error**

Add to `tests/unit/trimmed_domain_test.cpp`:

```cpp
TEST_CASE("trimmed domain: a pinched ring splits into simple sub-rings") {
  TrimmedBoundary ring;
  ring.outer = true;
  ring.points = {{1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}, {0.0, 0.0},
                 {1.0, 0.0}, {2.0, 0.0}, {2.0, 1.0}, {1.0, 1.0}};
  ring.arcs.resize(ring.points.size());

  std::vector<TrimmedBoundary> pieces;
  REQUIRE(geom::detail::trimmed_split_pinched_ring(ring, pieces));
  REQUIRE(pieces.size() == 2u);
  CHECK(pieces[0].points.size() + pieces[1].points.size() == ring.points.size() + 2u);
  CHECK(geom::detail::trimmed_point_in_ring(pieces[0].points, Point2d{0.5, 0.5}));
  CHECK(!geom::detail::trimmed_point_in_ring(pieces[0].points, Point2d{1.5, 0.5}));
  CHECK(geom::detail::trimmed_point_in_ring(pieces[1].points, Point2d{1.5, 0.5}));
}

TEST_CASE("trimmed domain: a hole touching the pinched outer ring is refused") {
  TrimmedBoundary outer;
  outer.outer = true;
  outer.points = {{1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}, {0.0, 0.0},
                  {1.0, 0.0}, {2.0, 0.0}, {2.0, 1.0}, {1.0, 1.0}};
  outer.arcs.resize(outer.points.size());
  TrimmedBoundary hole;
  hole.points = {{1.0, 0.0}, {1.5, 0.25}, {1.5, 0.75}};
  hole.arcs.resize(hole.points.size());

  const std::array<TrimmedBoundary, 2> rings{outer, hole};
  const Result<TrimmedUvTriangulation> mesh = triangulate_trimmed_domain(rings);
  REQUIRE(!mesh.has_value());
  CHECK(mesh.error().code == Errc::degenerate);
  CHECK(mesh.error().message == "trimmed domain: hole touches the outer ring");
}
```

- [ ] **Step 2: Run them to verify they fail**

Run: `.\build-rel\tests\Release\geom_tests.exe --test-case="trimmed domain: a pinched ring*,trimmed domain: a hole touching*"`
Expected: compile fails because `geom::detail::trimmed_split_pinched_ring` and `trimmed_point_in_ring` do not exist. (Writing the test first is the RED state for a new helper; note the exact compiler message in the ledger.)

- [ ] **Step 3: Implement the two helpers and the split path**

In `trimmed_domain.hpp`, inside `namespace detail`, before `trimmed_face_boundaries`:

- `trimmed_point_in_ring`: standard even-odd ray cast along +u. For each edge a→b with `sign_orient2d(a, b, p) == 0` and p within the a-b bounding box return true (on the boundary counts as inside); else count crossings where `(a[1] > p[1]) != (b[1] > p[1])` and the intersection u is > p[0].
- `trimmed_split_pinched_ring`: scan the ring for the first pair `i < j` with `detail::same_xy(points[i], points[j])` and `j != i + 1` (and not the implicit close `(0, n-1)` when both are the same point — a ring whose first and last point coincide is already rejected by the existing duplicate-ring check, so treat it as a repeat and split there too). Emit sub-ring `[i..j]` (points `i..j` inclusive, arcs `i..j-1`) and the complement `[j..n-1] + [0..i]` (its arcs likewise, closing segment `j-1→j` for the first piece and `i-1→i` for the second), then recurse on each piece until no repeat remains. Return true when at least one split happened; copies of the pinch point keep identical coordinates.
- In `triangulate_trimmed_domain`: after the structural checks, replace the single-ring assembly with: for every ring, run `trimmed_split_pinched_ring`; collect sub-rings with their `outer` flag; if there is more than one outer sub-ring, assign each hole to the sub-ring whose `trimmed_point_in_ring` contains the hole's first point (a hole matching no sub-ring keeps the existing `polygon is invalid` path); if a hole vertex equals any outer sub-ring vertex (`same_xy`), return `Error{Errc::degenerate, "trimmed domain: hole touches the outer ring", 0u, 0u}`; triangulate each (outer, assigned holes) group as its own `Polygon2d` and merge the outputs into one `TrimmedUvTriangulation` by deduplicating equal point coordinates (`same_xy`) into a shared pool and offsetting triangle indices. Keep the existing "exactly one outer ring" and duplicate-ring errors for the un-pinched case.

- [ ] **Step 4: Run the new tests and the existing domain lane**

Run: `.\build-rel\tests\Release\geom_tests.exe --test-case="trimmed domain:*"`
Expected: PASS, including the new pinch case (`triangles.size() == 4`, areas equal) and the hole-touching error; existing 12 cases unchanged.

- [ ] **Step 5: Commit**

```bash
git add include/geom/brep/trimmed_domain.hpp tests/unit/trimmed_domain_test.cpp
git commit -m "feat(brep): triangulate weakly simple trimmed rings (M4d-6)"
```

---

### Task 3: Monotone triangulation with a quality flip pass

**Files:**
- Create: `include/geom/brep/trimmed_monotone.hpp`
- Modify: `include/geom/brep/trimmed_domain.hpp` (`:521-547`, the `triangulate_polygon2` call at `:558`)
- Test: `tests/unit/trimmed_domain_test.cpp`

**Interfaces:**
- Consumes: `Polygon2d` (`polygon2.hpp:24`), `Triangulation2{.triangles, .ok}` (`triangulate2.hpp:25`), `TriVertex`, `TriRing`, `detail::dedup_ring`, `detail::remove_collinear_vertices`, `detail::normalize_orientation`, `detail::work_orientation`, `detail::bridge_hole`, `detail::splice_hole`, `detail::lex_less_xy`, `detail::same_xy`, `sign_orient2d` (all already in `include/geom/cgeom/triangulate2.hpp`, namespace `geom::v1::detail`).
- Produces: `geom::v1::detail::triangulate_polygon2_monotone(const Polygon2d& poly) -> std::optional<Triangulation2>` — the same output contract as `triangulate_polygon2` (counter-clockwise triangles, indices into `poly.vertices`), built by y-monotone decomposition and a linear triangulation of each monotone polygon, followed by constrained Lawson flips; `std::nullopt` when the input cannot be decomposed. `triangulate_polygon2` itself is untouched.

- [ ] **Step 1: Write the failing tests**

Add to `tests/unit/trimmed_domain_test.cpp`:

```cpp
TEST_CASE("trimmed domain: a many-vertex star triangulates monotonically with the same area") {
  std::vector<Point2d> ring;
  constexpr std::size_t kSpokes = 200;
  for (std::size_t i = 0; i < kSpokes; ++i) {
    const double angle = 2.0 * std::numbers::pi * static_cast<double>(i) / static_cast<double>(kSpokes);
    const double radius = (i % 2u == 0u) ? 3.0 : 1.0;
    ring.push_back(Point2d{radius * std::cos(angle), radius * std::sin(angle)});
  }
  TrimmedBoundary boundary;
  boundary.outer = true;
  boundary.points = ring;
  boundary.arcs.resize(ring.size());

  const Result<TrimmedUvTriangulation> mesh =
      triangulate_trimmed_domain(std::span<const TrimmedBoundary>(&boundary, 1));
  REQUIRE(mesh.has_value());
  CHECK(mesh.value().triangles.size() == ring.size() - 2u);
  CHECK(pinched_mesh_area(mesh.value()) == doctest::Approx(pinched_ring_area(ring)));

  const Result<TrimmedUvTriangulation> again =
      triangulate_trimmed_domain(std::span<const TrimmedBoundary>(&boundary, 1));
  REQUIRE(again.has_value());
  CHECK(again.value().triangles == mesh.value().triangles);
  CHECK(again.value().points.size() == mesh.value().points.size());
}

TEST_CASE("trimmed domain: a star with a hole keeps the domain area") {
  std::vector<Point2d> outer;
  constexpr std::size_t kSpokes = 120;
  for (std::size_t i = 0; i < kSpokes; ++i) {
    const double angle = 2.0 * std::numbers::pi * static_cast<double>(i) / static_cast<double>(kSpokes);
    const double radius = (i % 2u == 0u) ? 2.0 : 1.2;
    outer.push_back(Point2d{radius * std::cos(angle), radius * std::sin(angle)});
  }
  TrimmedBoundary ring_outer;
  ring_outer.outer = true;
  ring_outer.points = outer;
  ring_outer.arcs.resize(outer.size());
  TrimmedBoundary ring_hole;
  ring_hole.points = {{-0.3, -0.3}, {0.3, -0.3}, {0.3, 0.3}, {-0.3, 0.3}};
  ring_hole.arcs.resize(ring_hole.points.size());

  const std::array<TrimmedBoundary, 2> rings{ring_outer, ring_hole};
  const Result<TrimmedUvTriangulation> mesh = triangulate_trimmed_domain(rings);
  REQUIRE(mesh.has_value());
  CHECK(pinched_mesh_area(mesh.value()) ==
        doctest::Approx(pinched_ring_area(outer) + pinched_ring_area(ring_hole.points)));
}
```

(The star's 200 vertices include collinear-free alternating radii; the area of a self-intersection-free star ring is what `pinched_ring_area` computes.)

- [ ] **Step 2: Run them to record the pre-change behaviour**

Run: `.\build-rel\tests\Release\geom_tests.exe --test-case="trimmed domain: a many-vertex star*,trimmed domain: a star with a hole*"`
Expected: these are behaviour pins, not the RED step — they are expected to pass on today's ear clip (record the actual triangle counts and areas in the ledger so a later regression is visible). If one fails today, that is a finding about the ear clip worth recording before the kernel changes. The RED state comes from Step 3.

- [ ] **Step 3: Write the direct kernel test**

Add:

```cpp
TEST_CASE("trimmed domain: the monotone kernel triangulates without the ear fallback") {
  Polygon2d polygon;
  polygon.ring_starts = {0u, 6u};
  polygon.vertices = {{0.0, 0.0}, {4.0, 0.0}, {4.0, 4.0}, {3.0, 1.0}, {1.0, 1.0}, {0.0, 4.0}};
  const std::optional<Triangulation2> triangulation =
      geom::detail::triangulate_polygon2_monotone(polygon);
  REQUIRE(triangulation.has_value());
  CHECK(triangulation->ok);
  CHECK(triangulation->triangles.size() == 4u);
}
```

Run it; expected compile failure (function missing) — the RED state.

- [ ] **Step 4: Implement `triangulate_polygon2_monotone`**

Create `include/geom/brep/trimmed_monotone.hpp` with the header guard style of the other headers (`#pragma once`, includes `<geom/cgeom/polygon2.hpp>`, `<geom/cgeom/triangulate2.hpp>`, `<geom/cgeom/predicates2.hpp>`) and `namespace geom { inline namespace v1 { namespace detail { ... }}}`:

- `struct TrimmedMonotoneVertex { Point2d p; std::uint32_t original; std::size_t ring; }` and `using TrimmedMonotoneRing = std::vector<TrimmedMonotoneVertex>`.
- Dedup within each ring via `dedup_ring` semantics (same_xy), drop collinear vertices, normalise the outer ring counter-clockwise and holes clockwise (`normalize_orientation`), then bridge every hole with `bridge_hole`/`splice_hole` so one closed ring remains (this is exactly what `triangulate_polygon2` does before ear clipping — reuse those helpers, not a re-implementation).
- Sweep: sort the ring vertices by (v, u, index); maintain the active edge set ordered by u at the current v with a balanced structure (`std::map<double, std::size_t>` keyed by the edge's current intersection u is acceptable, but a `std::set` of edge ids with a comparator that recomputes u is O(n log n)); emit y-monotone polygons when the sweep leaves a vertex that closes a monotone chain (de Berg et al., *Computational Geometry*, §3.2). Tie-break: equal v orders by u ascending; a vertex whose two incident edges are both horizontal is dropped as collinear by the pre-pass.
- Triangulate each emitted monotone polygon with the stack sweep (`§3.2`): no crossing diagonals, area preserved, counter-clockwise per `work_orientation`.
- Lawson flips: for every interior diagonal shared by two triangles, flip when the resulting minimum angle is larger and both new triangles are positively oriented (`sign_orient2d`), the diagonal is not a boundary edge, and neither endpoint pair is a ring vertex pair that already exists as a boundary edge. One pass over the diagonal list, then re-scan flipped diagonals (bounded: stop after `4 * triangles.size()` flips).
- Return `Triangulation2{.triangles = std::move(out), .ok = !out.empty()}`; if any step cannot make progress (no monotone polygon found, or a hole bridge fails), return `std::nullopt` so the caller can fall back.

- [ ] **Step 5: Wire it into `triangulate_trimmed_domain`**

Replace `const Triangulation2 triangulation = triangulate_polygon2(polygon);` with: `std::optional<Triangulation2> monotone = detail::triangulate_polygon2_monotone(polygon); const Triangulation2 triangulation = monotone ? *monotone : triangulate_polygon2(polygon);` and add `#include <geom/brep/trimmed_monotone.hpp>` at the top of `trimmed_domain.hpp`. The ear clip stays only as the safety net; Task 6 measures that the probe fixture does not depend on it.

- [ ] **Step 6: Run the new tests and the whole domain lane**

Run: `.\build-rel\tests\Release\geom_tests.exe --test-case="trimmed domain:*,triangulate2:*"`
Expected: PASS; the direct kernel test returns 4 triangles for the concave hexagon; `triangulate2:*` keeps all 11 cases including "rejects a ring that touches itself at a repeated vertex" (its contract is unchanged because `triangulate_polygon2` is untouched).

- [ ] **Step 7: Commit**

```bash
git add include/geom/brep/trimmed_monotone.hpp include/geom/brep/trimmed_domain.hpp tests/unit/trimmed_domain_test.cpp
git commit -m "feat(brep): triangulate trimmed domains by monotone decomposition with flips (M4d-6)"
```

---

### Task 4: `tessellate` meshes non-rectilinear trimmed faces

**Files:**
- Modify: `include/geom/brep/tessellate.hpp` (`:2278-2300` gates, `:1935-1951` strip entry, `:2019-2075` refinement loop, `:2503-2520` budget error)
- Test: `tests/unit/tessellate_trimmed_test.cpp`, `tests/unit/boolean_nurbs_cone_test.cpp` (already written in Task 1)

**Interfaces:**
- Consumes: the Task 2/3 `triangulate_trimmed_domain`, `tessellate_trimmed_polygon_triangles(std::vector<TessellateTrimmedRing>, FaceId) -> Result<std::vector<std::array<std::uint32_t, 3>>>`, `tessellate_refine_trimmed_edges(TessellateState&, const FaceUvProjection&, std::vector<std::array<std::uint32_t,3>>&, std::vector<std::uint64_t>, double, FaceId) -> Result<void>`.
- Produces: no new public API; `tessellate` stops refusing non-rectilinear trimmed boundaries and keeps the strip path for rectilinear rings only.

- [ ] **Step 1: Write the failing test**

Add to `tests/unit/tessellate_trimmed_test.cpp` (fixtures already in the file's anonymous namespace; if `curved_window_cylinder()` exists, use it, otherwise build a 16-sided cylinder with a rectangular window as the existing cases do):

```cpp
TEST_CASE("trimmed tessellation: a curved cut boundary is meshed, not refused") {
  const Result<Brep> cylinder = windowed_cylinder_fixture();  // existing helper in this file
  REQUIRE(cylinder.has_value());
  const Result<TriMesh> mesh =
      tessellate(cylinder.value(), TessellationOptions{.deflection = 1e-3});
  REQUIRE(mesh.has_value());
  CHECK(!mesh.value().triangles.empty());
  CHECK(mesh.value().triangle_face.size() == mesh.value().triangles.size());
}
```

Name the helper exactly as the file already does (substitute the real fixture name from the existing cases; the plan does not rename it). This test is the RED form only if the fixture's trimmed boundary is curved; the cone-lane case from Task 1 is the authoritative RED. If the fixture is rectilinear, keep the case as a regression and rely on Task 1's cone case for RED.

- [ ] **Step 2: Run to verify the current refusal**

Run: `.\build-rel\tests\Release\geom_tests.exe --test-case="nurbs cone boolean: the result is meshed and weighed"`
Expected: FAIL with `tessellate: trimmed curved face boundary is not rectilinear`.

- [ ] **Step 3: Replace the refusals with the fast-path test**

In `tessellate_trimmed_face`, replace the block at `:2284-2300`:

```cpp
  const bool outer_rectilinear = tessellate_ring_rectilinear(outer.front().points);
  if (outer_rectilinear && !tessellate_canonicalise_ring_runs(outer.front().points)) {
    return Error{Errc::unsupported,
                 "tessellate: trimmed curved face boundary is not rectilinear", id.index(), 0u};
  }
  if (outer_rectilinear) {
    tessellate_snap_rectilinear_ring(outer.front().points);
    tessellate_quantise_ring_coordinates(outer.front().points);
  }
  bool holes_rectilinear = true;
  for (const TessellateTrimmedRing& hole : holes) {
    if (!tessellate_ring_rectilinear(hole.points)) {
      holes_rectilinear = false;
      break;
    }
  }
  if (holes_rectilinear) {
    for (TessellateTrimmedRing& hole : holes) {
      tessellate_snap_rectilinear_ring(hole.points);
      tessellate_quantise_ring_coordinates(hole.points);
    }
  }
```

and gate the strip attempts on `outer_rectilinear && holes_rectilinear`: when either is false, skip straight to the `if (!stripped)` polygon path (set `stripped = false` and leave `triangles` empty). The generic path already maps uv triangles to `state.mesh` positions and runs `tessellate_refine_trimmed_edges`; no other change is needed there for correctness.

- [ ] **Step 4: Order refinement by current sag**

In `tessellate_refine_trimmed_edges` (`:2019`), replace the LIFO `std::vector<std::uint64_t> queue` with a `std::priority_queue<std::pair<double, std::uint64_t>>` ordered by the sag measured for that edge when it was pushed (largest first). Pop, recompute the sag from the current positions (the midpoint estimate is the existing code path), skip when `sag <= sag_limit`, otherwise split and push the new interior edges of the two retriangulated triangles with their recomputed sag. Keep `sag_limit = 0.9 * deflection`, keep the boundary set logic and the cone radial sag special case verbatim.

- [ ] **Step 5: Make the budget error carry the count**

Change the exhaustion error at `:2068` to `Error{Errc::numeric_failure, "tessellate: trimmed face refinement budget is exhausted", id.index(), static_cast<std::uint32_t>(splits)}` and keep `split_budget = 8 * triangles.size() + 64` (already proportional to the initial triangle count). Add a comment that the budget is measured against the initial triangulation, not the growing one.

- [ ] **Step 6: Run the lane and the cone acceptance case**

Run: `.\build-rel\tests\Release\geom_tests.exe --test-case="trimmed tessellation:*,nurbs cone boolean: the result is meshed and weighed"`
Expected: PASS. The cone case's watertight and `mass_properties` assertions may still fail until Task 5; in that case run only the tessellate part: record the remaining failing assertion in the ledger and continue (the cone mass assertion belongs to Task 5).

- [ ] **Step 7: Commit**

```bash
git add include/geom/brep/tessellate.hpp tests/unit/tessellate_trimmed_test.cpp
git commit -m "feat(brep): mesh non-rectilinear trimmed faces (M4d-6)"
```

---

### Task 5: `mass_properties` integrates the general trimmed triangulation

**Files:**
- Modify: `include/geom/brep/mass_properties.hpp` (`:472-520`)
- Test: `tests/unit/mass_properties_test.cpp`, `tests/unit/boolean_nurbs_cone_test.cpp`

**Interfaces:**
- Consumes: `triangulate_trimmed_domain`, `mass_integrate_trimmed_parametric<Surface>(const Surface&, const std::vector<Point2d>&, const std::vector<std::array<std::uint32_t,3>>&, bool reversed, const Vec3d& reference, double step, MassIntegrals&) -> Result<void>`.
- Produces: `mass_add_trimmed_face` stops refusing non-rectilinear rings; rectilinear rings keep snapping/simplification and the existing quadrature.

- [ ] **Step 1: Write the failing test**

In `tests/unit/mass_properties_test.cpp`, add a case using the cone-lane body (the file has no teardrop fixture; use the existing windowed-cylinder helper if it is curved, otherwise add the case next to the cone acceptance test instead and keep this file's case for the rectilinear regression):

```cpp
TEST_CASE("mass properties: a curved trimmed face integrates its volume") {
  const Result<Brep> body = trimmed_curved_body_fixture();  // the file's existing curved trimmed fixture
  REQUIRE(body.has_value());
  const Result<MassProperties> mass = mass_properties(body.value(), MassPropertiesOptions{});
  REQUIRE(mass.has_value());
  const Result<double> reference = detail::curved_solid_volume(
      body.value(), body.value().solid_ids().front(), 1e-6);
  REQUIRE(reference.has_value());
  CHECK(std::fabs(mass.value().volume - reference.value()) <= 1e-7 * std::fabs(reference.value()));
}
```

Use the file's real fixture name (from the existing "trimmed curved face with a rectilinear hole" / windowed-cylinder cases); do not invent a new fixture in this file. The authoritative RED for the curved path is the cone case's `mass_properties` assertion in Task 1.

- [ ] **Step 2: Run to verify the current refusal**

Run: `.\build-rel\tests\Release\geom_tests.exe --test-case="mass properties: a curved trimmed face*"`
Expected: FAIL with `mass_properties: trimmed curved face boundary is not rectilinear` (or, if the fixture is rectilinear, with the reference comparison; record which).

- [ ] **Step 3: Replace the per-ring refusal**

In `mass_add_trimmed_face` (`:472`), replace the `simplified` loop body:

```cpp
  for (const TrimmedBoundary& boundary : boundaries.value()) {
    TrimmedBoundary domain = boundary;
    if (tessellate_ring_rectilinear(domain.points)) {
      mass_snap_rectilinear_ring(domain.points, options.curved_sampling_deflection);
      if (tessellate_ring_rectilinear(domain.points)) {
        domain.points = mass_simplify_rectilinear_ring(domain.points);
        domain.arcs.assign(domain.points.size(), std::nullopt);
      }
    }
    simplified.push_back(std::move(domain));
  }
```

This keeps the rectilinear shortcut (snap, simplify, clear arcs) and passes curved rings through untouched, arcs included. `triangulate_trimmed_domain` then returns the generic triangulation and `mass_integrate_trimmed_parametric` integrates it; the quadrature step and its floor are unchanged.

- [ ] **Step 4: Run the mass lane and the cone acceptance case**

Run: `.\build-rel\tests\Release\geom_tests.exe --test-case="mass properties:*,nurbs cone boolean:*"`
Expected: PASS, including the cone case's `mass_properties` volume within 1e-7 of `detail::curved_solid_volume` for both bodies, and all 21 existing mass cases unchanged.

- [ ] **Step 5: Commit**

```bash
git add include/geom/brep/mass_properties.hpp tests/unit/mass_properties_test.cpp
git commit -m "feat(brep): weigh trimmed curved faces through the general kernel (M4d-6)"
```

---

### Task 6: Gate — tolerance sweep, determinism, docs, full suite

**Files:**
- Modify: `docs/adr/0048-nurbs-section-boundaries.md` (one paragraph)
- Modify: `docs/superpowers/specs/2026-12-06-m4d6-trimmed-mesher-design.md` (mark the "left to the builder" decisions that landed)
- Modify: `docs/benchmarks/m4d5-nurbs-booleans.md` (new `## M4d-6: trimmed curved-face mesher (2026-12-06)` section)
- Modify: `.superpowers/sdd/m4d6-trimmed-mesher/progress.md` (ledger)
- Test: `tests/unit/tessellate_trimmed_test.cpp`, `tests/unit/boolean_nurbs_cone_test.cpp`

**Interfaces:**
- Consumes: everything above; `detail::curved_solid_volume(const Brep&, SolidId, double)`.
- Produces: the milestone evidence.

- [ ] **Step 1: Extend the cone acceptance case with the full sweep and determinism**

In the Task 1 TEST_CASE, add after the mass check:

```cpp
    const Result<TriMesh> once = tessellate(solid, TessellationOptions{.deflection = 2e-4});
    const Result<TriMesh> twice = tessellate(solid, TessellationOptions{.deflection = 2e-4});
    REQUIRE(once.has_value());
    REQUIRE(twice.has_value());
    CHECK(once.value().triangles == twice.value().triangles);
    CHECK(once.value().positions.size() == twice.value().positions.size());
```

and assert the 1e-4 boolean refusal is unchanged (it is a different failure, a non-manifold trace, not a mesh problem):

```cpp
  {
    const Result<Brep> narrow = boolean(prism.value(), cone.value(), SolidBooleanOp::difference, 1e-4);
    REQUIRE(!narrow.has_value());
    CHECK(narrow.error().message == "boolean_solid_curved: result touches itself along an edge");
  }
```

- [ ] **Step 2: Run the acceptance lane**

Run: `.\build-rel\tests\Release\geom_tests.exe --test-case="nurbs cone boolean:*"`
Expected: PASS (7 cases), watertight at 1e-3/2e-4/1e-4, mass within 1e-7 of the reference for both bodies, deterministic, and the 1e-4 boolean refusal intact.

- [ ] **Step 3: Time the probe fixture**

Run the Task 1 case with `Measure-Command` around geom_tests and record in the ledger: total and per-body tessellation time at 1e-3. Expected under the spec's 2 s per body budget; if not, record the numbers and the fallback path taken (monotone vs ear) before deciding whether the flip pass or the sweep needs work.

- [ ] **Step 4: Run the full Release suite**

Run: `cd D:\ai_geometry\build-rel; cmake --build . --target geom_tests --config Release` then `.\build-rel\tests\Release\geom_tests.exe`
Expected: 1334 cases (1330 + 4 new), 0 failures. Record the exact counts in the ledger.

- [ ] **Step 5: Docs**

- ADR 0048: one paragraph under the existing mesher/consumer discussion stating that trimmed curved faces from this milestone are meshed by monotone decomposition and weighed by parametric quadrature, and that the earlier `Errc::unsupported` refusal is gone.
- Design doc: turn "left to the builder" items into recorded decisions (no Steiner points; sweep axis chosen as the larger extent; the ear fallback exists only as a safety net and was not taken by the probe fixture — measure and state).
- Benchmark doc: `## M4d-6: trimmed curved-face mesher (2026-12-06)` with the sweep table (deflection → mesh time, triangle count, watertight, mass vs reference) before/after.

- [ ] **Step 6: Commit the gate**

```bash
git add docs tests .superpowers
git commit -m "docs(brep): record the trimmed curved-face mesher (M4d-6)"
```

(If `.superpowers` is gitignored, omit it from `git add` and only write the ledger.)

- [ ] **Step 7: Write the completion lines and start the review**

Record `Task N: complete (commits base..head, tests: cmd -> last line)` for Tasks 1-6 in `.superpowers/sdd/m4d6-trimmed-mesher/progress.md`, then produce the final review package over `65ef6aa..HEAD` (or the M4d-6 base commit) with the executing-plans `review-package` script, and hand it to the fresh reviewer.

## Status as delivered (2026-12-06)

- **Task 1 (RED)** - delivered, commit `1a0959a`. The cone acceptance case
  (`nurbs cone boolean: the result is meshed and weighed`) and the pinch domain
  case failed for the expected reasons before the implementation.
- **Task 2 (pinch normalisation)** - delivered, commit `76a7f47`. A ring that
  touches itself at one vertex is split into simple pieces that share the
  contact coordinates; a hole touching the outer ring is refused with
  `trimmed domain: hole touches the outer ring`.
- **Task 3 (quality kernel)** - delivered, commit `55a927d`.
  `include/geom/brep/trimmed_monotone.hpp` triangulates a single-ring domain by
  convex decomposition through visible diagonals plus constrained Lawson flips;
  a polygon with holes falls back to the existing ear clipper. Deviation from
  the plan's "y-monotone sweep" is recorded in the ledger with its reason (a
  status structure cannot stay ordered across bridged duplicate vertices, and a
  full sweep needs interior Steiner points that the triangle-index contract
  forbids).
- **Task 4 (mesh non-rectilinear faces)** - **stopped, not delivered.** The
  rectilinear gate was rewritten as planned and the refinement queue became a
  sag-priority queue, but the holed wall face's initial triangulation is one fan
  from a hole-bridge corner, and sag refinement cannot converge on it: three
  strategies were measured (LIFO queue, priority queue, per-triangle centroid
  insertion) and each exhausted its budget, the last one even at a 1,000,000
  split budget. A bridged multi-ring decomposition was also implemented and
  blocked on the same overlap. The actual fix is a triangulation with short
  initial chords (structured/clipped grid or constrained-Delaunay refinement);
  it is a milestone of its own and is not in M4d-6.
- **Task 5 (mass gate)** - **partially delivered.** `mass_add_trimmed_face` no
  longer refuses a curved ring; a simple ring is integrated as sampled, so the
  prism, the cone and the union weigh correctly
  (`12.698388503495968 / 0.82100287935623406 / 12.764081183345823`). The
  difference and intersection bodies still fail on one `Cone3` face because its
  trim ring overlaps itself along a tangency: the ring is not a simple polygon,
  so no triangulation of it exists. Evidence and decision: ADR-0049 and the
  M4d-7 spec (`2026-12-06-m4d7-non-simple-trim-rings-design.md`).
- **Task 6 (gate)** - the full Release suite is green on the delivered tree
  (1337 cases | 1337 passed | 0 failed, 688,215 assertions, 1,649 s; cone lane
  7 cases | 7 passed, 253 assertions), and the ledger carries the completion
  lines. The Task 1 acceptance case was rewritten in Task 6 into
  `nurbs cone boolean: the mesh and the weight are still deferred`: it pins the
  two refusals (`tessellate: trimmed curved face boundary is not rectilinear`
  or its hole variant, and `mass_properties: trimmed curved face boundary is not
  rectilinear`) so the suite is green and the gap is explicit; it flips to
  `REQUIRE(mesh)` / `REQUIRE(mass)` when M4d-7 lands. The acceptance identities
  of Task 5 are **not** met and the milestone closes as partially delivered with
  a handoff for M4d-7.