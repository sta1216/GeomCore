# M4d-2 Faceted Sweep and Loft Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use subagent-driven-development (recommended) or executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add `sweep_profile` (a polygon swept along an arbitrary NURBS path) and `loft_between` (two parallel polygon sections), both returning closed, planar-faced B-reps the kernel can already validate, boolean, measure and tessellate.

**Architecture:** Both operators reduce to the same primitive: a sequence of `SectionFrame`s, each carrying a plane through the profile. A shared builder maps the profile's rings into every section, emits two triangles per band and one polygon-with-holes cap at each end, and records each lateral triangle with an owner band. Before assembly, a shared certificate rejects folded triangles (normal vs the transported outward direction) and non-adjacent triangle pairs that intersect. The faces then go through the M4d-1 `assemble_solid` path, so every solid shares the existing validation and volume code.

**Tech Stack:** C++20 header-only, MSVC 19.44 / GCC 15 / Clang 21, doctest, CMake, the existing `geom::v1` kernel (`NurbsCurve`, `Plane3`, `Polygon2d`, `triangulate_polygon2`, `assemble_solid`).

**Spec:** `docs/superpowers/specs/2026-11-29-m4d2-faceted-sweep-loft-design.md`

## Global Constraints

- Header-only under `include/geom/brep/`; no new dependency; C++20.
- Every face handed to `assemble_solid` is planar; lateral faces are always two triangles per band per ring edge, never quads.
- Caps keep polygon-with-holes rings (no triangulation hint is passed to the assembler in M4d-2).
- `facet_tolerance` (chord height) and `tolerance` (assembly) are separate arguments; the facet count depends only on `facet_tolerance`.
- Determinism: identical inputs produce identical vertex/edge/face counts, volumes and bounds in Debug and Release.
- Every rejection returns a stable `Errc` plus the exact message from the spec's error table, and leaves all inputs untouched.
- Warnings are errors (`GEOM_WERROR=ON`): `-Wconversion -Wshadow -Wpedantic` on GCC/Clang, `/W4 /permissive-` on MSVC.
- New test files must be registered in `tests/CMakeLists.txt` (explicit source list, no globbing).
- One task = one commit; the commit subject uses the `feat(brep):` / `test(brep):` / `docs(brep):` prefix.
- Never claim a full Debug suite pass; the gate is the full Release suite, recorded verbatim.
- Shell is PowerShell (`pwsh`), not bash.

## Review Focus

- **A cusp that lands exactly on a station.** A path whose derivative is zero at a sampled station must return `sweep_profile: path tangent is degenerate` (or resolve by denser stations), never assemble a pinched pipe. Pinned in Task 1 (`sweep stations reject a zero tangent at a station`) and Task 4 (`sweep_profile` with a cusp inside an interval).
- **A path whose endpoints coincide within `tolerance`.** A closed loop must be rejected with the endpoint message, not silently welded into a self-touching solid. Pinned in Task 1 (`sweep stations reject endpoints closer than the tolerance`).
- **Collinear profile vertices on a straight path.** Adjacent bands are then exactly coplanar; the pair test must accept `coplanar` rather than reject a legitimate pipe. Pinned in Task 4 (`sweep_profile accepts exactly coplanar bands`).
- **A `facet_tolerance` tight enough to exceed the station cap.** Must return the `unsupported` station-cap message, not allocate unbounded stations. Pinned in Task 1 (`sweep stations reject a path that needs more stations than the cap`).
- **Non-finite inputs.** A NaN profile coordinate or a NaN path control point must return `non_finite`/`degenerate` before any geometry is built. Pinned in Task 2 (`sweep_profile rejects non-finite profile coordinates`).

---

## File Structure

- `include/geom/brep/detail/sweep_path.hpp` — station selection (adaptive bisection with chord-height, turn and tangent rules) and double-reflection frame propagation. Owns path validation.
- `include/geom/brep/detail/faceted_mesh.hpp` — `SectionFrame` consumers: face emission (caps, bands) plus the per-triangle owner bookkeeping used by the certificate.
- `include/geom/brep/detail/faceted_certificate.hpp` — fold test and non-adjacent pair test over the emitted triangles.
- `include/geom/brep/sweep.hpp` — public `sweep_profile` (argument validation, profile certificate, mesh, certificate, assembly).
- `include/geom/brep/loft.hpp` — public `loft_between` (same skeleton with parallel sections).
- `tests/unit/sweep_path_test.cpp`, `tests/unit/faceted_mesh_test.cpp`, `tests/unit/sweep_test.cpp`, `tests/unit/loft_test.cpp` — one per unit above.
- `bench/bench_m4d2.cpp` — Release benchmark for a 1024-gon pipe over a spline path.
- `docs/adr/0046-faceted-sweep-loft.md`, `docs/benchmarks/m4d2-sweep-loft.md`, architecture §8.7/§16.4, `CMakeLists.txt`, `.github/workflows/ci.yml`.

---

### Task 1: Path stations and rotation-minimizing frames

**Files:**
- Create: `include/geom/brep/detail/sweep_path.hpp`
- Test: `tests/unit/sweep_path_test.cpp`
- Modify: `tests/CMakeLists.txt` (add `unit/sweep_path_test.cpp`)

**Interfaces:**
- Consumes: `NurbsCurve::is_valid()`, `domain()`, `eval(double)`, `derivative(double)` (`include/geom/curves/nurbs_curve.hpp:76-128`); `plane_frame_basis` from `include/geom/brep/plane_frame.hpp`.
- Produces:
```cpp
namespace geom::v1::detail {

inline constexpr double kMaxStationTurn = 0.78539816339744831;  // 45 degrees
inline constexpr int kMaxStationDepth = 24;
inline constexpr std::size_t kMaxSweepStations = 65537u;

struct SectionFrame {
  Point3d origin;
  Vec3d u;
  Vec3d v;
  Vec3d normal;  // unit tangent at the station
};

inline Result<std::vector<double>> sweep_stations(const NurbsCurve& path,
                                                 double facet_tolerance,
                                                 double tolerance) noexcept;

inline Result<std::vector<SectionFrame>> sweep_sections(const NurbsCurve& path,
                                                       double facet_tolerance,
                                                       double tolerance) noexcept;
}
```
  `sweep_sections` returns frames whose `normal` is `normalize(path.derivative(u_i))` and whose `(u, v)` are transported from station 0 by double reflection (no per-station re-derivation from a fixed axis). Station 0's frame comes from `plane_frame_basis(t_0, u0, v0)` (`include/geom/brep/plane_frame.hpp:46`, two out-parameters) with `origin = path.eval(domain.first)`.

- [ ] **Step 1: Write the failing tests** in `tests/unit/sweep_path_test.cpp` (doctest, `using namespace geom;` then `using namespace geom::v1;`), registering the file in `tests/CMakeLists.txt` first:

```cpp
TEST_CASE("sweep stations refine a curved path by chord height") {
  // Quarter circle of radius 5 in the XY plane, degree 2, weights {1, 1/sqrt(2), 1}.
  const NurbsCurve path(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                        {{5.0, 0.0, 0.0}, {5.0, 5.0, 0.0}, {0.0, 5.0, 0.0}},
                        {1.0, std::sqrt(0.5), 1.0});
  const Result<std::vector<double>> coarse = detail::sweep_stations(path, 0.5, 1e-9);
  const Result<std::vector<double>> fine = detail::sweep_stations(path, 0.01, 1e-9);
  REQUIRE(coarse);
  REQUIRE(fine);
  REQUIRE(fine.value().size() > coarse.value().size());
  // Every station is inside the domain and strictly increasing.
  for (std::size_t i = 1; i < fine.value().size(); ++i)
    CHECK(fine.value()[i] > fine.value()[i - 1]);
}

TEST_CASE("sweep stations keep a straight path at two stations") {
  const NurbsCurve line(1, {0.0, 0.0, 1.0, 1.0},
                        {{0.0, 0.0, 0.0}, {3.0, 0.0, 0.0}}, {1.0, 1.0});
  const Result<std::vector<double>> stations = detail::sweep_stations(line, 1e-3, 1e-9);
  REQUIRE(stations);
  CHECK(stations.value().size() == 2u);
}

TEST_CASE("sweep stations reject endpoints closer than the tolerance") {
  // Closed loop: start and end coincide.
  const NurbsCurve loop(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                        {{5.0, 0.0, 0.0}, {0.0, 5.0, 0.0}, {5.0, 0.0, 0.0}},
                        {1.0, std::sqrt(0.5), 1.0});
  const Result<std::vector<double>> stations = detail::sweep_stations(loop, 1e-2, 1e-3);
  REQUIRE_FALSE(stations);
  CHECK(stations.error().code == Errc::degenerate);
  CHECK(stations.error().message ==
        "sweep_profile: path endpoints must be farther apart than the tolerance");
}

TEST_CASE("sweep stations reject a zero tangent at a station") {
  // Degree-2 curve whose first control point coincides with the second: the
  // derivative at the start parameter is zero.
  const NurbsCurve cusp(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                        {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}},
                        {1.0, 1.0, 1.0});
  const Result<std::vector<double>> stations = detail::sweep_stations(cusp, 1e-2, 1e-9);
  REQUIRE_FALSE(stations);
  CHECK(stations.error().code == Errc::degenerate);
  CHECK(stations.error().message == "sweep_profile: path tangent is degenerate");
}

TEST_CASE("sweep stations reject a path that needs more stations than the cap") {
  const NurbsCurve path(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                        {{5.0, 0.0, 0.0}, {5.0, 5.0, 0.0}, {0.0, 5.0, 0.0}},
                        {1.0, std::sqrt(0.5), 1.0});
  const Result<std::vector<double>> stations = detail::sweep_stations(path, 1e-30, 1e-9);
  REQUIRE_FALSE(stations);
  CHECK(stations.error().code == Errc::unsupported);
  CHECK(stations.error().message ==
        "sweep_profile: path needs more stations than the cap allows");
}

TEST_CASE("sweep frames stay rotation-minimizing on a planar path") {
  const NurbsCurve path(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                        {{5.0, 0.0, 0.0}, {5.0, 5.0, 0.0}, {0.0, 5.0, 0.0}},
                        {1.0, std::sqrt(0.5), 1.0});
  const Result<std::vector<detail::SectionFrame>> sections =
      detail::sweep_sections(path, 0.05, 1e-9);
  REQUIRE(sections);
  for (const detail::SectionFrame& frame : sections.value()) {
    // The path lies in the XY plane, so the binormal stays +Z and u stays orthogonal.
    CHECK(frame.v[2] == doctest::Approx(1.0).epsilon(1e-9));
    CHECK(dot(frame.u, frame.normal) == doctest::Approx(0.0).epsilon(1e-12));
  }
}
```

- [ ] **Step 2: Run to verify it fails**

Run: `cmake --build build --config Debug --target geom_tests` → FAIL with `sweep_path.hpp: No such file` / `'sweep_stations': is not a member of 'geom::v1::detail'`.

- [ ] **Step 3: Implement `sweep_path.hpp`**

- Validate in this order: `path.is_valid()` and a finite, non-empty domain (else `degenerate "sweep_profile: path is degenerate"`); `eval(domain.first)`/`eval(domain.last)` distance > `tolerance` (else the endpoint message); midpoint chord deviation ≤ `facet_tolerance` and station turn ≤ `kMaxStationTurn` and |tangent| > 0 at both ends and the midpoint (else `degenerate "sweep_profile: path tangent is degenerate"`).
- Bisection: start from `{domain.first, domain.last}`; for each interval compute `m = (a+b)/2`, `deviation = distance(eval(m), midpoint(eval(a), eval(b)))`; split while `deviation > facet_tolerance` or the midpoint's turn or tangent fails, recording depth; exceeding `kMaxStationDepth` or `kMaxSweepStations` stations → `unsupported "sweep_profile: path needs more stations than the cap allows"`; adjacent stations closer than `tolerance` → `degenerate "sweep_profile: facet tolerance is too small for the model tolerance"`.
- Frames: `t_i = normalize(derivative(u_i))`; station 0 via `plane_frame_basis(t_0)`; transport with double reflection:
  `Vec3d v1 = p1 - p0; double c1 = dot(v1, v1); Vec3d rL = u - (2.0 / c1) * dot(v1, u) * v1; Vec3d tL = t0 - (2.0 / c1) * dot(v1, t0) * v1; Vec3d v2 = t1 - tL; double c2 = dot(v2, v2); Vec3d u_next = rL - (2.0 / c2) * dot(v2, rL) * v2;` then orthonormalize `u_next` against `t_1` and set `v = cross(t_1, u_next)`.
- Keep `p0 = eval(u_i)`, `t0 = t_i`, `p1 = eval(u_{i+1})`, `t1 = t_{i+1}`; both stations' points and tangents come from the same sampling so the reflection is exact.

- [ ] **Step 4: Run to verify it passes**

Run: `cmake --build build --config Debug --target geom_tests` then `.\build\tests\Debug\geom_tests.exe --test-case="*sweep stations*,*sweep frames*"`
Expected: 6 cases, 0 failed.

- [ ] **Step 5: Commit**

```powershell
git add include/geom/brep/detail/sweep_path.hpp tests/unit/sweep_path_test.cpp tests/CMakeLists.txt `
        docs/superpowers/specs/2026-11-29-m4d2-faceted-sweep-loft-design.md `
        docs/superpowers/plans/2026-11-29-m4d2-faceted-sweep-loft.md
git commit -m "feat(brep): sample NURBS paths into rotation-minimizing sweep frames"
```

---

### Task 2: Faceted mesh builder and `sweep_profile`

**Files:**
- Create: `include/geom/brep/detail/faceted_mesh.hpp`, `include/geom/brep/sweep.hpp`
- Test: `tests/unit/faceted_mesh_test.cpp`, `tests/unit/sweep_test.cpp`
- Modify: `tests/CMakeLists.txt`

**Interfaces:**
- Consumes: `detail::sweep_sections` (Task 1); `assemble_solid(std::span<const AssembledFace>, double)`; `validate_polygon2`; `triangulate_polygon2`; `Polygon2d`; `AssembledFace`.
- Produces:
```cpp
namespace geom::v1::detail {

struct FacetTriangle {
  std::array<Point3d, 3> points;
  Vec3d expected;  // outward direction the triangle should face; zero for caps
  int owner;       // -1 start cap, 0..bands-1 band, bands end cap
};

struct FacetedMesh {
  std::vector<AssembledFace> faces;
  std::vector<FacetTriangle> facets;
};

inline FacetedMesh faceted_mesh(std::span<const SectionFrame> sections,
                                const Polygon2d& profile,
                                const Triangulation2& cap_triangulation,
                                std::span<const std::uint32_t> ring_sizes) noexcept;
}

namespace geom::v1 {
inline Result<Brep> sweep_profile(const NurbsCurve& path, const Polygon2d& profile,
                                  double facet_tolerance, double tolerance) noexcept;
}
```
- `faceted_mesh` assumes normalized rings (outer CCW, holes CW) and that the certificate triangulation indexes the concatenated rings in `ring_sizes` order. Band triangles on ring edge `(a, b)` and section pair `(s, s+1)` are `{A_a, A_b, B_b}` and `{A_a, B_b, B_a}` when that order faces `cross(A_b - A_a, t_s)`; otherwise swap the last two indices. The start cap uses rings reversed (outward `-normal`), the end cap uses rings as-is.

- [ ] **Step 1: Write the failing tests**

`tests/unit/faceted_mesh_test.cpp`: build two sections for a unit square profile (2 stations, frames built with `plane_frame_basis(normal, u, v)` at z = 0 and z = 3) and assert `faces.size() == 10u` (2 caps + 8 triangles), `facets.size() == 8u`, every band facet has `owner` in `[0, 8)`, cap owners are `-1` and `8`, and each lateral `AssembledFace::outer.size() == 3u`.

`tests/unit/sweep_test.cpp`:
```cpp
TEST_CASE("sweep_profile extrudes a straight path like a prism") {
  const NurbsCurve line(1, {0.0, 0.0, 1.0, 1.0},
                        {{0.0, 0.0, 0.0}, {0.0, 0.0, 3.0}}, {1.0, 1.0});
  const Polygon2d square = square_profile();  // 2x2 in the XY plane
  const Result<Brep> solid = sweep_profile(line, square, 1e-3, 1e-9);
  REQUIRE(solid);
  CHECK(solid.value().vertex_count() == 8u);
  CHECK(solid.value().edge_count() == 16u);
  CHECK(solid.value().face_count() == 10u);
  CHECK(mass_properties(solid.value()).volume == doctest::Approx(12.0).epsilon(1e-12));
  CHECK(validate_topology(solid.value()).ok());
}

TEST_CASE("sweep_profile follows a quarter circle") {
  // Annulus profile, outer radius 1.5, hole radius 0.5, quarter circle of radius 5.
  // Analytic volume: area * R * theta = pi * (1.5^2 - 0.5^2) * 5 * (pi / 2).
  const NurbsCurve path(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                        {{5.0, 0.0, 0.0}, {5.0, 5.0, 0.0}, {0.0, 5.0, 0.0}},
                        {1.0, std::sqrt(0.5), 1.0});
  const Polygon2d annulus = ring_with_hole(32, 1.5, 16, 0.5);
  const Result<Brep> solid = sweep_profile(path, annulus, 0.02, 1e-9);
  REQUIRE(solid);
  const double analytic = 3.14159265358979323846 * (2.25 - 0.25) * 5.0 * 1.57079632679489662;
  CHECK(mass_properties(solid.value()).volume ==
        doctest::Approx(analytic).epsilon(0.01));
  CHECK(validate_topology(solid.value()).ok());
}

TEST_CASE("sweep_profile is deterministic and leaves its inputs unchanged") {
  // Two calls on the same path/profile: identical counts, volume and untouched inputs.
}

TEST_CASE("sweep_profile rejects non-finite profile coordinates") {
  // profile with a NaN vertex -> Errc::non_finite,
  // "sweep_profile: profile coordinates are not finite"
}

TEST_CASE("sweep_profile rejects a profile feature smaller than the tolerance") {
  // 1e-3 square with tolerance 1e-2 -> Errc::degenerate,
  // "sweep_profile: profile feature is smaller than the tolerance"
}

TEST_CASE("sweep_profile rejects a non-simple profile") {
  // bowtie -> Errc::degenerate, "sweep_profile: profile is not a simple polygon with holes"
}

TEST_CASE("sweep_profile rejects an invalid facet tolerance") {
  // 0.0 and NaN -> Errc::tolerance_violation,
  // "sweep_profile: facet tolerance must be finite and positive"
}
```
Reuse the M4d-1 helper shapes from `tests/unit/extrude_test.cpp:28-40` by copying `square_profile()` into a small local helper in each new test file (tests do not share a header today).

- [ ] **Step 2: Run to verify it fails** — build error: `faceted_mesh.hpp` / `sweep_profile` missing.

- [ ] **Step 3: Implement `faceted_mesh.hpp` and `sweep.hpp`** — `sweep_profile`: validate `facet_tolerance` then `tolerance` (exact messages from the spec table), `sweep_sections(path, facet_tolerance, tolerance)`, `validate_polygon2(profile)` mapped to `degenerate "sweep_profile: profile is degenerate"`, non-finite coordinates → `non_finite`, min distance between distinct profile vertices ≤ `tolerance` → the profile-feature message, run the M4d-1 certificate on the normalized rings (`triangulate_polygon2`) with message `sweep_profile: profile is not a simple polygon with holes`, build the mesh, `assemble_solid(mesh.faces, tolerance)` mapped to `invalid_topology "sweep_profile: solid could not be assembled"`. Exactly one `Polygon2d certificate_profile` is built (as M4d-1 does) and reused for the caps' triangulation.

- [ ] **Step 4: Run to verify it passes**

Run: `.\build\tests\Debug\geom_tests.exe --test-case="*sweep*"` → all pass.

- [ ] **Step 5: Commit**

```powershell
git add include/geom/brep/detail/faceted_mesh.hpp include/geom/brep/sweep.hpp tests/unit/faceted_mesh_test.cpp tests/unit/sweep_test.cpp tests/CMakeLists.txt
git commit -m "feat(brep): sweep a profile along a NURBS path"
```

---

### Task 3: `loft_between`

**Files:**
- Create: `include/geom/brep/loft.hpp`
- Test: `tests/unit/loft_test.cpp`
- Modify: `tests/CMakeLists.txt`

**Interfaces:**
- Consumes: `detail::faceted_mesh` (Task 2), `make_plane_frame`, `plane_frame_basis`, `assemble_solid`.
- Produces:
```cpp
namespace geom::v1 {
inline Result<Brep> loft_between(const Plane3& start_plane, const Polygon2d& start_profile,
                                 const Plane3& end_plane, const Polygon2d& end_profile,
                                 double tolerance) noexcept;
}
```
- Section frames: origin = plane origin (projected onto the plane), `normal` = plane normal, `(u, v)` from `plane_frame_basis(normal, u, v)`; the end section must use the same `(u, v)` (not its own basis) so vertex `i` of ring `r` joins vertex `i`, which is what makes the correspondence rule true.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST_CASE("loft_between two parallel squares is a prism") {
  // 2x2 squares at z=0 and z=3 -> volume 12, V=8, E=16, F=10, valid topology.
}

TEST_CASE("loft_between a square and a quarter-size square") {
  // start 2x2, end 1x1 at z=2 -> frustum, volume = h/3*(A1+A2+sqrt(A1*A2)) = (2/3)*(4+1+2)=14/3
  // within 1e-9; validate_topology.
}

TEST_CASE("loft_between accepts a clockwise end profile") {
  // end profile reversed -> same solid, same volume as the CCW case (normalized).
}

TEST_CASE("loft_between rejects coincident planes") {
  // Errc::degenerate, "loft_between: section planes must be distinct"
}

TEST_CASE("loft_between rejects a flipped end plane") {
  // Errc::degenerate, "loft_between: section planes must be parallel and co-directed"
}

TEST_CASE("loft_between rejects a ring structure mismatch") {
  // 4-gon start, 5-gon end -> Errc::degenerate,
  // "loft_between: section ring structures must match"
}
```

- [ ] **Step 2: Run to verify it fails.**

- [ ] **Step 3: Implement `loft.hpp`** — validate `tolerance`, both planes via `make_plane_frame` (map failures unchanged), parallel + co-directed (`|dot(n0, n1) - 1| <= 1e-12`), distinct (`|dot(end_origin - start_origin, n)| > tolerance`), ring counts and per-ring vertex counts equal, both profiles normalized and certified, then `faceted_mesh` over the two sections and `assemble_solid` mapped to `invalid_topology "loft_between: solid could not be assembled"`.

- [ ] **Step 4: Run to verify it passes:** `--test-case="*loft*"`.

- [ ] **Step 5: Commit**

```powershell
git add include/geom/brep/loft.hpp tests/unit/loft_test.cpp tests/CMakeLists.txt
git commit -m "feat(brep): loft between two parallel profile sections"
```

---

### Task 4: Fold and self-intersection certificate

**Files:**
- Create: `include/geom/brep/detail/faceted_certificate.hpp`
- Test: `tests/unit/faceted_certificate_test.cpp`
- Modify: `include/geom/brep/sweep.hpp`, `include/geom/brep/loft.hpp`, `tests/CMakeLists.txt`

**Interfaces:**
- Consumes: `detail::FacetTriangle`, `detail::tri_tri_intersect` (`include/geom/brep/detail/ssi_tri_tri.hpp:224`).
- Produces:
```cpp
namespace geom::v1::detail {
inline bool faceted_self_intersects(std::span<const FacetTriangle> facets) noexcept;
}
```
- Rules: a facet is folded when its area is zero or `dot(normal, expected) <= 0` (caps have `expected` zero and are exempt from the fold test). Two facets are compared only when `|owner_a - owner_b| > 1`; a `segment` result from `tri_tri_intersect` means intersection; `coplanar` and `touching` are ignored. Bounding-box prefilter before the classifier.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST_CASE("faceted certificate accepts a regular tube") { /* unit-testate: two bands, no
   intersections, owners differ by 2 -> false */ }

TEST_CASE("faceted certificate rejects a folded band") {
  // triangle whose geometric normal is opposite its `expected` -> true
}

TEST_CASE("faceted certificate rejects crossing non-adjacent bands") {
  // two triangles with owners 0 and 2 that share a segment -> true
}

TEST_CASE("faceted certificate ignores adjacent owners") {
  // same two triangles with owners 0 and 1 -> false
}

TEST_CASE("faceted certificate ignores coplanar and touching pairs") {
  // owners 0 and 2, exactly coplanar triangles -> false
}

TEST_CASE("sweep_profile rejects a folded path") {
  // quarter circle R=1, square profile spanning x in [-2, 2] -> Errc::degenerate,
  // "sweep_profile: the sweep self-intersects"
}

TEST_CASE("sweep_profile rejects a cap that crosses a band") { /* U-shaped path; assert the
   same message; verify the fixture really crosses by temporarily feeding caps only */ }

TEST_CASE("sweep_profile accepts exactly coplanar bands") {
  // straight path, square profile with an extra collinear vertex -> success, volume 12
}

TEST_CASE("loft_between rejects crossing bands") { /* twisted correspondence fixture */ }
```

- [ ] **Step 2: Run to verify it fails** (each new rejection test must fail with `has_value()` / missing symbol, not a crash).

- [ ] **Step 3: Implement `faceted_certificate.hpp`** and call it from `sweep_profile` (after the mesh, before `assemble_solid`, message `sweep_profile: the sweep self-intersects`) and from `loft_between` (message `loft_between: the loft self-intersects`).

- [ ] **Step 4: Run to verify it passes** — `--test-case="*sweep*,*loft*,*faceted*"` and re-run the M4d-1 lanes `*extrude*,assemble:*,*triangulate2*` to prove nothing regressed.

- [ ] **Step 5: Commit**

```powershell
git add include/geom/brep/detail/faceted_certificate.hpp include/geom/brep/sweep.hpp include/geom/brep/loft.hpp tests/unit/faceted_certificate_test.cpp tests/CMakeLists.txt
git commit -m "feat(brep): certify faceted sweeps for folds and self-intersection"
```

---

### Task 5: Benchmark, ADR, docs and CI

**Files:**
- Create: `bench/bench_m4d2.cpp`, `docs/adr/0046-faceted-sweep-loft.md`, `docs/benchmarks/m4d2-sweep-loft.md`
- Modify: `CMakeLists.txt` (target `geom_bench_m4d2`), `.github/workflows/ci.yml`, `docs/architecture/geometry-library-architecture.md` (§8.7 and §16.4), `PROJECT_STATUS.md` (git-excluded), `.superpowers/sdd/m4d2-*/progress.md`.

**Interfaces:**
- Consumes: `sweep_profile`, `loft_between`, `mass_properties`, `validate_topology`, `tessellate`.

- [ ] **Step 1: Write `bench/bench_m4d2.cpp`** following `bench/bench_m4d1.cpp` (5 samples, `Stats`/`summarize`, `fprintf(stderr, ...)` + `return 2` on any mismatch, min/median/max lines). Workloads: (a) 1024-gon pipe over a degree-3 spline, `facet_tolerance` 1e-2 and 1e-3; (b) `loft_between` two 1024-gon sections; each checks volume against the analytic bound, `validate_topology`, and non-empty `tessellate`.
- [ ] **Step 2: Build and run it** in `build-bench` Release, record min/median/max and the certificate share (time `faceted_self_intersects` separately with a second loop, as M4d-1 timed the certificate).
- [ ] **Step 3: Write ADR-0046** with the section order of `docs/adr/0045-profile-extrusion.md`: Context, Decision (frames, stations, bands, caps, certificate, correspondence), Rejection contract (the exact table from the spec), Alternatives rejected, Known limits (chording, coarse certificate, O(n²) pair test, no twist control), Consequences (numbers).
- [ ] **Step 4: Write `docs/benchmarks/m4d2-sweep-loft.md`** in the `docs/benchmarks/m4d1-extrusion.md` format (header bullets, Workload, Results, Test evidence, Scope, Reproduce).
- [ ] **Step 5: Update architecture §8.7/§16.4** with one dense Chinese paragraph each, in the existing milestone style, citing commit ranges and test counts.
- [ ] **Step 6: Wire CI** — add `geom_bench_m4d2` to the bench target list and a run step `set -o pipefail; ./build-bench/geom_bench_m4d2 | tee bench-m4d2.txt`, upload `bench-m4d2.txt`.
- [ ] **Step 7: Verify the gate** — `cmake --build build --config Release --target geom_tests` EXIT=0, full Release suite recorded verbatim (cases/assertions/exit/duration), Debug `*sweep*,*loft*` green, full Debug not claimed.
- [ ] **Step 8: Commit**

```powershell
git add bench/bench_m4d2.cpp CMakeLists.txt .github/workflows/ci.yml docs/adr/0046-faceted-sweep-loft.md docs/benchmarks/m4d2-sweep-loft.md docs/architecture/geometry-library-architecture.md
git commit -m "docs(brep): record the faceted sweep and loft contract and benchmark"
```

---

## Self-Review

- **Spec coverage:** stations/RMF (Task 1), sweep (Task 2), loft (Task 3), certificate (Task 4), benchmark/ADR/docs/CI (Task 5) — every spec section has an owning task; the spec's "left to the builder" list is distributed across Tasks 1, 2 and 4.
- **Step scan:** every step names a file, a signature, a test name with its assertion, or a command with expected output. No step says "add appropriate validation".
- **Type consistency:** `SectionFrame`, `FacetTriangle`, `FacetedMesh`, `faceted_mesh`, `faceted_self_intersects`, `sweep_stations`, `sweep_sections`, `sweep_profile`, `loft_between` are defined once (Task 1/2/4) and used with the same names and parameter lists afterwards.
- **Review Focus:** the five risk inputs each have a named test in the task that owns the code (Tasks 1, 2, 4).
- **Proportion:** 466 lines against a 276-line spec (1.7x, mostly test code that pins the assertions); the only implementation formulas included are the RMF reflection, which the tests cannot determine.

## Results

| Task | Commit | What landed |
|---|---|---|
| 1 | `9ae7a34` | `detail/sweep_path.hpp` (adaptive stations + double-reflection RMF), `sweep_path_test.cpp` (7 cases) |
| 2 | `b1d57dd` | `detail/faceted_mesh.hpp`, `sweep.hpp` with `sweep_profile`, `faceted_mesh_test.cpp` (3), `sweep_test.cpp` (7) |
| 3 | `56b7944` | `loft.hpp` with `loft_between`, `loft_test.cpp` (7) |
| 4 | `eb1d2a8` | `detail/faceted_certificate.hpp` wired into both operators, `faceted_certificate_test.cpp` (10) |
| 5 | `docs(brep): record the faceted sweep and loft contract and benchmark` | `bench/bench_m4d2.cpp`, ADR-0046, `docs/benchmarks/m4d2-sweep-loft.md`, CI wiring, architecture §8.7/§16.4 |

Deviations from the steps above, all recorded in the spec's "Deviations recorded
during implementation": cap facets are built only for hole-free caps;
`cap_hint_matches` gates the assembler hint; loft facets use per-edge owners; the
loft rejects a reversing ring edge by direction; the sweep feature check moved
after the simplicity certificate. The certificate test file ended up with 10
cases rather than the 9 listed in Task 4, because the debugging above added pins
for the cap mapping and for the collinear-vertex hint mismatch.
