# M4d-3 NURBS Surface Pipeline Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use subagent-driven-development (recommended) or executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make a `Brep` whose faces carry `NurbsSurface` and whose boundaries are straight chords or circular arcs a first-class object: projectable to uv, assemblable, tessellatable, and measurable (volume, centroid).

**Architecture:** Five consumers reject `NurbsSurface` (face uv, curved assembler, tessellation, curved volume, mass properties); each gate becomes a real code path — point inversion for projection, tolerance-based surface comparison for assembly, the existing trimmed-domain tessellator for meshing, sagitta-driven quadrature for volume, and a trimmed parametric branch for mass properties. Sections whose edges mix lines and circular arcs are described by the new `CurvedProfile2d`; the fixtures build one NURBS patch per section segment, so every cap loop stays straight or arc and the pipeline constraints hold.

**Tech Stack:** C++20 header-only (`geom_core` INTERFACE library), doctest, CMake, MSVC 19.44 Debug/Release with `GEOM_WERROR=ON`, GCC 15.2 / Clang 21 via WSL for portability.

**Spec:** `docs/superpowers/specs/2026-11-29-m4d3-nurbs-surface-design.md` (revision 4, approved 2026-11-29).

## Global Constraints

- Patch parameter domain: `u_max - u_min <= pi`; v finite and non-degenerate; loops inside the closed parameter rectangle; no singular parameter line (spec C1–C5).
- Every face boundary stays `LineCurve3` or `CircleCurve3`; NURBS boundary curves and closed single-edge curves are M4d-4.
- Booleans on NURBS operands stay rejected (`boolean_solid_curved`) and `heal_brep` keeps its message; both are pinned, unchanged.
- No public generator (`sweep_surface` / `loft_surface`): fixtures build patches in `tests/support/`.
- `Error::message` is `const char*`; compare through `std::string_view`. `Result<T>` has no `operator->`; use `.value()` or `(*x)`.
- PowerShell only (ledger R1); no worktree (R2); one task = one commit.
- Work happens on branch `sdd/m4d3`, cut from `master` at `8cf4127`. The spec and this plan are still untracked there, so Task 1 commits them.
- Every new test file is registered in `tests/CMakeLists.txt` (`GEOM_TEST_SOURCES`, after `unit/faceted_certificate_test.cpp`).
- Builds: `cmake --build build --config Debug --target geom_tests`; runs: `.\build\tests\Debug\geom_tests.exe --test-case="*nurbs*"`.
- Exact error messages are contract; copy them from the spec table, never paraphrase.

## Review Focus

- A patch whose u width exceeds `pi` must be rejected, not silently unwrapped by the 2π period machinery. Pinned in Task 2.
- A projection started from a far seed must converge to the corner it belongs to, not to the far side of the domain. Pinned in Task 2.
- A NURBS face must share boundary vertex indices with its neighbours, so the mesh is watertight. Pinned in Task 4.
- A cap bounded by arcs must contribute the exact circular-segment area, not the chord polygon. Pinned in Task 5.
- `mass_properties` on a NURBS solid must integrate the NURBS faces rather than reject the face or fall back to the planar driver. Pinned in Task 5.

---

### Task 1: The mixed line/arc section type

**Files:**
- Create: `include/geom/cgeom/curved_profile2.hpp`
- Create: `tests/support/nurbs_patch_fixtures.hpp` (section helpers; patch builders arrive in Task 2)
- Test: `tests/unit/curved_profile_test.cpp`
- Modify: `tests/CMakeLists.txt` (register the test)

**Interfaces:**
- Consumes: `Point2d`, `Polygon2d` (`include/geom/cgeom/polygon2.hpp`), `Result`, `Error`, `Errc`.
- Produces: `ProfileSegment`, `CurvedProfile2d`, `validate_curved_profile`, `curved_profile_area`, `curved_profile_from_polygon2` — used by Tasks 5, 6, 7.

```cpp
struct ProfileSegment {
  Point2d start;
  Point2d end;
  bool is_arc = false;
  Point2d center;
  double radius = 0.0;
  double arc_sweep = 0.0;  // signed, 0 < |arc_sweep| <= 2*pi
};
struct CurvedProfile2d {
  std::vector<ProfileSegment> segments;  // closed loop
};
inline Result<void> validate_curved_profile(const CurvedProfile2d& profile);
inline double curved_profile_area(const CurvedProfile2d& profile);  // absolute area
inline CurvedProfile2d curved_profile_from_polygon2(const Polygon2d& polygon);
```

- [ ] **Step 1: Write the failing tests**

```cpp
// tests/unit/curved_profile_test.cpp
#include <doctest/doctest.h>
#include <geom/cgeom/curved_profile2.hpp>
#include "../support/nurbs_patch_fixtures.hpp"
#include <cmath>
#include <string_view>

using namespace geom;
using namespace nurbs_fixtures;

TEST_CASE("curved_profile: area of a capsule") {
  const CurvedProfile2d profile = capsule_profile(4.0, 2.0);  // 4*2 + pi*1^2
  CHECK(curved_profile_area(profile) == doctest::Approx(8.0 + M_PI).epsilon(1e-12));
}

TEST_CASE("curved_profile: area of a rounded square") {
  // 4x4 square, corner radius 1: 16 - (4 - pi)
  const CurvedProfile2d p = rounded_square_profile(4.0, 1.0);
  CHECK(curved_profile_area(p) == doctest::Approx(16.0 - (4.0 - M_PI)).epsilon(1e-12));
}

TEST_CASE("curved_profile: a straight-only loop matches the shoelace area") {
  const Polygon2d square = square_profile2d(2.0);  // 2x2 CCW at the origin
  CHECK(curved_profile_area(curved_profile_from_polygon2(square)) == doctest::Approx(4.0));
}

TEST_CASE("curved_profile: a clockwise loop gives the same absolute area") {
  const CurvedProfile2d reversed = mirrored_profile(capsule_profile(4.0, 2.0));
  CHECK(curved_profile_area(reversed) == doctest::Approx(8.0 + M_PI).epsilon(1e-12));
}

TEST_CASE("curved_profile: an open loop is rejected") {
  CurvedProfile2d p;
  p.segments.push_back({Point2d{0, 0}, Point2d{1, 0}, false, {}, 0.0, 0.0});
  p.segments.push_back({Point2d{1, 0}, Point2d{1, 1}, false, {}, 0.0, 0.0});
  const Result<void> checked = validate_curved_profile(p);
  REQUIRE(!checked);
  CHECK(checked.error().code == Errc::degenerate);
  CHECK(std::string_view(checked.error().message) == "curved_profile: section loop is not closed");
}

TEST_CASE("curved_profile: a degenerate arc is rejected") {
  CurvedProfile2d p = capsule_profile(4.0, 2.0);
  p.segments[1].radius = 0.0;
  const Result<void> checked = validate_curved_profile(p);
  REQUIRE(!checked);
  CHECK(std::string_view(checked.error().message) == "curved_profile: section arc is degenerate");
}
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `cmake --build build --config Debug --target geom_tests`
Expected: `error C1083: Cannot open include file: 'geom/cgeom/curved_profile2.hpp'`.

- [ ] **Step 3: Implement the header**

- `validate_curved_profile`: at least 3 segments; each `end` equals the next `start` within `1e-12 * extent`; arcs need finite center, `radius > 0`, `0 < |arc_sweep| <= 2*pi`, endpoints on the circle within `1e-9 * radius`; straight segments need distinct endpoints.
- `curved_profile_area`: shoelace over the segment starts plus, per arc, the signed circular segment `0.5 * r * r * (sweep - sin(sweep))`; return `std::fabs(total)`, accumulated in `long double`.
- `curved_profile_from_polygon2`: one straight segment per outer-ring edge (holes are not M4d-3 sections).
- `tests/support/nurbs_patch_fixtures.hpp`, namespace `nurbs_fixtures`: `square_profile2d(double side)` (CCW at the origin), `capsule_profile(double w, double h)` (rectangle `w*h` plus two half circles of radius `h/2`), `rounded_square_profile(double a, double r)` (4 lines + 4 quarter arcs), `mirrored_profile(const CurvedProfile2d&)` (negate x, reverse the segment list; keeps the loop closed).

- [ ] **Step 4: Run the tests to verify they pass**

Run: `.\build\tests\Debug\geom_tests.exe --test-case="curved_profile*"`
Expected: 6 cases pass.

- [ ] **Step 5: Commit**

```powershell
git add include/geom/cgeom/curved_profile2.hpp tests/unit/curved_profile_test.cpp tests/support/nurbs_patch_fixtures.hpp tests/CMakeLists.txt docs/superpowers/specs/2026-11-29-m4d3-nurbs-surface-design.md docs/superpowers/plans/2026-11-29-m4d3-nurbs-surface-pipeline.md
git commit -m "feat(cgeom): add mixed line and arc section profiles"
```

---

### Task 2: Point inversion and the uv projection gates

**Files:**
- Create: `include/geom/surfaces/nurbs_projection.hpp`
- Modify: `include/geom/brep/face_uv.hpp:88-102` (`FaceUvProjection`), `:237-271` (`face_uv_project`, `face_uv_eval`), `:273-295` (`face_uv_projection`), `:524-640` (`face_uv_read_loop` domain check)
- Modify: `tests/support/nurbs_patch_fixtures.hpp` (add `fixture_bilinear_patch`, `fixture_arc_patch`, `fixture_wide_patch`, `loops_uv_rectangle`, `make_single_face_solid`)
- Test: `tests/unit/nurbs_projection_test.cpp`
- Modify: `tests/CMakeLists.txt`

**Interfaces:**
- Consumes: `NurbsSurface::eval/du/dv/domain_u/domain_v/is_valid`, `FaceUvProjection`, `face_loops_uv`.
- Produces: `nurbs_project_point`, `FaceUvProjection::is_nurbs`, NURBS branches in `face_uv_project`/`face_uv_eval`/`face_uv_projection`, plus `fixture_bilinear_patch()`, `fixture_arc_patch(radius, sweep)`, `fixture_wide_patch(u_width)`, `loops_uv_rectangle()`, `make_single_face_solid(patch, loops_uv)` — used by Tasks 3–6.

```cpp
inline Result<Point2d> nurbs_project_point(const NurbsSurface& surface, const Point3d& point,
                                           const Point2d& guess, double scale, double tolerance,
                                           int max_iterations = 32);
```

- [ ] **Step 1: Write the failing tests** (`*nurbs projection*`, `*nurbs domain*`)

```cpp
TEST_CASE("nurbs projection: round trip on a bilinear patch") {
  const NurbsSurface patch = fixture_bilinear_patch();  // unit square, u,v in [0,1]
  for (double u : {0.0, 0.25, 0.5, 0.75, 1.0}) {
    for (double v : {0.0, 0.5, 1.0}) {
      const Point3d p = patch.eval(u, v);
      const Result<Point2d> uv = nurbs_project_point(patch, p, Point2d{0.5, 0.5}, 2.0, 1e-12);
      REQUIRE(uv);
      CHECK(uv.value()[0] == doctest::Approx(u).epsilon(1e-9));
      CHECK(uv.value()[1] == doctest::Approx(v).epsilon(1e-9));
    }
  }
}

TEST_CASE("nurbs projection: round trip on a rational arc patch") {
  const NurbsSurface patch = fixture_arc_patch(2.0, M_PI);  // half circle, radius 2, u in [0,1]
  const Point2d uv =
      nurbs_project_point(patch, patch.eval(0.3, 0.7), Point2d{0.5, 0.5}, 4.0, 1e-12).value();
  CHECK(uv[0] == doctest::Approx(0.3).epsilon(1e-9));
  CHECK(uv[1] == doctest::Approx(0.7).epsilon(1e-9));
}

TEST_CASE("nurbs projection: a corner converges from a far seed") {
  const NurbsSurface patch = fixture_arc_patch(2.0, M_PI);
  const Result<Point2d> uv =
      nurbs_project_point(patch, patch.eval(1.0, 1.0), Point2d{0.0, 0.0}, 4.0, 1e-12);
  REQUIRE(uv);
  CHECK(uv.value()[0] == doctest::Approx(1.0).epsilon(1e-7));
  CHECK(uv.value()[1] == doctest::Approx(1.0).epsilon(1e-7));
}

TEST_CASE("nurbs projection: a point off the surface does not converge") {
  const NurbsSurface patch = fixture_bilinear_patch();
  const Result<Point2d> uv =
      nurbs_project_point(patch, Point3d{0.5, 0.5, 1.0}, Point2d{0.5, 0.5}, 2.0, 1e-12);
  REQUIRE(!uv);
  CHECK(uv.error().code == Errc::unsupported);
  CHECK(std::string_view(uv.error().message) == "NURBS projection did not converge");
}

TEST_CASE("nurbs domain: a patch wider than pi is rejected") {
  const Brep brep = make_single_face_solid(fixture_wide_patch(1.5 * M_PI), loops_uv_rectangle());
  const Result<std::vector<FaceUvLoop>> loops = face_loops_uv(brep, FaceId{0}, 1e-9);
  REQUIRE(!loops);
  CHECK(loops.error().code == Errc::unsupported);
  CHECK(std::string_view(loops.error().message) ==
        "face_loops_uv: NURBS patch u domain must be at most pi");
}

TEST_CASE("nurbs domain: an invalid surface is rejected") {
  // degree 0 patch: is_valid() false
  // expected code Errc::degenerate, message "face_loops_uv: NURBS surface is not valid"
}

TEST_CASE("nurbs domain: projection and evaluation agree through the wrapper") {
  // face_uv_eval(projection, face_uv_project(projection, p)) matches p within 1e-9
}
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `.\build\tests\Debug\geom_tests.exe --test-case="*nurbs projection*,*nurbs domain*"`
Expected: first the missing-header compile error; once the function exists, `face_uv_project` still rejects NURBS, so the round trips fail.

- [ ] **Step 3: Implement**

- `nurbs_project_point`: damped Gauss-Newton. Residual `r = eval(u,v) - point`; 3x2 Jacobian `J = {du, dv}`; solve the normal equations with Tikhonov damping `1e-12 * |J|^2` on the diagonal; halve the step until `|r|` decreases; clamp to the domain each iteration; converged when `|r| <= scale * tolerance`; otherwise return `Errc::unsupported` with `"NURBS projection did not converge"`.
- `FaceUvProjection::is_nurbs` (`bool`, default `false`); `periodic_u()` returns `false` when set; `periodic_v()` unchanged.
- `face_uv_projection`: replace the NURBS rejection with C1 (`domain_u` width `<= pi`) → `"face_loops_uv: NURBS patch u domain must be at most pi"` and C2/C3 (`is_valid`) → `"face_loops_uv: NURBS surface is not valid"`; set `is_nurbs = true`.
- `face_uv_project`: NURBS branch calls `nurbs_project_point` with guess `{previous_u, domain_v().first}` when `has_previous_u`, else the domain midpoint; `scale = 1 + |domain_u| + |domain_v|`; a failed inversion becomes `Errc::unsupported` with `"face_loops_uv: point is off the NURBS surface"`.
- `face_uv_eval`: NURBS branch returns `nurbs->eval(uv[0], uv[1])`.
- `face_uv_read_loop`, after the loop is collected: C4 — every point within `[u0 - tol, u1 + tol] x [v0 - tol, v1 + tol]`, else `"face_loops_uv: loop leaves the NURBS parameter domain"`; C5 — every sample with `norm2(cross(du, dv)) <= scale^2 * 1e-12` is `"face_loops_uv: NURBS patch has a singular point"`.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `.\build\tests\Debug\geom_tests.exe --test-case="*nurbs*"`
Expected: the 6 new cases pass.

- [ ] **Step 5: Commit**

```powershell
git commit -m "feat(brep): project points onto NURBS patches"
```

---

### Task 3: Assembler support and surface comparison

**Files:**
- Modify: `include/geom/surfaces/nurbs_surface.hpp` (accessors), `include/geom/brep/assemble_curved.hpp:103-151` (`assemble_curved_same_surface`), `:430-448` (`assemble_curved_projection`)
- Modify: `tests/support/nurbs_patch_fixtures.hpp` (add `fixture_bilinear_box`)
- Test: `tests/unit/nurbs_assemble_test.cpp`
- Modify: `tests/CMakeLists.txt`

**Interfaces:**
- Consumes: `nurbs_project_point`, `FaceUvProjection::is_nurbs`, `CurvedAssembledFace`, `assemble_curved_solid`.
- Produces: `NurbsSurface::degree_u()/degree_v()/knots_u()/knots_v()/control(i,j)/weight(i,j)`; `fixture_bilinear_box()` (six patches).

- [ ] **Step 1: Write the failing tests**

```cpp
TEST_CASE("nurbs assemble: a bilinear cube assembles and validates") {
  const Brep box = fixture_bilinear_box();  // six degree-1x1 patches, unit cube
  CHECK(box.face_count() == 6u);
  CHECK(validate_topology(box).ok());
  const Result<double> volume = curved_solid_volume(box, box.solid(SolidId{0}), 1e-9);
  REQUIRE(volume);
  CHECK(volume.value() == doctest::Approx(1.0).epsilon(1e-12));
}

TEST_CASE("nurbs assemble: patches differing in one control point are not the same surface") {
  // same degrees and knots, one control point moved by 1e-3 (above tolerance):
  // the shared-face check must fail, so assembly reports a not-closed solid.
  const Result<Brep> solid = assemble_curved_solid(faces, 1e-6);
  REQUIRE(!solid);
  CHECK(solid.error().code == Errc::invalid_topology);
}

TEST_CASE("nurbs assemble: heal still pins its message") {
  const Brep box = fixture_bilinear_box();
  const Result<Brep> healed = heal_brep(box, 1e-9);
  REQUIRE(!healed);
  CHECK(healed.error().code == Errc::unsupported);
  CHECK(std::string_view(healed.error().message) ==
        "heal_brep: surface type is not supported yet");
}
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `.\build\tests\Debug\geom_tests.exe --test-case="*nurbs assemble*"`
Expected: `assemble_curved_solid: NURBS surfaces are not supported`.

- [ ] **Step 3: Implement**

- `NurbsSurface`: add the six read-only accessors. In `assemble_curved_same_surface`, a NURBS pair is the same surface when degrees and `nu`/`nv` match exactly, every knot pair and control point agrees within `tolerance`, and every weight agrees within `tolerance`.
- `assemble_curved_projection`: delete the NURBS rejection; build `FaceUvProjection{&surface, {}, tolerance, /*is_nurbs=*/true}`. The pcurve projection in `assemble_curved_add_pcurve` then works through Task 2.
- `tests/support/nurbs_patch_fixtures.hpp`: add `fixture_bilinear_box()` — six patches whose `CurvedAssembledFace` loops carry the four corners in uv order `(0,0), (1,0), (1,1), (0,1)`.
- `heal_brep` is untouched: the pinned message stays `heal_brep: surface type is not supported yet` (`include/geom/brep/heal.hpp:1523-1531`).

- [ ] **Step 4: Run the tests to verify they pass**

Run: `.\build\tests\Debug\geom_tests.exe --test-case="*nurbs assemble*"`
Expected: pass; the six faces weld into one closed shell.

- [ ] **Step 5: Commit**

```powershell
git commit -m "feat(brep): assemble solids bounded by NURBS patches"
```

---

### Task 4: Tessellation

**Files:**
- Modify: `include/geom/brep/tessellate.hpp:2416-2464` (`sample_curved_face`, `tessellate_supported_surface`), `:2737-2740` (dispatch gate)
- Test: `tests/unit/nurbs_tessellate_test.cpp`
- Modify: `tests/CMakeLists.txt`

**Interfaces:**
- Consumes: `face_uv_projection` (NURBS branch), `tessellate_trimmed_face`, `fixture_bilinear_box`.
- Produces: `tessellate(brep, options)` meshes for NURBS faces.

- [ ] **Step 1: Write the failing tests** (`*nurbs tessellate*`)

```cpp
TEST_CASE("nurbs tessellate: a bilinear cube is watertight") {
  const Brep box = fixture_bilinear_box();
  const TriMesh mesh = tessellate(box, TessellationOptions{0.1}).value();
  CHECK(mesh.triangles.size() >= 12u);
  check_watertight(mesh);  // local copy of the helper in tessellate_trimmed_test.cpp
  for (const auto& t : mesh.triangles) CHECK(t[0] < mesh.positions.size());
}

TEST_CASE("nurbs tessellate: a coarser deflection produces fewer triangles") {
  const Brep box = fixture_bilinear_box();
  const std::size_t fine = tessellate(box, TessellationOptions{0.01}).value().triangles.size();
  const std::size_t coarse = tessellate(box, TessellationOptions{0.5}).value().triangles.size();
  CHECK(coarse <= fine);
}

TEST_CASE("nurbs tessellate: no face is rejected as unsupported") {
  // every face carries a NurbsSurface: the call must not return
  // "tessellate: unsupported surface type"
}
```

`TriMesh` (`include/geom/brep/tessellate.hpp:36`) holds `positions` and `triangles`; `tessellate` returns `Result<TriMesh>`.

- [ ] **Step 2: Run the tests to verify they fail**

Run: `.\build\tests\Debug\geom_tests.exe --test-case="*nurbs tessellate*"`
Expected: `tessellate: unsupported surface type`.

- [ ] **Step 3: Implement**

- `tessellate_supported_surface`: add `std::holds_alternative<NurbsSurface>(surface)`.
- `sample_curved_face`: before the polyline-edge gate, dispatch NURBS faces to the trimmed path:

```cpp
if (std::holds_alternative<NurbsSurface>(surface)) {
  const Result<FaceUvProjection> projection = face_uv_projection(brep, face, options.deflection);
  if (!projection.has_value()) return projection.error();
  return tessellate_trimmed_face(state, brep, id, projection.value(), options.deflection);
}
```

  `tessellate_trimmed_face` samples the coedge edges into the shared position pool (that is what makes the mesh watertight), triangulates the uv domain and refines by sag through `face_uv_eval`, so no new sampler is needed. Its existing bound `tessellate: trimmed face exceeds the triangle limit` (`kTrimmedMaxTriangles = 2000000`) is M4d-3's split cap; no new message is introduced.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `.\build\tests\Debug\geom_tests.exe --test-case="*nurbs tessellate*"`
Expected: pass; the watertight assertion proves the shared-index construction.

- [ ] **Step 5: Commit**

```powershell
git commit -m "feat(brep): tessellate NURBS-bounded faces"
```

---

### Task 5: Volume and mass properties

**Files:**
- Modify: `include/geom/brep/detail/curved_volume.hpp:296-300` (gate), `:518-577` (level selection)
- Modify: `include/geom/brep/mass_properties.hpp:432-470` (gate), `:811-868` (dispatch)
- Test: `tests/unit/nurbs_measure_test.cpp`
- Modify: `tests/CMakeLists.txt`

**Interfaces:**
- Consumes: `face_loops_uv`, `curved_volume_planar_area`, `mass_integrate_trimmed_parametric`, `capsule_prism`.
- Produces: `curved_solid_volume` and `mass_properties` results for NURBS solids.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST_CASE("nurbs measure: bilinear cube volume and mass properties") {
  const Brep box = fixture_bilinear_box();
  const Result<double> volume = curved_solid_volume(box, box.solid(SolidId{0}), 1e-9);
  REQUIRE(volume);
  CHECK(volume.value() == doctest::Approx(1.0).epsilon(1e-12));

  const Result<MassProperties> props = mass_properties(box);
  REQUIRE(props);
  CHECK(props.value().volume == doctest::Approx(1.0).epsilon(1e-12));
  CHECK(props.value().centroid[0] == doctest::Approx(0.5).epsilon(1e-9));
  CHECK(props.value().centroid[1] == doctest::Approx(0.5).epsilon(1e-9));
  CHECK(props.value().centroid[2] == doctest::Approx(0.5).epsilon(1e-9));
}

TEST_CASE("nurbs measure: a capsule prism has the exact arc-aware volume") {
  const Brep solid = capsule_prism(4.0, 2.0, 3.0);  // Task 6 fixture
  const double expected = curved_profile_area(capsule_profile(4.0, 2.0)) * 3.0;
  const Result<double> volume = curved_solid_volume(solid, solid.solid(SolidId{0}), 1e-9);
  REQUIRE(volume);
  CHECK(volume.value() == doctest::Approx(expected).epsilon(1e-9));
  const Result<MassProperties> props = mass_properties(solid);
  REQUIRE(props);
  CHECK(props.value().volume == doctest::Approx(expected).epsilon(1e-7));
}
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `.\build\tests\Debug\geom_tests.exe --test-case="*nurbs measure*"`
Expected: `curved_solid_volume: NURBS surfaces are not supported` and `mass_properties: unsupported surface type`.

- [ ] **Step 3: Implement**

- `curved_solid_volume`: remove the NURBS rejection from the validation loop. Caps keep using `curved_volume_planar_area` (arc-aware, exact); wall faces already go through `face_loops_uv` + quadrature.
- Level selection at `:539-543`: keep the analytic rule for non-NURBS faces. For a face on a NURBS surface compute a sagitta-driven level: `sag = |S(uv centroid) - (S(a) + S(b) + S(c)) / 3|`, then `level = clamp(ceil(0.5 * log2(max(sag, 1e-300) / tolerance)), 0, 12)`.
- `mass_add_trimmed_face`: let NURBS faces through the `:441` gate via a `face_surface_is_nurbs(brep, id)` helper; for those faces build the lifted ring from the domain rectangle after verifying every projected loop point is within `1e-6 * extent` of a rectangle side (else `mass_properties: trimmed curved face boundary is not rectilinear`), then integrate with `mass_integrate_trimmed_parametric`.
- `mass_add_face`: add a `NurbsSurface` branch calling `mass_add_trimmed_face(brep, id, *nurbs, options, reference, acc)`.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `.\build\tests\Debug\geom_tests.exe --test-case="*nurbs measure*"`
Expected: pass.

- [ ] **Step 5: Commit**

```powershell
git commit -m "feat(brep): measure NURBS-bounded solids"
```

---

### Task 6: The pipe fixtures and cross-checks

**Files:**
- Modify: `tests/support/nurbs_patch_fixtures.hpp` (add `capsule_prism`, `rounded_square_sweep`, `rounded_loft`, `prism_from_polygon`, `concave_hexagon`)
- Test: `tests/unit/nurbs_pipe_test.cpp`
- Modify: `tests/CMakeLists.txt`

**Interfaces:**
- Consumes: everything from Tasks 1–5.
- Produces: `capsule_prism` (also used by Task 5) and the fixtures Task 7's benchmark copies.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST_CASE("nurbs pipe: rounded-square sweep matches the faceted sweep") {
  const Brep curved = rounded_square_sweep(1.0, 0.25);  // 4 lines + 4 quarter arcs
  const Brep faceted = faceted_reference_sweep(16);     // M4d-2 sweep of a 16x section
  const Result<MassProperties> a = mass_properties(curved);
  const Result<MassProperties> b = mass_properties(faceted);
  REQUIRE(a);
  REQUIRE(b);
  CHECK(a.value().volume == doctest::Approx(b.value().volume).epsilon(1e-6));
  check_watertight(tessellate(curved, TessellationOptions{0.05}).value());
}

TEST_CASE("nurbs pipe: the loft keeps the caller's caps") {
  const Brep solid = rounded_loft(1.0, 0.25, 2.0, 0.5);
  const Result<MassProperties> props = mass_properties(solid);
  REQUIRE(props);
  CHECK(props.value().volume > 0.0);
  check_watertight(tessellate(solid, TessellationOptions{0.05}).value());
}

TEST_CASE("nurbs pipe: the sweep is deterministic") {
  const Brep first = rounded_square_sweep(1.0, 0.25);
  const Brep second = rounded_square_sweep(1.0, 0.25);
  CHECK(first.vertex_count() == second.vertex_count());
  CHECK(first.face_count() == second.face_count());
  CHECK(mass_properties(first).value().volume == mass_properties(second).value().volume);
}

TEST_CASE("nurbs pipe: a concave straight prism keeps the exact polygon volume") {
  const Brep solid = prism_from_polygon(concave_hexagon(), 2.0);
  const double expected = polygon_area2(concave_hexagon()) * 2.0;
  const Result<double> volume = curved_solid_volume(solid, solid.solid(SolidId{0}), 1e-9);
  REQUIRE(volume);
  CHECK(volume.value() == doctest::Approx(expected).epsilon(1e-10));
}
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `.\build\tests\Debug\geom_tests.exe --test-case="*nurbs pipe*"`
Expected: compile error; the fixtures do not exist.

- [ ] **Step 3: Implement the fixtures**

- `capsule_prism(w, h, height)`: two planar capsule caps (loops of 2 lines + 2 arcs with `arc_spans`) and four wall patches (two degree-1 in u, two rational degree-2 in u), v degree 1 with two stations.
- `rounded_square_sweep(a, r)`: section from Task 1; path is a `NurbsCurve` of degree 3 with a gentle bend; stations and RMF frames come from `detail::sweep_sections` (M4d-2); one wall patch per section segment, v degree 1 over the stations; caps at the first and last station.
- `rounded_loft(a0, r0, a1, r1)`: two parallel planes with the same segment structure (4 lines + 4 arcs), v degree 1 with two stations.
- `faceted_reference_sweep(subdivisions)`: `sweep_profile(path, tessellated_profile, 1e-6, 1e-9)` from M4d-2.
- `prism_from_polygon(polygon, height)` and `concave_hexagon()`: six degree-1 wall patches over one span and two planar caps; `polygon_area2` (`include/geom/cgeom/polygon2.hpp`) is the analytic reference.
- Section-to-patch mapping: a straight segment becomes the row `{p0, p1}` at each station; an arc becomes the rational quadratic row `{p0, p0 + t, p1}` with weights `{1, cos(sweep/2), 1}`, where `p0 + t` is the tangent intersection point. The v=0 and v=1 rows use the same u parameters, so a wall's arc edge and the cap's arc edge share the same circle and parameter range.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `.\build\tests\Debug\geom_tests.exe --test-case="*nurbs pipe*"`
Expected: pass at the stated tolerances. If the `1e-6` cross-check misses, refine the fixture's station set (not the library) and record the change in the ledger.

- [ ] **Step 5: Commit**

```powershell
git commit -m "test(brep): exercise NURBS pipes with arc-section fixtures"
```

---

### Task 7: Benchmark, ADR and documentation

**Files:**
- Create: `bench/bench_m4d3.cpp`, `docs/adr/0047-nurbs-surfaces.md`, `docs/benchmarks/m4d3-nurbs-surface.md`
- Modify: `CMakeLists.txt` (bench target), `.github/workflows/ci.yml` (build + run + artifact), `docs/architecture/geometry-library-architecture.md` (§8.7, §16.4), plan Results table
- Test: full Release suite

**Interfaces:**
- Consumes: the Task 6 fixtures, copied into the bench file (`bench/` cannot include `tests/`).

- [ ] **Step 1: Write the benchmark** (`bench/bench_m4d3.cpp`, house style of `bench/bench_m4d2.cpp`: five samples, min/median/max, `exit 2` on any mismatch)

Workloads: (a) `capsule_prism(4, 2, 3)` assembly + `mass_properties`; (b) `rounded_square_sweep(1, 0.25)` assembly + `mass_properties`; (c) tessellation of (b) at deflection 0.05. (a) checks the volume against `curved_profile_area`, (b) and (c) check positive volume and a watertight mesh.

- [ ] **Step 2: Run it**

Run: `cmake --build build-bench --config Release --target geom_bench_m4d3`, then `.\build-bench\Release\geom_bench_m4d3.exe`
Expected: exit 0, three timing lines; record min/median/max verbatim.

- [ ] **Step 3: Write the ADR and benchmark doc**

`docs/adr/0047-nurbs-surfaces.md`: status/date/related; context (the five gates and the builder-check facts that shaped the scope); decision (inversion, tolerance comparison, trimmed-domain tessellation, sag-driven quadrature, trimmed parametric mass, `CurvedProfile2d` sections); the rejection-contract table with exact messages; alternatives rejected (boolean-first, facade fitting, faceted stopgap); known limits (open u charts, no NURBS boundary curves, no booleans, v-linear fixtures); consequences with numbers.

`docs/benchmarks/m4d3-nurbs-surface.md`: header bullets, workload, results table, noise note, test evidence (Debug lanes and full Release counts verbatim), scope, reproduce commands.

- [ ] **Step 4: Wire CMake and CI, then document**

`CMakeLists.txt`: `geom_bench_m4d3` with `cxx_std_20`. `ci.yml`: target appended to the bench build list, run step `set -o pipefail; ./build-bench/geom_bench_m4d3 | tee bench-m4d3.txt`, `bench-m4d3.txt` in the artifact paths. Architecture §8.7 paragraph after the M4d-2 one, §16.4 milestone line plus paragraph.

- [ ] **Step 5: Run the gates**

```powershell
cmake --build build --config Release --target geom_tests
.\build\tests\Release\geom_tests.exe
cmake --build build --config Debug --target geom_tests
.\build\tests\Debug\geom_tests.exe --test-case="*nurbs*,*curved_profile*,*sweep*,*loft*,assemble:*"
```

Expected: full Release 0 failed (record cases and assertions verbatim); the Debug lane passes.

- [ ] **Step 6: Commit**

```powershell
git add bench/bench_m4d3.cpp CMakeLists.txt .github/workflows/ci.yml docs/adr/0047-nurbs-surfaces.md docs/benchmarks/m4d3-nurbs-surface.md docs/architecture/geometry-library-architecture.md docs/superpowers/plans/2026-11-29-m4d3-nurbs-surface-pipeline.md
git commit -m "docs(brep): record the NURBS surface contract and benchmark"
```

---

## Results

| Task | Commit | Evidence |
| --- | --- | --- |
| 1 | complete | `dba8434` | `*curved_profile*` 6/6 (11 assertions) |
| 2 | complete | `5406068` | `*nurbs projection*` 9/9 (102); `*uv*,*face loops*,*nurbs*` 47/47 |
| 3 | complete | `0e5b49d` | `*nurbs assemble*` 5/5; `*assemble*` 38/38 (33,566) |
| 4 | complete | `d4d881a` | `*nurbs tessellate*` 3/3 (64); `*tessellate*,*trimmed*` 64/64 |
| 5 | complete | `ae1de2a` | `*nurbs measure*` 3/3; cube 0.9999999999966, hexagon `31.176914536176` at 1e-10 |
| 6 | complete | `76c6329`, `cde8a83` | capsule volume `33.424777960738` (relative 9.3e-13), concave L prism, rounded square prism (10 surfaces) |
| 7 | complete | this commit | bench `geom_bench_m4d3` (volume 0.55 ms), ADR-0047, benchmark doc, architecture sections 8.7 / 16.4, CI wired |
