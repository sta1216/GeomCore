# M4d-2 Faceted Sweep and Loft Design

**Status:** draft, awaiting approval.
**Date:** 2026-11-29.
**Milestone:** M4d-2 (sweep class, part two). Follows M4d-1 `extrude_profile` (merged as `078a8bc`).

## Intent

The partner builds pipes and loft transitions: a profile carried along an arbitrary
spline path, and a solid that transitions between two profile sections. M4d-1 only
extrudes a planar polygon along its plane normal. M4d-2 adds the two operators that
cover "along a spline" and "between two sections".

The reason for M4d-2 now: round pipes and loft transitions are the free-form shapes
actually needed; revolve and oblique extrusion are not on the critical path.

## Goals

- `sweep_profile`: a closed, watertight B-rep of a polygonal profile swept along an
  arbitrary NURBS path, using rotation-minimizing frames so the profile does not spin.
- `loft_between`: a closed, watertight B-rep between two polygonal sections lying on
  parallel planes, with one side band per corresponding profile edge.
- Both results are accepted by `validate_topology`, `mass_properties`, `tessellate`
  and `boolean_solid` (every face is planar or a planar polygon with holes).
- Deterministic: identical inputs produce identical vertex, edge and face counts,
  identical volumes and identical bounds on every run and in both build types.
- Rejection is total: a call that cannot produce a valid solid returns a stable
  `Errc` plus a fixed message and leaves all inputs untouched.
- Self-intersection is detected coarsely before the solid is returned; a sweep that
  folds through itself is rejected, never silently assembled.

## Non-goals

- Exact free-form surfaces. `NurbsSurface` faces are rejected today by
  `assemble_curved_projection`, `face_loops_uv`, `curved_solid_volume` and
  `boolean_solid_curved`, and SSI cannot certify NURBS patches, so an exact ruled or
  swept surface cannot round-trip through the kernel yet. That is M4d-3.
- More than two loft sections, unequal ring or per-ring vertex counts (no
  re-parameterization/arc-length matching), twist control, variable scaling, or a
  sweep along a chain of B-rep edges.
- Revolve and oblique/shear extrusion (separate milestones, both are exact-surface
  work that the kernel already supports).
- SSI-confirmed self-intersection (the mesh check stays coarse; a partner who needs
  certification gets an `Errc::unsupported`-style deferred path, documented).
- Boolean behavior beyond "operands are planar solids and therefore accepted".

## Anti-goals

- Returning a faceted solid that self-intersects or is not closed.
- Making the facet count depend on the model tolerance. The model tolerance
  (`tolerance`, typically 1e-9) and the surface deviation (`facet_tolerance`,
  typically 1e-2) are separate arguments so that tightening precision does not
  multiply the mesh.
- Non-deterministic sampling (iteration count driven by floating-point rounding).
- Growing the edge/face count on every call by re-triangulating caps the caller
  already provided. The assembler still triangulates the caps (no triangulation hint
  is passed in M4d-2); the certificate triangulation is reused only inside the
  self-intersection pass, where cap triangles participate in the pair test.

## Constraints

- C++20, header-only operators under `include/geom/brep/`, no new dependency.
- Every face passed to `assemble_solid` must be planar within the assembly
  tolerance. The lateral surface is therefore always emitted as two triangles per
  station pair per ring edge and never as a quad, even when the four points happen
  to be exactly coplanar: one code path, and the face structure cannot depend on
  the model tolerance. Consequence for the acceptance test: a straight sweep over a
  polygon is a **triangulated** prism with the same vertex count and volume as the
  M4d-1 prism but `N` extra edges and `N` extra faces; the test asserts equal
  volume and a valid closed solid, not equal edge and face counts. If a later
  benchmark shows the extra faces hurt, an exact-coplanarity quad fast path can be
  added as a separate measured change.
- Caps keep the polygon-with-holes rings of the profile, not triangulation output,
  matching M4d-1.
- Warnings are errors: `-Wconversion -Wshadow -Wpedantic` on GCC/Clang,
  `/W4 /permissive-` on MSVC, `GEOM_WERROR=ON`.
- New test files are registered in `tests/CMakeLists.txt`; one task = one commit;
  every task starts with a RED test that fails for the documented reason.
- No global epsilon; orientation decisions use the existing exact predicates and
  tolerances are explicit arguments.

## Approaches

**A. Faceted output (chosen).** The B-rep is made of planar triangle faces for the
lateral surface and polygon-with-holes caps. It reuses `assemble_solid`,
`validate_topology`, `mass_properties`, `boolean_solid` and `tessellate` unchanged.
Cost: one milestone, small risk, usable with booleans on day one. Trade-off: the
surface is chorded; a pipe is a polyhedron whose deviation from the true sweep is
bounded by `facet_tolerance`.

**B. Exact NURBS surfaces from day one.** A ruled/lofted `NurbsSurface` per band and
a rational NURBS pipe surface. Trade-off: true free-form, small face counts, exact
circles. But four kernel layers hard-reject `NurbsSurface` today, the boolean needs
a NURBS-NURBS intersector that does not exist, and SSI cannot certify NURBS patches.
This is three to five milestones, and no boolean would be available until the end.

**C. Exact analytic sweep family first, faceted later.** Revolve, oblique extrusion
and pipes made of straight/arc segments (cylinder and torus carriers) are exact and
booleanable today. Trade-off: it does not cover the arbitrary spline paths the
partner asked for, so it would ship a capability that is not the stated need.

The partner chose arbitrary spline paths, which rules out C as the first step and
makes B's cost unjustifiable for the first usable release. **A** is chosen with the
chording consequence stated.

## Design

### Public API

```cpp
// include/geom/brep/sweep.hpp
inline Result<Brep> sweep_profile(const NurbsCurve& path,
                                  const Polygon2d& profile,
                                  double facet_tolerance,
                                  double tolerance);

// include/geom/brep/loft.hpp
inline Result<Brep> loft_between(const Plane3& start_plane,
                                 const Polygon2d& start_profile,
                                 const Plane3& end_plane,
                                 const Polygon2d& end_profile,
                                 double tolerance);
```

`profile` is expressed in the start frame of the path: the frame origin is
`path.eval(domain.first)`, its normal is the unit tangent there, and its `u` axis is
chosen deterministically from the tangent by the same least-aligned-axis rule as
`plane_frame_basis`. The partner rotates the profile in 2D to control the start
twist; arbitrary twist control along the path is a non-goal.

`facet_tolerance` bounds the deviation between the true path and the polyline of
stations, and it is the only knob that changes the facet count. `tolerance` is the
model tolerance handed to `assemble_solid` (welding and planarity).

### Sweep pipeline

1. Validate `facet_tolerance` (finite, > 0) and `tolerance` (finite, > 0), in that
   order, with messages in the M4d-1 style.
2. Validate the path: `is_valid()`, degree >= 1, non-degenerate domain, finite
   start/end points, and the station spacing and turn rules below. The start and end
   points need not coincide (an open pipe), but a path whose endpoints are closer
   than `tolerance` would weld the two caps shut; that is rejected explicitly rather
   than surfacing as an assembly failure.
3. Validate the profile with `validate_polygon2` and the M4d-1 simplicity
   certificate (`triangulate_polygon2` on the raw profile), so caps can never be
   self-intersecting. Distinct profile vertices must be farther apart than
   `tolerance`; a profile with a feature smaller than the assembly tolerance would
   weld a ring or an edge closed, so it is rejected up front.
4. Build the start frame and the station list: adaptive bisection of the path
   domain so that the midpoint of every interval deviates from the true curve by at
   most `facet_tolerance`, *and* so that no station turns more than 45 degrees away
   from its predecessor (checked at the midpoint as well). Recursion depth is capped
   (a fixed constant) and a path that needs more than the cap is rejected with a
   fixed message instead of silently coarsening. Sampling is deterministic: the
   bisection test is a single comparison at the midpoint. Adjacent stations must
   stay farther apart than `tolerance`; a `facet_tolerance` that forces stations
   closer than the assembly tolerance is rejected instead of welding the band shut.
5. Propagate frames with the double-reflection rotation-minimizing frame: for
   station `i`, `t_i = normalize(path.derivative(u_i))`, and `(u_i, v_i)` are
   transported from `(u_0, v_0)` so that the frame rotates minimally. This keeps a
   circular profile circular and stops a pipe from twisting around its own axis.
6. Emit faces: the bottom cap is the profile mapped through the start frame and
   reversed (its normal points along `-t_0`); the top cap is the profile mapped
   through the last frame; each station pair contributes two triangles per ring
   edge, wound so their normals point away from the material.
7. Hand the faces to `assemble_solid(faces, tolerance)`, mapping any assembler
   failure to `Errc::invalid_topology` with the M4d-1 external message shape.

### Loft pipeline

1. Validate `tolerance`, both planes (`make_plane_frame`) and both profiles
   (`validate_polygon2`, simplicity certificate, normalized windings).
2. Require the planes to be parallel within `tolerance` and their normals to agree
   in direction (a flipped end plane is rejected, not silently reoriented). Require
   the planes to be distinct: the section origins must be separated along the
   normal by more than `tolerance`, so a zero-height loft is rejected as degenerate
   instead of surfacing later as an assembly failure. The two frames are therefore
   identical up to origin.
3. Require identical ring counts and identical per-ring vertex counts; otherwise
   reject with a fixed message (no re-parameterization in this release).
4. Correspondence rule: after both profiles are normalized (outer CCW, holes CW,
   matching the M4d-1 contract), vertex `i` of ring `r` of the start profile joins
   vertex `i` of ring `r` of the end profile. The first vertex of each caller ring
   therefore defines the correspondence, and a caller who supplies a ring in the
   opposite winding gets the normalized order rather than a silent mirror; the
   header states this, and step 3 makes an index-count mismatch impossible.
5. Emit the start cap (reversed), the end cap, and two triangles per corresponding
   ring edge, with the same winding rule as the sweep.
6. Hand the faces to `assemble_solid(faces, tolerance)` as above.

### Self-intersection (both operators)

- **Fold test.** For a triangle of the band on ring edge `(a, b)` at station `i`,
  the expected outward direction is `cross(b - a, t_i)`, the same rule M4d-1 uses
  for side walls. The triangle is folded when its area is zero or
  `dot(normal, expected) <= 0`; a folded triangle rejects the solid. Carrying the
  expected direction per band from the transported frame makes the same rule work
  for hole rings, whose material side points toward the axis, so the annulus/Pappus
  test cannot false-reject.
- **Cusps and turns.** Tangents are validated at every station *and* every interval
  midpoint; a zero-length tangent, or a turn of more than a fixed 45 degrees from
  the previous station's tangent, forces another bisection instead of leaving an
  unexamined interval. A cusp therefore either resolves into dense stations or hits
  the station cap and is rejected, and a partially folded interval cannot slip
  through the adjacent-triangle skip.
- **Pair test.** Every non-adjacent pair of triangles — lateral bands plus the two
  caps, whose triangles are the certificate triangulation mapped into each cap
  frame — is tested with the existing `detail::tri_tri_intersect` classifier
  (`include/geom/brep/detail/ssi_tri_tri.hpp:224`, `TriTriResult` with `none` /
  `segment` / `coplanar` / `touching`) after a bounding-box prefilter. A `segment`
  result rejects the solid. Triangles that share an edge and triangles inside one
  band are skipped: the profile is certified simple, so they cannot cross, and the
  turn bound above keeps a station interval from folding inside itself.
- **Documented limitation.** `coplanar` (returned even for disjoint coplanar
  triangles) and `touching` (single-point contact) are treated as non-intersecting,
  so exactly tangent pipes and exactly coplanar facets are accepted. The header
  states that certification covers the faceted polyhedron and is coarse, not an SSI
  proof.
- Cost is O(n^2) worst case with the bounding-box prefilter; the M4d-2 benchmark
  records the actual cost for a representative pipe.

### Error contract (exact messages, checked in this order)

| Condition | `Errc` | Message |
|---|---|---|
| `facet_tolerance` not finite or <= 0 | `tolerance_violation` | `sweep_profile: facet tolerance must be finite and positive` |
| `tolerance` not finite or <= 0 | `tolerance_violation` | `sweep_profile: tolerance must be finite and positive` |
| path invalid, degenerate domain, non-finite sample | `degenerate` | `sweep_profile: path is degenerate` |
| path endpoints closer than `tolerance` | `degenerate` | `sweep_profile: path endpoints must be farther apart than the tolerance` |
| zero tangent at a station or midpoint | `degenerate` | `sweep_profile: path tangent is degenerate` |
| station cap exceeded | `unsupported` | `sweep_profile: path needs more stations than the cap allows` |
| stations closer than `tolerance` | `degenerate` | `sweep_profile: facet tolerance is too small for the model tolerance` |
| profile coordinates non-finite | `non_finite` | `sweep_profile: profile coordinates are not finite` |
| profile malformed or not simple | `degenerate` | `sweep_profile: profile is degenerate` / `sweep_profile: profile is not a simple polygon with holes` (loft: `loft_between: profile is degenerate` / `loft_between: profile is not a simple polygon with holes`) |
| profile feature closer than `tolerance` | `degenerate` | `sweep_profile: profile feature is smaller than the tolerance` |
| folded band or triangle self-intersection | `degenerate` | `sweep_profile: the sweep self-intersects` |
| assembly failure | `invalid_topology` | `sweep_profile: solid could not be assembled` |
| loft: planes not parallel/co-directed | `degenerate` | `loft_between: section planes must be parallel and co-directed` |
| loft: coincident planes | `degenerate` | `loft_between: section planes must be distinct` |
| loft: ring structure mismatch | `degenerate` | `loft_between: section ring structures must match` |
| loft: self-intersecting bands | `degenerate` | `loft_between: the loft self-intersects` |
| loft: assembly failure | `invalid_topology` | `loft_between: solid could not be assembled` |

### Tests

- `sweep_profile` on a straight degree-1 path with a rectangular profile has the
  same volume as the M4d-1 prism over the same profile (and the same vertex count),
  with `N` more edges and `N` more faces because every band is triangulated; the
  test asserts the volume, the counts and `validate_topology`, not identity with the
  extruded B-rep.
- `sweep_profile` on a quarter-circle path with an annulus profile approximates the
  Pappus torus volume within a bound derived from `facet_tolerance`.
- `sweep_profile` station count grows when `facet_tolerance` shrinks, and the facet
  volume converges monotonically toward the analytic volume.
- Determinism: two calls produce identical counts and volumes; inputs unchanged.
- Rejections: invalid path, zero tangent, a cusp inside a station interval (both the
  dense-station and the station-cap outcome), non-simple profile, hole outside,
  folded band (a path with a radius smaller than the profile radius), endpoints
  closer than `tolerance`, `facet_tolerance` too small for `tolerance`.
- `loft_between` between two parallel rectangles: exact volume, valid closed solid;
  a boolean smoke test (subtract a box, expect a valid result).
- `loft_between` rejections: non-parallel planes, flipped normal, coincident planes,
  mismatched ring counts, self-intersecting sections.
- Every case asserts the exact `Errc` and the exact message, following M4d-1.

### Deviations recorded during implementation

These four changes were forced by the code and are part of the delivered
contract, not open questions.

- **Cap facets only for hole-free caps.** A cap with holes contributes no facet to
  the pair test. Its certificate triangles are bridged around the holes, so they
  are long and thin and straddle the lateral bands of an annulus; including them
  rejected the tube workload. Hole-free caps still contribute, and the assembler
  trusts a supplied triangulation only when `cap_hint_matches` holds.
- **Per-edge owners for the loft.** All of a loft's lateral quads would otherwise
  live in one band, so the "non-adjacent owner" rule never compared them. Loft
  facets carry `owner = band * edge_total + ring_offset + i`, the sweep keeps one
  owner per band.
- **Loft ring-edge direction rule.** A 90-degree correspondence twist intersects
  only between adjacent quads, which the shared-vertex skip suppresses, so the
  loft separately rejects any ring edge whose direction turns by `dot <= 0`
  between the two sections: `loft_between: the loft self-intersects`.
- **Sweep check order.** The profile feature check runs after the simplicity
  certificate, because a pinched ring has two coincident non-adjacent vertices
  and would otherwise report "feature smaller than the tolerance" instead of the
  non-simple message. The error table above already lists it that way.

## What is left to the builder

- The exact station-bisection rule and its depth cap constant.
- The double-reflection formulation and where the frame helper lives
  (`include/geom/brep/detail/`), including its degenerate-tangent handling.
- The bounding-box prefilter layout for the self-intersection pass and the exact
  sweep width it uses.
- Whether the cap faces get a triangulation hint (current call: no; measure first).
- Test fixture shapes and the numeric bounds derived from `facet_tolerance`.
- Task splitting and the benchmark/doc updates (an M4d-2 benchmark alongside
  `bench/bench_m4d1.cpp`, ADR-0046, architecture §8.7/§16.4).
