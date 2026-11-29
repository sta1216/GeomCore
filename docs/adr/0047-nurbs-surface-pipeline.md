# ADR 0047 — NURBS-bounded solids end to end

Status: accepted (M4d-3)

Date: 2026-11-29

Related: [architecture §8.7](../architecture/geometry-library-architecture.md),
[§16.4](../architecture/geometry-library-architecture.md),
[benchmark](../benchmarks/m4d3-nurbs-surface.md),
[plan](../superpowers/plans/2026-11-29-m4d3-nurbs-surface-pipeline.md),
[spec](../superpowers/specs/2026-11-29-m4d3-nurbs-surface-design.md),
[ADR-0046](0046-faceted-sweep-loft.md).

## Context

`NurbsSurface` has been part of `SurfaceGeometry` since M2, and the SSI layer
already evaluates NURBS patches and their derivatives. Every consumer above that
layer rejected them: `face_uv`, the curved assembler, `tessellate`,
`curved_solid_volume`, `mass_properties` and `heal_brep` each returned an
`unsupported` error the moment a face named a NURBS patch.

M4d-2 delivered pipes and loft transitions as faceted polyhedra, which is enough
for display, export and the planar boolean. It is not enough for a smooth pipe:
its surface is a triangle fan whose chord height depends on the facet tolerance,
and there is no surface to trim. M4d-3 therefore has one job — make a NURBS patch
a first-class bounding surface, from projection to volume — without touching the
generators (sweeps and booleans on NURBS are M4d-4/M4d-5).

## Decision

### Point inversion

`nurbs_project_point` (new `include/geom/surfaces/nurbs_projection.hpp`) solves
`S(u, v) = p` with a damped Gauss-Newton iteration on the normal equations of
`(du, dv)`. The iterate is clamped to the patch domain and a step that clamps
back onto the current point freezes that parameter, so a sample that projects
onto a patch boundary still moves along the free direction. A stalled solve
restarts from the best sample of a 9x9 interior grid, then from a
boundary-inclusive grid, and only then reports non-convergence.

### Parameter mapping

`FaceUvProjection` gained `is_nurbs`. A NURBS face is an open chart: `periodic_u`
stays false, and `face_uv_eval` evaluates the patch directly. `face_uv_project`
maps a 3D point through `nurbs_project_point` with a warm start from the previous
parameter, and `face_uv_projection` enforces three conditions before a loop is
read: the `u` domain is at most `pi` (no wrap-around), the surface is valid, and
after the loop is collected every point lies inside the domain margin (C4) and the
map is non-singular there (C5, `|du x dv|` bounded away from zero).

### Assembly

`assemble_curved_projection` returns an open-chart projection for a NURBS face
instead of rejecting it, and `assemble_curved_same_surface` compares two patches
by validity, degrees, control-net shape, knot vectors, control points and weights
within tolerance, so two faces of one patch share one surface record.

### Tessellation

`tessellate_supported_surface` accepts NURBS surfaces, and `sample_curved_face`
projects the face's uv boundary with `min(deflection, 1e-10)` before handing it to
the existing trimmed triangulator. The tighter projection tolerance is required:
the trimmed path demands a rectilinear uv boundary within `1e-9` of the ring, and
a projection solved only to a coarse deflection reports "boundary is not
rectilinear" or "loop has no area".

### Measurement

`curved_solid_volume` integrates a NURBS face over its uv triangulation with the
7-point Dunavant rule, refining by the sagitta of each panel (`0.5*log2(sag/tol)`
levels, capped at six) and never by the uv edge heuristic, which assumes an
arc-length parameterisation that a general patch does not have. A flat patch
therefore integrates exactly with one panel; a `1e-9`-tolerance arc wall is
refined to `4^6` panels.

`mass_properties` routes a NURBS face through `mass_add_trimmed_face`, which
already integrates trimmed parametric patches.

### Section profiles

`CurvedProfile2d` (new `include/geom/cgeom/curved_profile2.hpp`) describes a
closed section as `ProfileSegment`s that are either straight or circular arcs
(`center`, `radius`, `arc_sweep`), with `curved_profile_area` computing the exact
area from the trapezoid sum plus the circular segments. This is what a pipe
section with rounded corners is; the fixtures use it to build a prism whose walls
are one NURBS patch per segment (rational quadratic in `u` for an arc).

## Rejection contract

| Condition | Code | Message |
| --- | --- | --- |
| Section loop not contiguous | `degenerate` | `curved_profile: section loop is not closed` |
| Section arc radius or sweep invalid | `degenerate` | `curved_profile: section arc is degenerate` |
| Section coordinate non-finite | `non_finite` | `curved_profile: section coordinate is not finite` |
| Projection scale or tolerance invalid | `tolerance_violation` | `NURBS projection: scale must be finite and positive` / `NURBS projection: tolerance must be finite and positive` |
| Patch invalid | `degenerate` | `NURBS projection: surface is not valid` |
| Point non-finite | `non_finite` | `NURBS projection: point is not finite` |
| Solve stalls everywhere | `unsupported` | `NURBS projection did not converge` |
| Point has no preimage on the patch | `unsupported` | `face_loops_uv: point is off the NURBS surface` |
| `u` domain wider than `pi` | `unsupported` | `face_loops_uv: NURBS patch u domain must be at most pi` |
| Invalid patch at projection | `degenerate` | `face_loops_uv: NURBS surface is not valid` |
| Loop leaves the parameter domain | `unsupported` | `face_loops_uv: loop leaves the NURBS parameter domain` |
| Singular map on the loop | `unsupported` | `face_loops_uv: NURBS patch has a singular point` |
| `heal_brep` on a NURBS face | `unsupported` | `heal_brep: surface type is not supported yet` |

## Alternatives rejected

- **Fitted NURBS patches for M4d-2 sweeps.** Fit a tensor-product patch through
  the faceted sweep to the facet tolerance. Rejected: the fit is an
  approximation with its own error budget, it would not be the surface the user
  asked for, and it needs a fitting algorithm the kernel does not have.
- **A new swept-surface geometry type.** Every consumer (`face_uv`, SSI, trim,
  tessellate, volume, boolean) would learn a second parametric surface type.
  Rejected for M4d-3: enabling `NurbsSurface` gets the same consumers without a
  second code path.
- **Periodic NURBS charts (full cylinder as one patch).** `periodic_u()` is a
  "period is 2π" flag consumed at ~32 sites; a NURBS domain of width 1 would be
  unwrapped by 2π everywhere. Rejected: the open-chart constraint (`u` width <=
  `pi`) is enforced instead, and periodic charts stay future work.
- **Sagitta refinement without a cap.** Unbounded `0.5*log2(sag/tol)` asked for
  `4^12` panels per triangle at a `1e-9` tolerance and never returned. Capped at
  six.
- **Refining NURBS faces by the uv edge length.** For a general patch the uv edge
  says nothing about the geometric size, and it over-refined flat patches by
  three orders of magnitude (a hexagon prism measured 1,102 ms instead of
  0.55 ms). Rejected in favour of the sagitta.

## Known limits

- Open charts only: `u` domain at most `pi`, no wrap-around.
- Section boundaries are straight lines or `CircleCurve3` arcs; a NURBS-curve
  section boundary is M4d-4.
- A NURBS-bounded solid cannot be healed (`heal_brep` still rejects it).
- No generator: a sweep or loft over a NURBS surface is M4d-4/M4d-5; M4d-3 makes
  caller-built patch solids work.
- The curvature certificate of a NURBS face is the sagitta bound, not an SSI
  proof.

## Cost

Measured on this machine (Release, `/O2`, `GEOM_WERROR=ON`), `bench_m4d3`:

| Workload | Assemble | Tessellate | Volume |
| --- | --- | --- | --- |
| Hexagon prism, side 2, h 3 (20 triangles) | 0.67 ms | 0.81 ms | 0.55 ms |

Volume against the closed form `1.5*sqrt(3)*side^2*height = 31.176914536240`:
measured `31.176914536176`, relative error `2.0e-12`.

An arc-walled solid is the expensive case, because its walls are curved and take
the full `4^6` panels per triangle: the capsule prism (4 lines + 4 quarter arcs,
volume `33.424777960738`) takes about **3.4 s** per `curved_solid_volume` call at
`1e-9`, at a relative error of `9.3e-13`. The tradeoff is explicit: `1e-9` buys
`1e-10`-class volume on arc walls at seconds; a coarser tolerance lowers the
panel count by `4^k`.

## Consequences

- A NURBS patch is a bounding surface everywhere: projection, assembly,
  tessellation, volume and mass properties.
- The full Release suite is 1,270 cases / 686,235 assertions, 0 failed.
- The faceted pipe of M4d-2 and the NURBS-bounded solid of M4d-3 coexist; the
  test suite pins both.
- Section profiles with arcs are exact (`curved_profile_area`), so a capsule
  prism's volume is checked against the closed form rather than against facets.
