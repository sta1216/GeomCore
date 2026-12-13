# ADR 0048 — NURBS-curve section boundaries

Status: accepted (M4d-4)

Date: 2026-11-30

Related: [architecture §8.7](../architecture/geometry-library-architecture.md),
[§16.4](../architecture/geometry-library-architecture.md),
[benchmark](../benchmarks/m4d4-nurbs-sections.md),
[plan](../superpowers/plans/2026-11-30-m4d4-nurbs-section-boundaries.md),
[spec](../superpowers/specs/2026-11-30-m4d4-nurbs-section-boundaries-design.md),
[ADR-0047](0047-nurbs-surface-pipeline.md), [ADR-0046](0046-faceted-sweep-loft.md).

## Context

M4d-3 made a NURBS patch a first-class bounding surface and added
`CurvedProfile2d`, but a section segment could only be a straight line or a
circular arc. Every pipe and duct section a designer draws has at least one
spline side, and the kernel had no way to say so: the curved assembler had no
NURBS edge payload, so a spline-bounded face could not even be assembled, let
alone extruded or lofted.

M4d-4 closes that gap in three places:

1. a section segment may carry an exact `NurbsCurve`, and the section area stays
   exact for it;
2. the curved assembler carries a `NurbsCurve` on an edge, welds cap and wall
   edges onto one curve edge, and samples the pcurve from the curve itself;
3. two generators, `extrude_curved_profile` and `loft_curved_sections`, build
   B-rep solids from such sections with a closed rejection contract.

## Decision

### Section type and area

`ProfileSegment` carries `is_nurbs` and `curve` (M4d-3 already reserved the
fields, so six-field aggregate initialisation still compiles).
`validate_curved_profile` checks that the curve is valid and that its endpoints
agree with the segment's `start`/`end` within `1e-9` of the section extent
(`curved_profile: section curve is not a valid NURBS curve`,
`curved_profile: section curve does not match its endpoints`). A section that is
one closed NURBS curve is legal for validation.

`curved_profile_area` adds the NURBS Green term `∫(x·y' - y·x')dt`, evaluated by
adaptive Gauss-Legendre over the curve domain, to the straight trapezoid and
circular-segment terms. The area is exact for splines up to the integration
tolerance, which is what makes a closed-form volume assertion possible.

### Assembly

- `CurvedAssembledFace` gained `curve_spans`, a per-loop-point optional
  `NurbsCurve` parallel to `arc_spans`. A face may fill either or neither.
- Step 4 stores the NURBS payload on the edge slot. After welding, the slot is
  oriented so its stored curve runs from `v0` to `v1`: the assembler compares the
  distances of `eval(domain.first)` and `eval(domain.second)` to the slot's start
  vertex and stores `curve.reversed()` when the payload runs backwards. Without
  that step a face that first walked an edge backwards would silently store a
  backwards primitive, and the pcurve (which always runs `t0 -> t1`) would be
  reversed while `validate_topology` still passed.
- A shared edge matches when every use agrees on the presence of a NURBS payload
  and the payloads are structurally equal in either orientation
  (`assemble_curved_same_curve` on the curve or on `curve.reversed()`).
  Otherwise `invalid_topology assemble_curved_solid: shared edge curve mismatch`.
  Mixing an arc span and a curve span on one edge is a mismatch by construction.
- Step 5 registers the edge with `editor.add_curve(CurveGeometry{curve})` and
  keeps `t0`/`t1` at the curve domain, so the caller's parameterisation survives.
- Step 6 samples the pcurve with `assemble_curved_sample_curve`: start from the
  knot parameters, then for each round bisect **every** interval whose midpoint
  deviates from the chord by more than the tolerance. The sample cap is 16384 and
  a round that would not fit is skipped whole, so the kept intervals stay evenly
  dense. The previous left-to-right insertion spent the whole 4096-sample budget
  on the first half of a tight-tolerance curve and left the rest as one chord: a
  teardrop cap measured 6.4% short and the prism volume 2.1% high.

### Pcurve sharing

`CurvedAssembledFace` also carries `pcurve_spans`, one optional stored-pcurve
polyline per ring segment, expressed in the face's chart and walked the way the
loop traverses the segment. The boolean driver reads the operand coedge's stored
pcurve back with `face_uv_coedge_run` for every segment the cut never touched
(matched by edge geometry, accepting a reversed span curve, and pinned by the
segment's own corners) and the assembler writes those points as the coedge's
pcurve verbatim, falling back to the sampler only when the stored ends do not
evaluate onto the piece's welded vertices. The volume reader integrates that
stored polygon, so re-sampling the same operand face at another tolerance makes it
contribute two different areas to the two bodies of a boolean: carrying the
operand's own polygon across is what lets the cone/prism difference and union
identities hold at `1e-9` relative, where they used to miss by `6.4e-6`. Cut edges
still sample, but their parameterisation no longer decides an area that must
cancel between the bodies.

### Generators

New `include/geom/brep/curved_section.hpp`:

```cpp
Result<Brep> extrude_curved_profile(const Plane3& plane, const CurvedProfile2d& profile,
                                    double height, double tolerance);
Result<Brep> loft_curved_sections(const Plane3& start_plane, const CurvedProfile2d& start_profile,
                                  const Plane3& end_plane, const CurvedProfile2d& end_profile,
                                  double tolerance);
```

- Every segment becomes one exact `NurbsCurve` with domain exactly `[0, 1]`: a
  straight segment is degree 1 with knots `{0,0,1,1}`; an arc is an exact rational
  quadratic chain split into spans of at most `pi/2` with interior weights
  `cos(delta/2)` and doubled interior knots; a NURBS segment keeps the caller's
  control net and weights with its knots affinely renormalised onto `[0, 1]`.
  The first and last control point are snapped to the section vertices, which are
  the `start`/`end` points of the segments, so cap and wall boundaries are
  bit-identical and always weld.
- A wall is one tensor-product `NurbsSurface`: `u` follows the segment curve,
  `v` runs from one section plane to the other, `v` degree 1 with knots
  `{0,0,1,1}`, and the row weights are duplicated. `du x dv` is the outward
  normal of a counter-clockwise section.
- Caps carry **curve payloads only** (no arc spans): the base cap walks the loop
  backwards with `reversed = true` on the section plane, the top cap walks it
  forwards on the offset plane. Because caps and walls share the same curve
  objects, the assembler welds them onto single NURBS edges.
- The `u` knot vector is renormalised to `[0, 1]` on every wall patch:
  `face_uv_projection` rejects a NURBS patch whose `u` domain exceeds `pi`.
- Winding is normalised from the section's own Green terms; a clockwise loop is
  walked backwards with `curve.reversed()` and `arc_sweep = -arc_sweep`. The
  normalised section is then certified by sampling 16 points per segment into a
  `Polygon2d` and requiring `validate_polygon2`, a successful
  `triangulate_polygon2`, and no `properly_cross` between non-adjacent edges.
- A loft requires parallel, co-directed planes with a positive separation and,
  segment by segment, matching degree, knot vectors and weights within the
  tolerance; distances may differ because the rows are independent.
- The generators build `CurvedAssembledFace`s and call `assemble_curved_solid`.
  A failure is reported as `invalid_topology <operator>: solid could not be
  assembled`.

## Rejection contract

| Condition | Code | Message |
| --- | --- | --- |
| Section coordinate non-finite | `non_finite` | `curved_profile: section coordinate is not finite` |
| Section loop not contiguous | `degenerate` | `curved_profile: section loop is not closed` |
| Section arc degenerate | `degenerate` | `curved_profile: section arc is degenerate` |
| NURBS segment invalid | `degenerate` | `curved_profile: section curve is not a valid NURBS curve` |
| NURBS segment endpoints disagree | `degenerate` | `curved_profile: section curve does not match its endpoints` |
| Sampled section self-intersects or has fewer than three points | `degenerate` | `curved_profile: section is not a simple loop` |
| Height not finite and positive | `tolerance_violation` | `extrude_curved_profile: height must be finite and positive` |
| Plane normal non-finite | `non_finite` | `extrude_curved_profile: plane normal is not finite` |
| Tolerance not finite and positive | `tolerance_violation` | `<operator>: tolerance must be finite and positive` |
| Loft planes not parallel and co-directed | `unsupported` | `loft_curved_sections: section planes must be parallel and co-directed` |
| Loft sections differ in degree, knots or weights | `unsupported` | `loft_curved_sections: section structures must match` |
| Coincident loft planes | `degenerate` | `loft_curved_sections: section planes must be distinct` |
| Single closed NURBS curve section | `unsupported` | `<operator>: a single closed NURBS curve section is not supported` |
| Assembly fails | `invalid_topology` | `<operator>: solid could not be assembled` |

The last two rows are additions beyond the spec's table: the table has no
coincident-plane row (a zero-length loft has no material between the sections)
and no row for a section that validation accepts but the assembler cannot
represent (its caps need at least three loop points, and the tree has no exact
NURBS curve splitter).

## Alternatives rejected

- **A separate section type for spline boundaries.** A second closed-loop type
  would double the generator, certificate and boolean surface. Extending
  `ProfileSegment` keeps one type and one pipeline.
- **Keeping arc segments as `CurvedArcSpan` and mixing kinds.** The assembler
  requires one kind per edge, and the caps must carry the same primitive as the
  wall's boundary. Converting arcs to exact rational quadratics gives one
  representation for straight, arc and spline segments and keeps the wall patch a
  single tensor product.
- **Fitting facets for the loft.** A faceted loft is what M4d-2 already does; it
  cannot be measured against a closed form and would not share edges with the
  caps.
- **Sampling the section into a polygon and extruding that.** Cheap, but it turns
  an exact spline into chords and gives up the closed-form volume. The polygon is
  used only as a simplicity certificate.
- **Retrying the old left-to-right pcurve sampler with a larger cap.** A larger
  cap only moves the cliff: the density is still concentrated at the start of the
  curve. Bisecting every failing interval per round is O(n) in the final sample
  count and spreads the samples evenly.
- **Splitting a single closed NURBS curve into three-plus sub-curves.** An exact
  split needs knot insertion and Bézier decomposition, which the tree does not
  have yet; the generator rejects the shape instead of approximating it.

## Known limits

- A single closed NURBS curve section is rejected with `unsupported`.
- Loft requires matching per-control weights; unequal weights are rejected rather
  than approximated.
- The simplicity certificate is sampled (16 points per segment), not a proof:
  a loop that only self-intersects between samples passes.
- The generated solids are tessellated and measured through the M4d-4.5 sampler:
  `tessellate` shares the chord bisection for degree-2-and-higher NURBS edges and
  snaps each projected trimmed-ring coordinate onto the ring's own rectilinear
  `uv` box lines when it is within `1e-9 * (1 + max(|u|, |v|))` of that line, while
  `mass_properties` snaps with `curved_sampling_deflection` (default `1e-5`) and
  applies the same per-axis width guard, so `mass_properties` accepts the same
  solid that `detail::curved_solid_volume` measures. The mass tolerance is a
  parameter-space bound: a trim that is only approximately rectilinear within it
  is squared off rather than refused, so its volume can carry the surface sag over
  that parameter offset — below the deflection-level error of the trimmed
  quadrature. Arbitrarily trimmed NURBS faces (a trim curve that is neither a
  parameter line nor a rectilinear ring) still return `unsupported`.
- No boolean, healing or offset operator accepts these solids as operands yet.
  That is M4d-5 work. M4d-5a has since landed the first half: a NURBS operand
  may be cut by a plane-only operand, because each plane cut becomes one
  degree-one NURBS chain carried on both neighbouring fragments, so the shared
  edge keeps a single curve and the analytic operands keep their exact circle
  healing. M4d-5b admits a `Cylinder3` cutter and M4d-5c a whole `Cone3` cutter
  against a NURBS operand; sphere and torus cutters, trimmed cone fragments and
  closed NURBS cut chains are still refused against a NURBS operand. The cone lane
  is exercised at `1e-5` only: at `1e-4` the coarser trace samples no longer
  weld across the cut faces and the boolean refuses with `result touches itself
  along an edge`. Its trimmed result is still refused by `tessellate` and
  `mass_properties` because the wall carries a non-rectilinear trim (ADR-0027),
  and the cut identity is `6.4e-06` relative instead of the cylinder's
  `2.1e-12` because the cone's chart radius grows with height, so each face
  reads the shared trace through its own projection.

M4d-5a residuals: a NURBS operand is cut only by plane operands (curved cutters
are M4d-5b); the two faces of a cut build their chains from their own projection
and are then matched by endpoint within `4*tolerance`, so a chain that clips
differently on each side degrades to a polyline and the result can be refused by
the assembler rather than silently kept; a loop mixing an exact arc span with a
cut curve is healed by whichever span is engaged first; and the closed-chain
guard is a safety net for M4d-5b because planar cutters never produce one. The
supported tolerance window is `1e-4` to `1e-5`; at `1e-3` a clip against the
spline wall can leave a fragment thinner than the membership band, and the
boolean refuses with `fragment representative lies on the other solid` instead of
guessing the sliver's body.

## Cost

Measured on this machine (Release, `/O2`, `GEOM_WERROR=ON`), `bench_m4d4`:
spline teardrop prism, height 3, tolerance `1e-7`, volume tolerance `1e-6`,
five samples, min/median/max:

| Workload | Assemble (ms) | Volume (ms) | Tessellate (ms) |
| --- | --- | --- | --- |
| Spline teardrop prism (6 faces, 12 edges) | 497.018 / 553.102 / 663.125 | 1,551.503 / 1,687.296 / 2,474.992 | 47.436 / 63.193 / 70.134 |

Volume against the closed form `(pi/2 + 2.662) * 3 = 12.698388980385` measured
`12.698388638812`, relative error `2.7e-8`. That residual is the pcurve chord
error at the assembly tolerance: the cap area measured from the sampled boundary
is short by about `6.7*tolerance` per unit of boundary length. At `1e-9` the same
solid measures to `2.4e-9` relative but takes about 60 s per volume call, so the
tests and the benchmark use `1e-7` and assert `1e-6`.

## Consequences

- A section may now be a spline; area, extrusion and loft stay exact.
- The assembler's NURBS edge support is general: any caller-built
  `CurvedAssembledFace` can mix straight, arc and NURBS boundaries as long as each
  shared edge agrees on kind and geometry.
- The pcurve sampler is now uniform at any tolerance, which also fixes tight
  tolerances for the boolean's curved edges.
- The prism/loft volume assertions are `1e-6` relative at a `1e-7` assembly
  tolerance; the spec's `1e-9` figure stays aspirational until the volume
  integrator stops paying a fixed `4^6` panel cost per wall triangle.
- Tessellation and mass properties of spline-bounded solids were the next
  consumer gap; M4d-4.5 closed it with the shared chord sampler and ring
  snapping, so a spline-bounded prism now tessellates watertight and measures
  within `1e-7` of `detail::curved_solid_volume`.
- M4d-5a closed the first boolean gap: such a prism now intersects a plane box,
  measures within `7e-7` relative of the closed form (`bench_m4d5`: boolean
  `2,869.749 / 3,098.937 / 3,447.730` ms, volume
  `1,680.507 / 1,787.143 / 1,877.014` ms on six faces and twelve edges), and the
  cut curve survives as one degree-one NURBS edge shared by both fragments.
- After M4d-5e the boolean stores the operand's own pcurve on every coedge its
  cut never touched (`pcurve_spans`, see Assembly), so keeping an operand face
  no longer re-samples its boundary: the cone/prism difference and union volume
  identities hold at `1e-9` relative where they missed by `6.4e-6`, and a direct
  cross-body check asserts the kept pcurves are the operand's point for point.
