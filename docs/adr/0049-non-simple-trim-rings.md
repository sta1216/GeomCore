# ADR 0049 - Non-simple trim rings from knife-edge contacts

Status: accepted as a limitation (M4d-6, 2026-12-06)

Date: 2026-12-06

Related: [ADR-0034](0034-cone-chart-open-cuts.md),
[ADR-0027](0027-trimmed-tessellation.md),
[spec](../superpowers/specs/2026-12-06-m4d7-non-simple-trim-rings-design.md),
[plan](../superpowers/plans/2026-12-06-m4d6-trimmed-mesher.md).

## Context

M4d-6 set out to mesh and weigh trimmed curved faces so that the cone lane
(a NURBS prism cut by a whole cone) could be measured by `mass_properties` as
well as by `detail::curved_solid_volume`. The plan's acceptance fixture is the
teardrop prism minus/intersect/union the whole cone, with the identities

    prism - cone = 11.877385624139596
    prism cap  + cone = 0.82100287935623406

The milestone shipped three things that work: pinched-ring normalisation,
a monotone-decomposition triangulator with constrained flips, and a relaxed
`mass_add_trimmed_face` gate. With those, the prism, the cone and the *union*
weigh correctly (`12.698388503495968`, `0.82100287935623406`,
`12.764081183345823`), and the full Release suite stays green.

The difference and intersection bodies still refuse:
`triangulate_trimmed_domain: triangulation failed` on one `Cone3` face whose
lateral surface is genuinely trimmed (the cone pokes out of the teardrop wall at
the bottom, so the face is not the canonical half-chart cone).

## Decision

Record the blocker as a limitation of the current trim-ring representation, not
as a triangulator defect, and defer the fix to a milestone of its own
(M4d-7, spec `2026-12-06-m4d7-non-simple-trim-rings-design.md`).

Evidence: the face's single ring has 364 points spanning one u period
(`-3.641443 .. 2.598469`, i.e. 6.24 of `2*pi`) and `v = 0 .. 1.6` (apex), with a
zero-width spike at `u = 0`. Lifting the ring into the universal cover, dropping
the spike and collinear run points leaves 22 points. A crossing count over those
22 points finds exactly **one** proper crossing: edge 1, the cut curve's rising
start `(-1.027673, 0) -> (-1.052914, 0.026211)`, crosses edge 21, the ring's
closing edge `(-3.641443, 0.044500) -> (2.598469, 0)`. The closing edge passes
`1.5e-4` below the cut curve's second vertex and `2.6e-2` above the first base
vertex: the base run and the cut curve overlap along a zero-width sliver. That
is a tangency - the cone touching the prism wall - not a sampling error.

All three triangulation entries fail on that polygon: `triangulate_trimmed_domain`
(`code 1`), `triangulate_polygon2` (no value), and
`detail::triangulate_polygon2_monotone` (no value). Cleaning, re-winding,
periodic splitting and "chart band minus excluded patch" were each implemented
and each still needs a simple polygon; the band quadrature computes the exact
band and the exact excluded region, but the excluded region's polygon is the
non-simple one.

## Refusal matrix (unchanged rows only)

| input | result |
| --- | --- |
| rectilinear trimmed ring (any deflection) | meshes and weighs as before |
| non-rectilinear trimmed ring, simple | meshes via the monotone kernel; mass via parametric quadrature |
| non-rectilinear trimmed ring, pinched (self-touching at a vertex) | normalised by `trimmed_pinch_pieces`, then meshes/weighs |
| trimmed ring that overlaps itself along a knife-edge (this ADR) | `triangulate_trimmed_domain: triangulation failed` for mass; mesh refinement exhausts its budget |
| cone / cylinder face whose stored loop is the canonical full chart | analytic grid path, untouched |

## Consequences

- The cone-lane mass identities for the difference and intersection bodies are
  **not** delivered by M4d-6. The union identity is.
- `mass_properties` no longer refuses a curved ring outright; a simple curved
  ring is integrated as sampled, so the refusal surfaces only when the ring is
  genuinely non-simple. This is a behavioural improvement independent of the
  deferred work.
- The trimmed-face mesher keeps its own separate gap: even a simple holed wall
  face fans from one corner, and sag refinement cannot converge on a fan
  (three strategies measured: LIFO queue, priority queue, per-triangle centroid;
  the last one still exhausted a 1,000,000-split budget at deflection `1e-3`).
  The mesh path needs a structured/clipped grid or constrained-Delaunay
  refinement, tracked separately from this limitation.
- Anything that later separates the two boundary branches at a tangency
  (splitting the ring along the contact, a chart band with an explicit hole per
  branch, or a boundary-first arrangement) must keep the M4d-5e pcurve
  invariants: both bodies of a cut edge keep one shared parameterisation.
