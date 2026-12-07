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
## Update (2026-12-07): where the deferred half actually stands

M4d-7 delivered the mass half and corrected this record:

- The 19.5% mass residual was not a mis-signed piece and not the integration
  step floor. `trimmed_build_ring` unwrapped a loop vertex across the cone's
  collapsed apex row, where the whole-period tie in `trimmed_unwrap_u` rounds the
  wrong way, so the trim ring folded onto the seam sliver: it bounded the
  poke-out patch instead of the cavity wall. `trimmed_collapsed_period_step`
  preserves the step, and the three bodies now weigh `11.943078304435467`,
  `0.75528732779898622` and `12.764081183345537` against the independent
  analytic `11.943115325352016`, `0.755273655030611` and `12.764118205490149`.
- The "non-simple ring" this ADR records for the difference and intersection
  bodies was an artifact of that fold, so the ring-splitting capability is a
  guard rather than the fix. It stays because a genuinely pinched ring can still
  reach the mass path.
- Acceptance is the analytic reference at `1e-4`, with
  `detail::curved_solid_volume` as a `1e-3` cross-check, because the two
  integrators agree only to `5.5e-4` on the small intersection body. The design's
  original `1e-7` mass-vs-curved bound was unreachable in principle.
- The trimmed-face **mesher** is still deferred, and the reason is narrower than
  this ADR states: a constrained-Delaunay mesher now meshes the holed wall and
  the cone chart exactly, but the tessellator hands it a cone-chart ring whose
  collapsed apex row has merged both seam copies, so the ring wraps the chart and
  is not a simple polygon. The refinement-convergence gap remains too. Both are
  scoped in
  `docs/superpowers/specs/2026-12-07-m4d7b-periodic-trim-windows-design.md`.
