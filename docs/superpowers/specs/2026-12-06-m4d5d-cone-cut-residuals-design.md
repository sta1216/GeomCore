# M4d-5d - Cone-cut residuals: trace refinement, general trimmed tessellation, 1e-4 window

Status: accepted 2026-12-06. Predecessor: `docs/superpowers/specs/2026-12-05-m4d5c-curved-cutter-completion-design.md` (M4d-5c plan A landed the cone cutter with three recorded deviations).

## Context

M4d-5c plan A admitted the whole-cone cutter (`f5252db`) and left three deviations, each with a `Ruling:` in `.superpowers/sdd/m4d5c-curved-cutter-completion/progress.md`:

1. watertight tessellation of cone-cut results is refused (`tessellate: trimmed curved face boundary/hole boundary is not rectilinear`), so the M4d-5c acceptance line "watertight tessellation" is unmet;
2. the cut identity is `6.4e-06` relative and the union identity `8.1e-05`, against the milestone's `1e-9` standard;
3. the cone window is `{1e-5}`; at `1e-4` all three operations are refused with `boolean_solid_curved: result touches itself along an edge`.

This design closes those three gaps. Order matters: the identity and the window are likely the same root cause (the traced curve's chordal sampling), and the mesher needs the same trace quality to produce conforming meshes, so the diagnostic and trace work come first.

## Evidence gathered before this design

- Fixture: teardrop prism height 3 (volume `12.698387692913`, `1.6e-09` from analytic when rebuilt at `1e-7`), cone `make_cone({-0.4,-0.4,0.6},{0,0,1},0.7,1.6,1e-9)` (volume `0.82100288013813261` analytic). At `1e-5`: `V_inter = 0.75568732159469465`, `V_diff = 11.942619262932775`, `V_union = 12.763622142550378`; the cut gap `V_prism - V_diff - V_inter = 8.110891e-05` (absolute, `6.3873e-06` relative) and the union gap is the same `8.11e-05`, i.e. one shared error term.
- The gap is insensitive to the prism's own sampling (fine `1e-7` prism: `6.45e-06`) and to the harvest/flip path; H2 was verified in M4d-5c (SSI is fine, the refusals were gates). The cylinder lane reaches `2.05e-12` on the same code.
- Mechanism: `curved_boolean_chain_curve` (`include/geom/brep/boolean_solid_curved.hpp:1721-1764`) samples each traced segment 32 times **in the face's chart** and emits the samples as a degree-1 polyline. The samples sit on the face, but they lie on the uv chord between two traced points, which is not the intersection trace: the polyline's deviation from the trace is the traced chord sag, and the volume reader integrates that polygon. The cylinder escapes because its vertical trace is a straight line in 3D (zero sag).
- Mesher: the generic trimmed-domain path (prototyped and reverted in M4d-5c) does not converge because `tessellate_refine_trimmed_edges` splits at the chord midpoint's uv and re-projects; on curved charts the inserted vertex is not the chord-midpoint image, so the sag does not shrink (measured: sag `1.96e-03` repeated for 48,320 splits around the teardrop cusp).

## Decisions

- **D1 - trace refinement keyed to the volume tolerance.** Refine each traced segment by projecting its midpoint onto the intersection trace (solving both operand surfaces, not one chart) until the 3D chord sag is below a bound tied to the volume tolerance (start: `1e-9`; the bound is a parameter, not a constant), then emit the polyline. The `32x` uv subdivision becomes unnecessary and is removed or kept only as a safety for degenerate charts. If the diagnostic shows the gap is not trace-sag scaling, stop and re-plan before writing this.
- **D2 - per-vertex uv in the trimmed mesher.** Refined vertices carry the uv they were projected from; a split inserts the surface point at the *chord midpoint's uv* (or at the uv of the midpoint's trace projection) and keeps both triangles' uv. The generic path pre-subdivides the uv domain when the ear-clipped start triangulation is too coarse, instead of relying on boundary edge splits. Keep the `0.9*deflection` sag contract, the 2M triangle cap, and the rectilinear fast path bit-for-bit.
- **D3 - window diagnosis before width change.** The `1e-4` refusal is the assembler's self-contact check. If D1 makes `1e-4` work, widen the sweep to `{1e-4, 1e-5}`; if not, diagnose the check's threshold against the cone chart's scale and either fix it or record the narrowed window in ADR-0048 and the driver comment (no silent change).
- **D4 - acceptance after this milestone.** Cone lane: `watertight(mesh_of(...))` on all three results, `|mesh_volume - curved_solid_volume| <= 2*deflection*V`, cut and union identities at `1e-5` relative (lowered from `1e-9` on 2026-12-06: D1's stop rule fired - the gap does not scale with trace density or with the reader tolerance, so the residual is the fragment ring construction at the cone chart's seam, not the trace; the `1e-9` target moves to the seam work recorded in the ledger), `1e-5` in the sweep (and `1e-4` if D3 allows). The M4d-5c pins on the tessellation refusal are deleted, not weakened; the identity pins stay at their measured floor with the comment that points at the seam residual.

## Error table additions

None. D1/D2 change sampling and refinement, not the refusal contract; D3 either removes a refusal (self-contact) or records the window in the docs.

## Tests

- Task 1 (diagnostic, no committed test): probe the gap's scaling law across boolean tolerances `{1e-5, 2e-6, 1e-6}` and across two trace-sampling densities; record the law in the ledger and stop if D1's premise fails.
- Task 2: `tests/unit/boolean_nurbs_cone_test.cpp` identity assertions tightened from `1e-5` to `1e-9` (RED first: today's `6.39e-06` fails), plus a guard that the cut curve payload stays under a point budget.
- Task 3: `tests/unit/tessellate_trimmed_test.cpp` regains the positive slanted-trim case (watertight, vertices on the cylinder within `1e-6`, mesh volume within `2*deflection*exact`); the cone lane's "intersects" case replaces the tessellation-refusal pin with `watertight` + mesh-volume agreement.
- Task 4: cone sweep gains `1e-4` if D3 lands; the bench doc numbers refresh; the ledger records the outcome either way.

## Bench

`bench/bench_m4d5.cpp`'s cone row must keep its shape and stay deterministic; numbers are re-measured in Task 4 and appended to `docs/benchmarks/m4d5-nurbs-booleans.md`.

## Non-goals

Sphere/torus cutters, closed cut chains, NURBS x NURBS, smooth (degree >= 2) cut-curve fitting, coincident faces, any change to the volume quadrature itself (only its input sampling), and any general mesher rework beyond the trimmed-face path.

## Risks

- D1's premise may be wrong: if the gap does not scale with the trace sampling, the residual sits in the uv projection or the volume reader, and Task 1 must find it before D2 work starts.
- Trace refinement costs `log2(sag_old/sag_new)` projection rounds per segment; the cone lane and bench slow down. Budget: keep the cone lane under ~3 minutes and the bench cone row under ~10 seconds per sample, measured in Task 2.
- The mesher change touches a code path shared with plane and cylinder cuts (the rectilinear fast path must stay identical); the cylinder and plane lanes are the regression guard.
- Carrying uv through `tessellate_split_periodic_ring` may not be enough for a seam-crossing patch; if so, re-project the ring vertices once (as today) and carry uv only for interior splits.

## Verification

- Release gate: full suite green on `build-rel` (all 1,329 cases plus the new positive tessellation case), `0 failed`.
- Cone lane: identities `<= 1e-9`, `watertight` on all three results, sweep includes `1e-4` or the narrowed window is documented.
- Bench: three rows, cone numbers recorded; ledger handoff with the numbers for M4d-5d.