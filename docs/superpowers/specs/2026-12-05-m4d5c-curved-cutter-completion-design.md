# M4d-5c - Curved cutters beyond the cylinder: cone, sphere, torus, closed cut chains, NURBS pairs

Status: draft (design review)
Date: 2026-12-05
Scope: the remainder of milestone M4d-5. M4d-5b shipped the cylinder cutter;
this milestone admits cone, sphere and torus cutters against a NURBS-walled
operand, closed cut chains, and NURBS-by-NURBS operand pairs. Smooth (degree >= 2)
cut-curve fitting stays out of scope.

## Context

M4d-5b's driver refuses everything except a plane or cylinder partner when either
operand is NURBS-walled. The refusals are explicit and already name this
milestone (`include/geom/brep/boolean_solid_curved.hpp`):

- `:2217` `boolean_solid_curved: cone cutters are deferred to M4d-5c`
- `:2223` `boolean_solid_curved: sphere cutters are deferred to M4d-5c`
- `:2224` `boolean_solid_curved: torus cutters are deferred to M4d-5c`
- `:2693` `boolean_solid_curved: NURBS operands need a plane or cylinder operand`
- `:3091-3096` and `:3119-3124` `boolean_solid_curved: closed NURBS cut chains are
  not supported yet`

The gate is operand-level (`:2682-2697`), so even a disjoint NURBS/cone boolean is
refused, and the supported tolerance window is `{1e-4, 1e-5}` (`:2660-2666`).

## Evidence gathered before this design

All measured on `sdd/m4d5b` at `1c3d8cc`, plus a read-only map of the driver.

1. **The surfaces and builders already exist.** `SurfaceGeometry` is
   `std::variant<Plane3, Cylinder3, Cone3, Sphere3, Torus3, NurbsSurface>`
   (`include/geom/brep/topology.hpp:113`), and `make_cone` / `make_sphere` /
   `make_torus` are in `include/geom/brep/primitives.hpp` (`make_cone` at `:343`).
   `curved_boolean_surface_gate` (`:179-195`) already accepts all three: only the
   *pairing* is refused, not the surface.
2. **The SSI layer is carrier-aware, not cylinder-only.**
   `detail/ssi_solver.hpp` has analytic carriers for cone (`:1321-1338`, signed
   distance `:1371-1377`), torus (`:1340-1346`, `:1378`) and sphere
   (`:1302-1308`, `:1365-1366`), and the pair loop calls the generic
   `ssi(patch_a, patch_b, ssi_options)` (`boolean_solid_curved.hpp:2981`) whose
   driver is documented as tessellate -> triangle-pair segments -> Newton seeds ->
   trace (`include/geom/brep/ssi.hpp:3-11`, `trace_ssi_curves` at
   `detail/ssi_solver.hpp:937`). So the SSI step may already work for these
   carriers; this is hypothesis H1 below, and Task 1 of the first plan tests it
   before any code is written.
3. **Fragment orientation rules cover only plane, cylinder, sphere and NURBS.**
   In the harvest (`boolean_solid_curved.hpp:3261-3379`) a sphere or NURBS face
   keeps its chart with `reversed = true`, a plane is re-baked with a negated
   normal, and a cylinder mirrors its `x_axis`; there is no rule for `Cone3` or
   `Torus3`. A cone fragment therefore cannot be assembled correctly even if the
   SSI produces it (H2).
4. **The sphere path fails for a chart reason, not an SSI reason.** M4d-5b's
   design records the sphere failing with `split_face_curved: open cuts on a
   seam-only face`: the sphere's chart is a seam-only cylinder-equivalent
   rectangle, so a cut that does not cross the seam has no charted side to close
   on.
5. **Closed chains have no payload representation.** `curved_boolean_chain_is_closed`
   (`:1708-1719`) detects a chain whose first and last uv points coincide, and the
   refusal comment states the gap exactly: "the payload would need a closed curve
   and a seam vertex that neither operand owns". The periodic machinery that exists
   (`curved_boolean_rebase_closed_chain` `:966`, `curved_boolean_refine_torus_seam`
   `:1062`) re-seams a closed *cut* onto a periodic surface; it does not provide a
   loop payload.
6. **The refusals are pinned by tests** that must flip to positives in this
   milestone: `tests/unit/boolean_nurbs_cylinder_test.cpp:258` (cone),
   `:271` (sphere), `:283` (torus) assert the exact deferred messages;
   `tests/unit/boolean_nurbs_plane_test.cpp:167` pins the sphere deferral, and
   `:180` pins that a plane cutter never closes a cut chain. No test asserts the
   closed-chain refusal message itself (`not found`).

## Root-cause analysis (ordered hypotheses)

H1 (cone, primary): with the pair gate removed, cone x NURBS reaches the SSI and
fails, if at all, in the trace/assembly step (flip rules, H2) rather than in
`ssi()`.

H2 (cone/torus, certain): the harvest has no orientation rule for `Cone3` or
`Torus3`; `CurvedAssembledFace` would be built from a face whose chart normal and
fragment winding disagree, which shows up as a topology or volume failure, not as
a refusal.

H3 (sphere): the seam-only chart is the blocker; a cut that does not reach the
seam has no vertex to close the loop on, so `split_face_curved` refuses before
any assembly happens. The fix is a charted side for the sphere's seam region (a
second chart or a seamless parameterisation), not an SSI fix.

H4 (closed chains): a closed cut has no endpoint, so it cannot become an open
degree-1 NURBS with two owned vertices; it needs a periodic payload plus a seam
vertex that both fragments share. This is an assembler/healer change, independent
of the cutter type.

H5 (torus): the quartic SSI is the hard part; the analytic torus-plane pairs
already work, so the risk is torus x NURBS tracing and the seam rebasing.

H6 (NURBS x NURBS): the largest unknown; the generic `ssi()` claims to cover
arbitrary pairs through tessellation seeding, but nothing in the boolean has been
exercised with two NURBS patches.

## Decisions

D1 - **Split into one plan per subsystem**, in this order: cone cutters, sphere
cutters, closed cut chains, torus cutters, NURBS x NURBS. Each plan produces
working, tested software on its own and may be deferred independently. Why this
order: cone is the nearest neighbour of the shipped cylinder (same machinery, one
missing orientation rule); sphere's failure is already localised to
`split_face_curved`; closed chains unblock every cutter at once and are
cutter-independent; torus and NURBS x NURBS both need SSI work and carry the
highest uncertainty, so they come last.

D2 - **Cone cutters first, and they open with a diagnostic.** Task 1 of the cone
plan removes the pair gate behind a probe, runs all three operations, and records
which layer fails. H2 (missing flip rules) is expected; H1 (SSI failure) would
move the plan's centre of gravity and must be written down before any fix.

D3 - **Each new cutter gets a positive test file**, not only flipped refusals:
`tests/unit/boolean_nurbs_cone_test.cpp`, `..._sphere_test.cpp`,
`..._torus_test.cpp`, each with the three operations, the cut identity, the union
identity, determinism, and the `{1e-4, 1e-5}` sweep, mirroring the cylinder
file. The refusal assertions move to the "boundary of the admitted set" (for
example a cone cutter against a torus-walled operand stays refused until its own
plan).

D4 - **Tolerance window `{1e-4, 1e-5}`** for every new cutter, same as M4d-5b.
A cutter whose coarse tolerance cannot be made to work narrows the window and
records the narrowing in the ADR, exactly as M4d-5b did for its sweep.

D5 - **Closed cut chains keep refusing** until their own plan lands, and that plan
must add the test that pins the refusal (today nothing pins it). The refusal
message stays `boolean_solid_curved: closed NURBS cut chains are not supported yet`
until the loop payload exists, then becomes a positive test.

D6 - **Error-table churn is part of each plan**: the message that names M4d-5c
for that cutter is deleted when its plan lands, and `curved_boolean_operand_is_plane_or_cylinder`
(`:2191-2203`) is renamed/widened with its message (`:2693`) in the same change.

D7 - **Docs per plan**: each plan appends its own section to
`docs/benchmarks/m4d5-nurbs-booleans.md`, updates ADR-0048's limits paragraph,
and adds an architecture paragraph at §8.7 / §16.4, so the docs never claim a
capability earlier than the code has it.

## Error table additions

- `unsupported` `boolean_solid_curved: NURBS operands need a plane, cylinder or
  cone operand` (replaces `:2693` in the cone plan; widened again per plan).
- `unsupported` `boolean_solid_curved: torus cutters are deferred to M3c-3` (the
  pairing keeps the older deferral, which the torus plan resolves).
- `unsupported` `boolean_solid_curved: closed NURBS cut chains are not supported
  yet` (unchanged until the closed-chain plan; then removed).
- `numeric_failure` `boolean_solid_curved: cone cut reaches the apex chart`
  (new, if the diagnostic shows an apex singularity that cannot be charted).

## Tests

Per cutter plan: a new `tests/unit/boolean_nurbs_<cutter>_test.cpp` with
intersection / difference / union, `validate_topology`, watertight tessellation,
the cut identity `V(difference) + V(intersection) = V(operand)` inside `1e-9`
relative (the M4d-5b standard), the union identity, determinism, the tolerance
sweep, and the analytic `cutter x box` exactness case (`pi r^2 h` for the
cylinder; the corresponding closed form for cone/sphere/torus) inside `1e-12`.

The closed-chain plan adds: a positive test with a cut loop that does not touch
any face boundary (a cylinder narrower than the wall, positioned inside it), and
the refusal test that is missing today.

## Bench

`bench/bench_m4d5.cpp` gains one row per admitted cutter (`run_cone_row`,
`run_sphere_row`, `run_torus_row`), built through the existing
`geom_bench_m4d5` target (`CMakeLists.txt:139-141`), using the same five samples
and `measure` / `report` helpers as `run_cylinder_row` (`bench/bench_m4d5.cpp:232`).

## Non-goals

Smooth (degree >= 2) cut-curve fitting; cutter axes tangent to a wall; torus x
torus and NURBS x NURBS "science project" cases beyond the admitted pairs;
coincident-face booleans of any kind; any change to the volume algorithm (M4d-5b
closed it).

## Risks

- H1 may be wrong: the cone x NURBS SSI may need new seed or trace work. The
  cone plan's Task 1 exists precisely to find out before a fix is written.
- The sphere's seam-only chart may not be fixable with a second chart without
  changing the face chart contract (`FaceUvProjection`), which would ripple
  through `face_uv`, `trim_face` and the volume reader. If so, the sphere plan
  must be split further.
- Closed chains interact with the assembler's exact shared-edge pairing; a loop
  payload that the healer cannot match would leave unpaired edges, which is the
  failure mode M4d-5b spent its budget on. The closed-chain plan opens with a
  diagnostic for the same reason.
- Every plan shifts volumes slightly; the guard test added in
  `tests/unit/boolean_nurbs_cylinder_test.cpp:247` (`the prism volume matches the
  profile integral`) exists to catch a regression in the planar sampling that a
  cutter change might cause.

## Verification

Per plan: its own test file green, `nurbs boolean:*` and
`nurbs cylinder boolean:*` stay green, the full Release gate green (today
`1326 / 1326`, `687957` assertions), bench numbers recorded, ADR-0048 +
benchmark doc + architecture sections updated, and a fresh whole-branch review
before the PR. The milestone is complete when all five plans have landed and the
only remaining refusals are the ones in D5 and the non-goals.
