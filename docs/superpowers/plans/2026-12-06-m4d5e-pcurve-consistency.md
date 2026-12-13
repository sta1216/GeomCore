# M4d-5e: one pcurve per coedge (implementation plan)

## Why

M4d-5d closed the cone-cut residual (8.11e-05) as an unexplained cross-body term.
The follow-up diagnosis pinned it down: the volume reader consumes the **stored
pcurve** of each coedge (`face_uv.hpp` `FaceUvRun::from_pcurve`), and the boolean
assembler re-samples every pcurve at `tolerance/8` for planar faces and
`tolerance` for curved ones (`assemble_curved.hpp:1147-1150`), while the operand
primitives sample their own pcurves at the creation tolerance. The same untrimmed
operand face therefore carries two different polygons in two bodies, and the
chord-area bias (8.11e-05 on the teardrop cap) never cancels in
`V(diff) + V(inter) = V(prism)`.

Densifying instead of sharing is a dead end: at `tolerance/1000` the probe did
not finish in 15 minutes.

## Goal

For every coedge that is not a cut edge, the result bodies store the operand's
exact pcurve (same points, same order); for cut edges, both bodies of the cut
store the same pcurve parameterisation. Acceptance: the cone identities go back
to `1e-9`, and the cylinder/plane lanes keep their current thresholds.

## Task 0: entry checks (done at planning time)

Per `docs/superpowers/checklists/milestone-entry.md`.

**Gate 1 - refusal surface** (path in `include/geom/brep/` unless noted):

| site | condition | fate |
|---|---|---|
| `boolean_solid_curved.hpp:2216-2218` | cone cutter deferred | removed in M4d-5c |
| `boolean_solid_curved.hpp:2197-2200` | operand must be plane/cylinder | widened in M4d-5c |
| `boolean_solid_curved.hpp:2718-2722` | cone operand needs an all-plane partner | widened in M4d-5c (message kept) |
| `boolean_solid_curved.hpp:2912` | pre-check refuses a flipped cut fragment | Cone3 skipped since M4d-5c; untouched here |
| `boolean_solid_curved.hpp:3311-3333` | harvest has no flip rule for the kind | Cone3 added in M4d-5c; untouched here |
| `boolean_solid_curved.hpp:3463-3476` | welder refuses a non-manifold trace | keep; D4 window stays `{1e-5}` |
| `tessellate.hpp:2284-2297` | non-rectilinear trim | keep; ADR-0027, D2 deferred |
| `split_solid.hpp:452` | heal adopts a source curve only when the run covers it | keep; adoption here does not rely on it |
| `assemble_curved.hpp:1147-1150` | pcurve resampled at `tolerance/8` (plane) / `tolerance` (curved) | **target of this milestone** |

**Gate 2 - acceptance feasibility.**

- "identities 1e-9" is proven only if both bodies store the same point list for
  every non-cut coedge. Measured floor today: `6.39e-06` relative / `8.11e-05`
  absolute, produced by the two different polygons of one untouched cap; equal
  point lists differ only by summation order (1e-15 scale). The cross-body test
  is the proof, Task 2 makes it pass. If a residual survives Task 2, the
  escalation is sharing the cut-edge pcurve too (Task 2's second half) and the
  ledger records the new floor.
- "lanes keep their thresholds" is measured green today; the one regression risk
  is dropping the plane `/8` rule, covered by Task 3's cap adoption.
- Out of scope: the cut-edge trace sag (`6.4e-03` at `tolerance`), which is why
  the cut-edge identity stays at `1e-5`.

**Gate 3 - ADR triggers.** ADR-0027 (trimmed tessellation) has a live trigger
since M4d-5c; this milestone does not change the mesher, only the pcurve
payload, so the ADR gains the sharing note in Task 4. ADR-0033/0036 (trimmed
holes, cone sag) are unaffected: the tessellator is untouched.

**Gate 4 - representation contract.**

- Authoritative quantity: the stored pcurve polygon of a coedge
  (`face_uv.hpp` `FaceUvRun::from_pcurve`); the volume reader integrates it and
  the boundary NURBS curve is only the payload source.
- Invariants that depend on it: every volume identity
  (`V(diff)+V(inter)=V(prism)`, `V(union)=V(prism)+V(cone)-V(inter)`) and any
  mass-property comparison across bodies.
- Rule: an untouched operand coedge must carry the operand's exact point list
  into both results; re-sampling at any tolerance is a different polygon and a
  different number.

## Tasks

### Task 1: RED test

In `tests/unit/boolean_nurbs_cone_test.cpp` restore the two
identity thresholds from `1e-5` to `1e-9` (the assertions at the difference
and union cases). Run `--test-case="nurbs cone boolean:*"` and record the
failing values (`6.3873e-06` / `6.35465e-06` today). Also add a direct
cross-body check to `tests/unit/brep_boolean_curved_test.cpp`: after a
`boolean_solid_curved` on a prism, every coedge of the result whose edge is
not a cut edge must carry a pcurve whose point list equals the operand's
pcurve for the corresponding coedge (shape + point count + endpoints).

### Task 2: Adoption

Thread the operand pcurve through the candidate payload
(`CurvedBooleanFace`/`CurvedAssembledFace`) so `assemble_curved_solid` can
reuse it instead of calling `assemble_curved_sample_curve`, for coedges whose
edge is not a cut edge; for cut edges keep the current sampled pcurve but
sample it with the *same* tolerance on both sides (drop the `/8` special
case, or apply it symmetrically). Re-run task 1.

### Task 3: Lanes

`nurbs cone boolean:*`, `nurbs cylinder boolean:*`,
`trimmed tessellation:*`, `*boolean_solid_curved*` must all pass. If a lane
regresses because a plane's cap pcurve is now coarser, adopt its pcurve too
(it is an operand face as well).

### Task 4: Gate and docs

Full Release suite (expect 1329 cases). Ledger entry,
design/plan note, and a one-paragraph entry in
`docs/adr/0048-nurbs-section-boundaries.md` describing pcurve sharing.

## Out of scope

The trimmed-face mesher (M4d-5c Ruling D2) and the `1e-4` window (D4).

## Design note (as built)

`CurvedAssembledFace` gained `pcurve_spans` (one optional uv polyline per ring
segment, in the face chart, walked the way the loop traverses the segment).
`harvest` fills it with `detail::curved_boolean_adopt_pcurves`, which reads the
source coedge's stored pcurve back through `face_uv_coedge_run` and matches a
fragment segment to the one coedge of that face whose edge geometry agrees (a
reversed span curve included) and whose run ends are the segment's own corners.
The three `curved_boolean_reverse_rings` sites and
`split_solid_canonicalize_all_arc_loop` carry the spans through winding
normalization, flips and canonical rotation; a flipped plane re-projects them
into its new frame with the same periodic-u roll as the ring uv. Step 6 writes
the stored points as the coedge pcurve verbatim when both welded ends evaluate
onto the piece's vertices (slack `8 * tolerance`) and samples otherwise, so cut
pieces and carved sub-runs keep their current parameterisation.

The observable reason the naive fix could not work is the boolean's own assembly
tolerance: it assembles at `weld = max(64 * tolerance, 1e-9 * scale)` after the
`1e-5` pass stops on NURBS chains, so an un-adopted wall came out at 33/34 points
against the operand's 257/263 while the plane lanes sampled at `tolerance / 8`.
Adoption makes the two bodies share the operand's polygon regardless of the
assembly tolerance, which is what the `1e-9` identities need.