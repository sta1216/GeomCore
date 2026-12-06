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

## Tasks

1. **RED test.** In `tests/unit/boolean_nurbs_cone_test.cpp` restore the two
   identity thresholds from `1e-5` to `1e-9` (the assertions at the difference
   and union cases). Run `--test-case="nurbs cone boolean:*"` and record the
   failing values (`6.3873e-06` / `6.35465e-06` today). Also add a direct
   cross-body check to `tests/unit/brep_boolean_curved_test.cpp`: after a
   `boolean_solid_curved` on a prism, every coedge of the result whose edge is
   not a cut edge must carry a pcurve whose point list equals the operand's
   pcurve for the corresponding coedge (shape + point count + endpoints).
2. **Adoption.** Thread the operand pcurve through the candidate payload
   (`CurvedBooleanFace`/`CurvedAssembledFace`) so `assemble_curved_solid` can
   reuse it instead of calling `assemble_curved_sample_curve`, for coedges whose
   edge is not a cut edge; for cut edges keep the current sampled pcurve but
   sample it with the *same* tolerance on both sides (drop the `/8` special
   case, or apply it symmetrically). Re-run task 1.
3. **Lanes.** `nurbs cone boolean:*`, `nurbs cylinder boolean:*`,
   `trimmed tessellation:*`, `*boolean_solid_curved*` must all pass. If a lane
   regresses because a plane's cap pcurve is now coarser, adopt its pcurve too
   (it is an operand face as well).
4. **Gate and docs.** Full Release suite (expect 1329 cases). Ledger entry,
   design/plan note, and a one-paragraph entry in
   `docs/adr/0048-nurbs-section-boundaries.md` describing pcurve sharing.

## Out of scope

The trimmed-face mesher (M4d-5c Ruling D2) and the `1e-4` window (D4).
