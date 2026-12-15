# M4h - Closed cut chains on NURBS faces

Status: implemented; verified.

Branch: `sdd/m4h-closed-nurbs-cut-chains`. Ledger: `.superpowers/sdd/2026-12-14-closed-nurbs-cut-chain/progress.md`.

## Problem

M4g let a closed cut chain live on a planar or analytic face by refusing it only
when the chain belongs to a NURBS face. That still leaves the natural curved-wall
case unhandled:

```
boolean_solid_curved(NURBS prism, radial cylinder through its wall, difference)
  -> unsupported: boolean_solid_curved: closed NURBS cut chains are not supported yet
```

The refusal was safe because a closed chain has no distinguishable endpoints.
The driver's curve payload was built for an open chain, whose two ends can be
anchored to two welded vertices and whose direction is readable from them. A
closed intersection loop lies on a NURBS face (an island or a loop around a
periodic partner's seam), so the `pair_circles` shortcut never produces a circle
for it and the only possible payload is a **closed degree-1 NURBS curve whose
first and last points are the same seam point**. Everything downstream assumed
open payloads: healing only folded a contiguous in-curve run, the assembler
dropped `v0 == v1` non-arc pieces, slots were keyed only by endpoints, and the
payload unifier required equal degrees, equal control counts and opposite
endpoints.

## Evidence

Probe `C:\Users\Vince\AppData\Local\Temp\geom_probe_m4h\`: a NURBS prism
(radius 1, height 2, closed rational
circle section) minus a radial cylinder (radius 0.2, height 4 along the
diameter at 45 degrees and z = 1) crosses the prism's NURBS walls twice. Before
the change it stops at the refusal. The work split into four failures, each
found after fixing the previous one:

1. the refusal in `boolean_solid_curved` (both faces);
2. a pair of closed chain payloads on a NURBS wall and the periodic cylinder
   wall whose control counts differ, so `unify_cut_curves` never recognized
   them as the same curve;
3. `split_face_curved` produces a closed loop lying wholly on the closed chain,
   but `split_solid_heal_fragment_curves` only folds an open run and its
   `first == last` open-curve logic cannot represent the whole loop;
4. after healing produced complete spans, `assemble_curved` dropped the closed
   piece (`v0 == v1`) and, once kept, could not tell the two uses apart or
   orient `use.reversed` without endpoints.

Two concrete numerical facts drove the thresholds:

* The seam projected on a NURBS chart differs from the periodic partner's
  interpolation by about `5.03e-6` for a tolerance of `1e-5`, while the old
  rebase limit `1e-6 * start_scale` is `2.4e-6`. The weld slack the assembler
  already allows between the two copies is `64 * tolerance = 6.4e-4`.
* The two degree-1 payloads are straight chords in their own face's chart.
  On a curved patch the copies of the same chain sag apart by the chord's
  curvature error (measured `4.16e-3` on the radial probe with `32`
  subdivisions per chain segment), not by a multiple of the tolerance. The
  complementary arc of the same closed intersection differs by ~`0.8`, so a
  geometric slack of 2% of the curve's bounding-box diagonal pairs the copies
  and still rejects the other arc.

## Design

D1. **Drop the refusal.** `boolean_solid_curved` no longer refuses a closed
chain because its face surface is `NurbsSurface`. The payload gate becomes
`nurbs_chains && (!closed || this_nurbs || other_nurbs)`: a closed chain on a
NURBS face builds a degree-1 payload, and a closed chain on the analytic partner
of a NURBS face builds one too so both sides of the shared edge carry the same
curve and their seam vertices weld. Analytic/analytic closed chains keep their
exact circle healing (M4g's `nurbs_chains && !closed` behavior is preserved).

D2. **Seam slack for NURBS rebasing.** `curved_boolean_rebase_closed_chain`
accepts a projected seam within `max(1e-6 * start_scale, 64 * tolerance)` of the
periodic side's start point. This is the same weld slack the assembly already
applies to the two copies, replacing a rounding allowance only analytic pairs
can meet.

D3. **Closed-cut healing.** `split_solid_heal_fragment_curves` dispatches a
source curve whose ends coincide to `split_solid_heal_closed_curve`. For each
loop:
* points within `max(8 * tolerance, 1e-12)` of the curve are "on" it;
* a loop wholly on the curve with no existing span/arc is assigned the same
  oriented curve on **every** segment, with the orientation decided by the
  wrapped parameter winding (positive -> source, negative -> reversed);
* a loop that visits the curve on one contiguous run (the periodic partner:
  the ring is cut open at its seam) collapses that run to the curve's two
  coincident endpoints (the seam vertex pair) and records the direction;
* loops that only graze the curve are left alone.

`split_solid_heal_loop`'s circular healing still skips any loop carrying a
curve span, so the analytic lane is untouched. `split_solid_reversed_curve_spans`
also handles a one-segment loop (previously `count < 2` returned empty).

D4. **Payload unification by geometry for closed chains.** Open chains keep the
endpoint/degree/control-count first-match they had before M4h. Adopting a
geometric match for an open shared-endpoint cut changed the existing cone
behavior: both faces' arch cuts were replaced by the other side's dense NURBS
curve and collapsed, which altered the cone's tessellation and tolerance window.
Closed chains have no distinguishable endpoints, so `curved_boolean_unify_cut_curves`
matches them geometrically: the candidate must be closed and start at the
target's seam point; the two whole curves are compared with
`split_solid_curve_distance` sampled at up to 256 control points, both
directions, within `max(64 * tolerance, 0.02 * curve bounding-box diagonal)`.
Orientation comes from where a point just past the target's seam falls along the
candidate (`split_solid_curve_fraction >= 0.5` -> reversed). The geometric slack
is relative because the chord sag on a curved chart scales with the curve, not
with the tolerance; the complementary arc of a closed intersection is rejected
by the same test.

D5. **Assembly of closed NURBS edges.** `assemble_curved_split_loop` collapses a
loop whose every segment carries the same closed curve (either orientation) into
one `piece` starting at the loop point nearest the curve's seam point, with
`count == loop size`, `has_nurbs == true`, and the closed curve payload. Step 3c
keeps a closed NURBS piece instead of dropping `v0 == v1`. Step 4:
* closed slots (and closed pieces) are matched by curve equality in either
  orientation, not only by the welded vertex pair;
* two open NURBS pieces sharing an endpoint pair (the two halves of the same
  closed seam loop split on a periodic face) are distinguished by their curves;
  this applies only when the vertex pair carries more than two uses, so a
  single two-use edge whose two faces hand over different curves still joins
  one slot and reports the compatibility error `shared edge curve mismatch`;
* a new slot stores the piece's curve; only an open NURBS slot is re-oriented
  against the welded start vertex.

When both uses share a closed slot, `use.reversed` is decided by whether the
piece's curve equals the slot's reversed curve (and not its forward curve), not
by `v0` (which equals `v1`). Step 6 samples a closed NURBS edge over the whole
curve: `use.reversed` selects the reverse sample order and the pcurve seed is
the loop point at the piece's seam start. A closed edge on a periodic face
therefore keeps its full seam-spanning pcurve; a closed edge on a non-periodic
NURBS wall is a loop with one seam vertex, identical on both faces because
`start` is chosen by proximity to the curve's seam point.

D6. **Scope boundary.** This milestone supports closed chains whose 3D geometry
is an intersection loop on NURBS and analytic faces, including the periodic
partner seam vertex. Closed cuts on a periodic face that remain pure islands
are still refused by `trim_face` (`closed cuts on a periodic face are not
supported yet`). This design does not change that refusal.

D7. **Supporting changes required to exercise the result.** A closed NURBS
chain is a dense degree-1 curve (677 controls on the probe fixture), which
exposed three pre-existing cost/pathology hotspots that the M4h acceptance tests
have to survive:
* `curved_boolean_chain_curve` takes the partner face for a closed chain and
  Newton-refines the interior chart samples back onto **both** patches
  (`refine_ssi_point`, accepting a sample only when its residual is within the
  cut tolerance). The loop endpoints stay untouched because they are the exact
  crossings the loops are built on. This keeps the shared edge on the partner
  surface instead of only on the chart it was lifted from.
* `detail::curved_solid_volume` integrates a NURBS face's volume and normal
  contributions with a 16-point tensor Gauss-Legendre rule on the triangle
  mapping (Duffy coordinates) instead of the old uniform grid plus adaptive
  chord-sag refinement. The old path needed 100-260 s for the 7-face probe at
  seven levels; the Gauss rule gives the same 12 significant digits in about
  1-2 s. Cone/torus/sphere closed forms are unchanged. A dense periodic
  `Cylinder3` chart now integrates each uv triangle in closed form (the trace
  of the divergence integrand reduces to the triangle area and boundary
  integrals of `cos u`/`sin u`), because the old uv-edge heuristic would
  otherwise refine millions of panels. This is a formula change, not just a
  quadrature change; the existing curved-volume suite covers it.
* Tessellation of the result (and of any dense trimmed ring):
  planar faces skip interior seeded points (`mesher_edge = -1`) because the ear
  clipper's boundary-only mesh is already exact on a plane; the CDT size gate
  rises from 1024 to 4096 samples; `cdt2` maintains an edge-owner map instead of
  rescanning all triangles per constraint/flip and pre-filters constraint pairs
  by bounding box; `delaunay2` locates each interior point by walking from the
  previous insertion and expands the bad-triangle cavity through an owner map
  instead of rescanning every triangle. These changes only alter work, not
  results; the trimmed-domain, tessellation, and Delaunay/CDT suites guard them.
  The CDT perturbation that resolves cocircular ties can make a very thin
  triangle counter-clockwise in perturbed coordinates while its unperturbed
  vertices are clockwise or collinear. Dropping such a triangle (`orientation
  <= 0`) left holes in the periodic cylinder face's mesh (12 interior single-use
  edges on the probe's difference result). Interior triangles are now kept and
  their winding is restored from the unperturbed coordinates; only ring-only
  rows and ring-only slivers are still dropped, because the boundary fan
  re-expands those chords through the ring samples.

## Tests

`tests/unit/boolean_nurbs_closed_nurbs_chain_test.cpp` (registered in
`tests/CMakeLists.txt`), using the M4g prism fixture (closed rational circle
section, radius 1, height 2) and a radial cylinder cutter (45 degrees,
radius 0.2, height 4, z = 1) whose wall cuts produce closed chains on two NURBS
wall faces and on the periodic cylinder wall:

1. `difference`, `intersection`, `union` each succeed, validate topologically,
   produce a watertight tessellation at deflection `1e-2` (the 1e-3 default
   would make the constrained mesher emit a very large interior mesh on these
   ~1900-point rings; `1e-2` is still far below the cutter radius 0.2), and
   return positive volume;
2. volume identities: `difference + intersection == prism`,
   `union == prism + cylinder - intersection` to relative `1e-9`;
3. `difference` is deterministic across two calls (same face/edge counts and
   volume);
4. both faces of a shared closed edge carry the same closed curve (assembled
   seam vertex), exercised by the union/difference topologies above.

The existing M4g planar closed-chain tests, NURBS boolean suites, trimmed
domain/tessellation suites, and the full suite are run before merge.
