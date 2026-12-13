# M4d-5b Task 4 — shared-boundary normalisation plan (2026-12-02)

Status: drafted after three failed attempts at healing fragments after the split.
Branch: `sdd/m4d5b` at `b3dbcc1`. Nothing in this plan is implemented yet.

## Problem

The NURBS prism x cylinder intersection assembles no further than
`boolean_solid_curved: result touches itself along an edge`. The single unpaired
edge is a straight (`nurbs=0`) 0.024-long segment at z = 2.4 on the cylinder's
top rim, with one endpoint exactly on the rim circle and the other 8.7e-6 inside
it. Face dump before assembly:

```
face=0 loops=1 points=44 arcs=0  curves=2     # cylinder top disk: chord points only
face=1 loops=1 points=21 arcs=20 curves=1     # lateral wall: one small arc span per chord
face=2 loops=1 points=21 arcs=20 curves=1
face=3 loops=1 points=30 arcs=28 curves=1
face=4 loops=1 points=14 arcs=12 curves=1
```

So one shared circle is represented as chords on one side and as a chain of small
exact arc spans on the other. The vertices no longer correspond and the edge is
used once.

## What the current implementation does (read this before coding)

1. `split_face_curved` (`include/geom/brep/trim_face.hpp:2132`) starts from
   `face_loops_uv(brep, face, tolerance)`: every face boundary is sampled from its
   own pcurves at the face tolerance (a `CircleCurve3` edge therefore arrives as
   `kFaceUvSegments`-class chord points, not as an arc).
2. The cut polylines are clipped in uv (`curved_boolean_clip_pair`) and pushed as
   `FaceCut` records; `split_face_curved` arranges them with the sampled boundary
   and emits `CurvedFragment{loops, loops_uv, reversed, arc_spans}`. Fragments
   never carry arcs at this stage.
3. `split_solid_heal_fragment` (`include/geom/brep/split_solid.hpp:331`) then
   replaces runs of loop points that lie on one of `heal_circles` with a single
   `CurvedArcSpan` (endpoints only).
4. `split_solid_heal_fragment_curves` does the same for `curve_spans` with the
   traced NURBS chains.
5. `assemble_curved_solid` requires both faces of an edge to share a vertex pair
   and the same span kind (`arc` or `curve`), so a healed side and an unhealed
   side of the same circle cannot weld.

`heal_circles` comes from the analytic cut record (`pair_circles`) plus the cones'
base circles. A face's own circular boundary is not in that set, and adding it
(attempt 3) did not change the failure, so the matching inside the healing step
is the next thing to inspect.

## Hypotheses, in order of cheapness

H1 (cheap): the disk's circular boundary is split into several runs by the cut
arrangement, so `split_solid_heal_fragment` finds runs whose endpoints are not the
circle's own domain ends and refuses them. Instrument the heal loop to print, per
circle and per loop, the run start/end distance to the circle and whether a span
was engaged.

H2: the disk fragment's circle run contains points that also belong to a cut
chain, so the curve healing claims them first and the arc healing then fails.

H3: the lateral wall's 20 small arc spans come from a run that is engaged one
chord at a time because `split_solid_heal_loop` only merges adjacent points while
they stay within the circle slack; the 20 spans are individually valid but they
should be one run. (The assembler may accept a run of adjacent spans; verify.)

## Plan

Step 1 (measurement, no production change). Add a temporary diagnostic to
`split_solid_heal_loop` / `split_solid_heal_fragment` printing per loop:
`loop points`, number of engaged spans, per-circle matched run length or the
distance that rejected the run. Reproduce with
`%TEMP%\geom_probe_m4d5b\probe.exe 1e-5 cylinder nurbs`. Keep the print behind a
`#if 0` or revert it before committing.

Step 2 (decision). Based on Step 1:
- If runs are rejected by endpoint distance -> fix the run acceptance to accept a
  partial run whose endpoints are within `slack` of the circle (mirrors the
  degree-1 curve trimming already used for chains).
- If the curve healing claims the points first -> heal circles before curves, or
  skip curve healing for runs that lie on a heal circle.
- If spans are individually fine but 20 of them -> merge adjacent same-circle
  spans into one run in `split_solid_heal_fragment`.

Step 3 (normalisation, if healing cannot be made symmetric). Replace the
"heal after split" approach for this case with boundary normalisation before
splitting: in `curved_boolean_face_info` / `curved_boolean_cut_chains`, resample
every circular boundary at the same angular step on both faces (the same step
`curved_boolean_mesh_ring` already uses for the classification mesh), so both
fragments receive bit-identical rim vertices and no healing is needed.

Step 4 (verify). `nurbs cylinder boolean:*` must reach 9/9; `nurbs boolean:*`
stays 8/62; `brep: boolean_solid_curved defers*` stays green. Then Task 5-7
(crossings if still needed, sliver policy, bench/docs/Release gate).

## Non-goals

- No new public API, no change to the analytic (torus/cone/sphere) paths beyond
  what the shared helpers already do.
- No lattice-based 1e-3 volume target: identity checks plus a coarse lattice stay
  as written in `tests/unit/boolean_nurbs_cylinder_test.cpp`.
## Step 3 detail — approach A (chosen 2026-12-02)

Goal: both faces of a shared circular boundary receive the same 3D rim points
before the split, so welding never depends on healing.

Facts found while reading:

- `FaceUvLoop` already carries `arcs` (`std::vector<std::optional<FaceUvArcRef>>`),
  so `face_loops_uv` knows which loop edges are exact circles;
  `curved_boolean_mesh_ring` re-samples those arcs with `curved_boolean_arc_chords`
  at the classification deflection.
- `split_face_curved` calls `face_loops_uv` internally and rebuilds the boundary
  as chord points, losing the arc provenance for the fragment loops.
- `split_solid_heal_loop` only folds a run whose sweep is close to half a circle
  (`if (std::abs(sweep) < kSplitSolidPi - angle_tolerance) return;`), so a rim
  cut into short arcs is never re-engaged.

Implementation checklist:

1. Add `curved_boolean_rim_samples(const CircleCurve3&, double deflection)`
   next to `curved_boolean_arc_chords`: start angle from the edge's stored
   parameter domain, fixed angular step
   `step = 2 * acos(max(-1.0, 1.0 - deflection / radius))`, clamped to
   `[2 * pi / 4096, pi / 8]`, with the exact endpoint appended.
2. In `curved_boolean_face_info` (or a wrapper used only by the boolean), replace
   each loop segment that has an arc reference with those samples, keeping the
   first vertex fixed and dropping the last if it duplicates the next loop point.
   Do it for both operands with the same deflection so identical circles produce
   identical point lists.
3. Feed those loops to `split_face_curved` instead of letting it re-sample
   (`split_face_curved` would need an overload taking pre-sampled loops, or a
   flag that makes it call the same helper).
4. Drop the now-redundant circle healing for these loops (keep it for analytic
   paths that do not go through `split_face_curved`).
5. Verify: `nurbs cylinder boolean:*` 9/9, `nurbs boolean:*` 8/62,
   `brep: boolean_solid_curved defers*` green, then the analytic torus/cone
   subsets (`curved boolean: torus*`) unchanged.