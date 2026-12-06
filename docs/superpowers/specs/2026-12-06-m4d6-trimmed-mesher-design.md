# M4d-6: trimmed curved-face mesher — design

Status: proposed (2026-12-06). Predecessors: M4d-5c (cone cutters accepted),
M4d-5d (deferred this work, design D2), M4d-5e (pcurve adoption, 1e-9 identities).

## Intent

A curved face trimmed by a curved-boolean cut is currently a dead end for every
consumer except `detail::curved_solid_volume`: `tessellate` refuses it with
`tessellate: trimmed curved face boundary is not rectilinear`
(`include/geom/brep/tessellate.hpp:2287`), and `mass_properties` refuses it with
`mass_properties: trimmed curved face boundary is not rectilinear`
(`include/geom/brep/mass_properties.hpp:496`). Both refusals fire before
triangulation, independent of deflection. That means the cone lane (NURBS prism
cut by a whole cone) can only be measured by one kernel, and any mesh consumer —
mass properties, STL/OBJ output, interference checks — cannot see the result at
all.

The goal is to make the *same* trimmed faces the boolean already produces
tessellable and mass-integrable, without changing the boundary, and without
weakening any existing contract.

## Why now

- M4d-5d closed as a conclusion precisely because this mesher was deferred: the
  generic path exhausted its refinement budget and then refused, and the cause
  (fan-shaped initial triangulation) needed a design pass rather than a patch.
- Every later boolean upgrade (sphere and torus cutters, closed cut chains,
  NURBS×NURBS) produces the same kind of trimmed curved face. Building the
  mesher now is on the critical path of all of them.

## Goals

- `tessellate` produces a watertight triangulation of a trimmed curved face whose
  boundary is an arbitrary polyline in (u,v), with the deflection contract intact:
  every triangle's surface point stays within deflection of its chord.
- `mass_properties` integrates the same face over the same uv triangulation,
  keeping its existing parametric quadrature (accuracy is not traded for
  convenience).
- Rectilinear trimmed faces keep their current behaviour and their fast path
  (boundary-aligned strips), bit-identical where they are bit-identical today.
- The kernel is shared: one triangulation of a uv domain serves both consumers.
- Failures stay honest: a domain that cannot be triangulated is an error naming
  the face, never a silently coarse mesh.

## Non-goals

- Making the boolean accept new cutter kinds (sphere, torus, NURBS×NURBS, closed
  chains). Those stay refused by `boolean_solid_curved`; this milestone only
  meshes what it already returns.
- A general "any chart" mesher. Torus re-charts and uv-non-injective parameter
  spaces stay out of scope; a face whose projection is not single-valued keeps
  failing where it fails today.
- Changing the pcurve/assembly story (M4d-5e is the contract).
- Adaptive deflection per face, LOD, or mesh smoothing.

## Anti-goals (these would make the milestone a failure even if it goes green)

- Snapping or quantising a non-rectilinear boundary onto axis-aligned samples to
  reach the strip fast path. It would break the shared boundary with the
  neighbouring face (T-junction, non-manifold edge use) — trading correctness for
  a fast path.
- Loosening the sag check, the refinement budget, or the triangle cap to make the
  fixtures pass.
- Special-casing the teardrop prism or the cone cutter.

## Evidence (spike, 2026-12-06)

Probe: teardrop prism (extrude_curved_profile, height 3.0, tolerance 1e-5) cut by
a whole cone (r 0.7, h 1.6, apex gap 0.6), difference and union, with the two
rectilinear gates bypassed by a throwaway `#define`:

| body | tessellate 1e-3 | 2e-4 | 1e-4 | mass_properties |
|---|---|---|---|---|
| difference | fail, `refinement budget is exhausted`, 756 ms | fail, 826 ms | fail, 757 ms | fail, `triangulation failed`, 8.3 s |
| union | fail, same message, 699 ms | fail, 739 ms | fail, 740 ms | ok, 8.4 s, volume 12.764081183333 |

Second probe, triangulating each result face's uv ring on its own:

- faces 0-6 triangulate (3,508 / 3,508 / 514 / 514+693-hole / 526 / 526 / 1,014
  points).
- face 7 (a reversed NURBS wall, 364 points) fails with
  `triangulate_trimmed_domain: triangulation failed`; that ring contains exactly
  one duplicated vertex (non-adjacent, no zero-length steps).

So the failures are three distinct things, and none of them is "the ear picker
picks a bad first ear":

1. **Weak simplicity.** A ring that touches itself at one vertex (the cut
   terminates exactly on another boundary vertex) is not triangulable as one
   simple polygon. Earcut with exact predicates correctly refuses it.
2. **Refinement convergence.** `tessellate_refine_trimmed_edges`
   (`include/geom/brep/tessellate.hpp:2019`) splits only interior edges whose
   chord sag exceeds `0.9 * deflection` and fails when
   `split_budget = 8 * triangles.size() + 64` is hit (`:2056`). Fan slivers
   produced by the fallback ear clip do not converge under that rule.
3. **Cost.** Ear clipping is O(n²); the union's `mass_properties` already takes
   8.4 s on ~7K boundary points.

## Constraints

- Boundary vertices are fixed by the neighbouring faces: the trimmed mesh may add
  interior vertices, never split or move a boundary edge or vertex.
- Header-only library (`include/geom/...`), no new dependencies, double
  arithmetic, deterministic results for identical inputs.
- Existing tessellation/mass tests must keep their numbers; the rectilinear lanes
  (`trimmed tessellation:*`, `mass properties:*`) are the regression net.
- The uv triangulation is shared by two callers with different needs (mesh
  triangles vs parametric quadrature), so its output must expose both the
  triangles over ring vertices and any interior vertices it adds.

## Approaches considered

1. **Better ear picking + interior flips (O1).** Keep earcut, choose the
   best-quality ear instead of the first valid one, then Lawson-flip interior
   diagonals. Cheap (~300-500 lines), but the probe shows the failures are not
   ear quality: one ring is not simple and the refinement budget is about
   convergence, not the first ear. O1 also leaves the O(n²) cost.
2. **Monotone decomposition + linear triangulation (O2).** Split the domain by a
   sweep into y-monotone polygons, triangulate each in linear time, connect holes
   by bridges (already in `cgeom/triangulate2.hpp` for earcut). Robust failure
   semantics (a non-simple input is rejected by the sweep, not by "no ear found"),
   linear cost, well-shaped elements. ~500-700 lines. Pinch points still need an
   explicit split.
3. **Constrained Delaunay now (O3).** Full CDT with robust predicates and
   constrained insertion, then quality refinement. Subsumes O1/O2 and is the
   natural end state for the general B-scope, but it is an order of magnitude
   more work and risk (exact predicates, constraint insertion, convergence), and
   it solves none of the three observed failures by itself (weak simplicity and a
   budget still need explicit handling).

**Decision (human partner, 2026-12-06): O2**, with O1's flips kept as a quality
finish and O3 deferred to the general milestone.

## Design

### 1. One kernel: `trimmed_domain` (include/geom/brep/trimmed_domain.hpp)

`triangulate_trimmed_domain(boundaries)` stays the only entry point. Internally:

- **Normalise weak simplicity.** Before triangulating, detect exactly repeated
  ring vertices (same (u,v) bit pattern). A ring with a repeated vertex is split
  into two simple sub-rings that share that vertex, and each is triangulated as a
  domain of its own; the results are concatenated. The shared vertex is not
  duplicated in the output (both sub-rings index the same point). If after
  splitting a sub-ring is still not simple (properly crossing edges), return
  `Errc::degenerate` naming the face — today the error is a bare
  `triangulation failed` with no face id.
- **Decompose.** Replace the single earcut pass with a y-monotone sweep: sort the
  ring vertices by v, maintain the active edges, emit monotone polygons; holes are
  connected to the outer ring by the same bridge step earcut uses today
  (`cgeom/triangulate2.hpp` already has deduplication, collinear removal, and
  exact predicates — reuse those helpers, keep the deterministic lexicographic
  tie-breaks).
- **Triangulate monotonically.** Each monotone polygon is triangulated by the
  classic stack sweep: linear in its vertices, no diagonals outside the polygon,
  boundary edges preserved.
- **Quality pass (from O1).** For every interior diagonal, apply a constrained
  Lawson flip when it improves the minimum angle and the flip does not touch a
  boundary vertex pair or invert a triangle. This is not cosmetic: the refinement
  loop splits interior edges only, so well-shaped diagonals are what lets it
  converge.
- **Interior vertices.** Where the sweep needs a Steiner point (a monotone polygon
  whose extremes make a triangle that cannot satisfy deflection), insert it at
  the uv point and let the caller project it to the surface. Keep this behind a
  single `TrimmedUvTriangulation` extension: `points` already holds ring vertices
  first, so appended interior points are unambiguous.
- **Cost.** Target: the 364-to-7,000-point rings above triangulate in well under
  100 ms; no O(n²) pass remains.

### 2. `tessellate` (include/geom/brep/tessellate.hpp)

- Delete the two rectilinear refusals (`:2284-2300`). The strip path becomes an
  optional fast path: if `tessellate_ring_rectilinear` holds, canonicalise, snap,
  quantise and try strips as today; otherwise go straight to the generic
  triangulation.
- The generic branch keeps: boundary sampling from `tessellate_edge_positions`
  (unchanged, shared with neighbouring faces), the constrained boundary edge set,
  `tessellate_refine_trimmed_edges`, the per-triangle sag check, and the
  2,000,000-triangle cap. Only the initial triangulation changes.
- Refinement: keep the `0.9 * deflection` split rule and the budget, but make the
  budget proportional to the *initial* triangle count and order the split queue by
  current sag (largest first) so it converges instead of churning. If the budget
  is still hit, the error becomes `Errc::numeric_failure` with the face id and the
  triangle count reached (today it has the face id but not the count).

### 3. `mass_properties` (include/geom/brep/mass_properties.hpp)

- Delete the rectilinear refusal (`:478-500`). Keep snapping/simplification only
  for rings that are actually rectilinear (the fast path); otherwise pass the raw
  boundary through.
- The parametric quadrature (`mass_integrate_trimmed_parametric`, the 5e-2 step
  floor) is unchanged; it now sees the generic triangulation.
- Any interior vertices the kernel adds must be projected to the surface before
  integration; the quadrature already samples at (u,v) points, so this is a
  pass-through of the uv point list.

### 4. Failure semantics

- `Errc::unsupported` only for genuinely unsupported chart/surface combinations
  (unchanged gates for whole-face rectangles).
- `Errc::degenerate` for a domain that is not a valid polygon even after the
  pinch split, naming the face.
- `Errc::numeric_failure` for budget exhaustion and cap overflow, naming the face
  and the count.

## Acceptance

- `nurbs cone boolean:*` gains a tessellation case: difference and union at
  `1e-3`, `2e-4`, `1e-4` all succeed, the mesh is watertight (every edge used by
  exactly two triangles), and `mass_properties` returns a volume that matches
  `detail::curved_solid_volume` within `1e-7` relative for both bodies.
- The existing rectilinear lanes keep their exact case/assertion counts and
  numbers (`trimmed tessellation:*`, `mass properties:*`).
- A new unit test covers the weak-simplicity case directly: a uv ring with one
  duplicated vertex triangulates, and its triangles cover the same area as the
  two simple pieces.
- Performance: the probe fixture at 1e-3 completes under 2 s per body.
- Full Release suite green.

## Risks

- Monotone sweep robustness on dense rings (collinear runs, near-duplicate
  vertices from the boolean's sampling). Mitigation: reuse the exact predicates
  and dedup helpers already in `cgeom`, and keep the fallback to the current
  earcut path behind a flag during development.
- Quality flips changing triangle counts in the rectilinear lanes. Mitigation:
  strips stay first for rectilinear rings, so those lanes never reach the new
  code.
- The 1e-4 window stays refused for a different reason (the boolean's non-manifold
  trace, M4d-5d); this milestone does not change that, and the tessellation case
  must assert the refusal message rather than a mesh.

## Left to the builder

- Exact sweep direction (u or v) and tie-break when both coordinates tie: pick the
  axis with the larger extent, deterministic.
- Whether interior Steiner points are needed at all for the probe fixture; measure
  before adding them.
- Whether the flip pass alone is enough to converge refinement on the probe
  fixture, or whether the split order also has to change.
- Naming of the internal helpers and where the shared kernel code lives
  (`trimmed_domain.hpp` vs a new `include/geom/brep/trimmed_mesh.hpp`).
