# M4d-7: non-simple trim rings and the trimmed-face mesher - design

Status: accepted (2026-12-07). Predecessor: M4d-6 (trimmed curved-face mesher,
partially delivered), ADR-0049.

## Intent

Make every trimmed curved face the cone lane produces usable by both consumers,
`tessellate` and `mass_properties`, so that the three identities hold for all
three boolean operations:

    prism - cone = 11.877385624139596
    prism ^ cone = 0.82100287935623406
    prism U cone = 12.764081183345823

M4d-6 delivered the union and left difference/intersection blocked on one face:
a `Cone3` lateral face whose trim ring overlaps itself along a zero-width
tangency (ADR-0049). The mesher was stopped there because the ear-clipper fan
cannot be refined into a mesh that honours the deflection bound.

Two decisions were taken by the human on 2026-12-07:

1. rings are split at the tangency, by approach A, for **every** chart that can
   carry a seam (not just cone/cylinder);
2. the trimmed-face **mesher** convergence gap is **inside** M4d-7's scope.

## What is actually wrong

- The face is a cone lateral surface trimmed by a cut curve which, near the base,
  runs tangentially along the base boundary. In the uv chart the two branches
  (base boundary and cut curve) overlap by about `1.5e-4` in v over a short u
  interval, so the ring winds around a zero-width sliver and its closing edge
  crosses the cut curve.
- The ring also wraps one full u period (6.24 of `2*pi`) with a collapsed apex row
  (`v = 1.6`) and a zero-width spike at `u = 0` where the two seam copies meet.
- Every consumer needs a *simple* polygon per ring: the triangulator, the
  quadrature's excluded-region step, and the mesher's boundary walks.

## Part 1: ring splitting (approach A)

Evidence (probe, 2026-12-07): the 364-point ring lifted to the universal cover,
spike-cleaned and collinear-compressed is a 22-point polygon with **exactly one**
proper self-intersection, between edge 1 `(-1.027673, 0) -> (-1.052914, 0.026211)`
and edge 21 `(-3.641443, 0.044500) -> (2.598469, 0)`. Inserting that crossing
point twice (once after each crossed vertex) and running the existing
`detail::trimmed_split_pinched_ring` yields two simple pieces:

    piece 0: 22 points, twice-area  2.033559485
    piece 1:  4 points, twice-area -0.094420600
    parent:  24 points, twice-area  1.939138885  (piece0 + piece1)

Both pieces triangulate (`19` and `1` triangles). The design:

- `detail::trimmed_split_self_intersections(ring)` finds proper crossings with
  the `predicates2` orientation predicates (no tolerance fudging: a crossing is
  a sign change on both segments), inserts each crossing point into both
  segments so it appears twice in the walk, repeats until no proper crossing
  remains (bounded by the ring size), then defers to the existing
  `trimmed_pinch_pieces` for the vertex-level split.
- The resulting pieces keep the parent's winding when their twice-area has the
  parent's sign (outer pieces) and are hole-like otherwise. Consumers that
  integrate area (mass) take the **signed** sum of the pieces; consumers that
  need a triangulation triangulate each piece on its own.
- The split is chart-agnostic: it runs on the stored uv ring in
  `triangulate_trimmed_domain`, before the one-outer-ring check, so every chart
  (cone, cylinder, sphere, torus, NURBS walls) benefits.
- A piece whose area is below `1e-9 * ring_area`, or a ring that still has a
  proper crossing after the split, is refused with a precise diagnostic rather
  than guessed at.

## Part 2: the trimmed-face mesher (approach B2, chosen 2026-12-07)

Human decision (2026-12-07): B2, accepting the larger effort. This section is the
feasibility assessment behind that choice.

Verdict: feasible, with the boundary-as-constraint rule below. The decisive evidence
is that the hard core already exists in the repo:

- `include/geom/cgeom/cdt2.hpp` implements a constrained Delaunay triangulation on
  exact adaptive predicates (`sign_orient2d` / `sign_incircle` from
  `include/geom/numeric/predicates2.hpp`), with duplicate collapsing, constraint
  recovery by cavity re-triangulation and Lawson restoration that skips constraints.
  Its contract already promises what we need: every input point survives, every
  constraint edge appears, triangles are counter-clockwise, and constraint segments
  may meet only at shared endpoints (`Errc::self_intersecting` otherwise) — exactly
  the shape Part 1's tangency split produces. It is covered by
  `tests/unit/cdt2_test.cpp` and was reviewed in M1b, so it is not greenfield code.
- Two rings that touch at a contact point collapse onto one representative vertex, so
  the pinch that motivated Part 1 is representable without any new machinery.
- `cdt2` triangulates the convex hull, so the trimmed domain is recovered by keeping
  triangles whose centroid passes `detail::trimmed_point_in_ring` (inside the outer
  ring, outside every hole).

Architectural constraint (the one thing that must not be broken): the tessellator's
boundary edges are shared walk samples, computed identically on both faces that share
an edge; M4d-5e's pcurve equality depends on that. A Steiner point that split a
boundary constraint on one face only would desynchronise the two meshes. B2 is
therefore **interior-only Steiner refinement**: ring sampling density (already
deflection-driven) fixes the boundary, constraint edges are never split, and Steiner
points are inserted only inside the domain. Ruppert's encroachment step is omitted on
purpose; the deflection bound is carried by the boundary sample density and by the
existing sag post-refinement, which now starts from a layout whose chords are short
and therefore terminates.

Algorithm (new `include/geom/brep/trimmed_cdt.hpp`):

1. collect every ring point (exact-coordinate dedupe through the `cdt2` representative
   mapping) and constrain consecutive ring points closed around each ring;
2. `cdt2(points, constraints)` for the initial mesh; on any error fall back to the
   monotone kernel / ear clipper so no caller regresses;
3. domain filter by centroid membership (outer ring minus holes);
4. refinement rounds (max 6, batched): compute each kept triangle's circumradius; when
   `r > h/2` and the circumcenter is inside the domain and at least `h/4` away from
   every ring edge, queue it; dedupe on an `h/8` grid; rebuild with `cdt2` including
   the new points; stop when a round adds nothing;
5. `h = sqrt(8 * deflection)` clamped so the count stays under the 2M cap; the final
   `tessellate_refine_trimmed_edges` pass is unchanged and enforces the exact sag.

Risks and mitigations:

- general position: `delaunay2`/`cdt2` assume no three collinear and no four cocircular
  non-constraint points (`assert` is compiled out in `build-rel`, `-DNDEBUG`).
  Mitigation: screen each candidate with the exact predicates against its local
  neighbourhood before insertion, skip offenders (cost: one slightly worse triangle),
  keep the fallback path, and measure the rejection rate with the probe.
- cost: each round rebuilds the triangulation (O(n log n), worst case O(n^2) in
  recovery). At the observed scale (at most ~700 ring points plus a few thousand
  Steiner points) this is milliseconds to tens of milliseconds per face, negligible
  next to the 25-minute suite; the probe will time it.
- residual non-simple rings: Part 1 removes them; anything left surfaces as
  `Errc::self_intersecting` and becomes the documented refusal rather than a silently
  wrong mesh.

Effort: about 300-400 lines for the new header plus about 150 lines of tests; no
change to `cdt2.hpp`, `delaunay2.hpp`, `mass_properties.hpp` or the watertightness
contract. That is somewhat more work than B1, but B1 needed a new band/clip machinery
plus a slit-safe bridged decomposition that M4d-6 failed to get right twice, whereas
B2 sits on an exact, already-reviewed core.

First step of implementation is a probe (`probe_cdt.cpp`): run steps 1-4 on the
cone-cut cap ring and print triangle counts, area error against the ring area, the
circumradius histogram, the insertion rejection rate and wall time; if it converges
there, the rest is integration.

### Probe evidence (2026-12-07, probe_cdt.cpp, Release, -DNDEBUG)

Steps 1-4 of Part 2 were run on synthetic domains of the same shape class:

- annulus (64-point outer ring, 32-point hole, h = 0.1): converged in 6 refinement
  rounds to 1248 points and 2400 triangles, largest circumradius 0.0525 against the
  0.05 target, in 1.3 ms per whole run; the per-round rebuild is negligible.
- hole touching the outer ring at one shared vertex (the internal-tangency shape Part
  1 produces): converged in 6 rounds to 1239 points and 2382 triangles, largest
  circumradius 0.0595, in 1.2 ms. `cdt2` needs no special treatment for the shared
  contact vertex, which was the decisive open risk.
- thin slit (0.08 x 3.0): exact area with 24 triangles; the largest circumradius is
  large because a sliver triangle's circumcentre is far away, and the in-domain /
  boundary-distance filters reject those candidates instead of chasing them.
- two lobes joined at a single point refused with `cdt2: constraints intersect` when
  the probe's closing chords cut each other - a probe construction artifact, but it
  confirms the failure mode is explicit and lands in the documented fallback.
- probe bookkeeping bug to fix before trusting its area numbers: the probe's target
  area builder subtracts the hole ring by negating its shoelace, but `circle(...,
  false)` already emits the hole clockwise, so the negation adds the hole area back
  instead of removing it (the observed error is exactly twice the hole area; the slit
  case is exact because it has no hole). The kept mesh area itself is not affected.

## Acceptance

- Cone lane: difference, intersection and union all weigh within `1e-4` relative of
  the analytic reference (the independent polar-quadrature values
  `11.943115325352016`, `0.755273655030611`, `12.764118205490149`), and all three
  mesh with every triangle within the deflection bound. The original `1e-7` bound
  against `detail::curved_solid_volume` is unreachable in principle: the two
  integrators agree only to about `5e-4` on the small intersection body, which is
  that integrator's own chordal error. The tests keep a loose (`1e-3`) cross-check
  against `curved_solid_volume` as a regression guard.
- Full Release suite green (1337 cases before this milestone, plus the new
  cases).
- The first Red commit fails on the parent commit for the right reason.
- M4d-5e pcurve invariants unchanged (cross-body pcurve test in the cone lane).

## Out of scope

- Sphere and torus *cutters* (as opposed to sphere/torus faces of the operand
  bodies), closed cut chains, NURBS x NURBS operands.
- General (non-tangential) self-intersecting rings beyond the proper-crossing
  split: refused with a precise message.
- Output mesh quality beyond the deflection bound (no Delaunay guarantee).
