# M4d-7: non-simple trim rings at knife-edge contacts - design

Status: draft, open questions listed at the end (2026-12-06). Predecessor:
M4d-6 (trimmed curved-face mesher, partially delivered), ADR-0049.

## Intent

Make every trimmed curved face the cone lane produces usable by both consumers,
`tessellate` and `mass_properties`, so that the three identities hold for all
three boolean operations:

    prism - cone = 11.877385624139596
    prism ^ cone = 0.82100287935623406
    prism U cone = 12.764081183345823

M4d-6 delivered the union and left difference/intersection blocked on one face:
a `Cone3` lateral face whose trim ring overlaps itself along a zero-width
tangency (ADR-0049). This milestone's job is to make that ring representable.

## What is actually wrong

- The face is a cone lateral surface that the boolean trimmed with a cut curve
  which, near the bottom, runs tangentially along the base boundary. In the uv
  chart the two branches (base boundary and cut curve) overlap for about
  `1.5e-4` in v over a short u interval, so the ring winds around a zero-width
  sliver.
- The ring also wraps one full u period (6.24 of `2*pi`) with a collapsed apex
  row (`v = 1.6`) and a zero-width spike at `u = 0` where the two seam copies
  meet.
- Every consumer needs a *simple* polygon per ring: the triangulator, the
  quadrature's excluded-region step, and the mesher's boundary walks. None of
  them can consume the ring as stored.

## Options

**A. Split the ring at the tangency (branch separation).** Detect where a ring
passes within the coincident tolerance of an earlier segment and split it there
into two simple pieces that share the contact points, as
`trimmed_pinch_pieces` already does for a single repeated vertex. Pros: works
inside the existing `triangulate_trimmed_domain` contract; no api change; both
consumers benefit at once. Cons: the overlap is a *segment*, not a vertex, so
the split must cut at both ends of the overlap and the pieces must be
non-degenerate; a general (non-tangential) self-intersection would still refuse.

**B. Carry the periodic chart as a band with explicit branch identity.** Keep
the ring but tag every point with which boundary branch it belongs to (base run,
cut curve, seam copies, apex rows), and let `triangulate_trimmed_domain` take a
band description rather than a single polygon. Pros: models the real geometry,
generalises to cylinders and to NURBS patches with seams. Cons: a larger
contract change: every caller of the domain triangulator would need the band
form; the mass quadrature and the mesher both consume polygons today.

**C. Refuse tangencies explicitly and treat them as a boolean defect.** Record
`split_face_curved`/`assemble_curved_solid` as responsible for not producing a
zero-width contact, and refuse the boolean earlier with a diagnostic. Pros:
honest, no triangulator risk. Cons: the cone lane is exactly the fixture that
motivated M4d-5c to M4d-6; refusing it leaves the milestone's identities unmet.

Recommendation: **A**, with the split implemented in the same helper family as
`trimmed_pinch_pieces` and a new unit pin built from the 22-point polygon in
ADR-0049. B is the eventual shape if a second tangency case appears (sphere or
torus cutters), and C is the fallback if A cannot produce non-degenerate pieces.

## Acceptance

- `nurbs cone boolean: the result is meshed and weighed` passes for difference
  and intersection: `mass_properties` volume within `1e-7` relative of
  `detail::curved_solid_volume`, for both bodies.
- The full Release suite keeps its 1372 cases green, and the new unit pin fails
  on the parent commit for the right reason (the 22-point non-simple polygon is
  refused) and passes after.
- The M4d-5e pcurve invariants hold unchanged (cross-body pcurve test in the
  cone lane).

## Out of scope

- The trimmed-face *mesher* (M4d-6 Task 4): refinable triangulation with short
  chords, structured/clipped grid or constrained-Delaunay refinement. Its own
  milestone; the mass identity does not need it.
- Sphere and torus cutters, closed cut chains, NURBS x NURBS operands.
- General (non-tangential) self-intersecting trim rings: refuse with a precise
  message rather than guess.

## Open questions for the human

1. Is A acceptable as the contract (a tangency split inside
   `triangulate_trimmed_domain`), or should the boolean refuse such a tangency
   instead (C)?
2. Should the split be attempted only for `Cone3`/`Cylinder3` faces first, or for
   every chart that can carry a seam?
3. The mesh path's gap (fan triangulation) stays out of scope - confirm it is
   deferred again rather than folded in.
