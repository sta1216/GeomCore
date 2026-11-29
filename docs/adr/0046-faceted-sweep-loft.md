# ADR 0046: Faceted sweeps and lofts along spline paths

- Status: accepted (M4d-2)
- Date: 2026-11-29
- Related: architecture §8.7 and §16.4, design `docs/superpowers/specs/2026-11-29-m4d2-faceted-sweep-loft-design.md`,
  plan `docs/superpowers/plans/2026-11-29-m4d2-faceted-sweep-loft.md`, ADR-0045 (profile extrusion),
  benchmark `docs/benchmarks/m4d2-sweep-loft.md`

## Context

M4d-1 gave the kernel `extrude_profile`: a planar polygon with holes swept along a
straight line. The next sweep-class operators in §8.7 are the ones with real
demand — round pipes over spline paths and loft transitions between two profile
sections — and both need a profile to travel along a *curved* path.

The kernel already stores `NurbsSurface` in `SurfaceGeometry`, but nothing can
use it: `assemble_curved_solid`, `face_loops_uv`, `curved_solid_volume` and
`boolean_solid_curved` all reject NURBS surfaces, and the SSI classifier refuses
NURBS patches. Making arbitrary NURBS surfaces work end to end is a multi-
milestone effort (trimmed-surface booleans, NURBS-aware mass properties,
tessellation quality), not an operator.

The question this ADR settles: how do we deliver pipes and loft transitions
*now*, without the NURBS stack, and without lying about what the result is?

## Decision

Two operators, faceted by construction:

```cpp
Result<Brep> sweep_profile(const NurbsCurve& path, const Polygon2d& profile,
                           double facet_tolerance, double tolerance);
Result<Brep> loft_between(const Plane3& start_plane, const Polygon2d& start_profile,
                          const Plane3& end_plane, const Polygon2d& end_profile,
                          double tolerance);
```

**Sampling.** `detail::sweep_stations` bisects the path interval until the chord
height at every midpoint is within `facet_tolerance`, refuses a turn sharper than
45° between consecutive stations, and caps the depth (24) and the station count
(65537). `detail::sweep_sections` propagates a rotation-minimizing frame with the
double-reflection method, so the profile does not spin as the path turns.

**Faceting.** Every station pair and every profile edge become two triangles; a
straight path therefore produces `N` more edges and `N` more faces than the
M4d-1 prism of the same profile (the prism's side walls are one quad each). This
is deliberate: one code path, and the face structure never depends on whether a
band happens to be planar.

**Assembly.** The facets are handed to `assemble_solid` as ordinary planar faces,
so the result is a normal `Brep`: booleans, mass properties, tessellation and
validation all work unchanged. The caps reuse the certificate triangulation as an
`AssembledFace::triangulation` hint; the start cap mirrors it through
`detail::extrude_reverse_triangulation`.

**Rejection.** `detail::faceted_self_intersects` runs before assembly:

- a facet whose geometric normal disagrees with the outward direction its band
  should face is a fold (a pipe whose radius exceeds the path's curvature);
- two facets that do not share a vertex, come from non-neighbouring bands and
  intersect in a segment are a crossing.

`coplanar` and `touching` pairs are accepted. The loft also rejects a section
whose profile edges reverse direction relative to the start section, because
a twisted correspondence crosses adjacent bands, which the pairwise test skips
by construction.

**Correspondence.** A loft joins vertex `i` of ring `r` in the start section to
vertex `i` of the same ring in the end section. Both profiles are normalized
first (outer ring counter-clockwise, holes clockwise), and normalization keeps
the caller's first vertex, so the caller selects the correspondence by choosing
the first vertex.

## Rejection contract

| Condition | Code | Message |
| --- | --- | --- |
| facet tolerance not finite/positive | `tolerance_violation` | `sweep_profile: facet tolerance must be finite and positive` |
| tolerance not finite/positive | `tolerance_violation` | `sweep_profile: tolerance must be finite and positive` |
| path not finite / degenerate start | `degenerate` | `sweep_profile: path ...` |
| profile not finite | `degenerate` | `sweep_profile: profile is not finite` |
| malformed ring layout | `invalid_argument` | `sweep_profile: profile ring structure is malformed` |
| ring has no area | `degenerate` | `sweep_profile: profile ring is degenerate` |
| repeated vertex | `degenerate` | `sweep_profile: profile ring has a repeated vertex` |
| not a simple polygon with holes | `degenerate` | `sweep_profile: profile is not a simple polygon with holes` |
| feature smaller than tolerance | `degenerate` | `sweep_profile: profile feature is smaller than the tolerance` |
| fold or crossing | `degenerate` | `sweep_profile: the sweep self-intersects` |
| assembly failure | `invalid_topology` | `sweep_profile: solid could not be assembled` |
| sections not parallel | `degenerate` | `loft_between: section planes must be parallel and co-directed` |
| sections coincide | `degenerate` | `loft_between: section planes must be distinct` |
| ring structures differ | `invalid_argument` | `loft_between: section ring structures must match` |
| fold, crossing or twist | `degenerate` | `loft_between: the loft self-intersects` |
| assembly failure | `invalid_topology` | `loft_between: solid could not be assembled` |

## Alternatives rejected

- **Exact NURBS surfaces for the swept walls.** True free-form geometry, but it
  needs trimmed-surface booleans, NURBS mass properties and NURBS tessellation
  before a single pipe can be validated; several milestones, and the kernel would
  have an operator no downstream feature can use. Deferred to M4d-3.
- **Analytic revolve / arc pipes first.** Cheaper for the common elbow, but the
  user's stated need is arbitrary spline paths, so it would not remove the hard
  part — only postpone it.
- **Quads for planar bands.** A fast path that halves the face count for straight
  runs, but then the face structure depends on geometry, and the "equals the
  prism" test would have to compare B-reps instead of counts.
- **A boolean union of extrusions along the path.** Wrong geometry at every
  joint, and it hides the self-intersection question behind another operator.
- **Certifying with SSI on the ideal surfaces.** The kernel cannot run SSI on
  NURBS patches yet; the certificate is deliberately a facet-level statement.

## Known limits

- The result is faceted, not the ideal swept surface; `facet_tolerance` is the
  only knob, and the volume is exact for the facets, not for the ideal shape.
- The certificate is a coarse geometric check over the facets, not a proof. It
  cannot see an intersection that only exists on the ideal surface, and it
  accepts `coplanar` and `touching` pairs.
- Caps with holes do not contribute facets to the certificate: their bridged
  triangulation is long and thin, and comparing it against bands produced false
  positives on the annulus fixtures. Caps without holes are certified.
- A loft's correspondence is the caller's contract. A twist small enough to keep
  every edge direction positive is accepted; the lofts that visually fail are the
  ones that trip the edge-direction rule.
- The sweep cost grows with the station count, and the certificate adds a
  quadratic prefilter per overlapping owner pair.

## Consequences

- Pipes over arbitrary spline paths and two-section loft transitions are usable
  immediately and compose with the rest of the kernel (`extrude_profile` prism is
  the degenerate case of a straight sweep).
- `facet_tolerance` is the quality/perf dial; the benchmark records the cost:
  a 128-gon swept along a degree-3 spline path (47 stations, ~12k facets) takes
  min 853.428 / median 920.875 / max 940.076 ms, a 2x2 to 1x1 square loft takes
  min 0.144 / median 0.154 / max 0.225 ms, and the sweep volume is `65.131432`.
- Test coverage at the close of the milestone: Debug `*sweep*,*loft*,*faceted*`
  36 cases / 353 assertions, the M4d-1 lane 50 / 10,467, and the full Release
  suite 1,242 cases / 685,998 assertions with 0 failures.
- M4d-3 (exact NURBS sweep surfaces) can reuse the sampling and the rejection
  contract, replacing only the facet builder.
