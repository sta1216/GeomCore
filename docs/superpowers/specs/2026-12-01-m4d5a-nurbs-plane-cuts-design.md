# M4d-5a — NURBS-walled operands cut by plane operands

Status: proposed (design review)
Date: 2026-12-01
Scope: milestone M4d-5a (the first half of M4d-5); M4d-5b covers curved cutters and
NURBS × NURBS.

## Context

M4d-4 and M4d-4.5 make exact NURBS section solids: `extrude_curved_profile` /
`loft_curved_sections` produce B-reps whose walls are tensor-product NURBS patches
and whose edges carry `NurbsCurve` payloads (`curve_spans`), and those solids now
tessellate and measure. They still cannot take part in a boolean: the curved
boolean refuses NURBS surfaces outright at
`curved_boolean_surface_gate` (`include/geom/brep/boolean_solid_curved.hpp:185`),
returning `boolean_solid_curved: NURBS operands are not supported`.

The roadmap's M4d-5 is "NURBS operands in `boolean_solid_curved`". Reconnaissance
shows the size of that milestone is dominated by the cutter surface kind, not by the
operand kind, so it is split:

- **M4d-5a (this design)**: NURBS-walled operands cut by **plane** operands only.
- **M4d-5b**: curved cutters (cylinder / cone / sphere / torus), NURBS × NURBS
  pairs, smooth cut-curve fitting.

## Evidence gathered before this design

All of it was measured on this checkout with throwaway probes, and the numbers are
reproducible with the snippets in the Appendix.

1. **SSI already handles NURBS × plane exactly.** `ssi()` on a M4d-4 arc wall patch
   against the plane `z = 1.5` returns one open curve, 21 segments, residual
   `9.9e-7` at tolerance `1e-6`, first segment endpoint `(-1, 0, 1.5)`, last
   `(0, 1, 1.5)` — exactly the quarter arc at that height. The surface evaluator
   (`detail::ssi_eval_parametric`) is already generic over `SurfaceGeometry`.
2. **Lifting the gate alone already assembles a plausible solid.** With
   `curved_boolean_surface_gate` changed to accept `NurbsSurface` (probe only,
   reverted), the teardrop prism (four-segment section, height 3, tolerance
   `1e-5`) intersected with an axis-aligned box `[-2,2] × [-2,2] × [-1,1.5]`
   returns `faces=6 edges=1124 verts=1120`, `validate_topology` ok, in ~2.7 s.
3. **But the result is not yet usable, and the failures are tolerance-dependent.**

   | tolerance | result |
   | --- | --- |
   | `1e-3` | `numeric_failure`: `boolean_solid_curved: fragment representative lies on the other solid` (436 ms) |
   | `1e-4` | `invalid_topology`-adjacent early failure: `face_loops_uv: coedge chain is not continuous` (0.7 ms) |
   | `1e-5` | assembles (see above), but face 4's pcurves cannot be re-read at the assembly tolerance (`face_loops_uv: coedge chain is not continuous`), so `curved_solid_volume` fails and `tessellate` fails with `tessellate: trimmed curved face boundary is not rectilinear` |
   | `1e-7` | the probe does not finish in minutes: the classification path is far too slow |

4. **The cut edges are thousands of straight segments.** The `1e-5` result has 1124
   edges for four wall cuts — every SSI segment becomes its own straight B-rep edge.
   That is both a quality problem (a boolean cut should read as one edge) and the
   likely cause of the pcurve-continuity failure: a run of many short chords makes
   `face_loops_uv` re-derive a chain that does not close within the tolerance.

## Decision

### 1. Operand gate: NURBS allowed against plane operands

`boolean_solid_curved` accepts a NURBS-surfaced operand when **every** face of the
other operand is a `Plane3`. The check is operand-level (before the per-face gate)
so the rejection names the real constraint. Rejections:

- NURBS operand against a non-plane operand: `unsupported`
  `boolean_solid_curved: NURBS operands need a plane operand`.
- Any other unsupported surface keeps its current message.

This is the same shape of restriction the code already applies to whole cones and
recharted tori; it keeps the cutter's signed-distance classification exact and keeps
every cut curve planar.

### 2. Cut curves become one NURBS edge per chain, not a chord chain

Each SSI cut chain is turned into a single degree-1 `NurbsCurve` whose control
points are the SSI segment endpoints (`segments[i].a` … `segments.back().b`), knots
`{0,0,1,1,…,n-1,n-1}` (clamped, interior multiplicity 1), weights 1. No fitting and
no approximation: the curve is the traced polyline, so both adjacent fragments name
it with bit-identical control points and `assemble_curved_same_curve` holds
structurally. This:

- collapses 1124 straight edges into one `NurbsCurve` edge per cut chain;
- makes the pcurve sampling dense and monotone (`assemble_curved_sample_curve`),
  which is what fixes `face_loops_uv: coedge chain is not continuous`;
- lets the cut chain keep the exact SSI trace until M4d-5b adds smooth fitting.

Threading (healing-style, mirroring the circle healing that already exists): the
harvest step already carries a `std::vector<CircleCurve3>` per face
(`split_solid_heal_fragment`). It gains a parallel
`std::vector<NurbsCurve>` per face, filled once per open SSI curve with
`curved_boolean_cut_curve`, and a new
`split_solid_heal_fragment_curves(fragment, curves, tolerance)` collapses the run of
loop points that lies on the curve into one span, exactly as the circle healer
collapses a run into an `CurvedArcSpan`. `CurvedFragment` gains
`curve_spans` (mirroring `arc_spans`) and the harvest copies it into
`CurvedAssembledFace::curve_spans`, which `assemble_curved.hpp` already consumes.
`curved_boolean_reverse_rings` and `split_solid_canonicalize_face` must
reverse/rotate the curve payload together with the loops. This keeps
`split_face_curved` and `FaceCut` untouched.

### 3. Healing is skipped for chains that carry a curve payload

`split_solid_heal_fragment` only rewrites runs whose `arc_spans` slot is empty and
whose `curve_spans` slot is empty. Circle healing is a best-effort exactness
upgrade for circular cuts; a NURBS chain is exact already.

### 4. Closed cut chains: supported only when they reach the face boundary

An SSI curve that is closed inside a single face (a "hole" cut) needs a closed
degree-1 curve and a seam vertex. v1 supports the case the tests need — open chains
that end on the face boundary — and rejects closed single-face chains with
`unsupported` `boolean_solid_curved: closed NURBS cut chains are not supported yet`.
This is a documented scope cut, not a silent degradation.

### 5. Flipped NURBS fragments

The harvest path currently rejects a flipped fragment on any curved surface except a
sphere (`boolean_solid_curved: flipped curved fragments are not supported yet`).
NURBS follows the sphere precedent: reverse the loops (including the curve payload)
and set `assembled.reversed = true`, keeping the stored parameterization. This is
required for `difference` and for some intersection configurations.

### 6. Robust classification at coarse tolerance

The `1e-3` failure (`fragment representative lies on the other solid`) is the
existing representative-selection edge case: the centroid of the largest triangle
can sit a hair inside the other mesh's surface. Fix: when
`point_in_tessellation` reports the on-surface condition, retry with the centroid
inset toward the fragment's uv centroid by a few times the tolerance before
declaring a `numeric_failure`. Same policy for the `1e-4` continuity failure if it
survives the payload change.

### 7. Classification mesh cost

The classification mesh must not inherit the boolean tolerance: `1e-7` currently
does not finish. Feed `curved_boolean_solid_mesh` a deflection derived from the
operand bounds (e.g. `max(tolerance, 1e-5 * diagonal)`) so the classification cost
is bounded; the exact split still uses the requested tolerance.

## Error table (additions)

| condition | code | message |
| --- | --- | --- |
| NURBS operand against a non-plane operand | `unsupported` | `boolean_solid_curved: NURBS operands need a plane operand` |
| closed cut chain inside one face | `unsupported` | `boolean_solid_curved: closed NURBS cut chains are not supported yet` |
| existing fallbacks | unchanged | `boolean_solid_curved: cut curve did not converge`, `... coplanar face contact is not supported yet`, `... tangent face contact is not supported yet`, `... result is empty`, `assemble_curved_solid: ...` |

## Tests

New `tests/unit/boolean_nurbs_plane_test.cpp` (registered in `tests/CMakeLists.txt`):

1. `nurbs boolean: a plane box cuts the teardrop prism` — intersection with the
   box, tolerance `1e-5`: `validate_topology` ok, six faces, cut edge count per cut
   ≤ 16 (payload proof), volume `A·1.5` within `2e-6` relative
   (`A = curved_profile_area(teardrop)`), `curved_solid_volume` reference ≥
   assembly tolerance.
2. `nurbs boolean: the difference keeps the upper half` — volume `A·1.5`.
3. `nurbs boolean: the union adds the box volume` — `A·3 + 40 − A·1.5`.
4. `nurbs boolean: is deterministic` — same counts and the same volume bit for bit.
5. `nurbs boolean: tolerances 1e-3, 1e-4, 1e-5 all assemble` — the three failure
   modes above must be gone; the volume assertion is `max(2e-6, 20·tolerance)`.
6. `nurbs boolean: a cylinder cutter is refused` — `unsupported`
   `boolean_solid_curved: NURBS operands need a plane operand`.
7. `nurbs boolean: a closed cut chain is refused` — constructed cut, `unsupported`.

Bench: `bench/bench_m4d5.cpp` measuring intersection assemble / volume medians on
the same prism, five samples, exit 2 on a volume mismatch; CMake target and CI step
mirroring `geom_bench_m4d4`.

## Non-goals (M4d-5b)

- Cylinder / cone / sphere / torus cutters, and NURBS × NURBS operand pairs.
- Smooth cut-curve fitting (cubic NURBS with a deviation bound).
- Tessellating trimmed NURBS results with curved cuts (still `unsupported`:
  `tessellate` needs a rectilinear parameter trim). Volume is measured through
  `detail::curved_solid_volume`, which supports curved trims.
- Coplanar / tangent contact, closed single-face cut loops, multi-section lofts.

## Risks

- The pcurve-continuity failure may also need the fragment canonicalisation to keep
  the curve payload in sync (it currently re-projects loops after flipping planes).
- Cost: the `1e-5` boolean takes seconds; the bench will make that visible rather
  than hide it.
- Structural `same_curve` equality is only as good as the shared SSI trace; if the
  two faces' chains are re-based (torus seam logic) the payload must be re-based
  with them — the seam path is NURBS-free in the plane-cutter scope, so it should
  not trigger, but the code must assert that rather than assume it.

## Verification

- New lane `*nurbs boolean*` green in Debug.
- Full Debug suite green, then the full Release gate (`geom_tests`, all cases and
  assertions recorded verbatim in the plan).
- Bench numbers recorded in `docs/benchmarks/m4d5-nurbs-booleans.md`.

## Appendix — probe recipe

```
%TEMP%\geom_probe_m4d5a\probe.cpp
cl /nologo /std:c++20 /EHsc /O2 /I D:\ai_geometry\include probe.cpp /Fe:probe.exe
probe.exe 1e-5
```

The probe builds the teardrop section from raw `ProfileSegment` values (two quarter
arcs `r = 1` about the origin, two cubics), extrudes it with
`extrude_curved_profile`, builds the box with `make_box`, and calls
`boolean_solid_curved` with `SolidBooleanOp::intersection`.
