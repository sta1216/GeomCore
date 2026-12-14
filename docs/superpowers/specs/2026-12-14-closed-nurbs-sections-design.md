# Closed NURBS sections for prismatic solids (M4f)

Status: implemented (2026-12-14) in
`include/geom/brep/curved_section.hpp`
(`curved_section_split_closed_nurbs` plus the re-entry in `curved_section_build`)
and `tests/unit/curved_section_closed_test.cpp`. Supersedes the milestone title
"periodic NURBS charts" from the M4e hand-off: the audit below shows the
producer-side gap is a single closed NURBS section curve, not a chart that is
wide in u.

## Context

M4e (`f7b785b`) closed the NURBS gap on the heal side: `heal_brep` accepts NURBS
carriers, measures residuals per edge, and re-spans pcurves. The two open items
it left were periodic NURBS charts (the u domain > pi refusal in `face_uv.hpp`)
and the thin-shell volume fixture.

The audit that was meant to start the periodic-chart milestone found that the
pi cap is not reachable from any library producer:

* every `NurbsSurface` built by this tree normalises u to `[0, 1]`
  (`include/geom/brep/curved_section.hpp:176-182` for profile curves,
  `curved_section_wall_patch_between` for the wall patches), so
  `u_high - u_low` is 1 and never exceeds pi;
* `FaceUvProjection::periodic_u()` is unconditionally false for NURBS
  (`include/geom/brep/face_uv.hpp:100-106`), so no consumer treats a NURBS face
  as periodic even when its chart closes (`fixture_arc_patch(1.0, 2*pi)` is such
  a chart: first and last control rows coincide);
* the only sources of a wide chart today are foreign surfaces handed to the
  public `NurbsSurface` constructor; the tree has no importer.

What the audit did find is the real producer-side gap: a section that is a single
closed NURBS curve is refused outright, and the reason is documented at
`include/geom/brep/curved_section.hpp:26-29`:

> a section that is a single closed NURBS curve is accepted by
> `validate_curved_profile` but rejected here, because the caps need at least
> three loop points and the tree has no exact NURBS curve splitter yet.

M4e removed the second half of that sentence: `nurbs_curve_segment`
(`include/geom/curves/nurbs_curve_segment.hpp:109-166`) now returns the exact
restriction of a curve to any `[t0, t1]` inside its domain, by raising knot
multiplicities to full and re-normalising the control net. That is exactly the
splitter the limitation wanted.

Measured: a degree-1 closed polyline circle (9 control points, domain `[1, 9]`,
`start == end`) passed to `extrude_curved_profile` returns
`Errc::unsupported`, "extrude_curved_profile: a single closed NURBS curve
section is not supported" (`curved_section_build`, `curved_section.hpp:254-256`).

## Design

A closed NURBS section becomes an ordinary multi-segment section by splitting it
at its own interior knots before any wall or cap is built.

D1. Detection. In `curved_section_build`, a profile with exactly one segment
whose flag is `is_nurbs` and whose projected start and end points coincide within
`tolerance` is a closed section.

D2. Split. Take the unique interior knot values of the segment curve in
`(domain.first, domain.second)`, in increasing order. With `k` such values the
curve splits into `k + 1` pieces; each piece is
`nurbs_curve_segment(curve, a, b)` and is assigned `start`/`end` from the piece
evaluated at its own ends. A curve with no interior knots (a single Bezier span)
cannot produce three loop points and is rejected with the existing degenerate
message instead.

D3. Winding. The split segments enter the ordinary pipeline, so
`curved_section_signed_double_area` and the reversal in `curved_section_build`
work unchanged: a clockwise input is reversed into the canonical loop.

D4. Walls and caps. Nothing changes. Each split piece becomes one wall patch and
one cap edge; the caps now see `k + 1 >= 3` loop points, which is what the
limitation asked for. Joint parameters are exact because the pieces share the
split knots and each wall re-normalises u to `[0, 1]` independently.

D5. Loft. `loft_curved_sections` gets the same pre-pass on both sections. The
ruled walls pair segments by index, so the two sections must split into the same
number of pieces; a mismatch falls to the existing "loft_curved_sections:
section structures must match" check, which is `Errc::unsupported` and does not
name the counts (a name-the-counts message was planned but the structural check
already covers the case; it is left as a possible diagnostic improvement).

D6. Edge cases. A closed curve whose start and end differ (a genuinely open
curve passed as one segment) keeps the current unsupported message. A closed
curve with fewer than two interior knots (one or two spans) is degenerate for a
cap and is rejected with "curved_profile: section is not a simple loop".

## Non-goals

* Charts wider than pi in u, and closed charts treated as seam copies. No
  producer creates one and there is no importer, so the `face_uv.hpp:315-331`
  cap stays and the design note for it is not started.
* The thin-shell volume fixture: it is a test fixture limitation, not a
  production path, and is left in the M4e hand-off.
* Booleans through a closed NURBS prism. The boolean driver refuses a closed
  NURBS cut chain outright ("boolean_solid_curved: closed NURBS cut chains are
  not supported yet"), and a coplanar box cutter that avoids the closed chain
  hits "boolean_solid_curved: fragment representative lies on the other solid"
  or stalls, because the cut plane passes through section vertices. That is a
  boolean-kernel gap, not a section-splitting gap, and it is recorded for a
  later milestone.

## Tests

1. Extruding a closed rational-quadratic circle section (four quarter arcs,
   domain `[0, 4]`, `start == end`) yields a valid solid whose volume matches
   `pi r^2 h` within `1e-6` relative, whose tessellation is watertight, and
   whose `heal_brep` is a no-op.
2. A degree-1 closed polyline circle splits into its spans and extrudes; its
   volume equals the polygon area times the height.
3. A clockwise closed circle section is reversed into the canonical loop and
   produces the same volume as its counter-clockwise mirror.
4. A closed section with a single span is rejected with the degenerate message.
5. `loft_curved_sections` between a closed circle section and an equally split
   closed section of a different radius rules correctly (checked by the loft
   frustum test); a mismatched split count is rejected by the existing
   structural check.
