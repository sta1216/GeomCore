# M4i - Plane cuts along NURBS patch seams

Status: implemented; verified.

Branch: `sdd/m4i-planar-seam-cuts`.

## Problem

The M4h fixture (a closed rational-circle prism, radius 1 and height 2) is cut
by a box whose face `x = 0` passes through the prism's vertical patch seams at
`y = -1` and `y = +1`:

```
boolean_solid_curved(NURBS prism, box {0,-2,-1}..{2,2,3}, difference)
  -> fragment representative lies on the other solid
```

At tolerance `1e-5` the intersection curve lies along an existing seam edge.
`split_face_curved` still accepts that chain as a cut because
`trim_face_uv_inside` counts points on a ring as inside, so the arrangement
shaves a sliver off the loop (`area 1.84671e-9`, four vertices) and classifies
the sliver against the other solid. At `1e-7` the chain instead survives as a
straight edge whose curve payload comes from the wrong side of the seam:
the kept NURBS patch spans `x < 0` while the adopted 673-control curve has
points at `x > 0`. Tessellation then rejects the edge as off the NURBS
surface. After filtering the boundary chain, the box face and the prism patch
still disagreed on the seam edge: the box carried a dense chart curve while
the prism described the edge as a plain chord.

## Design

D1. **Drop boundary-hugging cuts.** `trim_face_chain_on_boundary` in
`trim_face.hpp` returns true when every chain vertex and every segment midpoint
is within `snap_radius = max(tolerance, 1e-12 * extent)` of a face boundary
ring (`trim_face_uv_on_ring`). `split_face_curved` removes such chains before
building the arrangement. A genuine chord across the face keeps its midpoint
away from the boundary and stays.

D2. **Keep cut curves index-aligned.** In `boolean_solid_curved`, every accepted
cut pushes a curve or an invalid placeholder, so `cut_curves[i].size()` matches
`cuts[i].size()`. Before splitting a face, the driver asks
`trim_face_boundary_cut_mask` (same uv loops and snap radius as the splitter)
which cuts are boundary-only, drops them from the split input, and removes
their curves from the healing list. A dropped seam cut therefore cannot attach
its own charted curve to the unchanged boundary edge. The mask is computed for
every face with aligned cuts, not only NURBS faces.

D3. **Prefer exact straight seam edges during healing.** The donor operand's
degree-1, two-control-point NURBS edges are appended to the healing curves
before the face's own cut curves. A surviving cut chain that follows an
existing seam recovers the exact straight segment instead of a dense curve
charted on the opposite side of the seam. The face's own curved boundary edges
degree two and above are still appended after the cut curves.

D4. **Accept a straight payload on one side of an edge.** The assembler's new
`assemble_curved_straight_payload` accepts a NURBS payload when it is a
degree-1, two-control-point segment whose endpoint order (forward or reversed)
matches the shared edge within `max(8 * tolerance, 1e-12)`. The compatibility
check allows this only when exactly one side has a NURBS payload; two NURBS
payloads still have to pass `assemble_curved_same_curve`.

## Verification

- New regression case `plane through a NURBS seam cuts the closed-section prism`
  in `tests/unit/boolean_nurbs_closed_nurbs_chain_test.cpp`: difference and
  intersection produce 5 faces / 9 edges / volume pi; union produces 10 faces /
  21 edges / volume `32 + pi`; topology is valid, volumes agree within relative
  `1e-9`, and all three mesh watertight at deflection `1e-2`.
- The M4h probe (radial cylinder through the prism), the cone probe (teardrop
  prism and cone at `1e-5`), and the M4h test file stay green.
- Targeted suites: M4h file 5/5, boolean NURBS 40/40, cone 12/12, trim / split /
  assemble / tessellation 151/151.
- Full Release suite: 1,400 cases / 944,128 assertions, 2 skipped, 0 failed
  (~14 min).

## Limits

- A box whose caps are coplanar with the prism caps is still refused
  (`coplanar face contact is not supported yet`).
- A tangent box cut still fails to converge, and a thin slab / through-knot cut
  still takes a long time and can touch itself along an edge; those are
  separate from the seam-crossing case fixed here.
- The boundary check visits every boundary segment for each chain point, so
  the dense-rim fixtures do more work than before; the existing trimmed tests
  still pass and the new check only runs on faces that carry cuts.
