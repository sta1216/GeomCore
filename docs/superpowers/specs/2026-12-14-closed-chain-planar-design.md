# M4g - Closed cut chains on planar faces of NURBS-bounded solids

Status: proposed for implementation, owner asked to continue after M4f.

Branch: `sdd/m4g-closed-chain-planar`. Ledger: `.superpowers/sdd/2026-12-14-closed-chain-planar/progress.md`.

## Problem

M4f made a closed NURBS section extrude to a prism, but the natural next call on
that prism fails:

```
boolean_solid_curved(prism, cylinder_coaxial, difference, 1e-7)
  -> unsupported: boolean_solid_curved: closed NURBS cut chains are not supported yet
```

The refusal is raised on a **planar** cap face: the cut loop the cylinder leaves
on a cap is a circle, and a circle is a closed chain. Nothing about that chain
needs a NURBS payload. The refusal fires anyway because the driver's
`nurbs_chains` flag is a property of the *call*, not of the face:

`include/geom/brep/boolean_solid_curved.hpp:2976-2977`

```cpp
const bool nurbs_chains =
    detail::curved_boolean_has_nurbs(infos_a) || detail::curved_boolean_has_nurbs(infos_b);
```

Every closed chain in either operand's face pair is then refused
(`:3219-3225`, `:3247-3253`) and, worse, the analytic path that already handles a
closed chain on a plane is skipped: the same flag also decides whether the cut
payload is built as a degree-1 NURBS chain
(`:3231-3239`, `:3256-3264`), which for a closed circle would produce an open
curve with two coincident ends — the assembler then reports
`boolean_solid_curved: result touches itself along an edge`.

## Evidence

* Closed chains on planar faces already work in the analytic lane. Probe:
  `box(-1.5..1.5, -1.5..1.5, -0.5..1.5) intersect cylinder(axis z, r 0.5, h 6)`
  returns 3 faces / 3 edges and volume `1.570796` (`pi/2`), i.e. the cylinder
  clipped to the box, with the two cap circles as closed chains.
* The refusal is what blocks the M4f prism, not the SSI or the assembly: with the
  two gates below relaxed in a temporary header copy, the prism (radius 1, height
  2) against a coaxial cylinder (radius 0.5, height 4, protruding both ends)
  yields:

  | op | result |
  | --- | --- |
  | difference | 7 faces, 15 edges, volume `4.712389` = `1.5 pi` |
  | intersection | 3 faces, 3 edges, volume `1.570796` = `0.5 pi` |
  | union | 10 faces, 18 edges, volume `7.853982` = `2.5 pi` |

  The union is the prism plus the two protruding cylinder stubs, which is why its
  face count is ten rather than six.
* Relaxing only the refusal (not the payload) fails with
  `boolean_solid_curved: result touches itself along an edge`, which pins the
  payload build as the second half of the fix.

## Design

D1. Gate the closed-chain refusal on the chain's own face. Replace
`nurbs_chains && detail::curved_boolean_chain_is_closed(face, kept, tolerance)`
with
`std::holds_alternative<NurbsSurface>(*face.surface) && detail::curved_boolean_chain_is_closed(...)`.
A closed chain on a NURBS chart keeps the refusal (no periodic payload exists);
a closed chain on a plane, cylinder, cone, sphere or torus face follows the lane
that already handles it.

D2. Gate the NURBS cut payload the same way. The `if (nurbs_chains)` payload
build becomes
`if (nurbs_chains && (std::holds_alternative<NurbsSurface>(*face.surface) || !chain_is_closed(...)))`,
so a plane face's **closed** circle in a NURBS call keeps its analytic healing
instead of a degree-1 chain, while an **open** cut chain of a NURBS call still
gets the curve payload it always had, and an all-analytic call never builds one.
Two intermediate gates failed: a plain per-face gate broke 21 existing NURBS
boolean cases with
`split_face_curved: an open cut endpoint is not on the face boundary` (their open
cuts on analytic faces depend on that payload); dropping the `nurbs_chains`
guard also broke 27 trimmed-domain / trimmed-tessellation cases
(`trimmed_domain_test.cpp:36` `REQUIRE(result.has_value())`), because an
all-analytic call then built a payload it never had. The `snap_circle` healing
already runs for analytic faces.

D3. `nurbs_chains` stays a per-call flag for the one remaining decision it
serves: whether a flipped curved fragment can be baked (`:3024`). A cylinder
wall of an analytic cutter is flipped only when the call carries NURBS
fragments, and that exemption must remain per-call.

D4. The refusal message stays for a closed chain on a NURBS face. No test
currently asserts it (the M4d-5c audit noted the same); the new test file pins
the three positive operations instead.

## Tests

`tests/unit/boolean_nurbs_closed_chain_test.cpp`, one closed rational circle
section fixture (same control net as `curved_section_closed_test.cpp`), prism
radius 1 height 2, coaxial cylinder radius 0.5 height 4:

1. difference: 7 faces, 15 edges, volume `1.5 pi` within `1e-6` relative;
2. intersection: 3 faces, 3 edges, volume `0.5 pi`;
3. union: 10 faces, 18 edges, volume `2.5 pi`;
4. every result validates topologically and tessellates watertight at `1e-3`;
5. a repeat call is bit-identical (determinism), as the other curved boolean
   suites require.

## Performance

The first correct result took 566 s. Stage timing inside `split_face_curved`
showed the cycle loop costs 239 s per cap and, inside it,
`triangulate_polygon2` costs 189.7 s for two faces: the cap rim is the closed
rational circle chorded at the call tolerance, which is 32768 points at 1e-7,
and ear clipping such a ring is O(n^2). The cycle representative (only used for
the parent/child containment test) is now the vertex centroid when it is inside
the ring, which is O(n) and true for a convex ring (a densified rim, a cut
island); a non-convex ring keeps the exact triangulated triangle centroid. The
per-face split drops to 1.3 s and the five cases run in 49.6 s. A timing test
guards the regression with a loose 60 s bound.


## Non-goals

* A closed chain on a NURBS chart (seam payload plus shared seam vertex). Still
  refused, still the next boolean milestone after this one.
* Coplanar cut planes that pass through section vertices
  (`fragment representative lies on the other solid`). That is the M4d-5a
  representative fallback, unrelated to closed chains.
