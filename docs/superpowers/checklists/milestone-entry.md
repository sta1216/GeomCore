# Milestone entry checklist

Run this **before** writing a milestone's tasks, when the spec is agreed and the
target code path is known. It takes 30-60 minutes and its output becomes
`## Task 0` of the plan. It exists because M4d-5c lost a milestone to four things
that were all knowable at planning time: five deliberate refusals on the cone
path, two acceptance criteria that the code could not meet, an ADR whose
re-evaluation trigger had already fired, and a representation choice (pcurve
polygons) that no acceptance sentence mentioned.

## Gate 1: refusal surface

Grep the target path for deliberate refusals and list every one.

```
rg -n "unsupported|not supported|deferred|only support|not yet|must be" \
   include/geom/brep/boolean_solid_curved.hpp include/geom/brep/assemble_curved.hpp \
   include/geom/brep/split_solid.hpp include/geom/brep/tessellate.hpp
```

Deliverable in the plan, one row per site:

| site | condition | rationale | fate (remove / widen / keep) | task |
|---|---|---|---|---|

Rules: a refusal that is not in the fate table is a hidden task; "keep" needs a
reason that is true of the *new* inputs, not of the old ones.

## Gate 2: acceptance feasibility

For every acceptance sentence in the plan, write the command (or the code
reading) that proves it, and run it for fifteen minutes.

- If it cannot be proven in fifteen minutes, either the sentence is a design
  task in disguise (cut scope now), or it must be renegotiated with the user
  **before** the tasks are written.
- Record the achievable floor by measurement, never by derivation. A threshold
  copied from an older milestone ("1e-9, like the cylinder") is a guess about a
  different pipeline; pin it only after a sensitivity table exists (tolerance
  sweep, sampling sweep, at least two operand shapes).
- M4d-5e examples: "identities 1e-9" is feasible only if both bodies use the
  same point list for every non-cut coedge (measured floor today 6.39e-06 with
  differing polygons); "lanes keep their thresholds" is proven by the current
  green lanes plus the plane-cap regression check in Task 3.

## Gate 3: ADR triggers

List the ADRs whose "重新评估的触发条件" section matches this milestone's inputs.

- If one matches, decide: this milestone performs the re-evaluation, or the plan
  states why it does not.
- M4d-5c matched ADR-0027 (trimmed tessellation) and ADR-0033/0036 (trimmed
  holes / cone sag); the trim refusal was documented, the tessellator gap was
  noticed one milestone late, so both are now first-class plan items.

## Gate 4: representation contract

Five to ten lines in the plan:

- which quantities are authoritative (stored pcurve polygons, boundary curves,
  analytic surfaces) for every consumer that computes a number (volume, mass
  properties, tessellation);
- which invariants depend on representation choice (all volume identities do,
  because the reader integrates the pcurve polygon);
- where a payload is shared and where it is re-sampled, with file:line;
- the rule that follows: if two bodies must agree on an untouched face, they
  must store the same point list; re-sampling at any tolerance is a different
  polygon and a different number.

## Plan-shape check

- every task has: command, expected numbers, failure triage;
- thresholds are measured (Gate 2) and the sensitivity table is in the ledger;
- every volume/mass invariant names at least two operand shapes and one
  cross-body assertion (same face, two bodies, equal contribution);
- the lane build is clean (fresh build dir, or counters checked against
  `build-rel` freshness) and the bench target exists in the build the plan names;
- a probe needed for diagnosis is either committed as `geom_diag` or its recipe
  is in the ledger.

## Where the results live

Plan `## Task 0` (the four gates, with the tables filled), ledger entry
"process improvements" pointing here, and the acceptance sentences amended if
Gate 2 changed them.
