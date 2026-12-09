# TVS1 erratum (2026-12-09): the rectangle argument was backwards; the result holds on real points

Found by an outside audit that Carl pasted into chat on 2026-12-09. Its files are copied in
`closure_2026_12_09/VFR1_speed_free_regrade/audit_2026_12_09/tvs1/`. TVS1_RESULT.md is not edited.

## What was wrong

TVS1_RESULT.md, section "Why the infeasibility is a kill", says that a function failing on ALT1's rectangles must
also fail on the per-object points inside them. That implication runs the wrong way. The points are a subset of the
rectangles, so they impose fewer constraints, and a screen could fail on the rectangles yet fit the actual objects.
The rectangle result alone does not cover the per-object version.

## What the audit found on the actual objects

`check.py` reran the same linear-programming test on source-derived points:

- 6 Solar System planets;
- 315 wide-binary size and mass pairs;
- Pal 4's own size and mass pairs;
- 48 dwarf points;
- 153 SPARC outermost points.

The constraint is the same frozen 0.02 threshold. The smallest slack needed, for 2-D degrees 1-6:

| reading | slack needed (tolerance 0.02) | word |
|---|---|---|
| rectangles (TVS1's test) | 0.50, 0.50, 0.49, 0.48, 0.44, 0.40 | infeasible |
| actual objects, canonical and alt | 0.50, 0.49, 0.49, 0.47, 0.43, 0.40 | **infeasible** |
| Pal 4 treated as boosted (information) | 0.39, 0.33, 0.22, 0.13, 0.11, 0.06 | infeasible |

**TVS1's word holds on the actual objects at degrees 1-6.** The reason given for it was wrong; the narrower result
stands.
