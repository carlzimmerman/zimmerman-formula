# Brief for the judges of kappa_1000

You did not write the rows you judge. Read `BRIEF_FOR_WRITERS.md` (what an idea must be) and `FROZEN_CRITERIA.md`, sections 2 to 5. Then `RECORD_SHORT.txt` and `RECORD_EXTRA.txt` once, completely: every earlier attempt, about 1,040 rows. The list must be 1,000 routes ON TOP of these.

For each row give one mark:
- **R** already on the record: same premise and same way of tying a0 to the vacuum as a row of either record file. Name it. Same field of physics is not enough.
- **D** repeats another row of the new list in substance (premise and tie the same; only a number, a dimension, a shape or a kind of statistics differs). Name the row that stays: the one with the better chain.
- **X** wrong: units or signs do not work, or the chain cannot start, or a well-known fact kills it with no work needed, or the row is empty talk. One clause why. A route that is merely unlikely, or that fails only after a calculation, is NOT X.
- **F** kept, a choice is still free (the number depends on something the premise does not fix).
- **C** kept, a definite calculation with nothing left to choose, not done.
- **N** kept, ends in a number and nothing was chosen on the way. Be hard: look for a second reading of the same premise that gives another number; if you find one, it is F.

And a **worth** from 0 to 3: how much you would like to see it worked on, whatever number it gives. 3 is rare (at most 1 row in 40): a real reason why the push and the vacuum energy are one thing, a definite calculation, and nothing obvious against it. Closeness to 1/2 must not enter; do not work out kappa.

And the **tie**: in what way the chain makes the push and the vacuum energy one thing. One word:
SAME (both are one field, one constant or one term of an action), SYMM (a symmetry, a duality or an identity links them), TOPO (an integer, a winding, an index, a quantised flux), BOUND (a limit is reached), EDGE (a threshold: just stable, just unstable, just formed), BALANCE (two energies, pressures or flows are equal), RATE (a rate equals the rate of expansion), UNIV (a universal ratio: critical point, random ensemble, average), BEST (an optimum), MATCH (a boundary condition, a join, a whole history).

**Repeats across fields.** You see only your own fields in full. Order of the fields: QINF FOUND SOFT ELAST FLUID NONEQ CRIT QMAT CHANCE GEOM GAUGE GRAV QGRAV PART COSMO GLOBAL OPT SELF OWN MATH. If a row of yours repeats a row of another field, mark yours D only when that other field stands earlier in this order; if it stands later, leave yours: the other judge will mark theirs. Look the other row up before you decide (`ideas/FIELD.jsonl`, line number). A **joint** row (numbers after the first 65 of a field, files `ideas/FIELD_joint.jsonl`, counted on from the first file) names two parents. It is a repeat only if one parent already holds the whole chain; if it closes something the parents left free, it stands on its own.

Be fair and unmoved: a high share of R, D or X is fine if true, a low one too.

Write `marks/<name>.json`: {"ID": ["mark", worth, "row named or short reason or empty", "TIE"], ...}, every row exactly once. IDs are FIELD-NNN by line number in `ideas/FIELD.jsonl` (first line = 001). `alike.json` lists for every row its three nearest rows of the new list and of the record by wording: a help for finding repeats, not a verdict. Commit nothing, change no idea.
