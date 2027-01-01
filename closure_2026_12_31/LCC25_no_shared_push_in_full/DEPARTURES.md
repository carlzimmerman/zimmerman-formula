# LCC25 departures from the frozen page

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.

[FROZEN_CRITERIA.md](FROZEN_CRITERIA.md) is unchanged since its stamp. No target was dropped or made weaker. What is different:

1. **T3 and T4 ask less than planned.** The energy needs one continuous slope, and only on an open set that holds the values of the flux. The plan had two slopes. Two are used in T2 alone, for the quadratic bound.
2. **T6, a correction to the plan.** The plan asks for the condition on the energy under which the host's push drops out, and expected that the coupling between the halos has to be nil. The condition is weaker: the energy must have no slope in the satellite's flux at the host's fluxes, where the satellite's flux is nil (`host_push_gone_iff`). A sum of separate terms does it. So does any coupling that is even in the satellite's flux (`even_lets_go`), and some of these are no sum of separate terms (`a_coupling_that_lets_go`).
3. **Added under T6:** an energy that is blind to the numbering of the fluxes and has a slope at the host's fluxes gives the satellite the host's whole push (`whole_push_if_numbering_is_blind`, `no_push_by_labels_alone`). VN6, claim 1, had this by numbers.
4. **Added under T5:** not one energy that is not quadratic, but every energy that is smooth and stiff at the host's flux has such a satellite (`setting_for_every_energy`), the law at rest on record among them (`record_law_not_empty`).
5. **Added under T8 (b):**
   - no fall-off has to be assumed if the satellite's own field has finite energy (`net_push_finite_energy`);
   - the class written as "every rising curve, jumps allowed" (`no_shared_push_any_curve`), with the curve on record and its threshold in it;
   - the class written as "every continuous curve that starts at nil", which may also fall (`no_shared_push_continuous_curve`), with the curve of the rules page in it.
6. **Added under T4:** a satellite whose cold part is only partly calm (`no_shared_push_partly_calm`). This takes one idealisation of the frozen page away.
7. **Added under T8 (a):** the finite cube exactly (`net_push_exact`), and beside Lean a small estimate by numbers of how large the surface term is for a real satellite (`how_even.py`). It is an estimate and no proof, and it is not part of what `check.py` checks.
8. **T7 (b), as foreseen on the frozen page:** the charge of the counterexample is not integrable. It shows that the surface term does not die for a flux like `1/|x|`. It does not show that T3 fails for an integrable charge with such a flux.
9. **The sabotage is in two files,** `LCC25_Counterexamples.lean` for (a) and (c), `LCC25_SlowFallOff.lean` for (b), to keep each compile short.
10. The distance in `far` and in the cubes is the largest coordinate, not Euclid's length. Written with Euclid's length, `K` changes by a factor of at most 5.2 and nothing else does. The pulls in T4 are compared by Euclid's length (`len`).
11. A first trial of `check.py` ended in FAIL: a slip in its own count of all declarations, not in a proof. The count was rewritten. A second run was stopped by hand, because a file was added. The run that is kept is the third.
