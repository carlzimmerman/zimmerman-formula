# LCC12 frozen criteria: the Lean proofs that were still open for the action on record

2026-12-26, on Carl's request (2026-12-26): the action on record is taken as it stands, and the open Lean proofs about it are finished. Committed alone with [LCC12_Statement.lean](LCC12_Statement.lean), before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0, a0 > 0, threshold and eps, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

## 1. What was open

The action on record since 26 December is [STA1](../../closure_2026_12_25/STA1_a_push_that_redshifts/RESULT.md)'s push with [OWH13](../../closure_2026_12_25/OWH13_a_clock_that_keeps_even_slices/RESULT.md)'s even clock. The page on [the whole theory](../../closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md) says of its proofs:

- **at rest** it is the action of 25 December with lam = 0 "because the helper is then zero; this last step is by hand and computer algebra";
- **the expanding universe, small ripples and gravity waves** (LCC3 to LCC6) "are proved for RFM3's action; for the one now on record they rest on computer algebra and work by hand".

This lane is about these two and nothing else. The count of short ripples around any state is [LCC11](../LCC11_two_waves_and_nothing_else/FROZEN_CRITERIA.md)'s, one push and one clock per slice is [OWH15](../OWH15_one_answer_proved/RESULT.md)'s. **Not blind:** the answers were known from the computer algebra, and I worked the proofs out by hand before writing this page.

## 2. The targets, in words

The action is LCC11's `dens`, in all ten parts of the metric. That this is N sqrt(h) (R3 + k_ij k^ij - k^2) as the record writes it is what LCC11's S1 says; S1 is frozen there but was not proved yet when this page was written, and this lane rests on it for that one identification.

| | statement |
|---|---|
| E1 | for fields at rest, the helper too, the action on record is LCC8's with lam = 0 and one more term, the helper's |
| **E2** | **at rest, without shift, the helper does nothing:** one that spreads nowhere adds nothing in any metric; and where the clock rests with the body (no shift), varying the helper asks exactly that it spreads nowhere |
| E3 | exact at any strength of gravity, whatever the helper is: the flux starts on calm charge alone, and push and pull balance |
| E4 | the slow limit of the action, all ten parts of the metric and the helper free |
| **E5, E6** | **the law of galaxies** for a lone body of any shape at rest, from this action, whatever the helper is as long as its slopes are bounded; and such bodies exist, with helper zero |
| **E7, E8** | **the expanding universe:** the action allows uniform space if and only if the size obeys the textbook's two equations of cold matter and Lambda, without push, and the helper spreads nowhere; that history exists and is the only one |
| **E9** | **the equations of every small ripple** of that universe, of any shape and length, in all fields and the helper at once |
| **E10, E11** | **the even clock takes no ripple away and adds none:** the ripples are those of ordinary gravity with cold matter, told on slices that expand evenly; each of one wave number can be told so, and by exactly one reading of the clock with that wave number |
| **E12** | **how matter gathers:** one potential for matter and light, Poisson's equation with the full G, every kind of cold matter alike, d'' + 2H d' = 4 pi G rho d at every length; such waves exist for every start |
| **E13** | **gravity waves** obey the textbook's equation, never pass light, and arrive with it, in empty space, with Lambda, and with matter |
| **E14** | **there is nothing else that matter or light can feel** among ripples of one wave number: with matter the same at one time, two of them differ by a gravity wave, up to names; in still empty space each is, up to names, a gravity wave that rings at light's frequency. "Up to names": other names of the places, rings without divergence in P, Q, zeta, xi and the helper, and a slide of each stream's even sheet along itself that never changes |

## 3. What counts

- **PROVED:** E1 to E14 as frozen, no `sorry`, only Lean's three standard axioms, and every file they rest on compiled again from source at the end.
- **PART PROVED,** with the names of those that are missing. A statement found false is said to be false and is not quietly changed; a corrected one stands beside it under a new name.
- **Altered statements, each to be proved false in Lean** (F1 to F5): the clock's reading is nothing real; a helper without bound still spreads nowhere at rest; calm charge counts as a source of the law; the old clock's number still stands in the expansion; a helper without bound still spreads nowhere in the universe.
- At the end wrong proofs and single changes of the frozen text are tried; each must be refused.

## 4. Done before this page was committed

- [lcc12_known.py](lcc12_known.py) holds the formulas against the action itself: k_ij in the place of K_ij with numbers; the slow limit from the metric's definition; every equation of E9 from the record's N sqrt(h) (R3 + k_ij k^ij - k^2) to second order, for ripples along one direction in all ten parts of the metric, the helper and two streams; the identity behind E10 in three directions; the change of clock of E11; a growing wave of matter put into E9 and E12; the history of E8; the cases against F1 and F5. All pass ([output](lcc12_known.out)); with wrong formulas put in it fails ([output](lcc12_known_MUTATE.out)). This shows the statements to be likely true. It proves nothing.
- **An independent reader** (a second agent that had no part in the draft, told to find what is false, empty or said too strongly) attacked the statements before this commit. It found no formula false or empty. It found words that said more than their formulas, in the header and in E2, E5, E11 and E14, and that E14 (b) and (c) did not name the helper; all of this was mended before this commit. By its own algebra it checked the identity behind E10 for two streams and any direction, E11 in every equation, the case against F5, and E14 (b)'s density part. **To test the statements it also wrote Lean proofs of E1, E2 (a), E3 and the formula of E8 (a), and they compile: for these four this page does not come before every proof.** It had not finished when this was committed: E4 and the swirls in E14 (b) it had checked by hand only, E9 by algebra for ripples along one direction and by hand for the rest. What it finds later is told in RESULT.md.

## 5. What no word here says

- **Not that the theory is right.** The three failures on record stand (small satellites, the Milky Way, galaxies in clusters). Nothing here touches kappa, 5.41, the threshold or eps, which are put in by hand. That the push matches the weight as the law needs is written into the action, not explained ([WPW1](../WPW1_why_the_push_matches_the_weight/RESULT.md)).
- **No win over ordinary gravity:** in the expanding universe and its small ripples this action does what ordinary gravity with cold matter does, and E10 says exactly that.
- **"Small" means to first order** in the ripple's height. Nothing is said about how a large ripple goes on, about stability at any size, or that solutions exist for all time.
- **How "the helper has no even part" is read here:** the helper is bounded on every slice (E2, E7, E8, E10), or is made of one wave number (E10 to E14). Without that it can spread evenly over all of space, and F2 and F5 are to show that this is no mere form.
- **E12's growth** is that of cold matter in the uniform universe as long as ripples are small. The theory's push is off there; it works inside galaxies, not here.
- **E14** speaks of one wave number at a time. Ripples of other shapes are sums of such ones, but no sentence about sums is proved. The numbers that belong to all of space at once (q = 0) are left out.
- **Matter means cold streams.** Light, gas with pressure and the insides of stars are not in here.
- **At rest** the metric's change in time is left out, and matter is held where it is except calm charge; ordinary matter is free to be held up by its orbits or its pressure. No orbit is computed.
- Lean checks the proofs, not the reading of the action.

Expected, written now: E1 0.97, E2 0.95, E3 0.97, E4 0.93, E5 0.95, E6 0.95, E7 0.93, E8 0.93, E9 0.92, E10 0.92, E11 0.9, E12 0.92, E13 0.93, E14 0.9; F1 to F5 false 0.95.

Termination line: LCC12; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
