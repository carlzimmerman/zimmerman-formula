# LCC12 result: for the action on record, what was still by hand about galaxies at rest, the expanding universe and its small ripples is proved in Lean, fourteen of fourteen

2026-12-26. **Word: PROVED.** All fourteen statements hold exactly as [frozen](LCC12_Statement.lean) in aed7afb4d1, and all five altered ones are proved false. **For four of them the freeze did not come before every proof:** an independent reader had proved E1, E2 (a), E3 and the formula of E8 (a) while testing the statements, as the [rules page](FROZEN_CRITERIA.md) says. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0, a0 > 0 and eps > 0 and every threshold (the law of galaxies: every one below a0; the ripples: every one that changes with the mean charge without jumps), so for both footings alike, never pooled. Cold dark energy, never a particle. No data were read.

**In plain words.** The [action on record](../../closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-26_EVEN_CLOCK_ON_RECORD.md) is [STA1](../../closure_2026_12_25/STA1_a_push_that_redshifts/RESULT.md)'s push with [OWH13](../../closure_2026_12_25/OWH13_a_clock_that_keeps_even_slices/RESULT.md)'s even clock. It is taken here as it stands. Of four things about it the record said "by hand" or "by computer algebra": that the clock's helper field does nothing at rest, the expanding universe, its small ripples, and gravity waves. All four are now proved, with all ten parts of the metric and the helper free:

> - **At rest,** where nothing drags the frame along, the even clock changes nothing. The law of galaxies follows from the slow limit of the whole action.
> - **The universe,** uniform and flat, expands as the textbook says for cold matter and Lambda, and in no other way.
> - **Its small ripples** are those of ordinary gravity with cold matter. Matter gathers by the textbook's law, and gravity waves run at light's speed. In a ripple of one wave number, whatever matter or light can feel is put there by matter itself, its swirls included, or is a gravity wave.

**What that is worth.** It shows that in these cases the clock and its helper spoil nothing. It is no sign that the theory is right: in the expanding universe and its small ripples this action does what ordinary gravity with cold matter does, and the three failures on record stand.

## What is proved

"The helper" is the field that keeps the expansion even over each slice; only how much it spreads stands in the action. "Theta" is how fast the slices expand. "Shift" is the frame dragged along. "Calm charge" is cold dark energy whose calm no fast meeting has broken; it is the source of the flux, and the flux makes the push. The "edge" is the pull where the law begins, a0 D0/(1 - D0) with D0 the threshold in units of a0. The law's function is mu(s) = s/(1+s) - eps, eps a small number put in by hand ([LCC1](../../closure_2026_12_24/LCC1_calm_charge_in_lean/RESULT.md)).

| | in words | file |
|---|---|---|
| E1 | for fields at rest, the helper too, the action on record is [LCC8](../../closure_2026_12_25/LCC8_the_law_from_the_action_on_record/RESULT.md)'s with lam = 0 and one more term, the helper's | [Rest](LCC12_Rest.lean) |
| **E2** | **at rest, without shift, the helper does nothing.** One that spreads nowhere adds nothing, in any metric. Where the clock rests with the body, varying a bounded helper asks exactly that it spreads nowhere | [Rest](LCC12_Rest.lean), [Helper](LCC12_Helper.lean) |
| E3 | exact at any strength of gravity, whatever the helper is: the flux starts on calm charge, less its even part, and on nothing else; and, without shift, push and pull balance wherever calm charge rests in a flux | [Rest](LCC12_Rest.lean) |
| E4 | the slow limit of the whole action, all ten parts of the metric and the helper free | [Slow](LCC12_Slow.lean) |
| **E5, E6** | **the law of galaxies,** for a lone body of any shape at rest in the slow limit: ordinary matter alone is the source of mu(g/a0) g wherever calm charge rests in a pull of at least the edge, whatever the helper is as long as its slopes are bounded. Such bodies are there, with helper zero; the one shown has the same pull everywhere and no end, so it is an example, not a galaxy | [Slow](LCC12_Slow.lean) |
| **E7, E8** | **the expanding universe.** In uniform, flat space the whole action allows the textbook's two equations of cold matter and Lambda, no push, and a helper that spreads nowhere, and nothing else. With matter and a Lambda above 0 that history is there, and it is the only one that grows | [Slice](LCC12_Slice.lean), [Expand](LCC12_Expand.lean) |
| **E9** | **the equations of every small ripple** of that universe, of any shape and length, in all fields and the helper at once | [More](LCC12_More.lean), [Total](LCC12_Total.lean), [Ripples](LCC12_Ripples.lean) |
| **E10** | **the helper does nothing there either.** The action allows a ripple if and only if ordinary gravity with cold matter allows it (with the push's fields beside it, which stay silent), the helper spreads nowhere, and theta's ripple is the same all over each slice. For one wave number the last only says how the slices are laid (E11) | [Between](LCC12_Between.lean), [Quiet](LCC12_Quiet.lean) |
| **E11** | **the even clock takes no ripple away.** Every ripple of one wave number can be told on such slices, by exactly one reading of the clock with that wave number | [Clock](LCC12_Clock.lean) |
| **E12** | **how matter gathers.** One potential for matter and light, Poisson's equation with the full G, every kind of cold matter alike, d'' + 2H d' = 4 pi G rho d at every length; d is the ripple of density that pulls, as [LCC4](../../closure_2026_12_24/LCC4_small_ripples/RESULT.md) writes it, far inside the horizon simply the density's own. Such waves are there for every start, for some time before and after | [Grow](LCC12_Grow.lean) |
| **E13** | **gravity waves** obey the textbook's equation, whatever ripple they are laid on. None is faster than light, in any universe of the theory; and in empty space, with Lambda alone and with cold matter alone, a packet arrives with light | [Waves](LCC12_Waves.lean) |
| **E14** | **nothing else,** among ripples of one wave number. With the density and the momentum of every stream the same at one time, two of them differ by a gravity wave at most; in still empty space each one is a gravity wave that rings at light's frequency; both up to names | [Else](LCC12_Else.lean) |

"Up to names" in E14: other names of the places, rings without divergence in P, Q, zeta, xi and the helper, and a slide of each stream's even sheet along itself that never changes.

**Five altered statements are proved false** ([False1](LCC12_False1.lean), [False2](LCC12_False2.lean)): the clock is nothing real, any slices will do (F1); a helper without bound still spreads nowhere at rest (F2); calm charge counts as a source of the law (F3); the old clock's number still stands in the expansion (F4); whatever a ripple does far away, its helper spreads nowhere (F5).

**Added after the freeze,** both found and proved by the second reader, because the first draft of this page said otherwise:

- In every universe with matter the action allows a **swirl of matter**. Its density stays even, it drags the frame along, and it is no gravity wave under any other names of places and times ([Swirl](LCC12_Swirl.lean)). Ordinary gravity has the same.
- In a small ripple beside matter, a helper that spreads alike all over each slice spreads by nothing, however fast it grows outwards, if two other fields of the push, zeta and xi, are bounded on every slice. So F5's example, which spreads alike everywhere, needs xi to grow outwards too ([Far](LCC12_Far.lean)). A helper that spreads unevenly, and ever faster outwards, is not shut out by this.

**Why it works, in short.** At rest and without shift theta is zero, so the helper stands in the action by its square alone, and its own equation leaves it no spreading. In the universe the equations of the clock, the drift and space are not independent: a sum of their slopes says that 12 pi G rho s less lap s/a^2, s being the helper's spreading, has no slopes in space. A bounded s then has none either, and a helper that is bounded on the slice cannot spread evenly over all of it; so s = 0. What is left is ordinary gravity and one condition on how the slices are laid, and that can be met by reading the clock otherwise, for each wave number in one way.

**Beside the older proofs.** [LCC3](../../closure_2026_12_24/LCC3_expanding_universe/RESULT.md) to [LCC6](../../closure_2026_12_24/LCC6_no_new_waves/RESULT.md) proved the expansion, the small ripples, the gravity waves and "nothing else" for RFM3's action, on record until 25 December. Its clock had a number, lam, which stood in the expansion and let ripples grow a little more (less than 1 per cent at lam = 0.001). Both are gone with lam. [LCC11](../LCC11_two_waves_and_nothing_else/RESULT.md), done on the same day, is about small and short ripples around any smooth state; this lane is about ripples of every length, around the even universe only.

## Checks

- [build.py](build.py) compiles all 132 files (LCC1 to LCC6, LCC8, LCC9 and LCC11's statements as far as they are used, and these) from source in an empty folder, with nothing compiled before: no `sorry`, 21 of 21 theorems on Lean's three standard axioms alone ([output](build.out)). It was run before the two added files were there; a new run compiles them too.
- 14 of 14 wrong proofs are refused, and a proof with a hole is seen ([list](LCC12_MUTATE.lean)). The frozen text changed in 16 places, one at a time: each time the proof it should break is refused, and the files before it still compile. That shows that the proofs hang on these words, not that each changed text is false.
- Every declaration of these files also went a second time through Lean's kernel, by the program leanchecker: 21 of 21 files pass, the two added ones too ([program](replay.py), [output](replay.out)).
- Before the freeze the formulas were held against the action itself with numbers and computer algebra, 18 of 18 ([output](lcc12_known.out)); with wrong formulas put in, 6 of 18 ([output](lcc12_known_MUTATE.out)). Six of the checks did not fail in that run, so nothing shows that they can.
- The two added files compile on top of the build, 4 of 4 theorems on the same three axioms ([program](added.py), [output](added.out)).
- An independent reader (a model; my reasons were not given to it) tested the statements before the freeze and proved E1 and E3 and parts of E2 and E8, as said above. After the freeze it held E9 against the action by numbers.
- A second one read the draft of this page against the formulas. It found no statement false or empty, and about a dozen places where my words said more. The worst: I had written that a ripple holds nothing else that matter or light could feel, and had forgotten swirls of matter. All are put right here. It showed the two additions above.
- **Not blind:** the answers were known from the computer algebra, and the proofs were worked out by hand before the freeze.

**Wrong or said too strongly on the frozen pages,** found by the two readers after the freeze and left as they stand there. No formula is touched.

1. Both frozen files say that LCC11's S1 was not proved yet. It was, 25 minutes earlier, in the other lane, only not committed. The reader told me so wrongly and I passed it on.
2. E2's words say that E3 holds all the same where there is a shift. Its half about the flux does; the half about the balance of push and pull asks for no shift, in its formula too.
3. The rules page calls the history of E8 "the only one". It is the only one that grows; one that shrinks is left out, as the formula says.
4. The usage line of `lcc12_known.py` says that eight formulas are put in wrong in the second run. It is ten.
5. The rules page says that the reader checked E9 for ripples along one direction. It has since done so in three random directions, with the helper and two streams, to 2e-7; with the helper counted twice exactly two equations break.
6. The heading of E14 says "nothing else that matter or light can feel". Its formula asks that the density and the momentum of every stream be given; a swirl is not shut out (see above).

## What this does not say

- **Not that the theory is right.** The three failures on record stand: small satellites, the Milky Way, galaxies in clusters. Nothing here touches kappa, 5.41, the threshold or eps, which are put in by hand. That the push matches the weight as the law needs is written into the action, not explained ([WPW1](../WPW1_why_the_push_matches_the_weight/RESULT.md)).
- **No win over ordinary gravity.** E10 says in so many words that the small ripples are its own. E12's growth is that of cold matter; the push is off there and works inside galaxies.
- **Still open: that the action is stable, and that it has no extra motion at any size.** For the second there are OWH13's argument by hand and its counts in two programs. In Lean there is half of it ([OWH15](../OWH15_one_answer_proved/RESULT.md)), the small and short ripples of LCC11, and the ripples of every length here, around the even universe. (Added the same day: and for one moment, with differences up to a factor of ten in length, at most one size, bending and push for given data in shallow potentials, [OWH16](../OWH16_a_state_told_by_two_pairs/RESULT.md); and small ripples of any length around a weak galaxy at rest, [LCC14](../LCC14_ripples_of_any_length_around_a_galaxy/RESULT.md). And, for motions that need not be small, within limits and once the numbering is matched, that shape, bending and matter on one of the clock's slices fix the clock's rate, the push where it acts and the helper's spreading there, and how k_ij and matter's speeds change, [LCC13](../LCC13_the_state_fixes_its_own_change/RESULT.md). Open is what happens later, and stability.)
- **"Small" means to first order in the ripple's height.** Nothing is said about how a large ripple goes on, that a solution of the full equations lies near each ripple allowed here, or that solutions exist for all time.
- **The helper has "no even part":** this is read here as bounded on every slice (E2, E7, E8; in E10 its spreading too), or made of one wave number (E10 to E14). Without that, F2 is an example at rest that spreads evenly over all of space. In a universe without matter E10 is proved for one wave number only. E2 also asks that the volume per coordinate volume stays above one number greater than 0 all over the slice.
- **At rest with a shift** (a body that spins drags the frame along) the helper is not zero in general; it spreads as theta does. The law in E5 asks for no such restriction.
- **Flat slices only** for the universe. A curved one is not in here.
- **One wave number at a time** in E11, E12 and E14. No sentence about sums of such ripples is proved. The numbers that belong to all of space at once (q = 0) are left out.
- **Matter means cold streams.** Light, gas with pressure and the insides of stars are not in here.
- **The law of galaxies (E5)** is for a lone body: Lambda = 0, no even background charge, and pull, push and flux without infinite peaks. It is the slow limit of the action, not of its solutions.
- **At rest** the metric's change in time is left out, and matter is held where it is except calm charge; ordinary matter is free to be held up by its orbits or its pressure. No orbit is computed, and nothing says how a galaxy gets there.
- **Lean checks the proofs, not the reading of the action.** The definitions are in the [statement file](LCC12_Statement.lean) and in those of LCC1 to LCC6, LCC8, LCC9 and [LCC11](../LCC11_two_waves_and_nothing_else/LCC11_Statement.lean) that it uses. That LCC11's `dens` changes exactly as the record's N sqrt(h) (R3 + k_ij k^ij - k^2) is LCC11's S1, proved there ([Same](../LCC11_two_waves_and_nothing_else/LCC11_Same.lean)).
- **What is old:** the two equations of the expansion (Friedmann), the growth law and the wave equation are the textbook's, and slices of even expansion are older than this work (OWH13 names the papers). What is worked out here is that all of it follows from this action, with its push and helper in.

Expected before: 0.9 to 0.97 for each. All came in as frozen.

Termination line: LCC12; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
