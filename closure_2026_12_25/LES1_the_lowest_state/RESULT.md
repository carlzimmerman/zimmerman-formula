# LES1 result: PROVED, for allowed moves. Moving the calm charge of a body that rests on the law costs energy, for ordinary matter of any shape and a move of any size, as long as the push stays above its edge where the move acts

2026-12-25. [Frozen page](FROZEN_CRITERIA.md) and [statements](LES1_Statement.lean) c2fea047b6, committed alone before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; every statement holds for any G > 0 and a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle.

**The word by the frozen rule: PROVED.** L1 to L7 as frozen, no `sorry`, only Lean's three standard axioms, everything compiled again from source ([build.out](build.out)). F1 to F4 are proved false.

## What is now certain, given the slow action

**An allowed move** is a change Q of the push's flux P that is square-integrable, ends inside some ball, and is zero wherever the push at rest is below the edge of the law (0.08 a0 today). The charge it brings is -div Q. Gravity answers. m = 1/(1 - D0 + eps); it is above 1 when **eps < D0**. With D0 = 0.0741 and eps = 0.003, m - 1 is 0.077.

| | proved | file |
|---|---|---|
| L1 | at every place from the edge up, the push's energy beyond first order is at least 2 pi G m times the squared change of the flux, for a change of any size | [Place](LES1_Place.lean) |
| L2 | gravity's answer exists, is the only one, and is never stronger than the move | [Gravity](LES1_Gravity.lean) |
| L3 | an allowed move that gains nothing to first order changes the energy by at least 2 pi G (m - 1) times the sum of Q squared | [Body](LES1_Body.lean) |
| **L4** | **on a body at rest, for changes of the flux confined to where its calm charge lies: the same bound; and with eps < D0 only no change costs nothing** | [Body](LES1_Body.lean) |
| L5 | the same bound for a smooth allowed move, if calm charge rests at one level of phi + y and charge is brought only to places at that level or higher | [Body](LES1_Body.lean) |
| L6 | for smooth moves the energy used is the push's change, plus charge brought times phi, plus half of charge brought times its own potential; and no charge is made. That this is LCC1's action with the other sign is by hand, checked by a second reader | [Smooth](LES1_Smooth.lean) |
| L7 | with eps < D0: as long as energy of motion and move of L4's kind together hold no more than e, the size of the move is bounded by e | [Body](LES1_Body.lean) |

The altered statements ([False](LES1_False.lean)): below the edge L1 is false (F1), and there a move can gain energy (F4, shown in empty space); at one place no larger m would do, for any push (F2); it is not so that the push wins whatever eps is (F3).

**Not empty** ([Some](LES1_Some.lean), added beside the frozen statements): on LCC1's body with the same pull everywhere there is a move that is not zero, meets every premise of L4, and costs energy.

In numbers ([output](les1_check.out)): a search that was told the energy, the supply and the ordinary mass of a round body, but not the law, ended at the same energy from five starts, and the lowest end is on the law.

## What it means

1. **A halo on the law is not a pencil on its point,** for these moves. LCC1 proved that the law holds where calm charge rests. Now it is proved that small and large allowed moves away from that rest cost energy, for any shape of ordinary matter.
2. **It gives no help with discs, and speaks the other way.** The state on the law beside a disc has much of its charge on the disc ([MWF1](../../closure_2026_12_24/MWF1_milky_way_with_free_ordinary_matter/RESULT.md), [FDS1](../../closure_2026_12_24/FDS1_flat_disc_run_forward/RESULT.md)). Allowed moves away from it cost energy as well. This supports, but does not prove, that charge held up around a disc settles down when meetings take its energy. FDS1 saw that in runs.

## What this does not say

- **Not that the theory is right, and it is no win over ordinary halos,** whose resting states can be stable too. Nothing here bears on kappa, 5.41, D0, eps, K, q or 900 km/s.
- **It mends none of the three failures on record** (small satellites, the Milky Way, galaxies in clusters).
- **Not the lowest of all states.** Not covered: charge brought to an empty place that lies lower; charge carried across a gap that holds none, unless by L5; any change of the flux below the edge or without end, the far part of the push's own answer to a move included.
- **Not that the state at rest is the only one,** nor that halos get there. That rests on the runs of round bodies and of lumps.
- **Slow limit only.** The clock's ripples, waves and strong gravity are not here; STA1's word "stable in every place tested, not proved" stands as it is.
- **Ordinary matter is held in its place.** Bars, arms and lumps of stars and gas are not here. An infinitely thin disc is outside LCC1's class of bodies.
- **That energy is kept in time is put into L7,** not proved.
- **The mathematics is not new in kind.** That AQUAL's own energy has one lowest state is long known ([FEX1](../../closure_2026_12_22/FEX1_field_everywhere/RESULT.md) proves it here). One short search found no earlier proof for this energy, with the charge's own gravity taken off; that is not a claim to be first.

## Departures

- The statements were not changed. [Some](LES1_Some.lean) was added.
- The build also offers the proofs to the frozen text changed in one place at a time. Its first full run ended with REJECTED: one changed text (the moved charge's own gravity counted twice) was refused by the proof of L6 and not by the file named in the script. The name was put right, and a harder change was added, the same in L6 as well, which the proof of L3 has to refuse. No proof was changed after that run.
- The frozen page's words are wider than its Lean text in places: "the state of least energy", "no disturbance can grow", "moving its calm charge about where it lies costs energy" without eps < D0, and "calm charge does clump (F4)", which rests on the numbers and not on F4. A second reader, who was given the files and no opinion, found this in the first draft of this page. The table above has the words that hold.

Expected beforehand 0.8 to 0.95 for each; all came out. One program and one writer.

Termination line: LES1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
