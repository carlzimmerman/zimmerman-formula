# LCC1 result: PROVED. The law, the push and the meetings of the calm-charge form are proved in Lean, from its slow action on

2026-12-24. [Frozen page](FROZEN_CRITERIA.md) and [statements](LCC1_Statement.lean) 8056723fb0, committed alone before any proof; [departures](DEPARTURES.md). **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; every statement holds for any G > 0 and a0 > 0, so for both footings alike, never pooled.

**The word by the frozen rule: PROVED.** All twelve targets as frozen, no `sorry`, only Lean's three standard axioms, everything compiled again from source ([build.out](build.out), 12 files, 74 seconds). All five altered statements are proved false.

## What is now certain, given the slow action

| | proved | file |
|---|---|---|
| T1 | each flux has exactly one push; it never falls as the flux grows and has no jump; its energy is convex and never negative | [Push](LCC1_Push.lean) |
| T2 | the action is stationary exactly when four equations hold: Poisson for all matter, the flux starts on calm charge, the potential's slope is the push, calm charge is at rest | [Action](LCC1_Action.lean) |
| T3 | **the law for a body of any shape, eps included:** where calm charge rests in a pull of at least the edge, ordinary matter alone is the source of mu(g/a0) g, mu(s) = s/(1+s) - eps | [Action](LCC1_Action.lean) |
| T4 | **round bodies:** g_N = g^2/(a0 + g) - eps g; the calm charge inside pulls with a0 g/(a0 + g) + eps g | [Body](LCC1_Body.lean) |
| T5 | eps takes at most the share eps/D0 off the law, under 4.1 per cent | [Action](LCC1_Action.lean) |
| T6 | there are bodies that meet the premises, one for every pull from the edge up (as long as eps (a0 + g) < g) | [Body](LCC1_Body.lean) |
| T7 | **one push for any spread of calm charge** on a closed flat slice: it exists, and its mean, potential and slope are the only ones, and so is the flux wherever the push acts | [Slice](LCC1_Slice.lean) |
| T8, T9 | **meetings at any speed:** a touch and a breaking each have exactly one outcome, keep charge and momentum, and make warmth, never lose it | [Meet](LCC1_Meet.lean) |
| T10 to T12 | the same outcome from every frame; the warmth of a touch in closed form; the everyday formulas | [Meet](LCC1_Meet.lean) |

## The altered statements ([False](LCC1_False.lean))

F1, T4 without eps: false. F2, T4 below the edge: false, there the calm charge pulls with a0 D0 + eps g. F3, the flux unique everywhere: false, below the threshold an even flux may flow with no push at all. F4, a touch without warmth: false for any two bits that move against each other. F5, the push's energy handed over along the pair's own motion: false, momentum is not kept.

## Do the statements say what the theory says?

The frozen rules were held against the theory's own programs ([lcc1_match.out](lcc1_match.out)): RFM3's push at 200,000 fluxes, GWP14's meetings for 5,855 touches and 88,263 breakings at up to 0.9 of light. 9 of 9 checks hold, to 5e-13 or better. With altered rules 4 of 9 fail, as they should.

## What this does not say

- **Not that the theory is right.** It says what follows if the action and the law of meetings are taken as given. Nothing here bears on kappa, 5.41, D0, eps, q or 900 km/s.
- **It starts from the slow, static form of the action.** The step from the relativistic action to that form is still RFM3's computer algebra. *(Added later on 2026-12-24: [LCC2](../LCC2_from_the_relativistic_action/RESULT.md) now proves that step in Lean, for fields at rest.)*
- **It does not say that halos settle onto the law.** T3 and T4 hold where calm charge is at rest. That it comes to rest rests on the runs of round bodies.
- **Below the edge the law does not hold,** the very centre of a round body included.
- **Pull and flux are bounded in T2 to T4,** so a point mass is not covered. The body of T6 has the same pull everywhere and no end; it shows that the premises are not empty, it is not a galaxy.
- **T7 is for a flat closed slice at one moment.** That the full equations always have a solution in time is not proved.
- **T3 holds for flat bodies too, and that is where the form is in trouble:** beside a disc its cold part must lie on the disc, and the Milky Way fails ([CRD1](../CRD1_card_of_the_calm_charge_form/RESULT.md), [MWF1](../MWF1_milky_way_with_free_ordinary_matter/RESULT.md)). The proof takes away the hope that this was a slip in the algebra.

Expected beforehand 0.85, 0.8 and 0.9 for the three groups; all came out.

## To run it again

`./build.sh` (Lean v4.34.0-rc2 and the pinned Mathlib of `fable_independent_2026/lean_2026`, already built), then `python3 -B lcc1_match.py`, and with `MUTATE`, which must fail.

**Added 2026-12-24:** what is proved here is about galaxies at rest, and it stands. Whether a galaxy stays at rest is another question: in the full relativistic action it does not ([EWG1](../EWG1_extra_wave_around_a_galaxy/RESULT.md), by computation).

**Added 2026-12-25:** another relativistic action is on record since today ([decision](../FTC2_the_whole_theory/CARLS_DECISION_2026-12-25_ANOTHER_ACTION_ON_RECORD.md)). Its slow form is the one this page starts from, so what is proved here holds for it as it stands. That its slow form is this one is proved in [LCC8](../../closure_2026_12_25/LCC8_the_law_from_the_action_on_record/RESULT.md).

Termination line: LCC1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
