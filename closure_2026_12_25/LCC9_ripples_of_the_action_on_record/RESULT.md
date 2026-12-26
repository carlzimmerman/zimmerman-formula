# LCC9 result: in the action now on record, ripples of push and clock on an even push stay bounded by their energy. Proved in Lean, with gravity and matter held still

*(26 December: the action on record has another clock since, [decision](../../closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-26_EVEN_CLOCK_ON_RECORD.md), and with it these ripples are gone in every place tested, [OWH14](../OWH14_the_action_on_record_with_the_even_clock/RESULT.md). "The action now on record" on this page means STA1's with lam. With gravity and matter free the same is proved for small and short ripples, to leading order: [LCC10](../../closure_2026_12_26/LCC10_ripples_with_gravity_free/RESULT.md).)*

2026-12-25. **Word: PART PROVED.** Seven of the eight statements hold exactly as [frozen](LCC9_Statement.lean) in ebbace7d68, before any proof: Q1 to Q6 and Q8. **Q7 as frozen is false, by one missing word of mine** ([departures](DEPARTURES.md)); with that word it is proved, under another name, `Q7s`. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0, a0 > 0 and eps > 0 (Q5 to Q8 for a threshold below a0), so for both footings alike, never pooled. No data were read.

**In plain words.** The action before this one was ill: a galaxy at rest, once touched, shook ever harder. For the action on record since today two programs found no such growth of small ripples, in every place they looked. Now there is a proof for a part of it. On an even push, on flat space, a ripple of push and clock keeps its energy, that energy is least at rest, and so there is a bound that the ripple cannot pass while it lasts. This holds for ripples of any size and shape, as long as they are smooth and the slices of time are tilted less than light. **It is not a proof that the action is stable:** gravity itself and moving matter are held still here.

## What is proved

Everywhere: flat space, lam from 0 up unless said otherwise. "Box" is a box of any size whose opposite sides are glued; it holds an even push and no charge.

| | in words | file |
|---|---|---|
| Q1 | for fields at rest this action equals the one of [LCC8](../LCC8_the_law_from_the_action_on_record/RESULT.md), from which the law of galaxies was proved | [Flat](LCC9_Flat.lean) |
| Q2 | the ripple's action out of the whole action on flat space-time, with no limit taken, matter and charge at rest; gravity's own part, summed up, does not change with the slices, for changes within a bounded piece, or for a stretch of time in the box | same |
| **Q3** | **ripples of any size and shape** in the box: the energy above rest, summed over the box, is kept; at every place it is at least a positive number times the square of the ripple in the flux; so flux and, for lam above 0, spreading, summed over the box, stay below a bound set by the ripple's energy, for as long as it lasts | [Vary](LCC9_Vary.lean), [Big](LCC9_Big.lean), [Law](LCC9_Law.lean) |
| Q4 | a whole galaxy of any shape: with the charge held in place, calm charge at rest costs least, against every bending of the slices and every stirring of the flux within a ball; only push and clock are counted | [Galaxy](LCC9_Galaxy.lean) |
| **Q5** | the equations of small ripples of any shape in the box, out of the action taken to second order in their size, off the edge: it allows one if and only if they hold | [Small](LCC9_Small.lean), [Keep](LCC9_Keep.lean) |
| **Q6** | small ripples of any shape in the box: the energy is kept, none of its four parts can be negative, so flux and, for lam above 0, bending, summed over the box, stay below a bound set by it | [Keep](LCC9_Keep.lean) |
| **Q7s** | off the edge every plane wave of these equations rings with [STA1](../STA1_a_push_that_redshifts/RESULT.md)'s frequency, the formula with the metric held flat; with its crests exactly across the push there is none if lam is above 0 | [Wave](LCC9_Wave.lean), [Ring](LCC9_Ring.lean) |
| Q8 | for every start of the clock, height and speed, made of finitely many waves, none with crests exactly across the push, these equations have a ripple that lasts for ever, and its clock never passes a bound set by the start | [Ring](LCC9_Ring.lean) |

**Five altered statements are proved false** (Law, Ring): the bound of Q3 without the factor that goes to zero where the push sets in; bounded waves for lam of any sign; **bounded waves in RFM3's action, the one on record before: one growing wave is shown, from its equations written down by hand;** STA1's formula without the tilt of the slices; "no wave across the push" at lam = 0.

**Why it works, in one line.** The clock's rate no longer stands in the flux's own law, so the energy of a ripple is the push's field energy plus the clock's bending, and at given charge both are least at rest.

## Checks

- [build.py](build.py) compiles all 41 files (LCC1 to LCC4 and LCC8 as far as they are used, and these) from source in an empty folder, with nothing compiled before: no `sorry`, 17 of 17 theorems on Lean's three standard axioms alone ([output](build.out)).
- 6 of 6 wrong proofs are refused, `Q7s` offered for Q7 as frozen among them, and a proof with a hole is seen ([list](LCC9_MUTATE.lean)).
- The frozen text changed in 7 places, one at a time: each time the proof it should break is refused and the files before it still compile.
- Before any proof the formulas were held against numbers got by other routes, 7 of 7 ([output](lcc9_known.out)); with two wrong formulas put in, 5 of 7 fail ([output](lcc9_known_MUTATE.out)). An independent reader derived the statements by hand before they were frozen; the claim that made Q7 false, that the potential vanishes too, I added after that reading.
- A second independent reader (a model, given the formulas and this page, none of my reasons) went through this page before it was committed. It found 15 places where my words said more than the formulas; all are reworded. By hand it found Q7s true and nothing else missing in Q7.

## What this does not say

- **Not that the theory is right,** and nothing about kappa, 5.41, the threshold, eps, K, q or 900 km/s. The three failures on record stand: small satellites, the Milky Way, galaxies in clusters. They do not come from ripples.
- **Not that the action is stable.** The metric is held flat, all matter and charge at rest. How gravity and moving matter answer is not in here; STA1's two programs have both, for small ripples. In numbers, on three patches and for lam up to 0.001, gravity's answer turns lam into lam/(1 + 3 lam/2), at most 0.15 per cent of omega^2. Ordinary matter falls together under its own weight in any theory, so no theorem can say that nothing grows.
- **Q3 says what a ripple can do while it lasts,** not that a large one lasts for ever. STA1 found that large ones end. That large smooth ripples exist at all, other than rest, is not shown; nor do Q6 to Q8 show that small ripples of the full equations last.
- **"Bounded" is meant summed over the box,** for flux and spreading and not for the tilt itself: at lam = 0 slices can be tilted along the push at no cost. For single places only Q7s and Q8 give a bound, on the clock, for finitely many waves. An even flux with a clock that runs a little fast everywhere is no wave; it goes on evenly.
- **An even push** is a stretch small against the galaxy. For a whole galaxy there is only Q4, which compares costs at one moment and does not say that the cost is kept in time.
- Where the pull passes the edge the flux has a kink; a ripple that does so is not covered. At the very edge there is only Q3, and with no push at all nothing.
- The other fields of the action (nu, kap, mu and their vectors) are held even, and their equations are not checked here.
- **It is no win over ordinary gravity,** which is stable with no push at all, and it does not speak for the new term against other cures.
- **Lean checks the proofs, not the reading of the action.** Whoever doubts it should compare the definitions in the statement file with the [record page](../../closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md).
- **What is old:** energy that is kept and least at rest is the textbook way to show that nothing runs away (Lagrange, Dirichlet). What is worked out here is that it applies to this action.

Expected before: 0.85 to 0.97 for each. Seven of eight came in as frozen; Q7 did not, and that was my wording, not the physics.

Termination line: LCC9; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
