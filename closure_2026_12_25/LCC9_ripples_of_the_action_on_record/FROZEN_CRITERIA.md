# LCC9 frozen criteria: do ripples grow in the action now on record?

2026-12-25, on Carl's request to prove the ripples in Lean. Committed alone with [LCC9_Statement.lean](LCC9_Statement.lean), before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0, a0 > 0, threshold and eps > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

## 1. The question

The action on record since today ([STA1](../STA1_a_push_that_redshifts/RESULT.md)'s) is called "stable in every place tested, which is not a proof". Two programs carry that. Here the ripples of push and clock, the kind that made the action before it ill ([EWG1](../../closure_2026_12_24/EWG1_extra_wave_around_a_galaxy/RESULT.md), [LCC7](../LCC7_ripples_of_any_size/RESULT.md)), are to be dealt with by proof, starting from the action itself. **Not blind:** I know STA1's formula and results, and worked the proofs out by hand before writing this page.

## 2. The targets, in words

| | statement |
|---|---|
| Q1 | one action: for fields at rest it is the one of [LCC8](../LCC8_the_law_from_the_action_on_record/RESULT.md), from which the law of galaxies was proved |
| Q2 | the ripple's action out of the whole action on flat space-time, matter and charge at rest, **with no limit taken**, the tilt of the slices included; and gravity's own part, summed up, does not change with the slices |
| **Q3** | **ripples of any size and shape** on an even push, in a box as large as you like: the energy above rest is kept, is nowhere negative, and holds flux and spreading, summed over the box, below what the ripple had at any one time, for as long as it lasts |
| Q4 | a whole galaxy of any shape: calm charge at rest costs least, against every bending of the slices and every stirring of the flux within a ball |
| **Q5** | the equations of small ripples of any shape: the action allows one if and only if they hold |
| **Q6** | small ripples of any shape: the energy is kept, none of its four parts can be negative, so flux and bending stay bounded, summed over the box |
| **Q7** | every wave rings, with STA1's frequency, exactly; with its crests exactly across the push there is none |
| Q8 | such ripples are there for every start made of finitely many waves, last for ever, and their clock never passes a bound set by the start |

## 3. What counts

- **PROVED:** Q1 to Q8 as frozen, no `sorry`, only Lean's three standard axioms, and the files of LCC1 to LCC4 and LCC8 they rest on compiled again from source at the end.
- **PART PROVED,** with the names of those that are missing. A statement found false is said to be false and is not quietly changed; a corrected one stands beside it under a new name.
- **Altered statements, each to be proved false in Lean** (F1 to F5 in the statement file): the bound of Q3 without the factor that goes to zero where the push sets in; bounded waves for lam of any sign; bounded waves in RFM3's action; STA1's formula without the tilt; Q7's "there is none" at lam = 0.
- At the end wrong proofs and single changes of the frozen text are tried; each must be refused.

## 4. Done before this page was committed

- [lcc9_known.py](lcc9_known.py) holds the frozen formulas against numbers got by other routes: curvature, theta and volume from Christoffel's symbols for a clock bent every way; the energy bound on 4000 fluxes; the slope of the push's rule; the square part of the action; five waves at once in a box; STA1B's patches; EWG1's growth. 7 of 7 pass ([output](lcc9_known.out)); with two wrong formulas put in, 5 of 7 fail ([output](lcc9_known_MUTATE.out)). This shows the statements to be likely true. It proves nothing.
- It also showed what flat space-time leaves out: in STA1's full action, where gravity answers the ripple, lam is replaced by lam/(1 + 3 lam/2), to 3 parts in a million on three patches. At lam = 0.001 that is 0.15 per cent of omega^2.
- An independent reader (a model, given the files and none of my reasons) derived every statement by hand. It found Q4 false in the first draft, where the push of no flux was divided by zero (repaired: `hold` is nothing at no flux); Q2 without the box that Q3 to Q6 use (added); and headings of Q3, Q4, Q6, Q7 and Q8 that said more than their formulas (reworded; Q7 now also says that flux and potential vanish). It found all else true and F1 to F5 false.

## 5. What no word here says

- **Not that the theory is right,** and nothing about kappa, 5.41, the threshold, eps, K, q or 900 km/s. The three failures on record stand (small satellites, the Milky Way, galaxies in clusters), and they do not come from ripples.
- **Not that the action is stable.** The metric is held flat and all matter and charge at rest. How gravity and moving matter answer is not in here; STA1's two programs have both, for small ripples. Ordinary matter falls together under its own weight in any theory, so no theorem can say that nothing grows.
- **Q3 says what a ripple can do while it lasts,** not that a large one lasts for ever. STA1 found that large ones end. Nor is it shown that large smooth ripples exist, other than rest.
- **"Bounded" is meant in the sum over the box,** and for flux and spreading, not for the tilt itself: at lam = 0 slices can be tilted along the push at no cost, for as long as one likes. For single places only Q7 and Q8 give a bound, on the clock, for finitely many waves. An even flux with a clock that runs a little fast everywhere is no wave; it goes on evenly.
- **Q3 and Q6 are for an even push,** a stretch that is small against the galaxy. For a whole galaxy there is only Q4, which compares costs at one moment. That the cost is kept in time is not shown there.
- Smooth means smooth: where the pull passes the edge the flux has a kink, and a ripple that does so is not covered.
- The action's other fields (nu, kap, mu and their vectors) are held even, and their equations are not checked here. By hand they fix means over a whole slice.
- With no push at all (b = 0) nothing is shown, and at the very edge of the push only Q3.
- It does not speak for the new term against other cures, and it is no win over ordinary gravity, which is stable with no push at all.
- Lean checks the proofs, not the reading of the action.

Expected, written now: Q1 0.97, Q2 0.9, Q3 0.9, Q4 0.85, Q5 0.85, Q6 0.95, Q7 0.95, Q8 0.9.

Termination line: LCC9; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
