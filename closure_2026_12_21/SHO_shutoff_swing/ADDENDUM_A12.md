# SHO addendum A12 (2026-12-21): what do the outer discs ask for, and is there a field equation that gives it? (SHO39)

Committed with the galaxy split only, before any new fit to real speeds. Carl's decision (2026-12-21): look for a field equation that acts like the adopted action's inside about 1.5 disc lengths and like the round relation outside.

## Known when this was written (not blind)
- SHO38, 114 galaxies, A = 1 the action's true disc field, A = 0 the round relation: +0.75 +- 0.31 inside two disc lengths, -1.23 +- 0.28 beyond. The law's shape, the external field, disc and gas masses do not remove the second number.
- The mean speed beyond 1.5 disc lengths follows the round relation to about 2 per cent and is flat with radius. So -1.23 cannot come from the broad shape alone; it must come largely from structure inside single curves.
- Ideal discs, no galaxy data, computed today: the quasi-linear equation, AQUAL, Newton plus a scalar, and members between them share the spherical law and differ by at most 0.003 in ln V beyond one disc length.
- A short calculation: for ripples in the matter much shorter than the radius, at low acceleration, these theories answer 1.41 to 1.5 times as strongly as the round relation. If about half of the small ripples in the predicted curves are not
  real (errors in the light and gas profiles, spiral arms, smoothing of the curves), the fitted A of a true round relation would come out near -1.2 with no new physics.

## Part 1. Cause: are small ripples damped?
Predicted ln V is split into a smooth part (local straight-line fit in radius, Gaussian weight of 0.5 disc lengths) and the rest, the ripples. Model: smooth part of [round + A T] plus q times its ripples; T is the action's disc effect.
A, q and a0 are fitted, with the nuisances, noise, beams and mass-to-light gradient of SHO38. Variants: width 0.25 and 1 disc length; stars and gas ripples with their own q.

**DAMPED** if, with q free: q is below 1 by at least 3 resampling errors, and A beyond two disc lengths lies within 2 total errors of 0 or of 1. **NOT DAMPED** if A beyond stays at least 3 total errors from both. Otherwise **UNCLEAR**.
Run on half A first, then on half B with nothing changed; both and the sum are reported. If DAMPED on the sum and not contradicted by B, the question of A11 is asked once more with q free, by A11's own table of words, and quoted
beside SHO38's word, not in its place.

## Part 2. Search for an equation
**An equation counts** if it (1) follows from an action, static and weak-field; (2) gives the adopted law mu = x/(1+x) outside a point mass; (3) has at most one new constant, the same for all galaxies, never a galaxy's own disc length;
(4) is well posed. A rule written in units of the disc length is a description, used only as a ceiling.

| family | what is new | expected |
|---|---|---|
| E1 | more potentials, first derivatives only | nothing: a theorem for the Kuzmin disc is to be written and certified |
| E2 | dependence on second derivatives (tide, density), with or without one constant | effects only inside the matter layer |
| E3 | the law reads a field smoothed over one length | damps ripples and the inner parts below that length |
| E4 | the action's field plus its own cold dark energy near the disc | one amplitude |
| E5 | inertia-type laws | control only: closed by lensing (ARA4) |
| E6 | free steps in R / disc length | ceiling only |

**Search set A** (57 galaxies): any number of equations, each logged in `TRIALS.tsv`, failures included. **Kept-back set B** (57 galaxies): opened once in part 2, for at most three finalists with their constants frozen and committed.
**Set X** (39 galaxies without a resolution statement) is reported beside and decides nothing. The split uses names and luminosities only (`SHO39_disc_equation/split.py`, seed 39).

**Every comparison gives all equations the same freedom:** a0, q and the nuisances are refitted for the round relation, for AQUAL and for the candidate.

| word | condition on set B |
|---|---|
| FOUND | gain of at least 9 in -2 ln L over the better of round and AQUAL; with the candidate's effect in place, the leftover amplitude of T is within 2 total errors of 0 inside and beyond two lengths; in both estimators; the equation counts; and no gate row is known to be lost |
| FITS, NOT A THEORY | the same data conditions, but it does not count or loses a gate row |
| NOT FOUND | anything else |

A class may be closed by proof (NO-GO), with its assumptions listed; the algebra goes to Lean.

## Rules
Rules 1 to 9 of A7 apply. Footings are never pooled; a0 is fitted freely and at each footing's value. No kappa trial. Simulated samples of SHO38 test the code first: with q free it must return A and q within 0.15 and 0.1 of the truth on average.
A second person repeats the deciding numbers. **No gate word moves whatever comes out.** kappa = 1/2 stays FITTED. A change to the adopted action, or to how it is read in discs, is Carl's to decide.
