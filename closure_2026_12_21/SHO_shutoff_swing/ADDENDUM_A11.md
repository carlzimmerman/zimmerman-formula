# SHO addendum A11 (2026-12-21): the inner discs again, with the real beams (SHO38)

Committed alone, before any beam size of a SPARC source paper was looked up for this purpose. Carl's decision (2026-12-21): collect the real beams and rerun SHO37's test.

**Question.** Do SPARC's discs follow the true disc field of the adopted action (A = 1) or the round relation (A = 0) once each curve's real resolution is used?

**Not blind.** Known from SHO37: whole sample A = +0.03 +- 0.18; +0.67 inside two disc lengths, -0.97 beyond; undoing a guessed beam moves A by -0.23 to -0.78; a mass-to-light gradient of 0.1 dex per disc length moves it by 0.30.
Not known: the real beams, and which curves their authors had already corrected.

## Order of work, each step committed before the next
1. This addendum.
2. **The beam table and the gradient range, frozen.** For each of the 153 galaxies and each source paper: beam, resolution of the data the curve was made from, tracer, how the velocity was read, whether the authors corrected for beam
   smearing, where it is written, and how much of the paper was read. Not found is written as not found; nothing is guessed. A second reader repeats at least 20 per cent of the galaxies without seeing the first table. The range of
   mass-to-light gradients at 3.6 micron is taken from published colour gradients and colour relations, in the same step.
3. **The code, tested on simulated curves only.**
4. The real fit.

## Classes
S = sharp: optical, CO or HI resolution at most a quarter of the disc length. C = HI curve corrected for beam smearing by its authors. U = not corrected. X = not found or not stated. For curves joined from two tracers the class goes by point.

## Model
The predicted curve is blurred before it is compared with the data (the data are not changed). Class U: the real beam, gas-weighted, thin inclined disc, with the velocity read as the paper read it (mean, peak or envelope of the
profile). Class S: its own small resolution. Class C: no blurring. Class X is left out of the main number.

## Numbers
A with a0 free and at each footing's a0 (never pooled), from two estimators: SHO37's and the lead's. If they differ by more than 0.15, half the difference is added to the error.
**Total error** = resampling of whole galaxies, plus in quadrature: class C blurred at half strength; class U with beam +- 20 per cent and with the other two ways of reading the velocity; class X put back; the frozen gradient range; quasi-linear
equation; thickness of stars and gas; pressure support; molecular gas; law shape; noise model. Each is recomputed here for the zone or sample concerned. Two-sided items enter with half their range, one-sided ones in full.

## Words
| word | condition |
|---|---|
| ROUND-FAVOURED | A = 1 is at least 3 total errors away and A = 0 less than 2; the same with 2 in place of 3 in classes S and C alone; and neither zone (inside, beyond two disc lengths) is 3 total errors from A = 0 |
| FIELD-FAVOURED | the same with 0 and 1 exchanged |
| NEITHER | the whole sample, or one zone, is at least 3 total errors from both 0 and 1, in both estimators |
| NOT DECIDED | anything else |

**Changed from A10, and why.** A10 measured the distance from A = 1/2 and asked for the same sign in ten splits. With today's errors even a perfect A = 0 or 1 cannot be 3 sigma from 1/2, so that rule could not decide. Here the distance
is from the two hypotheses, and the systematics count in the error. This change was made knowing SHO37's result. A10's own rule is applied too and printed beside; if the two words differ, both are quoted.

## Controls
- 24 sealed simulated samples of both kinds, blurred with the real beams by a separate route (not the analysis code): every kind named correctly, mean A within 0.15 of the truth, for the whole sample and for each zone. A zone that fails this is reported but cannot decide a word.
- Mutation: the same samples analysed as if no beam existed; the test must fail.
- Rules 1 to 9 of A7 apply. No kappa trial. **No gate word moves whatever comes out;** what follows for the action from ROUND-FAVOURED or NEITHER is Carl's to decide.
