# TWS1 result: the tidal screen's step does not fit DR4's seven separation bins

Written 2026-12-08 at about 03:56 UTC (clock read first: 03:53). Stage 2 ran once. Criteria `TWS1_CRITERIA.md`
(sha256 de057ce37cc4ddc6..., committed alone first); departure 1 (a memory line) committed alone before stage 2.
kappa = 1/2 and 5.41 FITTED. Canonical / alt, never pooled. Form B, rule 6 and P9 stay adopted.
**Changes no gate word. Adopts nothing.** Information for TWR1's condition 4.

## First line

**STEP DOES NOT FIT THE BINS, on both footings.** At TWR1's in-band points the screen's step (Newtonian inside each
pair's screening radius, the bare law outside) reads chi2 **21.06 canonical (p 0.0037) / 23.31 alt (p 0.0015)** on
DR4's seven registered bins. Beside it: the step is PREFERRED over the bare law (Delta -27.8 / -61.2) and over
Newton (-6.6 / -4.4), and ARA6's smooth template is PREFERRED over the step (+15.7 / +16.9).

## What was graded

| template (no free number unless stated) | canonical chi2 (7 bins) | alt chi2 |
|---|---|---|
| NEWTON | 27.67 | 27.67 |
| BARE (the law, no screen) | 48.83 | 84.54 |
| **STEP at TWR1's in-band point** | **21.06, p 0.0037** | **23.31, p 0.0015** |
| SMOOTH (ARA6's v3s template, one fitted length 0.089 / 0.091 pc) | 5.38 | 6.46 |

| bin (kAU, projected) | 2-3 | 3-5 | 5-7 | 7-10 | 10-15 | 15-20 | 20-30 |
|---|---|---|---|---|---|---|---|
| DR4 r_b | +0.031 | +0.029 | +0.081 | +0.063 | +0.073 | +0.049 | +0.104 |
| error | 0.016 | 0.016 | 0.025 | 0.028 | 0.040 | 0.064 | 0.084 |
| STEP, canonical | 0.000 | 0.002 | 0.007 | 0.020 | 0.074 | 0.161 | 0.167 |
| STEP, alt | 0.000 | 0.002 | 0.007 | 0.020 | 0.068 | 0.183 | 0.202 |
| share of pairs outside r_s (canonical) | 0.5 % | 1.5 % | 4.6 % | 12 % | 45 % | 97 % | 100 % |

- **Where the misfit is.** The four bins below 10 kAU give the step 17.45 / 17.63 of its chi2 (Newton: 22.28). DR4
  shows +3 to +8 % there; the screen leaves 88 to 99.5 % of those pairs Newtonian. The three bins above 10 kAU give
  3.61 / 5.69: there the step is not in tension with the data.
- **Nowhere in TWR1's window does the step fit** (information): least chi2 19.85 at T* 1.1e-25 canonical (p 0.0059),
  23.15 at 4.2e-26 alt (p 0.0016); every grid point is under p 0.05 (15 / 14 points). Across TWR1's in-band slice
  (T* 3.2e-26 to 4.2e-26) the bins give 21.5 to 20.7 canonical; at alt's floor, its only in-band point, 23.3.
- **Variants** (information): V2 (density zeroed) 27.63 / 27.64, the same as Newton; V1 (heavier star's mass)
  20.01 / 23.30.
- **Power** (stage 1, 20,000 mocks): against BARE 1.00 / 1.00; against NEWTON 0.79 (under the 0.80 line) / 0.88;
  against SMOOTH 0.56 / 0.65. The true-model pass rate is 0.950. The word is a misfit, so no "no power" note attaches
  to it; the power figures say how often such a misfit would be seen if each alternative were true.

## Read both ways, at equal strength

- **Against the screen as built:** the pooled estimator's in-band reading does not come from the data's shape. DR4's
  excess sits mostly at separations the screen leaves Newtonian. TWR1 said the estimator reads a Newtonian inside
  plus a boosted outside as a larger gamma; the bins show that is what happened. TWR1's condition 4 is not met by
  the hard-edged step at any T* in its window.
- **For the screen:** it beats both Newton and the unscreened law with no number fitted to these bins (its T* was
  set on the pooled estimator), and the unscreened law is the worst of the four (48.8 / 84.5: it overshoots the
  inner bins by a factor of roughly 2 to 4). Beyond 10 kAU the step is compatible with the data. What it lacks is a small boost,
  about +0.03 to +0.08, between 2 and 10 kAU. A smooth edge from an action would have its own template; this lane
  graded only the hard edge.

## Arithmetic added after the result (information only, no word, not in the Lean file)

`tws1_after_result_offset.py`: each template plus one free flat offset, which the registered chi2 does not have
(6 degrees of freedom).

| template + flat offset | canonical: offset, chi2 | alt: offset, chi2 |
|---|---|---|
| NEWTON | +0.044, 5.14 | +0.044, 5.14 |
| SMOOTH | +0.008, 4.65 | +0.006, 6.02 |
| STEP | +0.031, 9.94 | +0.030, 12.46 |
| BARE | -0.058, 9.77 | -0.077, 15.97 |

With a flat offset allowed, Newton plus +4.4 % describes the seven bins as well as the smooth turn-on does, and the
step is worse than either by 4.8 to 7.3. So the bins do not ask for a step even when the inner excess is absorbed
by an offset: the outer bins do not show the jump the step predicts (15-20 kAU: +0.049 +- 0.064 against +0.16 to
+0.18). This is post hoc and is the same fork the record already carries for G15 (a flat excess reads as
contamination or as a boost that is already on at 2 kAU); it decides nothing.

## Controls, departure, certificate

- Stage 1 READY under departure 1: K0 (pins; DR4's bins by ARA6's pattern; zero template 27.6716; ARA6's smooth
  5.3835 / 6.4621 reproduced), K1 (population bit-identical to ARA6's, 716,117 pairs), K2 (gamma_PQ,avg reproduces
  CW1's stored curves and printed row), K3 (all screened gives 0; none screened gives BARE), K4 (second seed within
  0.055 of the error per bin), twins (planted STEP reads FITS, planted BARE reads DOES NOT FIT), KR (one thread,
  niceness 15, 2.95 GB against the departure's 3.5 GB). MUTATE (inequality reversed) breaks K3: NOT READY.
- **Departure 1** (`TWS1_DEPARTURE_1_KR_MEMORY_LINE.md`): the memory line was raised from 2 GB to 3.5 GB because
  ARA6's own population block, required verbatim, builds the registered estimator twice. Templates were identical
  before and after.
- `TWS1.lean` exit 0 (both F1 words, the three F2 words, no window point fits, neither variant fits);
  `TWS1_MUTATE.lean` (planted: the step fits on canonical) exit 1. The Lean file certifies the arithmetic on the
  tables, not the harness.
- The script and stage 1 were built by an Opus subagent from the frozen criteria (`TWS1_BUILD_README.md`), then
  re-run here. Stage 2 was run once, here.
- By-hand expectation (criteria section 6): right (chi2 20 to 27, p 0.001 to 0.006, SMOOTH preferred by 15 to 20,
  BARE overshoots).

## Limits

- Not blind to DR4's bins or to TWR1's result; blind to the template.
- Errors as registered: diagonal, no offset. The undetected-companion question is untouched.
- Only the static hard-edged construction with TWR1's per-pair rule is graded. G2's gate is defined on the pooled
  estimator and keeps TWR1's reading; this lane is the binned reading beside G15. Neither word changes.

Files: `TWS1_CRITERIA.md`, `TWS1_DEPARTURE_1_KR_MEMORY_LINE.md`, `TWS1_BUILD_README.md`, `tws1.py`,
`tws1_stage1.out|json`, `tws1_stage1_MUTATE.out`, `tws1_stage2.out|json`, `tws1_after_result_offset.py|out`,
`tws1_make_lean.py`, `TWS1.lean`, `TWS1_MUTATE.lean`, `TWS1_lean.out`, `TWS1_MUTATE_lean.out`.
