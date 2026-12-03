# DR4SC1 result: why gamma-hat scatters between sub-samples

**Word (both footings): SCATTER EXPLAINED BY THE ESTIMATOR**, through candidate 1(b), the fit's normalisation fixed at the
full-union value. All twins and the second path PASS on both footings.

**POST HOC, information only.** No registered word changes: the 250 pc labels and DR4CS1 stay UNDECIDED on both footings.
Nothing is adopted. kappa = 1/2 and 5.41 FITTED. The fit's normalisation (the pipeline's nuisance "kappa") is a different
quantity. Footings are never pooled. No line here says the data confirm, support, rule out or close anything. Criteria
`FROZEN_CRITERIA.md` (aeff9ffa24, committed alone first). Code and outputs 701d7b44e9. Departures D-SC1-01 to 03.

## In plain words

The sub-samples' gamma-hat values move with the fit's normalisation. The frozen fit anchors this normalisation on the two
high-acceleration bins (close pairs), then reads gamma from how the low-acceleration bins rise above that anchor. In the
mocks and in the data, a higher normalisation goes with a lower gamma-hat (correlation -0.77 to -0.91). When every sub-sample
is refitted with the normalisation fixed at the whole union's value, most of the extra scatter goes away: 73 % (distance) and
91 % (magnitude) canonical, 71 % and 88 % alt.

This is a mechanism, not a cause. The estimator is not noisier than it says. In Newton mocks its quoted errors are about
right, and the uniform-boost mocks add no scatter. What happens is that the data's high-acceleration bins really differ
between sub-samples. The fitted normalisation is 5.4 and 3.8 sigma above Newton mocks in the 375-440 and 440-500 pc slices.
It is 6.6 sigma above in the faintest third. Those are exactly the sub-samples whose gamma-hat reads low. The anchor step
carries that difference into gamma.

The lane does not find what raises the close-pair velocities there:
- Hidden companions (DR4TR1's populations) raise the normalisation, and they raise it more with distance, which is roughly
  the data's shape. But they raise it too much overall and do not match the magnitude pattern. Taken alone, they make the
  gamma-hat scatter worse, not better.
- Re-weighting to a common mix of mass, separation and velocity S/N also makes the scatter worse.

Even with the normalisation fixed, the canonical distance slices still scatter more than their errors allow (tau 0.057,
p 0.007). The two slices at 125-190 and 250-310 pc stay high.

**Honest error for the combined gamma, if this explanation is taken.** Using the residual tau after fixing the
normalisation (0.057 canonical, 0.040 alt) in DR4UG1's headline gives:
- canonical: Delta +0.105 +- 0.034;
- alt: Delta +0.099 +- 0.030.

DR4UG1 quoted +- 0.047 / 0.037. Both values are measured above companion-free Newton mocks. This mixes the frozen fit's
sky-region values with the fixed-normalisation residual tau. It assumes the normalisation difference is something the sky
regions average over. And it measures the excess above a reference without the companion population, which by itself shifts
the sub-samples by +0.03 to +0.12. So it is an information number, not a reading. The registered words stay UNDECIDED.

## 1. Observed extra variance (frozen fit vs this lane's own Newton references, R = 64)

| footing | D: Q / dof (p), tau | G: Q / dof (p), tau |
|---|---|---|
| canonical | 20.8 / 6 (0.002), 0.109 | 11.0 / 2 (0.004), 0.095 |
| alt | 12.8 / 6 (0.047), 0.073 | 7.4 / 2 (0.024), 0.070 |

These match DR4UG1 (0.107 / 0.102, 0.068 / 0.073). K0 PASS: the data fits equal DR4UG1's exactly.

## 2. Share of the extra variance explained (share = 1 - tau2 after / tau2_obs; error = pseudo-data noise and sky bootstrap)

| candidate | canonical D | canonical G | alt D | alt G |
|---|---|---|---|---|
| 1(a) estimator, uniform slight boost (TP6) | -0.03 +- 0.22 | +0.06 +- 0.21 | -0.00 +- 0.51 | +0.11 +- 0.35 |
| 1(a) estimator, uniform 250 pc-size boost (T) | +0.04 +- 0.27 | +0.07 +- 0.27 | +0.19 +- 0.52 | +0.09 +- 0.45 |
| **1(b) the fit's normalisation fixed** | **+0.73 +- 0.07** | **+0.91 +- 0.06** | **+0.71 +- 0.14** | **+0.88 +- 0.10** |
| 2 companions, central (C) | -0.15 +- 0.24 | -0.18 +- 0.26 | -0.35 +- 0.59 | -0.23 +- 0.44 |
| 2 companions, HI corner | -0.98 +- 0.46 | -1.01 +- 0.39 | -2.24 +- 0.94 | -1.00 +- 0.62 |
| 3 composition (re-weighted) | -0.20 +- 0.25 | -0.67 +- 0.29 | -0.63 +- 0.52 | -0.84 +- 0.55 |
| best pair: normalisation fixed + T (can.), + re-weighting + TP6 (alt) | +0.79 | +0.92 | +0.86 | +0.97 |

How often each truth's mock skies show at least the data's frozen-fit scatter (p_X):
- Newton: 0.000 / 0.000 canonical, 0.047 / 0.016 alt.
- Uniform boosts: 0.000-0.094.
- Central companions: 0.000-0.125.
- HI corner: 0.08-0.69, but HI overshoots the levels badly (DR4TR1).

Fixing the normalisation together with a companion truth explains less than fixing it alone: (K, C) gives 0.51 / 0.33
canonical and 0.17 / -0.25 alt. Residual p after the normalisation is fixed (Newton truth):
- canonical: D 0.007, G 0.12;
- alt: D 0.065, G 0.16.

## 3. Is sigma_fit honest? (Newton mocks; SD of gamma-hat / median sigma_fit)

| subset size | canonical | alt | P(abs z > 2), canonical | on grid floor / ceiling |
|---|---|---|---|---|
| U 20,527 | 1.03 | 1.01 | 0.03 | 0 |
| G terciles 6,842 | 0.97-1.13 | 1.02-1.07 | 0.05-0.17 | 0-0.11 |
| D slices 1,510-3,646 | 0.91-1.16 | 0.96-1.16 | 0.08-0.23 | 0.03-0.17 |
| random 3,000 / 2,000 / 1,000 | 1.13 / 1.02 / 1.20 | 1.13 / 1.05 / 1.22 | 0.19 / 0.17 / 0.26 | 0.09 / 0.11 / 0.27 |

- **Core width.** sigma_fit understates the true scatter by 0-25 %.
- **Tails.** For 1,000-3,000 pairs the tails are heavy: 17-26 % of fits land beyond 2 sigma_fit. Much of that comes from the
  grid floor (0.90) and ceiling, where sigma_fit truncates. One example: the data's canonical 375-440 pc slice sits on the
  floor with sigma_fit 0.020 against a mock SD of 0.062.
- **DR4UG1's error rule.** Its rule sigma = max(sigma_fit, mock SD) handles this. Newton skies used as pseudo-data read
  p < 0.05 in 2-6 % of cases (TW-A). With sigma_fit alone they read p < 0.05 in 39-45 % (D) and 11-14 % (G).
- **The fit's normalisation.** It never needed the anchor fallback. Its mock SD is 0.009 for U and 0.02-0.04 for D slices.
  corr(gamma-hat, normalisation) is -0.77 to -0.91 in every subset and on both footings.
- **The data.** The same correlation across subsets is -0.79 (D) and -0.91 (G) canonical, -0.69 and -0.89 alt.

## 4. The data's fitted normalisation (information, D-SC1-02; `sc1_kfit_info.out`)

z of each subset's normalisation against Newton mocks:
- canonical D: +0.0, -1.9, +1.4, +0.0, +1.9, **+5.4, +3.8** (chi2 about the family mean 36.3 / 6);
- canonical G: +1.9, -1.2, **+6.6** (30.8 / 2);
- alt: similar (27.1 / 6, 27.9 / 2).

Against the central-companion mocks, the distance pattern's shape fits (centred chi2 10.1 / 6 canonical, 6.6 / 6 alt), but
every slice sits 0.2-4.0 sigma below. The magnitude pattern does not fit: brightest and middle thirds -5 sigma, faintest +1,
centred 26 / 2. Union normalisation: 1.042 / 1.041 (Newton mocks about 1.00).

## Twins and second path (both footings PASS)

- **TW-A, Newton with honest errors.** The family test reads p < 0.05 in this share of skies:
  - canonical: D 0.016, G 0.062;
  - alt: D 0.047, G 0.062.

  The mean tau2 is about 0 (|mean| <= 0.00008 against bounds of 0.0012-0.003).
- **TW-B, planted distance systematic** (1.25 in three slices). The D family reads p < 0.05 in 0.95 / 0.98 of skies. The
  median share explained by the planted truth is +1.03 / +1.02; by a uniform boost, -0.05 / -0.01.
- **TW-C, mutated 250-310 pc slice** (1.40). Caught in 0.98 / 1.00 of skies (mean z +5.4 / +5.6).
- **Second path, frozen CLI** (D_125_190 and G_1). Differences are 0.0000 / 0.0000 and 0.0075 / 0.0025, each within
  sigma_fit / 2.

## Caveats

- **POST HOC.** The data's per-subset numbers were known before freezing (disclosed). Candidate 1(b) was declared before any
  fixed-normalisation number was computed.
- **The estimator word moves the scatter; it does not remove it.** After fixing, the scatter moves from gamma into the fit's
  normalisation. That normalisation differs between the data's sub-samples far beyond the mocks (section 4), and its cause is
  not identified.
- **Fixing the normalisation is only right if one common normalisation holds.** The data show it does not hold for the
  far and faint sub-samples. The fixed-normalisation sigma_fit is also about half the frozen one, so part of the share comes
  from leaving the anchor uncertainty out. Mock references and SDs are computed with the same estimator, so the comparison is
  like for like.
- **Canonical distance slices stay above their errors after fixing** (p 0.007). The 125-190 and 250-310 pc slices stay high.
- **Composition weights are coarse:** 27 cells, cap 10. The 0-125 pc slice keeps an effective N of only 320 and loses 17 %
  of the union mix. The faintest third loses nothing, but the brightest loses 17 %.
- **The companion population is DR4TR1's PROVISIONAL one.** Only C and HI were run; the LO corner and the brackets were not.
- **The references are companion-free Newton mocks.** The best-pair line was chosen after the fact out of 20 pairs (as the
  criteria allow).
- **R = 64.** The sigma_fit honesty table has no rows for the two samples themselves (D-SC1-01).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
