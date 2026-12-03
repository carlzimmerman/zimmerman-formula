# DR4MJ1 RESULT: joint odds, form B against LCDM's halo predicted in advance, four Gaia DR4 Milky Way probes

**POST HOC CONSOLIDATION: every input had been seen, and each lane's word was known, before this lane began.**
Information only: it changes no registered label and no lane label. Nothing is adopted; form B stays the adopted form;
kappa = 1/2 and the share 5.41 are FITTED; Rule 6 stays ADOPTED; footings never pooled. **The rotation curve and the
vertical force are self-built by this project and so are not independent of the theory's author.**

## Words (LFL1's convention and thresholds, unchanged; criteria 9cbc1ba4cb)

| joint | canonical | alt |
|---|---|---|
| **J3 = curve + vertical force + RR Lyrae slope (carries the word)** | **LEVEL** (Delta +1.34 .. +1.88 over the four R0) | **LEVEL** (Delta +3.05 .. +3.06) |
| J4 = J3 + quasar glide (printed beside) | LEVEL (Delta -5.15 .. -5.58) | LEVEL (Delta +0.34 .. +0.66) |

J3 and J4 give the same word on both footings. A preference word needs |Delta| >= 9; none is near.

## The odds, in plain language

Treating only these two predictions as candidates, with even prior odds, and with the baryon scale, the halo mass and R0
each counted once across the probes: on J3 the raw Bayes factor is 17.9 : 1 (canonical) and 32.6 : 1 (alt) for form B.
**Those raw factors are not calibrated.** In mock universes where the predicted halo is true, J3's factor still comes out
above 1 half the time (median ln BF +0.17 / +0.27): the halo's wider band and four masses pay an Occam price, and the
RR Lyrae slope sits outside both bands. Calibrated against the mocks, the observed J3 value is **2.9 : 1 (canonical) and
5.6 : 1 (alt)** for form B, i.e. a probability of form B of **0.74 / 0.85** under a 1:1 prior between the two named
predictions only. Adding the quasar glide (J4) turns it to **0.039 : 1 canonical** (P(form B) 0.04) and **1.5 : 1 alt**
(0.60). Which of those two you believe depends almost entirely on whether the glide measures the axisymmetric radial
force; QAC1's own red team says it sits 20-28 % above every direct V_c^2/R0 for every model. None of these numbers is
the probability that form B is true (other models exist; "LCDM" here is one construction), and the power table below
shows these four probes almost never produce a preference word whichever prediction is true.

## Per probe (each lane's own likelihood and error model; Delta = chi2_halo - chi2_formB, profile over s and M)

| probe (lane, commit) | canonical: Delta / profile LR / BF | alt: Delta / profile LR / BF | lane's own word |
|---|---|---|---|
| C rotation curve, 39 pts (LFL1 5894ebe043 on SB1 06cbd3ce2f), R0 8.178 | -0.48 / 0.79 / 2.35 (R0-marg. 2.40) | +0.23 / 1.12 / 3.41 (3.23) | LEVEL / LEVEL |
| K vertical force, 9 cells (KZD1 7ff0de6305) | -0.46 / 0.80 / 1.15 | -0.40 / 0.82 / 1.05 | LEVEL / LEVEL |
| O RR Lyrae halo slope H1 (OCR1 c0d0fe2a42, before the BHB cross-match) | +2.76 / 3.98 / 15.2 | +3.30 / 5.20 / 20.1 | LEVEL (FRAGILE) |
| Q quasar glide (QAC1 6c969a0b2c, red team 7e57664522), R0 8.122 | -13.92 / 0.001 / 0.001 | -8.03 / 0.018 / 0.019 (R0-marg. 0.016) | PREDICTED HALO PREFERRED |

BF = mean likelihood over s (uniform on the census band) for form B over the mean over s and the four masses for the
halo, chi2 only. Reproduction checks all pass (C Delta and BF to MWD1's 2-decimal values; K Delta -0.456 / -0.404
against stored -0.463 / -0.410; O d_B 2.820 / 2.724, d_L 3.274 exact; Q d_F 3.93 / 3.10, d_L 1.25).

## Joint (shared s, M200, R0 marginalised once)

| | canonical | alt |
|---|---|---|
| J3 BF form B : halo (ln) | 17.93 (+2.886) | 32.56 (+3.483) |
| J3 product of per-probe BFs (wrong on purpose) | 42.0 (+3.738) | 68.0 (+4.220) |
| J3 with covariance determinant (information) | 31.3 | 43.7 |
| J4 BF (ln) | 0.060 (-2.818) | 1.73 (+0.548) |
| J4 product (wrong on purpose) | 0.027 (-3.613) | 1.07 (+0.070) |
| J4 with determinant (information) | 0.094 | 2.01 |

## Calibration (2,000 posterior-predictive mocks per truth, footing and joint; model floors not drawn)

| | J3 canonical | J3 alt | J4 canonical | J4 alt |
|---|---|---|---|---|
| ln BF, form B true, 16/50/84 % | +1.13 / +2.94 / +5.12 | +0.83 / +2.38 / +4.04 | -0.13 / +1.32 / +2.82 | -0.28 / +1.10 / +2.27 |
| ln BF, halo true, 16/50/84 % | -1.40 / +0.17 / +1.86 | -1.57 / +0.27 / +1.80 | -4.61 / -2.26 / -0.40 | -2.92 / -1.00 / +0.61 |
| calibrated odds F : L at the observed value (1:1) | 2.90 | 5.63 | 0.039 | 1.50 |
| P(form B), calibrated (nominal) | 0.74 (0.95) | 0.85 (0.97) | 0.04 (0.06) | 0.60 (0.63) |
| power: FORM B PREFERRED when form B true (wrong side) | 0.090 (0.000) | 0.025 (0.001) | 0.001 (0.000) | 0.000 (0.000) |
| power: PREDICTED HALO PREFERRED when halo true (wrong side) | 0.005 (0.004) | 0.024 (0.001) | 0.077 (0.000) | 0.029 (0.000) |

## Twins

| twin | result |
|---|---|
| T1 form-B universe (noise-free, s 1, R0 8.178): Delta > 0, ln BF > 0, both joints and footings | PASS (J3 ln BF +2.03 / +1.68; J4 +2.55 / +1.81) |
| T1 mock median ln BF > 0 when form B true | PASS (all four) |
| T2 halo universe (1.17e12, s 1, R0 8.178): Delta < 0, ln BF < 0 | PASS (J3 -1.38 / -1.26; J4 -2.37 / -1.47) |
| **T2 mock median ln BF < 0 when halo true** | **FAILS for J3 on both footings** (+0.17 / +0.27); passes for J4 (-2.26 / -1.00). J3's uncalibrated factor leans to form B; read only its calibrated odds |
| T3 multiplying per-probe factors differs and is overconfident | BITES on all four (|d ln BF| 0.48-0.85 at the data; mean |ln BF| and log-loss larger for the product) |
| T4 mutated curve point (16.24 kpc x 1.10, scratch copy) | PASS: the sha256 pin stops the run; bypassed, ln BF_J3 moves +0.13 / +0.27 |
| T5 independent second path (`dr4mj1_path2.py`) | PASS: ln BF and Delta agree to 1e-14 (numpy printed spurious matmul warnings; values identical) |

## Caveats, every one

- POST HOC: the J3-carries-the-word choice was made knowing QAC1's word was halo-side; J3 and J4 give the same word.
- J3's form-B edge comes mostly from the RR Lyrae slope (BF 15 / 20 alone). That probe is FRAGILE in its own lane (four
  of six density brackets change its word), both models fit it poorly (d 2.8 / 3.3 sigma), and OCR1's other halo route
  (BHB, still on DR3 proper motions) gives s = -0.157 +- 0.053, inside the halo band and 3.0 sigma from the RR Lyrae
  value. OCR1 still waits on one cross-match; this lane used its committed DR4 result at c0d0fe2a42.
- The quasar glide's model mapping (g_R = V_c^2/R0) is in doubt for both models (QAC1 red team); the mocks cannot carry
  that kind of failure, so J4's calibration is conditional on the mapping.
- KZD1's measurement covariance is rebuilt from its stored per-cell bootstrap sigma and eight systematic vectors; the
  bootstrap's off-diagonal part was not saved (Delta -0.456 vs stored -0.463).
- Given (s, M, R0) the probes are treated as independent and each lane's model floor (2 % / 5 % / 4 % / none) as
  independent; KZD1's rotation correction uses the curve's inner slope (stored shift zero). K and O enter at their
  analysis R0 only.
- Priors: s uniform over the census band, the four masses equal, the four R0 values equal; the factors move with them.
- Self-built curve and vertical force, not independent of the theory's author.

## Files and pins

`FROZEN_CRITERIA.md` (9cbc1ba4cb, committed alone); `dr4mj1.py`, `dr4mj1.out` / `.json`, `dr4mj1_t4.out`,
`dr4mj1_path2.py` / `.out`, `mocks/*.npz` (28e9aac8c0). Inputs pinned by sha256 prefix in the criteria; base commit
7d19a02cf5. No network, no new data, nothing written into any other lane's folder.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
