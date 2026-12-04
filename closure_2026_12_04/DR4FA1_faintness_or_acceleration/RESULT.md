# DR4FA1 result: does the faint-companion excess follow the fainter star's magnitude or the pair's acceleration?

**POST HOC, not blind. Information only. No weight for any registered label in either direction.** The registered DR4
wide-binary labels and DR4CS1's registered word stay UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Footings never
pooled. Matching on g_N does not depend on the footing; a0 enters only the planted templates, so the words are given per
footing. Rule 6 and P9 stay ADOPTED. Nothing is adopted. Nothing here says data confirm, support, rule out or close anything.
Criteria `FROZEN_CRITERIA.md` committed alone first (e08b30c962); code committed before any run (b25c397da0); mock-only
power and twins run and committed before any data Delta (b5f2a53444); departures D-FA1-01 (b5f2a53444, amended twins
89aab36b28) and D-FA1-02 (94c90fac77); data outputs b16af95dc9. One run of each script. No network.

## The words

| | canonical | alt | frozen rule alone | information (D-FA1-01 amended rule) |
|---|---|---|---|---|
| **U** (< 250 pc) | **NO WORD** (G0 failed; twins T-N, T-S failed) | **NO WORD** (same) | ACCELERATION CARRIES IT (second arm without power), both footings | not given (G0 failed) |
| **V** (250-500 pc) | **NO WORD** (twin T-N failed) | **NO WORD** (T-N, T-S failed) | FAINTNESS CARRIES IT (second arm without power), both footings | FAINTNESS CARRIES IT (second arm without power), both footings |
| **U against V** at matched g_N and absolute magnitude | **U AND V DIFFER** | **U AND V DIFFER** | same | same |

- The per-sample words are NO WORD because the twins and the reproduction gate caught two flaws in this lane's own frozen
  design, both on mock skies before any data number (D-FA1-01) or in the reproduction (D-FA1-02). They are explained below.
  The tables stand.
- The second question has its word. U and V differ by **D_UV = +0.073 +- 0.013 (5.6 sigma)** at matched g_N and matched
  absolute magnitude of the fainter star. The power was 0.95 and the Newton twin passed 10 of 10.

## In plain words

At a fixed separation, a pair with a fainter companion is lighter, so its internal acceleration is lower. If the excess
were a function of acceleration, comparing faint and bright pairs at the same acceleration should make the faint-companion
excess go away. We did that comparison. In the far sample (V) most of the excess stays. At matched separation it is +0.083.
At matched acceleration it is +0.072 +- 0.014, about 87 % of the row. A pure acceleration law, planted in Newton mock
skies, keeps only about 8 % of its own row under the same matching. A pure faintness inflation keeps about 96 %. V's data
sit with the faintness plant: 0.6 sigma from it and 4.7 sigma from the acceleration plant. An independent second path gives
+0.077 +- 0.014.

The size of the row also argues against acceleration. The project's record-size law (TP6) makes only 4-6 % of a +0.084
row. A law of the same shape has to be 20-25 times stronger (ginf - 1 about 1.8) to make the whole row. Such a law
would then make pairs at low acceleration move about 70 % faster than pairs at high acceleration, at the same magnitude.
The data show +0.048 +- 0.013 there.

That +0.048 is not nothing. At matched magnitude, low-acceleration pairs do carry more excess (3.6 sigma in V, 2.1 in U),
about the size the record-size law gives (+0.031 / +0.038). But wide-minus-narrow separation (+0.043) and G M / s
(+0.048) give the same number, and the test of that arm had too little power (0.55 / 0.75) to tell a TP6-size law from no
law. So this lane cannot say whether that part goes with acceleration, separation or orbital speed.

In the near sample (U) the picture is less clear. The row is smaller (+0.051 at matched separation) and drops to +0.034 +-
0.017 at matched acceleration. That is 1.6-1.75 sigma above what pure acceleration leaves and 2.9 sigma below what pure
faintness gives. The U row also moves with weighting choices by up to 0.019 (D-FA1-02), so U carries little weight.

Apparent against absolute magnitude: in both samples, at matched absolute magnitude, apparent faintness still carries excess
(U +0.037 +- 0.017, V +0.045 +- 0.014). At matched apparent magnitude, absolute faintness carries none (U -0.008 +- 0.017,
V -0.016 +- 0.013). The faintness plant predicts this pattern (+0.032 / +0.022 and +0.002 / +0.000). The acceleration plant
predicts the reverse ordering (+0.014 / +0.011 and +0.033 / +0.011).

Distance: at the same acceleration and the same absolute magnitude, the far sample carries +0.073 +- 0.013 more excess than
the near one. A boost that depends only on acceleration predicts no difference (TP6 plant: +0.001). An inflation that
depends on apparent magnitude predicts +0.042, because the far sample's stars look fainter. The data difference is larger
than either.

## 1. Gates, error check, second path

| check | U | V |
|---|---|---|
| G0: F_s against DR4RS1 (+-0.001) | +0.0510 +- 0.0171 vs +0.0544 **FAIL** | +0.0829 +- 0.0137 vs +0.0836 PASS |
| D-FA1-02: F_s with DR4RS1's own functions and bootstrap key | +0.05435 (exact) | +0.08364 (exact) |
| D-FA1-02: equal-weight mean over the 14 cells (information) | +0.0349 | +0.0827 |
| E1: SD of z(C1) / z(G_m) over 30 Newton skies | 0.97 / 0.99 (no inflation) | 0.95 / 1.11 (no inflation) |
| Second path C1_2 (IPW, 28 fine log g_N bins) | +0.0399 +- 0.0186 AGREE | +0.0768 +- 0.0137 AGREE |

## 2. The two-by-two (data; matched differences of halves, 14 matching cells, statistical errors)

| row | U | V | A*_can / A*_alt expects (U; V) | B* expects (U; V) | TP6_can / alt expects (U; V) |
|---|---|---|---|---|---|
| **F_s** faint - bright at matched s | +0.051 +- 0.017 (z 2.99) | **+0.083 +- 0.014 (z 6.04)** | +0.101 / +0.101; +0.084 / +0.083 | +0.087; +0.084 | +0.004 / +0.005; +0.004 / +0.005 |
| **C1** faint - bright at matched g_N (headline) | +0.034 +- 0.017 (z 1.96) | **+0.072 +- 0.014 (z 5.23)** | +0.004 / +0.007; +0.007 / +0.007 | +0.083; +0.081 | -0.001 / +0.001; +0.001 / +0.001 |
| C1v faint - bright at matched G M / s | +0.025 +- 0.018 (z 1.41) | +0.062 +- 0.014 (z 4.49) | -0.066 / -0.068; -0.060 / -0.060 | +0.077; +0.076 | -0.002 / -0.003; -0.003 / -0.003 |
| **G_m** low - high g_N at matched apparent m | +0.036 +- 0.018 (z 2.08) | **+0.048 +- 0.013 (z 3.60)** | +0.698 / +0.702; +0.679 / +0.681 | +0.001; +0.001 | +0.029 / +0.035; +0.031 / +0.038 |
| V_m low - high G M / s at matched m | +0.039 +- 0.017 (z 2.23) | +0.048 +- 0.014 (z 3.58) | +0.675 / +0.678; +0.674 / +0.675 | +0.002; +0.001 | +0.029 / +0.035; +0.030 / +0.037 |
| S_m wide - narrow s at matched m (info) | +0.034 +- 0.017 (z 1.96) | +0.043 +- 0.013 (z 3.23) | +0.675 / +0.678; +0.675 / +0.676 | +0.002; +0.002 | +0.027 / +0.034; +0.031 / +0.038 |
| C1a faint - bright absolute at matched g_N (variant) | +0.011 +- 0.017 (z 0.66) | +0.056 +- 0.014 (z 4.05) | +0.008 / +0.007; +0.006 / +0.005 | +0.072; +0.076 | +0.001 / +0.000; +0.000 / +0.001 |
| G_ma low - high g_N at matched absolute (variant) | +0.047 +- 0.017 (z 2.70) | +0.048 +- 0.014 (z 3.57) | +0.701 / +0.704; +0.677 / +0.679 | +0.002; +0.001 | +0.030 / +0.037; +0.029 / +0.036 |
| AmA apparent faint - bright at matched absolute (info) | +0.037 +- 0.017 (z 2.18) | +0.045 +- 0.014 (z 3.27) | +0.014 / +0.013; +0.011 / +0.010 | +0.032; +0.022 | +0.000 / +0.001; +0.001 / +0.001 |
| AaM absolute faint - bright at matched apparent (info) | -0.008 +- 0.017 (z -0.49) | -0.016 +- 0.013 (z -1.20) | +0.033 / +0.031; +0.011 / +0.010 | +0.002; +0.000 | +0.002 / +0.001; +0.001 / +0.000 |

Expectations are paired means (planted minus the same sky unplanted) over calibration skies 54-63; their SEMs are
0.0003-0.006 (`fa1_power.out`). The Newton skies' own means on these rows are within 0.004, except U's AmA (-0.013).

What the halves are (medians, faint / bright half): at matched s, M 1.02 / 1.52 Msun (U) and 1.35 / 1.88 (V), log g_N
-9.49 / -9.32 and -9.41 / -9.27, at equal s. At matched g_N, the faint half sits at smaller s (U 3.9 / 4.7 kAU, V 4.2 /
4.9), with equal median g_N. For G_m the low-g_N half is the wide half (U 7.8 / 2.8 kAU, V 8.4 / 2.9) with almost equal
mass.

Per-cell C1 differences (`fa1_results.out`): V is positive in 13 of 14 g_N cells; U scatters (-0.063 to +0.195).

**Decision statistics** (k_A = A*'s C1, k_B = B*'s C1, g_B = B*'s G_m; zF = (C1 - k_A)/s, zB = (k_B - C1)/s,
zG = (G_m - g_B)/s):

| | zF | zB | zG | power C1 | power G_m |
|---|---|---|---|---|---|
| U canonical | +1.75 | +2.85 | +2.05 | 0.80 (A*-side 0.80, B*-side 1.00) | 0.45 |
| U alt | +1.58 | +2.85 | +2.05 | 0.80 | 0.50 |
| V canonical | +4.73 | +0.61 | +3.50 | 1.00 | 0.55 |
| V alt | +4.74 | +0.61 | +3.50 | 1.00 | 0.75 |

## 3. Plants and power (mock skies only, run and committed before the data)

- **A*_f**: TP6's shape 1 + (ginf - 1) yE / (yE + y) at the projected mock g_N, scaled to V's paired F_s = +0.0836: **ginf -
  1 = 1.786 (canonical) / 1.820 (alt)**, against TP6's 0.0725 / 0.0900. **B***: vtilde x (1 + 0.0381 per magnitude of the
  fainter star above G 13).
- A record-size TP6 law makes F_s = +0.004 / +0.005 in each sample: **4-6 % of the row** (`fa1_power.out` section 2).
- Power: C1 U 0.80 / 0.80, V 1.00 / 1.00; G_m U 0.45 / 0.50, V 0.55 / 0.75 (**below 0.80: the second arm carries no word**);
  G_m with A* in place of TP6 1.00; D_UV 0.95 / 0.95 (B* expects +0.042, TP6 +0.001 / +0.001, A* +0.004 / +0.003).
- COMP information plant (the record's fixed added velocity, skies 0-9, mean against Newton): F_s +0.015 / +0.015, C1
  +0.005 / +0.010, C1v +0.002 / +0.005, G_m +0.056 / +0.041, V_m +0.057 / +0.039, S_m +0.048 / +0.040 (U / V). A fixed
  added velocity makes a small faint row, and matching on G M / s removes most of it. It also makes a G_m of the data's
  size.

## 4. Twins

| twin (pass line) | U canonical | U alt | V canonical | V alt |
|---|---|---|---|---|
| T-A: A* reads ACCELERATION (>= 8/10) | 10 PASS | 10 PASS | 10 PASS | 10 PASS |
| T-B: B* reads FAINTNESS (>= 8/10) | 9 PASS | 9 PASS | 10 PASS | 10 PASS |
| T-N: Newton reads neither (>= 9/10) | **0 FAIL** | **0 FAIL** | **0 FAIL** | **0 FAIL** |
| T-S: mass scramble (true Red >= 2s in >= 8; scrambled abs z < 2 in >= 8) | 10; **7 FAIL** | 10; **6 FAIL** | 10; 9 PASS | 10; **7 FAIL** |
| T-UV-N: Newton U-V abs z < 2 (>= 9/10) | 10 PASS (both footings) | | | |
| D-FA1-01 amended: T-A' / T-B' / T-N' / T-S' | 10 / 9 / 10 / PASS | 10 / 9 / 10 / PASS | 10 / 10 / 10 / PASS | 10 / 10 / 10 / PASS |

Why they failed (D-FA1-01, mock skies only, before any data Delta):
- **T-N.** The G_m arm had too little power everywhere, so the frozen rule dropped its conditions. ACCELERATION CARRIES IT
  then needed only C1 near A*'s residual and well below B*'s. A Newton sky has no row at all, so it met both. The rule never
  asked whether a row existed. The amended reading adds that condition (F_s >= 2 sigma, else NO ROW); then Newton reads NO
  ROW 10 of 10.
- **T-S.** The scramble does its job on average: on A* skies, true-mass C1 is -0.007 / +0.013, scrambled C1 is +0.087 /
  +0.085, against F_s +0.088 / +0.084. But the pass line took sigma from Newton skies (U 0.008, V 0.005). A plant this large
  adds scatter once the cells mix pairs of different true mass: the scrambled Red has SD about 0.016 in U. Amended (mean
  within 2 SEM of zero): passes everywhere.

## Two readings, at equal strength

- **Contamination tied to faintness.** In V, matching on acceleration keeps 87 % of the faint row. A faintness inflation keeps
  96 %, an acceleration law 8 %. At matched absolute magnitude, apparent faintness still carries excess. At matched apparent
  magnitude, absolute faintness carries none. At matched acceleration and absolute magnitude, the farther sample (whose
  stars look fainter) carries more. All of that is what an apparent-magnitude effect does: astrometric quality, or
  companions that are harder to veto in faint stars. An acceleration law large enough to make the row would make
  low-acceleration pairs about 0.68 faster than high-acceleration ones at fixed magnitude. The data show +0.048. The U-V
  difference (+0.073) is even larger than the faintness plant's +0.042, so something tied to distance remains beyond the
  simple per-magnitude inflation used here.
- **An acceleration-scale boost.** At matched magnitude, low-g_N pairs do carry more excess: +0.048 +- 0.013 in V (3.6
  sigma) and +0.036 +- 0.018 in U. That is the size a record-size law gives (+0.031 / +0.038) or a little more, and it shows
  in the absolute-magnitude variant too (+0.048 / +0.047). A boost of that size makes only 4-6 % of the faint row. So the
  boost reading does not need to explain the row. It can sit beside a faintness effect that does, and the frozen "BOTH
  CARRY PART" outcome was only out of reach because that arm lacked power. In U, the row falls more under matching on g_N
  (66 % kept), and the rule alone there leans to acceleration (zF 1.6-1.75, zB 2.85). The U-V difference at matched g_N and
  magnitude cannot come from a boost that depends only on g_N. Under this reading it would be contamination layered on top.

## Caveats (all)

- POST HOC on samples already examined many times; DR4RS1's row, DR4KN1, WMC1, DR4BF1, DR4CT1, DR4NF1 and DR4ZX1 were
  read before freezing (criteria section 0).
- Every per-sample word is NO WORD. The frozen word rule had a flaw (no existence condition), and the scramble twin's
  sigma came from Newton skies. Both were found on mock skies before any data Delta. The amended reading is information
  only and was declared before the data run. U's G0 failed because the bootstrap seed sets the inverse-variance weights.
  The tolerance 0.001 was set without allowing for that. U's row moves by up to 0.019 between weightings (DR4RS1's seeds
  +0.054, this lane's +0.051, equal weights +0.035).
- The G_m arm (does g_N carry excess at matched faintness?) had power 0.45-0.75 against a record-size law. G_m, V_m and S_m
  are equal within errors in both samples. This lane does not separate g_N from separation or from G M / s. DR4KN1 found the
  same thing by a different route.
- A* is TP6's shape scaled up 20-25 times. A different g_N law shape would leave a different residual under matching;
  only this shape was planted. B* is one functional form (linear in magnitude above G 13); the real faintness effect need
  not be linear, and its U-V prediction depends on that form.
- The mass-calibration reading (WMC1: catalogue masses too low for faint M dwarfs) is not represented in the mocks; the
  mocks treat the mass-luminosity relation as exact. It is a function of absolute magnitude. The AaM row (absolute at
  matched apparent: -0.008 / -0.016) does not show it, but in V absolute and apparent magnitude differ only by a 1.5 mag
  distance spread, so that lever is short. Mass errors (about 0.03-0.05 dex in g_N) are not in the mocks either.
- Plants are applied as multiplicative factors on conditioned Newton skies (projected g_N, not 3-D; not re-conditioned on
  the cuts). The record's T_canonical / T_alt skies carry the 250 pc gamma-hat (1.1375 / 1.1575), not TP6, and were not used.
- Mock pairs carry their real pair's labels (halves); their cells come from their own mock s (it tracks the real s to 1 %).
- The U-V grid has 30 cells. U is thin at bright absolute magnitudes and V at faint ones (about 46-110 pairs in V's faintest
  column). Errors are statistical plus mock scatter only.

## Files

`FROZEN_CRITERIA.md` (e08b30c962); `fa1_common.py`, `fa1_power.py`, `fa1_run.py`, `fa1_check.py`, `fa1_words.py`
(b25c397da0); `fa1_power.json/.out`, `DEPARTURES.md` D-FA1-01, `fa1_d1.py` (b5f2a53444); `fa1_d1_twins.json/.out`
(89aab36b28); D-FA1-02, `fa1_d2.py` (94c90fac77); `fa1_results.json/.out`, `fa1_check.json/.out`, `fa1_words.json/.out`,
`fa1_d1_data.json/.out`, `fa1_d2.json/.out` (b16af95dc9); this file. Pool cache in `_external_data/dr4fa1_work/` (out of
git). Compute: power and twins 70 s, data run 4 s, second path and words under 1 min; one process at nice 17; no network.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. No registered label changes.
