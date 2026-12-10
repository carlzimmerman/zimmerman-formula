**GPC1 verdict: G11a-DATA PARTIAL / PARTIAL (canonical / alt); LCDM beside PARTIAL / PARTIAL; nothing closes G11a. The one allowed covariance change (C-AUG) lowers chi2 from 199 to 118, but the 0.5-1.1 Mpc group stays about 5 sigma short. Eddington bias makes it worse. The jackknife reading (58.8) fails the gate's own group test, and without Hartlap its chi2 is 78. It is a departure that only Carl can authorize.**

# GPC1 RESULT: G11a, the data and estimator assumptions behind the fail (gap pair C)

Written 2026-12-10. Carl's decision (2026-12-10): keep going on the honest gaps.
- **Criteria:** `FROZEN_CRITERIA.md`, committed alone first (origin 75ec4774da, local 3e5343bde7).
- **Code:** `gpc1.py`, committed as it first ran (local 2dbcc18850).
- **Departures:** D1 (memory only) and D2 (the reading of "allowed choice"), in `DEPARTURES.md`.
- **Outputs:** `gpc1.out` / `gpc1.json`, logs `run_main.txt`.

**Information only: adopts nothing, changes no gate word.** kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Cold dark energy is a gravitating field component. No network. Every input was already on disk.

**Baseline.** The corrected FRZ1 row is ISO1's. Carl's decision 2026-12-10 applied the erratum
(`closure_2026_12_10/CARLS_DECISION_2026-12-10_FRZ1_G11A_ERRATUM.md`, local d45a3cc518). **The erratum is applied and
no longer awaits Carl.** The corrected row:
- chi2 199.1 / 195.8;
- G1M +0.185 / +0.181;
- G3M +0.273 / +0.272;
- the model is low at every radius beyond 0.5 Mpc.

## 1. The covariance question, answered

- **Which covariance is registered?** B21's analytic covariance, on B21's data vector. PRX1 section 6(b) allows a new
  ESD, "its covariance" and a new lens catalogue only from a later release produced by the survey teams (D11a).
- **What the 58.8 is.** G11R1's 58.8 is not B21's data with another covariance. It changes three things together:
  - RAW11's own raw stack (another measurement, with its own calibration);
  - per-bin levels (4 fitted amplitudes, dof 44);
  - the jackknife with Hartlap.
- **Why it was not adopted, and why it does not close G11a even if authorized:**
  - It fails the registered statistic's group test. G1M reads **+0.113 (2.9 sigma)** canonical and **+0.131
    (3.3 sigma)** alt on K1000. On LEGACY it reads +0.072 (2.2 sigma) / +0.091 (2.7 sigma).
  - About a quarter of the chi2 drop is Hartlap's factor. Without it the same cell reads **78.0 / 84.1 on 44 dof
    (p 0.001 / 0.0003)**, above the 68.7 line.
  - The levels also rescue LCDM. Unfitted, LCDM's chi2 is 8954. The same jackknife-plus-levels cell gives it
    **70.65 / 44**, with every group inside 2 sigma (p 0.0066).
  - So the reading mostly measures what free levels absorb, not form B's shape.
- **Status.** Using the jackknife reading in place of the registered grade is a departure only Carl can authorize.
  It is printed beside the registered grade and never replaces it.

**Decomposition (form B W1 model, canonical; logA = data / model).**

| cell | G1M | G3M | chi2 / dof |
|---|---|---|---|
| registered: B21 data, B21 covariance | +0.185 (7.5 s) | +0.273 | 199.1 / 48 |
| raw K1000, B21 covariance, absolute (W3r) | +0.202 (8.4 s) | +0.113 | 226.6 / 48 |
| raw K1000, B21 covariance, levels (W3) | +0.104 (4.8 s) | +0.018 | 127.6 / 44 |
| raw K1000, jackknife, absolute (W-A) | +0.211 (4.9 s) | +0.182 | 92.3 / 48 |
| raw K1000, jackknife, levels, Hartlap (W4 = 58.8) | +0.113 (2.9 s) FAIL | +0.083 | 58.8 / 44 |
| same, no Hartlap | +0.113 (3.0 s) FAIL | +0.083 | 78.0 / 44 FAIL |

**Model-free null calibration (T1b), on the raw stacks.**

| check | K1000 | LEGACY |
|---|---|---|
| kappa_b = B21 level / raw level, bins 1-4 | 1.089, 0.912, 0.774, 0.846 | 0.887, 0.835, 0.743, 0.779 |
| median kappa sigma_rot / sigma_B21 at 0.08-0.45 Mpc (J1) | **1.014** | 0.869 |
| cross-shear null, tangential jackknife (J2) | chi2 50.7 / 48, p 0.368 | 51.3, p 0.345 |
| cross-shear null, B21 covariance / kappa^2 | 96.9, **p 0.000** | 70.6, p 0.019 |
| rotated-ellipticity null, B21 covariance / kappa^2 | 55.0, p 0.227 | 33.3, p 0.947 |
| sigma_jk / sigma_B21 per group (G100 to G3M) | 1.60, 1.60, 1.41, 1.47, 1.41 | 1.29, 1.26, 1.24, 1.21, 1.21 |

What the nulls say:
- **B21's covariance is a shape-noise covariance.** The rotated raw stack's scatter equals B21's sigma to 1 %
  (K1000).
- **The raw tangential jackknife is 1.4-1.6 times wider, at every radius, including the innermost.** That extra is
  signal-dependent scatter (halo-to-halo, and B21-style processing noise), not outer sample variance alone.
- **The cross-shear null on the raw stack fails under shape noise alone.** So the raw stack does carry noise beyond
  shape noise.
- Both J1 and J2 hold, so **C-AUG is ALLOWED by the frozen rule.**

## 2. Words (registered data vector B21, full statistic: every group within 2 sigma and p >= 0.01)

| cell (canonical) | G300 | G1M | G3M | chi2 / 48 | pass |
|---|---|---|---|---|---|
| base, REG | +0.053 | +0.185 (7.5 s) | +0.273 | 199.1 | no |
| base, **C-AUG** | +0.047 | +0.191 (5.0 s) | +0.321 | **117.8** | no |
| Eddington PRIMARY (sigma 0.118), REG / AUG | +0.065 / +0.059 | +0.199 / +0.203 | +0.289 / +0.335 | 205.4 / 120.9 | no |
| Eddington upper (0.166), REG / AUG | | +0.210 / +0.211 | | 210.6 / 123.2 | no |
| hot gas 0.5 M*, AUG | -0.057 | +0.071 (2.1 s) | +0.178 (3.4 s) | 80.3 | no |
| hot gas 1 M*, AUG | -0.126 (4.0 s) | -0.011 | +0.081 | 95.4 | no |
| Eddington PRIMARY + hot 0.5, AUG (best chi2) | -0.045 | +0.083 (2.5 s) | +0.190 (3.6 s) | **77.8** | no |

Alt reads the same within 0.01 dex in G1M (base AUG 118.9; best 89.2 / Eddington + hot 0.5, AUG).

| footing | form B word | why | LCDM beside |
|---|---|---|---|
| canonical | **PARTIAL** | no pass anywhere; C-AUG takes chi2 to 0.59 of base (clause ii); G1M never moves toward 0 under a data-justified choice | **PARTIAL** (8954 -> 4142 C-AUG; Eddington PRIMARY 5616; nothing passes) |
| alt | **PARTIAL** | same; 195.8 -> 118.9 | **PARTIAL** (same numbers; LCDM has no footing here) |

Like for like: **SHARED FAIL** still. No data-justified choice passes either side.

## 3. What each tested assumption does (the new tests)

- **M* scatter and Eddington bias (T2, never tested before).**
  - Measured on disk: 27,588 W10 lenses with a DESI DR1 spectroscopic mass. KiDS minus DESI: median -0.067, NMAD
    0.166, so sigma_K = 0.118 (PRIMARY) and 0.166 (upper).
  - The Tweedie shift is +0.013 / +0.016 / +0.001 / -0.029 dex in bins 1-4. Low-mass lenses get heavier, the top bin
    lighter.
  - For form B it moves G1M **away from zero**: +0.014 (PRIMARY), +0.025 (upper), +0.056 at a uniform 0.3.
  - For LCDM it helps strongly: G1M -0.604 -> -0.492, chi2 8954 -> 5616. Its steep SHMR amplifies the lighter top bin.
  - **Eddington bias does not help form B.**
- **Hot CGM on the registered chain (T3, a record bracket, not data).**
  - At f_hot = 1 the 0.5-1.1 Mpc group is fixed (G1M -0.020 / -0.024). But the same mass sends the inner groups
    0.10-0.14 dex low (4-6 sigma), so chi2 stays 177 / 222.
  - Hot gas lifts the whole profile. It cannot supply a deficit that grows with radius.
  - At f_hot 0.5 with C-AUG and Eddington, the best cell reads 77.8: G1M is 2.5 sigma and G3M 3.6 sigma short.
- **The covariance (T1).** C-AUG is the only change on B21's data that the nulls justify. It moves chi2 by a factor
  0.59 and G1M not at all (+0.185 -> +0.191, 7.5 -> 5.0 sigma). LEGACY's E gives the same.

## 4. Assumption ledger after GPC1 (largest allowed shift at 0.5-1.1 Mpc, on data on disk)

| assumption | tested by | shift (toward 0 is good) |
|---|---|---|
| covariance | GPC1 (C-AUG, nulls, Hartlap), G11R1, RAW11 | chi2 x0.59; G1M -0.006 (away) |
| M* scatter / Eddington | **GPC1 (new)** | G1M +0.014 to +0.025 away |
| hot CGM | GPC1 on the registered chain, RAW11 on raw | G1M -0.10 to -0.20 toward, but inner groups break |
| isolation | ISO1, KSI1, HFG1, KLG1, RAW11 info | f20 passes on the raw stack only (other sample, Carl's decision) |
| photo-z, Sigma_crit, boost, m, randoms, IA (dz sweep), cold gas, M* level, IMF | RAW11, KRR1 | each <= 0.03 |
| neighbour / two-halo counts | G11R1, RAW11, GLX1 | the erratum (W0 -> W1), now applied |

**Still untested, needing data not on disk:**
- B21's own per-patch ESD (to build a jackknife on the registered data vector itself);
- hot-gas masses for these lenses (X-ray or tSZ stacks of KiDS bright lenses);
- a KiDS-Legacy or Euclid survey-team ESD for isolated lenses (PRX1's D11a).

No fetch was made.

## 5. Controls

| control | result |
|---|---|
| K0 ISO1 | 199.1117588282 / 195.8266541520, rel 0; KRR1 grade identity 0: PASS |
| K0 G11R1 W4 | 58.8261340458 / 63.3682174101 exact: PASS |
| K0 LFX1 L0 | vector rel 0, chi2 8954.142456: PASS |
| K1 planted G1M x 10^0.1 | every grader recovers it to 1e-16: PASS |
| K1 Tweedie planted population | max dev 0.0086 dex (line 0.02): PASS |
| K2 sigma = 0, E x 0 | identical to base (d 0): PASS |
| MUTATE Tweedie sign flipped | G1M +0.0148 -> -0.0101 (opposite way): BITES |
| MUTATE E x 4 | chi2 117.8 -> 67.7: BITES |
| Lean | `GPC1.lean` (4 theorems) exit 0; `GPC1_MUTATE.lean` (CLOSES flag flipped) exit 1 |
| D1 re-run | the first attempt's base, K2, EDD_P, EDD_U and T1 lines are identical |
| Machine | peak RSS 2.83 GB, 669 s, nice 15, single thread, no network |

## 6. By-hand guess against the outcome

The guess was PARTIAL / PARTIAL with LCDM still failing, and that is what came out. Eddington was guessed to hurt
form B, and it does. The guess missed two things:
- C-AUG is allowed (J1 and J2 hold) and moves chi2 to 118, not just "some".
- Eddington helps LCDM a lot (chi2 8954 -> 5616), so LCDM reads PARTIAL too.
