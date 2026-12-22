# LCK2 RESULT: EXISTING DATA DO NOT SEPARATE (canonical) / EXISTING DATA DO NOT SEPARATE (alt)

Criteria `../FROZEN_CRITERIA.md` section 2, committed alone first (local 23f5b0d6da). Information only; no gate word moves; kappa = 1/2 FITTED; footings never pooled.
No new data, no search, no download: the four samples are A0ZB5's, rebuilt by executing its own script up to its forecast section, with its errors read from `a0zb5.json`.

## What the lock predicts
A lock holds r = rho / a0^2 fixed, so a0(z)/a0(0) = sqrt(rho(z)/rho(0)) for whatever density is locked.
- Canonical (rho_DE locked): with a cosmological constant a0 is flat, exactly the fixed-Lambda law. Only an evolving dark energy moves it.
- Alt (critical density locked): a0 follows H(z), with or without evolving dark energy.

| case | z 0.5 | z 1 | z 1.5 | z 2 | z 2.5 | z 3 |
|---|---|---|---|---|---|---|
| C0 canonical, Lambda = fixed-Lambda law | 1 | 1 | 1 | 1 | 1 | 1 |
| C1 canonical, DES5 (w0 -0.752, wa -0.86) | 1.060 | 1.009 | 0.935 | 0.862 | 0.796 | 0.737 |
| C2 canonical, Pan (-0.838, -0.62) | 1.032 | 0.989 | 0.931 | 0.874 | 0.822 | 0.775 |
| C3 canonical, Uni (-0.667, -1.09) | 1.088 | 1.031 | 0.942 | 0.854 | 0.775 | 0.706 |
| A0 alt, Lambda (a0 ~ H) | 1.322 | 1.791 | 2.369 | 3.033 | 3.769 | 4.568 |
| A1 alt, DES5 | 1.354 | 1.794 | 2.351 | 3.004 | 3.735 | 4.533 |

The CPL rows are the record's DESI DR2 combinations (`frz2_hm.py` line 89, as in A0ZB1, A0ZB3, A0ZB5). Omega_m 0.3153 for the alt rows; the record holds no Omega_m of the CPL fits themselves.

## Can the record's data tell them apart?
Signal S = each sample's own estimator on the noiseless prediction; SEPARABLE needs |S_a - S_b| >= 2 sigma_tot (statistical and systematic, as A0ZB5 gives them).

Readings declared after the audit:
- Rule 2.1 names the least-squares slope of log10 a0 against z for each datum. The lane uses each sample's own estimator S instead (Theil-Sen, WLS, D_diff), because rule 2.2 names A0ZB5's S and S is the quantity A0ZB5's sigma_tot is stated in. The 2.1 slopes are not printed.
- On alt, "Lambda" in rule 2.4 is read as A0, the alt lock with a cosmological constant. If it is read instead as the fixed-Lambda law (flat), the largest pair is C0 against A0, 1.40 sigma_tot on S2 (the footing contrast below). The word is the same.

| pair | S1 MUSE-DARK per galaxy | S2 MUSE-DARK bins | S3 RC100 | S4 MSA-3D | word |
|---|---|---|---|---|---|
| canonical: C0 vs C1 (DES5) | 0.145 | 0.265 | 0.142 | 0.121 | NOT SEPARABLE |
| canonical: C0 vs C2 (Pan) | 0.122 | 0.223 | 0.106 | 0.098 | NOT SEPARABLE |
| canonical: C0 vs C3 (Uni) | 0.164 | 0.301 | 0.176 | 0.142 | NOT SEPARABLE |
| alt: A0 vs A1 (DES5) | 0.050 | 0.089 | 0.020 | 0.023 | NOT SEPARABLE |
| alt: A0 vs A3 (Uni) | 0.067 | 0.117 | 0.029 | 0.032 | NOT SEPARABLE |

Entries are |dS| / sigma_tot. The largest canonical value is 0.30 sigma; with statistical errors only it is 1.60 (S2), still under 2. A0ZB5's other reading of S2, with its bin bars taken as 95 % and no systematics, divides the statistical error by 1.96. That gives 2.76 for DES5 (A0ZB5's own number), 2.32 for Pan and 3.13 for Uni. This is information only: the frozen rule uses the total error. On alt the evolving dark energy is almost invisible: H(z) is set by matter above z ~ 0.5.

**Information, same rule (the footing contrast):** the fixed-Lambda law (flat) against the alt lock (a0 ~ H) differs by 0.78 (S1), 1.40 (S2), 0.52 (S3) and 0.50 (S4) sigma_tot: NOT SEPARABLE. S2 alone reaches 7.4 sigma with statistical errors only; its systematic (MDZ1's red-team brackets, 0.42 in ln a0 per unit z) carries the difference. Against the one slope the record has read (A0ZB3, b_ii -0.239 [-0.657, +0.206]), a0 ~ H lies outside the 95 % interval (pull +2.27 on the interval, +1.48 with A0ZB5's systematic); flat and every canonical CPL case lie inside. This is A0ZB3's own E-branch result, row-dependent there.

## What is new here, and what is not
- Not new: every canonical number equals A0ZB5's (control K4, relative difference 3e-15). A0ZB5 already found the same samples UNPOWERED for "a0 tracks rho_DE". The a0 ~ H branch is A0ZB1's C and A0ZB3's E (control K5: identical to RCR1's own lever on RC100).
- New, and small: the alt lock with the CPL dark energy (A1 to A3) sits within 0.12 sigma_tot of the alt lock with Lambda on every sample.
- Forgetting against lag (LCK1's L2), information: a lock that follows the canonical DES5 target, whose speed today is -0.372 H0 in ln a0, and that keeps at most 10 % of its start today lags it by at most 0.067 dex (0.033 at 1 %). Its rate is one more free number, and at z = 0 the lag is absorbed into the measured kappa.

## Checks
K0 A0ZB5's own control inside its script passes; K1 the DES5 template matches A0ZB5's printed T(z) to 4e-5 dex; K4 every DES5 signal equals A0ZB5's; K5 the a0 ~ H template on RC100 equals RCR1's p = 1 lever exactly; K6 the flat case is 1 and a0 ~ H rises. 5 of 5, exit 0, about 2 s.
Mutation (wa sign flipped, `lck2_MUTATE.out`): K1 and K4 fail, exit 1.

## Files
`lck2.py`, `lck2.out`, `lck2.json`; `lck2_MUTATE.out`, `lck2_MUTATE.json`. Run: `OMP_NUM_THREADS=1 nice -n 15 python3 -B lck2.py`.
