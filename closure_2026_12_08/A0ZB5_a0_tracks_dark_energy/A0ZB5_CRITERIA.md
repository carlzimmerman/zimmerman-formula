# A0ZB5 FROZEN CRITERIA: does a0 track the dark-energy density, a0(z) = kappa c sqrt(G rho_DE(z)), or is it flat?

Committed alone, before any A0ZB5 script, mock or number, and before any new slope is computed. Not blind: A0ZB1-4,
MDZ1, MSA1, RCR1 and ALP1 were read in the survey below. No new fetch of any kind. Information only: adopts nothing,
changes no gate word. kappa = 1/2 and 5.41 FITTED. Footings canonical (a0 9.3603e-11) / alt (1.1312e-10), never pooled.
The law is nu = 1/2 + sqrt(1/4 + 1/y). "Cold dark energy" is a gravitating field component; no particle is added.

## 0. What is tested, and what is stated against interest before any number
- Tracking template: T(z) = log10 sqrt(rho_DE(z) / rho_DE(0)), CPL rho_DE(z)/rho_DE(0) = (1+z)^(3(1+w0+wa))
  exp(-3 wa z/(1+z)). Primary w0 = -0.752, wa = -0.86 (the record's DESI DR2 DES5 combination, as A0ZB1 and A0ZB3).
  Info rows: Pan (-0.838, -0.62), Uni (-0.667, -1.09) (`mdz1_inputs.csv` rec_CPL_*).
- Model: log10 a0(z) = c + A T(z), level c free. Flat is A = 0; tracking is A = 1. The level is free because the
  record shows no level word is robust (A0ZB3: R-b lifts every r by 0.10-0.16; CFG262: 0.7-0.9 dex systematic in a0).
- Against interest, stated now: AZT1 (closure_2026_12_03) PROVED that in form B's adopted action a0 and Lambda are
  constant coefficients. Under form B as adopted, rho_DE is constant, T = 0, and "tracks" equals "flat". This lane
  can only speak to the DESI-evolving reading of the relation (the record's 10-06 framing), which form B's action does
  not carry. The z = 0 relation a0 = kappa c sqrt(G rho_DE) is not tested here.
- The template is small and not monotone: about +0.025 dex near z 0.5, 0 near z 1, -0.07 at z 2, -0.13 at z 3.
- Footings: in every sample below the per-object a0 (or V residual) and its z-shape do not depend on which footing's
  a0 is used for the level, except S3 (RC100, model speeds computed at each footing's a0) and S2/S4's systematic rows,
  which the record holds per footing. Each footing is reported separately; none is pooled.

## 1. Survey of high-redshift kinematic samples in the record (step 1; frozen list)
| id | sample | record lanes | N, z | statistic t (the record's own) | sigma_stat | sigma_sys (registered, the record's own) |
|---|---|---|---|---|---|---|
| S1 | MUSE-DARK III per galaxy, halo-free route (ii) | CFG198/199, A0ZB1-4 | 85 with a defined a0, z ~0.3-1.4 | Theil-Sen slope of log10 a0 on z (A0ZB3 primary, b_ii -0.238558) | (hi - lo)/3.92 of A0ZB3 primary CI | max over A0ZB3 rows R-a..R-j of abs(b_row - b_ii) |
| S2 | MUSE-DARK III published bins | MDZ1 | 4 bins, z 0.50-1.27 | weighted LSQ slope of ln a0 on z (0.4262 +- 0.0806) | 0.0806 (bars as 1 sigma, primary); info: bars as 95 % (/1.96) | (P_S - P_S_min) x sigma_slope, case L, `mdz1_<footing>.json` |
| S3 | RC100 Table B1, halo-free (SED M* + Tacconi gas) | RCR1 | 100, z 0.6-2.5 | D_diff (weighted mean log10 V residual, z >= 1.5 minus z < 1.5) | boot_diff, law_p0, `rcr1.json` per footing | sys_diff, law_p0, per footing |
| S4 | MSA-3D JWST golden discs | MSA1 | 24, z 0.575-1.685 | s, slope of ln a0 per unit z | sig_s, case L, `msa1_<footing>.json` | max over `single` rows of abs(s_row - s) |
| S5 | ALPAKA ring curves | ALP1, ALP1R, RNP1 row 9 | 18 discs, 2-5 rings | none: the record holds no a0(z) statistic (shape interval [0, 6]) | - | - |
| S6 | single-redshift objects: RNP1 row 10 (ALMA disc), row 26 (z 2.33), L189Z1 lensed targets (no data used) | RNP1, L189Z1 | 1 redshift each | none: with c free, a z-shape needs two redshifts | - | - |
MUSE-DARK route (i) (CFG198, DC14-fitted) is the same galaxies as S1 through an LCDM-halo fit; it is not counted again.
S5 is UNPOWERED BY RECORD and S6 UNPOWERED BY CONSTRUCTION; neither is mocked. Building a statistic for S5 is a new lane.

## 2. Power forecast from planted mocks (step 2; runs before any new slope)
For each mocked sample and footing, the signal S is the sample's own estimator applied to the noiseless template A = 1
on the sample's own redshifts (and, for S3, the law's own speed lever per galaxy, a0(z) = a0_footing x sqrt(rho_DE)
against a0_footing, everything else as RCR1's `Data.logV`; S3 weights as RCR1 `read_model` for law_p0, reading the
error column only). S1: Theil-Sen on noiseless T at the 85 z of A0ZB3's primary. S2: weighted LSQ (weights 1/err^2 of
the four bins) of ln(10) T. S4: weighted LSQ (weights 1/sig^2, `per_galaxy`, golden) of ln(10) T.
Mocks: 2000 per truth (A = 0, A = 1) per sample per footing: t = estimator(A x template + per-object Gaussian noise)
+ N(0, sigma_sys). The per-object noise scale is calibrated on 400 separate null draws so that sd(t) = sigma_stat.
sigma_tot = sqrt(sigma_stat^2 + sigma_sys^2). Two-sided tests at 2 sigma_tot: reject flat iff |t| >= 2 sigma_tot;
reject tracking iff |t - S| >= 2 sigma_tot.
**POWERED** iff P(reject flat | A = 1) >= 0.80 and P(reject tracking | A = 0) >= 0.80. Otherwise **UNPOWERED**.
Info (no word): the same with sigma_sys = 0 (stat-only), the S2 bars-as-95 % row, and the Pan / Uni templates.

## 3. Words (step 3)
- Per sample, per footing: POWERED / UNPOWERED (section 2).
- Per footing, overall:
  - If no sample is POWERED: **UNPOWERED**. No new slope is computed. Section 5's registration is written instead.
  - Else, on each POWERED sample only, read t once: A-hat = t / S, sigma_A = sigma_tot / |S|.
    **TRACKS DARK ENERGY** iff |A-hat| >= 2 sigma_A and |A-hat - 1| < 2 sigma_A; **FLAT** iff |A-hat| < 2 sigma_A and
    |A-hat - 1| >= 2 sigma_A; else **CANNOT BE DECIDED WITH DATA IN HAND**. Samples are not pooled; if powered samples
    disagree, the overall word is CANNOT BE DECIDED WITH DATA IN HAND.

## 4. Controls (all must pass before any word; a failure stops the lane with NOT EVALUABLE)
- K0: A0ZB3 reproduced. `a0zb3.py` (sha256 pinned at run time against the committed file) is executed up to its line
  `ctl_ok = all(` only (so no A0ZB3 output file is written); boot_slope(z, log10 a0_ii, seed 3) must give b_ii
  -0.238558 +- 1e-6 and CI [-0.656532, +0.205685] +- 1e-6, and polyfit of T on the 85 z must give -0.047189 +- 1e-6.
- K1: planted skies recovered. Noiseless: A-hat = 0 and 1 to 1e-9 on every mocked sample. Noisy: the mean A-hat over
  the 2000 mocks lies within 4 standard errors of the planted value, for both truths, every sample, both footings.
- K2: calibration. Null sd(t) within 3 % of sigma_stat on every mocked sample.
- MUTATE (`MUTATE=1`, separate outputs `a0zb5_MUTATE.*`): the fitter divides by -S (sign-flipped template) while the
  mocks plant +T. K1 must fail and the run must exit 1.
- Lean: `A0ZB5.lean` certifies, by `decide` on integers (units 1e-6), each sample's word from |S| and sigma_tot and the
  Gaussian power line |S| / sigma_tot >= 2.8416 (which the 80 % rule reduces to); exit 0. `A0ZB5_MUTATE.lean` claims S1
  POWERED on canonical; exit 1.

## 5. Registration (written only if the overall word is UNPOWERED)
For an ideal future sample: N objects with z uniform on [0.3, z_max], z_max in {1.5, 2.5, 3.5}, per-object scatter
sigma_gal in log10 a0 of 0.20 (optimistic) and 0.614 (A0ZB4's real robust scatter), template fit with c free:
sigma_A = sigma_gal / (sqrt(N) sd_z(T)). N_req = smallest N with sigma_A <= 1/2.8416 (stat only). The systematic
ceiling: a redshift-dependent bias in log10 a0 that projects onto T must stay below sd_z(T) x range / 2.8416 in the
same units, printed as the largest tolerable bias difference (dex) between the lowest and highest z. Printed for the
primary template, with Pan / Uni as info.

## 6. Hand expectations (frozen, scored in RESULT)
- HE1: every sample UNPOWERED on both footings; overall UNPOWERED on both.
- HE2: |S| / sigma_tot about 0.15 (S1), 0.3 (S2), under 0.2 (S3), about 0.1 (S4).
- HE3: stat-only also UNPOWERED everywhere; S2 bars-as-95 % is the closest, near 2.
- HE4: N_req in the thousands at sigma_gal 0.20 to z 2.5; tens of thousands at 0.614; a systematic ceiling of a few
  hundredths of a dex.

## 7. Files
`A0ZB5_CRITERIA.md` (this), `a0zb5.py`, `a0zb5.out`, `a0zb5.json`, `a0zb5_MUTATE.out/.json`, `A0ZB5.lean`,
`A0ZB5_lean.out`, `A0ZB5_MUTATE.lean`, `A0ZB5_MUTATE_lean.out`, `RESULT.md`, `README.md`.
Run: `OMP_NUM_THREADS=1 nice -n 15 python3 -B a0zb5.py` (MUTATE=1 for the twin).
