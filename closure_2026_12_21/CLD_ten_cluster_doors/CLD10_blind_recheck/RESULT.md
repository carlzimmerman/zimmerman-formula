# CLD10 RESULT: JCF1's word stands, but two of its inputs are wrong by about 4 in chi-square each, and they happen to cancel

Word: **CONFIRMED WITH CORRECTIONS** [FRAGILE]. Information only: moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Both footings read the same here; never pooled.
I knew JCF1's totals from the criteria, so I was blind to how they were built, not to the answer.

## My own number, written before JCF1 was opened (`joint_first.json`, 2026-12-22 02:17 UTC)

| 17 rows, h 0.672 / 0.686 | form B | standard cosmology, 10 % baryon loss |
|---|---|---|
| first number | 31.75 / 30.30, p 0.016 / 0.024: **TENSION** | 23.95 / 23.54, p 0.12 / 0.13 (too lenient, see below) |
| my fit after all corrections | 25.07 / 23.50, p 0.093 / 0.134: CONSISTENT | 32.66 / 32.11, p 0.012 / 0.015: TENSION |
| JCF1's build as it stands | 22.30 / 20.42, p 0.17 / 0.25: CONSISTENT | 28.15 / 26.10, p 0.043 / 0.073 |
| JCF1's build after all corrections | 22.67 / 20.15, p 0.16 / 0.27: CONSISTENT | 28.72 / 26.09, p 0.037 / 0.073 |

**My first number did not agree with JCF1.** It was 9.5 higher and read another word. Some of that was my mistake (XXL's shear counted 1.4 times: 1.6; no allowance for centring on the inner KiDS row: 1.5), most was JCF1's
KiDS errors (7.1 when put into its build alone). Another 3.0 is a choice: I allow eFEDS's gas scale 0.029 dex, JCF1 0.046. That is why my corrected fit still sits 2.4 to 3.4 above its corrected build. Constant cold share asked for, first number: 0.91 +- 0.07 / 0.94 +- 0.07 of the rule's. Second route 31.11 / 29.69. Mocks: p < 0.05 in 4.9 %. Mutation (four pointed rows -0.10): p 5e-7, bites. A share 25 % off costs 9.6 to 11.5.

## Corrections to JCF1, ranked (change of its chi-square, h 0.672 / 0.686)

| correction | form B | standard cosmology |
|---|---|---|
| 1. XXL's stars. They were set with masses 1.87 times the lensing-calibrated ones. Row -0.033 becomes +0.031 | -4.2 / -4.3 | -4.4 / -4.4 |
| 2. KiDS's own errors count noise more than once (below) | +4.2 / +3.7 | +4.6 / +4.1 |
| 3. X-COP has no h scaling; every other row has. -0.015 becomes -0.060 / -0.046 | +0.8 / +0.6 | +0.3 / +0.2 |
| 4. Left out: scatter and structure behind HSC's stacks; CCCP's own paper gives 0.03, not 0.012 | -0.8 / -0.7 | -0.4 / -0.3 |
| 5. Shear size 0.055 once the noise in its source is removed | +0.2 / +0.2 | +0.2 / +0.3 |

- **On number 2.** The record adds the cross shear and the difference between two halves of the random points to each KiDS error. Both are noise here: chi-square 5.3 (p 0.62) and 12.2 (p 0.10) for 7 rows. The record's own later test of the cross
  shear also read "fluctuation" (middle band, older KiDS data). Measured errors are 0.60, 0.54, 0.62 and 0.92 of those used (inner, outer light, middle, heavy). I then add 0.02 dex to the inner row; without that the cost is +5.7 / +4.6 and p 0.045 / 0.093.
- **On number 1.** I found it before any chi-square, but it helps form B, and without it my own fit reads 28.61 / 27.19, p 0.038 / 0.055: TENSION at h 0.672. It comes from my per-cluster masses, not from a rerun of the source lane.
- **An open choice, not a correction.** eFEDS and eRASS1 gas differ by 0.048 dex. JCF1 puts that on eFEDS. The lane that measured it reads eRASS1 as too high at low counts. Then form B gets +4.6 / +4.7 (p 0.059 / 0.093) and standard cosmology +3.3 / +3.2.
- **Correlations.** KiDS rows sharing clusters: at most 0.19, worth 1.0. LoCuSS, CCCP and CLASH sharing clusters: 0.1. HSC and KiDS share 30 clusters: about 0.02, negligible. eFEDS's own error already holds part of HSC's calibration: small, not computed.

## Row by row, h 0.672 (mine / JCF1's, dex)

KiDS inner -0.061 / -0.052 (linear); middle +0.128 / +0.183, -0.007 / -0.036, +0.019 / +0.028; outer +0.206 / +0.180, +0.165 / +0.161, +0.106 / +0.090. HSC +0.127 / +0.141 and +0.122 / +0.124. All inside their errors.
The pointed, eFEDS and XXL rows are the stored ones. My own masses return LoCuSS (-0.023 against -0.026), CCCP (-0.028) and X-COP (-0.013 against -0.015); XXL does not come back, which is correction 1.

## How much the shear term buys (p of JCF1's build, form B)

| size of each survey's shear error, dex | 0.01 | 0.02 | 0.03 | 0.059 | 0.08 | 0.10 |
|---|---|---|---|---|---|---|
| as it stands | 0.033 / 0.065 | 0.061 / 0.105 | 0.097 / 0.153 | 0.174 / 0.253 | 0.203 / 0.291 | 0.219 / 0.312 |
| all corrections | not run | 0.049 / 0.096 | not run | 0.160 / 0.266 (at 0.055) | not run | 0.235 / 0.372 |

The surveys state 0.01 to 0.02. The 0.059 comes from how far HSC and KiDS disagree on shared clusters, partly the clusters graded here, so it is measured but not independent. It is worth 4.5 in chi-square.

## What is left in the residuals

- **Radius, in both models.** Data over model rises outward by +0.11 dex per factor 10 in r / R500; chi-square falls by 6.9 / 7.2 (form B) and 9.2 / 9.8 (standard cosmology). Survey against pointed, mass and redshift: at most 0.9 for form B. Four patterns were tried.
- **KiDS alone shows it at 4 sigma:** 0.86 of form B at 0.2 Mpc, 1.47 at 2.5 Mpc, slope +0.23 +- 0.06. No shear or gas scale can do that. HSC's two bands do not show it (+0.122, +0.127), so diluted inner KiDS shear is as good a guess as a wrong profile.
- **No single change passes every row.** Five rows are outside 2 on their own lensing error. Nearest: eRASS1 and eFEDS gas up by 0.11 dex (29 %) leaves one, KiDS inner. That gas scale is measured to 0.017 to 0.032 dex, so 0.11 is not available.

## Weakest points and what was not done

- The word hangs on two judgements: XXL's stars, and 0.02 dex on the inner KiDS row, which I added after seeing its cost. With neither, my fit reads TENSION.
- Standard cosmology: my first number used form B's responses, which are too wide for it. The later ones use JCF1's, so they are not independent. It is the fixed 10 % loss version, so this is not evidence against standard cosmology.
- `shifts.json` cannot carry correction 2 (the tool only adds error). With that file alone the tool gives 18.69 / 16.66 (p 0.35 / 0.48) for form B and 24.04 / 21.95 for standard cosmology: too good. Use the factors in its note.
- Not done: DES as a third survey, a rerun of the XXL source lane, measured HSC covariance (my 0.024 and 0.018 are estimates). Departures: `DEPARTURES.md`.
