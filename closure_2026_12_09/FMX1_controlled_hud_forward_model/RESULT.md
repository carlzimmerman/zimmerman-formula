# FMX1 RESULT (2026-12-10): a 3-D HI forward model that passes its mock controls, on the Gault+2021 HUD cubes

**Word, both footings: NOT EVALUABLE.** One control fails by its letter: on the SPARC dwarf DDO 87, the frozen model's
V misses by 0.105 dex against a 0.10 line. The other two dwarfs and both mock controls pass.

**Lines without the failed control: STANDS on both footings.** The resolved HUDs sit below the law well beyond the
mock bias: median Delta -0.580 / -0.619, against +0.072 / +0.033 for law-obeying mocks with the same set-ups. Null
p < 0.0001.

**Paired shift against the single-dish RAW10 rows: +0.17 dex (n 9).** Resolving the discs moves the HUDs toward the
law, not away from it as RHC1's uncontrolled fit said (-0.28). It recovers about a third of the single-dish deficit,
not the 0.5-0.6 dex the deficit needs. LCDM like for like FAILS LOW in all 8 combinations.

Information only: adopts nothing; changes no gate word (10/5/2); kappa = 1/2 and 5.41 FITTED; footings never pooled.
Cold dark energy is a gravitating field component, never a particle.

## What was built and how it was controlled

- Criteria: FROZEN_CRITERIA.md (origin 0d215a3f19), committed alone before any code or number. Departures D1-D4 in
  DEPARTURES.md, each committed before the run it touches (D2 + D3 at origin 56fdf59a0a). FREEZE.md (origin
  255561617a) froze v5b by sha256 before any Gault HUD cube was fitted. It fixed the word NOT EVALUABLE in advance,
  because K2 had failed.
- **v5a** (one-beam V nodes, half-beam NNLS Sigma, tilt as a grid posterior with sin i prior) failed K2: 0.095 overall,
  DDO 168 0.214, DDO 87 0.104.
- **v5b** has the following diagnosed fixes (D2):
  - PA from a kinematics-only scan. DDO 168's free PA had run 43 deg toward its HI elongation.
  - Posterior temperature chi2_min / N_eff.
  - A two-parameter arctan rotation curve. Outer V nodes had blown up to 140-160 km/s.
  - A low-S/N detection mask. At Gault depth the 3-sigma mask broke into pieces.
  - Flux quality judged against the whole fit region.
- **Mock generator fix (D1).** RHC1's generator planted the law with an untruncated gas disc's gravity while all the
  HI sat inside the truncation. Its law mocks were therefore truly below the law, which is part of RHC1's -0.11 bias.
- **K1L redefined (D3), stated openly.**
  - Why: law-obeying mocks that carry each HUD's measured HI flux spread it over a line about twice as wide. They sit
    at peak S/N ~3, where the Gault cubes are at 5.7-8.9.
  - Graded K1L: the same 44 mocks, with the noise lowered to each cube's peak S/N.
  - The frozen-noise version is reported beside it. It would fail: 38/44 pass quality, mean -0.27, sd 0.93.
- **No v5c (D4).** DDO 87's tilt reads 33 deg at four beams per radius for every disc thickness tried (0.1-1.0 kpc).
  At full resolution it is 43-46 deg. No model defect was left to fix, so a v5c would only have been tuned to that
  one galaxy.

| control (v5b) | number | line | result |
|---|---|---|---|
| K-unit | 3e-4 | <= 0.01 | PASS |
| K2 SPARC dwarfs at R_last / 4 beams | all points 0.028; DDO 154 0.018, DDO 168 0.032, **DDO 87 0.105** | <= 0.05 and each <= 0.10 | **FAIL** (DDO 87) |
| K1L, 44 law mocks (S/N matched) | 43/44 ok; bias B **+0.072 +- 0.020**; tilt coverage 0.70 | abs(B) <= 0.10, coverage 0.45-0.95 | PASS |
| K1V, 22 mocks planted at -0.60 | read -0.611 after bias | -0.60 +- 0.15 | PASS |
| MUTATE (a): K1L at a0 x 10 | -0.408 | must fail | fails |
| MUTATE (b): HUD median at a0 x 10 | -1.060 / -1.100 | must move > 0.10 | moves |
| K2b (information, R_last / 2.5 beams, closer to the HUDs' 2) | all points 0.079; DDO 154 0.024, DDO 168 0.070 (signed -0.035), DDO 87 0.130 (signed +0.130) | same lines | would fail (DDO 87 again high) |

**Direction of the failed control.** DDO 87's tilt is read too LOW. That makes V too HIGH and pushes Delta toward the
law (+0.105). The law mocks behave the same way: lowest tilt bin (20-35 deg) reads +0.19, other bins +0.04 to +0.08.
The model's known errors at this resolution lift galaxies toward the law. They do not manufacture a deficit.

## The resolved HUDs (frozen v5b; `fmx1_table.csv`)

All 11 Gault cubes pass quality. Each disc is 2 beams in radius. i is the posterior median with the 16-84 % interval.

| galaxy | i (deg) | R_last kpc | V_c outer | Delta can [16-84 %] | alt | bare Newton | RAW10 single-dish | RHC1 v1 |
|---|---|---|---|---|---|---|---|---|
| AGC 114905 | 38 [30, 44] | 11.1 | 22.4 | -1.011 [-1.106, -0.856] | -1.049 | -0.229 | - | -0.863 |
| AGC 122966 | 20 [14, 27] | 14.6 | 90.5 | +0.197 [-0.024, +0.486] | +0.158 | +1.158 | - | -0.846 |
| AGC 219533 | 30 [20, 39] | 13.9 | 60.2 | -0.287 [-0.472, +0.041] | -0.324 | +0.451 | -0.482 | -0.776 |
| AGC 229110 | 25 [16, 37] | 17.1 | 47.7 | -0.296 [-0.516, +0.023] | -0.335 | +0.783 | -0.549 | -0.574 |
| AGC 238764 | 66 [49, 81] | 18.1 | 16.4 | -1.188 [-1.247, -1.105] | -1.227 | -0.184 | -0.491 | -0.769 |
| AGC 248937 | 21 [14, 31] | 18.2 | 33.0 | -0.745 [-0.952, -0.447] | -0.784 | +0.242 | -0.802 | -1.442 |
| AGC 248945 | 54 [43, 64] | 14.8 | 38.1 | -0.451 [-0.529, -0.307] | -0.490 | +0.509 | -0.158 | -0.788 |
| AGC 334315 | 27 [20, 33] | 10.4 | 45.1 | -0.401 [-0.523, -0.160] | -0.439 | +0.372 | -0.586 | -0.683 |
| AGC 748738 | 19 [13, 28] | 8.4 | 25.1 | -0.590 [-0.816, -0.347] | -0.629 | +0.352 | -0.883 | (quality fail) |
| AGC 749251 | 25 [15, 38] | 16.9 | 21.9 | -1.218 [-1.284, -1.039] | -1.256 | -0.392 | -0.183 | (quality fail) |
| AGC 749290 | 33 [20, 47] | 16.6 | 38.2 | -0.580 [-0.706, -0.324] | -0.619 | +0.340 | -0.754 | -0.955 |
| AGC 114905 C+D (record cube, information) | 26 [19, 32] | 14.7 | 29.4 | -0.775 [-0.903, -0.567] | -0.813 | +0.087 | - | - |

Summary numbers:
- **Median Delta:** -0.580 (68 % bootstrap over galaxies -0.745 to -0.401) / -0.619. M - B = -0.652 on both footings.
- **Against single-dish:** paired shift vs RAW10 **+0.174** (n 9).
- **Against RHC1 v1:** +0.34 (n 9).
- **Within reach of the law:** only AGC 122966 sits near or above it (+0.20, fitted face-on at 20 deg). Two more,
  AGC 219533 and AGC 229110, reach it at the top of their tilt intervals.
- **Record cube check:** the record's AGC 114905 C+D cube gives i 26 [19, 32], against RAW_CUBE's 25 +- 4 from an
  independent reduction, and Delta -0.775 against RAW_CUBE's -0.837.

**Tilts.** The resolved fits favour lower tilts than the optical axis ratios: posterior medians 19-38 deg for 9 of 11.
This is the direction of the AGC 748816 hint, and it is why the paired shift is positive. It is not enough. Even at
the 84th percentile of its posterior, the Delta of 7 of 11 HUDs stays below -0.3.

## LCDM like for like (LCU1 `run_lcdm` as RHC1 / LAW2; the same 11 rows, FMX1 baryons)

| R1+NFW | R1+DC14 | R2+NFW | R2+DC14 | R3+NFW | R3+DC14 | R4+NFW | R4+DC14 |
|---|---|---|---|---|---|---|---|
| -0.560 | -0.484 | -0.471 | -0.390 | -0.474 | -0.410 | -0.535 | -0.427 |

Every combination FAILS LOW. G10c stays a shared fail on resolved data.

## Two readings, at equal strength

**Law reading.**
- K2 fails, so the record cannot certify the resolved numbers.
- At 2 beams per radius, a real galaxy's tilt can be read 10-13 deg off (DDO 87, DDO 168).
- Each HUD has only 2 velocity nodes.
- Distances are flow distances; stellar masses use one M/L.
- AGC 122966 sits on the law at its fitted tilt, and AGC 219533 and AGC 229110 reach it within their intervals.

**Data reading.**
- The model recovers law mocks (+0.07) and planted -0.60 deficits (-0.61) at the data's S/N and resolution.
- The failed control's error lifts galaxies toward the law.
- Under the controlled model the median HUD still sits 0.65 dex below the law-mock null (p < 1e-4), on both footings.
- Resolving the discs removes about 0.17 of the single-dish deficit, mostly through lower tilts. It does not remove
  the deficit.
- LCDM fails the same rows.

## Files

- Code: `fm5.py`, `mock5.py`, `fmx1_run.py`, `fmx1_grade.py`.
- Outputs: `fmx1_{K2,k1,huds,K2b}_v5{a,b}.jsonl` and the `.json` / `.out` files, `fmx1_grade.json` / `.out`,
  `fmx1_table.csv`, `fmx1_setups.json`, `fmx1_snr.json`.
- Lean: `FMX1.lean` with `FMX1_lean.out` (exit 0). It certifies the control tally, both NOT EVALUABLE words, the
  STANDS reading of the lines, MUTATE, and the sign of the paired shift.
- Cubes: read in place from RHC1's git-ignored `raw/` (hashes in RHC1 `MANIFEST.sha256`); no new download.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
