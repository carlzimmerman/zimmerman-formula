# CLU1 RESULT: the clue ledger. Signed residuals under form B, read as clues instead of gate words

**Answer to Q1, both footings: NO SHARED DRIVER.** Gas fraction and youth class order the galaxy *families*
(rho -0.58 / -0.60 and +0.57; p 0.03-0.04; SUGGESTIVE, not significant after Holm over 34 tests). The ordering exists
only *between* families: inside every family (SPARC, HUDs, all demeaned together) gas fraction does nothing
(rho +0.06 / +0.05). The cluster, globular and Milky Way rows break the gas ordering. Outer-lensing and cluster
excesses do not line up with the dwarf deficits on any one variable with opposite sign.

Opened on Carl's words in chat 2026-12-09, "Yes, start it". Criteria `FROZEN_CRITERIA.md` committed alone first (local
525139d0a5, origin 30601cc146). Departures and post-run errata are in `DEPARTURES.md` (D0-D3, E1-E3). **Information only:
adopts nothing, changes no gate word (record 10 PASSES / 5 FAILS / 2 NOT DECIDED).** kappa = 1/2 and 5.41 are FITTED.
Footings are never pooled. No web fetch.

Files:
- `clu1.py` -> `clu1.out` (run of record, copied to `clu1_run.out`), `clu1.json`
- `clu1_master.csv`: 628 rows, both footings
- `clu1_sparc_g10a.csv`: 175 galaxies x 2 footings, grader and fixed Upsilon
- `clu1_post.py` -> `clu1_post.out` / `.json` (post hoc, information)
- `clu1_MUTATE.out`
- `clu1_lean.py` -> `CLU1.lean` / `CLU1_MUTATE.lean`

Sign convention: residual = log10(data / form B). Positive means the data exceed form B.

## 1. The master table, by family (median residual in dex, canonical / alt)

| family | n | residual | form type, data | MUT1/MUT2 (11/4/2) | LCDM on record |
|---|---|---|---|---|---|
| AGC 114905 | 1 | **-0.996 / -1.033** (RAW_CUBE frozen word -0.837 / -0.876) | HUD, raw cube | = form B | V_c 23.7 km/s not allowed (LAW2) |
| TDG (tidal dwarfs) | 6 | **-0.629 / -0.666** | youngest, catalogue | = form B | not graded |
| HUD (RAW10) | 91 | **-0.507 / -0.545** | gas-rich UDG, raw HI | = form B (MUT2 G10c fails) | -0.46 to -0.56 FAILS LOW (LAW2 R1-R4) |
| FRIDA | 9 | -0.346 / -0.384 | LSB dwarf | = form B | -0.29 to -0.38 FAILS LOW |
| Pal 4 | 1 | -0.293 / -0.297 (+- 0.18) | globular | = form B | - |
| MCQ dwarfs | 18 | -0.238 / -0.273 | gas-rich dwarf | = form B | not graded |
| NGC 2419 | 1 | -0.113 / -0.125 (+- 0.09) | globular | = form B | - |
| SPARC-R5 (outer 3 points) | 153 | -0.003 / -0.040 | disc | = form B | -0.006 to -0.089 |
| Wide binaries, RAW2 raw DR4 | 1 | **+0.029 / +0.032 (+- 0.014)**; gamma 1.068 / 1.076 | binary, raw | **differs**: screen edge ~12 kAU flips G2's bins | - |
| G11a lensing 0.08-1.1 Mpc (FBR1, graded) | 4 groups | +0.044 / +0.026; 0.5-1.1 Mpc **+0.142 / +0.139 (6 sigma)** | lensing, processed B21 | = form B (+0.142) | SHARED fail (LFX1) |
| same, raw KiDS (RAW11) | 4 groups | 0.5-1.1 Mpc +0.068 / +0.086 (1.8 / 2.3 sigma) | lensing, raw | = form B | - |
| G11a 1.3-2.7 Mpc | 1 | -0.316 / -0.317 (FBR1), -0.425 / -0.408 (RAW11) | MODEL-TERM: set by the neighbour term | = form B | - |
| G13a cluster outer shear | 1 | **+0.10 (Z +4.41 / +4.07)** | cluster | = form B (Astra erratum) | FRAGILE pass |
| G10d X-ray ellipticals | 7 | **+0.216 / +0.194** (stars-only +0.084 / +0.142) | elliptical | = form B | PASSES (-0.025, LFX1) |
| COMA UDGs | 11 | **+0.315 / +0.275** | gas-free UDG, cluster | = form B | not graded |
| MW G16 (pulsars) | - | sign negative: the law's vertical pull is too strong (PSR1) | MW disc | = form B | halo less poor |
| MW G12, Solar System G1/G3 | - | 0 within errors | - | = form B | - |

On every galaxy, lensing and cluster row the MUT column equals form B: the record's best valid action reproduces those
rows (MUT2 REPORT; erratum E1, 1e78b453d8). It differs only at the wide-binary bins. Gas-rich galaxies with low surface
density sit low. Gas-free, pressure-supported systems (Coma UDGs, ellipticals) sit high. The outer shear sits high. The
binaries sit just above form B and below the bare law (-0.035 / -0.046 dex against the anchor 1.1614 / 1.1917).

## 2. The 34 frozen tests (Holm at family-wise 0.05 per footing; words need both footings)

| test | canonical rho (p) | alt rho (p) | word as run | as read (DEPARTURES E1-E3) |
|---|---|---|---|---|
| Q1a family: gas fraction F2 | -0.582 (0.037) | -0.599 (0.030) | SUGGESTIVE | SUGGESTIVE |
| Q1a family: youth class | +0.572 (0.041) | +0.572 (0.041) | SUGGESTIVE | SUGGESTIVE (collinear with F2) |
| Q1b family: F2 + F8 pair | R^2 0.47 (0.044) | 0.47 (0.041) | SUGGESTIVE | NOT A CLUE (F8 circular, E1) |
| Q1a family: y, Sigma_*, M_b, M_*, R, F8 | abs(rho) <= 0.48, p >= 0.13 | same | NOISE | NOISE |
| Q1c objects: F2 \| y, M_b | -0.532 (6e-23) | -0.536 (3e-23) | SIGNIFICANT | **between-family only** (E3); within families +0.06 / +0.05 |
| Q1c objects: Sigma_* \| y, M_b | +0.499 (2e-18) | +0.498 (2e-18) | SIGNIFICANT | **between-family only**; within +0.11 / +0.11 (p 0.08 / 0.07) |
| Q1c objects: F8 \| y, M_b | -0.793 (1e-64) | -0.798 (4e-66) | SIGNIFICANT | **identity** (E1); from g_pred: -0.12 / -0.13 pooled, +0.06 / +0.05 within |
| Q1c objects: R, R/r_h, inclination | 0.13-0.17 (0.003-0.04) | same | SUGGESTIVE | between-family; within, only R/r_h +0.15 / +0.14 (p 0.02) |
| Q1d sign test (gas-rich low, gas-poor high) | 8/10 (0.055); frozen G11a rule 9/11 (0.033) | 7/10 (0.17); 8/11 (0.11) | NOISE | NOISE |
| Q2 SPARC at grader Upsilon: M_b \| y | **-0.287 (1.2e-4)** | **-0.238 (1.6e-3)** | **SIGNIFICANT** | SIGNIFICANT |
| Q2 SPARC at grader Upsilon: gas fraction \| y | +0.284 (1.5e-4, Holm) | +0.234 (1.9e-3) | SUGGESTIVE | SUGGESTIVE |
| Q2 SPARC at fixed Upsilon 0.5: Sigma_* \| y | +0.230 (2.3e-3) | +0.232 (2.0e-3) | SUGGESTIVE | SUGGESTIVE |
| Q2 SPARC at fixed Upsilon: R \| y | +0.158 (0.037) | +0.158 (0.037) | SUGGESTIVE | SUGGESTIVE |
| Q2 SPARC at fixed Upsilon: gas fraction \| y | -0.003 (0.97) | -0.006 (0.94) | NOISE | NOISE |
| Q2 HUD: inclination \| y | -0.304 (3.5e-3) | -0.304 (3.6e-3) | SUGGESTIVE | SUGGESTIVE |
| Q2 HUD: gas fraction, Sigma_*, M_b, R, D \| y | abs(rho) <= 0.21, p >= 0.05 | same | NOISE | NOISE |
| other Q2 (SPARC inclination, distance; grader Sigma_*, R) | abs(rho) <= 0.15 | same | NOISE | NOISE |

Read as frozen: 4 SIGNIFICANT, 10 SUGGESTIVE, 20 NOISE (Lean-certified). After E1-E3: **1 SIGNIFICANT** (SPARC
residual vs baryonic mass at the grader's own Upsilon).

## 3. Controls

| control | result | pass |
|---|---|---|
| K0 known answers, both footings | SOC1 G10a rms 0.054087 / 0.053718; HUD -0.5066 / -0.54490; AGC -0.99566 / -1.03331; SPARC-R5 -0.00290 / -0.03995; FRIDA, COMA, TDG, MCQ equal to SOC1's form B hold-out medians (dev <= 3e-17) | yes |
| K1 planted driver 0.15 z(Sigma_*) | ranked first in Q1c, rho +0.22, Holm | yes |
| K2 shuffled-feature null (within family) | 200 / 200 with a Holm survivor | **FAILS** (E3: Q1c is pseudo-replicated; global shuffle 0 / 200; Q2 alone 4 / 200) |
| MUTATE (HUD signs flipped) | K0 HUD +0.5066 vs -0.5066 FAILS on both footings; exit 1 (`clu1_MUTATE.out`) | yes (bites) |
| Lean `CLU1.lean` (34 tests per footing; Holm survivors 5 canonical / 4 alt recomputed in Lean; sign tally; words 4/10/20; tally 10/5/2) | exit 0; `CLU1_MUTATE.lean` (one extra survivor claimed) exit 1 | yes |

The run of record exits 1 because K2 fails. That failure is itself a finding: per-object tests pooled across families
cannot tell a trend from a family offset. Only single-family tests (Q2) and one-point-per-family tests (Q1a) are honest
here.

## 4. Ranked clue list

**1. Gas-rich, low-surface-density galaxies sit low, and the youngest sit lowest.**
- Size: HUDs -0.51 / -0.55; AGC 114905 -1.0 (raw cube -0.84); TDGs -0.63 / -0.67; FRIDA -0.35 / -0.38; McQuinn
  dwarfs -0.24 / -0.27.
- Significance: as offsets, every family's bootstrap 95 % CI excludes 0 on both footings (HUD [-0.59, -0.43] canonical).
  The one family point (AGC 114905) has no CI. As an ordering across families, SUGGESTIVE
  (Q1a).
- Rests on: RAW10, RAW_CUBE, HLD1 (TDG, FRIDA, MCQ).
- But it is **not** a gas law. Inside SPARC at fixed Upsilon, gas fraction does nothing (rho -0.00). SPARC's gas-dominated
  dwarfs sit on the law (SOC1: +0.036 mean). Inside the HUDs, gas fraction does nothing (-0.07). What the HUD residual
  does track is inclination (-0.30, SUGGESTIVE).
- Mundane explanation from the record:
  - projection: ORI1 finds an all-HI-aligned reading lifts the HUDs to -0.20, the data say about 50 % aligned, so about
    -0.41;
  - HI beyond the measured radius (+0.15, SOC1);
  - disequilibrium for the TDGs (youngest, host field).
  LCDM fails the same rows low (LAW2, RVL1), which also argues for a shared data or selection cause.
- Implication if physical: the boost would have to know the stellar distribution or the time since formation, not the
  baryon total. SOC1's stars-only coupling moves the HUDs but fails the tidal dwarfs and has no action.

**2. Gas-free, pressure-supported systems sit high.**
- Size: Coma UDGs +0.31 / +0.28; X-ray ellipticals +0.22 / +0.19 (stars-only +0.08 / +0.14).
- Significance: each family's offset is outside 0 (G10d's alt CI [-0.01, +0.39] just touches 0). It is independent data from clue 1:
  stellar dispersions and X-ray hydrostatics, against HI widths.
- Mundane explanation: IMF and M/L (G10d falls from +0.21 to +0.07 at the Salpeter Upsilon, QX18),
  hydrostatic bias, and Coma's aperture and distance.
- Implication: together with clue 1 this gives a dispersion-supported-high / rotation-supported-low split at the same
  y. A theory would need a boost that depends on the orbit structure. Otherwise the two families' mass or
  M/L conventions are off in opposite directions, by about 0.8 dex combined (HUDs -0.5, Coma +0.3).

**3. Shear at large radius exceeds form B: outer lensing and cluster outskirts.**
- Size: G11a 0.5-1.1 Mpc +0.14 dex (6 sigma, processed), shrinking to +0.07 / +0.09 (1.8 / 2.3 sigma) on the raw
  rebuild. G13a +0.10 dex (Z 4.4 / 4.1).
- Independence: one and a half clues. The data are different (KiDS galaxy-galaxy lensing; cluster shear), but both
  test the same model element, rule 6's outer share of the cold component. G11a's 1.3-2.7 Mpc group goes the other way
  (-0.32 / -0.43), set by the neighbour term (RAW11 D7), and is not a clue.
- Mundane explanation: processing (the raw rebuild halves G11a); the neighbour term and two-halo budget.
- Implication: more lensing mass than form B places between ~0.5 and ~3 Mpc. This is the opposite sign to clue 1 and
  at about 100 times the scale. It does not line up with the dwarfs on y (G11a log y -2.9, HUDs -1.5).

**4. Inside the passing SPARC row: residual falls with baryonic mass at the grader's own Upsilon (the one SIGNIFICANT
test, rho -0.29 / -0.24).**
- At fixed Upsilon it turns into a surface-density trend (+0.23, SUGGESTIVE) and a radius trend (+0.16).
- Mundane explanation: the per-galaxy Upsilon fit. Gas cannot be rescaled, so low-mass gas-rich discs keep their
  offsets, while massive discs absorb theirs into Upsilon. That is the same reason the gas-fraction test flips sign
  between the two variants.
- Implication: a small M/L-convention clue. It is a partial rank trend at fixed y; no dex size is claimed. It is not
  new physics until a fixed population-synthesis M/L reproduces it.

**5. Wide binaries sit between form B and the bare law.**
- Size: +0.029 / +0.032 dex above form B's Newtonian 1.000 (2.1 / 2.4 sigma) and -0.035 / -0.046 below the law's
  anchor.
- Independence: independent of every galaxy row (Gaia astrometry).
- Mundane explanation: hierarchical triples and processing (RAW2's label is UNDECIDED / LAW_FIRST_EXCLUDED NOT
  ROBUST).
- Implication: a partial screen, as in MUT1/MUT2's edge near 12 kAU. MUT's column differs from form B here and only
  here.

**6. Globulars sit low, and the Milky Way's vertical pull is too strong.**
- Size: Pal 4 -0.29 +- 0.18; NGC 2419 -0.11 +- 0.09; PSR1: the law's vertical field pulls 35-98 % harder than the
  predicted halo, and the halo fits less poorly.
- Significance: each globular is at 1.3-1.6 sigma (NOISE). PSR1 carries NEITHER DESCRIBES THE DATA.
- They point the same way as clue 1 but have no gas, so they break the gas ordering.

## 5. Q1-Q3 per footing

- **Q1 (one driver?).**
  - Canonical: NO SHARED DRIVER. Alt: NO SHARED DRIVER.
  - Across 13 family points no feature survives Holm. Gas fraction and youth (collinear) are SUGGESTIVE on both
    footings.
  - Size (F6) and y (F1) do not order the misses (rho +0.22 / +0.16, +0.11 / +0.17).
  - The dwarf deficits and the outer-shear excess do not share a variable with opposite sign.
  - Post hoc, not tested: counting only cold gas would make the clusters concordant (hot gas fraction set to 0). The
    globulars and the Milky Way would still break the gas ordering. This is a look-elsewhere reading and is reported
    only as a lead.
- **Q2 (trends hiding under the passes?).**
  - Yes, one, on both footings: SPARC's per-galaxy residual at the grader's Upsilon falls with baryonic mass
    (SIGNIFICANT).
  - At fixed Upsilon a surface-density trend is SUGGESTIVE.
  - In the HUDs an inclination trend is SUGGESTIVE.
  - No gas trend hides inside any passing row.
- **Q3 (independent or the same clue twice?).**
  - Clue 1 counts once. HUD, AGC 114905, FRIDA and McQuinn share the HI-width, inclination and enclosed-gas
    systematics. TDG adds disequilibrium. SOC1's gas clue is this clue read through a different coupling.
  - Clue 2 is independent of clue 1 (different tracers and instruments).
  - Clue 3 is one and a half: G11a and G13a are independent data with a shared model element.
  - Clue 4 is a property of the G10a grader's M/L fit, partly the same as clue 1's SPARC side.
  - Clue 5 is independent.
  - Clue 6 is weak and independent.
  - No objects are shared between families, so no residual-on-residual test was possible.

## 6. By-hand guess against outcome

- Q1, "no shared driver; gas fails cross-family because of clusters": right. Wrong in one respect: scale and the
  equilibrium proxy were guessed to order the families best, and they order nothing. The equilibrium proxy as frozen
  turned out circular.
- Q2, "SPARC at fixed Upsilon falls with gas fraction": wrong. At fixed Upsilon gas does nothing. The trend is with
  mass at the grader's Upsilon.
- Q2, "HUDs track inclination more than gas": right.
- Q3: right, except that the binaries rank below the outer-shear clue.

Adopts nothing. Changes no gate word. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
