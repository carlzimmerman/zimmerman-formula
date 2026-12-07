# MWS2 FROZEN CRITERIA: the Milky Way rows on Lian+2025's own stellar profile

Written 2026-12-07, before any MWS2 grade. Committed alone. MWS1's listed decisive follow-up (`../MWS1_milky_way_stellar_mass_census/RESULT.md`
section 5): grade every MWS1 row on Lian+2025's own radial profile, the SHAPE and the normalisation, in CFG514's grid.
kappa = 1/2 and the share 5.41 FITTED; footings never pooled (canonical a0 9.3603e-11, alt 1.1312e-10); Rule 6 and P9 stay
ADOPTED; no dark-matter particle; LCDM graded prediction against prediction, on the SAME baryons. **Adopts nothing.** A word
here changes no registered label and no gate word (GTL1's G12 stays PASSES unless the owner decides otherwise).

## 0. What exists before this file (no grade)

- `run/lian2025_fig2_profile.csv`: Lian+2025 Fig. 2 (left), log10 Sigma for total stars and each remnant class at
  R = 0.5 ... 16.5 kpc, read from the PDF's vector paths (axis-calibrated SVG coordinates; the paper has no table and no
  fitted form). Checks of the read against the paper's own numbers: Sigma(8.2) at the APOGEE normalisation 43.43 (paper
  43.218); recalibrated annulus sum 2.65e10 (paper 2.607e10); bulge by the paper's 4-7 kpc split 0.671e10 (paper 0.673e10).
- `run/lian_profile.py`: the density (section 2). `run/mws2_inputs.py` / `.json`: its numbers on the record's grid.
- `run/mws2_common.py`, `run/mws2_run.py`: the harness (section 3). Not yet run on any census; no row scored.

## 1. Literature (Lian+2025, arXiv:2508.13665, full text read; quotes under 15 words)

- The radial profile is non-parametric (1 kpc annuli from selection-corrected APOGEE giants, R = 0 to 17 kpc). The only
  fitted form is an outer exponential: "between 8 and 14 kpc" with scale length 2.1 kpc.
- Normalisation: APOGEE gives 43.218 Msun/pc^2 at R0; the profile is rescaled to the Gaia local 31.563 +- 2.813; the paper
  says the cause of the gap "is still unknown".
- Bulge: the profile summed to 4 kpc minus the disc "extrapolated from a linear fit to the disk profile between 4 and 7
  kpc" (the fit is linear in log Sigma: -0.091 dex/kpc); M_bulge 0.673e10, M_disc 1.935e10, total 2.607 +- 0.353 (syst)
  +- 0.148 (stoch) e10. For its rotation curve the paper puts the bulge in the Binney & McMillan 2011 shape.
- Vertical (solar cylinder, Table 1, adopted asymmetric exponential): thin rho0 0.036 Msun/pc^3, h 0.26 / 0.27 kpc (N / S);
  thick rho0 0.0042, h 0.77 / 0.64 kpc. No radial flaring is given.
- R0 = 8.2 kpc. Half-mass radius 4.12 kpc.

**A correction to MWS1's wording, stated before any grade.** MWS1 wrote that Lian's profile "holds less mass inside R0 and
more near it". On the read profile, 85 % of the mass is inside R = 8.2 kpc (cylindrical) in Lian's model and 85 % in
McMillan's shape: the fractions are the same. Lian's profile is flatter between 4 and 7.5 kpc and steeper beyond R0
(h 2.1 kpc), and its local Sigma*(R0) is 32.9 Msun/pc^2 at the record's R0 = 8.122 (MWS1's N1 had 22.6). So the
expected change from N1 is mainly LOCAL (vertical force, Sigma at R0) and in the outer slope, not in the mass inside R0.

## 2. The frozen density (`run/lian_profile.py`)

- **Sigma_tot(R):** the Fig. 2 total annulus values recalibrated x 31.563 / 43.218 (the paper's own step); log-linear between
  bin centres; beyond 16.5 kpc the paper's outer exponential, h 2.1 kpc. Lian's Galactocentric R is used as published.
- **Disc:** Sigma_tot for R >= 4 kpc; inside 4 kpc the paper's split, the log-linear fit to the 4-7 kpc bins extended
  inward. **Bulge:** M 0.673e10 (paper) in the record's McMillan / Binney & McMillan bulge shape (r0 0.075, rcut 2.1,
  alpha 1.8, q 0.5).
- **Vertical:** exponential, thin h 0.265 kpc and thick h 0.705 kpc (N/S averaged), thick share 5.922 / 25.002 = 0.2369 of
  Sigma (Table 1), at every R; remnants follow the living stars.
- **Gas:** the record's McMillan HI + H2, unchanged (as in MWS1).
- On the grid (`mws2_inputs.json`): M* 2.651e10 (disc 1.978e10, which is 2 % above the paper's 1.935e10 from the log-linear
  interpolation; bulge 0.673e10); Sigma*(8.2) 31.71; Sigma*(8.122) 32.91.

## 3. Censuses and the harness

Each census is a five-variant band s = (M + k sigma) / 5.43e10, k = -1, -1/2, 0, 1/2, 1, exactly as MWS1. In the Lian
shape the density is rescaled on the grid to McMillan's grid stellar mass, so s means what it meant in MWS1 and the
**B1_s1 variant of L1 is the density of section 2 exactly** (M_L1 = 5.43e10 x M_grid(Lian) / M_grid(McMillan)).

| tag | M +- sigma (e10) | shape | role |
|---|---|---|---|
| mcm | 5.43 +- 0.57 | McMillan | control C0/K1-K5 |
| N1 | 2.607 +- 0.383 | McMillan | control C1: MWS1's N1 |
| **L1** | 2.640 +- 0.388 | **Lian** | **HEADLINE: Lian's shape and published normalisation** (relative error 0.383 / 2.607) |
| L2 | 3.615 +- 0.531 | Lian | beside, not headline: the same shape at the paper's APOGEE normalisation (x 43.218 / 31.563) |
| L1_MUTATE | as L1 | McMillan (hook skipped) | mutation twin |

**Harness (one code path for every census, controls included).** `mws2_run.py <step> <tag>` executes MWS1's committed
drivers (`mws1_tab.py`, `mws1_rows.py`, `mws1_kzd1.py`, and `mws1_mwr1_wide.py` as information) read-only, with
`mws2_common` in place of `mws1_common` (outputs in MWS2's `run/`). `mws2_common.install()` wraps text-mode `open` so that
two lines are replaced, each asserted to occur exactly once, whenever any scorer reads them:
- CFG532 `b_st = Base("B1_stars", rho_stars)` -> `hook(rho_stars, GR)` (every scorer's stars: CFG553 tab, LFL1 / MWB1 through
  the tab, KDR4, KZD1, MWR1);
- CFG553 `rho_b1`'s `s * rho_stars(R, z)` -> `s * hook(rho_stars)(R, z)` (P3 Sigma baryon).
`hook` returns McMillan's function itself for shape McMillan (controls run through the patched lines too) and the rescaled
Lian density for shape Lian. **The LCDM rival gets the same baryons:** LFL1's halo is contracted on the tab's NFW
variants and KZD1's on its census mixes, both built from the hooked `b_st`.

Rows, the committed word each must reproduce at McMillan's census, and the regrade rules are MWS1's, unchanged
(`MWS1_CRITERIA.md` section 3): G12 canonical / alt (ARA3 rule: PASSES iff no MWB1 row EXCLUDED and LFL1's vector does not
prefer the predicted halo; GTL1 LEDGER:76-77 PASSES / PASSES); KDR4 canonical / alt (kappa = 1/2 INSIDE the 68 % envelope,
widened grid 0.200-2.000); FTG1 (iii) canonical / alt (|z| < 2); KZD1 canonical / alt (every label and the headline as
committed); MWR1 a0 readings A and B and kernel alt (full-string words; kernel canonical NO WORD by calibration, not
regraded). Information only: MWR1 on MWS1's widened a0 grid (`mws1_mwr1_wide.py`, MWS1 D1).

## 4. Controls (run first; no row is read unless all pass)

- **C0** `tab_mcm.json` (through the hook) equals the sealed `cfg553_predictions.json` and MWS1's `tab_mcm.json` in every
  prediction, band and variant (largest relative difference < 1e-9).
- **C1** `tab_N1.json`, `N1/rows.json` (every G12, KDR4, FTG1 number and word), `N1/PREDICTIONS_HASH.txt` and the KZD1 labels,
  and `N1/mwr1_run.json` (words, a0 medians) equal MWS1's N1 files (relative 1e-9; sha equal).
- **K1-K5** at mcm: as MWS1 (LFL1 7.72 / 7.24 / -0.48 and 7.01 / 7.24 / +0.23; KDR4 0.5800 / 0.4825 with envelopes
  0.4675-0.7350 / 0.3875-0.6075; FTG1 equal ftg1.json; KZD1 predictions sha equal the committed and labels equal; MWR1 words
  and medians equal).
- **K6** (MWS1's own, inside `mws1_rows.py`): every tab carries its census s list and B1_s1 stellar grid mass.
- **K7 the shape is really used:** for L1 and L2, the tab's B1_s1 P3 `Sigma11_baryon` (RMv canonical) equals s1 x the
  hooked stellar density + gas, integrated over |z| < 1.1 at R0 = 8.122 directly from `lian_profile.py` (relative 1e-6), and
  differs from the McMillan-shape value at the same s by more than 1 %; and the harness's patch log shows the CFG532 line
  patched with the Lian normalisation set.
- **MUTATE (L1_MUTATE):** the shape hook is skipped (McMillan's shape under L1's label and census). K7 must FAIL ->
  DETECTED, exit 1. The Lean twin `MWS2_MUTATE.lean` asserts the opposite of one L1 word and must fail to compile.

## 5. Words

- Per row x footing, on **L1**: **HOLDS** if the word equals the committed word (GTL1 for G12; the row's own RESULT for
  the rest, as MWS1), **FLIPS** otherwise. That is the MWS2 word.
- Beside it, two comparisons that carry no word of their own: L2's HOLDS / FLIPS; and **shape effect** = whether L1's word
  equals MWS1's N1 word (SAME AS N1 / DIFFERS FROM N1), with the numbers (Delta chi2, kappa, z, a0 medians).
- If L1 flips G12 to FAILS, the record's Milky Way G12 PASS rests on the halo-fitted, LCDM-prior McMillan mass; the lane
  says so in those words and adopts nothing.

## 6. By-hand expectations (before any grade, both directions)

- Mass inside 8.2 kpc: L1 2.26e10 vs N1 about 2.22e10 (85 % of each total). The inner rotation curve is close to N1's;
  Lian's steeper outer disc (h 2.1) makes the Newtonian curve fall a little faster beyond R0.
- **G12:** expected FAILS on both footings as on N1 (Delta near -20 / -14), since the curve is set by the enclosed mass and
  that barely moves; a HOLD would need the 4-7.5 kpc redistribution to move form B's chi2 by about 10, which I do not expect.
- **KDR4 / FTG1:** kappa near 1 (canonical) / 0.85 (alt) as N1: FLIPS; FTG1 canonical outside 2 sigma, alt within.
- **KZD1:** local Sigma* 32.9 (N1 22.6, McMillan 47.2) with thinner scale heights (0.265 / 0.705 vs 0.3 / 0.9) raises
  K_z(R0, 1.1) toward McMillan's; N1's tracer-dependent vector flip may disappear. Uncertain, either way.
- **MWR1:** a0 posteriors at the N1 level (outside 3 sigma both footings): FLIPS on A and B; kernel alt holds.
- **L2** (3.6e10, near MWS1's N3 3.85e10): G12 holds narrowly or fails narrowly; KDR4 canonical outside.

## 7. Lean

`MWS2.lean`: one `decide` theorem per row x footing on L1 (and L2 beside) on integer-scaled numbers (Delta chi2 x 100
against the -900 gap; kappa x 10000 against 5000 and the envelope; z x 100 against 200; a0 3-sigma bounds x 1e14 against
the footings), plus the control equalities as booleans. `MWS2_MUTATE.lean` asserts the opposite of one L1 word; exit 1 required.

## 8. Not changed

Every committed file of MWS1, CFG553, CFG532, CFG516, CFG514, MWB1, LFL1, KAP1/KDR4, FTG1, KZD1, MWR1, DR4LA1 and GTL1;
every sealed label; every gate word. Departures after this file go in dated files labelled PRE- or POST-RESULT.
