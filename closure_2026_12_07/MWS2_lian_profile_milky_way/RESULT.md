# MWS2 RESULT: the Milky Way rows on Lian+2025's own stellar profile

Criteria `MWS2_CRITERIA.md` (committed alone: local 2d20be43f1, origin 8bf7e3b0ef). One run per census, no departures.
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 and P9 stay ADOPTED. **Adopts nothing.** No registered label
or gate word changes here; GTL1's G12 word stays PASSES until the owner decides otherwise.

## Verdict

**Lian's real profile does not rescue the Milky Way rows. On Lian+2025's own shape and published normalisation (L1,
2.64e10), every row reads exactly as it did on MWS1's N1.**
- **G12 FAILS on both footings.** The LCDM halo was predicted in advance and contracted on the same Lian baryons. It is
  preferred by Delta chi2 -19.80 (canonical) and -13.87 (alt), against -19.81 and -13.98 on N1.
- **N1's G12 fail comes from the stellar MASS, not from the borrowed McMillan shape.** The shape moves form B's chi2 by
  about 2 and changes no word.

| row | committed | **L1 Lian shape + published norm (2.64e10)** | MWS2 word | L2 beside: APOGEE norm (3.62e10) | shape effect (L1 vs MWS1 N1) |
|---|---|---|---|---|---|
| G12 canonical | PASSES (GTL1:76) | **FAILS**: LFL1 form B 45.51 vs predicted halo 25.71 (M200 1.01e12), Delta -19.80, PREDICTED HALO PREFERRED; MWB1 P2_Vc_R0 FRAMEWORK-EXCLUDED | **FLIPS** | FAILS, Delta -12.06 (22.09 vs 10.03) | same word (N1 -19.81; N1 also excluded the 15-27.5 slope, L1 does not) |
| G12 alt | PASSES (GTL1:77) | **FAILS**: 39.58 vs 25.71, Delta -13.87; P2_Vc_R0 EXCLUDED | **FLIPS** | PASSES, Delta -8.46 (0.54 above the -9 gap), LEVEL (R0 dependent) | same (N1 -13.98) |
| KDR4 canonical | 1/2 INSIDE | OUTSIDE: kappa_best 1.030, envelope 0.785-1.365 | **FLIPS** | OUTSIDE (0.805; 0.618-1.068) | same (N1 1.045) |
| KDR4 alt | 1/2 INSIDE | OUTSIDE: 0.855, 0.650-1.130 | **FLIPS** | OUTSIDE (0.668; 0.513-0.885) | same (N1 0.865) |
| FTG1 (iii) canonical | within 2 sigma | OUTSIDE: kappa 0.694, +2.19 sigma | **FLIPS** | within (+1.30) | same (N1 +2.17) |
| FTG1 (iii) alt | within 2 sigma | within: 0.577, +0.95 | **HOLDS** | within (+0.05) | same |
| KZD1 canonical | every label as committed | MW12 vector NOT DIAGNOSTIC (tracer dependent) in all three columns; vector bracket Delta -5.67 | **FLIPS** | MW12 vector tracer dependent / LEVEL / LEVEL | same word (N1 bracket -3.79) |
| KZD1 alt | as canonical | the same MW12 vector flip; bracket -4.95 | **FLIPS** | as canonical | same (N1 -4.98) |
| MWR1 a0 reading A | DOES NOT SEPARATE | both footings outside 3 sigma: median 2.91e-10 (grid edge; wide grid 3.49e-10) | **FLIPS** | both outside (2.23e-10) | same |
| MWR1 a0 reading B | DOES NOT SEPARATE | both outside 3 sigma: 2.77e-10 (edge; wide 2.97e-10) | **FLIPS** | both outside (1.78e-10) | same |
| MWR1 kernel alt | ALLOWS A t* DEPARTURE | holds | **HOLDS** | holds | same |
| MWR1 kernel canonical | NO WORD (calibration) | not regraded | - | - | - |

## Controls (`run/mws2_grade.out`): 10 / 10 pass

Every census, the controls included, runs through the same hooked code path.
- **C0:** `tab_mcm` equals the sealed CFG553 predictions and MWS1's `tab_mcm.json`, with a maximum relative difference of 0.
- **C1:** MWS1's N1 is reproduced byte-for-byte: the tab, `rows.json`, the KZD1 predictions sha de6ccae2…, the KZD1 labels,
  and the MWR1 words and medians.
- **K1-K5:** every row's committed number at McMillan's mass is reproduced: LFL1 7.72 / 7.24 / -0.48 and 7.01 / 7.24 /
  +0.23; KDR4 0.5800 / 0.4825 with their envelopes; FTG1; the KZD1 sha 11ff66f7…; MWR1.
- **K6** (MWS1's own check) passes.
- **K7 (the shape was really used):** the tab's Sigma(|z| < 1.1) baryons at R0 equal the Lian density exactly: 43.27 on L1
  and 54.67 on L2. McMillan's shape at the same s would give 33.13 and 40.79.
- **MUTATE `L1_MUTATE`** (shape hook skipped) gives 33.13, so K7 fails. **DETECTED.**
- **Lean:** `MWS2.lean` has 21 `decide` theorems (exit 0). `MWS2_MUTATE.lean` claims G12 canonical PASSES on L1 (-1980 >
  -900) and fails (exit 1).

## Read plainly

1. **The record's Milky Way G12 PASS rests on McMillan 2017's mass.** That mass was fitted with an NFW halo under an LCDM
   abundance-matching prior (MWS1).
   - On Lian's directly measured galaxy, form B misses the DR4 curve by about 20 in chi2 more than an LCDM halo predicted
     in advance on the same stars and gas.
   - That holds with Lian's profile and Lian's published (Gaia-recalibrated) normalisation, on both footings.
2. **Shape is not the escape.** Lian's profile is flatter at 4-7.5 kpc and steeper beyond R0 (h 2.1 kpc). It raises the
   local stellar Sigma at R0 from 22.6 (N1) to 32.9.
   - It encloses the same 85 % of its mass inside 8.2 kpc as McMillan's shape does.
   - So the rotation curve, KDR4 and MWR1 move only by the few per cent its 1.3 % higher mass gives.
   - The one visible shape effect: MWB1's 15-27.5 kpc slope row stops being FRAMEWORK-EXCLUDED. P2_Vc_R0 stays EXCLUDED.
3. **MWS1's wording was wrong in one place.** It said Lian's profile holds "less mass inside R0 and more near it". On the
   read profile, the fraction inside R0 is the same as McMillan's, and only the local density is higher. This lane's
   criteria stated that correction before the grade.
4. **The normalisation is the open lever, and it is Lian's own unresolved gap.**
   - At the paper's APOGEE normalisation (L2, 3.62e10; the paper calls the APOGEE/Gaia gap unexplained), G12 alt passes by
     0.54 in chi2, while canonical still fails (-12.06).
   - KDR4 stays outside on both footings. FTG1 holds on both.
   - L2 is beside the verdict, not the headline.
5. **No dark-matter particle is introduced.** The LCDM rival here is graded prediction against prediction, on the same
   baryons, as the owner's 11-28 rule requires.

## Limitations (stated)

- **Lian's profile comes from Fig. 2's vector paths; the paper has no table and no fitted form.** The read reproduces the
  paper's numbers:
  - Sigma(8.2) at the APOGEE normalisation: 43.43 vs 43.218;
  - total mass: 2.65e10 vs 2.607e10;
  - bulge by the paper's split: 0.671e10 vs 0.673e10.

  On the grid, the disc is 1.978e10, which is 2 % above the paper's 1.935e10 (log-linear interpolation).
- The vertical structure is the paper's solar-cylinder Table 1 (exponential; thin 0.265 kpc, thick 0.705 kpc, thick share
  0.237), applied at every R because no flaring is given. The bulge is the record's McMillan / Binney & McMillan shape at
  0.673e10, which is the shape the paper uses for its own rotation curve. Gas is the record's McMillan HI + H2.
- Lian's R (R0 = 8.2) is used as published; the record's R0 is 8.122.
- MWR1's a0 posteriors sit at the 3e-10 grid edge on L1, as on N1. The wide grid (information only, MWS1 D1) moves the
  medians but no word.
- FTG1's tally word (DR4MJ1 block B) and MWR1's calibration at the Lian bands are not re-run (as in MWS1).

## Files

- `MWS2_CRITERIA.md`
- `MWS2.lean` / `MWS2_lean.out`, `MWS2_MUTATE.lean` / `MWS2_MUTATE_lean.out`
- `run/`:
  - `lian2025_fig2_profile.csv` (the figure read), `lian_profile.py` (the density)
  - `mws2_inputs.py/.json`
  - `mws2_common.py` (the shape hook) and `mws2_run.py` (it executes MWS1's committed drivers read-only), `run_all.sh`
  - `mws2_grade.py/.json/.out`
  - `tab_*.json/.out` and per-census folders `mcm/`, `N1/`, `L1/`, `L2/`, `L1_MUTATE/` (rows, KZD1 predictions and DR4 run,
    MWR1 runs), `log_*.txt`
- Raw DR4 rows are read from `_external_data/kzd1_dr4/`, outside git, as KZD1 and MWS1 did.
