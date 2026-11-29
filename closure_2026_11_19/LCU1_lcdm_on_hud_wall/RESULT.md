# LCU1 RESULT (2026-11-19): LCDM on the HUD wall. LCDM FAILS LOW on the HUDs on the identical chain (all 8 frozen combinations, not FRAGILE), by the same amount as form B; on the matched SPARC dwarfs both mostly fit (headline NO VERDICT for both)

TEST lane, not blind. Criteria frozen in FROZEN_CRITERIA.md (sha256 b733a240..., CRITERIA_SHA256.txt, 20:16 EST) before
any LCDM number was compared with data. AMENDMENTS.md: A1 (post hoc, the KA6 self-test only), A2 (code fix in a
reported section). Adopts nothing, relabels nothing, no scorecard change. kappa = 1/2 FITTED; not theory closed. Cold
dark energy is the record's gravitating field component, never a particle; LCDM's component is called LCDM's halo.
Footings never pooled.

## Verdict

**LCDM does not fit the HUDs.** It uses its own published ingredients, fixed in advance, with no per-object freedom:
abundance matching or an HI-halo relation with scatter, Dutton & Maccio c(M) with scatter, and NFW or the DC14 feedback
cores. With these it predicts the 105 HUDs **0.60 to 0.68 dex too high in g**. Form B's offset is -0.65, so LCDM misses
by the same amount. Every one of the 8 combinations says FAILS LOW (p_low 0 in 20000, z -14 to -16). The word does not
change under any single frozen variant, including HIW1's most favourable data corner (LCDM -0.43, form B -0.42).

On the 73 matched SPARC dwarfs (same M_b, same R / r_M), 7 of the 8 LCDM combinations FIT. R3 + NFW gives NO VERDICT
(-0.055), so the headline is NO VERDICT. Form B gives the same headline: canonical FITS at +0.003, alt NO VERDICT at
-0.034. The HUD-minus-matched-SPARC gap is the same size for every model: form B -0.64, LCDM R1 + NFW -0.63, MOND -0.65.

**The wall does not separate the law from LCDM.** Both models fit the SPARC dwarfs and both put the HUDs too high by
about 0.65 dex. What the HUDs need is less gravitating mass inside 3 r_h than the visible baryon mass predicts in either
picture. Under the same rules, the HUD wall counts against LCDM exactly as much as it counts against form B.

## Table (median Delta = log10 g_obs / g_pred, dex; word; HUD n 105, SPARC matched n 73)

| model | HUD | word | SPARC matched dwarfs | word |
|---|---|---|---|---|
| form B canonical | -0.647 | FAILS LOW | +0.003 | FITS |
| form B alt | -0.686 | FAILS LOW | -0.034 | NO VERDICT (p 0.020) |
| MOND a0 1.2e-10 | -0.699 | FAILS LOW | -0.045 | NO VERDICT (p 0.003) |
| Newton (baryons only) | +0.190 | FAILS HIGH | +0.686 | FAILS HIGH |
| LCDM R1 Moster13 + NFW (primary) | -0.661 | FAILS LOW | -0.013 | FITS (FRAGILE: c norm +-0.1, halo x(1-f_b)) |
| LCDM R1 + DC14 | -0.641 | FAILS LOW | -0.003 | FITS |
| LCDM R2 Behroozi13 + NFW / DC14 | -0.660 / -0.609 | FAILS LOW | -0.013 / +0.035 | FITS / FITS |
| LCDM R3 Read17 dIrr + NFW / DC14 | -0.680 / -0.634 | FAILS LOW | -0.055 / +0.010 | NO VERDICT / FITS |
| LCDM R4 HI-halo (Padmanabhan17) + NFW / DC14 | -0.680 / -0.600 | FAILS LOW | +0.016 / +0.031 | FITS / FITS |
| LCDM R3 + coreNFW (reported) | -0.655 | FAILS LOW | -0.041 | NO VERDICT |

Each model's own simulated population median, with its scatter and the per-row errors, falls in about [-0.08, +0.08]
for the HUDs and [-0.04, +0.04] for SPARC. HUD KS on the PIT values: LCDM R1 + NFW p 2e-48, form B p 3e-48.

## What halo the HUDs would need (R1 Moster, NFW, DM14 c)

- 23 of 105 HUDs sit below baryons-only Newton, so any halo at all overshoots them.
- For the other 82, the needed M200 at the median c has a median of 10^9.52 [16-84 %: 10^8.39 to 10^10.16]. That is
  1.27 dex below the abundance-matched 10^10.71. In 75 of the 82, no halo in 4000 draws from P(M_h | M*) is that light.
  Moster's 0.15 dex M* scatter is about 0.06 dex in M_h, so 1.27 dex is roughly 20 sigma.
- At the abundance-matched mass, 50 HUDs are over-predicted even at c = 1. For the 31 rows a c in [1, 100] can reach,
  the median needed c is 3.7 against the median 11.3, a median percentile of 3e-6 under the 0.11 dex lognormal.
- Tail count: 67 of 105 HUDs fall in LCDM's own lower 5 % tail, where 5.2 are expected (binomial P 6e-60). Form B
  puts 64 of 105 in its own tail (P 2e-55).
- Abundance: the halo population LCDM would have to invoke is effectively absent. The required tail of P(M_h | M*),
  or of c at fixed mass, is below 1e-5 per object for most HUDs, and the HUDs are 105 such objects at once.

## Checks

All pass:
- KA1: form B on the HUD rows reproduces HIW1 per row (max 2.7e-4) with median -0.6466.
- KA2: NFW + DM14 gives V_max 175.9 km/s at M_vir 1e12/h, against 173.4 from Klypin+2011 Bolshoi (+1.4 %).
- KA3: NFW V_max / V200 = 1.2051 at c = 10 (exact).
- KA4: DC14 gives (1.028, 3.107, 0.988) at X = -4.1.
- KA5: the matched SPARC rows reproduce UDP1 D_B (4.9e-5).
- KA6 (A1): 11 of 12 synthetic R1 + NFW HUD sets give FITS, mean p_low 0.477. The frozen single draw gave p 0.989 (NO
  VERDICT), a 1-in-90 tail; it is kept in lcu1.out.
- MUTATE: with the halo mass set to 0, all 8 combinations equal Newton per row to 3e-15 on both samples, and the HUD
  median moves to +0.190 (lcu1_MUTATE.out).

Matching: 101 of 105 HUDs have SPARC matches (as in CDT1), drawn from 73 unique SPARC galaxies. The R3 fit to Read+2017's
11 clean dIrrs is log M200 = 9.735 + 0.705 (log M* - 7), rms 0.168.

## FRAGILE detail

HUD, R1 + NFW, one variant at a time: SHMR sigma x0.5 / x2 gives -0.666 / -0.647; c norm -0.1 / +0.1 gives -0.607 /
-0.711; c scatter 0.16 gives -0.660; HMF slope -0.8 / -1.0 gives -0.662 / -0.660; halo x (1 - f_b) gives -0.593; data
corner +0.228 gives -0.433. R4 with sigma_HI 0.15 / 0.40 gives -0.720 / -0.611. Every one is FAILS LOW.

## Limits

- HUD baryons are a point mass at 3 r_h, as in UDP1 and HIW1. The halo is added on the same footing; there is no
  adiabatic contraction, which would raise LCDM's prediction.
- DC14 is applied with M200c / c200, while its calibration used virial quantities. Behroozi uses vir and the rest 200c.
- R3 is a 2-parameter OLS on 11 published rotation-curve masses, and HUD M* (median 10^8.35) sits slightly above Read's
  range (up to 10^7.9).
- R4's 0.25 dex scatter is assumed; the paper gives the mean only. It is bracketed at 0.15 and 0.40.
- The HMF is a power law, slope -0.9, at dwarf scale.
- LCDM's own escape routes for HUDs were not modelled: tidal stripping (the HUDs are isolated), early-formation /
  high-spin halos, out-of-equilibrium gas, and the low-inclination route. These were not fixed in advance, and adding one
  would be per-population freedom. The low-inclination route acts identically on both models: HIW1 and INC2 bound it at
  +0.07 to +0.23 dex.
- Literature numbers were read from arXiv sources (1607.03127 Read+2017, 1404.5959 Di Cintio+2014b, 1611.06235
  Padmanabhan+2017; 1306.0898 downloaded but not used). The Moster, Behroozi, DM14 and Klypin constants were taken from
  memory and cross-checked against the record's earlier code (rar_origin_detector_2026.py, h31). They are not
  re-verified from the papers here.

## Run

Downloads: `_external_data/lcu1/` (4 arXiv sources, 14 MB unpacked). The data inputs are on disk.

- `python3 lcu1.py`: 146 s, one process, peak about 370 MB. Writes lcu1.out, lcu1.json and lcu1_table.csv (per-row
  Delta for every model, PIT, needed M200).
- `python3 lcu1.py --mutate`: 135 s. Writes lcu1_MUTATE.out.

hiw1.py is executed read-only up to its main block, and the HIW1 V_c are read from hiw1_table.csv.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
