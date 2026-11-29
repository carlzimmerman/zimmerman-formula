# KSR1 RESULT: red team of the KCWI stellar dispersions behind DFJ1's exclusions (DF2, DF4)

2026-11-19. TEST lane under `FROZEN_CRITERIA.md` + amendment K1 (a KS2 tolerance, written before any code). Adopts
nothing, relabels no lane, changes no scorecard word. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a
gravitating field component, never a particle. Footings canonical / alt, never pooled. Run:
`OMP_NUM_THREADS=1 python3 -I ksr1.py` (7 min) -> `ksr1.out`, `ksr1.json`; mutation `--ksmut` -> `ksr1_MUTATE.out`.
DFJ1's code is imported unchanged; only the stellar terms are replaced. Data: `_external_data/ksr1/` (Baumgardt GC
table, KOA frame list, 0.3 MB) and the arXiv sources already in `_external_data/dfj1/`.

## Words

| galaxy | canonical | alt | weakest primary variant (LR) | max swing, reported only |
|---|---|---|---|---|
| DF2 | **EXCLUSION STANDS** | **EXCLUSION STANDS** | c20 with M3: 2.1e-8 / 1.2e-9 | DISFAVOURED (LR 0.098 / 0.041) |
| DF4 | **EXCLUSION STANDS** | **EXCLUSION STANDS** | c20: 9.9e-7 / 1.2e-7 | NO VERDICT / DISFAVOURED (LR 0.13 / 0.072) |

Not FRAGILE: no single secondary edge (Student-t tails, LSF -> 0, MUSE dropped, KOA footprint, DF4 LSF -30 %, DF4
b = 5.4) leaves EXCLUDED. The weakest single edge is the t3 heavy tail (DF2 LR 4e-5, DF4 4.7e-4). Only everything at
once (re-derived values + 20 % LSF + t3 tails + MUSE dropped + Upsilon_V 1.2 + beta -0.5) reaches the clusters-only
level DFJ1 already reported. KS1 (DFJ1 reproduced to 0.004 in ln LR), KS2 and the mutation pass.

## What the red team found

1. **Instrument.** DF2: medium slicer + BH3, sigma_instr 11-14 km/s, so 8.5 km/s is sub-instrumental. But the
   templates (M3, M13) were taken in the same configuration, so the LSF cancels to first order. DF4: small slicer +
   BH2, LSF 7.5 km/s, measured on the sky's scattered-sunlight eigenspectrum; arcs give 8.1-8.3 km/s (0.6 km/s lower
   dispersion). **Ceiling with no LSF at all:** DF4's total observed width is 12.25 km/s (2 sigma 14.6). No LSF error
   can lift sigma_stars above it, against form B's 19.8. DF2 at LSF_gal -> 0 relative to the template: <= 17.4 (1 sigma) /
   19.2 (2 sigma), against 23.1.
2. **A data-side correction that helps form B (DF2).** Danieli 2019 converts the template-relative broadening with
   Harris-1996 dispersions (M3 5.5, M13 7.1). Baumgardt's catalogue gives 8.2 / 8.9 km/s, and the KCWI field on each
   cluster lies inside its core. Re-derived: M3 10.0, M13 10.5 (not 7.9 / 9.0). This moves DF2's LR from 5e-12 to 1e-9.
3. **A correction that hurts form B (DF4).** Shen 2023 measured sigma_gal = 9.67 +1.4 -0.9, then subtracted an
   assumed 5.4 +- 2 km/s of intrinsic stellar broadening. With that structure kept exactly, form B gets *worse* (LR
   3.5e-11 vs 2.5e-7): DFJ1's 8.0 +2.3 -1.9 had its upper error inflated by the subtraction. With no subtraction at
   all (b = 0, the form-B-favourable bound): 3e-8.
4. **Posterior shape.** The published posteriors are not public. A forward model of the line-width likelihood (line
   forest, profiled over continuum and line strength, calibrated to each published upper error) gives tails *lighter*
   than DFJ1's split normals. The forest-to-forest spread is negligible. The model's lower side is wider than published
   for DF2, which does not matter here. Only an imposed Student-t tail moves LR by orders of magnitude, and it still
   reads EXCLUDED.
5. **Aperture.** Form B in the KCWI box: DF2 23.1 (beta -0.5 / +0.5: 19.8 / 28.6), DF4 19.8 (17.4 / 23.9); flat to
   0.5 R_e at beta 0 (no central dip). The footprint of the 9 KOA science frames gives 23.0, so the pointing doesn't matter.
6. **Other stellar data.** MUSE (Emsellem 2019) is 10.8 +3.2 -4.0, measured at 1/4-1/8 of sigma_inst. Its own
   systematics interval is [0, 21], used here as an inflated term or dropped. Nothing else exists for DF4.

## Limits

No re-fit of the spectra: no reduced spectra are public. The raw KOA frames (DF2 2018-10-12, DF4 2019-2021, with a 2020
epoch the paper does not mention) would need the KCWI DRP, the papers' custom PCA sky model and the M3 / M13 frames.
That is listed as a future lane. The forward model is generic and is not the real spectrum. The template-to-galaxy LSF
drift (DF2, April to October 2018) is bracketed, not measured. Literature look-ups are PROVISIONAL.
