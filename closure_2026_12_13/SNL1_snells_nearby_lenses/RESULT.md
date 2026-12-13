Carl's decision (2026-12-13). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

# SNL1 RESULT: one stellar scale for SNELLS and SLACS under form B?

Criteria FROZEN_CRITERIA.md (667aefb752); script `snl1.py` (SLX1's stars, `cyl`, `boost`, nu_B copied); outputs
`snl1.out`, `snl1.json`, twins `snl1_twin_{a,b,c,d}.out/.json`; independent check `snl1_check.py` -> `snl1_check.out`;
readings of the criteria in `DEPARTURES.md`. Re-run: all ten outputs byte-identical.

## Words (primary)

| footing | word | alpha_S (SLACS, Chabrier-referred) | SNELLS mean alpha_B (Kroupa-referred) | D | sigma_tot | D/sigma |
|---|---|---|---|---|---|---|
| canonical | **SCALES DIFFER** (SLACS needs the heavier scale) | 2.115 +- 0.044 | 1.233 +- 0.052 (unweighted 1.227) | +0.882 | 0.121 | +7.3 |
| alt | **SCALES DIFFER** (SLACS needs the heavier scale) | 2.043 +- 0.041 | 1.216 +- 0.051 (unweighted 1.211) | +0.827 | 0.119 | +6.9 |

Against the law: with one reference population and form B alone, the SLACS lenses need about 1.7 times the stellar
scale the nearby SNELLS lenses need. Every lens, both footings, is BELOW THE SLACS SCALE by the per-lens rule.

## Per lens (primary; canonical / alt)

| lens | alpha_0 (stars only) | alpha_B | authors' alpha | per-lens word | fixed Kroupa | fixed Salpeter | law's added fraction | g_N/a0 at R_ap |
|---|---|---|---|---|---|---|---|---|
| SNL-0 | 1.247 +- 0.123 | 1.165 / 1.151 (+- 0.12) | 1.04 +- 0.11 | BELOW / BELOW | UNDER / UNDER (z -1.36 / -1.24) | OVER / OVER (+3.16 / +3.28) | 6.6% / 7.7% | 33.3 / 27.5 |
| SNL-1 | 1.369 +- 0.116 | 1.293 / 1.280 (+- 0.11) | 1.17 +- 0.09 | BELOW / BELOW | UNDER / UNDER (-2.55 / -2.44) | OVER / OVER (+2.24 / +2.35) | 5.6% / 6.5% | 37.7 / 31.2 |
| SNL-2 | 1.259 +- 0.110 | 1.149 / 1.131 (+- 0.10) | 0.96 +- 0.10 | BELOW / BELOW | UNDER / UNDER (-1.38 / -1.22) | OVER / OVER (+3.71 / +3.90) | 8.8% / 10.2% | 23.8 / 19.7 |
| J0403 | 1.417 +- 0.098 | 1.303 / 1.283 (+- 0.09) | 1.15 +- 0.10 | BELOW / BELOW | UNDER / UNDER (-3.15 / -2.96) | OVER / OVER (+2.57 / +2.77) | 8.0% / 9.4% | 23.1 / 19.1 |

(UNDER = UNDER-PREDICTS, OVER = OVER-PREDICTS.) Stars-only control: the law lowers each lens's scale by only 0.08 to
0.12 (6-9%); its added mass is 6-10% of the aperture mass, because the apertures sit at g_N = 19-38 a0. The SNELLS
answer is mostly the stars, not the law. Form B's alpha_B lies 0.1-0.2 above the authors' (dark-matter-corrected) alpha,
since the law adds less than the authors' EAGLE correction. Neither Kroupa nor Salpeter at fixed scale matches any lens.

## Checks

- K0a geometry: SNL-0 0.996, J0403 1.005, V1_S15 SNL-1 1.037 PASS; **V1_S15 SNL-2 1.133 FAIL** (row kept out of the
  V1 and V6 means; see DEPARTURES item 1). C18a rows reported only (1.014, 1.121).
- K0b authors' control: all six rows PASS (alpha_rep 1.048, 1.169, 0.961, 1.149, 1.188, 0.935).
- K0c Newton: max |alpha_B - alpha_0| = 2e-16 PASS.
- K0d SLX1 reproduction: 0.5367 / 0.5588 / 0.8571 / 0.8836 vs 0.537 / 0.559 / 0.857 / 0.884 PASS.
- K0e projection: 1.0050, 1.0013, 0.9998, 0.9988 PASS.
- Independent check (`snl1_check.py`, own quadratures, SI): g_N/a0 of SNL-0 at R_ap 33.29 (snl1 33.29); the law's
  added fraction by a line-of-sight then surface integral 0.0660 vs 0.0660; g_N/a0 agrees for all four lenses.

## Variants (each its own word; primary stands)

| variant | canonical | alt |
|---|---|---|
| V1 S15 masses (n = 3, see K0a) | SCALES DIFFER (+6.7 sigma) | SCALES DIFFER (+6.4) |
| V2 drop J0403 | SCALES DIFFER (+7.3) | SCALES DIFFER (+6.9) |
| V3 Sersic n = 3 / n = 6 | SCALES DIFFER (+7.3 / +7.3) | SCALES DIFFER (+7.0 / +6.9) |
| V4 R_e x 0.7 / x 1.4 | SCALES DIFFER (+7.3 / +7.3) | SCALES DIFFER (+6.9 / +7.0) |
| V5 line of sight 20 Mpc | SCALES DIFFER (+7.3) | SCALES DIFFER (+6.9) |
| V6 CvD12 Upsilon_ref (n = 3) | SCALES DIFFER (+6.2) | SCALES DIFFER (+5.9) |
| V7 conversion via Salpeter (alpha_S 1.84 / 1.78) | SCALES DIFFER (+5.1) | SCALES DIFFER (+4.8) |
| V8 SLACS I-band radii (alpha_S 2.19 / 2.14) | SCALES DIFFER (+7.4) | SCALES DIFFER (+7.3) |

No variant changes the footing word. Per-lens words move to NOT SEPARATED in V7 (2 lenses canonical, 3 alt) and V6
alt (SNL-0); none moves to WITHIN.

## Twins (SNELLS side changed, SLACS held)

All bite, both footings: twin_a (a0 x 100) mean ratio 0.143 / 0.122 (line <= 0.5); twin_b (Upsilon_ref halved)
alpha_B ratio 2.000 every row, alpha_rep x 2 exactly; twin_c (M_ap halved) 0.470 / 0.465 (line <= 0.6); twin_d gives
SCALES DIFFER at mean + 5 sigma_tot and ONE SCALE FITS BOTH SAMPLES at the mean. No primary word is voided.

## What this does and does not say

- It says: with SLX1's estimator, form B needs a stellar scale of about 2.0-2.1 x Auger's Chabrier masses on SLACS
  and about 1.2 x the authors' Kroupa references on SNELLS; the gap is 5-7 sigma_tot in every declared variant.
- Four lenses only (e_mean 0.05); the 0.10 systematic is most of sigma_tot (0.12); the gap is 0.83-0.88.
- The SNELLS reference is each paper's population model (Maraston05, Conroy+2009, Newman+2017 via ezgal) in J, I or i;
  the SLACS reference is Auger's Chabrier SPS fit in V. The two stellar masses are built differently; Chabrier =
  Kroupa is assumed (primary), and V7's route through Salpeter (r_A = 1.776) narrows but does not close the gap.
- The systematics (0.10 on the mean, 0.15 per lens) are taken from the papers, not derived here.
- The two samples sit at different depths: SNELLS apertures at g_N 19-38 a0, SLACS Einstein radii at a median 5.6 a0
  (Chabrier, SLX1). A heavier IMF in SLACS lenses, a reference-model offset, or a law that adds more at SLACS depth
  would each move D; this lane does not tell them apart.
- Not varied, as frozen: external convergence, cosmology (Planck would lower SNELLS alpha ~5%, widening D), external
  field (would raise alpha_B, narrowing D), gas, ellipticity.

For the law: on SNELLS alone form B needs an ordinary scale between Kroupa and Salpeter, close to the authors' own.
Against the law: that scale is not the one it needs on SLACS, by about 0.8-0.9 in alpha, in every variant.
