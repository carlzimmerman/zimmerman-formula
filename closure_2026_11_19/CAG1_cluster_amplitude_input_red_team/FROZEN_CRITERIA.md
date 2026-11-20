# CAG1 frozen criteria: red team of the inputs behind ESH1's cluster amplitude gap (eRASS1 x HSC, form B about 0.2 dex low)

Written 2026-11-19 BEFORE any effect size was computed on any model (form B, LCDM). Hash and time in `FROZEN_SHA256.txt`.
Amendments go in `AMENDMENTS.md` before the result they affect. The lane is not blind: ESH1's result is known.
kappa = 1/2 and X FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed.
Nothing here edits the scorecard or any row. No rule is proposed or adopted.

## What was looked at before freezing (disclosed)
- ESH1 RESULT and stored numbers: H-Z combined form B L_out = +0.2392 +- 0.0278 (canonical, f* 0.034, h 0.672), +0.2519 (h 0.686),
  +0.2253 / +0.2380 (f* 0.0615); LCDM-cat -0.0185; LCDM-WL -0.0398.
- Data-side inputs (no model run): the 63 ESH1 association clusters' catalogue gas fraction MGAS500 / M500cat has median 0.080
  (16-84 %: 0.055-0.107) at median M500cat 3.2e14 M_sun; MGAS500 / M500WL (Okabe) median 0.076; M500cat / M500WL median 0.99.
- The record's own same-cluster gas cross-calibration (F1, `f1_cluster_cores.out` C3d): ACCEPT/eRASS1 median 1.034 (N 51, inner
  shells), X-COP/eRASS1 M_gas(<R500_eRASS1) median 1.236 (N 5), combined median 1.091. ESH1's chain already applies x 10^0.005 (1.012).
- Literature (read before freezing; WebFetch-read items are provisional per the record's rule):
  - Eckert et al. 2019 (arXiv 1805.00034, PDF read): X-COP f_gas,500 HSE median 0.141 +- 0.005; M_HSE / M_tot 0.94 +- 0.04;
    universal f_gas,500 = 0.131 +- 0.009 from The300 depletion (Y_b) and f*,500 = 0.015 +- 0.005; X-COP profiles clumping-corrected.
  - Kravtsov, Vikhlinin & Meshcheryakov 2018 (arXiv 1401.7329, PDF read), Table 2, 21 clusters: log M*,tot = 12.71 + 0.59 (log M500 - 14.5)
    (BCG incl. extended envelope / ICL + satellites, Chabrier), scatter 0.11 dex; 9-cluster fit 12.63 + 0.69 x.
  - HSC-XXL gas fractions (as quoted in arXiv 2512.02954, after Kugel et al. 2023): f_gas(10^14.5) = 0.106 +- 0.02 (WL masses);
    the same paper reports eRASS1 mean gas mass about 40 % below the HSC-XXL relation at 1e14 (provisional, WebFetch).
  - Bulbul et al. 2024 (arXiv 2402.08452, HTML via WebFetch, provisional): MGAS from MBProj2D Vikhlinin-type density, CONSTANT temperature,
    no clumping correction stated, shallow data extrapolated at large radii; eROSITA 0.5-2 keV luminosities about 15 % below Chandra
    (about 7 % in gas mass); M500 from the count-rate relation calibrated on HSC-SSP, DES and KiDS shear.
  - Okabe et al. 2025 (tex on disk): eRASS1/true mass ratio 0.949 (+0.059 -0.053) excluding poor-fit; Pz vs CC background masses
    1.030 (+0.081 -0.076); X-ray-centroid miscentring d_off 38 kpc, "negligible"; WL calibration of the count rate includes HSC (Chiu25).
  - arXiv 2411.09735 (abstract, provisional): 22 eRASS1 clusters, WL mass about 110 % above hydrostatic.

## Quantity
G0 = ESH1's H-Z combined form B level L_out (1.9-3.05 h70^-1 Mpc), central cell canonical / f* 0.034 / h 0.672 (= +0.2392 +- 0.0278).
Also reported: the anchor band L_anc (0.5-1.4) and the h 0.686 cell. Footings: ESH1 showed one profile serves both; re-checked (KF).
Sign convention: an effect's Delta is the change in log10(prediction) (model inputs) or minus the change in log10(data) (data side), so
POSITIVE Delta CLOSES form B's gap. For LCDM the same Delta is reported on its own L_out.

## Effects (each: central, low, high, status). Model-input effects are computed by re-running the forward model per cluster.
### (1) Gas, form B and LCDM-gas
- G1 gas normalisation (SUPPORTED): MGAS500 x k / 1.012 on top of ESH1's chain. Central k = 1.091 (record C3d combined, same clusters /
  same aperture; consistent with the 15 % eROSITA-Chandra flux offset, about 7 % gas). Low k = 1.034 (ACCEPT, inner shells only).
  High k = 0.106 / 0.080 x 1.012 (HSC-XXL f_gas at 10^14.5 over the catalogue median; a population comparison, upper end only).
- G2 aperture / R500 circularity (SUPPORTED, central 0): R500 -> R500 s^(1/3) with M500 ratio s, MGAS500 -> the record's own gas profile
  read at the new R500 (same physical gas). Ends s = 0.896 and 1.008 (Okabe ratio 0.949 -0.053 +0.059). BRACKET ONLY: s = 1/2.1 (HSE).
- G3 tail slope beyond R500 (SUPPORTED, central 0 = record's X-COP 2.7774): ends 2.6756 and 3.0711 (record's own X-COP range).
- G4 gas beyond R200 to turnaround (BRACKET ONLY: no measurement of these clusters there): gas tail cut at 1.5 R500 (no gas beyond R200).
- G5 clumping, constant-T emissivity, Eddington (SUPPORTED as RANGE ONLY, central 0, because G1's central is an empirical same-cluster
  cross-calibration against clumping-corrected X-COP / deep Chandra that already contains them): gas x 10^-0.02 to x 10^+0.01.
### (2) Stars, form B only
- S1 stars (SUPPORTED): replace f* 0.034 by the per-cluster ratio M*,tot / M_gas with M*,tot from Kravtsov 2018 (21-cluster fit) at
  the catalogue M500, with M_gas = the cluster's gas after G1 central (singles: after ESH1's 1.012). Ends: f*,500 = 0.010 and 0.020 of M500
  (Eckert 2019's 0.015 +- 0.005). Stars carried to the tail as in the record ((1 + f*) on the whole profile).
### (3) Shear side (data; the same Delta applies to every model)
- D1 photo-z / dilution / member contamination: Pz vs CC mass ratio 1.030 (+0.081 -0.076) -> data x 1.030^0.75 central:
  Delta = -0.0096, range -0.035 to +0.015 (SUPPORTED).
- D2 shear multiplicative bias residual: +-0.01 in m -> Delta 0 +- 0.004 (SUPPORTED).
- D3 miscentring (d_off 38 kpc) ignored in the models: Delta 0, range -0.005 to 0 (SUPPORTED).
- D4 reduced shear: 0 +- 0.01 (ESH1 bracket) (SUPPORTED).
- D5 stacking weights (model HSC n(z)): computed: z0 in {0.5, 0.7}, background cut z_l + {0.1, 0.3}; central 0 (SUPPORTED range).
- D6 the 12 poor-fit clusters excluded by the paper (a lensing-side selection): ESH1 A2 range -0.020 to 0, central 0 (BRACKET ONLY).
### (4) LCDM side (circularity)
- LCDM-WL (Okabe's masses from this very shear) and LCDM-cat (count-rate masses calibrated on HSC + DES + KiDS shear) are lensing-calibrated:
  their PASS is CIRCULAR by construction. Same rules for both sides: two non-lensing LCDM forward models are graded on the same stack:
  - LCDM-gas: M500 solved per cluster so that M_gas(<R500) = f_gas,univ M500, f_gas,univ = 0.131 (Eckert 2019 eq. 5, LCDM's own
    depletion Y_b x Omega_b/Omega_m minus f*), M_gas(<r) from the SAME record gas profile form B uses; Diemer19 c, + two-halo, reduced shear.
    It takes G1, G2 (aperture), G5 exactly as form B. Bracket: f_gas 0.106 (HSC-XXL, itself WL-calibrated).
  - LCDM-HSE: catalogue M500 x 0.8 (1 - b = 0.8); BRACKET x 1/2.1 (arXiv 2411.09735).

## Sum and verdict (central cell; h 0.686 cell for FRAGILE)
- Model-input supported effects are applied JOINTLY in one forward run (G1 central + S1 central; G2, G3, G5 at central 0): Delta_in.
  The sum of singles is also reported. Data side: Delta_d = sum of D1-D5 centrals = -0.0096.
- Residual R = G0 - Delta_in - Delta_d. sigma_R = sqrt(0.0278^2 + sum over SUPPORTED effects of ((high - low)/2)^2), where the half
  ranges are of the single-effect Deltas on form B.
- Words: CLOSED if |R / sigma_R| <= 2. REDUCED TO <0.1 dex if R < 0.10 and R / sigma_R > 2. ROBUST if R >= 0.12 and R / sigma_R > 2.
  NO VERDICT otherwise (0.10 <= R < 0.12 with Z > 2; or R / sigma_R < -2, "overshoot").
- FRAGILE flag: the word changes when any ONE supported effect is set to either end of its range (others central), or with the h 0.686 cell.
  Bracket-only effects (G2-HSE, G4, D6, LCDM brackets) are reported and change no word.
- The same residual is reported for LCDM-gas and LCDM-HSE (with their own Delta under G1/G2/G5 and the data side): if a non-lensing LCDM is
  low by a similar amount on the same gas, the gap lives at least partly in the gas input / mass calibration, not only in the law.

## Hand estimate (written before any computation)
Form B's level moves about 1.2 dex per dex of baryon mass (ESH1: gas x 10^+-0.04 -> L_out -+0.05).
- G1 central +0.033 dex gas -> Delta about +0.04 (range +0.012 to +0.15).
- S1: K18 M* at 3.2e14 is 5.1e12 (f*,500 0.016); over catalogue gas (0.080 M500 x 1.08) that is f* about 0.19 vs 0.034:
  baryons x 1.15 -> Delta about +0.07 alone; joint G1+S1 baryons (1.08 + 0.19) / 1.034 = +0.09 dex -> Delta about +0.11.
- G2 about 0 +- 0.01; G3 +-0.03; G5 -0.025 to +0.012; data side -0.01 (+-0.03).
- Residual R about 0.24 - 0.11 + 0.01 = 0.14 +- 0.06 -> ROBUST, likely FRAGILE (the HSC-XXL gas end gives R about 0.03-0.07).
- LCDM-gas: catalogue f_gas 0.080 vs 0.131 puts its M500 about 0.21 dex low -> its L_out about +0.13 to +0.15 (it also fails low on the same gas).
  LCDM-HSE (x 0.8): L_out about +0.05. LCDM-cat unchanged by gas and stars.

## Checks
- KA (known answer): the re-run base reproduces ESH1's stored H-Z combined L_out for the four cells within 0.001 dex, and LCDM-cat -0.0185
  within 0.002. Fail -> NO VERDICT for the lane.
- KF: footings: canonical vs alt cold share on one cluster, max relative difference < 1e-6 (else both graded).
- KS: the per-cluster S1 f* median is printed and must lie in 0.08-0.40 (a units check on M*/M_gas).
- MUTATE (must bite): every model-input effect applied with the WRONG SIGN (gas x 1.012 / k, stars f* -> 0) must move R by > 0.05 dex.
  If it does not bite, the lane reads NO VERDICT.
