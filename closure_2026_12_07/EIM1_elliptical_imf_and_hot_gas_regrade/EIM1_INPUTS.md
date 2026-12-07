# EIM1 inputs (frozen; committed alone before any re-graded number)

Criteria: `EIM1_CRITERIA.md` (4b1d6e64e9). Departure 1: `EIM1_DEPARTURE_1_NO_ALPHA_FOR_THREE.md` (1576464f15).
Look-up 2026-12-07, about 19:15-19:45 UTC, public arXiv / ar5iv pages only, anonymous, about 3 MB fetched in all.
No page carried instructions to the reader. Quotes are short and verbatim from the pages as fetched (LaTeX markup
flattened). The script reads `eim1_inputs.csv`. kappa = 1/2 FITTED. Adopts nothing.

alpha = (M*/L)/(M*/L)_Kroupa. Humphrey+2006 distances (D_H, Mpc): NGC 720 25.7, 1407 26.8, 4125 22.2, 4261 29.3,
4472 15.1, 4649 15.6, 6482 58.8.

## Sources

- **vD17** = van Dokkum, Conroy, Villaume, Brodie & Romanowsky 2017, ApJ, arXiv:1611.09859, DOI 10.3847/1538-4357/aa7135.
  Keck LRIS long-slit, CvD full-spectrum fits, six galaxies (NGC 1407, 1600, 2695, 3414, 4552, 4564). alpha relative to
  the Milky Way IMF: "α≡(M/L)/(M/L)MW"; their MW IMF is Kroupa (CvD12b: "normalized to a Milky Way IMF, ... Kroupa (2001)"),
  so the conversion factor is 1.00. Table 1: NGC 1407 D = 23.3 Mpc, Re = 1.26 arcmin along the slit, sigma 292.
- **M16** = Gu, Greene, Newman et al. 2022, MASSIVE XVI, ApJ, arXiv:2110.11985, DOI 10.3847/1538-4357/ac69ea. Central
  Re/8 apertures, 41 galaxies. "αIMF≡(M/L)/(M/L)Kroupa"; Salpeter is "αIMF ≈ 1.55".
- **M21** = Gu, Greene, Newman, Ma & Blakeslee 2026, MASSIVE XXI, arXiv:2606.24032 (v1, 23 June 2026, submitted to ApJ,
  not yet refereed as far as the page shows). Radial IMF profiles of 37 galaxies to 0.2-1.1 Re. "αIMF=(M/L)/(M/L)Kroupa".
  Table 3: linear fits Y = a (r / 1 kpc) + b, "where r is the deprojected radius in kpc", with Y = log(αIMF); column
  αIMF,r: "the IMF-mismatch measurement within Re/2".
- **B18** = Babyk, McNamara, Nulsen et al. 2018, "X-ray scaling relations of early-type galaxies", arXiv:1803.00020.
  Chandra, 94 ETGs. Table 3 "The best-fit parameters for an isothermal β-model" (beta, r_c kpc, rho_0 in 1e-24 g/cm^3,
  M_g in 1e11 Msun within 5 r_e); Table 1 D_A; Table 2 5 r_e (kpc) and sigma from LEDA. Text: "We present the gas and
  total masses measured within 5 r_e."
- **H06** = Humphrey et al. 2006, arXiv:astro-ph/0601301 (the row's own source): no per-galaxy gas mass or gas-density
  parameters tabulated; text: gas "contributed ∼<1% of the total gravitating matter within 100 kpc". Table 4 gives total
  baryon fractions f_b to R_vir only (not used).

## Per galaxy

### NGC 720 (E5, sigma 235.6 km/s, B18 Table 2 / LEDA)
- IMF: **nothing found** (spectroscopic). Searches "NGC 720" + IMF / stellar population returned only age and Mg2
  studies, no IMF. Graded alpha = 1, flag NONE-FOUND (departure 1).
- Gas: B18 Table 3 row "NGC720 | 0.40 ± 0.01 | 0.65 ± 0.07 | 1.58 ± 0.17 | 112 | 0.54 ± 0.05 | ...", D_A 24.704 Mpc,
  5 r_e = 32 kpc. Flag TABLE. 8 Re_H = 24.8 kpc, inside B18's 5 r_e; whether the X-ray profile itself reaches that radius
  is not stated per galaxy (B18 extrapolated where it did not reach 5 r_e).

### NGC 1407 (E0, sigma 264.9 B18; 292 vD17)
- IMF primary: vD17. Row G: alpha = 3.29 +0.23/-0.25 for "the central 3-pixel aperture of NGC 1407" (Sec. 5.1),
  flag TEXT; quote "α=3.29^{+0.23}_{-0.25} for NGC 1407". This is the innermost bin, as the frozen row-G rule demands
  for a source with only radial bins.
- Row C: own gradient, vD17 Fig. 11 (`imf_ind.png`, first panel), **FIGURE-READ**, reading error +-0.10 per point;
  points at the same radius (circles / squares, the two sides) averaged. R/Re_vD : alpha =
  0.010:2.87, 0.026:2.59, 0.055:2.65, 0.10:2.42, 0.17:2.00, 0.26:1.73, 0.39:1.08, 0.50:1.19, 0.85:1.30, 1.10:0.88, 1.30:1.22.
  Mapping to Humphrey kpc by angle: Re_vD = 1.26' = 75.6 arcsec; at D_H = 26.8 Mpc one Re_vD = 9.823 kpc = 2.23 Re_H.
  The last point (1.30 Re_vD) is 12.8 kpc = 2.9 Re_H; beyond it alpha is held at 1.22 (frozen rule).
- Beside (not graded): vD17 Eq. 1 sample fit "α(R/Re) = max{2.48 − 3.6 (R/Re), 1.10}" and the text "The transition to the
  plateau value of α=1.1 occurs at R=0.4Re" (the generic radius the frozen row C uses; no different generic radius found
  there). Conroy, van Dokkum & Villaume 2017, arXiv:1612.00013 (same data, non-parametric IMF): central IMF heavier than
  Salpeter (abstract: factor of about 2.5 in the lowest mass bin) - ABSTRACT-ONLY, not used.
- Information only (halo-model dependent, never graded): Humphrey's own ups_fit/ups_krou = 0.47. A dynamical gradient
  study (arXiv:2309.15911) reports that "at no radius" is its dynamical profile consistent with vD17's alpha profile
  (as quoted by the search engine snippet; page not read: PROVISIONAL, information only).
- Gas: B18 "NGC1407 | 0.40 ± 0.01 | 0.47 ± 0.05 | 2.21 ± 0.21 | 136 | 0.74 ± 0.11 | ...", D_A 25.179, 5 r_e = 44 kpc.
  TABLE.

### NGC 4125 (E6, sigma 238.2)
- IMF: **nothing found**. Graded alpha = 1, NONE-FOUND.
- Gas: B18 "NGC4125 | 0.33 ± 0.01 | 0.38 ± 0.06 | 1.58 ± 0.16 | 174 | 0.33 ± 0.05 | ...", D_A 19.234, 5 r_e = 32 kpc. TABLE.

### NGC 4261 (E2, sigma 296.4)
- IMF: **nothing found** (not in the M16 41, the vD17 six, the CvD12b 34, or Lagattuta+2017's eight). Graded alpha = 1,
  NONE-FOUND.
- Gas: B18 "NGC4261 | 0.56 ± 0.01 | 0.43 ± 0.01 | 8.48 ± 1.17 | 376 | 0.37 ± 0.04 | ...", D_A 31.236, 5 r_e = 45 kpc. TABLE.

### NGC 4472 (E2, sigma 290 M16; 280.8 B18)
- IMF primary: M21 (most recent; widest radial coverage, 0.85 Re / 4.52 kpc, Table 2). Row G: alpha = 1.14 +- 0.09
  (Table 3, αIMF,r within Re/2), TABLE. Row C: Table 3 log(αIMF) a = -0.045 +- 0.017, b = 0.124 +- 0.023, i.e.
  alpha 1.33 at the centre falling to 0.83 at 4.52 kpc; beyond, held at 0.83 (frozen rule; this is BELOW Kroupa).
  Row verbatim: "NGC 4472 | ... | −0.045±0.017 | 0.124±0.023 | 1.14±0.09 | 0.78±0.01 | 1.40±0.11".
- Beside: M16 Table 1 central Re/8 alpha = 1.49 +0.08/-0.07 (TABLE). M21's αIMF,Ks = 1.40 +- 0.11 is "the corresponding
  predicted values within Re" (a prediction, not used).
- Information only: Humphrey ups_fit/ups_krou = 0.61.
- Gas: B18 "NGC4472 | 0.43 ± 0.01 | 0.32 ± 0.01 | 6.66 ± 0.74 | 243 | 0.74 ± 0.08 | ...", D_A 16.5 (Virgo, starred),
  5 r_e = 36 kpc. TABLE.

### NGC 4649 (E2, sigma 330 M16; 329.1 B18)
- IMF primary: M21. Row G: alpha = 1.68 +- 0.12 (αIMF,r within Re/2), TABLE. Row C: a = -0.055 +- 0.035,
  b = 0.255 +- 0.038 to 2.75 kpc (0.70 Re); alpha 1.80 centre -> 1.27 at 2.75 kpc, held beyond.
  Row verbatim: "NGC 4649 | ... | −0.055±0.035 | 0.255±0.038 | 1.68±0.12 | 0.79±0.04 | 1.38±0.15".
- Beside: M16 Re/8 alpha = 1.54 +0.09/-0.10.
- Information only: Humphrey ups_fit/ups_krou = 0.82.
- Gas: B18 "NGC4649 | 0.49 ± 0.01 | 0.30 ± 0.01 | 12.6 ± 1.41 | 596 | 0.66 ± 0.08 | ...", D_A 16.5, 5 r_e = 41 kpc. TABLE.

### NGC 6482 (E, sigma 269 M16; 316.8 B18)
- IMF primary: M21. Row G: alpha = 2.01 +- 0.22, TABLE. Row C: a = -0.073 +- 0.039, b = 0.381 +- 0.051 to 2.31 kpc
  (0.67 Re); alpha 2.40 centre -> 1.63 at 2.31 kpc, held beyond.
  Row verbatim: "NGC 6482 | ... | −0.073±0.039 | 0.381±0.051 | 2.01±0.22 | 0.87±0.05 | 1.49±0.16".
- Beside: M16 Re/8 alpha = 2.83 +0.42/-0.44.
- Information only: Humphrey ups_fit/ups_krou = 0.70.
- Gas: B18 "NGC6482 | 0.49 ± 0.01 | 1.44 ± 0.07 | 3.96 ± 0.44 | 165 | 2.11 ± 0.37 | ...", D_A 55.091, 5 r_e = 37 kpc. TABLE.

## Conversions (stated here, applied in the script)

- **M21 radius to Humphrey kpc (flag CONVERTED).** M21's r is deprojected kpc at M21's distance, which the fetched text
  does not list. The distance is taken from M21's own Table 2 ratio of range in Re to range in kpc with M16's Re in arcsec
  (assumed the same Re): D_src = Range_kpc / (Range_Re x Re_arcsec / 206265) = 16.51 (NGC 4472), 12.95 (NGC 4649),
  51.76 Mpc (NGC 6482). r_H = r_src x D_H/D_src: factors 0.9145, 1.2047, 1.1360. The NGC 4649 value (12.95 Mpc) is low
  for a Virgo galaxy (16.5 is usual), so the M21 Re for it may differ from M16's; with 16.5 the factor would be 0.945.
  This moves only where NGC 4649's alpha settles to its held outer value (2.6 versus 3.3 kpc).
- **Gas to the Humphrey distance:** r_c x D_H/D_A, rho_0 x (D_H/D_A)^(-1/2), so masses scale as (D_H/D_A)^(5/2).
  M_gas(<r) = 4 pi rho_0 int_0^r (1 + (x/r_c)^2)^(-3 beta/2) x^2 dx. Check (in the script, reported): integrating at
  B18's own distance to B18's 5 r_e must give B18's M_g within its quoted error.
- **No gas galaxy:** none; all seven have a B18 model, so no NO-GAS flag and no upper-bound gas row is needed.

## Count for the NOT EVALUABLE rule

Own spectroscopic measurements: **4 of 7** (NGC 1407 vD17 TEXT + FIGURE-READ; NGC 4472, 4649, 6482 M21 TABLE).
M21 is a 2026 arXiv preprint (not refereed as far as the page shows); counted without it, M16 (refereed, central Re/8
only) still gives the same three galaxies their own measurement, so the count is 4 either way.
NONE-FOUND: NGC 720, 4125, 4261.

## Does the literature report centrally concentrated heavy IMFs?

Yes, in these sources: vD17, "the IMF is bottom-heavy at the center" (alpha about 2.5 at R = 0) and levels off near the
Milky Way value beyond about 0.4 Re; M21, most galaxies have declining alpha with radius but the sample average "remains
more bottom-heavy than Kroupa and approximately Salpeter-like or more bottom-heavy" out to the radii measured (average
1.74 in the Re/4-Re/2 bin) and, paraphrasing its abstract (not verbatim), a fixed Kroupa IMF would underestimate stellar
masses by about 1.5-1.7 times within the radii studied. The two disagree on how fast alpha falls. Not graded; it is why rows G and C exist.
