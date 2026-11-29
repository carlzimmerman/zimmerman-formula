kappa = 1/2 FITTED; not theory closed. Adopts nothing.

# QSG1: A2744-QSO1 raw-data pin and LCDM stronghold audit (2026-11-19)

Literature lane. Criteria sealed first (SEAL.md, sha256 51172ee4...). Amendment A1 adds one NFW sum, disclosed.
Every web number is PROVISIONAL, page-read once on 2026-11-19 from the arXiv id, version and place given.

## (a) Raw numbers

| quantity | value | method | source (place) |
|---|---|---|---|
| z | 7.0451 +- 0.0005 | spectroscopic | 2308.05735v2 abstract |
| magnification | 6.2 (shear 3.52); 5.8-6.15 | lens models | 2508.21748 Nature, Methods; 2505.22567v6 S2 |
| log M_BH | 7.7 +- 0.3 (i 52 +- 2 deg) | dynamical, MOKA3D | 2508.21748, Nature 653 1017, main text, ED Table 1 |
| log M_BH | > 6.75 +- 0.15 | 1-D rotation curve, bins at 100 and 150 pc, i free | same, main text |
| log M_BH | 6.70-7.2 (lower limit); 6.9-7.2 corrected for i | spectroastrometry, r 12.5 +- 4.7 pc | same, main text, Methods |
| M_BH | 4 (+2/-1) e7 | virial, broad Hbeta | 2308.05735v2 abstract |
| log M_BH | 7.59 +- 0.3 (Halpha); 7.2 +- 0.3 (Hbeta) | virial | 2501.13082v2 S5.1 |
| log M_BH | 7.2 (v2; v1 said 6.3-6.7) | virial Halpha with absorber | 2503.11752v2 abstract |
| electron-scattering mass | "nearly 2 dex" below dynamics; no number | ES line model fit to QSO1 | 2508.21748 main text, Fig 3 |
| RECORD refit, log M sin^2 i | 5.88 / 6.47 / 6.84 (PSF free / >= 0.16 / 0.185"); PSF 0.190"; narrow line unresolved; gradient 7.3 +- 12.7 km/s | independent fit of public cube | record L327/L329 |
| M_* host; M_BH / M_* | < 2e7 Msun (n = 1 disc; radius not in main text); ratio > 2 | dynamical | 2508.21748 main text, abstract |
| M_dyn host | < 4.4e8 (R_e < 30 pc); < 5.5e7 to 2e8 other cases | narrow-line width | 2501.13082v2 S5.2 |
| M_BH / M_dyn | 0.15-1.2 | narrow sigma 22 (+6/-5) km/s | 2503.11752v2 abstract |
| extended mass | NFW / Plummer / NSC collapse to a point; "sub-dominant" < 200 pc | dynamical | 2508.21748 Methods |
| metallicity | log Z/Zsun = -2.32 (+0.09/-0.12), R < 150 pc; < -2.41 at 150-300 pc | [OIII]/Hbeta narrow | 2505.22567v6 S4, Table 2 |
| L_bol (erg/s) | 1.1e45; 2.6e44 (Hbeta) to 1.2e45 (5100 A) | scalings | 2308.05735v2; 2501.13082v2 S5.1 |
| L/L_Edd | 0.3; 0.05-0.24; 0.09; 0.02 (or 0.01) | scalings | 2308.05735v2; 2501.13082v2; 2503.11752v2; 2508.21748 |
| GN-z11 | z 10.6; log M 6.2 +- 0.3; ~5x Eddington | virial | 2305.12492v2 abstract |
| UHZ1 | z 10.073; M 1e7-1e8 | X-ray, Eddington ASSUMED | 2308.02750v3; 2305.15458v2 |
| GHZ9 | z ~10; M 8.0 (+3.7/-3.2) e7 | Eddington ASSUMED | 2403.14745v1 abstract |
| CAPERS-LRD-z9 | z 9.288; log M 7.58 +- 0.15 (range 6.65-8.50) | virial Hbeta | 2505.04609v4 abstract |
| CEERS_1019 | z 8.679; log M 6.95 +- 0.37 | virial Hbeta | 2303.08918v2 abstract |
| UNCOVER-20466 | z 8.50; log M 8.17 +- 0.42 | virial Hbeta | 2308.11610v4 abstract |
| LRD density z 6.5-8.5 | 7.5e-5 (M_UV < -16.5); 2.1e-5 (< -18.5) | photometric LRDs | 2404.03576v3 Table 4, summed here |
| LRD density z 6.5-8.5 | 5.1e-5 (< -16.5); 1.3e-5 (< -18.5) | photometric LRDs | 2401.09981v4 Table 2, summed here |
| LRD density z 4.5-6.5 | 8.5e-5 / 8.3e-5 (< -16.5) | same two papers | as above |
| broad-line density z 4.2-5.5 | ~1e-5 (M_UV -21 to -18) | spectroscopic Halpha | 2306.05448v3 abstract |
| LRD halo mass | <~10^10.1 at z 7.5; 10^11.3 at z 3.5 | clustering, N 98 | 2606.02773v3 abstract |

Units: masses Msun; densities cMpc^-3. 63-81 % of the RUBIES LRD subset show broad lines (2404.03576v3 S4.5).
At z >= 7, QSO1 is the only hole with a dynamical mass. Every other one is virial or assumes Eddington.

## (b) What the raw data require (arithmetic in qsg1_arith.py; t_Edd 450.5 Myr in SI; t(7.0451) 752.2 Myr, Planck 2018)

1. Lowest defensible QSO1 mass, by method: dynamical 10^7.4 (MOKA3D minus 1 sigma); 1-D lower limit 10^6.6;
   spectroastrometric 10^6.70; virial 10^6.9 to 10^7.5. The record's refit cannot recover the dynamical mass from
   public data: at the measured PSF M sin^2 i is 10^6.84 (10^7.05 at i = 52 deg), and the narrow line is unresolved.
2. Eddington, eps 0.1, duty 1 (t_g 50 Myr): 10^7.7 needs a seed of 110 Msun at z 30, 520 at z 20, 1.8e5 at z 10.
   A 1e2 seed must exist by z 30.7; a 1e5 seed by z 10.5. Timing alone does not force a heavy seed.
3. Duty 0.5 (t_g 100 Myr): 10^7.7 needs 7.3e4 at z 30, 1.6e5 at z 20, 3e6 at z 10. Seeds of 1e2 and 1e4 cannot make
   it. For the lowest published mass (10^6.6): 5.8e3 at z 30, 1.3e4 at z 20, 2.4e5 at z 10.
4. QSO1 now accretes at 0.01-0.3 Eddington. Held at 0.3 from z 20, it needs a 1.6e6 seed; at 0.09, 1.8e7; at 0.02,
   4e7 (extra lines, not frozen). So growth was faster in the past, or the seed was heavy.
5. The host is the harder pin: M_BH / M_* > 2 and Z ~ 0.005 Zsun within 150 pc. About 5e7 Msun of gas went into the
   hole while forming < 2e7 Msun of stars and almost no metals.
6. Abundance a theory must reach at z 6.5-8.5: about 5e-5 to 7.5e-5 cMpc^-3 above M_UV -16.5, or 1.3e-5 to 2.1e-5
   above the completeness limit (-18.5). Most of these are broad-line AGN in the spectroscopic subset.

## (c) LCDM stronghold grade

Step 1. Raw data require: a 10^6.6-10^7.7 hole at z 7.04 with almost no stars or metals around it, and LRDs at
~1e-5 to 1e-4 cMpc^-3 at z 5-8. Only QSO1's mass is dynamical, and the record's refit finds it systematics-limited.

Step 2. Is LCDM's distinctive claim tested there?
- Halo around QSO1: **PARTLY**. The published dynamics bound extended mass at < 200 pc. A1's NFW sums (z 7.04):
  a 10^10 halo puts 3.5e7 / 6.0e7 / 1.0e8 Msun inside 200 pc for c 3 / 5 / 8; a 10^9.5 halo 2.3e7-6.4e7; 10^11
  7.8e7-2.5e8 (BH 5e7). So the bound would bite on halos >~10^10.5 at c 3, 10^10 at c 5, 10^9.5 at c 8, but LCDM's halo mass for
  QSO1 is neither predicted nor measured, the paper never compared to one, and the record finds the public cube has
  no power to separate any extended mass from Kepler.
- LRD halos: **PARTLY**. Clustering gives halo masses only through LCDM bias functions, and results disagree
  (<~10^10.1 at z 7.5 for 98 LRDs; 10^12 for one z 7.3 LRD; neighbourhoods less dense than galaxies').
- Standard seeds: **TESTED**, and they fall short. Standard-seed runs miss the abundance (ASTRID 3.7e-7 vs ~1e-4;
  CAT Eddington-limited >= 1 dex short). QSO1-specific models fail on Z or M_BH / M_* (2505.22567v6 S6).

Step 3. What LCDM needs beyond its standard model to pass:
- Heavy seed 1e5-1e6 Msun (direct collapse): ASSUMPTION; QSO1 shows no nearby UV source, and direct-collapse
  growth caps M_BH / M_dyn near 0.1, more than 1 dex below QSO1 (2508.21748 main text).
- Seed mass and seeding threshold in simulations (BRAHMA 1.5e5 in ~1e8 halos): FIT.
- Episodic super-Eddington growth (bursts 0.5-3 Myr, duty 1-4 %, CAT): FIT (burst rules tuned) on an ASSUMPTION.
- Dense gas cocoon plus overmassive holes (M_BH / M_* ~0.1) to match LRD counts: ASSUMPTION + FIT.
- Low fragmentation, pristine inflow to keep Z ~ 0.005 Zsun: FIT (f_frag <~ 1e-2 in De Luca et al.) / ASSUMPTION.
- Primordial seed: ASSUMPTION (a spike in the primordial spectrum at k ~1e3 cMpc^-1, beyond near-scale-invariant).
- Standard-seed model counts, fixed before being confronted with LRDs: PREDICTION, missed (ASTRID ~2.5 dex, CAT
  Eddington-limited >= 1 dex; quasar-LF extrapolation 2-3 dex low, 2404.03576v3 S4.3).
**Stronghold word: NOT A STRONGHOLD.** The halo claim is at most PARTLY tested here; every passing account adds
FIT or ASSUMPTION items beyond the standard model; the standard-seed prediction missed.

## Q3: the mass scale
- Rusakov+ (2503.16595v4; Nature 649, 574): electron scattering puts LRD masses at 1e5-1e7, about 2 dex lower.
  QSO1 is not named in the abstract. Sun+ (2609.09274v1) find typical LRD engines at 1e4-1e5 Msun (QSO1 not in
  sample). Curtis+ (2609.09265v2): quasi-star envelopes 700-15000 Msun.
- Does QSO1's dynamics rule out 1-2 dex lower? On the published analysis, yes: the 1-D lower limit 10^6.75 +- 0.15
  sits about 2 dex above the scattering mass. On the record's refit of the public cube, not robustly: M sin^2 i
  spans 10^5.88-10^6.84 with the PSF. One dex lower is not excluded by public data; two dex is marginal.

## Q5: the November 2026 primordial-black-hole papers
- De Luca, Del Grosso, Franciolini, Kritos, Berti, D'Orazio, Silk, arXiv 2512.19666 (v1 2025-12-22; v2 2026-06-12
  = PRL, DOI 10.1103/6y1w-87pd). Direct formation of 1e4-1e11 Msun PBHs is excluded by CMB mu-distortion (Gaussian).
  Mergers need ~1e4 seeds of 1e3 per halo and f_PBH ~1e-4, too rare. Accretion from a ~1e3 seed at z ~1000 can
  match QSO1's mass, M_BH / M_* and Z, with Bondi efficiency free (1e-3 to 1) and f_frag <~ 1e-2.
- Zhang, Liu, Bromm, Kuhnel, 2512.14066v2 (ApJL): a 5e7 PBH placed at z ~3400 grows only to 6e7 by z 7 (mean
  0.008 Eddington); f_PBH <~ 3.2e-7 for the LRD population. The hole is born at its mass.
- Juodzbalis+26 says only heavy seeds (direct collapse or primordial) can account for QSO1. Maiolino+26 says
  direct-collapse and super-Eddington models struggle and PBH models may fit. No 2026 paper was found that makes
  QSO1 from a standard light seed.

## Same rules, the framework's side (copied from the record, not re-graded)
- L324: QSO1 is UNDECIDED for the framework. Its phantom fraction is sub-dominant at 10^7.7 and fails at 10^6.9.
- EB1b: under the record's web rule R1, nothing collapses in time; QSO1's gate is NO everywhere.
- PB4: the one route left is a ~1e7 Msun primordial seed, which relocates the mass to initial conditions.
  De Luca et al. exclude direct formation of such PBHs by mu-distortion under Gaussian statistics. Record lanes
  should check PB2's window against that argument. Flag only, not a re-grade.
- So neither side earns credit here. LCDM's accounts pass only with FIT and ASSUMPTION items, and the framework has
  no working route yet. Nothing here favours the framework.

## Could not confirm
- The PRL issue date and the Johns Hopkins press-release date. GHZ9's spectroscopic z (10.145 is FROM MEMORY).
- The radius behind M_* < 2e7 (Suppl. 1.7 not read). Furtak+24's magnification. No QSO1-specific number from the
  electron-scattering papers.
- LRD density at z 8.5-9.5: NOT FOUND (single objects only). Brazzini+ 2507.08929 and 2512.03130 were read only as
  search snippets. Jeon+25 direct-collapse mass function ("~2 dex below") is second-hand via 2505.22567v6 S6.
- Halo masses at 1e7-1e8 BH counts at z >= 7 in simulations: not reported in 2512.13957v2.
