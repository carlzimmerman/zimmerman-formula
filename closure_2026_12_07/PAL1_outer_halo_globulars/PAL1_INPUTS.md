# PAL1 INPUTS (frozen with PAL1_CRITERIA.md, before any number of the lane)

Machine-readable copy: `pal1_inputs.json`. Everything below is public. Reading levels: FULL TEXT = the arXiv preprint
read through its ar5iv HTML rendering by a page-reading tool answering targeted questions (not a line-by-line read;
PROVISIONAL until spot-checked against the PDF); ABSTRACT = abstract page only. Numbers read only off figures were not
available and are not used.

## A. Primary data (on disk before this lane)

`real_research/data/globular_clusters/baumgardt_gc_veldisp_profiles.tsv` (Baumgardt database v4; re-reduced archival
UVES / HIRES spectra, Baumgardt 2017, Baumgardt & Hilker 2018): Pal 4 0.88 +0.20/-0.17 (N 23, <r> 26.7"); Pal 14
0.71 +0.18/-0.14 (N 16, <r> 77.1"); NGC 2419 three bins, CFG332's interpolation at r_h,l 4.77 +- 0.48 (N 62). L_V,
r_h,l from CFG332 (`cfg332_globulars_results.json`), as D10.

Why Pal 14's catalogue value differs from Jordi's 0.38 (the literature reader's own recomputation from the database's
public per-star appendix, not a published statement; information): the catalogue keeps Jordi's "Star 15" (its Gaia
proper motion supports membership) and drops a different star that is RV-variable between two epochs (a binary
candidate); with the re-reduced velocities Jordi's own 16-star set gives 0.50 (+0.13/-0.10). For Pal 4, dropping
Frank's Star 12 (two-epoch RV variable) reproduces 0.871 (+0.20/-0.16) from the appendix, matching both.

## B. Data control D-P (each cluster's original paper)

| cluster | sigma | N | source | level |
|---|---|---|---|---|
| Pal 4 | 0.87 +- 0.18 | 23 | Frank et al. 2012, MNRAS 423, 2917 (arXiv:1205.2693), Sect. 3 / 5.1, Star 12 excluded | FULL TEXT |
| Pal 14 | 0.38 +- 0.12 | 16 | Jordi et al. 2009, AJ 137, 4586 (arXiv:0903.4448), abstract and Sect. 3.2, Star 15 excluded (0.64 +- 0.15 with it) | FULL TEXT |
| NGC 2419 (control) | 4.14 +- 0.48 | 39 | Baumgardt et al. 2009, MNRAS 396, 2051 (arXiv:0904.3329), global value; placed at R = r_h,l | FULL TEXT |

Neither paper corrects for binaries; the lane's binary model (CFG334) is applied to every dataset alike. RV radius
for D-P: the same R_bin as D-B (the samples largely overlap).

## C. Star-count masses (prior P0)

| cluster | M (Msun) | adopted 1-sigma | basis | level |
|---|---|---|---|---|
| Pal 4 | 29,800 | 9,700 | Frank 2012 Sect. 4.5: M_phot 29,800 +- 800 (formal: counts to 0.01 Msun, alpha 1.3 / 0.3 segments, white dwarfs 8,900 included, neutron stars assumed lost); declining-MF alternative 20,100 +- 600; adopted error = the difference | FULL TEXT |
| Pal 14 | 12,040 | 6,180 | Jordi 2009 Sect. 4.5: 6,020 +- 500 within r_h (alpha 1.3 below 0.5 Msun) doubled; declining MF 2,930 within r_h -> 5,860; adopted error = the difference; whether remnants are included is UNCLEAR | FULL TEXT |
| NGC 2419 | none | | only dynamical masses published; P0 not applied | |

## D. Orbits

`data/baumgardt_orbits_table.txt`, the database's public orbit table (fetched 2026-12-07; sha256
c95a085586e11e29a655a69fb9c31116072f774209ce561c11c92de1ede4bda3). Columns used: RA, Dec, R_sun +- err, RV +- err,
Gaia EDR3 proper motions +- err and their correlation (Vasiliev & Baumgardt 2021, NOT read at full text). The
catalogue's own R_peri (Irrgang et al. 2013 Newtonian potential: Pal 4 69.8 +- 32.5, Pal 14 3.75 +- 0.92, NGC 2419
13.27 +- 1.49 kpc; apocentres of Pal 4 and Pal 14 at the table's 500 kpc cap) is information only; PAL1 integrates
its own orbits in the law field.

## E. Prior literature read (what each found; none sets a PAL1 word)

- Baumgardt, Grebel & Kroupa 2005, MNRAS 359, L1 (astro-ph/0501272), FULL TEXT: M/L 2 analytic predictions, Pal 14
  Newton 0.50 / MOND 1.27, Pal 4 1.09 / 2.40 km/s.
- Haghi, Baumgardt & Kroupa 2009 (arXiv:0902.1846), FULL TEXT: N-body MOND with a constant external field;
  mu = x/(1+x) gives up to ~20 % higher sigma than x/sqrt(1+x^2) near a0. Pal 14 values on figures only.
- Haghi, Baumgardt & Kroupa 2011, A&A 527, A33 (arXiv:1101.1952), FULL TEXT: Pal 4 MOND 2.30 / Newton 1.10 at 42,600
  Msun (M/L 2), circular orbits, a_e = sqrt(G M_MW a0)/R with M_MW 1.2e11.
- Jordi et al. 2009, FULL TEXT: sigma 0.38 +- 0.12; MF alpha 1.27 +- 0.44 (flat); "very strong indicator against MOND"
  caveated by mass loss and orbit.
- Gentile, Famaey, Angus & Kroupa 2010, A&A 509, A97 (arXiv:0911.4485), FULL TEXT: KS test excludes MOND only at
  64-73 %; ~80 / ~30 stars needed.
- Küpper & Kroupa 2010, ApJ 716, 776 (arXiv:1005.0384), ABSTRACT: 0.38 needs binary fraction < 0.1; Pal 14
  "kinematically frigid"; mass segregation would raise sigma.
- Sollima et al. 2011, ApJ 726, 47 (arXiv:1010.6303), ABSTRACT: Pal 14 has degree-long S-shaped tidal tails.
- Sollima et al. 2012 (arXiv:1111.1689), FULL TEXT: Pal 14 ML refit 0.39 / 0.66 (without / with Star 15); Newton
  consistent for f_b < 30-40 %; MOND (EFE 0.16-0.32 a0) only at M/L 0.75.
- Beccari et al. 2011, ApJL 737, L3, ABSTRACT: Pal 14's blue stragglers not segregated.
- Zonoozi et al. 2011 (Pal 14) and 2014 (Pal 4), ABSTRACT: Newtonian N-body; flat MFs need flattened IMF plus
  primordial segregation.
- Frank et al. 2012, FULL TEXT: sigma 0.87 +- 0.18 (23); M_phot 29,800; MF alpha 1.4 +- 0.25 with alpha <~ 1 inside
  ~1.3 r_h and >~ 2.3 outside ~1.7 r_h (segregation, read as primordial); segregation may bias sigma up ~10-20 %;
  KS P(Newton) 0.87, P(MOND) 0.19; "may be close to its apogalacticon".
- Ibata et al. 2011a, ApJ 738, 186 (arXiv:1106.4909), FULL TEXT (first half): NGC 2419 strongly radially anisotropic
  outside the core; MOND (mu = x/(1+x), EFE in boundary conditions) disfavoured by 350-1e4 in likelihood. Ibata et al.
  2011b (arXiv:1110.3892), FULL TEXT: best stable MOND polytrope 1/5035. Sanders 2012a (arXiv:1107.4953), FULL TEXT,
  and 2012b (arXiv:1111.4334), ABSTRACT: anisotropic MOND polytropes fit by eye. Sollima & Nipoti 2010, Derakhshani
  2014: ABSTRACT. These bear on NGC 2419's anisotropy, which this lane's isotropic Jeans control does not model: its
  word is a CONTROL only.
- Sollima et al. 2023 (arXiv:2307.09514), FULL TEXT Table 1: QUMOND with EFE on 18 inner GCs; these three not included.
- No 2013-2026 paper with new radial velocities for Pal 4 or Pal 14 was found; Jordi & Grebel 2010 not read.
