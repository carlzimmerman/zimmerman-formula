# P4R1 inputs and data survey (2026-12-08)

The searches used public web search only, with no personal data in any query. Each source below has a reading level.
- **PAL1-read:** taken from PAL1's literature note. That note is in the coordinating session's shared notes, and its numbers are
  pinned in PAL1_INPUTS.md.
- **SEARCH:** seen only in a search-result summary. Not read.

## Pal 4 kinematics: is there anything beyond Frank et al. 2012?
- **Frank et al. 2012**, MNRAS 423, 2917, arXiv:1205.2693 (PAL1-read).
  - 24 stars observed with Keck/HIRES. With Star 12 excluded, 23 stars give 0.87 +- 0.18 km/s.
  - **Star 12 is kept in this lane's D-24 cell.** Its two epochs differ by 4.51 km/s, and with it the dispersion is
    1.15 +- 0.20 km/s.
  - Frank's dispersion is not binary-corrected.
- **Baumgardt catalogue v4** (veldis / appendix pal4.txt; PAL1-read).
  - 0.88 (+0.20/-0.17) km/s from N = 23. These are the same HIRES spectra, re-reduced.
  - PAL1 recomputed the dispersion from the appendix: all 24 stars give 1.154 km/s, which matches Frank's 1.15.
  - Each star has a P_single flag. Star 12 has P_single = 0.000.
- **No newer radial velocities.** Three web searches on 2026-12-08 found no Pal 4 radial-velocity paper after 2012. PAL1's
  two searches agree. There is no public multi-epoch campaign beyond Frank's repeat epochs.
- **Gaia proper-motion dispersion.** At 101 kpc, 0.88 km/s corresponds to about 1.8 micro-arcsec/yr. Pal 4's members are
  fainter than G ~ 17.5. Gaia cannot resolve this internal dispersion, so no data exists.

## Pal 4's mass function and segregation
- **Frank 2012** (PAL1-read):
  - Global slope 1.4 +- 0.25 over 0.55-0.85 Msun (dN/dm ~ m^-alpha). Kroupa's slope is 2.3.
  - The slope is alpha <~ 1 inside 1.3 r_h and >~ 2.3 outside 1.7 r_h, which is primordial segregation.
  - Total mass from star counts is 29,800 Msun, including white dwarfs. With a declining mass function it is 20,100 Msun.
- **Baumgardt catalogue:**
  - Mass-function slope -0.34 +- 0.27 over 0.59-0.82 Msun, in the convention dN/dm ~ m^alpha.
  - Dynamical mass 1.53e4 Msun, M/L 0.81. This M/L is a Newtonian N-body fit, so it is NOT used as a prior here (circular).
- **Zonoozi et al. 2014**, MNRAS 440, 3172, arXiv:1404.5969 (SEARCH / PAL1 abstract).
  - Newtonian direct N-body models.
  - Only a flattened IMF plus primordial segregation matches the present-day mass function. The model dispersion is about
    0.8 km/s.
- **Zonoozi et al. 2017**, "Direct N-body simulations of globular clusters III. Palomar 4 on an eccentric orbit",
  arXiv:1701.06168 (SEARCH). Primordial segregation is still needed. No MOND.
- **Haghi, Baumgardt & Kroupa 2011**, A&A 527, A33, arXiv:1101.1952 (PAL1-read).
  - MOND N-body runs with the external-field effect.
  - Pal 4 at M/L 2: sigma_MOND 2.30 km/s, sigma_N 1.10 km/s.
  - They estimate about 35 stars are needed for a KS rejection.
- **Haghi et al. 2009**, arXiv:0902.1846 (PAL1-read). Pal 14 is modelled. Pal 4 is not modelled numerically.

## Binary population (for the f_b levels and the R10 period distribution)
- **Duquennoy & Mayor 1991**, A&A 248, 485 (the record's CFG334): log P normal, mean 4.8, sd 2.3 (P in days).
- **Raghavan et al. 2010**, ApJS 190, 1, arXiv:1007.0414: log P normal, mean 5.03, sd 2.28 (P in days), solar-type field
  stars. This is the lane's R10 level.
  - q, e and the orbital cuts are kept as in CFG334.
- **Milone et al. 2012**, A&A 540, A16, arXiv:1111.0552.
  - Measured binary fractions in 59 globular clusters. Low-density clusters reach total fractions of about 0.5. Every cluster
    measured has a fraction above zero.
- **Moe, Kratter & Badenes 2019**, ApJ 875, 61, arXiv:1808.02116. The close-binary fraction rises toward low metallicity
  ([Fe/H] ~ -1.4 for Pal 4). This supports keeping f_b 0.5 as a justified level.

## Search-result links (2026-12-08)
- https://arxiv.org/abs/1205.2693
- https://arxiv.org/pdf/1404.5969
- https://arxiv.org/pdf/1701.06168
- https://arxiv.org/pdf/1111.1689 (Pal 14 Monte Carlo binaries; context only)
