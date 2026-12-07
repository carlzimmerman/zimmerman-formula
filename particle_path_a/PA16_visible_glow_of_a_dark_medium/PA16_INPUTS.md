PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA16 inputs (fetched after the criteria commit c7a7e0aafb, before any PA16 number)

Fetched by an Opus subagent from the papers (text, figures, tables); each value with its source and location. Figure
reads are marked. "Derived" means computed by the subagent and re-checked by hand here.

## B: coupling bounds, all assuming the ALP is all of the dark matter
- **B1a Todarello et al. 2023** (arXiv:2310.01996), MUSE, combined dwarfs, Fig. 2 "Combined" (coreNFWtides, 95 % C.L.),
  **figure read, ~factor 1.5**: 3.3 eV 6e-13; 3.5 eV 5e-13; 4.0 eV 3.5e-13; 4.5 eV 3e-13; 5.0 eV 3e-13; 5.27 eV 3e-13
  GeV^-1. Coverage 2.65-5.27 eV; **no bound 4.12-4.27 eV** (sodium-laser notch, their section 4). Same group's JCAP
  2024 (arXiv:2307.07403) states "around 1e-12" (section 4); Regis et al. 2021 (arXiv:2009.01310) Leo T only, no number
  read.
- **B1b Grin et al. 2007** (astro-ph/0611502), VIMOS on A2667 / A2390, 4.5-7.7 eV, Table I direct limits on xi:
  7.17e-3 (4.5 eV), 9.00e-3 (5), 5.72e-3 (6), 4.60e-3 (6.5). Their Eq. 3: tau = 6.8e24 xi^-2 m^-5 s; abundance
  Omega h^2 = m / 130 (Eq. 1). Derived (re-checked here): g = sqrt(1.323e25 / 6.8e24) xi m x 1e-10 = 1.395e-10 xi m
  GeV^-1; rescaled to all of the dark matter (Omega h^2 0.12) by sqrt((m / 130) / 0.12): 2.4e-12 (4.5), 3.6e-12 (5),
  3.0e-12 (6), 2.7e-12 (6.5). Todarello Fig. 2 plots the VIMOS line at 2.5-5e-12 for 4.5-5.4 eV (consistent).
- **B2 Porras-Bedmar, Meyer & Horns 2024** (arXiv:2407.10618), cosmic optical background, Fig. 3 (figure read,
  ~factor 2): ~1e-10 GeV^-1 across 3-6.5 eV. Bernal et al. 2022 (arXiv:2203.11236): 8-20 eV, outside the band.
- **B3** Dolan, Hiskens & Volkas 2022 (arXiv:2207.03102), globular clusters: g < 0.47e-10 (abstract); Ayala et al.
  2014 (arXiv:1406.6053) HB stars: g < 0.66e-10 (abstract). CAST does not reach this band.
- Strongest at each m: B1a for 3.30-5.27 eV (B3's 4.7e-11 inside the 4.12-4.27 notch); B1b above 5.27 eV
  (log-linear between its tabulated masses; at 5.27-5.30 the larger of the two neighbours is used).

## K1: lifetime conversion
Porras-Bedmar et al. 2024, Eq. 3: Gamma = 7.56e-26 s^-1 (m / eV)^3 (g / 1e-10 GeV^-1)^2, i.e.
tau = 1.32e25 s (m / eV)^-3 (g / 1e-10)^-2.

## rho: local dark density
de Salas & Widmark 2021 (arXiv:2012.11477), abstract: **0.4-0.6 GeV/cm^3** from local analyses (used, both ends).
Beside it, Read 2014 (arXiv:1404.1938) section 6: 0.2-0.56. R0 = 8.2 kpc (Bland-Hawthorn & Gerhard 2016, from memory,
stated).

## The eye
- **E1** Blackwell 1946 (JOSA 36, 624), Table 4, as quoted by Crumey 2014 (arXiv:1405.4209) section 2: zero
  background, 121 arcmin disc, threshold **3.8e-6 cd/m^2** (photopic calibration; Crumey's scotopic/photopic factor
  1.2-1.4, applied generously: threshold / 1.4 = 2.7e-6).
- **E2** Crumey 2014 section 1: darkest skies ~22 mag/arcsec^2 = 1.71e-4 cd/m^2; large-target contrast from his fit
  to Blackwell (Eqs. 47-49), C = k1 B^(-1/4) + k2, k1 7.633e-3, k2 -7.174e-3 (derived: **C = 0.060** at 22.0): threshold
  0.060 x 1.71e-4 = **1.03e-5 cd/m^2**.
- CIE scotopic V'(lambda) (CIE 018:2019 Table 2 = CIE 1951): 380 5.89e-4; 400 9.29e-3; 420 0.0966; 450 0.455;
  480 0.793; 507 1.000; 530 0.811; 550 0.481; 580 0.1212; 600 0.03315; 650 6.77e-4; 700 1.78e-5; 750 7.6e-7.
  K_sc = 1700 lm/W (Crumey 2014 section 1).
