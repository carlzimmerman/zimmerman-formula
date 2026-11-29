# QSG1: A2744-QSO1 raw-data pin and LCDM stronghold audit. FROZEN CRITERIA

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

Written 2026-11-19 (EST) before any new paper's numbers were read in this lane. Literature lane; web allowed.
No downloads of data products. No new fits. Arithmetic only (Salpeter growth, cosmic time).

## Not blind: what was known before this file
- From the record (read first, not redone): L324 (QSO1 at z 7.0451, published masses 10^6.75 to 10^7.7 by
  method); L327 / L329 cube refit (PSF 0.190 arcsec; M sin^2 i spans about 1 dex with the PSF; narrow line
  unresolved; no resolved velocity gradient, 7.3 +- 12.7 km/s across 0.2 arcsec; the published dynamical mass
  not robustly recoverable from the public data); the record's metallicity note Z < 0.005 Zsun (Maiolino+25,
  arXiv 2505.22567); EB1 / EB1b (Salpeter time 50.1 Myr at eps 0.1; under the record's web rule R1 nothing
  collapses in time); PB4 (only QSO1-as-primordial-seed survives as a relocation).
- From memory, not used as numbers: that QSO1 has a virial mass near 4e7 Msun (Furtak+24), that electron
  scattering has been proposed to lower LRD masses (Rusakov+25), that UHZ1 and GHZ9 are X-ray holes at z ~10,
  that GN-z11 has a claimed AGN of ~1e6 Msun, that LRD densities are ~1e-5 to 1e-4 cMpc^-3 at z 5-7.
  Any of these that enter RESULT.md must be page-read and given a source, or carry the flag FROM MEMORY.

## Questions
- Q1. QSO1 raw numbers: z; magnification; BH mass by every published method with errors (broad Halpha /
  Hbeta virial; direct dynamical, arXiv 2508.21748, published version; any 2026 re-analysis); host stellar
  mass and dynamical-mass limits with the radii they apply to; gas metallicity; L_bol; Eddington ratio. The
  record's refit finding sits beside the published dynamical mass.
- Q2. Other weighed holes at z >= 7 (UHZ1, GHZ9, GN-z11, CAPERS-LRD-z9, any other found): mass, method, error.
  Number density of LRDs / broad-line AGN for z 4-9 (cMpc^-3, integrated above the survey limit).
- Q3. The mass scale: electron-scattering broadening (Rusakov+25 and replies), black-hole-star models, any paper
  that puts LRD masses 1-2 dex lower. Does QSO1's dynamical constraint rule that out?
- Q4. LCDM's accounts of QSO1 and LRDs: seeding (light Pop III, heavy direct collapse, primordial) and
  accretion (Eddington, super-Eddington, duty cycle) needed; whether LCDM simulations with standard seeding
  reproduce LRD abundance at z 5-8 and 1e7-1e8 Msun holes at z >= 7; LRD clustering / halo-mass measurements.
- Q5. The November 2026 primordial-black-hole study on QSO1 (De Luca et al., Johns Hopkins): arXiv id, what it
  concludes, what it needs. Any 2026 paper arguing QSO1 needs a heavy seed.

## What counts as an answer
- A number counts only with: arXiv id and version (or journal DOI), and the exact place (section, table,
  figure or equation). Every web number is PROVISIONAL. A number not page-read in this lane carries FROM MEMORY.
- A search that finds nothing is an answer: write NOT FOUND with the queries tried.
- A summariser's paraphrase of a page is provisional; where a number is load-bearing for part (b), it is
  checked on a second read (abstract plus body, or two versions) or flagged SINGLE READ.

## Frozen arithmetic for part (b)
- Growth: M(t) = M_seed exp[(t - t_seed) / t_g], t_g = t_Edd eps / (1 - eps) / (lambda f_duty),
  t_Edd = sigma_T c / (4 pi G m_p) = 450.7 Myr (the record's EB1 value; recomputed here in SI as a check).
- Cases: eps 0.1, lambda 1: duty 1 (t_g 50.1 Myr) and duty 0.5 (t_g 100.2 Myr).
- Cosmic time t(z): flat LCDM, Planck 2018 (H0 67.4, Om 0.315, radiation included). The record's B2 background
  gave t(7.0451) = 771 Myr (EB1); both are reported. This is a background clock, the same for both sides.
- For each QSO1 mass reading M (central and lowest defensible): (i) the seed mass required if the seed forms at
  z_seed = 30, 25, 20, 15, 10; (ii) the latest seed redshift for M_seed = 1e2 (light), 1e4, 1e5 (heavy), 1e6.
- "Lowest defensible mass" per method = the published central value minus its published 1 sigma (in dex), or the
  published lower limit if that is lower. A method with no QSO1-specific number gets none (no transfer from
  other objects).
- Abundance a theory must reach: the published LRD / broad-line AGN number density at the z bin that contains
  7.04 (or the nearest bin), integrated above that survey's limit, quoted with its limit.

## Stronghold grading words (part c), fixed now
Step 1. What the raw data require (a statement, numbers from part b).
Step 2. Is LCDM's distinctive claim (a dark halo around the hole; standard seeds) TESTED there?
- TESTED: a published measurement on QSO1 or on LRDs (dynamics, lensing, clustering) has the power to tell
  "halo of the LCDM-predicted mass present" from "no halo", and was compared to the LCDM prediction.
- PARTLY: a measurement bears on it but lacks the power, or its halo mass is itself read through an LCDM model
  (e.g. clustering converted to halo mass with an LCDM bias function), or only an upper limit on extended mass.
- ASSUMED: the halo or the seed is an input of the account, with no measurement that constrains it.
Step 3. What LCDM needs beyond its standard model, each item tagged:
- FIT: a free number tuned to match these data (seed mass, Eddington ratio, duty cycle, seed abundance, etc.).
- ASSUMPTION: a physical premise neither fitted nor measured here (e.g. direct collapse occurs; super-Eddington
  phases are sustained).
- PREDICTION: a number fixed before the data from the standard model, then confronted with the data.
Same rules for both sides: a number fitted to data is a FIT on either side. Never say the data favour the
framework. The framework's own standing on QSO1 is copied from the record (L324-L329, EB1b, PB4), not re-graded.

## Deliverables
RESULT.md (header "kappa = 1/2 FITTED; not theory closed. Adopts nothing."; under ~120 lines); qsg1_numbers.json;
SEAL.md (sha256 of this file and the time). Changes after the seal go in AMENDMENT_A1.md etc., disclosed.
