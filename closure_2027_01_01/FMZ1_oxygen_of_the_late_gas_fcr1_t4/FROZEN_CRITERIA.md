# FMZ1: is the gas of the slow gas-rich ultra-diffuse galaxies poorer in oxygen? FCR1's sealed test T4

2 January 2027. Committed alone, before any metallicity is gathered for the lane and before its program is written. **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L\* are FITTED. Footings never pooled: alt a0 = 1.1312e-10 m/s^2, canonical 9.3603e-11. Cold dark energy, never a particle.

## The prediction, as sealed in FCR1 (used unchanged)

From [FCR1's page](../FCR1_charge_bound_at_first_collapse/FROZEN_CRITERIA.md), T4, word for word:

> **T4, sealed prediction, no data on disk.** If reading T2 is right, the gas of the gas-rich ultra-diffuse galaxies joined late without charge, from gas that had not been through stars: their gas metallicity lies **below** that of SPARC dwarfs (or the mass-metallicity relation of star-forming dwarfs) at the same star mass, by at least 0.2 dex in 12 + log(O/H) in the median. A median on or above the relation refutes reading T2.

This lane adds only the counts, the reference and the checks needed to grade it.

## Not blind, said now

- The search of 1 January found no oxygen measured for any of these galaxies.
- [HOX1](../HOX1_oxygen_in_the_gas_rich_diffuse_galaxies/RESULT.md) (pushed 2 January) has already read a stacked spectrum of 27 light-picked diffuse galaxies (Rong and others 2020) and UGC 2162, and put them +0.06 / -0.04 and +0.39 / +0.29 dex from ordinary dwarfs. Those galaxies are **not** in this lane's samples. They are shown here, not voted.
- Nothing else is known to the writer about the oxygen of the samples below.

## Samples

- **S15**: the 15 resolved galaxies of HRC1, `closure_2026_12_07/HRC1_hud_resolved_curves/hrc1_inputs.csv` as on disk. Their star masses are that file's `logMstar`.
- **S143**: the 143 of HBM4's loader, `_external_data/hbm4/package/A.csv` (99, with positions) and `C.csv` (44, without positions in the file; positions are taken from the ALFALFA catalogue by AGC number). Star masses are the loader's own (`Ms`).
- A galaxy in both counts once, with its S15 star mass.
- The vote is on S15 and S143 together (**the pool**). S15 alone is shown.

## What counts as a measurement

1. **Literature**: gas-phase 12 + log(O/H) as printed, from HII regions or from the galaxy's integrated emission lines, with its calibration named. Where a paper gives line fluxes, the lane works out the oxygen itself with the calibrations below and uses that (the printed value is shown beside it).
2. **Public spectra**: SDSS DR17 (the MPA-JHU line table, or the lane's own fit of the spectrum), MaNGA, DESI DR1 (its line catalogue, or the lane's own fit), LAMOST. A fibre counts if its centre lies within 0.5 times the galaxy's optical radius of the galaxy (3 arcsec where no radius is at hand) and its redshift lies within 300 km/s of the HI speed. Several fibres on one galaxy: the median of their oxygen, one value per galaxy.
3. Lines needed, signal-to-noise at least 3 in each: Halpha and [NII]6584 for N2; Hbeta, [OIII]5007, Halpha, [NII]6584 for O3N2; those and [OIII]4363 (and [OII]3727 or [OII]7320,7330) for the direct method. Where all four strong lines are there, the fibre must lie below the Kauffmann 2003 line in the BPT diagram.
4. Calibrations: **N2 of Pettini & Pagel 2004** (12 + log(O/H) = 8.90 + 0.57 N2) — **the one that votes**; O3N2 of Pettini & Pagel 2004 (8.73 - 0.32 O3N2); the direct method (electron temperature from [OIII]4363/5007, as the source prints it or, from fluxes, by the Izotov and others 2006 formulas).
5. Nothing is large: single spectra and small catalogue queries only. Any single download over about 1 GB, and any sign-up for an account, waits for Carl's yes.

## The comparison, at the same star mass

- **Reference that votes**: star-forming dwarfs of SDSS DR17 (MPA-JHU line table and star masses), z between 0.005 and 0.03, log M\* 7.0 to 9.6, the same line and BPT cuts, oxygen by the same calibration. Their running median of 12 + log(O/H) in star mass (bins 0.25 dex wide, linear between bin centres) is the relation. For each galaxy: **Delta = O/H(galaxy) - relation(its star mass)**, in the same calibration.
- Shown, no vote: for direct-method values, Berg and others 2012 (the direct-method relation as printed); for strong-line values, the relation of the SPARC-like gas-rich dwarfs where printed oxygen exists (HOX1's discs), each in its own calibration.
- Shown, no vote: the same Delta against SDSS dwarfs matched also in gas-to-star ratio (ALFALFA HI masses), where enough controls exist. **Ordinary halos also put gas-rich galaxies lower in oxygen at a given star mass**; a HOLDS is no win over them unless this row also holds. Said now.

## The words (the metallicity does not depend on the footing; the word is the same on alt and on canonical and is written once for each)

N = galaxies of the pool with an N2 value. Median Delta, and its 95 per cent interval from 10,000 bootstrap draws over galaxies (each draw also adds to each Delta a normal error of its measurement error and 0.10 dex for the calibration's scatter).

- **THE PREDICTION HOLDS**: N >= 5, median Delta <= -0.20 dex, and the interval's upper end < 0.
- **THE PREDICTION FAILS**: N >= 5 and the interval's lower end > -0.20 dex (a deficit of 0.2 dex is excluded). It is written **FAILS, REFUTED** if in addition the median Delta >= 0 (T4's refutation clause).
- **CANNOT TELL**: otherwise, and always when N < 5.

**FRAGILE** if the word turns with any one of: O3N2 in place of N2 (where that row has N >= 5; else it is "not evaluable" and does not count); the direct method in place of N2 (same proviso); dropping any one galaxy; all diffuse galaxies' star masses 0.2 dex higher, or 0.2 dex lower; S15 alone in place of the pool (same proviso).

If the word is CANNOT TELL for want of galaxies, the lane lists which public spectra, or which observations to propose, would settle it: object, instrument, lines needed.

## Checks (all must pass for a word)

- K1: the SDSS reference graded against itself (each control galaxy as if it were a diffuse one) gives a median Delta within 0.02 dex of zero.
- K2: the calibrations reproduce the printed examples: N2 = -1.0 gives 8.33; O3N2 = 1.0 gives 8.41.
- K3 (the planted test, on made-up galaxies): 10 galaxies at Delta = -0.35 with 0.10 scatter must give HOLDS; 10 at Delta = +0.05 must give FAILS, REFUTED.
- **S1 (sabotage, must bite)**: every diffuse galaxy's oxygen plus 0.3 dex. The sabotaged median Delta must rise by 0.3 dex (within 0.01), and the word must flip: HOLDS must become FAILS; FAILS must become FAILS, REFUTED; CANNOT TELL with N >= 5 must become FAILS. If the real word is CANNOT TELL for want of galaxies, S1 is run on K3's first planted set, whose word must turn from HOLDS to FAILS.

Expected, said now: CANNOT TELL for want of galaxies 0.6; of the rest, HOLDS 0.15, FAILS 0.25 (the gas-rich trend alone puts such galaxies low by about 0.1 dex).

A departure from this page goes in DEPARTURES.md before any rerun.

Termination line: FMZ1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
