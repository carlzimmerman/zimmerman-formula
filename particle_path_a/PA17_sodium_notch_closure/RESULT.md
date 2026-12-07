PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA17 RESULT (Stage 0): the sodium notch is CLOSED by a published bound; Stage 1 not needed

- Criteria `PA17_CRITERIA.md` committed alone first (a7048364da). Stage 0 = the record check; by the frozen rule a
  published bound covering the whole notch grades PA16's notch and the lane stops. No archive data downloaded.
- Adopts nothing. kappa = 1/2 and 5.41 FITTED.

## The bound
**DESI**: Wang, Eisenstein et al. 2024, "A Spectroscopic Search for Optical Emission Lines from Dark Matter Decay",
arXiv:2311.05476, PRD 110, 103007. Stacked DESI sky fibres beside galaxies at z ~ 0.24 (bright galaxies) and 0.3-1.0
(luminous red galaxies); halo columns from lensing (+-30 %); line searched at rest 2000-9000 A (m 2.8-12.4 eV). A line
emitted at 581-602 nm is observed at ~730 nm or redder, clear of both the sodium laser and the Na D airglow.
Values from the AxionLimits compilation (github cajohare/AxionLimits, `limit_data/AxionPhoton/DESI.txt`, labelled
"5 sigma detection limit"; the paper gives none in its text): 4.035 eV 3.00e-12, 4.129 2.96e-12, 4.224 2.88e-12,
4.318 2.79e-12 GeV^-1. A 5-sigma detection limit is weaker than a 95 % upper limit, so using it is conservative here.
It assumes the decaying particle is all of the dark matter, as PA16 does.

## Word: **CLOSED**
PA16's pipeline (imported read-only; only g in 4.12-4.27 eV replaced), on the criteria's 0.002 eV grid: g falls from
4.7e-11 to 2.84-2.96e-12 across the notch (16x tighter); max R(E1) in the notch **1.18e-3** (PA16: 0.20), at 4.27 eV,
isothermal pole column at 0.6 GeV/cm^3. Line for CLOSED: <= 0.01.

**PA16 re-read with the notch closed: NOT VISIBLE, SHORT BY A FACTOR F = 55** (frozen PA16: 4.98). The brightest
remaining case is m = 5.27 eV (470 nm), at the seam between MUSE (ends 5.27 eV) and Grin et al. (starts 4.5 eV, used
with the larger neighbour at the seam): R(E1) = 0.018. DESI covers that seam too at ~3e-12 (not applied: the frozen
rule replaces g in the notch only).

## Other bounds found in the window (information)
HST cosmic optical background anisotropies (Carenza, Lucente & Vitagliano 2023, arXiv:2301.06560; AxionLimits rows
2.3-2.5e-11, below the paper's quoted 5-25 eV range); the cosmic optical background (Porras-Bedmar et al. 2024,
~9.5e-11); globular clusters 4.7e-11. AxionLimits' MUSE file has a narrower gap than PA16 used (4.153-4.271 eV).
JWST (Pinetti 2025) ends at 4.10 eV; VIMOS starts at 4.49 eV. No non-laser MUSE, KCWI, HETDEX or intensity-mapping
bound in 581-602 nm was found.

## Stage 1 scoping (kept for the record; not run)
Usable public non-AO MUSE data exist for one high-velocity dwarf: Carina, 096.A-0345(A), field ALW_11 ~0.40 deg
from the centre, WFM-NOAO-N, 5 x 900 s (public since 2016-11; reduced cubes ~3 GB each). Sextans (116.28SJ.001,
5608 s) is proprietary to 2027-01. Leo I: none; Draco and Ursa Minor: too far north for the VLT. D-factors:
Geringer-Sameth, Koushiappas & Walker 2015 (arXiv:1408.0002) Table 2.

## Controls
The Stage 1 controls (C1 injection, C2 known answer, C3 LSF) apply to the data path, which did not run. Stage 0
check: the bound values printed beside their source (`pa17_stage0.out`). MUTATE (DESI x 100, weaker than the globular
clusters): word NOT CLOSED, R 2.6, exit 1 as required. Lean `PA17.lean` exit 0, `PA17_MUTATE.lean` exit 1.
