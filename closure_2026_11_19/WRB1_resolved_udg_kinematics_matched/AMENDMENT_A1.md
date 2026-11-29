# WRB1 AMENDMENT A1 (POST HOC, 2026-11-19, after the first run of the frozen criteria)

Declared post hoc. The frozen run (wrb1_frozen_run.out, kept) gave NO VERDICT (POWER) on both sets: only 77 of 303 WALLABY
kinematic models have an SGA-2020 counterpart (SGA covers the DR9 footprint; the NGC 5044, Vela and Norma fields and
most of Hydra are outside it), leaving 1 UDG-like galaxy; SPARC has 0 galaxies with Reff >= 1.5 kpc and 0.5 SBdisk <= 10.
The frozen word stands as the record of that run. What was seen before this amendment: the per-class medians and the
one UDG-like galaxy's residual printed by that run (UDG-like -0.34, controls +0.03, canonical), and the SPARC 0.5 SBdisk
list (lowest 12.5, 17.1, 20.1, 25.3, 30.5 Msun / pc^2 for Reff >= 1.5). No matched Delta was ever computed (n = 0).

Changes (everything else in FROZEN_CRITERIA.md unchanged; the frozen run is reported beside the amended one):

A1.1 Photometry where SGA has no counterpart: Legacy Surveys DR10 south Tractor catalogue of the brick that contains the
kinematic centre (survey-bricks-dr10-south). Counterpart: among sources within 15 arcsec of the kinematic centre with
TYPE in {EXP, SER, DEV, REX} and FLUX_G, FLUX_R > 0, the one with the largest FLUX_R. Magnitudes from FLUX / 
MW_TRANSMISSION, R_e = SHAPE_R, BA from SHAPE_E1 / E2 (as the frozen Tractor fallback). Bracket (6) "Tractor everywhere"
now also replaces SGA ellipse values by SGA Tractor values. New bracket (10): SGA-matched galaxies only (the frozen
photometry). Shredding of a diffuse galaxy into pieces makes its counterpart smaller and fainter; both moves are
reported, not corrected.

A1.2 SPARC UDG-like threshold: the frozen Sigma_*,0 <= 10 Msun / pc^2 used a g-band M/L; at 3.6 um with M/L 0.5 a
galaxy at mu_B,0 ~ 24 sits near 0.5 SBdisk ~ 16-20 (B - [3.6] ~ 3). Amended: UDG-like = Reff >= 1.5 kpc and
0.5 SBdisk <= 20; control = 0.5 SBdisk >= 40 and log M_b <= 10.3 (factor-two gap kept). Bracket: UDG-like <= 30
(control >= 60).

A1.3 Power floor unchanged (8 matched UDG-like per footing). If Set A still lacks power, the lane reports the matched
per-galaxy differences that exist (descriptive), with no word beyond NO VERDICT (POWER).
