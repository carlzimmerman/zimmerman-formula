# TRL1 PREDICTIONS FROZEN: Newton vs form B for every named trail galaxy

2026-11-19. Frozen before any internal kinematics (stellar or globular-cluster dispersion, HI width) of any trail
member other than DF2 and DF4 was read. Adopts nothing. R7 is a candidate rule, **NOT ADOPTED**. kappa = 1/2 FITTED;
not theory closed. Cold dark energy is a gravitating field component, never a particle.

Disclosure: a web-search summary seen before freezing carried one headline line ("Keim et al. 2026 ... DF9 as the third
galaxy missing dark matter"), with no number. It changes nothing below: every number here is computed mechanically from
photometry, and R7's class for DF9 (trail member, Newton) is fixed by van Dokkum 2022's list, not by any kinematics.
DF9's systemic radial velocity (1680 km/s, Gannon et al. 2023) was also seen; it is a bulk velocity, not a dispersion.

## Candidate rule R7 (NOT ADOPTED)

Theory rule 5 applied by formation origin: a galaxy formed from gas shocked out of its halo in the van Dokkum 2022
"bullet dwarf" collision brought no charge, so it is Newtonian (stars only). The two progenitors' remnants keep their
charge (form B). Group dwarfs that are chance projections onto the trail keep their charge (form B). Tidal-dwarf-like
objects anywhere are Newtonian.

Classes, fixed from van Dokkum 2022 (Table 1, Fig. 3 caption) and Tang et al. 2024 photometry only:
- trail (Newton): DF2, DF4, DF9, DF5, RCP16 (Ta21-12000), RCP17, RCP21, RCP28.
- remnant candidates (form B): DF7, RCP32 (van Dokkum 2022's "dark matter-dominated remnant" candidates).
- interloper candidates (form B): LEDA 4014647 (bright, compact), RCP26 (PA and colour, Tang 2024).

If later work shows a "trail" galaxy is off the trail in distance or velocity, it is still graded here as a trail member
and the membership doubt is reported next to its grade.

## Inputs and estimator

Tang et al. 2024 (arXiv 2410.19331) Table 1 major-axis R_e and Table 2 PROSPECTOR log M*, at D = 20.4 Mpc. RCP17 and
RCP32 have no PROSPECTOR mass: RCP32 log M* 7.20 +- 0.30 (Roman et al. 2021's estimate rescaled to 20.4 Mpc); RCP17
log M* 6.25 +- 0.30 (Roman 2021 g = 21.52, M/L_g 1.55). Estimator and law exactly as RB2 / EFR1R's df_E: Plummer body,
sigma_los^2 = r12 g(r12) / 3, r12 = (4/3) R_e; form B isolated law nu(y) = 1/2 + sqrt(1/4 + 1/y); "cut" truncates the
phantom at the tidal radius from NGC 1052 (law mass 1e11 Msun at the projected distance, k = 3). Known answer: DF2
Newton 7.33 km/s with EFR1R's inputs, equal to EFR1R's 7.33. Script `trl1_predict.py`, output `trl1_predict.out` /
`trl1_predict.json`.

## Predicted sigma_los (km/s; brackets from the -1 / +1 sigma stellar mass)

| galaxy | class | R_e (kpc) | log M* | Newton | B canonical (iso / cut) | B alt (iso / cut) | R7 predicts |
|---|---|---|---|---|---|---|---|
| DF2 | trail | 2.13 | 8.34 | 7.4 [6.9, 8.1] | 20.4 / 20.4 | 21.4 / 21.4 | Newton |
| DF4 | trail | 1.69 | 8.25 | 7.5 [7.0, 8.1] | 19.5 / 19.5 | 20.4 / 20.4 | Newton |
| DF9 | trail | 1.13 | 8.05 | 7.3 [6.8, 7.8] | 17.5 / 17.5 | 18.3 / 18.3 | Newton |
| DF5 | trail | 1.17 | 7.15 | 2.5 [2.2, 2.9] | 10.1 / 10.1 | 10.6 / 10.6 | Newton |
| RCP16 (Ta21-12000) | trail | 0.52 | 6.97 | 3.1 [2.7, 3.5] | 9.2 / 9.2 | 9.7 / 9.7 | Newton |
| RCP17 | trail | 0.62 | 6.25 | 1.2 [0.9, 1.8] | 6.0 / 6.0 | 6.3 / 6.3 | Newton |
| RCP21 | trail | 0.88 | 6.78 | 1.9 [1.5, 2.2] | 8.2 / 8.2 | 8.5 / 8.5 | Newton |
| RCP28 | trail | 0.61 | 6.49 | 1.6 [1.3, 1.9] | 6.9 / 6.9 | 7.2 / 7.2 | Newton |
| DF7 | remnant | 1.45 | 7.02 | 2.0 [1.6, 2.3] | 9.3 / 9.3 | 9.8 / 9.8 | form B |
| RCP32 | remnant | 1.54 | 7.20 | 2.4 [1.7, 3.3] | 10.4 / 10.4 | 10.8 / 10.8 | form B |
| LEDA 4014647 | interloper | 0.74 | 7.98 | 8.3 [7.8, 8.9] | 17.1 / 17.1 | 17.9 / 17.9 | form B |
| RCP26 | interloper | 0.84 | 7.40 | 4.0 [3.6, 4.4] | 11.8 / 8.8 | 12.4 / 9.3 | form B |

The only trail member besides DF2 and DF4 where the two predictions are separable with present instruments
(resolution about 5 to 10 km/s) is DF9: Newton 7.3, form B 17.5 to 18.3 km/s (factor 2.4). For the faint members
Newton predicts 1 to 3 km/s, below any published resolution.

## Grading rule (frozen)

Prediction uncertainty: add 0.10 dex in sigma (mass, M/L, size, distance, anisotropy) in quadrature to the measurement
error. Per galaxy with a published internal dispersion (stars, GCs or HI) and error e:
- NEWTON FAVOURED: Newton within 2 sigma and form B (the lower of iso / cut, the lower footing) more than 2 sigma high.
- B FAVOURED: the reverse (Newton more than 2 sigma low, form B within 2 sigma).
- NO POWER: both within 2 sigma, or an upper limit above form B.
- BOTH FAIL: neither within 2 sigma (reported, does not count either way).
GC-velocity samples with N < 5 are NO POWER whatever their numbers.

Words for R7 (DF2 and DF4 excluded from the count, since they are why R7 exists):
- **R7 SUPPORTED**: at least one trail member NEWTON FAVOURED, none B FAVOURED, and the trail's collision evidence
  (distance and velocity gradients) not contradicted.
- **R7 CONTRADICTED**: any trail member B FAVOURED (a charged collision product), or a remnant / interloper candidate
  NEWTON FAVOURED while a non-collision origin is established for it; or the trail itself refuted (distances or
  velocities shown inconsistent with a common collision at more than 3 sigma).
- **R7 CONSISTENT, UNTESTED**: no trail member with power, and the trail not refuted.
- Append **FRAGILE** if the word rests on a single galaxy whose trail membership is disputed in the literature.

Note for the framing: in LCDM the same collision makes dark-matter-free galaxies, so every NEWTON FAVOURED grade on a
trail member is also what LCDM says. A pass here removes DF2 / DF4 as evidence against form B; it does not favour form B.
