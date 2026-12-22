# R5: the settling cloud on galaxies that are not in SPARC. Criteria, frozen before any speed is compared with any law

Information only. No gate word moves. kappa = 1/2, 5.41 and L* are FITTED. The constant 0.02 is frozen from set A; nothing is refitted to these galaxies except the freedom listed below.

## Samples (`SAMPLE.tsv` lists every galaxy with its reason; `r5_sample.py` applies the rules)
| sample | curves | stars | gas | kept |
|---|---|---|---|---|
| dwarf | LITTLE THINGS, Oh et al. 2015 (VizieR J/AJ/149/180), already corrected by the authors for random gas motion | authors' star profile and speed, read from the vector figures of the arXiv source, calibrated on the published table | authors' gas speed, same figures (helium and metals included by them) | CVnIdwA, DDO 52, DDO 70, DDO 101, DDO 133, IC 1613, NGC 1569, UGC 8508, Haro 36 (9) |
| things | THINGS, de Blok et al. 2008 (as tabulated in Zenodo 19563417) | Leroy et al. 2008 star profile (their 3.6-micron mass-to-light 0.394 undone, then 0.5) | Leroy et al. 2008 HI and H2 profiles (helium included) | NGC 925, NGC 4736 (2) |
| phangs | CO curves, Lang et al. 2020 (VizieR J/ApJ/897/122) | S4G decompositions, Salo et al. 2015: discs, bars (as a flat disc of the bar's light), bulges as spheres | totals only (Leroy et al. 2021): HI spread as an exponential disc on the size-mass relation (Wang et al. 2016), times 1.33; H2 (4.35/0.65 x CO(2-1)) spread like the stars | IC 1954, IC 5273, NGC 1087, 1097, 1385, 1546, 1559, 1792, 2775, 3511, 3627, 4254, 4298, 4321, 4536, 4579, 4654, 4689, 4781, 4951, 5042, 7456 (22) |

Rules: not in SPARC under any name; inclination at least 30 degrees with an error up to 10; a published star model (S4G quality 4 or 5, with an exponential disc); at least 6 points left.
Points: binned to the beam or 1/20 of the last radius, whichever is larger (0.3 kpc at least for CO); inside one beam dropped; dwarfs: dropped where the authors' correction for random motion makes more than half of V^2; CO: dropped inside the bar (the larger of the two published bar lengths) and inside 0.45 kpc.
Not used: Di Teodoro et al. 2023 (coarse curves, only total star masses on disk, no profile), DiskMass (no curve table on disk), WALLABY (no star profile).

## Model
Mass model and action's field: SHO23's class Model and solver, unchanged (star thickness 0.196 Rd^0.633 kpc, gas layer 0.3 kpc, tail of the gas beyond the last point as there). Star mass-to-light ratio 0.5 (disc) and 0.7 (bulge) at 3.6 micron, for the dwarfs the authors' own star masses; each free within 0.10 dex. Mass-to-light gradient 0.03 dex per disc length, as the lead.
Gas effects as the lead's: thicker gas layer (10 km/s) for dwarfs and THINGS; random gas motion (10 km/s) only for THINGS; neither for CO. No beam correction (none is possible for all); hence the cut inside one beam.
Errors: distance 10 per cent for dwarfs and THINGS, the published one for PHANGS (at most 35); inclination the published one, at least 3 degrees.

## Laws compared
Round relation g = nu(g_N/a0) g_N; the action's own field; settling cloud (0.02 frozen); round cloud RM-s (law on the enclosed baryons made round). Same formulas as `s39_settle.py`.

## Fit and statistic
The lead's fitter (`s39_fit.py`): one a0 and one ripple factor for the whole sample, four nuisances per galaxy, both refitted for every law; noise 15.5 per cent with correlation 0.98 between neighbouring points plus the published errors.
Gain = difference in -2 ln L, summed over galaxies. "Errors" = gain / (scatter of the galaxies' own gains x sqrt(number of galaxies)). Also without the three best galaxies.
**The deciding number: all three samples together, clean radii (beyond two disc lengths, or inside for discs up to 65 degrees), a0 free.**

## Words
- **SUPPORTS**: the settling cloud gains at least 2 errors over the round relation AND at least 2 errors over the action.
- **AGAINST**: it loses at least 2 errors to the round relation.
- **UNDECIDED**: anything else.
- The word carries **LOW POWER** if, in simulated samples whose truth is the settling rule, the mean gain over the round relation is below 2 errors.
- It carries **FRAGILE** if a0 held at either footing (9.3603e-11, 1.1312e-10; never pooled) changes the word, or if the gain without the three best galaxies has the opposite sign.

Beside it, deciding nothing: each sample alone; clean inside; beyond two lengths; all radii; leftover of the action's effect.
Power: 6 simulated samples each with truth = round relation, action, settling rule (a0 1.2e-10, ripple factor 0.65, nuisances and noise drawn from the model), run before the real speeds are fitted.
Pipeline check before that: three SPARC galaxies of set A through this lane's own code against the lead's stored tables (1 per cent in the pulls), and their gains.
