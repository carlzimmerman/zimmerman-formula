# DR4TS2 inventory: what each dynamical-signature test needs, what is on disk, what the record already answers

**POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane
reads.** kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

Written before the frozen criteria and before any script that forms a velocity. The counts below come from
`ts2_inventory.py` (`ts2_inventory.out` / `.json`), which reads non-velocity columns only (separation, photometric masses,
distance, l, b, source ids; G, BP-RP and parallax of each star; the RPC1 table's separation, magnitudes and parallax).

## Samples on disk (the ones every recent DR4 lane uses)

| sample | file (read-only) | pairs | wide 2-30 kAU | close 0.3-2 kAU |
|---|---|---|---|---|
| U, d < 250 pc | `real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv` + `dr4_extract/stage_A.npz` | 23,524 | 8,409 | 14,899 |
| V, 250-500 pc | `_external_data/dr4pz1_inputs/asx1_sample_V_copy.csv` + the shell's `stage_A.npz` | 27,418 | 15,360 | 10,944 |

Loaded through `closure_2026_12_04/DR4FA2_near_far_difference_replication/fa2_lib.load` (read-only import). The forward model
for mock skies is `closure_2026_12_04/DR4TD1_distance_trend_and_companion_model/td1_lib.sky_cx` (Newton + Gaia noise +
perspective, each sky conditioned on the catalogue cuts; DR4TR1's companion populations C, HI, LO; DR4FA2's / DR4CS1's
template machinery). Its K1 / K2 checks passed in DR4TD1. One sky costs about 1 s of CPU (DR4TD1 `skies.log`: 584 skies,
555 s CPU).

## Per test

| test | columns needed | on disk? | earlier lane that answers it | what this lane adds |
|---|---|---|---|---|
| S1 mass ratio q at matched internal acceleration | M1, M2 (photometric), s, vtilde, the Newton reference per pair | yes (both samples) | none splits by q. DR4NZ1 / DR4HC1 / AST1 split by total mass (low-mass half +0.073 +- 0.014, high-mass half +0.013 +- 0.012; at the same pull a difference +0.055 +- 0.026 remains); DR4KN1 (mass exponent of the rise) is NO WORD | q terciles at matched log g_N, forecast under both readings. Wide-pool q terciles: U 0.495 / 0.750, V 0.616 / 0.822 |
| S2 escape-speed edge | vtilde of wide pairs, the Newton reference skies (noise model) | yes | none: no lane defines an edge. DR4SX1 / DR4EC1 / DR4OF1 work with medians and the eccentricity law | an edge statistic calibrated on Newton + noise skies (sqrt 2 by construction) and its shift relative to the median shift |
| S3 height |Z| (kinematic age proxy) | b, d (non-velocity); a systemic velocity would be a velocity and is not used to split | yes | none | |Z| halves at matched log g_N. Median |Z| of wide pairs: U 103 pc (90 % below 182 pc), V 210 pc (90 % below 343 pc) |
| S4 angle between separation and relative velocity, joint with vtilde | pa_deg, relative proper motion (dE, dN), vtilde | yes | DR4EC1 measured the eccentricity law from the angles (alpha = 1.39 +- 0.06 close, 1.37 +- 0.07 wide; the word NO WORD, twin TA failed). It did not look at how the angle distribution changes with vtilde | the angle statistic in a band of vtilde scaled to the realisation's own median, where a coherent boost (a pure rescaling) predicts no change and random kicks predict randomised angles |
| S5 Galactocentric radius / external-field strength | l, b, d (non-velocity) | yes | DR4AN1 / DR4AN2 split by the ORIENTATION of the separation relative to the field direction (NO POWER: the bare law's split -0.003 +- 0.002 against an error of 0.054). No lane split by R | the radial lever arm. Halves of the wide pool at the median R: mean R0/R = 1.0094 / 0.9908 (U, a 1.9 % step) and 1.0222 / 0.9808 (V, a 4.1 % step). R range of wide pairs: U 7.89-8.35 kpc, V 7.65-8.59 kpc. The forecast comes first |
| S6a white dwarf + main-sequence pairs | per-star G, BP-RP, parallax; a WD mass model | partly | none | pairs with a member on the approximate WD locus M_G > 3.25 (BP-RP) + 9.625: U 279 pairs (92 wide); V 5 (2 wide). The extract holds about 41,000 WD-like stars with parallax S/N >= 40 in each extract's window (U and V extracts), so the pair catalogues keep very few of them (the builder's photometric main-sequence mass rule clips M_G at 11.1 and the total-mass cut 0.464-4.31 Msun applies) |
| S6b resolved pairs with a measured acceleration | separation_au, magnitudes, parallax; relative-motion curvature | partly | RPC1 (gamma_th = 1.070 +- 0.013, the absolute Newtonian velocity scale); DR4JM1's flat scale k = 1.038 +- 0.005 | internal acceleration of the 43,599 usable RPC1 rows: g_N / a0 median 1,508 (canonical) / 1,248 (alt); 5 % quantile 272 / 225; separations 34-329 AU (5-95 %). The table on disk holds `curvature_relative_motion_significance` (a significance), not the curvature value; `resolved_pair_orbit` on the sample's ids has 1 row |
| S6c epoch-split astrometry | per-epoch positions of each star | not readable by this lane (another lane's registered screen; never read or listed) | DR4PMA1 (catalogue-level proxy: the change of proper motion DR3 to DR4; r_b word EXCESS FOLLOWS THE MOTION CHANGE at +3.02 sigma, a threshold result; the gamma words disagree) | a statement of need only |

## What the record says about the two readings (cited, not redone)

- Separation: the excess is about flat, +0.044 for one constant across seven bins 2-30 kAU (ARA5, DR4NZ1); it is already
  present at 0.3-2 kAU, +0.0377 +- 0.0063 (DR4SX1); DR4EC1 at the measured eccentricity law: +0.0685 +- 0.0075 close and
  +0.0834 +- 0.0102 wide, rise +0.0149 +- 0.0127.
- Fit quality: top RUWE tercile +0.110 +- 0.018 against +0.010 +- 0.015 cleanest (DR4HC1, word MIXED).
- Distance: 250-500 pc pairs carry more excess at matched pull, +0.0741 +- 0.0131 (DR4FA2); the ordinary companion model
  makes 44 +- 8 % of it through distance-dependent detection (DR4TD1, NO WORD).
- Theory side: the adopted action is screened, Newton at these separations (`cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/
  SEALED_PREDICTION.md`); the unscreened law's registered band is Arm A (`closure_2026_12_03/ARA3_action_search_all_gates/
  FROZEN_CRITERIA.md:40`), with the slight boost TP6 (gamma_inf 1.0725 / 1.0900) and the bare law BL as the templates the
  recent lanes plant. External field 1.778e-10 m/s^2 (the pipeline's GEXT_PHYS = 1.9 x 9.36e-11) primary, 2.078e-10
  alternative.

## Needs (go to the criteria)

Nothing in S1-S5 needs a fetch. S6a would need a dedicated WD + MS pair search with WD masses from cooling models (no data
on disk); S6b's curvature values need a fetch of the relative-motion curvature columns; S6c needs the epoch astrometry,
which belongs to another lane's registered screen.
