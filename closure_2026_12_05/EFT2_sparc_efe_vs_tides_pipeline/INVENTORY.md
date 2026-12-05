# EFT2 inventory: inputs, cut flow and collinearity for the pasted pipeline (no residual formed)

2026-12-05. POST HOC, information only (EFT1's slopes have been seen by the author of this lane and by the owner). It changes
no row or gate word and adopts nothing. kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED.

Numbers: `inventory.out` (from `sparc_efe_vs_tides.py --mode inventory`, which forms no residual: it reads g_obs only for
the pasted cut and for T's factor R_max / g_obs(R_max)) and `t15_column_check.out` (`t15_column_check.py`). The script is
committed after the criteria; its environment code is unchanged from the run that made these numbers.

## 1. What differs from EFT1's inputs

| input | EFT1 | EFT2 |
|---|---|---|
| near neighbours | KT2017 **groups** as points, baryons logMK / 6.41 | KT2017 **galaxies** (15,003 with a K luminosity), each at its group's distance; baryons 0.6 x 1.3 x L_K; "boosted" = the group's luminosity-based mass logMK shared by K light |
| far neighbours | none | **Tully 2015 nests** (table 3, 25,474; 23,814 beyond 45 Mpc), points at the luminosity-weighted position; baryons 0.6 x 1.3 x L_K (logLK, completeness-corrected); boosted = Mlum |
| combination rule | n/a | KT2017 galaxies with D <= 45 Mpc, Tully 2015 nests with D > 45 Mpc (no structure counted twice except across a boundary blurred by distance errors); alternatives: KT2017 only; Tully 2015 only (own nest excluded for a nest's brightest galaxy via table 5) |
| exclusion | own group (centrals) | the galaxy itself and every neighbour within 2 R_max (3-D), as pasted |
| tidal regressor | log sum GM / d^3 | the pasted T_i = [R_max / g_obs(R_max)] sum 2 G M_j / d_j^3 |
| distance errors | none | Monte Carlo, 100 realizations, coherent per group |
| published field | Chae et al. 2021 Table 3 | the same, both variants, carried beside |

**Owner's GO, not used:** the owner gave a GO in the coordinating chat at 19:22 UTC on 2026-12-05 for a VizieR fetch of the
Tully 2015 catalogue ("Yes, fetch it"). It was NOT USED: both tables were already on disk (fetched 2026-10-06 in an
owner-approved batch, `campaign_fresh_gravity/CFG393_group_catalogue_rar/FETCH_LOG.md`; the coordinator re-checked both
sha256 values today). Nothing was downloaded, and that GO covers nothing else. Table 5 is read from
`campaign_fresh_gravity/_external_data/cfg393/` read-only (nothing is written there).

## 2. The Tully 2015 columns, measured from the files (`t15_column_check.out`)

The VizieR notes (2), G2, G4, G7 are not in the file headers, and the catalogue's ReadMe page could not be read in this
session (404, then a redirect to a mirror that was not followed). So the columns were characterised from the data:
- **DM (G4) is velocity-based:** <Vcmba> / D(DM) = 100.002 km/s/Mpc with scatter 0.0006 dex: D = <Vcmba> / 100. Luminosities
  and masses are therefore on an H0 = 100 scale. **Choice (tagged):** distances are rescaled to the near catalogue's own scale,
  D = <Vcmba> / H0_cat with H0_cat = 67.96 km/s/Mpc (KT2017's median V_LS / Dist), luminosities by (100 / H0_cat)^2 and Mlum
  by 100 / H0_cat (a dynamical mass scales as 1 / H0). A baryonic field from light, L / D^2, does not depend on H0.
- **Error model (frozen):** a velocity-based distance carries a peculiar-velocity error of 300 km/s, sigma_D = 300 / H0_cat
  = 4.4 Mpc per nest; KT2017 groups with a measured distance use its e_Dist; the rest 300 / H0_cat.
- **logLK (G2) includes the completeness factor CF:** logLK minus log of the summed member luminosities equals log CF to
  0.006 dex (median).
- **CF (G7) rises with distance:** median 1.01 below 3,000 km/s, 1.22 at 3,000-6,000, 1.84 at 6,000-10,000, 4.73 beyond
  10,000. CF corrects detected groups for their unseen faint members; groups with no member above the survey limit are
  missing altogether, so the far catalogue's mass density falls with distance from the Milky Way. That makes a
  spurious large-scale gradient, which the inventory measures (section 4).
- **Mlum ((2)) is a power law of the group luminosity:** log Mlum = 0.292 + 1.136 logLK with scatter 0.018 dex. It is the
  standard picture's total mass, from a luminosity-mass relation calibrated on group dynamics: **the "boosted" run, tagged.**

Baryons-only neighbours: stellar M/L_K = 0.6 (FCG1's choice; Chae et al. used 0.64) times a gas allowance of 1.3 (cold gas
0.3 of stars, a stated round number for K-bright galaxies). A common factor shifts log e and log T by a constant, so it
changes no slope; it changes only the predicted deficits.

## 3. Cut flow (pasted cuts; the same on all three footings)

| step | N |
|---|---|
| SPARC galaxies with rotmod and master-table rows | 175 |
| quality flag 1 or 2 | 163 |
| inclination > 30 deg | 149 |
| placed inside 40 Mpc (the near catalogue ends near 47 Mpc; every one is matched to a KT2017 galaxy within 60 arcsec) | 123 |
| at least 5 outer points (R > 0.67 R_max) with g_bar < a0 | **57** (canonical, alt and 1.2e-10 alike) |

Of the 57: 12 group members; 31 carry Chae's published field. Every one of the 57 has T_i < 0.05 (median T 10^-4.31), so
the pasted "T_i < 0.05" subsample is the whole sample.

## 4. Regressors before any residual

- **PRIMARY e** (combined rule, baryons, 150 Mpc sphere): log e median -3.75 (canonical), sd 0.603 dex.
- **Collinearity of the pasted definitions: r(log e, log T) = +0.813, VIF 2.95.** Without the R_max / g_obs(R_max) factor:
  r = +0.893, VIF 4.93. The pasted scaling separates them a little, not enough: the coordinator's suggested line (|r| > 0.8 or
  VIF > 5) is crossed by r.
- **Distance Monte Carlo:** median sigma(log e) 0.059 dex against a spread of 0.603 (reliability 0.96); sigma(log T) 0.077
  against 1.059 (0.96). **Distance errors do not dilute the catalogue's field.**
- **Convergence with the sphere radius:** log e(50 Mpc) - log e(150 Mpc) median -0.007, sd 0.036; (100 - 150) median -0.010,
  sd 0.093. The baryonic field is dominated by near neighbours: KT2017 alone correlates +0.987 with the combined field.
- **Far-field direction:** the far part points away from the Milky Way (median cosine -0.83 with the direction to the Milky
  Way): the far shell's mass sits beyond 45 Mpc from us, and the sphere around a galaxy reaches further on its far side. It is
  a geometry and selection effect, and small in amplitude.
- **The three uniform-field estimates do not agree.** Tully 2015 alone vs the combined field: r = +0.457. **Chae's published
  field vs the combined field: Pearson +0.08, Spearman -0.03 (N 31); Chae's is 1.43 dex higher** (his maxclu adds the
  missing baryons, a factor of about 8, plus mock faint galaxies and the 2M++ / NSA / cluster mass). The field's
  model uncertainty (which catalogue, which masses), not distance noise, is what is uncertain.
- **Boosted vs baryons:** +1.85 dex (Mlum / baryons about 70), correlation +0.993 with the baryons field; boosted e and T:
  r = +0.801.
- Chae's field vs T: r = -0.06, VIF 1.00 (N 31): it separates from tides, but it is a different field.

**Expected outcome (stated before the criteria):** with the coordinator's line, clause (iii) UNDECIDED (collinearity) is
the expected word for the catalogue's e and T on every footing, unless clause (i)'s T < 0.05 route applies; the Chae-field
regression separates but has N = 31.

kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
