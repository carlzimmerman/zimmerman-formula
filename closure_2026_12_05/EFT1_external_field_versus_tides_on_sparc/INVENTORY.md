# EFT1 inventory: what is on disk for a uniform-field regressor and a tidal regressor on SPARC

2026-12-05. Written before any residual is formed against environment (no g_obs is read by `eft1_inventory.py`; it
reads the SPARC master table, the environment tables and the group catalogue only). POST HOC lane, information only.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

Numbers: `eft1_inventory.out` (`eft1_inventory.py`, `eft1_env.py`).

## In three lines

1. **Uniform field, published:** Chae et al. 2021 Table 3, log10 e_N,env for **109** SPARC galaxies (all 109 match SPARC
   names; 94 with Q <= 2 and i >= 30). Two variants (maxclu / noclu), offset by -0.912 dex with sd 0.020 between them
   (Spearman 0.988), so the variant changes the amplitude, not the ranking.
2. **Uniform field and tides, local proxy built here:** from the Kourkchi & Tully 2017 group catalogue already in
   CFG393's data folder (8,828 groups, V_LS < 3500 km/s), a vector Newtonian field U_kt and a tidal-strength proxy
   T_kt = sum G M / d^3, for **137** SPARC galaxies (KT2017 match, D <= 40 Mpc), 45 of them group members with a host
   term. **86** galaxies carry both Chae's e_N and T_kt (79 after the Q / i cut; 36 members).
3. **No full neighbour mass catalogue at galaxy level and no published disturbance classification are on disk.** The
   tidal regressor is a group-level PROXY; disturbance information is the SPARC quality flag plus per-side curves for
   31 SPARC galaxies (12 in Chae's set).

## 1. Chae et al. 2021 environmental field (`real_research/reviews/directional_efe_2026/laneB_data/`)

- `chae21_env.csv`: Table 3 of Chae, Desmond, Lelli, McGaugh and Schombert 2021 (ApJ 921, 104), parsed from the arXiv
  source by an earlier lane (`laneB_assemble.py`, `laneB_FEASIBILITY.md`). Columns: galaxy; `log_eN_maxclu` and its
  error; `log_eN_noclu` and its error. e_N = g_N,ext / a0 with **a0 = 1.2e-10 m/s^2** (theirs); the field is the
  amplitude only (the direction was never published).
- `chae21_fit.csv`: Table 2, 162 galaxies: `pdf_quality`, `x03` (a projection of the radial-acceleration data used for a
  sample cut in their Paper I), `etilde` = e_N / sqrt(|e_N|) **FITTED to each rotation curve with an external-field
  formula** and its asymmetric errors. It is a fit of the rotation curve itself, so it can never be a regressor against
  that curve's residuals (circular). Not used.

**How Table 3 was built** [FROM THE LITERATURE (PROVISIONAL); read from the paper's HTML rendering in this session, sections
3.1-3.2, generic wording, no download]:
- Sources: 2M++ galaxies (K_S <= 11.5, full sky) and MCXC X-ray clusters (all-sky estimate); in the SDSS footprint the NSA
  galaxies (stellar masses and distances from the NSA), MCXC and the Karachentsev catalogue inside 11 Mpc. Galaxies
  below the survey limit are added as mock galaxies drawn from a stellar mass function, and a uniform grid of mass
  extends the field to 500 Mpc outside the footprint.
- Masses: stars from K_S light at M/L 0.64 (2M++, Karachentsev) or the NSA's stellar masses; cold gas from a stellar-mass
  scaling (late types), hot gas from a stellar-mass scaling (early types), type assigned statistically.
- **Cluster masses are MOND dynamical masses** from the X-ray gas mass, not LCDM's M500. **[TAG: a step that uses an
  acceleration-law dynamics, i.e. a framework-dependent input on the MOND side, not on the LCDM side.]**
- **maxclu**: the unobserved baryons are placed with the observed structures (each galaxy's mass scaled up by the
  missing fraction in its distance bin; cosmic missing baryons raise the field by a factor of about 8).
  **noclu**: the unobserved baryons are spread uniformly and add no net field. **[TAG: the size of the missing-baryon
  budget rests on the cosmic baryon density, an input from outside the galaxies.]**
- **No LCDM simulation, no constrained (BORG-type) reconstruction, no linear-theory velocity field and no halo
  abundance matching** is described for the galaxy masses. So Table 3 is a **Newtonian field of baryons** (observed plus
  modelled missing baryons), built without halo machinery, with MOND cluster masses as its one framework-dependent step.
- Errors: Monte Carlo over inputs (30 % on stellar and cluster masses, 0.2 dex on gas, 0.4 dex on cluster masses,
  distance errors of 30 % below 20 Mpc to 10 % above 80 Mpc). The quoted error is the statistical spread; the paper
  carries max / no clustering as the systematic bracket.

**What the numbers on disk say about the table's own resolution** (`eft1_inventory.out`):
- log e_N,maxclu spans -2.719 to -1.741 with **sd 0.185 dex**; the **median quoted error is 0.288 dex**. If those errors
  were independent between galaxies, the table's spread would be all noise (reliability about 0). Part of the error is
  surely shared between galaxies (a common M/L, a common missing-baryon factor), which shifts all galaxies together and
  does not dilute a slope; the table does not say how much. The forecast carries both limits (section 4 of the criteria).
- log e_N correlates with distance (Spearman -0.48 with log D): nearer galaxies sit in stronger fields in this table.

## 2. A local uniform-field and tidal proxy from the group catalogue on disk

- Files (read only): `campaign_fresh_gravity/CFG393_group_catalogue_rar/data/kt2017_table2.tsv` (groups: position,
  distance, K luminosity, `logMK` = mass from K light on Tully's luminosity-mass calibration, `logMd` = virial mass),
  `kt2017_table3.tsv` (galaxies), `sparc_table1_pos.tsv`, and CFG393's match table (138 KT2017 matches, 16 in another
  catalogue, 20 unmatched, 1 ambiguous).
- Built in `eft1_env.py`: every group with a mass as a point of baryons M = 10^logMK / 6.41 (FCG1's host variant (b): the
  record's 1 + 5.41 ratio applied to a luminosity-calibrated total mass) at its catalogue position; distance from the
  table (1,952 of 8,828 groups) or V_LS / H0 with H0 = 67.96 from the catalogue's own groups; separations floored at
  50 kpc. A brightest-of-group galaxy excludes its own group; a member keeps its host, placed at the host's brightest
  galaxy at the group distance (FCG1's projected separation). **[TAG: logMK rests on a Newtonian (GR) virial calibration of
  group masses; dividing by 6.41 assumes groups hold the cosmic ratio. No simulation and no halo model enters.]**
- Coverage: 137 SPARC galaxies (KT2017 match, D <= 40 Mpc; the catalogue ends at about 47 Mpc), 45 members.
- **It is a PROXY**, for these reasons: groups are points; galaxies outside the catalogue (below its K limit, beyond
  3500 km/s) are missing; line-of-sight separations between different groups carry distance errors of 1-2 Mpc at
  10-20 Mpc, so the 3-D sums for non-members are rough; members use projected host distances (a lower bound on d, an
  upper bound on their field and tide).
- Regressor-only correlations (86 galaxies with both): U_chae vs U_kt **Spearman +0.19**; U_chae vs T_kt +0.16 (variance
  inflation 1.02 for the pair, so they separate); **U_kt vs T_kt +0.81 (Pearson +0.90, variance inflation 5.5)**: the
  local proxy's field and tide come from the same nearest group and barely separate.
- **The two uniform-field estimates barely agree** (+0.19). Chae's is dominated by large-scale and missing-baryon terms;
  the local proxy by the nearest group. This is itself a measure of how uncertain "the uniform field of a SPARC galaxy" is.

## 3. Disturbance information on disk

- SPARC quality flag Q (Q = 3: major asymmetries, strong non-circular motions or offsets between HI and stars; Lelli et
  al. 2016's own definition) and inclination. In Chae's set: Q = 3 for 7, i < 30 for 9.
- Per-side rotation tables (`laneB_data`): van Eymeren et al. 2011 (signed, 70 WHISP galaxies) and Ponomareva et al. 2016
  (|v_rec - v_appr|, 32 galaxies): 31 SPARC galaxies, 12 in Chae's set; two of those have side-to-side differences
  above 10 % of the rotation speed (UGC05721, UGC07603).
- No published morphological disturbance or tidal-feature classification is on disk.

## 4. What is not on disk (see NEEDS.md when written)

A galaxy-level neighbour mass catalogue around each SPARC galaxy (for a proper sum of M / D^3), an independent
uniform-field estimate with direction, a disturbance classification, and more galaxies with environment.
Nothing is fetched by this lane.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
