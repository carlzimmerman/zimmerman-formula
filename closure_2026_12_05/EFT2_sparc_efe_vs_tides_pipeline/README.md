# sparc_efe_vs_tides: outer SPARC rotation-curve residuals against the uniform external field and tides

A self-contained pipeline. Given the public SPARC rotation curves and two public galaxy-group catalogues, it asks whether
the outer residuals of disc galaxies from an isolated acceleration law follow the uniform external field
(about M / D^2) or tides (about M R / D^3). **POST HOC, information only.** The result and its limits are in RESULT.md,
and the frozen plan in FROZEN_CRITERIA.md.

## Run

    pip install -r requirements.txt          # numpy 1.26.4, scipy 1.14.1, matplotlib 3.10.8 (Python 3.13.9)
    python3 sparc_efe_vs_tides.py \
      --rotmod-dir   <SPARC Rotmod_LTG folder> \
      --sparc-table  <SPARC_Lelli2016c.mrt> \
      --sparc-pos    <SPARC positions, VizieR J/AJ/152/157 table1, tsv> \
      --kt-galaxies  <Kourkchi & Tully 2017 table 3, tsv> \
      --kt-groups    <Kourkchi & Tully 2017 table 2, tsv> \
      --t15-groups   <Tully 2015 table 3, tsv> \
      --t15-galaxies <Tully 2015 table 5, tsv>   (optional; own-nest rule of one sensitivity) \
      --chae         <Chae et al. 2021 Table 3 as csv> \
      --out outputs --mode inventory|ka|forecast|data

The script downloads nothing; every input is a local path. `--record-match` and `--fcg1-json` are optional inputs from
this repository, used only for one known answer and for one theory's projection. The `data` mode reads
`outputs/forecast.json`, so run `forecast` first. Each mode takes about 30 s.

## Where the public files come from (all fetched earlier; nothing was downloaded for this lane)

| input | source |
|---|---|
| SPARC rotmod files and master table | Lelli, McGaugh and Schombert 2016 (AJ 152, 157), the SPARC database web site |
| SPARC positions | VizieR J/AJ/152/157, table1 |
| Kourkchi & Tully 2017 groups (table 2) and galaxies (table 3) | VizieR J/ApJ/843/16 |
| Tully 2015 2MASS groups (table 3 "nests") and galaxies (table 5) | VizieR J/AJ/149/171 |
| Chae et al. 2021 environmental field | ApJ 921, 104, Table 3 (from the arXiv source, 2109.04745), saved as csv |

To add another catalogue, write one reader that returns the same arrays as `read_kt2017` / `read_t15` (unit vectors,
distances, distance errors, baryonic and total masses, group ids) and add it to `neighbours()`.

## What it computes

- **Cuts:** quality flag 1-2; inclination > 30 deg; placed within 40 Mpc; at least 5 outer points (R > 0.67 R_max) with
  g_bar < a0.
- **Delta_i:** the inverse-variance weighted mean of log10(g_obs / g_iso) over R > 0.67 R_max, at Upsilon_disk 0.5 and
  Upsilon_bulge 0.7. g_iso solves g^2 / (a0 + g) = g_N.
- **Neighbours:** Kourkchi-Tully 2017 galaxies inside 45 Mpc and Tully 2015 groups beyond, summed inside 150 Mpc of each
  galaxy. The galaxy itself and everything within 2 R_max are excluded.
- **Regressors:**
  - e_i = |sum G M_j d_j / d_j^3| / a0;
  - T_i = [R_max / g_obs(R_max)] sum 2 G M_j / d_j^3;
  - both with baryonic masses (0.6 x 1.3 x L_K) and with the catalogues' luminosity-based total masses.
- **Regression:** a weighted fit of Delta = b0 + b_EFE log e + b_tidal log T, with a bootstrap of 5,000 resamples. Then a
  matched-control split, verdict words by the frozen numeric rules, a forecast for three external-field formulas, and three
  plots.
- **Footings:** a0 = 9.3603e-11 (primary), 1.1312e-10, and 1.2e-10 m/s^2.

## Output columns (`outputs/per_galaxy_canonical.csv`, also as JSON)

| column | meaning |
|---|---|
| galaxy | SPARC name |
| M_bar_Msun | 0.5 L[3.6] + 1.33 M_HI (solar masses) |
| R_max_kpc | last radius of the curve |
| Delta_dex, eDelta_dex | outer residual and its inverse-variance error |
| Delta_freeUps_FIT | the same with per-galaxy Upsilon under Gaussian priors (a fit) |
| log10_e_catalogue, log10_T_catalogue | PRIMARY regressors (baryons, 150 Mpc), e in units of a0 = 9.3603e-11 |
| sigma_log10_e_MC, sigma_log10_T_MC | their scatter over 100 distance Monte Carlo realizations |
| log10_e_catalogue_50Mpc, _100Mpc | the field summed inside 50 and 100 Mpc |
| log10_e_catalogue_boosted, log10_T_catalogue_boosted | with luminosity-based total masses |
| log10_e_t15_only, log10_e_near_only | the field from one catalogue only |
| log10_e_chae_maxclu, log10_e_chae_noclu | Chae et al. 2021's field rescaled to the same a0 |
| member | 1 if not the brightest galaxy of its KT2017 group |
| matched_to_catalogue, D_placed_Mpc, D_sparc_Mpc | catalogue match and the distance used |
| Q, Inc_deg, n_outer | SPARC quality flag, inclination, number of outer points |
| Rmax_over_gobs_s2 | the factor R_max / g_obs(R_max) in T |
| cos_farfield_to_MW | the direction of the far-field part relative to the Milky Way (a diagnostic) |

Other outputs: `inventory.out` (in this folder; the inventory was run before the criteria), `outputs/ka.out`, `forecast.out/json`, `data.out/json`, and the plots `plot_a_delta_vs_e`,
`plot_b_bootstrap_contours`, `plot_c_stacked_outer_curves` (PNG 200 dpi and PDF).

kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
