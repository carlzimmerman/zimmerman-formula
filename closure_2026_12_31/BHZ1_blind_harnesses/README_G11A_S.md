# H11: G11a, cell D11a-S (PRX1 addendum A3). What to feed and how

**Data it waits for.** A stacked excess-surface-density profile, with a full covariance from at least 50 jackknife or
simulation realisations, covering 0.08-2.7 Mpc, around central galaxies isolated with spectroscopic redshifts (no
neighbour above half the lens stellar mass within 1 Mpc projected and 1000 km/s). It must be measured on a weak-lensing
survey's shear (KiDS, DES, DECADE, HSC, UNIONS, Euclid or a successor) and published with its data by a team with
members from that survey. The lens stellar masses must be published, or reproducible from a public catalogue with the
team's cuts. Li et al. (arXiv:2612.18036, Zenodo 25262072) is excluded as a grade.

**Step 1, arrival (commit alone, before reading a profile value).** Write a directory `D/` with:

| file | content |
|---|---|
| `arrival.json` | `dataset`, `shear_survey` (or `shear_survey_successor`), `team_includes_survey_members` (true), `isolation` {`spectroscopic`: true, `neighbour_mass_ratio`, `R_proj_Mpc`, `dv_kms`}, `lens_population` ("published" or "reproduced"), `cov_kind` ("jackknife" or "simulation"), `n_realisations` (int), `units` |
| `profile.csv` | header `R_Mpc,DeltaSigma,DeltaSigma_cross`; physical Mpc, Msun/pc^2, H0 = 70 (convert h-units first and say so in `arrival.json`) |
| `cov.npy`, `cov_cross.npy` | full covariances of the two columns, same bin order |
| `lenses.csv` | header `log_mstar,quiescent,z,weight` (weight optional; the team's lensing weights if given) |
| `SHA256SUMS` | optional, over the files above |

Commit `arrival.json` alone first (PRX1 section 0, rule 1).

**Step 2, one run.**

    nice -n 17 python3 -I -B closure_2026_12_31/BHZ1_blind_harnesses/bhz1_g11a_s.py D/

It re-runs its controls (K3 model reproduction, mocks, sabotages) and then grades `D/`: arrival, K1 integrity, K2 cross
shear, MUTATE. It prints, per footing, LIP1's word in each node variant, the form B word (PASSES only if every variant
passes on both data forms, FAILS only if every variant fails, else CANNOT BE DECIDED), the LCDM word and the like-for-like
word. Output: `bhz1_g11a_s_data.out` / `.json`. Exit 1 if any check failed (then every word reads NOT EVALUABLE).

**What it does not do.** It does not combine D11a-S with D11a (A3 (c') does that by hand); it does not change G11a's
word (FAILS). The sha256 of the frozen script is in RESULT.md; check it before the run.

kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
