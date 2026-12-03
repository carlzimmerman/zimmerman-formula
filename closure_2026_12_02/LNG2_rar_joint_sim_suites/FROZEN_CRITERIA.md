# LNG2 FROZEN CRITERIA (2026-12-02): joint RAR slope + scatter against LCDM's published hydrodynamic suites, at SPARC's baryons

This file is frozen and committed ALONE, before any simulation file is downloaded and before any suite number is set
against SPARC.

- **Owner's words**, relayed by the coordinating session: "Yes, start it", answering LNG1's "what would make a no-go".
- **Rules of engagement are the same for both sides.** LCDM is scored on its suites' own galaxies or published numbers,
  never tuned to SPARC.
- kappa = 1/2 and 5.41 are FITTED. Rule 6 stays ADOPTED (not used here). Form B is run on both footings, never pooled.
- Adopts nothing. No dark-matter particle is added by the framework; the suites' halos are LCDM's component.

## What is public (step 1, found before freezing)

### FIRE-2: raw simulated galaxies, the only suite whose galaxies can be downloaded
Source: the public release, Wetzel et al. 2023 (DR1) and arXiv 2508.06608 (DR2). Read anonymously over HTTP at
https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core/.

The z = 0 snapshots are snapshot_600:

| galaxy | file | size |
|---|---|---|
| m11b_res2100 | single file | 3.0 GB |
| m11d_res7100 | single file | 2.8 GB |
| m11e_res7100 | single file | 2.0 GB |
| m11h_res7100 | single file | 2.7 GB |
| m11i_res7100 | single file | 0.9 GB |
| m11q_res880 | snapdir | 10.9 GB |
| m12i_res7100 | snapdir | 7.2 GB |
| m12b, c, f, m, r, w, z | snapdirs | sizes listed at fetch |

### NIHAO: published numbers only (labelled "published fit")
Source: Dutton et al. 2019, NIHAO XVIII, arXiv 1902.06751. Their stated RAR intrinsic scatter, with no observational
errors added:
- 0.036 dex in the M* ~ 10^10.7 bin;
- about 0.04 dex at M* 10^9-10^11;
- about 0.10-0.11 dex at M* 10^7-10^9.

No low-acceleration slope is published (the text says only "similar slope and normalization"). No data table exists.

### EAGLE / APOSTLE: published numbers only (labelled "published fit")
Source: Ludlow et al. 2017 (arXiv 1610.07663). Its RAR scatter, about 0.09 dex, and its fitted relation are copied into
SOURCES.md before the run, with equation and page cited.

### Not usable without an account or by any public file
- Auriga: particle release only. No RAR or rotation-curve product was found.
- TNG50: the API needs a registered account. LNG2 creates no account.
- Romulus: no public galaxy-level product was found.
- Mercado et al. 2024 (FIRE-2 RAR, arXiv 2307.09507): data "on reasonable request". No table.
- EDGE (arXiv 2510.06905): no table.

These are listed as NOT SCORED. They are not counted as passes or fails.

## Data (raw)

SPARC, exactly as in LNG1 (`campaign_fresh_gravity/CFG4_common.load_sparc()`, CFG476 selection): Q <= 2, Upsilon 0.5 /
0.7, M_bar = M* + 1.33 M_HI.

## FIRE-2 reduction (each snapshot is read, reduced to profiles, then deleted; one download at a time)

- **Centre.** Start at the star particle with the minimum potential. Then shrink a sphere of star particles from 10 kpc
  to 0.5 kpc in 0.8x steps.
- **R200c.** The radius where the mean enclosed total density is 200 rho_crit (h = 0.702).
- **Spherical enclosed masses** (as in Mercado et al.) at 60 log-spaced radii from 0.005 R200c to 0.2 R200c:
  - total mass (DM + gas + stars);
  - stars;
  - gas split into cold (T < 10^4.5 K) and all.
- **Primary.** g_bar = G (M_stars + M_cold-gas)(<r) / r^2. SPARC weighs HI x 1.33; hot gas is invisible to it.
  g_obs = G M_tot(<r) / r^2.
- **Radii used.** 0.01 R200c to 0.15 R200c, and r >= 4 x the DM softening.
- **Properties kept:**
  - M_bar(<0.1 R200c);
  - f_gas = M_cold-gas / M_bar there;
  - Sigma_eff = M*(<0.1 R200c) / (2 pi r_half*^2), with r_half* the stellar half-mass radius in 3-D x 0.75 as a
    projected proxy.
- **Saved file.** The reduced profiles (a small .npz per galaxy) and a source log (URL, byte size, sha256 of each
  downloaded file) are kept in `fire2_profiles/`. The snapshots themselves are deleted after reduction.

## Matching to SPARC

Each SPARC galaxy gets the FIRE-2 galaxy that minimises:

  d^2 = (Delta log M_bar / 0.3)^2 + (Delta f_gas / 0.3)^2 + (Delta log Sigma_eff / 0.5)^2

- SPARC Sigma_eff = M* / (2 pi Reff^2).
- **Allowed matches.** A match is allowed only if |Delta log M_bar| <= 0.5. SPARC galaxies with no allowed match are
  excluded from the FIRE comparison. The data statistic is recomputed on the same subset, and its size is reported.
- **Which SPARC points are used.** A SPARC point is used only if its g_bar lies inside the matched track's g_bar range.
  Data and mocks use the identical point set.
- **Mock value at each point.** The mock's true g_obs at that point is the FIRE track's g_obs interpolated in log at the
  SPARC point's g_bar. That is the suite's RAR, sampled where SPARC samples it.

## Forward errors (applied to every mock, LCDM and form B alike)

At each realisation:

1. **Per-galaxy nuisance draws, as in LNG1:**
   - Upsilon_disk and Upsilon_bul, each lognormal 0.11 dex, times a coherent lognormal 0.10 dex;
   - D' ~ N(D, eD), floored at 0.3 D;
   - i' ~ N(Inc, eInc), clipped to [15, 90] deg.
2. **The observed mock:**
   - g_bar comes from the perturbed baryon components with R scaled by D'/D, exactly as in LNG1;
   - V = sqrt(g_obs,true R) x sin(Inc)/sin(i') + N(0, e_V), floored at 1 km/s;
   - g_obs,obs = V^2 / R.

The data are used as they are. Their statistical error is a 1000-draw galaxy bootstrap (seed 2210).

## Joint statistic

The vector is X = (S, R):
- **S** is the OLS slope of log g_obs on log g_bar over points with g_bar < 1e-11 (LNG1's S).
- **R** is the weighted rms of log g_obs about nu_mono(g_bar/a0) g_bar with a0 free (CFG476's rms).

For each model, 200 forward mocks give the median X_m and the covariance C_m. The data give X_d and a bootstrap
covariance C_d. Then:

- chi2 = (X_m - X_d)^T (C_m + C_d)^-1 (X_m - X_d), with 2 dof;
- z_joint = the two-sided Gaussian z of p = chi2.sf(chi2, 2);
- z_S and z_R are reported separately.

The seeds are FIRE 2201, form B canonical 2221, form B alt 2222.

## Published-fit suites (NIHAO, EAGLE/APOSTLE): scatter only, labelled

There are three mass bins in M*: < 10^9, 10^9-10^10.3 and > 10^10.3.

1. Per bin, form B's forward mocks give the error-only scatter R_err,bin (form B's own intrinsic scatter is zero).
2. The suite's predicted observed scatter is sqrt(sigma_suite,bin^2 + R_err,bin^2). The data's per-bin R is the CFG476
   rms over that bin's points, with a0 fixed at the full-sample best value.
3. Per bin, z = (predicted - data) / sqrt(boot^2 + mock^2), combined over the bins as a chi2.
4. The slope is NOT scored for these suites ("slope not published"). So a published-fit suite cannot be a no-go
   by itself. It enters only as a possible escape: if its scatter is consistent (|z| < 2 in every bin), it counts as
   "passes scatter, slope untested".

## Words

1. **LCDM.** For every scored suite, z_glob = the two-sided z of 1 - (1 - p_joint)^45. Here 45 = the 15 tensions of
   LNG1's SURVEY x 3 suites.
2. **After escapes,** LCDM's number is the SMALLEST z_glob over the scored suites:
   - **NO-GO** at >= 5;
   - **STRONG TENSION** at 3-5;
   - **TENSION** below 3, written "TENSION (consistent)" below 2.
3. **Escape rule, stated plainly in the result.** If ANY published LCDM suite passes both slope and scatter
   (|z_S| < 2 and |z_R| < 2), the result says "a published LCDM suite passes both; the no-go fails".
   - A published-fit suite that passes the scatter, with its slope untested, is reported as an open escape. No NO-GO
     word may then be written without the line "unless NIHAO/EAGLE's unpublished slope fails".
4. **Form B.** Scored with the same forward model on the full SPARC sample and on FIRE's matched subset, per footing:
   PASSES at z_joint < 2, TENSION at 2-3, FAILS at >= 3.

## Controls and twins

- **K1.** The data's S and R on the full sample equal LNG1's (0.6046, 0.0994).
- **K2.** The FIRE reduction recovers M200c within 10 % of the release's stated M_vir/1.2 for m11h. If that number is
  not in the release, the result reports the recovered values and states that no comparison was possible.
- **K3.** With nuisances off and e_V -> 0, form B's mock R -> 0 within 0.005 dex.
- **T1 (null twin).** One FIRE forward mock (seed 2290) is scored as the data. FIRE must read z_joint < 2.
- **T2 (detection twin).** One form-B canonical forward mock (seed 2291) is scored as the data. Form B canonical must
  read z_joint < 2.
- **E (error-model check, reported).** Form B's forward R set against the data's R. If form B's forward R is below the
  data by more than 0.03 dex, the error model under-predicts scatter. The result then says so, and treats every
  suite's R deficit as possibly an error-model artefact.

If K1, K3, T1 or T2 fails, the result is BROKEN and no word is written.

## Variants (reported; a variant that changes the word makes it FRAGILE)

- V1: all gas in g_bar.
- V2: radii 0.02-0.1 R200c.
- V3 / V4: slope threshold 5e-12 / 2e-11.
- V5: Q <= 1.
- V6: matching on M_bar alone.

## Disk and transfer rule

- One snapshot at a time. Each is deleted after its profile file and hash are written.
- If free disk falls below 150 GB, stop. The Gaia DR4 release chain may need up to 300 GB.
- The work stays inside this lane's folder.
