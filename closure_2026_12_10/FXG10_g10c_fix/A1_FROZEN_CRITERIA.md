# FXG10 A1 FROZEN CRITERIA: two non-local G10c keys (large-scale tide, formation epoch)

2026-12-11. Committed alone, before the A1 script, Lean file or graded number. Carl's decision (2026-12-11): keep pushing;
data decide. The keys were proposed by an outside model (read as data). Information only: adopts nothing, changes no gate
word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. No network; nothing fetched.

## Step 1: disk inventory (done before freezing)

| input | on disk? | where |
|---|---|---|
| 2M++ galaxy catalogue (positions, Ks, redshifts) + MCXC | yes | sibling `gext_vectors_2026/data/raw/` (2mpp_vizier.tsv, mcxc.tsv), the Chae-style estimator used by EFH1 |
| per-HUD neighbour distances from that catalogue (d_host, d_clu, d_gal11, is_sat, delta5) | yes | `deepseek_push/AGENTS_2026_12_10/G10C_ENV/env_table.csv` (DeepSeek's G10C_ENV, read as data) |
| reconstructed 2M++ density / velocity / tidal grid (Carrick et al. 2015) | **no** | |
| Cosmicflows-4 reconstructed grids (density, velocity) | **no** (only the CF4 distance table, J/ApJ/944/94) | `_external_data/cosmicflows4/` |
| GC specific frequency, stellar ages, [alpha/Fe] for the 105 HUDs | **no** | only Leisman g-r colours and DR10 g-r (graded by AGE1 and G10C_ENV) |

Seen before freezing (not blind): G10C_ENV's HUD columns, nearest host d_host min 0.47 Mpc, median 3.4 Mpc; nearest
log M* >= 11 galaxy min 2.4 Mpc, median 8.4 Mpc; is_sat = 1 for 9 of 105. FXG10 median R_out 30.1 kpc, g_obs 3.91e-12
m/s^2, r_ta 810 kpc. Order-of-magnitude tide ratios from section 0 of my own working (T R_out / g_obs ~ 2e-4 for the mean
field at delta = 1).

## Step 2: what action (A) predicts

**Key 1, tide q_tid.** In the held (law) branch, the static clock / phantom solution is unique given the baryons and the
boundary data (ELV2 (B), DRV1 `stationary_unique`). A large-scale tide enters only as (i) an added acceleration T r
inside R_out, and (ii) a quadrupole perturbation of the boundary data at r_ta.
- (i) With epsilon = T R_out / g_obs, the force changes by at most epsilon g_obs, and form B's |dln nu / dln y| <= 1/2.
  So |Delta D| <= log10(1 + 1.5 epsilon).
- (ii) Linearising deep-MOND about the monopole, the regular l = 2 interior mode goes as r^s with 2 s^2 = l (l + 1), so
  s = sqrt 3. An O(1) boundary quadrupole at r_ta reaches R_out reduced by (R_out / r_ta)^sqrt3.
- The first-order quadrupole averages to zero over orientation, so (A) gives no sign at first order. A systematic sign
  appears only at second order, epsilon^2.
- Free branch (dust): tidal stripping acts outside the tidal radius r_t = (G M / T)^(1/3). Charge inside R_out is
  untouched while r_t > R_out.

**Key 2, formation epoch theta(z_form) = 3 H(z_form).**
- Held branch: the layout is unique given the baryons and the boundary, so it has no history dependence.
- Free branch: N is conserved and the share is cosmic (DJN1). No theta enters the captured charge.
- A theta-keyed capture is therefore a new term. Its smooth class m(theta_e) is TKS1's, CLASS CLOSED (A1). (A) gives no
  dependence.

## Frozen test (key 1, both footings)

Per HUD: T_max = 2 G M_cap / d^3 summed over the nearest host and nearest cluster, plus the mean-field term
Omega_m H0^2 / 2 x delta_cap.
- Host: d = 10^d_host Mpc, M_cap = 10^12.5 Msun.
- Cluster: d = 10^d_clu, M_cap = 10^15 Msun.
- delta_cap = 3.
- H0 = 67.4 km/s/Mpc, Omega_m = 0.315.
- Generous caps on purpose.

From these:
- epsilon = T_max R_out / g_obs, with R_out and g_obs from LAW1 rows (the G10c rows).
- Bound (i) = log10(1 + 1.5 epsilon).
- Bound (ii) = (R_out / r_ta)^sqrt3, with r_ta from BFG1's rgk1 layout. Taken as an O(1) relative force change, so
  bound (ii) in dex = log10(1 + (R_out / r_ta)^sqrt3).
- Lift bound = bound (i) + bound (ii).

**Word:**
- **KEY FOUND** (as an (A) prediction) only if the median HUD's lift bound reaches the needed lift, -0.10 minus the
  record HUD median (+0.547 canonical, +0.586 alt).
- **NO KEY** if it does not.
- Key 2: **NOT EVALUABLE** (products missing), and (A) gives no dependence (new assumption).
- No blind cross-match of q_tid against D is run. (A) gives no sign at first order, so a correlation search would test a
  new assumption, not (A). That choice belongs to the lead and Carl.

**Controls:**
- K0: the LAW1 HUD medians reproduce -0.6466 / -0.6862.
- K1: 105 HUDs join env_table by name.
- MUTATE: M_cap x 1e6 and delta_cap x 1e3 must raise the median lift bound by more than 10x. Bite, one-sided.
- Lean: 2 s^2 = l(l + 1) at l = 2 gives s^2 = 3; the word arithmetic; a twin that fails.

**Prior:** NO KEY 0.97. Key 2 NOT EVALUABLE 0.99.

## Products a fetch would need (listed for the lead; nothing fetched)

- Carrick et al. 2015, MNRAS 450, 317: 2M++ reconstructed density and velocity grids, public download from the authors'
  2M++ page. Two 3-D grids, order 100 MB. Academic use with citation.
- Cosmicflows-4 reconstructions: Courtois et al. 2023, A&A 670, L15; Hoffman et al. 2024, MNRAS 527, 3788. Grids via
  the Extragalactic Distance Database / cosmicflows pages, order 100 MB to 1 GB. Academic use with citation.
- Formation epoch:
  - GC counts need HST or deep ground imaging of each HUD. As far as the record knows, no catalogue covers the ALFALFA
    HUDs; the published UDG GC samples are mostly cluster UDGs.
  - Ages and [alpha/Fe] need integral-field spectroscopy (KCWI / MUSE). It exists for a handful of UDGs, not this sample.
  - A network literature search would confirm both. Sizes and licences must be checked at the source.
