# TAS1 frozen criteria: a gravitating shell at turnaround (Carl's "bubble"), fitted on G13a, predicting G11a

2026-12-08. Committed alone, before any shell number is computed. kappa = 1/2 and 5.41 FITTED. Footings (canonical a0
9.3603e-11, alt 1.1312e-10) never pooled. Cold dark energy is a gravitating field component, never a particle.
**Adopts nothing; changes no gate word.** A phenomenological kill test: no action is built here.

## 0. The idea, in Carl's words (2026-12-08)

> "you know how the earth has a polar ends and like it keeps us safe from stuff in space? what if universes have this
> and it makes larger when its a cluster like a bubble we sit in that gives the shear"

**The reading tested (the coordinating session's).** A magnetopause-like boundary layer where a bound system's field meets
the cosmic background, at turnaround (infall meets the Hubble flow). To produce lensing shear it must gravitate. It is
modelled as a thin gravitating shell.

## 1. What the record already says (read before writing this file)

- **G13a** (ZN4, RTG13): G-OUT-M3, the outer band (1.42-2.06 and 2.06-3 Mpc) of the heaviest MGAS500 tercile (109 eRASS1
  clusters, KiDS-1000 shear). Z = (A - pred) / s, line Z <= 2 in both h cells (0.672, 0.686) at a graded f* (0.034,
  0.0615). Form B: +4.408 / +4.074 (f* 0.034), +4.130 / +3.809 (f* 0.0615), canonical; alt +4.407 / +4.070 / +4.129 /
  +3.805 (RTG13 section 2). Data above form B. RTG13's SI check: ratio 1.55 at 1.71 Mpc, 2.21 at 2.49 Mpc (h 0.672);
  excess +3.71e-2 +- 1.2e-2 and +4.80e-2 +- 9.4e-3 kg m^-2 (h 0.672), +3.13e-2 +- 1.2e-2 and +4.44e-2 +- 9.3e-3 (h 0.686).
- **G11a** (FBR1, AMENDMENT A2 fix, rule 6 at P9, variant c, CENTRAL corner): logA per group, positive = model short of
  data. Canonical 0.08-0.13 +0.036, 0.15-0.25 +0.028, 0.28-0.45 +0.052, **0.5-1.1 +0.142 (+6.2 sigma)**, **1.3-2.7
  -0.316 (-8.6 sigma)**, chi^2 319.0 / 48. Alt -0.003, +0.009, +0.043, **+0.139 (+6.0)**, **-0.317 (-8.6)**, 316.9 / 48.
  (LFX1's ISO1 chain, +0.185 / +0.181 at 0.5-1.1, is a different neighbour chain: not graded here, quoted beside.)
- **LCDM beside (LFX1):** G13a unfitted LCDM Z -1.09 / -1.30 PASSES (FRAGILE: (1-b) 0.8 gives -5.08); G11a LCDM CENTRAL
  chi^2 8954, -0.46 to -0.63 dex over in every group, FAILS.
- **DR6** (two-halo / correlated term on the cluster keys): 3-11 % of pred, against the +27 % needed.

### 1a. Turnaround radii from the record's own constructions (read, not shell numbers)

- **Clusters:** ZN4's harness carries r_ta per cluster (X30 `r_ta_com`, delta_ta = 5.55 on the mean matter density,
  M = (Omega_m / Omega_b) M_b(<r_ta), iterated with GC2's gas tail). Read from LFX1's committed cache
  (`cache_g13a/PRI_0.034.json`, h 0.672): M3 median **7.85 Mpc** (16-84 %: 6.87-9.50; range 5.82-14.41); M2 6.03; M1 3.95.
  h 0.686: 7.72 / 5.94 / 3.88.
- **KiDS lens bins (G11a):** FBR1 A2 (`fbr1_g11a_audit.out`, rule 6's layout x_ta r_M): bins 1-4 **0.691, 1.004, 1.214,
  1.412 Mpc** (both footings).
- **So the coordinating estimate (about 3 Mpc for M3, about 1 Mpc for galaxies) holds for galaxies, not for M3.** M3's
  outer band sits at R / r_ta 0.18-0.38; G11a's 0.5-1.1 Mpc group at 0.35-1.6 and its 1.3-2.7 Mpc group at 0.9-3.9.
  The two shortfalls are not at one fraction of r_ta. This is stated before any shell number.

## 2. The model (at most two free numbers)

- Shell radius **r_s = f_s x r_ta**, with each system's own r_ta as its grader computes it (cluster: `pp["rta"]`; lens:
  `x_ta r_M` of its layout node).
- Shell mass **M_s = eta x M_ta**, M_ta = the system's total mass inside its own turnaround radius in its own grader
  (cluster: `Mfair + M_b(<r_ta)`, MA1's `Mta`; lens: `M_b (1 + X)`, the layout's charge at x_ta). **Why total, not
  baryons:** the boundary is where the whole system's field meets the background, and the field is sourced by the
  total. For clusters the choice is a constant factor (Mfair = 5.364 M_b, so M_ta = 6.364 M_b); for lenses it is not
  (1 + X varies with mass). The baryon normalisation, eta_b M_b with eta_b = 6.364 eta (equal on M3), is run once on
  G11a at the fitted point as a READING (no word).
- **Profile:** a top-hat shell of uniform density between r_s (1 - w/2) and r_s (1 + w/2), **w = 0.2**, added to the
  enclosed-mass function M(<r) that each grader projects (step: zero inside, M_s outside). Every system carries its
  shell: in the cluster grader, the cluster path and the X-COP path; in the lens grader, the lens, its neighbours (a1),
  and the host term, as each calls the form-B mass function. Neighbours that FBR1 A2 reduces to baryons-only points
  (inside the lens's r_ta) carry no shell (they are no longer separate systems there).
- **Closed forms (derived in RESULT.md, checked in K1).** Thin shell, x = R / r_s:
  - R < r_s: Sigma = M_s / (2 pi r_s^2 sqrt(1 - x^2)); M_2D = M_s (1 - sqrt(1 - x^2));
    DeltaSigma = M_s / (pi R^2) (1 - sqrt(1 - x^2)) - Sigma, which is NEGATIVE (about -M_s x^2 / (8 pi r_s^2) at small x).
  - R > r_s: Sigma = 0, DeltaSigma = M_s / (pi R^2).
  - Top-hat thick shell = uniform sphere (r_2) minus uniform sphere (r_1) at one density rho;
    uniform sphere of radius a: M_2D = M (1 - (1 - R^2/a^2)^{3/2}), Sigma = 2 rho sqrt(a^2 - R^2) inside a.
- **By-hand expectation, stated before any number:** a gravitating shell LOWERS DeltaSigma inside its radius and adds
  M_s / (pi R^2), falling as R^-2, outside it. To raise M3's outer band the shell must sit inside about 1.4 Mpc, i.e.
  f_s <~ 0.18 on M3; at that f_s the lens shells sit at 0.12-0.25 Mpc and add M_s / (pi R^2) at every larger radius,
  which raises 1.3-2.7 Mpc, where form B is already over by 0.32 dex. The excess in the data rises outward (RTG13); a
  shell's outside term falls (ratio (1.711 / 2.488)^2 = 0.47). Expected word: NO SHELL FITS or SHELL FITS CLUSTERS
  ONLY.

## 3. The fit (G13a sample only) and the prediction (G11a, no refit)

**Grid (frozen):** f_s in {0.05, 0.075, 0.10, 0.125, 0.15, 0.175, 0.20, 0.25, 0.30, 0.40, 0.50, 0.75, 1.00, 1.25};
eta in {0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0}. 98 shells plus eta = 0. eta >= 0 only (a negative-mass shell is not
graded; stated as a limit).

**Cluster runs.** ZN4's grader text driven as RTG13 / LFX1 drive it (`rtg13_grade.py` pattern), GS4's measured gas
+0.005, both f*, both h cells, both footings read side by side from the same run. Per f*:
- **Run S (shear grid):** one run in which `dvecN` evaluates the base mass and the base plus each grid shell for every
  cluster; the 15 keys' preds for each shell are computed by a copy of `grade_clusters`' own pred block (lines 208-227 of
  X73) from those vectors. K0 requires this copy to return the grader's own preds at eta = 0 exactly.
- **Run X (full, single shell):** the shell also enters the X-COP path; returns X-COP mean / rms and all keys from the
  grader itself.

**Admissible point** (per f*, per footing): (a) no key other than G-OUT-M3 newly over |Z| > 2 relative to eta = 0 (Run S);
(b) X-COP still passes ZN1's line (|mean| <= 0.05, rms <= 0.10) in Run X; (c) Run X's G-OUT-M3 Z equals Run S's to 1e-6.

**Fitted point** (per f*, per footing): chi^2_15 = sum over the 15 keys and both h cells of Z^2. Among grid points meeting
(a) and G-OUT-M3 Z <= 2 in both h cells, the smallest chi^2_15 that also passes (b); if none meets M3's line, the
smallest chi^2_15 meeting (a) and (b). Candidates are tried in chi^2_15 order, at most 8 Run X per f*; the trials are
reported.

**Cluster leg (per footing):** PASSES if at a graded f* the fitted point has G-OUT-M3 Z <= 2 in both h cells (one-sided,
as RTG13) and is admissible. The G11a prediction uses that f*'s fitted (f_s, eta) (if both f* pass, both are
predicted; the word needs one); if neither passes, f* 0.034's fitted point is predicted, as information.

**G11a prediction:** FBR1 A2's harness (`fbr1_g11a_audit.py` construction: KRR1 definitions, a1 line patched, rule 6's
M3, neighbours inside r_ta as baryons only), variant c, the shell added to `M3_formB`, `_cache` cleared. **G11a leg
PASSES** (per footing) if at the CENTRAL corner: the 0.5-1.1 Mpc group is within 2 sigma (KRR1's own group test
|A - 1| <= 2 sigma); AND the 1.3-2.7 Mpc group's |nsig| is no larger than at eta = 0 (8.6 / 8.6, from the run's own K0);
AND no group among 0.08-0.13, 0.15-0.25, 0.28-0.45 moves from inside to outside 2 sigma. chi^2 is reported. Variants m, p
and the FAVOURABLE corner are reported.

## 4. Words, per footing

- **SHELL FITS BOTH:** cluster leg PASSES and G11a leg PASSES.
- **SHELL FITS CLUSTERS ONLY:** cluster leg PASSES, G11a leg fails.
- **NO SHELL FITS:** no admissible grid point puts G-OUT-M3 Z <= 2 in both h cells at either f* (whatever G11a reads).
- **NOT EVALUABLE:** a control (K0, K1, K2) fails, or the MUTATE is not caught.

## 5. Shape test (reported separately, no word)

At each fitted point, the shell's own DeltaSigma at 1.711 and 2.488 Mpc, averaged over M3's 109 clusters (equal
weights, each cluster's own r_s and M_s, thin-shell closed form, centred), in kg m^-2, against RTG13's SI excess above.
Reported: the shell's outer / inner ratio against the observed excess ratio (with its error from RTG13's sigmas, independent),
and each bin's (excess - shell) / sigma. **REPRODUCES** (per h) if the shell's ratio is within 2 sigma of the observed
ratio AND both bins' residuals are within 2 sigma; else **DOES NOT REPRODUCE**.

## 6. Controls, mutation, certificate

- **K0:** eta = 0 reproduces ZN4's committed G-OUT-M3 Z (+4.408134 / +4.073681 / +4.130087 / +3.809013) and every key's
  pred to 1e-9 (Run S's copied pred block and Run X both), alt against RTG13's BASE cache to 1e-9; and FBR1 A2's
  CENTRAL chi^2 (319.0 / 316.9 to rel 1e-9 against `fbr1_g11a_audit.json`, R6cX).
- **K1 (math):** the thick-shell closed form against direct numerical projection (scipy quad of rho along the line of
  sight, then of 2 pi R Sigma) at 12 radii in 0.05-3 r_s away from the edges, relative 1e-4; the thin-shell closed form
  against the thick form at w = 1e-4, relative 1e-4 (|R / r_s - 1| > 0.01).
- **K1-pipe (the graders' projections):** each grader's projection of the shell alone (w = 0.2, centred, no miscentring,
  reduced-shear factor 1) against the thick closed form at its own radii with |R / r_s - 1| > 0.2: cluster (X30's
  `project_floor`, `dsig_from_sig`, `at_bins`) and lens (KRR1's `cyl_from_M3`, `esd_from_M2`), line 2 % (magnitude
  relative to M_s / (pi R^2)). **Pre-registered fallback:** if the cluster projection misses 2 %, the shell's DeltaSigma is
  added in `dvecN` from the thick closed form at the bin centres (times the base's reduced-shear factor, centred), and
  the words read on that route; the X30 route is reported beside. If the lens projection misses, NOT EVALUABLE.
- **K2 (planted shell):** in Run S, mock measured amplitudes = the preds of the planted shell (f_s 0.15, eta 0.2), same s;
  the grid fit returns (0.15, 0.2) with chi^2 0 (noiseless) and the next-best chi^2_15 is reported. Also a planted shell
  in the lens harness (f_s 0.5, eta 0.2): ESD with the shell minus without, at the 15 radii, against the closed form
  through the harness's own projection (K1-pipe's line).
- **MUTATE:** a shell inside R_3 and inside X-COP's measured radii, f_s 0.10 at eta 0.5 (r_s about 0.4-0.8 Mpc on X-COP's
  clusters), in Run X. **Caught** if X-COP's mean or rms moves by more than 0.01 from eta = 0 (the claim "inside r_s
  nothing changes" is then shown to be the code's, not assumed). Not caught -> NOT EVALUABLE.
- **Lean:** `TAS1.lean` certifies the word logic from the printed booleans and rational Z's (exit 0);
  `TAS1_MUTATE.lean` flips one word and must fail (exit 1). Lean checks the bookkeeping, not the numbers.

## 7. The physics bill (stated in RESULT, with numbers at the fitted point)

- The shell's surface density M_s / (4 pi r_s^2) and energy density, for M3's median cluster and each lens bin; the
  tangential stress a static shell needs, T = Sigma_s g r_s / 2 with g = G (M_ta + M_s / 2) / r_s^2 (Newtonian thin
  shell), and what could hold it: the khronon / clock field meeting the Hubble flow is the candidate; nothing is built.
- X-ray, SZ, CMB: whether such a shell would show if baryonic (its gas mass against eROSITA / Planck limits, stated
  qualitatively with the mass) and what remains if it is dark (lensing only: CMB lensing and galaxy-matter correlations
  at 1-10 Mpc).
- **Cosmic budget:** Omega_shell = eta x Omega_m x F, F = the fraction of matter inside some system's turnaround radius,
  bracketed F in [0.3, 1]; reported against Omega_m and Omega_DE, both footings' backgrounds.
- **The LCDM comparison** beside: LFX1's G13a (Z -1.09 / -1.30, FRAGILE) and G11a (chi^2 8954, FAILS) numbers.

## 8. Running

Single thread, `nice -n 15`, one job at a time (HCR1, TWR1, CSC1 running). Pinned inputs (sha256, first 16 hex; checked
by the scripts before any run; a mismatch stops the lane):

| file | sha256 (16) |
|---|---|
| rebuild_2026_10_22/ZN1_zooms_to_z0/zn1_grade.py | 29bec3863a2476b3 |
| rebuild_2026_10_22/ZN1_zooms_to_z0/zn1_def.py | 1343611501879f94 |
| rebuild_2026_10_22/ZN3_native_shape_at_1e15/zn3_def.py | 493edf0309d1b49c |
| rebuild_2026_10_22/ZN4_cluster_resolution/zn4_shapes.json | 3f979d4fe532998e |
| rebuild_2026_10_22/ZN4_cluster_resolution/zn4_results.json | b2e35807019d25e2 |
| rebuild_2026_10_22/X73_smooth_core_all_measured/x73_all_measured.py | 7b11d546fbcde42e |
| rebuild_2026_10_22/X74_all_measured_native_cf/x74_native_cf.py | 424b59a6ada48d5d |
| closure_2026_11_24/KRR1_kids_large_radius_reread/krr1.py | a72076829adbd36f |
| closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py | d270e09ce5e4e716 |
| closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz | 6865f23dafcf5387 |
| closure_2026_12_03/FBR1_form_b_rows_at_p9/fbr1_g11a_audit.py | da24d8f8f2fb496c |
| closure_2026_12_03/FBR1_form_b_rows_at_p9/fbr1_g11a_audit.json | d739578ab2bfb947 |
| closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_grade.py | 4e48b0e6b4278c40 |

Departures, if any, go in `DEPARTURES.md`, dated, before the number they touch is read.
