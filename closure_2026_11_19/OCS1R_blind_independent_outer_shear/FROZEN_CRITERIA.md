# OCS1R_blind_independent_outer_shear: frozen criteria (written before any model is computed against these data)

BLIND re-grade. Not read: `closure_2026_11_19/OCS1_*`, `RT20_*`, `SHP20_*`, any memory folder, or their git history. Read: CJ1 scorecard row 20; M3A1, ZN4, ZN1, ZN3, FR1, OTA1, X73 / X74 / X30 / X2 code. kappa = 1/2 and X (NAT_RRAT 5.2715) are FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Nothing here says the data favour the framework over LCDM.

## Question
Row 20 (outer cluster shear) FAILS on the record's eRASS1 x KiDS-1000 stack: in the M3 tercile the 2.06-3 Mpc bin sits above form B (M3A1: A 1.61 against pred 0.93, about +0.24 dex). Does the same failure appear on two independent HSC-Y3 cluster stacks?
- **ACT**: ACT DR5 SZ clusters x HSC-Y3, arXiv 2407.08201, fig. 7 (three redshift bins, 18 radial bins 0.1-100 h^-1 Mpc, comoving, h 0.7, random-subtracted).
- **Planck**: Planck PSZ2 clusters x HSC-Y3, arXiv 2606.17984, figure `single_mass_bin_NFW_vs_DE.pdf` (random-subtracted stack of 19 clusters, z_stack 0.25, comoving, h 0.7).

## Data (extracted before this file; no model compared)
No tables are published. Points come from the vector PDF figures in the arXiv sources (`scripts/extract_data.py`, PyMuPDF drawing list): marker-bbox centres for the values, same-colour vertical error-bar ends for the errors, axes calibrated on major ticks (fit residual <= 0.004 pt; 1 pt = 0.007 dex in x on ACT, 0.015 dex in y on ACT, 0.004 / 0.013 dex on Planck). Extraction error is negligible against the statistical errors (well under 0.01 dex). K-EXT2 (run at extraction): the linear midpoint of every unclipped error bar equals the marker centre to 2.5e-6 dex, so the bars are symmetric in linear units, as both papers plot. Clipped bars (lower end off the log axis) use the upper half-length; none falls inside a window below.

## Form B's prediction: the record's own code
The graded chain of row 20: ZN1's `zn1_grade.py` with M3A1's patches (as OTA1's `ota1_grade.py` loads it), gas +0.005 (GS4), ZN4's shapes (`ZN4_cluster_resolution/zn4_shapes.json`) with ZN3's shape interpolation (`zn3_def.py`), ZN1's `zn1_fn` in "fs" mode (`zn1_def.py`), X74 / X73's baryons: X30's `gas(Mg500, R500, "P")` (beta 2/3 model, r_c 0.15 R500), stars (1 + f*), GC2's tail (`_gc2_ext`, slope 2.7774425603108597 beyond R500, counted to the self-consistent r_ta, flat beyond), Mfair = NAT_RRAT x M_b(< r_ta), native background. Lensing mass = M_b(r) + M_c(r) (route E: Newtonian, no law force on the cluster path). Mode BASE (no OTA1 wrapper): this is what row 20 grades. Driver: `ocs1r_formb.py` (this folder), which runs the record's harness unchanged and, at the end of the same process, calls the same functions (`gas`, `_gc2_ext`, `r_ta_com`, `zn1_fn`) for each external cluster. Outputs only in this folder.

## Known answers (failure of any = NO VERDICT for the lane)
- **KA1**: the run reproduces G-OUT-M3 (canonical) pred 1.040 at f* 0.034, h 0.672 (to 0.001), and Z +4.408 / +4.074 (f* 0.034) and +4.130 / +3.809 (f* 0.0615), |d Z| <= 0.01.
- **KA2**: M3's prediction in the outermost bin (2.06-3 Mpc; bin edges printed from the record's own grid) equals M3A1's post-result 0.93 to 0.01 (canonical, h 0.672, f* 0.034).
- **KA3**: the external path (my inputs into the record's functions) reproduces the grader's own per-cluster lensing mass M_b + M_c on the grid, for every M3 cluster (canonical, h 0.672), to 1e-9 relative.
- **K-PROJ**: my projection (M(r) -> Delta Sigma(R), wide grid) agrees with the record's `dsig_from_sig(project_floor(rho))` on the same rho at 0.5-3 Mpc to 1 %.
- **K-NFW**: my projection of an NFW mass profile matches the analytic NFW Delta Sigma at 0.3-5 Mpc to 0.5 %.
- **K-EXT1**: from the extracted ACT points and the extracted ACT best-fit curve, (obs - model) / err reproduces the residual panel of fig. 7 at every bin in 0.3-10 h^-1 Mpc to |d| <= 0.15.

## External cluster inputs (frozen)
- Masses are the SZ masses, read as hydrostatic-scale M500c (Planck PSZ2 and ACT UPP masses are calibrated on X-ray hydrostatic masses). h^-1 Msun converted at h 0.7. R500 from M500 and rho_c(z) in each paper's cosmology (Planck: Omega_m 0.3, h 0.7; ACT: Omega_m 0.279, h 0.7).
- **Planck**: the 19 clusters of the paper's table 1 (z, M_SZ). PSZ2 G235.96+38.21 has no mass: primary = the median M_SZ of the other 18; bracket = left out of the model stack.
- **ACT**: no cluster list is published. Per redshift bin: z_eff 0.324, 0.567, 0.878 (the paper's representative lens redshifts) and mean SZ mass 2.41, 2.39, 2.09 x 10^14 h^-1 Msun. Primary: one cluster at the mean mass and z_eff. Brackets: (i) lognormal mass spread sigma_ln 0.3 with the same mean (7-point Gauss-Hermite), (ii) z spread: 5 equally spaced z across the bin, equal weights.
- **Gas, primary: FR1's frozen hydrostatic line H** (`FR1_fair_share_retention/fr1_line.out`): lg[M_gas500 (1 + R_nat) / M500] = -0.1213 + 0.2192 (lg M500 - 14.5), M500 in Msun at h 0.7, R_nat = 5.2715. Gas +0.005 is NOT applied (it is a KiDS-eRASS1 cross-calibration).
- **Gas brackets** (each reported; FRAGILE rule below): H intercept -0.04 and +0.04 dex (FR1's own estimate of the line's real error near M3's mass); H at the lensing-calibrated mass (Planck M_SZ / 0.73; ACT M_SZ x 1.3, 1.6, 1.6); line W (FR1: a -0.3209, b +0.2629, lensing-tied masses) at the lensing-calibrated mass.
- Stars: (1 + f*), f* 0.034 and 0.0615 (the record's two cells).
- Stack: per cluster, Delta Sigma_com(R_com) = Delta Sigma_phys(R_com / (h (1 + z))) / (h (1 + z)^2), averaged with weights. Planck primary weights w ∝ chi_l^-2 Integral n(z_s) Sigma_cr,com^-2(z_l, z_s) dz_s over z_s > z_l + 0.2, n(z) ∝ z^2 exp[-(z/0.567)^1.5] (median 0.8); bracket equal weights. No miscentring, no reduced-shear term, no two-halo term on form B (as in the record's chain at these radii; M3A1: miscentring does not matter at 1.42-3 Mpc).
- h cells: the data's distances are taken at h 0.672 and 0.686 (the record's two cells): R_phys = R / (h_cell (1 + z)), Delta Sigma_phys = Delta Sigma x h_cell (1 + z)^2 (equivalently the model is mapped into comoving h-units with h_cell). Masses stay at their h 0.7 values. Four cells: f* {0.034, 0.0615} x h {0.672, 0.686}.

## Statistics (per dataset; ACT per redshift bin, then combined by inverse variance across the three independent bins)
Radial windows in physical Mpc at the stack's effective redshift (Planck 0.25; ACT 0.324 / 0.567 / 0.878): a data bin is in a window when its centre is.
- **Outer residual** r_out = inverse-variance mean of lg(Delta Sigma_obs / Delta Sigma_B) over **2.0-3.0 Mpc**; sigma_i = err_i / (Delta Sigma_i ln 10), diagonal. Z_out = r_out / sigma_out.
- **Log slope over 1-3 Mpc**: weighted least-squares slope of lg Delta Sigma on lg R for the data, the same fit to the model at the same R; d_s = s_data - s_model, Z_s = d_s / sigma_s.
- **Normalised outer residual** r_norm = r_out - r_mid, r_mid over **0.5-1.4 Mpc**; sigma_norm in quadrature (independent bins); Z_norm.
- Reported, not graded: outer window 1.4-4.2 Mpc; correlated errors rho_ij = 0.3^|i-j| between bins (GLS means and slope).

## Words (per dataset, all four cells)
- **PASSES**: |Z_out| <= 2 in all four cells.
- **STILL FAILS**: Z_out > +2 in all four cells (data above form B outside, row 20's direction). **STILL FAILS (OVER)**: Z_out < -2 in all four cells.
- **NO VERDICT**: cells disagree; or a known answer or check above fails; or the LCDM sanity key fails on that dataset; or a window holds no usable point.
- **Shape line** (does the row-20 SHAPE failure replicate?): **SHAPE FAILURE REPLICATES** if Z_norm > +2 in all four cells; **SHAPE FAILURE DOES NOT REPLICATE** if |Z_norm| <= 2 in all four cells and the injected twin (below) has power; **NO POWER** if the injected row-20-sized shape gives Z_norm < 2; otherwise **SHAPE CELL-DEPENDENT**. The 1-3 Mpc slope is reported beside it (Z_s, sign).
- **[FRAGILE]**: appended to a word if any single bracket (gas -0.04, +0.04, H at lensing mass, W at lensing mass; Planck equal weights, Planck missing-mass cluster left out; ACT mass spread, ACT z spread; wide outer window; correlated errors) changes the word.

## Reference and sanity key: LCDM
NFW + two-halo term at each paper's calibrated mass: Planck M200m = 6.21 x 10^14 h^-1 Msun at z 0.25 (the paper's Dark Emulator single-bin mass, which includes the two-halo term); ACT M500c = 2.41 x 1.3, 2.39 x 1.6, 2.09 x 1.6 x 10^14 h^-1 Msun at z_eff, converted to M200m. Concentration: Diemer & Joyce 2019 (colossus); two-halo: Tinker 2010 bias x the projected linear matter correlation function (colossus), in each paper's cosmology (Planck sigma8 0.85, n_s 0.9645, Omega_b h^2 0.02225; ACT sigma8 0.82, n_s 0.97, Omega_b 0.046). Graded with the same statistics. **Sanity key**: on each dataset (ACT combined), LCDM must give |Z_out| <= 2 and |Z_norm| <= 2 at h 0.7; if not, that dataset is NO VERDICT. Also reported: the paper's own extracted best-fit curve through the same statistics.

## Twins (must bite)
- **NULL**: synthetic data = form B's own stacked prediction with the real errors: r_out, r_norm, d_s = 0 to 1e-9.
- **INJ**: synthetic data = form B x 10^(0.24 w(R)), w = 0 at R <= 1.4 Mpc, 1 at R >= 2.06 Mpc, linear in lg R between (the row-20 shape): must return r_norm = +0.24 to 0.01. Its Z_norm is the dataset's power for the shape line.
- **NOCOLD**: form B with the cold share switched off (baryons only) must move r_out by at least 0.3 dex (shows the prediction reaches the statistic).

## Expectation on record (before any number)
These are massive clusters (M500 4-8 x 10^14 Msun), heavier than M3 (lg M500 about 14.35). At M3 the record's form B falls below the data at 2-3 Mpc by about 0.24 dex. I expect form B to sit below both HSC stacks at 2-3 Mpc: Planck STILL FAILS (higher S/N per bin near 2-3 Mpc), ACT combined STILL FAILS or NO VERDICT at lower S/N, and the shape line to replicate on Planck, with FRAGILE likely through the gas brackets.

## Runs
Single process, nice 19, one thread, memory under 3 GB. Harness jobs: f* 0.034 and 0.0615 (one each). Outputs only in this folder; downloads only in `_external_data/ocs1r/`. No git add / commit / push.
