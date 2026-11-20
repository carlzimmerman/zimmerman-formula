# SPL1 outer shape on high-S/N published cluster lensing stacks: frozen criteria

Written 2026-11-19 BEFORE any data point was extracted from any figure below and before any model was compared with data. Not blind (RT20, OCS1, OCS1R and SHP20 results were read). kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Nothing here says the data favour the framework over LCDM. The scorecard is not edited; no rule is proposed.

## Question
Row 20 FAILS on the record's eRASS1 x KiDS-1000 stack (tercile M3): the outer Delta Sigma is flat (data slope -0.39 +- 0.33 between the 1.42-2.06 and 2.06-3 Mpc bins, form B -1.34). The anchored residual on that stack is about +0.16 dex against form B (bin 7 minus bin 6, OCS1) and about +0.08 dex against LCDM at catalogue masses (RT20: MID 0.46-1.42 Mpc -0.096 dex, OUTER 1.42-3 Mpc -0.013 dex). Two HSC-Y3 SZ stacks fall as form B predicts (OCS1 / OCS1R, anchored residual within 1 sigma of zero). Here: on the highest-S/N published optical-cluster stacks that reach 3+ Mpc, does the outer SHAPE stay flat or fall as form B predicts, and is the flattening seen on any other KiDS stack?

## Datasets (chosen before extraction; sources downloaded to `_external_data/spl1/`, arXiv e-prints, 22 MB)
| id | paper | figure (vector PDF) | stacks graded | observable, radii | paper's mass |
|---|---|---|---|---|---|
| **KA** (KiDS-1000 shear, different clusters) | AMICO KiDS-1000 splashback, arXiv 2602.07114 | `Figures/measures_vs_models.pdf` (blue g_t points) | 9 stacks (3 z x 3 lambda*); graded: paper mass >= 1.0e14 h^-1 M_sun (6 stacks) | reduced shear g_t, 10 log bins 0.4-5 h^-1 Mpc, physical | Table 1 <M200m> (10^14 h^-1 M_sun), median z |
| **KB** (KiDS-DR3 shear, different clusters) | AMICO KiDS-DR3, Bellagamba et al. 2019, arXiv 1810.02827 | `shear_prof_nov17_noh_01z03z045z06_corrz_clean_array.pdf` (amplitude bins) | 14 stacks; graded: M200c >= 1.0e14 h^-1 M_sun (8 stacks) | Delta Sigma, 14 log bins 0.1-3.16 h^-1 Mpc, physical | Table 2 M200c, z_eff |
| **DY** (DES Y1 shear) | DES Y1 redMaPPer, McClintock et al. 2019, arXiv 1805.00039 | `figures/y1_clust_grid.pdf` | lambda >= 20 stacks (12, semi-analytic errors); graded: M200m >= 1.43e14 M_sun (= 1e14 h^-1 at h 0.7) | Delta Sigma, 15 log bins 0.03-30 Mpc, physical, random-subtracted, NOT boost-corrected | Table posterior_masses lg M200m (M_sun, h 0.7) |

Not graded, with reason:
- ACT-DR5 x KiDS-1000 (Robertson et al., arXiv 2304.10219): figures are raster PNG only, no tabulated profile: NOT EVALUABLE (not digitised).
- AMICO KiDS-1000 counts paper (arXiv 2507.14285, g_t 0.4-3.5 h^-1 Mpc, 6 bins): the same clusters and shear as KA; not independent, not graded.
- HSC-Y1 CAMIRA (Murata et al. 2019, arXiv 1904.07524): no per-stack mean mass is published (mass enters only through the fitted mass-richness relation), and HSC shear is already covered by OCS1 / OCS1R: not graded.
- Stacks below 1e14 h^-1 M_sun: reported only (outside row 20's cluster domain and FR1's gas-line range is thin there).
- Mass-matched subset (reported, graded as a secondary line): stacks with paper M200 >= 3e14 M_sun (M3's median M200c is 5.3e14 M_sun).

## Extraction
PyMuPDF drawing list (OCS1's `tools/pdfvec.py` approach, reimplemented in this folder): marker centres for values, same-colour vertical bar ends for errors, log axes calibrated on major ticks with their printed labels. K-EXT: axis fit residual < 0.01 dex; every panel's point count printed; points with negative values (not drawn on a log axis) are listed as missing. If a panel's band holds no readable point, that stack is NOT EVALUABLE. KA y axis may be linear or log: whichever the figure uses is calibrated. Paper best-fit model curves are extracted where they are single stroked paths (KB, DY) for the K1b check.

## Units and conversions (h 0.7 as the papers)
R_phys[Mpc] = R[h^-1 Mpc] / 0.7 (all three are physical). Delta Sigma scale factors cancel in every shape statistic. DY data are corrected with the paper's own boost model: Delta Sigma_corr = Delta Sigma_obs x B(R), B = 1 + B0 (1 - F(x)) / (x^2 - 1), x = R / R_s, B0 and R_s from the paper's per-stack posterior table (central); bracket: no boost correction.
KA is reduced shear: every model is mapped to g_t = <Sigma_cr^-1> DeltaSigma / (1 - <Sigma_cr^-1> Sigma), <Sigma_cr^-1> over sources n(z) ∝ z^2 exp[-(z/0.50)^1.5] with z_s > z_l + 0.1 (flat LCDM 0.3 / 0.7); bracket: kappa term off (g = gamma).

## Models (identical per stack: median / effective z, paper mass)
- **Form B (primary, the record's chain as row 20 grades it)**: OCS1's `ocs1_formb.py` (read only; route E, ZN4 shapes, zn1_fn "fs" mode; mode BASE, no OTA1 wrapper), via `spl1_formb.py`, which repeats `formb_profile` and also returns Sigma(R) and the baryons-only twin. Input: M500c from the paper mass (NFW, Diemer & Joyce 2019 c, colossus) ; hydrostatic-scale M500_HSE = 0.8 x M500_WL; gas M_gas500 from FR1's line H: lg[M_gas500 (1 + 5.2715) / M500] = -0.1213 + 0.2192 (lg M500_HSE - 14.5); R500 from M500_HSE; then OCS1's distance conversion qd(z, 0.672) (Mgas x qd^2.5, R500 x qd). Stars (1 + f*), f* in {0.034, 0.0615}. Footings: canonical (a0 9.3603e-11) and alt (1.132e-10) give one profile in "fs" mode (OCS1, OTA1); both are reported as the same number.
- **LCDM (twin and known-answer model)**: NFW at the paper's mass and mass definition, c from Diemer & Joyce 2019, plus linear two-halo term (Tinker 2010 bias x projected linear correlation; OCS1's `ds_lin`), colossus planck18.
- **Newton on baryons (twin)**: form B's baryons only (cold share off).
- **Miscentring (applied identically to form B, its twin and LCDM's one-halo term)**: fraction f_off with offsets: DY f 0.25, Gamma(k=2) offsets with scale tau R_lambda, tau 0.17, R_lambda = (lambda/100)^0.2 h^-1 Mpc at lambda 24, 36, 51, 75 by richness bin (the paper's priors); KA and KB f 0.25, Rayleigh sigma_off 0.2 h^-1 Mpc (Bellagamba et al.'s quoted typical values). Brackets: off; doubled severity (f 0.35, scale x 1.5).

## Statistics (per stack, physical Mpc, a bin is in a band when its centre is)
- Band A (anchor) 0.5-1.4 Mpc; band O (outer) 1.4-3.0 Mpc.
- L_X = inverse-variance mean of lg(d / p) over band X, sigma_i = err_i / (d_i ln 10). **Anchored residual r = L_O - L_A**, sigma_r = sqrt(sigma_O^2 + sigma_A^2) x inflation.
- **Local slope** s = weighted least-squares d ln y / d ln R over band O points (needs 2 points; else not reported), for data and model at the same R; Delta s = s_data - s_model.
- Dataset value: inverse-variance mean of r over its graded stacks (stacks treated as independent: flagged, they share sources within a z bin).
- **Covariance**: KB: the paper states off-diagonal terms are consistent with noise and fits diagonal: diagonal used, no inflation (flag). KA (bootstrap covariance, not published as numbers) and DY (semi-analytic covariance, not published as numbers, with large-scale terms): sigma x 1.3. Brackets: inflation 1.0 and 1.5.

## Words (per dataset, on form B BASE, cells f* 0.034 / 0.0615; both footings identical)
- **PASSES** (outer shape falls as form B predicts): |Z_r| <= 2 in both cells.
- **STILL FAILS** (flat like row 20): Z_r > +2 and r >= +0.08 dex (half of row 20's +0.16) in both cells.
- **FAILS STEEP**: Z_r < -2 and r <= -0.08 dex in both cells.
- **NO VERDICT**: cells disagree; |Z_r| > 2 but |r| < 0.08 (significant but smaller than half of row 20's shape); K1 fails on that dataset; injected-twin power Z_INJ < 2 (no power).
- **NOT EVALUABLE**: no readable data in a band.
- **[FRAGILE]**: appended if any single bracket changes the word: gas (H at M500_WL; line W at M500_WL, a -0.3209 b +0.2629; H intercept -0.04 / +0.04; constant f_gas 0.100 and 0.145 at M500_HSE), lognormal mass scatter sigma_lnM 0.4 (5-point Gauss-Hermite, mean preserved), miscentring off / doubled, form B + LCDM's two-halo term (ceiling for neighbours), KA kappa term off, DY boost correction off, covariance inflation 1.0 / 1.5.
- Reported beside the word: LCDM's r and Z (data-side "flattening" line), Newton-on-baryons' r, the data's local slope with form B's and LCDM's, the per-stack table, the mass-matched subset.
- **KiDS line**: "KiDS FLATTENING SEEN" on KA or KB if its word is STILL FAILS; "and not form B's alone" if LCDM's r there is also > +0.05 dex with Z > 2. Otherwise "NOT SEEN".

## Checks
- **K1 (known answer, per dataset)**: LCDM at the paper's mass reproduces the paper's own fit: combined |Z_r(LCDM)| <= 2 and |L_A(LCDM)| <= 0.15 dex (KA: the level is in shear units, so L_A is checked only through the per-stack spread, not the absolute; KB / DY in M_sun / pc^2 with h-units handled). K1b (reported): the extracted paper best-fit curve through the same statistic agrees with my LCDM r to 0.05 dex. K1 failure = NO VERDICT for that dataset.
- **K-FB**: `spl1_formb.profiles` equals OCS1's `formb_profile` Delta Sigma to 1e-9 (finite points).
- **NULL**: data replaced by form B's own prediction: r = 0 to 1e-9.
- **INJ**: data = form B x 10^(0.16 w(R)), w = 0 at R <= 1.4 Mpc, 1 at R >= 2.06, linear in lg R between (row 20's shape): recovered r equals the analytic band mean of 0.16 w to 1e-6; its Z is the dataset's power.
- **MUTATE (must bite)**: data radii read as comoving (R x (1 + z)): the combined form B r must move by >= 0.02 dex on each dataset. If it does not bite, the dataset's word is NO VERDICT.

## Hand estimate (before any number)
At 1e14-1e15 M_sun and 1.4-3 Mpc, NFW alone falls with slope about -1.2 and the two-halo term flattens LCDM to about -0.9 to -1.1 (more for the lower masses and higher z). Form B's base chain has no two-halo term and falls nearly as a point mass beyond R2 (SHP20), slope about -1.3 to -1.6. Expected: r(form B) about +0.05 to +0.15 dex on all three datasets (from the two-halo term and lower masses), likely STILL FAILS or NO VERDICT on DY and KA at their S/N, with [FRAGILE] through the "+2h" bracket; r(form B + 2h) about +0.0 to +0.08; r(LCDM) about 0 +- 0.03 (the papers fit LCDM-like profiles with acceptable chi^2). KiDS line: flattening relative to LCDM NOT expected on KA / KB. If KA and KB show r(form B) comparable to DY, the outer flatness is a generic two-halo / low-mass effect, not a KiDS-shear feature.

## Runs
Single process, one thread, nice 19, < 2 GB RSS. Scripts and outputs only in this folder; data only in `_external_data/spl1/`. Run with `python3 -I`. No git add / commit / push.
