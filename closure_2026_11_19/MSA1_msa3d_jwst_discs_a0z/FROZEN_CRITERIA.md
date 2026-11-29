# MSA1 FROZEN CRITERIA: the law's a0(z) on the MSA-3D JWST/NIRSpec discs at 0.5 < z < 1.7

Written before any MSA1 script or computed number. TEST lane: adopts nothing, relabels nothing, never edits the
scorecard or other lanes' files. Footings canonical a0 = 9.3603e-11 m/s^2 and alt a0 = 1.1312e-10 m/s^2, graded side by
side, never pooled. Cold dark energy is a gravitating field component; no particle is added. All arithmetic in SI
(G = 6.67430e-11, M_sun = 1.98892e30 kg, kpc = 3.085678e19 m).

## Question
The law: a0(z) = (c/2) sqrt(G rho_DE(z)), a0(z)/a0(0) = f(z) = sqrt(rho_DE(z)/rho_DE(0)), with the record's simple
interpolating function g = (g_bar + sqrt(g_bar^2 + 4 a0 g_bar))/2 (as MDZ1). Do the MSA-3D discs (Espejo Salcedo et
al., arXiv:2606.27853v2) agree with the law's level and with its a0(z) shape, and does the MUSE-DARK rise (MDZ1; CJ1
row 26) show up in an independent sample with an independent baryon budget that includes molecular gas?

## Inputs (downloads in `_external_data/msa1/`, untracked; sha256)
- src_2606.27853v2.tar ef5e3ffc0130c1260d27a9845233a255fdfd856052138e6e3c0b301ed2744544 (arXiv source, v2)
  - tables/galaxy_parameters.tbl df75d29528f19d473ecd0b7234bcb313f0ce886a0c7e89736c0612c414fde60a (Table 1: z, log M*, SFR)
  - tables/fitted_parameters_v14.tbl e6ccd82d0c2dad64dfbd499a350fab5c51e058ee6a7d378a3d9be25dae9fe761 (Table 3: R_e,disk,
    sigma_0, V_rot(2.2 R_s) with total errors, f_DM(R_e), B/T)
  - tables/fitted_parameters_stat_sys_v14.tbl ee2d92f470f114c720547899f995c79b81906b4ad5d661205996fcd9012e0788 (fitted
    log M_bar, used only in a reported, ungraded route and in KA7)
  - aa_main.tex b34b55eb35c852b85989ed38afd18515c1ff1a459af0bf1ec612c53c45281e39 (definitions: Eq. 2 pressure term,
    R_s = R_e/1.678, Chabrier IMF, f_DM = V_DM^2/V_c^2 at R_e,disk)
- tacconi2018_1702.01140.pdf 1fc965c0f48c78333a37cbad7c93d6ceca0bbda00ca21410cea3d4db2bbae3d9 (Tacconi et al. 2018 Eq. 1
  S14 main sequence, Eq. 6 with Table 3b "best, beta = 2, S14": A 0.12, B -3.62, F 0.66, C 0.53, D -0.35; the size term
  is set to zero, delta_R = 1)
- src_2212.06176.tar 1e673c52df74f3c201939eef50bf6380960d2714c04bdfaff85aa2670fbc3bee (Chowdhury et al. 2022 Eq. 1:
  log M_HI = 0.32 log(M*/1e10) + 10.183, times 1.38 for helium, as the MSA-3D paper does)
- Wang et al. 2016 HI size-mass relation, log D_HI[kpc] = 0.506 log M_HI - 3.293 (quoted from that paper's abstract; the
  MSA-3D paper cites it). Not downloaded; flagged as a quoted value.
- Record: CPL sets (w0, wa) Pan (-0.838, -0.62), DES5 (-0.752, -0.86), Uni (-0.667, -1.09), from MDZ1's inputs CSV
  (frz2_hm.py line 89).

Every number is parsed by the script from the LaTeX tables (text, not figures). No pixel reads are used for any graded
quantity. The supplementary rotation-curve PDF (MPE server) is not used.

## Sample
Primary: the 24 golden galaxies. Bracket edge: all 30 (golden + good). Values given as limits in the table (B/T "<x"
or ">x", inclination limits) are used at the quoted value; a galaxy is dropped only if V_rot or R_e,disk cannot be
parsed (none expected).

## Conversions (per galaxy)
- Radius R = 2.2 R_s = 2.2 R_e,disk / 1.678 (where V_rot is quoted); R_e = R_e,disk for f_DM.
- Observed circular speed: V_c^2 = V_rot^2 + k sigma_0^2 (R / R_s), k = 1.2 (the paper's finite-thickness value, primary);
  g_obs = V_c^2 / R.
- Baryons (independent of the kinematic fit): M* (catalogue, Chabrier) x 10^(dML + dIMF);
  M_mol = mu_T18 M* x m_mol with mu_T18 from Tacconi 2018 Eq. 6 (delta_MS = SFR / SFR_MS(S14, z, M*), t_c from Eq. 1);
  M_HI from Chowdhury 2022 x 1.38, exponential disc whose surface density falls to 1 M_sun/pc^2 at D_HI/2 (Wang 2016),
  taking the outer root x = R_HI/h > 2.
- Geometry: bulge = (B/T) x (M* + M_mol) as a Hernquist sphere with a = 1 kpc / 1.8153 (the paper fixes R_e,bulge = 1 kpc
  and applies B/T to the baryonic mass); the rest of M* + M_mol is a thin exponential (Freeman) disc with
  R_d = R_e,disk / 1.678; HI is a thin exponential disc as above. g_bar = V_bar^2 / R.
- Law: V_law^2 = g_law R, a0 = footing x f(z_i). Cases: L (rho_DE constant, f = 1), D-Pan, D-DES5, D-Uni
  (f = sqrt(F), F = (1+z)^(3(1+w0+wa)) exp(-3 wa z/(1+z)), as MDZ1).
- Residual r_i = log10(V_c,obs / V_law) at R. Per-galaxy sigma_i^2 = sigma_V^2 + sigma_M^2 with sigma_V from the
  table's total V_rot interval (mean of the two sides) and the sigma_0 interval, propagated into log V_c; sigma_M =
  0.2 dex in M_bar (the paper's own prior width for the external baryon estimate) propagated through the law.

## Rows and statistics
- Row R (level, primary): weighted mean of r_i, error inflated by sqrt(max(1, chi^2/dof)); P_R = |mean| / sigma.
- Row A (a0(z) shape, primary): fit a0_i = A exp(s (z_i - 1.1)) inside the law's function to all V_c,obs (least squares
  in r with sigma_i; ln A and s free; ln a0 bounded to [ln 1e-12, ln 1e-8]); sigma_s from the profile at Delta chi^2 =
  1 after scaling chi^2 by chi^2_min/dof when that exceeds 1. The law predicts s_law = least-squares slope of ln f(z)
  over the sample redshifts (0 for case L). P_A = |s - s_law| / sigma_s. Constant a0 predicts s = 0 (equal to case L).
  Also printed: P against the MUSE-DARK rise, s_MD = least-squares slope of ln(1.00 + 1.59 z) over the sample redshifts.
- Row Z (supporting, not in the headline): slope of r_i against z at the footing (weighted, inflated).
- Row F (supporting, not graded): the law's f_DM(R_e) = 1 - g_bar(R_e)/g_law(R_e) per galaxy; median over golden against
  the paper's 0.73 (bootstrap 0.70-0.76). "CONSISTENT" if |median_law - 0.73| <= 0.2 (the paper's own stated
  normalisation uncertainty on f_DM), "DIFFERS" otherwise. Also printed with the paper's fitted M_bar (route K).

## Twins (power made explicit)
- Newton twin: V_model = V_bar; rows R and Z printed. If its P_R0 <= 3, the data cannot tell the law from Newton, and any
  PASSES becomes "NO VERDICT (no power against Newton)".
- Constant-a0 MOND twin: a0 = 1.2e-10 constant, same function; rows R, A printed (its shape prediction is s = 0).
- Separation printed: |s_law(D case) - 0| / sigma_s (law vs constant a0) and |s_MD - s_law| / sigma_s (MUSE-DARK rise
  vs the law).

## Red-team brackets (FRAGILE rule; all combinations)
- dML (stellar M/L at fixed IMF): -0.15, 0, +0.15 dex.
- dIMF: 0 (Chabrier), +0.24 dex (Salpeter).
- Molecular gas m_mol: 0 (omitted, MUSE-DARK-like), 10^-0.3, 1, 10^+0.3 (Tacconi 2018 scatter ~0.2-0.3 dex).
- HI: none / Chowdhury.
- Pressure support k: 0 (none), 1.2, 2.0 (thin-disc Burkert 2010).
- Sample: golden 24 / all 30.
Grid 3 x 2 x 4 x 2 x 3 x 2 = 288 configurations per footing and case. As-published = dML 0, dIMF 0, m_mol 1, HI on,
k 1.2, golden.
Not bracketed numerically (no sourced size): disc thickness on V_bar, non-circular motions, the external field effect,
departures of the algebraic law from a full disc solution. The script prints the uniform log V offset that would bring
P_R to 2 and to 0.
Reported, not graded: route K, the paper's fitted log M_bar (upper limits used at the limit) in place of the catalogue
budget. It comes out of a Newton + halo fit and is not independent of the kinematics.

## Words (per footing and case; per row: P0 as published, Pmin / Pmax over the grid)
- PASSES if P0 <= 2 and Pmax <= 3; PASSES, FRAGILE if P0 <= 2 and Pmax > 3.
- STILL FAILS if P0 > 3 and Pmin > 3; STILL FAILS, FRAGILE if P0 > 3 and 2 < Pmin <= 3.
- NO VERDICT otherwise (2 < P0 <= 3, or P0 > 3 with Pmin <= 2).
- Row A is "NO VERDICT (no power)" whatever its pull if the mutation twin (below) fails to bite.
Headline per (footing, case): STILL FAILS (FRAGILE carried) if R or A says STILL FAILS; PASSES (FRAGILE carried) if both
PASS and the Newton twin has power; NO VERDICT otherwise. NOT EVALUABLE if fewer than 15 golden galaxies parse or a known
answer fails.
Row 26 (CJ1, "Flat a0 at z 2.33"; MDZ1: the MUSE-DARK rise excludes the law as published): this lane MOVES row 26 only if
row A as published differs from s_MD by more than 3 sigma_s (the rise is not seen) or agrees with s_MD while excluding
s_law by more than 3 sigma_s (the rise is confirmed); otherwise it does not move it.

## Known answers (stop before any word if one fails)
- KA1: f at MDZ1's bins reproduces MDZ1 (D-Pan 1.032 / 0.958 at z 0.502 / 1.274; D-Uni 1.088 / 0.983) to 0.0006.
- KA2: (c H0 / 2) sqrt(3 Om_L / (8 pi)) with H0 67.4, Om_L 0.685 within 5e-4 relative of 9.3603e-11.
- KA3: Freeman disc: max of V^2 R_d / (G M) in [0.386, 0.388] at R/R_d in [2.1, 2.25].
- KA4: Tacconi 2018 median M_mol/M* over golden in [0.7, 1.1] and all values in [0.05, 2.5] (paper: median 0.9, range
  0.1-1.8).
- KA5: median raise of log(M* + M_mol) by HI inside 2 R_e over golden in [0.02, 0.2] dex (paper: 0.08).
- KA6: SI: V = 200 km/s at 10 kpc gives g = 1.2963e-10 m/s^2 to 1e-4 relative.
- KA7: median (fitted log M_bar - log(M* + M_mol + M_HI(<2 R_e))) over golden in [-0.41, -0.21] (paper: -0.31).

## Mutation and null twin (as published, canonical, case L)
- MUT (must bite): V_c,obs replaced by the law with a0(z) = (1.00 + 1.59 z) x 1e-10 (MUSE-DARK's global fit), same
  sigma_i: P_A > 3 against s_law(L) = 0.
- NULL (must not bite): V_c,obs replaced by the law itself (each case), same sigma_i: P_R and P_A < 0.5.

## Hand estimate (before any number)
A typical disc (log M* 9.6, M_mol ~ 0.9 M*, R_e 3 kpc) gives V_bar ~ 86 km/s and V_law ~ 116 km/s at 2.2 R_s on the
canonical footing, while V_c,obs ~ 150 km/s (V_rot 130 plus pressure). So the law may sit ~0.1 dex low; with sigma_i ~
0.06-0.1 dex and 24 galaxies, P_R could be ~3-5 as published, but dIMF +0.24 or m_mol x 2 should cut the gap by
~0.05-0.08 dex, so NO VERDICT or STILL FAILS, FRAGILE on canonical, nearer on alt. Row A: z spans only 0.57-1.68; with
sigma_i ~ 0.08 dex the slope error on ln a0 is probably ~0.3-0.5 per unit z, comparable to the MUSE-DARK rise (~0.4),
so the mutation may fail to bite and row A may have no power. The law's f_DM(R_e) should be ~0.4-0.5, below the paper's
0.73 but near their catalogue-mass value (~0.5).

## Limits
Published model-derived V_rot(2.2 R_s), not raw curves; sigma_0 constant with radius; the gas masses are scaling-relation
estimates (the same prescriptions as the paper's prior); the algebraic law on a thin disc; no external field effect;
the Wang 2016 coefficients are quoted, not downloaded.

## Run
`python3 -I -B msa1.py <lane_dir> <src_dir> <mode>` with mode in {canonical, alt, MUT, NULL}; outputs `msa1_<mode>.json`
/ `.out` in the lane dir. The script refuses tables whose sha256 differ from the ones above. No git actions by this lane.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
