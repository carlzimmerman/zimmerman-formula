# EFD1 frozen criteria: earlier dwarf formation (a small-scale boost of the linear spectrum) against dwarf delivery and the Lyman-alpha forest (2026-11-23)

Frozen before any script of this lane computes a number. Never edited after hashing (FROZEN_SHA256.txt); changes go in
AMENDMENTS.md, written before graded numbers (marked POST HOC otherwise) and disclosed in RESULT.md. Scratch TEST lane,
untracked (commit freeze until Gaia DR4): nothing added, committed or pushed; nothing downloaded; no existing file edited
(other lanes' scripts are copied into this folder and only the copies change; their runs, parts and grade files are read
only). Cold dark energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt
1.1312e-10 m/s^2, graded separately, never pooled.

**Disclosure (not blind).** Read before freezing: DRQ1 (RESULT, drq1_spec.json keys "deficit", "scaling"), SNK1 RESULT,
ESW1 (RESULT, run_b.sh, runs list), CLA4 (RESULT, criteria, amendments, cla4_nbody.py, cla4_drive.py, cla4_kernel.py,
cla4_setup.py / .out / .json, cla4_grade.py head), CLA3 (criteria, RESULT, cla3_drive.py, draws.json passing 9.0 draws),
HYF1 (RESULT, RUN_NOTES, criteria, hyf1_lib.py, hyf1b_run.py, hyf1b_grade.py), FWN1R's fwn1r_lib.py, FRZ1's set_z,
CFG556's P_lin / sigma_R / spectra_ta. Known: DRQ1's D_ext at the exact masses (9.4: 0.57-0.72 canonical, 9.0:
0.52-0.55), its route (c) estimate (concentration / sigma ratio q 1.09-2.12 at 9.4 for D 0.794, 2.15-3.55 at 9.0), HYF1's
H2 / H3 forest D (0.176 / 0.063 canonical). No number of this lane has been computed.
**Hand estimate (before any number).** Keeping sigma at the 10.45 Lagrangian radius (about 2.3 Mpc) within 2 % while
raising it at 0.75-1.0 Mpc by tens of percent needs a boost confined to k above a few per Mpc; that is the forest's own
range (k ~ 0.3-3 h/Mpc at z 2-4, after thermal smoothing). Expected: the largest boost the giants allow either does not
deliver 9.0 (60 %) or, if it delivers, breaks the forest (30 %); EARLIER FORMATION WORKS 10 %.

## 1. The boost family (fixed here; numbers derived by efd1_design.py after this freeze, by the rule below)

- B(k) = 1 + A f(k / k_b), f(y) = y^4 / (1 + y^4), k in comoving 1/Mpc (no h), multiplying the linear P(k) at every
  redshift (the boost is primordial: the growth factor is unchanged).
- **Amplitude grid (sized from DRQ1's q, the required sigma / concentration ratio):** A = q^2 - 1 for q in {1.09 (DRQ1's
  lowest q at 9.4), 2.12 (highest at 9.4), 3.55 (highest at 9.0)}: A1 = 0.1881, A2 = 3.4944, A3 = 11.6025.
- **Break k_b (the giants' rule):** the smallest k_b on numpy geomspace(0.1, 100, 601) (1/Mpc) at which the top-hat sigma
  at the 10.45 Lagrangian radius, computed with the boosted CLASS spectrum (cla4_setup.json "pk", extended beyond its last
  point with cla4_nbody.py's high-k slope, integrated over geomspace(1e-4, 1e4, 200000) 1/Mpc by the trapezoid rule),
  rises by <= 2.00 % at A3. The same k_b serves all three amplitudes (smaller A move 10.45 less).
- Lagrangian radius of target T: R_L(T) = (3 M_ta / (4 pi rho_m0))^(1/3), M_ta = 59.49 / (1 - FB_ref) 10^T Msun,
  rho_m0 = Om rhoc0 from cla4_setup.json (comoving kpc). T = 9.0, 9.4, 10.45 (also reported: the input masses 8.824,
  9.224, 10.274).
- Reported per amplitude (efd1_design.out, before any run): sigma ratios at R_L(9.0), R_L(9.4), R_L(10.45), sigma_8
  ratio (R = 8 / h Mpc), B - 1 at k = 0.2 / Mpc (the CMB's smallest scales, ell ~ 2800), and the same sigma ratios for
  the forest's EH spectrum (CFG556's P_lin at k h). "CMB untouched" means B - 1 <= 1e-3 at k <= 0.2 / Mpc; stated.

## 2. Part A: dwarf delivery with the boosted spectrum (exact MLX kernel, fixed map)

Code: `efd1_nbody.py` = cla4_nbody.py copied, one change: Pk(k) multiplied by B(k) (arguments 10-12: A, k_b, p = 4; the
tag gains "_bA<A>_kb<k_b>" only when A > 0; A = 0 skips the multiplication). Everything else is CLA4's (constraint with
the boosted P, kernel, step rule, z_i 50, outputs z 0.3 and 0, centre, pericentre counts). cla4_kernel.py and
cla4_setup.json are byte-identical copies.

Runs (rung R2 = N_g 58, eps_c / 2.25, modes 58, map fix; E3 = N_g 66, eps_c / 3.375, modes 58, fix):
- **KA-0:** A = 0, 9.4 seed 0, R2 with efd1_nbody.py into runs/; its D_2, D_3 at z 0 and 0.3 on both footings must equal
  CLA4's cla4_H_T9.4_s0_N58_e0.444444_m58_fix.npz (analysed by the same function) to <= 1e-12 relative. Fail -> NO VERDICT.
- Per amplitude A > 0: 9.4 seeds 0, 8, 19 at R2 (input 9.224; CLA4's seeds and phases); 9.4 seed 0 at E3; 9.0: the
  first three draws of the order [1, 3, 6, 8, 2, 5, 9, 12] (ESW1's seeds, then CLA3's other passing draws) that pass
  CLA3's linear pre-screen recomputed with the boosted field (input 8.824), at R2; 10.45: the draw below, at R2.
- **10.45 draw:** the first CLA3-stream draw s = 0, 1, 2, ... (default_rng([3, s, 1045]), input 10.274, the same offset
  0.176) that passes CLA3's pre-screen at A = 0 and at all three amplitudes. Its A = 0 R2 run is the control.
- A = 0 paired controls: CLA4's R2 / E3 files (9.4 seeds 0, 8, 19; E3 seed 0), ESW1's 9.0 R2 files (seeds 1, 3, 6, 8);
  a missing control (9.0 draws 2, 5, 9, 12; 10.45) is run with A = 0 by this lane.
- **Order (one GPU job at a time, nice -n 19, under caffeinate -i, resumable):** KA-0; 10.45 A = 0 control; then A3, A2,
  A1 (largest first). Within an amplitude: 9.4 R2 s0, s8, s19; 9.0 R2 x 3 (with any missing A = 0 control first); 10.45
  R2; 9.4 E3 s0. **Stop rule:** after A3, run A2 only if A3 delivers (section 4); after A2, run A1 only if A2 delivers.
  Then the giants twin MU-G (section 6). Budget: no job starts once the summed wall of this lane's part-A jobs exceeds
  9,000 s (stated if hit). runs/ kept < 1 GB.

**Grading (efd1_gradeA.py).** Each run analysed by CLA4's analyse (copied unchanged): D_k = 59.49 F(y_k) / X(x_k) at the
run's own mass from the RRG1 rows; f_k reported. Per (footing, z in {0, 0.3}, k in {2, 3}) and dwarf mass T:
- paired ratio per seed / draw: l_s = ln[D_R2(A, s) / D_R2(0, s)] - beta_0 ln(10) [lM(A, s) - lM(0, s)], beta_0 = DRQ1
  drq1_spec.json "scaling"[footing|z|k]["beta0"] (moves the boosted run to its control's mass); rho_A = exp(mean_s l_s),
  SE = sd_s(l_s, ddof 1) / sqrt(n).
- resolution step: rho_E3(A) = [D_E3(A, s0) / D_R2(A, s0)] / [D_E3(0, s0) / D_R2(0, s0)] at 9.4 seed 0 (per footing, z,
  k); 9.0 uses 9.4's rho_E3 (as DRQ1).
- **D_ext(A) = D_spec,ext x rho_A x rho_E3(A)**, D_spec,ext = drq1_spec.json "deficit"[footing|z|k|T]["D"]["ext"] (DRQ1's
  spec at the exact mass, CLA4's resolution rule carried). At A = 0 this is DRQ1's spec exactly (KA-A0, by construction).
- sigma_tot^2 = SE^2 + (ln rho_E3)^2 (the single-seed resolution change counted as its own uncertainty); D_up = D_ext
  exp(1.645 sigma_tot), D_lo = D_ext exp(-1.645 sigma_tot).
- Cell word: DELIVERED if D_ext >= 0.794; SHORT if D_up < 0.794; else BORDERLINE.
- **Dwarf word per footing and amplitude** (8 cells: 9.0, 9.4 x z 0, 0.3 x k 2, 3): DWARFS DELIVERED if all 8 DELIVERED;
  DWARFS SHORT if any SHORT (cells named); else DWARFS BORDERLINE.
- **Giants (10.45):** D_10.45(A) = D_gen x rho_A(10.45) (single draw, same mass correction), D_gen = drq1_spec.json
  "deficit"[footing|z|k|10.45]["D"]["gen"] (CLA2's P1 fit; flagged old kernel, rung 0), for z 0, 0.3 x k 2, 3.
  GIANTS IN BAND if all four <= 1.26; GIANTS OVERSUPPLIED if any > 1.26. Raw own-mass D at R2 reported.
- **An amplitude delivers** on a footing if DWARFS DELIVERED and GIANTS IN BAND.
- Reported only: the direct (unpaired) geometric means of D at R2 per mass, the per-seed table, f_k, the boosted
  pre-screen of 9.4 seeds 0, 8, 19, D(r) at R_k / 2.

## 3. Part B: the forest with the same boosted spectrum (HYF1's build and grader, changed only in the linear spectrum)

Copies of HYF1's hyf1_lib.py, hyf1b_run.py, run_b.sh, hyf1b_grade.py as efd1_lib.py, efd1b_run.py, run_b.sh,
efd1b_grade.py. Box (384^3, 20 Mpc/h), seeds 0-3 in all 12 bins, gas, flux, estimator, D, SE, gate 4, seed test, the six
frozen brackets plus the measured smoothing range, labels: HYF1's / BJ1's / XJ1's unchanged.

**Spectrum change (the only change).** For the boosted group, the forest halo model's linear spectrum P_lin^EH(k) (k in
h/Mpc) is multiplied by B(k h) with the part-A (A, k_b): (i) the tables' P_lin (smooth component and halo-model P);
(ii) sigma(M) on CFG556's mass grid recomputed with CFG556's own sigma_R integral on the boosted spectrum, so FRZ1's
set_z gives the boosted Tinker mass function W_M and bias (z-scaled as before). The concentration c(M), the layouts, the
caustic and zero-velocity readers and v* are unchanged (disclosed caveat: a consistent earlier formation would also raise
dwarf concentrations and so add small-scale power; this build therefore understates the forest change).

**Fields per part.** R = the A = 0 reference, built exactly as HYF1 (must equal HYF1's R); RB = the reference layout under
the boosted spectrum (reported: the boost's own forest effect); HB2, HB3 = JNC1's hybrid at caustics 2 and 3 under the
boosted spectrum (**graded**). D of every field is taken against R (A = 0), since the A = 0 reference is the fit to the
forest data. The boosted catalogue is the A = 0 catalogue (same white noise, counts, positions) changed by superposition
from a separate stream SeedSequence([6, 61, iz, s, 1]): per grid mass, the kept count is binomial(n_0, W_1 / W_0) where
W_1 < W_0 (the first kept positions of the bin), plus Poisson((W_1 - W_0) V) new haloes at new uniform positions where
W_1 > W_0; the boosted smooth component is a second lognormal from the same white noise with the boosted P_lin and its own
fs, fs_exp. At A = 0 every boosted field equals HYF1's (thinning p = 1, no extras, same deposit).
At the anchors the twin TWB = R + 2 (HB3 - R) (HYF1's TW-B with HB3).

**Which amplitude.** B runs once, at the smallest amplitude that delivers in part A on both footings; if the footings
differ, at the smallest that delivers on either; if none delivers, at the largest run (A3), so the forest bound on the
boost is measured.

**Forest word per footing:** FOREST HOLDS if HB2 and HB3 are both FOREST ROW HOLDS AT FLUX LEVEL and neither is FRAGILE;
FOREST BROKEN if either is FOREST ROW FAILS AT FLUX LEVEL (fragile or not); else FOREST NOT RESOLVED (cause named).
**Forest-allowed boost (reported, not graded):** A_allow = A_B sqrt(4 / (D + 2 SE)) for RB, HB2 and HB3 (linear response
of the flux to A, D quadratic in it), with the sigma ratios at R_L(9.0), R_L(9.4) this A_allow gives (same k_b) and, if
the B amplitude holds, the statement that the forest allows at least A_B.

Compute: HYF1's runner and guards, one runner copy, nice -n 19, under caffeinate -i; first a one-part smoke at A = 0
(prim z 2.2 seed 0) into smoke/, then a boosted smoke part, then the 96 parts. Scripts hashed in SCRIPTS_SHA256.txt before
the first production part; the grader is not changed after it.

## 4. Lane words (per footing; precedence top to bottom)

1. **NO VERDICT**: a known answer fails (section 5) or the applicable MUTATE twin does not change its word (section 6).
2. **NOT RESOLVED**: part A's word at the amplitude that decides is DWARFS BORDERLINE (no amplitude delivers and some
   amplitude is BORDERLINE), or the needed runs did not finish (budget), or the forest word is FOREST NOT RESOLVED.
3. **EARLIER FORMATION WORKS**: some amplitude delivers (section 2) and the forest at the B amplitude HOLDS.
4. **DWARFS DELIVERED BUT FOREST BROKEN**: some amplitude delivers and the forest at the B amplitude is BROKEN.
5. **FOREST HOLDS BUT DWARFS SHORT**: no amplitude delivers (every run amplitude DWARFS SHORT or GIANTS OVERSUPPLIED,
   named) and the forest at A3 HOLDS.
6. **BOTH FAIL**: no amplitude delivers and the forest at A3 is BROKEN.
The NO-GO reading is stated plainly in RESULT.md: by DRQ1 / G3C1, if this route fails (words 4-6), form B's
dust-delivered halo is refuted at log M_b <= 9.4 unless the remaining routes (sink, post-switch transport) deliver.

## 5. Known answers

- KA-A1: setup, kernel copies byte-identical to CLA4's; KA-A2: efd1_nbody.py differs from cla4_nbody.py only in the boost
  lines (diff printed); KA-0 (section 2); KA-A0: at A = 0 the grader returns DRQ1's D_ext and D_gen exactly.
- KA-D (design): the boosted sigma at R_L(10.45) at A3 rises by <= 2 %; sigma at R_L(9.4) does not fall at any A.
- B: KA-B0: the A = 0 smoke part's R, HB2, HB3 flux equal HYF1's parts_b R, H2, H3 to relative 0 (<= 1e-12) on both
  footings (so D at A = 0 reproduces HYF1's stored D); KA-R / KA-CTRL: every production part's R flux equals HYF1's
  parts_b R to <= 1e-9 relative; HYF1's KA-5, KA-C, KA-INF, KA-N, KA-F, KA-H, KA-JNC, KA-K (read as HYF1 reads them;
  layouts unchanged); KA-M with expected ratios P_boost,nm / P_0,R from the tables; KA-S seed test.

## 6. MUTATE twins (separate outputs *_MUTATE.*)

- **MU-A0 (applicable if some amplitude's dwarf word is DWARFS DELIVERED):** that amplitude's rho_A and rho_E3 set to 1
  (amplitude x 0): must read DWARFS SHORT.
- **MU-A1 (applicable if every run amplitude is DWARFS SHORT):** supply x 2.5 at A3 (D_ext, D_up x 2.5): must not read
  DWARFS SHORT.
- **MU-G (giants twin, run; applicable to the giants check):** the 10.45 draw at R2 with the boost at all scales (f = 1,
  k_b -> 0) at A3; it must read GIANTS OVERSUPPLIED if the A3 giants word is GIANTS IN BAND (bites), and is reported in
  any case. If it does not bite, the giants check is reported as unable to see oversupply and the lane word carries
  "(giants twin does not bite)"; it does not by itself make NO VERDICT (the twin is a stronger boost, not a known answer).
- **MU-B (forest, applicable):** if a graded HB label HOLDS: its flux-ratio deviation x 3 (ratio 1 + 3 (r - 1) at every
  data point) must not read HOLDS; if a graded label FAILS: HYF1's stored A = 0 values (H2 0.17621 / 0.22184, H3 0.063466
  / 0.07499 canonical / alt, with SE) must read HOLDS. HYF1's TW-A and TW-B (with HB3) also must bite.

## 7. Lean and outputs

A small Lean file (EFD1.lean) certifying the decisive arithmetic (D_ext = spec x rho x rho_E3 against 0.794 for the
deciding cell; forest D + 2 SE against 4) and a MUTATE twin (EFD1_MUTATE.lean) that must fail, compiled with
`lake env lean` from fable_independent_2026/lean_2026. RESULT.md: lane word first; boost family and sigma ratios; D table
per mass / z / k / amplitude / footing with controls and the resolution check; 10.45 check; forest D (SE), D + 2 SE,
brackets, control; forest-allowed boost; MUTATE; known answers; amendments; criteria sha256; compute tally from all stage
logs; files. Ends "Adopts nothing. kappa = 1/2 FITTED; not theory closed."
