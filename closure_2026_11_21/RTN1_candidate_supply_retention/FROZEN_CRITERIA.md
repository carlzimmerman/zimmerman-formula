# RTN1 frozen criteria: does C* get its supply without the LCDM-calibrated retention? (2026-11-21)

Frozen before any script of this lane exists and before any number of this lane is computed. Never edited after hashing
(FROZEN_SHA256.txt); changes go in AMENDMENTS.md, marked POST HOC if written after numbers. Scratch lane, untracked
(commit freeze); nothing committed or pushed; nothing downloaded; no existing file edited. Cold dark energy is a
gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

**Disclosure (not blind).** Before freezing I read: MBS1 RESULT / FROZEN_CRITERIA / mbs1_screen.py (D = 0.780-1.423
canonical, 0.708-1.287 alt at RRG1's reference supply); RRG1 RESULT and run_main.txt (x_k, C_R, s_k per cell); CSD1
RESULT (law-off S-cos turns around 59.32 M_b at A* = 11.3; its law-off D_3 at the run's OWN R_3, z 0, is 0.14 / 0.24 /
0.35 at log M_b 9 / 10.45 / 11.5; history max 0.90 / 1.60 / 2.50), csd1_tune.out (turned-around charge 21.9 / 37.1 /
52.3 / 63.0 / 78.3 M_b at A = 4 / 7 / 10 / 12 / 15; 1.50 at A = 0) and the run headers (law-off R_fold 459 kpc at
log M_b 10.45, A 11.3); census B.R16; GAS1 (hy4_preview_push/HY4-1_GAS1_hot_gas_census/RESULT.md); combined_route
RESULT.md; GLC1-GLC3 RESULT heads. **Hand estimate:** inside the record's R_k (about 50-110 kpc) the law-off dust at
F_b = 0.0909 holds roughly 0.3-0.7 of the law's demand, and less at larger F_b, so "SUPPLY SHORT" is my expectation
(70 %). The rules below, not the estimate, set the words.

## 1. What is computed

**Supply device.** The record's own law-off infall: FLD1's shell equation (fable52_push/FLD1_fold_reach/fld1_shells.py,
executed read-only from its own path with text insertions only, as CSD1 / XJ1 do), law = off (Newtonian, self-gravitating
dust plus the central softened baryon point M_b ramped over 1 Gyr, from z 10, hubble mode), with CSD1's S-cos
growing-mode patch delta_i = min(A M_b / M_X, 0.3) (CSD1's insertion text) and XJ1's per-shell passage counter n_hit.
Each footing runs on its own KD1 cosmology. Grid "scaled", N = 1200 (CSD1's tuning resolution); one N = 2400 run for KA2.

**Retention -> amplitude.** The charge per baryon brought is the share X_nat = 5.41 (GLC2: rule 5, "charge follows what
was brought"; census B.R16: Mc/Mb = 5.41 Fc/Fb), cold retention Fc = 1 (collisionless, conserved). A galaxy keeping a
fraction F_b of its brought baryons as its present M_b therefore turns around Q_ta = 5.41 M_b / F_b. The patch amplitude
A is set per F_b target by linear interpolation of CSD1's tuning table (A = 0 -> 1.50, 4 -> 21.89, 7 -> 37.14, 10 ->
52.29, 12 -> 63.02, 15 -> 78.35 M_b; extrapolated linearly from the last two points above 15). Targets: F_b = 1.0, 0.44,
0.20, 0.0909 (allowed range) and 0.05 (outside, reported only). **Each run's own measured turned-around charge defines
its F_b = 5.41 M_b / Q_ta(run)**; D is interpolated in log D vs log F_b between runs.

**Allowed F_b range (the record's).** [0.0909, 1.0]: upper end the closed box (cluster branch d = 1; RB1 f_ret 0.96-1.10
for X-COP); lower end the galaxy branch's assumed d = 0.090 (GLC1 RESULT.md:40; = B.R16's 0.0909). Markers reported:
0.60 (RB1 groups, GLC2:49), 0.44 (= 1/2.26, G2 star closure at the KiDS stack median, GLC2:24). Whether GAS1 excludes
0.0909 is question (1); the range is not narrowed by it unless question (1) finds that GAS1's exclusion applies to
baryons expelled beyond the aperture (then the lower end moves up, stated as an amendment before grading).

**Cells.** KiDS masses log M_b 9.4, 10.45, 10.7, 10.9; z 0 and 0.3; k = 2, 3: 16 cells per footing. R_k = RRG1's
R_k_kpc / x_k at that cell (XJ1's law-on caustic radii; the same R_k as MBS1). Demand C_law = X(x_k), X(x) = (sqrt(1 +
4 x^2) - 1)/2 (in M_b).

**Primary amount.** D_k = Q_in(< R_k) / X(x_k), Q_in = the summed charge of all dust shells with r < R_k in the law-off
run at the first output with z <= z_cell (output step 0.02 Gyr). **Secondary (reported, its own word printed but not the
lane word):** D_k^conv = Q(n_hit >= k, any radius) / X(x_k), the charge that has crossed k times (C*'s converted charge,
S2/S3: the held charge fills the law's profile out to x_t(Q_k), so the law's charge inside R_k is delivered iff
Q_k >= X(x_k)). Also reported: Q_in restricted to n_hit >= k, the background-subtracted Q_in, the run's own R_k, R_fold,
R_ta, and F_b*(cell) = the F_b at which D_k = 1.

## 2. Words (per footing, on the primary D_k; F_b evaluated on a log grid of 400 points over [0.0909, 1.0])

- **"SUPPLY SUFFICES WITHOUT LCDM RETENTION"** if at F_b = 1.0 (closed box, no expelled baryons) D_k is within
  [0.794, 1.26] in all 16 cells.
- **"SUPPLY SHORT"** if, at every F_b in [0.0909, 1.0], at least one cell has D_k < 0.794.
- **"DEPENDS ON RETENTION"** otherwise, reported with the F_b window in which all 16 cells sit in [0.794, 1.26] (the
  window may be empty; then the F_b range in which no cell is short is given instead).

The 0.05 run is used for interpolation only near the lower end; no word uses F_b < 0.0909.

## 3. Known answers (must pass; any failure makes the lane NO VERDICT)

- KA1: MBS1's primary D range from its own inputs: C_R_k / X(x_k) over the 16 KiDS cells of rrg1_budget.json =
  0.780-1.423 (canonical), 0.708-1.287 (alt), to 1e-3 absolute at both ends.
- KA2: CSD1's 59.32: this lane's own run (canonical, log M_b 10.45, N 2400, A 11.3, law off) turned-around charge
  = 59.3215 M_b to 1e-4 relative, and its R_1, R_2, R_3 series columns equal CSD1's stored run
  (runs/csd1_canonical_M10.45_N2400_A11.3_lawoff.json) to 1e-9 relative.
- KA3: two RRG1 rows recomputed by this lane (XJ1 shell series + SRH1's halo(), executed read-only, RRG1's formulas):
  canonical z 0 k 2 log M_b 10.45 (x_k 14.664, C_R 15.315, s_k 1.081) and alt z 0.3 k 3 log M_b 10.9 (x_k 8.640,
  C_R 10.495, s_k 1.287) to the printed digits (and to 1e-9 against rrg1_budget.json).

## 4. MUTATE twin (same grading code, a flag)

- M1: supply x 4 (Q_in -> 4 Q_in in every cell, every F_b). M2: supply x 1/4.
- If the main word is SUPPLY SHORT, M1 must change it; otherwise M2 must change it to SUPPLY SHORT. If the applicable
  twin does not change the word, the grading does not bite and the lane is NO VERDICT.
- M3 (reported): supply = RRG1's reference C_R(< R_k) (F_b-independent): must reproduce MBS1's D range (same as KA1).

## 5. Limits stated now

Spherical; one seed tail per galaxy (CSD1's S-cos patch), no mergers or filaments; FLD1's independent-shell device past
crossing with its reflecting centre (each shell keeps its Lagrangian enclosed mass); the brought-but-expelled baryons
are not in the device as a gravitating overdensity (only the background baryon density and the central M_b), as in
CSD1; X_nat = 5.41 for both footings; F_b is one number per galaxy, independent of mass in the window. N = 1200
(resolution: the KA2 run at N 2400 is compared with its N 1200 twin, reported). Light compute: nice 19, python3 -I -B,
at most 10 runs at once.
