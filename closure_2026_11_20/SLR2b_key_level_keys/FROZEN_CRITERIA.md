# SLR2b FROZEN CRITERIA: key-level second-law candidates K2, K3, K4 (screen) and the K6 record question

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Screen, not a construction. Untracked; nothing committed.
Cold dark energy is a gravitating field component, never a particle. Footings canonical / alt, never pooled.

Frozen 2026-11-20 before any graded number of this lane. The sheet is SLR1 `REQUIREMENTS.md`, sha256
e5ee23e76f09872051d075fbd435789e2dabc2b61addc99cdaa489a7e1aeb43b (checked against SLR1 `SEAL.md` at the start: match;
census_A 85897e50..., census_B 01959637... also match). Nothing in SLR1 is edited.

**Read before freezing (disclosed; record numbers, no graded number of this lane):** FLD1's run files at z 0.3 and
2.2-2.8 (R_ta / R_fold = 2.04 at z 0.3 and 2.34-2.42 at z 2.2-2.8, every mass, both footings). This read already fixes
the K2-N ratio of section 3 (it is a ratio of record numbers). Also read: HGE1's gas model, SV5's T0.2 table, SRH1's
edges, MK1's rows, QSG2's lines, CLS2 / DOORS / EXITS for K6.

## 1. Candidate forms (minimal covariant; everything else is action (A) as adopted)

In every candidate the constant mu_K of action (A)'s K(Q) = mu_K^2 (Q - 1)^2 becomes a coefficient F(key), in the
action's own normalisation (so F is a physical inverse length, per Mpc, as mu_K is in MK1 / QX17 / QSG2). F is free:
the screen asks whether ANY function F of the key meets the rows, not whether a chosen F does. Stiff = F large (cold,
dust-like on scales above 2 pi / F); soft = F small (static, nearly inert in a well). lambda_J = 2 pi / F (MK1's
convention: 2.5e4 per Mpc <-> 0.25 kpc).

- **K2, settling-age clock (new fields sigma, ell; multipliers lam_s, lam_l; u_b = the baryon (gas) fluid's
  4-velocity, theta_b = nabla . u_b):**
  `S_K2 = Int sqrt(-g) [ lam_l (u_b . d ell - Gam Theta(-theta_b)(1 - ell)) + lam_s (u_b . d sigma - ell R) ]`,
  with mu_K -> F(sigma). ell is a latch (0 before the baryon flow first converges, 1 after; Gam -> infinity is a
  regulator). Two variants:
  - **K2-T:** R = 1, sigma = proper time since the latch; threshold Delta t* (a NEW constant, fitted if used).
  - **K2-N:** R = sqrt(G rho) / (2 pi), rho = T_mn u^m u^n / c^2 (all gravitating matter), sigma = orbits since the
    latch; threshold N* (dimensionless).
  theta_b is the BARYON flow's expansion (census A: "never tried"), not the clock's theta (section 4's ban). It enters
  only through the latch's step, never as a continuous stiffness.
- **K3, collapse key:** mu_K -> F(delta_b), delta_b = n_b / nbar_b(tau), n_b the baryon number density of the
  baryon current, nbar_b(tau) = n_b0 a(tau)^-3 a fixed background function of the clock time tau. The explicit tau
  breaks the rigid shift symmetry (VCC1: any tau-dependence sources the charge); its size is computed (section 3).
  The tau-free version delta_b ~ G rho_b / theta^2 uses the clock's theta: section-4 key (TK1, CFG944 Theorem G);
  stated, not screened.
- **K4, baryon density key:** mu_K -> F(rho_b), rho_b = m_b n_b (local; no tau; shift symmetry kept).

## 2. Regime values (number, source)

| item | value | source |
|---|---|---|
| background cosmology | h 0.6736, omega_b 0.02237, omega_c 0.1200, Om 0.31377, FB 0.15712; rhobar_b0 = omega_b x 2.77537e11 Msun/Mpc^3 = 6.208e-9 Msun/pc^3 | CFG556 (the cosmology FRZ1 / SRH1 use) |
| z_eq(rho) | (rho / rhobar_b0)^(1/3) - 1: the FRW epoch with mean baryon density rho | closed form |
| W1 early lines | F >= 198.25 / 198.24 (cold by z 3400); >= 8.89e6 per Mpc (BBN; 2.30e6 if stiff = all radiation) | MK1 row 1; CP02 |
| W1 galaxy lines | KiDS <= 1.00 / 0.765; SPARC <= 7.08 / 5.62; groups 0.912-1.514 / 0.759-1.380; Saturn <= 6.22e3; CP02 ~450 | MK1 rows 4-7; CP02 |
| soft value used | F_soft = 1.00 / 0.765 per Mpc (the top of MK1's shared galaxy window; the most lenient choice for the candidate) | MK1 |
| H4 seeds | F >= 5.6e3 (law-on, weakest channel) to 1.78e6 (law-off light) in the linear phase; z_first 36-52 | QSG2 |
| H5 tolerance | T0.2: lambda_s 1 Mpc only below z 0.75; 3 Mpc below 0.25; 10 Mpc below 0.1; 30 never (dchi2 <= 4); 3 sigma_A = 0.072 in lensing power | SV5 T0.2, T0.4 |
| H6 | T^2(k = 1 h/Mpc, z 0) >= 0.835 | A.R34 |
| H7 forest | settled radius f <= E1 = 0.722 / 0.725 x R_fold at z 2.2-2.8; lambda_hm 0.42 Mpc/h (k 15 h/Mpc), T^2 >= 0.5 there | SRH1 G1 edge; A.R13 |
| H9 KiDS | f >= E4 = 1.004 / 1.050 x R_fold at z ~ 0.3 (SRH1 G4 edge); lenses log M_b 10.75-11.0 | SRH1 G4; SLS1 / LTP1 |
| H8 RC100 | f >= 0.391 at z 2.29 (SRH1 G2); SPARC holds at every f (G3) | SRH1 |
| R_fold, R_ta (z, M_b) | FLD1 run files `hubble_<foot>_M<logMb>_zi10_N2400.json`, read read-only, interpolated as SRH1's rfold_kpc (log in mass) | FLD1, SRH1 |
| halo model | FRZ1 / CFG556 formulas replicated (not exec'd): c = 10.14 (M / 2e12 Msun/h)^-0.081 (1+z)^-1.01; r200 to 200 rhobar_m; Delta_ta(z) = 5.55 + 6.26 (1 - Om(z)) / (1 - Om); galaxy regime M_b = (1 - FB) M_ta / X_sh, X_sh = PD1 median share 59.486 / 59.503 (z < 1), 55.716 / 55.731 (z >= 1); outer baryons = (FB M_ta - M_b) x NFW shape inside r_ta (FRZ1 Bar, "lag" scope) | FRZ1 frz1_hm.py, PD1 pd1.json |
| KiDS halo gas (bracket B1) | beta model, beta 0.43, r_c 5 kpc, M(< 200 kpc) = 1.0e11 [2.3e10, 1.8e11] Msun | HGE1 (from Zhang+2024 / 2025 via X77, PROVISIONAL as HGE1 marks them) |
| KiDS halo baryons (bracket B2) | the halo model's outer baryons at z 0.3 | FRZ1 Bar |
| KiDS soft region | from 30 kpc to E4 x R_fold(0.3, M_b) (the smallest soft extent KiDS accepts; lenient) | SRH1 G4 |
| regime table only (reported, never decisive) | forest absorbers delta 0.1-10; X-COP n_e ~5e-3 (0.1 R500) to ~1.5e-4 cm^-3 (R500); groups ~1e-3 to 5e-5; solar wind at Saturn ~0.055 cm^-3 (rho ~1.1e-25 g/cm^3); SPARC mean density inside R_last from FLD1's SPARC loader if it loads in seconds | FROM MEMORY, PROVISIONAL (no web look-up) |

## 3. Rows each candidate reaches, and how each is computed

| row | K2 (T, N) | K3 | K4 |
|---|---|---|---|
| H1-H3, H13 (FRW, BBN, dark ages) | sigma = 0 everywhere before any latch: F(0) >= 8.89e6 meets them (closed form) | delta_b = 1 (+ <= 1e-3): F(1) >= 8.89e6 meets them | rho_b = rhobar_b(z): F >= 8.89e6 on rho >= rhobar_b(BBN), >= 198 at z 3400 (closed form) |
| H4 seeds | linear phase sigma = 0 (closed form) | linear phase delta_b < 5.55 (closed form) | background track; SPARC / Solar System densities at z_eq of the seed epoch reported |
| H5, H6, H7 (linear) | linear web sigma = 0 | linear web delta_b ~ 1 | **background track (decisive):** every rho_b in the KiDS soft region is rhobar_b(z) at z_eq(rho_b), so F <= F_soft on that z-window. Computed: the window per bracket (B1 three stack masses, B2 two masses); the NARROWEST window (most lenient) is graded. Linear growth ODE, QSG2's TPA1 equations without gas pressure, flat background, z_i 100: dc'' + A dc' = 1.5 (Om_c S dc + Om_b db), db'' + A db' = 1.5 (Om_c dc + Om_b db), S = 1 / (1 + (k_phys / F)^2), k_phys = k h (1+z); S = 1 outside the window. Decisions: H5 fails if the mean over z {0.5, 1, 2, 3} of (D/D_ref)^2 at k = 0.05 h/Mpc is below 0.928 (0.1 h/Mpc reported); H6 fails if (D/D_ref)^2 at k = 1 h/Mpc, z 0 < 0.835; H7 (reported, gas pressure omitted) if < 0.5 at k = 15 h/Mpc, z 2.5. T0.2 comparison of lambda_J = 2 pi / F_soft with the window's redshifts reported beside. |
| H7 with H9 (settled-radius history; decisive for K2, K3) | K2-N: self-similar, R_set = q R_ta (FLD1). Window exists iff min_KiDS[R_ta/R_fold](0.3) / max_forest[R_ta/R_fold](2.2-2.8) >= E4 / E1 (= 1.391 / 1.448). K2-T: only the bound R_set <= R_ta(t - Delta t*) (FLD1) on a grid Delta t* 0.25-6 Gyr; K2-T FAILS AT H9 only if f_ub(0.3) < E4 for every Delta t*, FAILS AT H8 (RC100) only if f_ub(2.29) < 0.391 wherever f_ub(0.3) >= E4; otherwise H7 / H9 / H8 are NOT DECIDED | delta_b surface in the halo model, R_set = r(delta_b = delta_th), capped at r_ta; scan delta_th 0.1-1e5. Window exists iff some delta_th gives min_KiDS f(0.3) >= E4 and max_forest f(z) <= E1. Forest set LENIENT = log M_b 10.0 only (graded); STRICT = 8.0-11.0 step 0.5 (reported) | same with the rho_b surface (rho_th 1e-9 to 1e-1 Msun/pc^3), reported beside the decisive H5 / H6 |
| H8 SPARC, H10 Solar System, H11 Bullet | old systems: sigma >> Delta t*, soft (closed form); Bullet as form B | delta_b >> threshold: soft; Bullet as form B | densities in the soft band or not: reported |
| H12 | F^2 > 0 (no ghost); inert around FRW (theta_b = 3H > 0, latch off); matter equation second order on shell (lam_l = 0 before the latch); the step in theta_b makes the action non-smooth: flagged, not graded | F^2 > 0; shift charge sourced: per Hubble time <= 3 (Q - 1) x max dlnF^2/dln delta (computed for a 7-dex step over the K3 window); baryon-fluid compressibility at a steep F: flagged, not graded | F^2 > 0; MICROSCOPE avoided only if F is flat above solid densities (stated) |
| H14 | no exchange with dark energy: unaffected | same | same |
| W1 | met iff the key separates early / web values from galaxy values (closed form, section 2 lines) | same | same (the background track is booked under H5, not W1) |
| W2 | a coefficient F changes how cold the charge is and where it stands, not the Lagrangian charge (5.41 per baryon) or the delivered 1.06; the only route to 59.5 is segregation F_b / F_c = 0.0909, which GAS1 excludes (closed form, all three) | same | same |
| W3 | untouched: the barrier is in W, not K; no compact object from the polarization charge | same | same |
| section 4 | K2: baryon theta_b only through a latch; not the clock's theta, not time-only, not a measured host property (a field with its own equation), not FA3's kernels | K3: tau-explicit form uses no section-4 key; theta-form is a section-4 key | K4: a stiffness coupling to rho_b; R541A-E are share-fixing couplings (R541A (i-b) is K4's linear case with the ghost sign) |

## 4. Label rule (sheet section 6, verbatim) and order

SURVIVES only if, on both footings, it (i) meets every H row it reaches with a computed or closed-form number, (ii)
states how it answers W1, W2 and W3, and (iii) uses no key in section 4. Meets W1 but not W2: PARTIAL (W1 ONLY).
Labels: SURVIVES / PARTIAL (<walls met>) / FAILS AT <row> / NOT SCREENABLE (<missing equation>). T rows are reported,
never used. Order here: a computed failure of a reached H row gives FAILS AT <first failing row in sheet order>
(a window test that no threshold passes names the pair, e.g. "H7 / H9"); else W1 met and W2 not gives PARTIAL
(W1 ONLY), with every row NOT DECIDED listed beside the label. Labels per footing.

## 5. Known answers (all must pass, else NO VERDICT for the rows they guard)

- KA1 rfold reproduces SRH1's KA-F: canonical log M_b 9.4 -> 62.17 / 21.26 / 7.59 kpc and 10.9 -> 196.86 / 67.56 /
  24.51 at z 0 / 2 / 4 (|d| <= 0.01 kpc).
- KA2 window test on SRH1's own family: constant f has no window; f = 1.5 (1+z)^-1 opens it (SRH1 A1's reported tilt).
- KA3 growth ODE: S = 1 gives D / D_ref = 1 (|d| < 1e-6); EdS reference grows as a (|d ln D / d ln a - 1| < 1e-3 at
  z 10-1); S = 0 everywhere in EdS gives the exponent p = (-1/2 + sqrt(1/4 + 4P))/2, P = [1.5 f_b + sqrt(2.25 f_b^2 +
  9 f_b f_c)]/2 (= 0.609) to 2e-3.
- KA4 halo model: m(c x_ta) / m(c) / x_ta^3 = Delta_ta / 200 to 1e-10; delta_th -> 0 gives R_set = r_ta.
- KA5 z_eq(rhobar_b0) = 0; z_eq(rhobar_b0 x 1001^3) = 1000.
- KA6 HGE1 beta model: numerical M(< 200 kpc) equals the normalisation to 1e-6.
- KA7 FLD1 R_ta / R_fold at z 0, log M_b 10.9, canonical = 378.443 / 196.863 to 1e-3.

## 6. MUTATE (each twin run alone; each must move its graded number or flip its decision)

- M1 R_fold read at 3.1 - z (SRH1's MU3b): the K2-N ratio must change by >= 10 %.
- M2 F_soft x 1e7: K4's growth ratios must return to 1 within 1e-3 (H5 / H6 no longer fail).
- M3 K3 with c(M, z) frozen at z 0: the K3 best margin must move by >= 1 %.
- M4 E1 and E4 swapped: the K2-N window decision must flip.

## 7. Compute

One script `slr2b_screen.py`, `nice -n 15`, OMP_NUM_THREADS=1, RAM well under 1 GB, minutes; outputs
`slr2b_screen.out`, `slr2b_screen.json`; twins via SLR2B_MUTATE=M1..M4 -> `slr2b_screen_MUTATE_<id>.out/.json`.
Stage times printed and collected in RESULT.md. Relative paths only (REPO = this file's parents[2]).

## 8. K6 (read-only, no grading)

Compare CLS2 `FROZEN_CRITERIA.md` / `RESULT.md`, `hy4_preview_push/EXITS.md` (exit 7) and `DOORS.md` (lines ~326-328)
with their git commit times; report which file is right and why; if the record has not covered the reading, write what
a lane would need.

## 9. Expectation before numbers

K4 FAILS AT H5 or H6 (80 %). K3 FAILS AT H7 / H9 (70 %). K2-N FAILS AT H7 / H9 (85 %; the FLD1 ratio was read). K2-T
PARTIAL (W1 ONLY) with H7 / H9 / H8 NOT DECIDED (60 %). K6: CLS2 covered it and DOORS is wrong (75 %).
