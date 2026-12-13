# QW6_MADELUNG_CARRIER · FROZEN CRITERIA (committed alone, before any script, number, result JSON or capture exists in this folder)

Lane QW6_MADELUNG_CARRIER, qwen_4_push wave 2026-12-12. Neon priority 1 (`qwen_4_push/neon_suggestions/05_BEST_NEXT_LANES.md`
lane 1; `01_BREAK_THE_14_OF_17_CEILING.md` N1). The question, the field, the models, the thresholds, the controls, the twins
and the words are frozen here. Committed alone first. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.360324825027975e-11 m/s^2,
alt a0 = 1.1312035414413022e-10 m/s^2, reported separately everywhere. No network. No fabricated numbers; an honest
NO-GO is a deliverable.

## 1. The question

`QW6_EPOCH_BBN_AUDIT` (51d854b0ca) killed the constant `mu = 198/Mpc` on BBN: the Epoch.lean stiff term
`(K D/(c mu))^2 a^-6` gives `rho_stiff/rho_rad = 6.6977e7` at z = 3e8 against the `|Delta N_eff| < 0.1` bound.
`QW6_G16_AXI2D` (c942a20497) killed it again on the Milky Way: the constant-mu `F[C,Q]` needs `|p| >= 1` inside
2.267 kpc, smears `V_c(R_sun)` to 196.5/199.1 km/s and leaves `q_rho` at 0.6682/0.6640 against the 0.70 kill, while its
2D low-pass already fixed `K_z(R0,1.1)` to 68.68/69.63 vs 66.4 +- 2.2.

Neon N1 proposes ONE change: replace the constant stiffness with the amplitude-weighted Madelung stiffness
`mu_eff^2(rho_c) = mu0^2 (rho_c/rho_*)`, from ONE complex condensate `psi = sqrt(rho_c) exp(i theta)`, dust scaling
`p = 3/2`, with `W(p)` and `a0` UNTOUCHED. Does that one change simultaneously (a) keep BBN safe, (b) restore MW
admissibility (`|p| < 1` everywhere) with `V_c(R_sun)` in band, (c) keep `K_z`, (d) lift the HUDs, without breaking
SPARC -- and is it outside the ruled-out stiffness classes (`OSP2`)?

## 2. The N1 field, frozen

     psi = sqrt(rho_c) exp(i theta),    |grad psi|^2 = (grad rho_c)^2/(4 rho_c) + rho_c (grad theta)^2
     L_carrier = +(ell_Q^2/2) |grad psi|^2   (the record's kinetic sign: +C_x^2/(2 eta^2 x^2) in F[C,Q])
     => 1/(2 mu_eff^2) = ell_Q^2/(8 rho_c)   =>  mu_eff^2 = 4 rho_c/ell_Q^2 = mu0^2 (rho_c/rho_*)  with ell_Q^2 = 4 rho_*/(mu0^2).
     rho_c(a) = rho_c0 a^-3  (the dark charge is dust)  =>  mu_eff(a) = mu0 a^-3/2  =>  p = 3/2  (mu_phys = mu0 a^-p).
     W(p) = -|p| - log(1-|p|) and a0 per footing: UNTOUCHED. No new field, no new particle, no new parameter beyond rho_*.

Two readings of `rho_*` are frozen, printed separately, never pooled and never averaged:
- **N-a (primary, no new scale):** `rho_* = rho_c0 = Omega_c 3H_0^2/(8 pi G)` on the record B2 background. This is the only
  reading in which the record's `mu0 = 198/Mpc` keeps its meaning as today's cosmic value; it adds no scale.
- **N-b (diagnostic only, no word):** `rho_* = rho_c(R_sun)` (the MW solar-circle carrier density of the model itself), i.e. a
  re-reading of `198/Mpc` as a solar-circle calibration. Reported to show what the one constant would have to be in each sector.

`p = 3/2` is DERIVED from the two frozen ingredients (`mu_eff^2 = 4 rho_c/ell_Q^2` and `rho_c ∝ a^-3`); it is not fitted.
`W(p)` and `a0` carry no `rho_c` and are untouched by construction.

## 3. The four tests

### T1 · the mapping and the OSP2 non-overlap (analytic, exact)

T1a. The Madelung identity and the `mu_eff^2` map above must be literal sympy zeros.
T1b. The Euler-Lagrange equation of the record's frozen 1D functional
`F = int [ C_x^2/(2 eta^2 x^2) + x^2 W(p) ] dx`, `p = (Q-C)/x^2`, `rho_c = C_x M/(4 pi x^2 r_M^3)` (N3), with
`eta^2 -> eta_eff^2 = eta0^2 (rho_c/rho_*)`, must be derived in closed form and printed. In particular the lane prints
whether the weighted kinetic term stays a genuine second-order term or collapses. `|p| < 1` is a premise of the record's
W-sector in every branch; any branch in which the record's carrier equation degenerates carries that word explicitly.
T1c. The `OSP2` overlap test, applied to N1's own key `rho_c` (not `rho_b`): the forest sites (z 2-3, mean) and the graded
KiDS/SPARC host-well sites (r = 1 kpc, 1e10/1e11/1e12 Msun, bracket b = 1) are compared in `rho_c`, with the same
interval/rectangle logic `OSP2` used in `rho_b`, gaps and slopes printed. NOT CLOSED => N1 is outside OSP2's class;
CLOSED => N1 is inside OSP2's class and the lane stops with NO-GO (kill K5).
T1d. The `R_core` exponent: with `mu_eff^2 ∝ rho_c`, `P_eff = K rho_c^2/(2 mu_eff^2) ∝ rho_c` (isothermal), so
`c_s^2 = const` and `R_core = pi/mu_eff ∝ rho_c^(-1/2)`; the lane prints the exact exponent and states plainly that the
lane brief's `R_core ∝ rho_c^(-1/4)` is NOT what `p = 3/2` gives (`-1/4` needs `mu_eff^2 ∝ rho_c^(1/2)`, i.e. `p = 3/4`,
which the lane also prints against the BBN anchors).

### T2 · BBN with `mu_eff(a)` (numbers)

The `QW6_EPOCH_BBN_AUDIT` stiff-term audit is rerun with the substitution `mu -> mu_eff(a) = mu0 a^-3/2`:
`R(z) = rho_stiff/rho_rad = R_0 (1+z)^(2-2p)`, `R_0 = 7.441845064433e-10` (H_A, constant-mu today), `p = 3/2`.
Anchors and their `R_max` (from the audit, 90-digit roots): A-frozen `z = 3e8` `R_max = 0.01342425192100937`;
A-1MeV `a = 2.35e-10` `R_max = 0.01627906976744186`; A-D `a = 3.36e-9` `R_max = 0.01627906976744186`.
Also printed: `R_0` rescaled by `rho_*/rho_c0` for the N-a and N-b readings (the `R ∝ (1+z)^-1` law makes the normalization
a multiplicative constant on `R_0`), `Delta N_eff = R` (the audit's post-e± conversion), and the `p`-ladder
`p in {0, 3/4, 1, 3/2}` at the three anchors. Both footings (the stiff term carries no `a0`: the columns are identical by
construction and are printed as identities, never averaged).

### T3 · MW 2D with `mu_eff` (numbers)

Two frozen models, same grids and data as `QW6_G16_AXI2D` (read-only):
- **M1-N1 (the N3 low-pass with N1's local stiffness).** Fixed-point solve of
  `(-lap + mu_eff^2[rho_c]) rho_c = mu_eff^2[rho_c] rho_ph`, `mu_eff^2[rho] = mu0^2 rho/rho_*`, on PSR1's meridional
  half-plane grid f = 2.0 with Neumann symmetry at R = 0, z = 0 and Dirichlet outer faces; `rho_ph` is the record exact 2D
  AQUAL phantom on McMillan (2017) baryons per footing; iteration from `rho_c = rho_ph`, converged at
  `max|d rho_c|/max rho_c < 1e-6` (report the history; a non-existent fixed point is a finding, kill K7). Total field =
  baryon Newton field + Newton field of `rho_c`. **M1-N1 is a reading (N3's linearization) with N1's stiffness, not the
  record's nonlinear EL (which T1b settles).**
- **M2-N1 (admissibility).** The strict 1D spherical EL of the N1 functional, derived in T1b, solved with the MW spherical
  source `Q = M_b(<x)/M` (same source and `r_M` as QW6_G16_AXI2D); `|p| = |(Q-C)/x^2| >= 1` anywhere on the solved domain is
  inadmissible. Beside it the record's (N4)/(N5) form with `eta -> eta_eff` (reading B, no factor 2) and a constant-`mu`
  ladder `mu_eff/mu0 in {1, 2, 5, 10, 30}` answering "which `mu_eff` would admissibility need?".
Reported per footing: `|p|max`, the outermost `|p| >= 1` radius, `q_rho` (the frozen `QW6_G16_AXI2D` proxy), `V_c` at
R0/20/30/40/50/60 kpc, `K_z(R0,z)` at z = 0.2/0.5/1.0/1.1/1.5/2.0 kpc, the 43-row chi2 (E1/E2) and `K_z(R0,1.1)` in
Msun/pc^2, plus `M(<80 kpc)` and the DESI one-amplitude chi2/dof (context, not gated here).
A `rho_*` ladder (`rho_*/rho_c0 in {1, 1e2, 1e4, 1e5, 1e6, 1e8}`, canonical footing) is printed as a diagnostic with the
`mu_eff/mu0` actually realised at `(R_sun, 0)` and at `(2.3 kpc, 0)`; the two word-bearing readings are N-a and N-b.

### T4 · SPARC control + HUDs/AGC 114905 (numbers)

- **SPARC (G10a).** All 175 `real_research/data/sparc_data/*_rotmod.dat` rows with `Vobs > 0`, `errV > 0`: baryons from the
  file's `Vgas, Vdisk, Vbul` with `Upsilon_disk = 0.5`, `Upsilon_bulge = 0.7` (the record's SS1/PA5 convention), `g_b` from the
  spherical enclosed mass, the record's law `g_law = g_b/2 + sqrt(g_b^2/4 + a0 g_b)`, `g_obs = Vobs^2/r`, and the rms of
  `log10(g_obs/g_law)` per footing. The N1 prediction is computed by solving the 1D spherical M1-N1 fixed point per galaxy
  (same `mu_eff(ρ_c)`), so the change is a computed number, not an assumption. Baseline (constant `mu0`) is the control C4.
- **HUDs + AGC 114905 (G10c).** The record's per-object residuals `D_B_can_J` / `D_B_alt_J`
  (`closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv`, 105 rows) are used as frozen. N1's Jeans retention:
  `R_core = pi/mu_eff(rho_c)`, `f_ret = 1 - exp(-(r_t/R_core)^2)`, `g_pred = g_b + f_ret (g_law - g_b)`,
  `Delta_new = Delta_old + log10(g_law/g_pred)`, with `r_t = 3.217 kpc` (the J corner's measured radius:
  `rt_meas 4.501715166606062 kpc x ratio 0.7145579629533432`), `g_b = Vc_central^2/r_t`, `g_law = glaw(g_b, a0)`,
  `rho_c = rho_ph(r_t)` from the law's point-mass phantom. The statistic is the record's: median and 95% upper endpoint by
  the record's bootstrap (4000 draws, seed 11, the join's own sigma). `AGC 114905` is printed as its own row.
  **The HUD model is a frozen modelling step (DEPARTURES), not a derivation from the record.**

## 4. Gates and kill lines (numbers, per footing, never pooled)

- **T1 gate.** PASS iff T1a is literal zero, T1b is derived in closed form (the word then carries whatever the algebra says
  about the record's functional), T1c returns NOT CLOSED on `rho_c`, and T1d prints the exact exponent. Kill **K5**: T1c
  CLOSED (inside OSP2's class) => NO-GO.
- **T2 gate.** PASS iff `R(z) <= R_max` at all three anchors. Kill **K6**: any anchor `R > R_max` (equivalently
  `|Delta N_eff| >= 0.1`).
- **T3 gates.** PASS iff (a) `|p| < 1` at every solved node of M2-N1; (b) `V_c(R_sun)` inside the LFL1 form-B band of the
  footing by no more than 5 km/s; (c) `q_rho >= 0.70`; (d) `K_z(R0,1.1)` within 2.0 errors of `66.4 +- 2.2`; (e) the M1-N1
  fixed point exists. Kills: **K1** `|p| >= 1` persists; **K2** G12 regresses ((b) fires); **K3** `q_rho < 0.70`;
  **K7** no fixed point. `K_z` failing is a T3 FAIL, not a kill (the brief lists it as a target, not a kill).
- **T4 gates.** PASS iff SPARC rms `<= 0.0660` dex (canonical; 0.0658 alt) on both footings AND the HUD upper endpoint
  moves `>= +0.15` dex toward the `-0.10` line (target: `>= -0.135`). Kill **K4**: SPARC rms `> 0.0660` / `> 0.0658`.
- **Ground-health.** PASS iff the amplitude-mode kinetic coefficient is positive (no ghost, `c_s^2 = +c^2` for the amplitude
  mode) and `|p| < 1` wherever the W-sector is used; the neon text's minus sign (`L = -ell^2/2 |grad psi|^2`) is printed as
  a named alternative that flips `c_s^2` negative and is a kill (**K8**) if adopted. Any `c_s^2 < 0` inside `|p| < 1` is K8.

## 5. Controls (must all PASS before any word; the constant-mu baseline must COMPILE)

- **C0 constant-mu baseline reproduced** (the constants lane's own numbers): (a) BBN `R(3e8) = 6.697660602640e7` and
  `R_0 = 7.441845064433e-10` to 1e-6 relative; (b) the strict 1D MW solve `|p| >= 1` outermost at `x = 0.2273`
  (2.267 kpc), max `|p| = 12.67` with the 1e-2 cap, to 2 % ; (c) the M1 low-pass `K_z(R0,1.1) = 68.68/69.63`,
  `V_c(R0) = 196.5/199.1`, `q_rho = 0.6682/0.6640` to 2 % against the committed `QW6_G16_AXI2D_results.json`.
- **C1 constant-mu limit.** `rho_* -> inf` in the N1 EL must reproduce the record's (N4) form with `eta -> sqrt(2) eta`
  (the factor 2 of the amplitude weighting), to 1e-8 relative on the solved profile.
- **C2 Madelung identity.** `|grad psi|^2 - [(grad rho)^2/(4 rho) + rho (grad theta)^2] = 0` and the `mu_eff^2` map, sympy,
  literal zero.
- **C3 dust exponent.** `mu_eff^2(a)/mu0^2 - (rho_c(a)/rho_c0) = 0` under `rho_c ∝ a^-3`, and `R(z)/R_0 - (1+z)^-1 = 0`,
  to 1e-30 relative over z in [0, 3e8].
- **C4 SPARC baseline.** The lane's grader on the constant-`mu0` law gives the record's grade: rms within 0.002 dex of
  0.0563 (canonical) / 0.0558 (alt); if it does not, the lane reports its own baseline and does NOT quote the record's.
- **C5 HUD baseline.** The 105-row table reproduces the record's median and 95% interval: -0.4221 [-0.5017,-0.2849]
  canonical, -0.4590 [-0.5401,-0.3229] alt, to 1e-3 dex; and the upper-endpoint deficits 0.184864 / 0.222896.
- **C6 `rho_c0` closure.** `rho_c0` from `Omega_c 3H_0^2/(8 pi G)` on B2 equals `rho_c0` from `Omega_c rho_crit` with
  `rho_crit = 3H_0^2/(8 pi G)`, and the two `H_0` routes agree; printed both footings.

## 6. Twins (each must FAIL on content, exit nonzero against its frozen check; each has a control that PASSES)

- **T-1 constant mu** (`mu_eff = mu0`, the amplitude weighting dropped entirely): must fail T2 (BBN `R(3e8) = 6.70e7`).
- **T-2 wrong exponent `p = 1`** (`mu_eff^2 ∝ a^-2 ∝ rho_c^(2/3)`, i.e. an amplitude weight `|psi|^(4/3)`): must fail T1's
  exponent identity `d ln mu_eff^2/d ln rho_c = 1` (it gives 2/3) and the `R_core` exponent; it also prints its own BBN row.
- **T-3 drop the amplitude weighting at fixed `rho_*`** (the operator uses `mu0` while the source uses `mu_eff[rho_c]`, the
  half-weighted twin): must fail the MW numbers (it is the constant-mu baseline: `q_rho 0.6682 < 0.70`, `V_c(R0) 196.5`),
  demonstrating that the weighting is what the MW test is about.
- **T-4 per-sector `rho_*`** (drop the one-constant content: separate `rho_*` in the MW and in the HUD/SPARC sectors, each
  chosen to make its own test pass): must fail the "one `rho_*`" check — the required intervals are computed in T3/T4 and
  must be disjoint (if they are not disjoint, the twin is legitimate and DEPARTURES records that the lane's central claim
  is wrong).
Each twin is a script under `twins/` with `case.json` + `run.out`; each control under `twins/controls/`.

## 7. Frozen verdict and the words

**PASS** iff T1, T2, T3 and T4 all pass on both footings and all controls pass.
**PARTIAL** iff no kill fires and at least one of T1-T4 fails; the word names the failed tests.
**NO-GO** iff any kill fires (K1-K8); the word names the kill.
Lane words exactly: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED / NOT EVALUATED / STATEMENT FALSE.
A claim is closed only for the scope actually established. A negative result is a deliverable.

## 8. Scope and non-claims (frozen)

IN: the N1 field and the one-constant `mu_eff^2 = mu0^2 rho_c/rho_*`; the record's frozen 1D `F[C,Q]` as the arena for T1b;
the EPOCH audit's stiff term with `mu -> mu_eff(a)`; the `QW6_G16_AXI2D` M1/M2 machinery and data (PSR1 McMillan baryons, the
K_z table, LFL1 bands, DESI DR2 III); SPARC's 175 rotmod files; the HCR1 105-row HUD table; both footings; twins and controls.
OUT: any change to `THEORY.md`, `Epoch.lean`, `F[C,Q]`, `W(p)` or `a0`; any derivation of the N1 background beyond the frozen
substitution; any new field or particle; any claim that M1-N1 IS the record's functional (T1b settles that); any dark-matter
particle; any re-grade of a gate word; any pooling of footings; any use of the DPS1 catalogue (absent from the repo).
The record's `F[C,Q]` is defined only in 1D spherical symmetry; the 2D lift and the HUD retention model are modelling steps,
named as such in DEPARTURES.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
