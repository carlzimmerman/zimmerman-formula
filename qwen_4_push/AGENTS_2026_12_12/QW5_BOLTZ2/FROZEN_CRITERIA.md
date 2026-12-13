# QW5_BOLTZ2 FROZEN CRITERIA — the Boltzmann floor: a defensible recombination history, the settings convergence, and the frozen checks re-run

Committed ALONE, before any script, number or output exists in this folder
(`git log --oneline -1 -- qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/FROZEN_CRITERIA.md`).
TEST lane, quarantined. Adopts nothing, relabels nothing, changes no gate word.
kappa = 1/2, the share 5.41 and L* are FITTED; footings never pooled. Footings canonical
(a0 = 9.3603e-11 m/s^2) and alt (a0 = 1.1312e-10 m/s^2) are graded separately where a0 enters;
**in this lane a0 does not enter at all** (the Boltzmann step is GR plus the record's own B2 fit):
both footings give bit-identical C_l, and that is stated, never pooled. No network. No fabricated
numbers. An honest FAIL is a deliverable.

This lane is the successor of QW4_BOLTZ (wave 2026-12-11, FLOOR NOT DELIVERED). It does three
things and nothing else: (1) replaces the ad-hoc recombination with a RECFAST-type solver whose
ionization history is checked against CAMB's own Recfast at the same parameters; (2) runs a
settings-convergence study behind the C1 = 228.1-vs-0.1 failure; (3) re-runs the frozen checks
L1-L4 and C0 on the corrected history. The four named QW4 kills are the targets:
z_rec 1281.4 vs 1090.03 (recombination), C1 228.1 vs 0.1 (settings), L1(b) 76.7x vs 25 %
(amplitude), L3 not measurable (envelope).

## 1. The frozen question

The record's Boltzmann step (CLOSURE.md section 3; DRV1 S13d) is CLASS/CAMB numerics and
COMPLETE-WITH-NUMERICS was blocked by the unextractable compiled RHS. QW4_BOLTZ built the
hierarchy from published equations and failed its floor on four named numbers. This lane asks,
frozen now: **with a defensible (RECFAST-type) recombination history and a resolved settings
study, do the record's frozen Boltzmann checks pass at the frozen thresholds?**
The floor is delivered only if they do; the C_l ratios at the 0.1 line (STRETCH) are attempted
only if the floor passes; otherwise the failing check is named first with its measured value and
threshold printed separately.

## 2. What is built (frozen here; the equations, not a promise of accuracy)

Flat FRW, conformal Newtonian gauge, the QW4_BOLTZ hierarchy and line of sight, unchanged except
where stated below:
ds^2 = a(eta)^2 [ -(1 + 2 Psi) d eta^2 + (1 - 2 Phi) delta_ij dx^i dx^j ].
Background at the record's own fitted parameters
(`closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json`, pin 215ea5a09c):
h = 0.6740783101172539, omega_b = 0.022356930725653812, omega_c = 0.12094167604861616,
ln(1e10 A_s) = 3.0752412883011813, n_s = 0.9670711462125764, tau = 0.06970882556368713.
T_CMB = 2.7255 K, N_eff = 3.046, Y_p = 0.24 (stated, standard, not fitted here).

**2a. Recombination (the replacement; RECFAST-type three-level atom).**
- Helium by Saha, both stages, with the physical degeneracies: He III->He II with the factor 1
  (`nq exp(-54.4178 eV/kT)/n_e`), He II->He I with the factor 4 = 2 (electron spin) x (g_HeII=2)/
  (g_HeI=1) (`4 nq exp(-24.5874 eV/kT)/n_e`); the electron density is solved self-consistently
  with hydrogen. QW4's 0.25 prefactor on the He II->He I ratio (a factor 16 low) is corrected.
- Hydrogen: Saha above the switch, the Peebles/recfast three-level equation below, with a smooth
  (tanh-window) switch. The three-level closed form, frozen:
      C = (Lambda_2s + R_esc)/(Lambda_2s + R_esc + beta_2)
      R_esc = 8 pi H(z)/(lambda_alpha^3 n_H (1-x)),  beta_2 = alpha_B n_q(T_r) exp(-E_2/kT_r)
      dx/dz = C [alpha_B(T_m) n_H (x + x_He) x - beta_2 (1-x) exp(-E_21/kT_r)] /((1+z)H(z))
  with Lambda_2s = 8.22458 s^-1, lambda_alpha = hc/E_21 = 121.567 nm, E_2 = chi/4 = 3.3996 eV,
  E_21 = 3 chi/4 = 10.1988 eV, chi = 13.5984 eV, alpha_B = 2.84e-13 (T_m/1e4)^-0.79 cm^3/s
  (RECFAST's case-B fit) evaluated at the MATTER temperature, photoionisation at the RADIATION
  temperature, and the RECFAST fudge as a declared option (default f = 1.125, the CAMB default;
  its effect is measured and reported). The C factor is the ratio of the ground-state downward
  channels (2s two-photon + Lyman-alpha escape) to all level-2 loss channels (the same three-level
  steady state the record's own `sol61_push/.../atomic_checks.py` writes); it is the physically
  correct fate-probability of a level-2 atom, not the escape probability alone.
- Matter temperature by Compton exchange (semi-implicit, QW4's integrator, re-used).
- Reionization as a tanh at z_re, with z_re solved so that the reionization optical depth equals
  the fitted tau = 0.06970882556368713; the visibility damping is then physical.
- **The QW4 optical-depth rescaling `amp = exp(-2 (tau_fit - tau_model))` is REMOVED.** tau_model
  at eta_rec is the optical depth to last scattering (~1, a different quantity from the fitted
  reionization tau), so QW4's rescaling compared two different quantities and inflated the
  amplitude. No amplitude rescaling in this lane: the damping e^{-tau} in the line of sight is
  the whole treatment. (Declared departure D3.)

**2b. Background, hierarchy, line of sight: exactly QW4_BOLTZ** (`qw4_boltz_rhs.py`,
`qw4_boltz_solve.py` physics, copied into this folder so the lane is self-contained and
rerunnable). Tight coupling for tau' >= tau_tc_line, full hierarchy after; the first-order
quadrupole and slip seeded at the switch; late-time radiation truncation below k = 0.02 /Mpc;
C_l = 4 pi int dlnk Delta^2_zeta |Delta_l|^2, Delta^2_zeta = A_s (k/k_p)^{n_s-1}; sources
S_T = g(Theta_0+Psi) + e^{-tau}(Phi'+Psi') + g Theta_1 (Doppler via j_l'), S_E = g Pi.
The Lean DRV1 CDM reductions (dDelta/dTheta/hierDelta/hierTheta/hierRHS) are implemented verbatim.
**L4 is unchanged from QW4** and is re-run.

## 3. Recombination criteria — frozen thresholds (graded, floor)

All reference values below are CAMB 1.6.6 at the record's parameters, whose default recombination
model IS Recfast (fudge 1.125): `zstar = 1090.0334067281956`, `rstar = 144.20504363953336 Mpc`,
`thetastar = 1.0407253303164201` (l_A = pi/theta = 301.866), `tau_maxvis = 280.246 Mpc`
(the conformal time at the visibility maximum).

- **R1 (the headline). z_rec** = the visibility peak, argmax over z of
  g(eta) = tau'(eta) exp(-tau(eta)), tau' = a n_e sigma_T, on the lane's own x_e(z) and its own
  background, refined by a parabola through the three points around the peak. Line:
  **|z_rec/1090.0334067 - 1| <= 0.02** (2 %). Justification, written before the run: a RECFAST-type
  three-level history reproduces a full recombination code to ~0.5-1 % in z_rec; 2 % is the generous
  line, and it is the *record's* number (CAMB zstar), not this code's. QW4's 1281.4 misses by 17.6 %.
- **R2 (sound horizon). r_s = int_0^{eta_rec} c_s d eta**, c_s^2 = 1/(3(1+R)),
  R = 3 rho_b/(4 rho_gamma). Line: **|r_s/144.20504364 - 1| <= 0.05** (5 %). QW4's 129.47 misses by
  10.2 %. This tests the whole chain (z_rec, eta_rec, the sound speed), not just the peak.
- **R3 (helium table).** From the lane's own helium Saha: the He III->He II half-recombination
  redshift z(f3=0.5) in **[5000, 7000]** and the He II->He I half-recombination redshift
  z(f2=0.5) in **[1800, 2800]**; the helium electron contribution per H nucleus at z = 1500 must be
  **<= 0.01** (helium neutral at last scattering). These are the analytic Saha expectations at the
  record's Y_p = 0.24 and are code-independent.
- **R4 (optical-depth table).** The optical depth to z = 1100 from the lane's own x_e and
  background: **tau(1100) in [0.5, 2.0]** (the CMB photosphere is at optical depth of order
  unity). The full table tau(z) at z = 1500, 1300, 1200, 1100, 1000, 900, 800, 500, 200, 0 is
  reported beside it. QW4's 0.196 misses by 5x. **Additionally reported, not graded:** the
  point-by-point comparison of x_e(z) with CAMB's Recfast over z = 1500..800 (QW4 was a factor
  2-10 low at z = 1100-1300; a defensible history must be within ~10 % there).

## 4. The analytic limits — frozen thresholds (graded, floor; unchanged from QW4_BOLTZ)

**L1 — Sachs-Wolfe plateau.** D_l = l(l+1) C_l^TT/(2 pi).
 (a) Flatness: max/min of D_l over l = 2..10 **<= 1.30**.
 (b) Level: the mean D_l over l = 2..10 within **25 %** of D_l^SW = A_s T_0^2, T_0 =
     (Theta_0+Psi)/zeta on superhorizon scales at eta_rec from this code's own solution
     (k = 1e-3, 3e-3 /Mpc), A_s = exp(lnA)*1e-10, with int dlnk j_l(k chi)^2 = 1/(2l(l+1))
     verified numerically at l = 2, 5, 10.
 (c) Conservation: for k = 1e-3 and 3e-3 /Mpc, |(Theta_0+Psi)(eta_rec)/(Theta_0+Psi)(eta_hc) - 1|
     **<= 0.02**, eta_hc = 1/k. (QW4 reported this NOT EVALUATED; this lane evaluates it and
     reports the two numbers.)
  PASS iff (a) and (b) and (c). **Known prior: QW4 measured 1.18 / 76.7 / not evaluated.** If the
  level fails again the measured ratio and the resolution dependence are reported first.

**L2 — acoustic peak scale.** r_s and l_A = pi(eta_0 - eta_rec)/r_s from the code.
  **l_A within 15 % of CAMB's 301.866**; **l_peak = argmax D_l over l in [150, 300] in
  [200, 260]**; **l_peak/l_A in [0.68, 0.78]**. (QW4's own pre-grade correction D1, adopted here
  as frozen; the 15 % carried the recombination residual that R1 now removes.)
  PASS iff all three.

**L3 — Silk-damping envelope.** Fit ln D_l = c - (l/l_D)^2 over l = 800..2000. Analytic
  k_D^{-2} = (16/15) int_0^{eta_rec} d eta/tau'(eta), l_D = k_D (eta_0 - eta_rec).
  PASS iff the fit is well defined (**correlation of ln D_l with l^2 >= 0.98**), **l_D > 400**, and
  **|l_D,fit/l_D,analytic - 1| <= 0.30**.

**L4 — the Lean DRV1 CDM reductions** (exactly QW4's L4a-L4e, 4096 random points, seed 20261211,
relative tolerance 1e-12; L4e is the record MUTATE v = 1/10 and must FAIL). PASS iff L4a-L4d pass
and L4e fails as predicted.

## 5. The frozen C_l checks (record: DRV1 A10 section 2, P17)

- **C0 (verification of the record's numbers, not a new claim).** Re-run the record's exact CAMB
  1.6.6 comparison (F1A canonical B2 cold fit, production vs approximations off/late,
  DoLateRadTruncation False, AccuracyBoost 3, lAccuracyBoost 3, IntTolBoost 4, TimeStepBoost 4,
  lensed TT/EE/TE, l = 2..2500) and report TT/EE/TE against **0.1** (record 0.018/0.026/0.019).
- **C1 (this code's own frozen statistic).** The same statistic between this code's **production**
  and **high-accuracy** settings (section 6), TT/EE/TE, l = 2..min(l_max). Required for STRETCH:
  **C1 <= 0.1** for TT, EE and TE. **Known prior: QW4 228.1.**
- **C-KA (reported, not graded).** This code's TT against CAMB's TT at the same cosmology: the
  fractional difference at the first three peaks, at l = 1000 and l = 2000.

## 6. Settings frozen for the convergence study (written now, changed only by a DEPARTURES entry)

- **Production:** N_k = 120 log-spaced k in [3e-5, 0.22] /Mpc, l_max = 500, tau_tc_line = 2.0,
  dt_max = 0.2 Mpc.
- **High accuracy:** N_k = 240, l_max = 700, tau_tc_line = 6.0, dt_max = 0.1 Mpc.
- **Convergence sweep (the C1 study):**
  (i) N_k in {60, 120, 240} at l_max = 500, tau_tc = 2.0, dt = 0.2;
  (ii) l_max in {350, 500, 700} at N_k = 120, tau_tc = 2.0, dt = 0.2;
  (iii) the tight-coupling line tau_tc in {2, 4, 6, 10} at N_k = 120, l_max = 500, dt = 0.2,
        reported two ways: the C1 statistic and the **frozen-k** transfer error
        |Delta_l^{tau_tc}(k_f) - Delta_l^{10}(k_f)|/|Delta_l^{10}(k_f)| at the frozen
        k_f = 0.05 /Mpc for l = 2..20 (the tc error is O((k/tau')^2), so a frozen k is the
        clean instrument).
  The convergence **order** is estimated from the successive differences: for a scheme of order p,
  |C_l(N1) - C_l(N2)|/|C_l(N2) - C_l(N3)| = (N2/N1)^p for a factor-of-2 refinement; p is reported
  per multipole band (l = 2..100, 100..350, 350..700) as the median of the per-l estimate, and the
  C1 metric itself is reported at the frozen production/high pair.
- All settings use the same k range and the same physics switches; only the named quantity moves.
- Both footings run: the Boltzmann step contains no a0, so the two runs must be bit-identical
  and that is verified (a stated identity, never pooled).

## 7. MUTATE and controls (frozen predictions, written before the runs)

- **M1 (twin: sign of the gravitational driving term is required).** In the photon dipole replace
  +k Psi by -k Psi and -Psi' by +Psi' (only the driving term flipped). Predicted: **L1 FAILS**
  (flatness and/or level). If M1 passes, the criterion was wrong -> DEPARTURES.
- **M2 (twin: the neutrino octupole is required).** Truncate the neutrino hierarchy at l = 2
  (N_3 = 0 and N_l = 0 for l >= 3; photons unchanged). Predicted: the TT C_l shifts by **more than
  0.1 cosmic variance** somewhere in l = 2..min(l_max) at the same settings, and the code records
  l. QW4's M2 diverged numerically (l = 2 truncation unstable); if it diverges again the twin is
  recorded NOT EVALUATED and the truncation instability is named.
- **M3 (twin: the recombination is required).** Replace this lane's x_e(z) by QW4's x_e(z)
  (z_rec 1281.4, tau(1100) 0.196) and re-run production. Predicted: **R1 FAILS** and **L2's
  l_A and/or l_peak FAILS**. This twin is the direct test that the recombination replacement is
  load-bearing and not cosmetic.
- **K1 (control, no-op).** The same settings run twice: C_l agree to 1e-10 relative.
- **K2 (control, the RHS is the solver's RHS).** The evolved state's derivative at a random time
  against a 4th-order finite difference of the solver's own trajectory, <= 1e-8 relative (scaled
  by the largest term). QW4 did not run this; it is cheap and it gates this run.
- **K3 (control, the Einstein constraint).** The (0-i) momentum constraint residual along the
  production run stays <= 1e-3 of its largest term. QW4 did not store it; it is reported.
- **K-E (control, polarization).** The code's TE against CAMB's: cross-correlation coefficient over
  l = 2..1500 >= 0.9, first EE peak within 5 % of CAMB's.
- **K-ISW (control, ISW combination).** D_l over l = 2..15 against CAMB: correlation >= 0.95 and
  mean ratio in [0.8, 1.2].
- **K-REC (control, recombination vs the reference).** The lane's x_e(z) against CAMB's Recfast
  x_e(z) at z = 1500, 1400, 1300, 1200, 1100, 1000: reported point by point; PASS iff every ratio
  is within [0.90, 1.10] (a known-answer check of the new solver against the reference code at the
  same parameters). This is the gate that the recombination implementation is right.
- A twin that passes, a control that fails, or a known answer that fails forces **NO VERDICT** on
  the row it guards and DEPARTURES.md says which criterion was wrong.

## 8. Words (frozen)

- **FLOOR DELIVERED** iff R1, R2, R3, R4, L1(a,b,c), L2, L3, L4, C0, and K-REC all PASS, M1 and M3
  fail as predicted, the RHS dump exists and is inspectable, and K1 passes.
- **STRETCH ACHIEVED** iff FLOOR DELIVERED and C1 <= 0.1 for TT, EE and TE, with C0 reproduced
  (each <= 0.1) and every ratio reported.
- Otherwise **OPEN (named step)** or **PARTIAL (exact pass/fail table)**: the failing check is
  named first, with its measured value and threshold printed separately, and the remaining open
  steps are listed at the end of REPORT.md.
- Numbers are never adjusted to meet a line; a threshold is never moved after a run. Any
  correction of a criterion that was wrong as written is a DEPARTURES entry recorded before the
  graded number it affects.

## 9. Deliverables

FROZEN_CRITERIA.md (this file, alone first); REPORT.md; DEPARTURES.md; SOURCES.md;
`qw5_boltz2_recomb.py` (the RECFAST-type solver) -> `recomb2.out`;
`qw5_boltz2_rhs.py` (the hierarchy RHS + the Lean reductions) -> `rhs2_dump.out`;
`qw5_boltz2_solve.py` (the solver and line of sight) -> `solve2_*.json`;
`qw5_boltz2_conv.py` (the settings-convergence study) -> `conv.out`, `conv2.json`;
`qw5_boltz2_checks.py` (L1-L4, R1-R4, C0, C1, K, MUTATE) -> `checks2.out`,
`QW5_BOLTZ2_results.json`; twins and controls under `twins/` and `twins/controls/`;
the CAMB reference capture `camb_ref.out`. Scratch stays in `_scratch/` and is NOT committed.
No absolute paths in committed outputs.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
