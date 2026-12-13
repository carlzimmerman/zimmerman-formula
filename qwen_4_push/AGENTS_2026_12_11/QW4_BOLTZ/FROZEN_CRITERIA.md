# QW4_BOLTZ FROZEN CRITERIA — the scalar-mode Boltzmann hierarchy, from scratch

Committed ALONE, before any script, number or build output exists in this folder
(`git log --oneline -1 -- qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/FROZEN_CRITERIA.md`).
TEST lane, quarantined. Adopts nothing, relabels nothing, changes no gate word.
kappa = 1/2, the share 5.41 and L* are FITTED; footings never pooled. Footings canonical
(a0 = 9.3603e-11 m/s^2) and alt (a0 = 1.1312e-10 m/s^2) are graded separately where a0
enters; **in this lane a0 does not enter at all** (the Boltzmann step is GR plus the record's
own B2 fit): both footings give bit-identical C_l, and that is stated, never pooled.
No network. No fabricated numbers. An honest FAIL is a deliverable.

## 1. The frozen question

CLOSURE.md section 3 ("complete the lattice limit and Boltzmann step") and DRV1 S13d's residual:
the photon/neutrino Boltzmann hierarchy, recombination and the line-of-sight projection are
CLASS/CAMB numerics, and COMPLETE-WITH-NUMERICS was blocked because the compiled CLASS
right-hand side cannot be extracted (FROZEN_CRITERIA_A2.md section 2; Hierarchy.lean header).
This lane implements the scalar-mode hierarchy from the published equations in pure Python +
numpy so that **every right-hand side is written out, inspectable and dumped to disk**, validates
it against four analytic limits, and then attempts the record's frozen C_l check
(DRV1 addendum A10 section 2, P17) with the achieved ratios reported honestly.

## 2. What is built (frozen here; the equations, not a promise of accuracy)

Flat FRW, conformal Newtonian gauge:
ds^2 = a(eta)^2 [ -(1 + 2 Psi) d eta^2 + (1 - 2 Phi) delta_ij dx^i dx^j ].
Background: radiation (photons + N_eff = 3.046 massless neutrinos), CDM, baryons, Lambda,
at the record's own fitted parameters (`closure_2026_11_07/F1A_primary_cmb_audit/parts/
fit_B2_canonical_cold.json`): h = 0.6740783101172539, omega_b = 0.022356930725653812,
omega_c = 0.12094167604861616, ln(1e10 A_s) = 3.0752412883011813, n_s = 0.9670711462125764,
tau = 0.06970882556368713. T_CMB = 2.7255 K. Y_p = 0.24 (stated, standard, not fitted here).
Tight coupling for eta <= eta_tc (tau' >= tau_tc_line), full hierarchy after; the switch
value is a numerical setting, frozen per run in section 6.

Species and variables (all real; k in 1/Mpc, eta in Mpc; kappa = 1/2 enters nothing here):
- Photons: Theta_0 (delta_gamma = 4 Theta_0), Theta_1, ... Theta_l; E_l polarization.
- Neutrinos: N_0 (delta_nu = 4 N_0), N_1, ... N_l (massless, no scattering).
- CDM: delta_c, theta_c. Baryons: delta_b, theta_b (theta = k v, units c = 1).
- Metric: Phi, Psi.

Photon hierarchy (Ma & Bertschinger 1995, conformal Newtonian, tight-coupling/scattering form):
  Theta_0' = -k Theta_1 - Psi'
  Theta_1' = k (Theta_0 - 2 Theta_2) / 3 + k Psi + tau' (Theta_1 - v_b)
  Theta_2' = 2 k (Theta_1 - 3 Theta_3) / 5 - tau' Theta_2 + tau' Pi / 10
  Theta_l' = k [ l Theta_{l-1} - (l+1) Theta_{l+1} ] / (2l+1) - tau' Theta_l      (l >= 3)
  Theta_{l_max+1} := 0.
Neutrino hierarchy: identical streaming, tau' = 0, N_{l_max+1} := 0.
Polarization (E-mode, standard closure, validated by control K-E):
  Pi = Theta_2 + E_2
  E_0' = -k E_1 - Psi' + tau' sqrt(6) Pi
  E_1' = k (E_0 - 2 E_2) / 3 + k Psi
  E_2' = 2 k (E_1 - 3 E_3) / 5 - tau' E_2 + tau' Pi / 10
  E_l' = k [ l E_{l-1} - (l+1) E_{l+1} ] / (2l+1) - tau' E_l                (l >= 3)
CDM: delta_c' = -theta_c + 3 Phi';  theta_c' = -H theta_c + k^2 Psi.
Baryons: delta_b' = -theta_b + 3 Phi';  theta_b' = -H theta_b + c_b^2 k^2 delta_b + k^2 Psi
  + (tau'/R)(theta_gamma - theta_b),  R = 3 rho_b / (4 rho_gamma), theta_gamma = k Theta_1,
  c_b^2 = k_B T_b / (m_H c^2) (small; its value is printed).
Tight coupling (tau' large; the eta <= eta_tc sector): the standard photon-baryon fluid,
  delta_gamma' = -(4/3) theta_gamma + 4 Phi',  delta_b' = -theta_b + 3 Phi',
  v' = [ k delta_gamma / 4 + k Psi (1+R) - R H v + R c_b^2 k^2 delta_b ] / (1+R),  v = v_gamma = v_b,
  and the first-order slip is retained in the code as an option but the production run uses
  Theta_1 = v_b = v (the slip is a listed approximation, section 7).
Einstein sector (derived by symbolic linearization in the lane's `qw4_boltz_einstein.py`, printed):
  k^2 Phi = -(3/2) H^2 sum_i Omega_i [ delta_i + 3 H (1+w_i) theta_i / k^2 ]
  k^2 (Phi - Psi) = 3 H^2 sum_{i=gamma,nu} Omega_i Theta_{2,i}
recombination: a published RECFAST-type fit (Seager-Sasselov-Scott 1999/2000 three-level atom:
Saha above z = 1500, Peebles/recfast ODE below, case-B alpha_B, Lambda_2s = 8.22458 s^-1,
the published fudge factor), helium by Saha for He II/He I, reionization imposed as a tanh at
z_re chosen so that the total optical depth equals the fitted tau = 0.06970882556368713.
line of sight (flat sky, scalar): the source is assembled as
  Delta_l^T = int d eta [ g (Theta_0 + Psi) + e^{-tau} (Phi' + Psi') ] j_l(k chi)
              + int d eta g Theta_1 j_l'(k chi)
  (the ISW bracket is frozen as (Phi' + Psi'); its overall sign is fixed by control K-ISW before
  any graded number, and a sign correction is a pre-grade convention fix recorded in DEPARTURES),
  Delta_l^E = sqrt((l+2)!/(l-2)!) int d eta g Pi j_l / (k chi)^2 * 3/4,
  C_l = 4 pi int d ln k Delta^2_zeta(k) |Delta_l(k)|^2, Delta^2_zeta = A_s (k/k_p)^{n_s-1}.
  The exact line-of-sight source terms used in the graded run are printed in `qw4_boltz_los.py`
  and in REPORT.md; two sign conventions (ISW combination; TE sign) are fixed by controls
  K-ISW and K-E **before** any graded number, and any correction is a pre-grade convention fix
  recorded in DEPARTURES.md (no threshold moves).

The RHS of every species is exposed as a function that takes (eta, k, state) and returns the
derivative array; `qw4_boltz_rhs.py --dump` writes the evaluated RHS for a fixed random state
and k set to `qw4_boltz_rhs_dump.out` so the record can inspect it without running the solver.

## 3. Analytic limits — frozen thresholds (graded, floor)

**L1 — Sachs-Wolfe plateau.**
 (a) Flatness: D_l = l(l+1) C_l^TT / (2 pi) over l = 2..10: max/min <= 1.30.
 (b) Level: the mean D_l over l = 2..10 within 25 % of D_l^SW = A_s * T_0^2, where
     T_0 = (Theta_0 + Psi)/zeta evaluated on superhorizon scales at eta_rec from the code's own
     solution (k = 1e-3, 3e-3 /Mpc), A_s = exp(lnA)*1e-10, and the identity
     int d ln k j_l(k chi)^2 = 1/(2l(l+1)) is verified numerically to 1e-6 at l = 2, 5, 10.
 (c) Conservation: for k = 1e-3 and 3e-3 /Mpc, |(Theta_0+Psi)(eta_rec)/(Theta_0+Psi)(eta_hc) - 1|
     <= 0.02, eta_hc = 1/k.
PASS iff (a) and (b) and (c).

**L2 — acoustic peak scale.**
  r_s = int_0^{eta_rec} c_s d eta, c_s^2 = 1/(3(1+R)); l_A = pi (eta_0 - eta_rec) / r_s.
  l_peak = argmax D_l over l in [150, 300].
  PASS iff l_A in [200, 240] and |l_peak - l_A| <= 0.10 l_A.

**L3 — Silk-damping envelope.**
  Fit ln D_l = c - (l/l_D)^2 over l = 800..2000 (least squares on the resolved envelope; the
  fit range and the exact estimator are printed). Analytic:
  k_D^{-2} = (16/15) int_0^{eta_rec} d eta / tau'(eta),  l_D,analytic = k_D (eta_0 - eta_rec).
  PASS iff the fit is well defined (correlation of ln D_l with l^2 >= 0.98), l_D > 400, and
  |l_D,l_fit / l_D,analytic - 1| <= 0.30.

**L4 — the Lean CDM reductions (DRV1 Perturb.lean / Hierarchy.lean).**
  Implemented exactly as the Lean definitions:
  dDelta(w,cs2,eps,H,theta,phid,delta,Q) = -(1+w)(theta-3 phid) - 3 H (cs2-w) delta + eps Q
  dTheta(w,cs2,eps,H,k,theta,delta,psi,Q) = -H(1-3w)theta + cs2/(1+w) k^2 delta + k^2 psi + eps Q
  hierDelta(v,k,theta,phid,m1) = -theta + 3 phid - v k m1
  hierTheta(v,k,H,theta,psi,delta,m2) = -H theta + k^2 psi + v^2 k^2 (delta/3 - m2)
  hierRHS(v,k,lmax,m,l) = v k/(2l+1) (l m_{l-1} - (l+1) m_{l+1}) (m_{lmax+1}=0)
  Checks on 4096 random points (fixed seed 20261211), relative tolerance 1e-12:
  **L4a** cdm_reduction: dDelta(0,csClock=0,0,...) = -theta+3 phid and
       dTheta(0,0,0,...) = -H theta + k^2 psi (exact ring identities; relative residual 0).
  **L4b** cold_reduction: hierDelta(0,...) = dDelta(0,0,0,...), hierTheta(0,...) = dTheta(0,0,0,...).
  **L4c** cold_moments_frozen: hierRHS(0,k,lmax,m,l) = 0 for every l, every lmax (exact).
  **L4d** the lane's own CDM RHS (the code's cdm_rhs) equals the Lean dDelta/dTheta at v = 0,
       relative <= 1e-12.
  **L4e (record MUTATE, must FAIL):** at v = 1/10 the reduction identity L4b must exceed 1e-12.
  PASS iff L4a-L4d and L4e fails as predicted.

## 4. The frozen C_l check (record: DRV1 A10 section 2, P17)

Record's statement (verified before citing, `closure_2026_12_10/DRV1_derivation_spine/SPINE.md`
P17 row and `drv1_a10_camb.out`): CAMB 1.6.6, F1A canonical B2 cold fit, production settings vs
approximations off / late (DoLateRadTruncation False, AccuracyBoost 3, lAccuracyBoost 3,
IntTolBoost 4, TimeStepBoost 4), lensed TT/EE/TE, l = 2..2500:
  max_l |dC_l| / (C_l sqrt(2/(2l+1))) <= 0.1 (TT, EE)
  max_l |dC_l^TE| / sqrt((C_l^TT C_l^EE + (C_l^TE)^2)/(2l+1)) <= 0.1 (TE)
  measured 0.018 / 0.026 / 0.019.
**C0 (verification of the record's numbers, not a new claim).** Re-run that exact CAMB
comparison in this lane with CAMB 1.6.6 from the record's parameter file and report TT/EE/TE.
**C1 (the from-scratch code's frozen statistic).** The same statistic, in the same units, between
the code's own **production** and **high-accuracy** settings (section 6), TT/EE/TE, l = 2..2500.
Required for STRETCH: C1 <= 0.1 for TT, EE and TE. Reported beside 0.018/0.026/0.019, with the
explicit statement that the record's numbers are CAMB production-vs-CAMB-approx-off (an internal
numerical-convergence difference of CAMB) while C1 is this code's settings-convergence difference:
the frozen **line** is what C1 is graded against; the frozen **values** are a reference magnitude,
not a target that a different code can reproduce in kind.
**C-KA (reported, not graded):** the code's TT at the same cosmology against CAMB's TT over
l = 2..2500 (fractional difference at the first three peaks, at l = 1000 and at l = 2000), as a
known-answer check of the implementation; a FAIL here is reported first and names the physics
missing, it does not retract a PASS on L1-L4 (which are internal/analytic).

## 5. MUTATE and controls (frozen predictions, written before the runs)

- **M1 (sign of the gravitational driving term is required).** In the photon dipole replace
  +k Psi by -k Psi (and, for consistency of the mutated system, -Psi' by +Psi' is NOT applied;
  only the driving term is flipped, as the record's MUTATE discipline asks). Predicted: **L1 FAILS**
  (flatness and/or level), while L2/L3 may or may not move. PASS of the twin = the criterion was
  wrong -> DEPARTURES.
- **M2 (the neutrino octupole is required).** Truncate the neutrino hierarchy at l = 2
  (N_3 = 0 and N_l = 0 for l >= 3 at every time; the photon sector unchanged). Predicted: the
  TT C_l shifts by more than 0.1 cosmic variance per multipole somewhere in l = 2..2500, i.e. the
  frozen statistic computed against the unmutated run at the *same* settings exceeds 0.1 at some l,
  and the code records that l. If it does not exceed 0.1, the twin passed: criteria wrong ->
  DEPARTURES with the measured maximum.
- **K1 (control, no-op).** The same settings run twice, and the C_l agree to 1e-10 relative.
- **K2 (control, the RHS is the solver's RHS).** The evolved state's derivative at a random
  time, checked against a 4th-order finite difference of the solver's own trajectory, <= 1e-8
  relative (scaled by the largest term).
- **K3 (control, the Einstein constraint).** The (0-i) momentum constraint
  k^2 (Phi' + H Psi) = 4 pi G a^2 sum (rho_i + p_i) theta_i is not used to solve: its residual
  along the production run must stay <= 1e-3 of its largest term (a consistency check of the
  hierarchy against the Einstein sector).
- **K-E (control, polarization convention).** The code's TE and EE against CAMB's at the same
  cosmology: the TE cross-correlation coefficient over l = 2..1500 must be >= 0.9, and the first
  EE peak within 5 % of CAMB's. Used to fix the two E-sector sign conventions before grading.
- **K-ISW (control, ISW combination).** The code's D_l over l = 2..15 against CAMB's: the
  correlation coefficient >= 0.95 and the mean ratio in [0.8, 1.2]. Used to fix the ISW sign
  before grading.

## 6. Settings frozen for C1 (written now, changed only by a DEPARTURES entry)

Production: N_k = 400 log-spaced k in [1e-5, 0.5] /Mpc, l_max = 1400, tau_tc_line = 2.0,
dt_max = 0.5 Mpc (refined automatically near eta_rec so that the tight-coupling and hierarchy
steps resolve c_s k), line-of-sight on 800 eta samples.
High-accuracy: N_k = 800, l_max = 2400, tau_tc_line = 6.0, dt_max = 0.25 Mpc, line-of-sight on
1600 eta samples. Both use the same k range and the same physics switches; only resolution moves.

## 7. Named approximations (reported, never hidden)

(a) recombination is a RECFAST-type fit, not a multi-level code (HyRec/Recfast++): the shift of
z_rec and of the visibility width is measured against CAMB's recombination at the same cosmology
and reported; (b) the tight-coupling slip is dropped after the switch, and the switch line is a
setting; (c) lensing is NOT in the code (the record's C_l check is lensed; C1 is compared
unlensed-to-unlensed for the code and lensed-to-lensed for C0, stated); (d) the line of sight is
flat-sky with the standard j_l projection and the low-l exactness is limited by the
line-of-sight quadrature; (e) c_b^2 is the ideal-gas baryon value; (f) neutrinos massless,
N_eff = 3.046, no spectral distortions; (g) reionization is a tanh at z_re fixed by tau.

## 8. Words (frozen)

- **FLOOR DELIVERED** iff L1, L2, L3, L4 all PASS, the RHS dump exists and is inspectable, and
  M1 fails as predicted. L4 includes the record's MUTATE (v = 1/10 must fail).
- **STRETCH ACHIEVED** iff FLOOR DELIVERED and C1 <= 0.1 for TT, EE and TE (the frozen line),
  with C0 reproduced (each <= 0.1) and every ratio reported.
- Otherwise **OPEN (named step)**, with the failing check named first and its measured value and
  threshold printed separately.
- A twin that passes, a control that fails, or a known answer that fails forces the word
  NO VERDICT on the affected row, and DEPARTURES.md says which criterion was wrong.

## 9. Deliverables

FROZEN_CRITERIA.md (this file, alone first); REPORT.md; `qw4_boltz_einstein.py` (the symbolic
derivation of the Einstein sector) -> `einstein_derivation.out`; `qw4_boltz_rhs.py` (all RHS
functions + Lean reductions + dump) -> `rhs_dump.out`; `qw4_boltz_recomb.py` ->
`recomb.out`; `qw4_boltz_solve.py` (background + hierarchy + line of sight) -> `solve.out`;
`qw4_boltz_checks.py` (L1-L4, C0, C1, K, MUTATE) -> `checks.out`; `qw4_boltz_camb_verify.py`
-> `camb_verify.out`; `QW4_BOLTZ_results.json`; MUTATE outputs (`*_MUTATE.out`); DEPARTURES.md;
SOURCES.md. Scratch stays in `_scratch/` and is not committed. No absolute paths in committed
outputs.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
