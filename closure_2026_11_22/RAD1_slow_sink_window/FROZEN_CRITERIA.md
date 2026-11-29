# RAD1 FROZEN CRITERIA: a slow sink field, does a window open? (2026-11-22)

Scratch theory lane, untracked; no commit, no push, no download, no edit of an existing file (every script is new or a
modified copy in this folder). CPU only, nice -n 19, < 2 GB, < 1 h compute, at most 4 processes (the machine is
shared with SHK2 and SKE1, which are not read further or touched). Written after INVENTORY.md and before any script or
number of this lane; hashed into FROZEN_SHA256.txt with the UTC time; never edited after. Changes go to AMENDMENTS.md
(POST HOC if written after any number). Cold dark energy is a gravitating field component, never a particle; psi is a
classical field, never a particle. Footings canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2, graded separately, never
pooled. kappa = 1/2 FITTED; not theory closed. Adopts nothing.

**Disclosure (not blind).** STP1, DSW1, SHK1, ACT2, DEX1, VSH1, AKS1 results are known (INVENTORY.md). No RAD1 number
exists. Hand estimates in section 7 were made from STP1's numbers and dimensional reasoning only.

## 1. Question

Form B's held law is the unique static state inside a standing region (T2) and the held energy minimum at fixed charge
(ACT2 E3). Every attempt to make arriving charge stop on it has failed for want of an energy outlet. STP1's sink (a0 ->
a0 e^{beta Theta psi} in W, psi at speed c) is healthy but removes 2e-15 to 4e-13 of the held oscillation energy per
Hubble time. Does lowering psi's wave speed to c_psi (in the khronon frame) open a window where the held or hot charge
cools in time, the law is not distorted, and the bounds hold?

## 2. Base and notation

Newtonian order, khronon frame, K = 4 pi G. ACT2's L_ACT2 in reading (O) plus

    L_psi = (c^4 / 16 pi G) (psi_t^2 / c_psi^2 - |grad psi|^2)        (no potential, no background roll; light mass ignored)

- **(i) C-C** (STP1): W(|P|; a0) -> W(|P|; a0 e^{beta Theta psi}). Linear source sigma_i = (a0^2/K) u(s),
  u = w - wstar = 2 w - s^2/(1 - s), w = -s - ln(1 - s), s = G N_held(<r) / (r^2 a0).
- **(ii) C-T**: L += -beta2 psi 3 p_c, p_c the clock fluid's pressure (SHK1's internal-energy dof; 3 p = 2 rho e at
  gamma = 5/3): psi coupled to the internal-energy part of the clock's spatial stress trace. Ungated.
- **(ii') reported only**: source rho |v|^2 + 3 p (the full Newtonian spatial trace of the clock in the khronon frame).
- psi is sourced by nothing else. Run units G = a0 = M_b = 1 (r_M = sqrt(G M_b/a0), v_f = (G M_b a0)^(1/4)), cd = c/v_f,
  cpd = c_psi/v_f. Cells: z = 0, log M_b in {9.4, 10.45}, k in {2, 3}, both footings (8 cells; x_k, x_ta, X_s from
  closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json). Plummer baryons b = 0.3 r_M (as the shell runs).

## 3. Part 0: structure

**0(a) reversibility / uniqueness (theorem level).** Assumptions stated in RESULT.md: (A1) deterministic, autonomous
dynamics with a locally Lipschitz vector field (two-sided uniqueness); (A2) the held law is an exact static state
(T2); (A3) a conserved, continuous energy (ACT2 B1/E1 between switch events). Lean (`RAD1.lean`, from
fable_independent_2026/lean_2026 with `lake env lean`):
- L1 equilibrium_forever: V Lipschitz, f a global solution of f' = V(f), V(x*) = 0, f(t1) = x*  =>  f(t) = x* for all t
  (Mathlib ODE_solution_unique_univ).
- L2 never_arrives: f(t0) != x*  =>  f(t) != x* for all t.
- L3 no_asymptotic_approach: E continuous, E(f(t)) = E(f(0)) for all t, E(f(0)) != E(x*)  =>  f does not tend to x*.
- L4 cusp_arrival (sharpness): f(t) = (1 - t)^2 solves f' = -2 sqrt(f) on [0, 1] and reaches the equilibrium 0 at t = 1.
- L5 deep energetics algebra (0(b)); L6 the monopole power at c_psi = c equals STP1's and scales as c/c_psi.
- Twin `RAD1_MUTATE.lean`: L1's conclusion for the cusp field with the Lipschitz hypothesis dropped; must FAIL.
Word: CERTIFIED (RAD1.lean exit 0 and twin fails) / NOT CERTIFIED.

**0(b) energetics (sympy + quadrature, `rad1_part0.py`).** At the same layout the gravitational energy is the same,
so E_held - E_hot = E_W - KE_hot (ACT2's dust term K N^2/(2 mu_out^2) and the held mu_in^2 h^2/(2K) are dropped and
sized). Deep isothermal limit (sympy, residual 0 required): E_W per unit held charge = v_f^2/2; isotropic
dispersion-supported sphere of the same profile, sigma^2 = v_f^2/2, KE per unit charge = 3 v_f^2/4. Numbers per cell
(Plummer law profile): ratio Rk = KE_iso(< R_k) / E_W(< R_k), with KE_iso from the isotropic Jeans equation for the
held charge in the law's total field, pressure integrated from infinity on the law extended beyond R_k.
- Graded reading G (no tail, ACT2's skin): word DOWNHILL (sink needed, no source) if Rk >= 1.05 in 8/8 cells per
  footing; UPHILL (source needed) if Rk <= 0.95 in 8/8; LEVEL otherwise.
- Reported: R1 with the held field's tail beyond R_k added to E_W; R2 truncated sphere (zero pressure at R_k).
- Reconciliation (reported): SHK1's measured heat / E_W 1.28-2.69 (no tail), 0.63-1.29 (tail); ACT2 W_sw (L2) / E_W.

## 4. Part 1: the slow sink field

**P1 derivation (sympy, `rad1_derive.py`; every line residual 0 or the stated identity):**
- D1 field equation (c^4/8 pi G)(lap psi - psi_tt/c_psi^2) = beta sigma.
- D2 outgoing wave f(t - r/c_psi)/r solves the source-free equation; D3 energy density
  e = (c^4/16 pi G)(psi_t^2/c_psi^2 + |grad psi|^2) >= 0 and flux S = -(c^4/8 pi G) psi_t grad psi obey
  d_t e + div S = -beta sigma psi_t on shell.
- D4 compact monopole power P = 2 G beta^2 Sdot^2 / (c^4 c_psi); at c_psi = c it equals STP1's 2 G beta^2 Sdot^2/c^5
  (difference 0); exponent n = -d ln P / d ln c_psi at fixed source = 1.
- D5 extended source without the quasi-static expansion: spherical average (1/2) Int_{-1}^{1} e^{i kappa mu} dmu =
  j0(kappa); far field r psi = -(beta/8 pi A) Int dV' sigma averaged over t +- r'/c_psi; radiated energy
  E_rad = (2 G beta^2/(c^4 c_psi)) Int dw/2pi |w S^(w, k = w/c_psi)|^2, S^(w, k) = FT_t Int sigma j0(k r) dV.
- D6 the static equation has no c_psi; D7 homogeneous mode (c^4/(8 pi G c_psi^2))(psi'' + 3 H psi') = -beta sigma_bar,
  so the cosmic drift scales as (c_psi/c)^2; D8 a background roll at fixed (1 + w) scales as c_psi/c.
- D9 (hand derivation, reported) Cherenkov: a compact source in uniform motion radiates iff v > c_psi.

**P1 numbers.** Sources (prescribed, no back-reaction; valid where the radiated fraction is << 1, an estimate above):
- **S-PL** (graded for (i)), `rad1_pl.py`: copy of STP1's shell code (stp1_shells_A3.py forces/integrator, ETA 0.01,
  RC 0.05). 500 held shells on the discrete equilibrium of the Plummer law out to x_k (STP1's KA-S bisection; Q from
  0.01 to Qlaw(x_k)), kicked outward in phase, v_i = eps sqrt(g_i r_i), f_osc0 = eps^2 in {0.1, 0.3} (graded 0.3) and
  0 (KA). E_osc = injected kinetic energy. Run T_w = 2 Gyr. Source binned onto 320 log bins in [0.02, 4 x_k]
  (8-point Gauss-Legendre per bin, s from the sorted held charge, tail included), N_t = 4096 samples.
- **S-FL** (graded for (ii)), `rad1_fluid.py`: copy of SHK1's shk1_fluid.py with a recorder only (no physics change),
  supply S1 (p = 1.5), N_z = 400, arms BASE (hot charge only) and MAIN (switch), 4 runs per arm (footing x log M_b).
  Binned sources (i) held u(s), (ii) 3p = 2 rho e, (ii') rho v^2 + 3p on 320 log bins in [0.02, 400], N_t = 4096
  uniform in [ts, t0].
- E_rad(c_psi) by D5 with bin-volume-averaged j0, from the time derivative of each bin's content (held constant
  outside the record, so no truncation step). Resolution check: E_rad with 160 bins within a factor 2 of 320 bins,
  else that (cell, c_psi) is UNRESOLVED (counts as not passing).
- c_psi grid: 61 values log-spaced from 0.3 km/s to c.

**Bounds (beta_max(c_psi) = min of the three).**
- Local static line (primary): max over r <= R_k of |Delta log10 g_obs| <= 0.054 dex, from the exact law
  g = y + (1 + delta) s(y/(1 + delta)), delta(r) = beta psi(r) = (2 beta^2/cd^4) |Phi_u(r)| (static held profile incl.
  tail). For (ii): 2 beta2 max|psi| = (4 beta2^2/cd^4) max |Phi_3p| <= 0.054 ln 10 = 0.124 on the run's t0 state.
- Cosmic line (STP1's): |beta Delta psi_cos| <= 1e-3 since z = 3; beta_cos(c_psi) = beta_cos(c) c/c_psi with
  beta_cos(c) = STP1's 253 / 250 (read from stp1_numbers.json). For (ii): 2 beta2^2 eps2 I_cos (c_psi/c)^2 <= 1e-3 with
  eps2 = 0.265 (300 km/s / c)^2 and I_cos = 1.6247 (STP1).
- Health H (coupling (i)): the second variation about the law, minimised over delta P pointwise, is
  Int [(2 beta^2/cd^4) q(s) chi^2 + |grad chi|^2] with q = (4 w w'' - s w' w'' - w'^2)/w''. PASS if the radial l = 0
  operator -lap + U has no negative eigenvalue on the Plummer law (domain to 20 x_k). beta_H is reported. STP1's local
  T3 pairing at beta_max is reported only (its pairing of s = 0.95 with k = 1/(11 R_k) is not a mode that fits).
  Health for every coupling also needs the psi kinetic coefficient > 0, gradient coefficient > 0, real c_psi.
- Strict reading (reported): STP1's |delta a0/a0| <= 1e-3 local line (and 2 beta2 |psi| <= 1e-3).
- Lenient reading (reported): the cosmic line also at delta <= 0.249 (the 0.054 dex equivalent in the deep regime).

**The window.** At each c_psi and cell, with beta = beta_max(c_psi): cooling rate Gamma = E_rad(T_win) / (E_ref T_win),
t_cool = 1/Gamma. A (cell, c_psi) PASSES if all hold:
- W1 t_cool <= 2 Gyr (frozen line). S-PL: T_win = 2 Gyr, E_ref = E_osc. S-FL (ii) BASE: E_ref = time mean of the total
  heat U = Sum dM e over the window; windows [t_hot, t0] (t_hot: first U >= 0.01 U(t0)) and the last 2 Gyr; the
  smaller t_cool is used (the favourable choice, so a NO WINDOW is robust).
- W2 beta within all three bounds (by construction) and H PASS (else the point is UNHEALTHY).
- W3 escape: R_esc / c_psi <= 2 Gyr, R_esc = R_k for (i), R_hot (outermost zone with (gamma-1) e >= 0.05 r g at t0)
  for (ii).
- W4 resolved.
Words per coupling and footing (graded cells: (i) S-PL f_osc0 = 0.3, 4 cells; (ii) S-FL BASE, 2 cells), precedence
top-down: ALREADY CLOSED (inventory line) > NOT EVALUABLE (a gating known answer fails) > UNHEALTHY (passing points
exist only with H failing) > WINDOW OPENS (a c_psi range, in km/s, where every graded cell passes) > WINDOW AT ONE
MASS (a range where every cell of one mass passes) > PARTIAL (some cell passes somewhere) > NO WINDOW. Lane word = the
better of (i) and (ii). Reported margin: max over c_psi of (2 Gyr / t_cool) per cell (1 means the line is met).

**Known answers (gate).**
- KA-R: the pipeline on a synthetic Gaussian breathing source (a = 1, omega 1, 32 periods) reproduces
  E_rad = Gamma (eps omega)^2 (T/2) exp(-(omega a/c_psi)^2/2) within 2e-2 at omega a/c_psi in {0.1, 1, 2}. Fails ->
  Part 1 NOT EVALUABLE.
- KA-S: the static kernel on STP1's point-mass profile reproduces STP1's kernel_max and beta_max_local within 1 % in
  the 8 z = 0 cells. Fails -> Part 1 NOT EVALUABLE.
- KA-PL: f_osc0 = 0 keeps max |r/r0 - 1| <= 1e-3 over 2 Gyr; the kicked runs keep |E(t) - E0| <= 0.05 E_osc. Fails ->
  (i) NOT EVALUABLE.
- KA-F: the recorder copy reproduces SHK1's stored E_end and held_charge (fluid_runs_S1/*.json) to 1e-9 relative.
  Fails -> (ii) NOT EVALUABLE.

**Constraints (reported, each with a one-word status).** C1 does ordinary matter source psi (sympy: d source / d rho_b)
-> Cherenkov by fast ordinary matter; C2 Solar System (force on baryons; a0 at the Sun within the local line); C3
GW170817 (tensor kinetic term untouched); C4 CMB/BBN (when psi is first sourced; Omega_exch at beta_max); C5 the
radiated energy budget (Omega_psi bound; psi-wave equation of state w = c_psi^2/(3 c^2)); C6 escape / trapping
(gravitational refraction O(Phi/c^2); absorption by neighbours bounded by the emission efficiency, by reciprocity);
C7 rolling-DE roll bound on beta (if psi is DEX1 (ii-b)'s rolling scalar).

**Clusters (reported, not graded).** From the S-PL and S-FL efficiency curves versus Mach number M = v_f/c_psi: the
efficiency per dynamical time at M = 4 (v ~ 1000 km/s against c_psi ~ 250 km/s) relative to M = 1, the c_psi of peak
efficiency against rule 5's v_vir = 265.8 / 288.1 km/s, and whether the supersonic regime (M > 1) leaves fast systems
hot. Said plainly either way.

## 5. MUTATE (must bite)

- MT1 c_psi = c: D4 reduces to STP1 (difference 0) AND the window machinery at c_psi = c with beta = 253 / 250 gives
  2 Gyr / t_cool <= 1e-3 in every graded (i) cell (STP1's no window). Bites if both.
- MT2 ghost psi (kinetic sign flipped): e unbounded below and the radiated flux reverses (anti-damping): health FAILS.
- MT3 c_psi^2 -> -c_psi^2: omega^2 = -c_psi^2 k^2, growth rate unbounded in k (ill-posed): health FAILS.
- MT4 no retardation (j0 = 1, the quasi-static formula extrapolated): its best margin over the grid exceeds the
  retarded one by >= 10x in every graded (i) cell. Bites if so (the form factor is load-bearing).
- MT5 beta -> -beta: an invariance check, not a bite: every number identical (relative <= 1e-12).
- Lean twin fails.

## 6. Outputs

`python3 -I -B` scripts, each writing .out + .json; large binned source arrays go to the scratchpad (regenerable).
RESULT.md: words first, short plain sentences; derived vs estimated vs assumed; caveats (kappa = 1/2 FITTED; not
theory closed; cold dark energy a gravitating field component, never a particle; psi a field, no particle; adopts
nothing; nothing committed). Never say the data favour the framework over LCDM.

## 7. Hand estimate (before any number)

- 0(a) CERTIFIED, 85 % (Lean API risk only).
- 0(b) G: Rk ~ 1.5 deep (3/4 against 1/2 per unit charge), DOWNHILL by ~v_f^2/4 per unit charge, 85 %. R1 (tail
  doubles E_W): UPHILL, 75 %. SHK1's ranges consistent, 70 %. ACT2's W_sw ~ E_W because it assumed arrival at rest.
- D4 n = 1, 95 %. Below c_psi ~ v the j0 form factor cuts the power; the best c_psi sits near the inner orbital speed.
- Coupling-free bound: at the local line, E_rad ~ D Sdot^2 F^2 /(Phi c_psi) in run units, so the best fraction per
  dynamical time is ~ D (delta S / S)^2 at c_psi ~ v.
- (i) best margin 1e-4 to 1e-1; NO WINDOW 80 %, WINDOW AT ONE MASS 10 %, WINDOW OPENS 10 %.
- (ii) the hot charge settles hydrostatically and a static source does not radiate; best margin 1e-3 to 0.3;
  NO WINDOW 75 %.
- Cosmic line binds above c_psi ~ 30-150 km/s, the local line below; H passes at beta_max 80 %; STP1's local T3
  pairing fails above beta ~ 5e3 (reported) 70 %.
- Clusters: at M ~ 4 the efficiency is lower than at M ~ 1 (the right direction for rule 5, qualitatively), 60 %;
  moot without a window.
- MT1 90 %, MT2 95 %, MT3 95 %, MT4 80 % bite.
