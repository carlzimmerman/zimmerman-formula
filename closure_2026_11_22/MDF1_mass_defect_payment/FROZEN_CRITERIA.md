# MDF1 FROZEN CRITERIA: mass-defect payment of the switch (2026-11-22)

Scratch theory lane, untracked; no commit, no push, no download, no edit of an existing file. CPU only, nice -n 19,
< 1 GB, < 1 h. Written after INVENTORY.md and before any script or number of this lane. Cold dark energy is a
gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2, graded
separately, never pooled. kappa = 1/2 FITTED; not theory closed. Adopts nothing. Parallel lanes SHK4 and PMX1 are not
touched.

Disclosure (not blind). Before freezing I read ACT2, STP1, DSW1, RAD1, MBS1 (+ REQUIREMENTS), DEX1, BI1, R541B, CQ4,
RRG1 RESULT files, ACT2's act2_numbers.py (definition of U_P) and the structure of act2_numbers.json,
stp1_numbers.json and rrg1_budget.json, including the x_k values of the rows used here, ACT2's W_sw / Delta_L per cell
and STP1's Pi_front at two cells (0.4963, 0.4945). Hand estimates in section 6 were made before any script.

## 1. Question

ACT2's count switch (reading O) lowers the clock's stiffness at fixed (phi, N) and does work W_sw > 0 that nothing pays.
Proposal: pay it from the switching charge's own rest energy, delta N c^2 = -W_sw locally at the event (a mass defect),
so that total T^{mu nu} (rest energy included) is conserved and the Noether charge is broken only at O(v^2/c^2).
Is that consistent and harmless, or does it fail, or is it already closed?

## 2. Base, notation, cells

- Base: ACT2's L_ACT2 in reading (O), Newtonian order, units K = 4 pi G:
  L = (m/2) h^2 + h div P - W(|P|) - |grad Phi|^2/(2K) - rho_b Phi, h = -(phi_t + |grad phi|^2/2 + Phi), m = mu_K(n)^2/K.
  N = m h + div P. Held field A = W'(|P|) P/|P|. W(p) = (a0^2/K) w(K p/a0), w(s) = -s - ln(1 - s);
  W* = (a0^2/K) wstar(s), wstar = s^2/(1 - s) - w (Legendre dual).
- Law profile with point-mass baryons (as ACT2 L2, STP1, DEX1). Units G = a0 = M_b = 1, r_M = sqrt(G M_b/a0),
  v_f = (G M_b a0)^(1/4), t_unit = r_M/v_f. s(x) solves s^2 + s y - y = 0, y = 1/x^2; held charge enclosed
  Q(x) = s x^2; N(x) = Q'(x)/(4 pi x^2); total field g = y + s; W(x) = w(s)/(4 pi).
- Cells: RRG1 rows (closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json, read-only) at log M_b 9.4, 10.45,
  11.5; z = 0, 0.3; k = 2, 3; both footings: 12 cells per footing. x_k from RRG1. Held charge Q_k = Q(x_k) (C*'s S3:
  the law layout inside R_k).
- Cosmic time t(z): flat background, H0 = 67.4 km/s/Mpc, Omega_m = 0.31, Omega_DE = 0.69 (STP1's).
- Event rule tested: at each element's k-th crossing, J = delta N per unit time localized on the element's event, with
  J (c^2 + v^2/2 + Phi) = s_W, where s_W is the field-energy source of the gate (sign: s_W > 0 removes charge).

## 3. Tests (all per footing; numbers per cell)

**M1 Energy-momentum.**
- (a) sympy, 1+1D, fields (phi, P, Phi), arbitrary m(t, x), W, rho_b. Canonical T^mu_nu = Sum_q dL/d(d_mu q) d_nu q -
  delta^mu_nu L. Identity d_mu T^mu_nu + d_nu L|explicit = Sum_q EL_q d_nu q: residual 0 for nu = t and nu = x. Gate
  source f_nu = -(h^2/2) d_nu m. For a front m = M(x - X(t)): f_t + Xdot f_x = 0 (residual 0): the energy source per
  area and time is the front speed V times the momentum source.
- (b) KA-SKIN (known answer, gates M1(e)): static skin, dust side mu_out, held side mu_in -> 0. With h continuous at the
  front and the dust-side decaying solution, the integrated gate force (h_X^2/2K)(mu_out^2 - mu_in^2) equals W(P_X)
  (closed form, sympy) and, by a numerical ODE solve with nonlinear w at s_X in {0.05, 0.5, 0.9} and
  N_out/(mu_out P_X) in {0, 1e-3}: |ratio - 1| <= 1e-3 for N_out = 0 and <= 1e-2 for N_out != 0. Fail -> M1(e) NO VERDICT.
- (c) held stress sigma_ij = P_i A_j - delta_ij W*(A) (force convention): spherical equilibrium
  d_r sigma_rr + 2 (sigma_rr - sigma_tt)/r = N A, residual 0 for arbitrary W (sympy); sigma_rr = W(P), sigma_tt = -W*.
- (d) energy ledger with the decrement (sympy, 1D Eulerian, continuity with sink, Euler with external Phi, field
  energy with source s_W): d_t e_tot + d_x S_tot = s_W - J (c^2 + v^2/2 + Phi). With J = s_W/(c^2 + v^2/2 + Phi):
  residual 0. With J = s_W/c^2: residual s_W (v^2/2 + Phi)/c^2, whose relative size per cell is
  eps_1PN = [Phi(x_ta) - Phi(x_k)] (v_f/c)^2 (law potential, v = 0 at apocentre).
  **ENERGY PAID** if both residual statements hold and eps_1PN <= 1e-4 in every cell; else ENERGY NOT PAID.
- (e) momentum.
  - (e1) algebra (sympy + Lean): J u^nu = f^nu has a solution with u a unit timelike vector only if f is timelike or
    zero. The front's source f ~ (V/c, 1) is spacelike iff |V| < c.
  - (e2) per cell: V = (8/9) R_k/t(z) (self-similar eps = 1 front, R_k ~ t^(8/9)); V/c.
    Pi_W = w(s_k) x_k/(Q'(x_k)(y_k + s_k)) (edge tension over the weight of a column of held charge of height R_k).
    KA-PI: Pi_W* = wstar(s_k) x_k/(Q'(y + s)) reproduces stp1_numbers.json Pi_front at the shared cells (log M_b 9.4,
    10.45) to |Delta| <= 1e-4.
    **MOMENTUM UNPAID** if V/c < 1 and Pi_W >= 1e-3 (BI1's B0 line, applied in its most generous, column-averaged
    form) in every cell; **NEGLIGIBLE** if Pi_W < 1e-3 in every cell; **PAID BY THE DECREMENT** if V/c >= 1 in every
    cell; PARTIAL otherwise.
  - (e3) recoil arm (total T^{mu nu} kept by a four-force on the switching charge): per unit switched charge
    Delta v/v_f = x_k^2 w(s_k) (t/t_unit)/(gamma_Q Q_k), with gamma_Q = dln Q_k/dln t = 8/9 (primary), 0.5 and 2
    (bracket). **RECOIL BREAKS THE HELD LAW** if Delta v/v_f >= 1 in every cell at gamma_Q = 2; **RECOIL HARMLESS**
    if <= 0.1 in every cell at gamma_Q = 0.5; RECOIL MARGINAL otherwise. Reported: the recoil's extra rest-mass cost
    (Delta v/c)^2/2 at gamma_Q = 8/9.
  - (e4) non-spherical (BI1's second B0 line): held region = law profile inside a sphere of radius R_k offset by
    eps R_k (eps = 0.1) from the baryons. Net unreacted force F = Int_V N g_b dV (the baryons' pull on the lopsided held
    charge; all self-forces cancel), a_sys = F/(1 + Q_k) (in a0), displacement over 10 Gyr d_10 = a_sys (10 Gyr)^2/2.
    **SELF-PROPELS** if d_10 > 0.1 Mpc in any cell; else **B0 NET LINE MET**. Reported with its own word; it does not
    enter the momentum word (e2), which is the local line.
  - (e5) reported: with V = 0 the energy source vanishes and the momentum source does not (the edge tension of a static
    held region in reading O).

**M2 Size of the charge violation (energy-paid rule; recoil arm reported separately).**
- Per cell: delta N/N held = (E_W/Q_k)(v_f/c)^2, E_W = Int_0^{x_k} w(s) x^2 dx. KA-W: E_W reproduces ACT2's L2 U_P at
  the shared cells to |rel| <= 1e-6. Local max over elements: max_{x <= x_k} (w x^2/Q'(x))(v_f/c)^2. Per galaxy
  (counted-once halo): E_W/59.5 (v_f/c)^2. Moving-arrival bracket: x 3 the held value (STP1 runs reach 26 / 9.6).
- Cosmic: Omega_bgal (W/(M_b v_f^2))(v_f/c)^2/Omega_cold with Omega_bgal in [0.003, 0.006], W/(M_b v_f^2) in [3.1, 26],
  v_f in [50, 300] km/s, Omega_cold = 5.41 x 0.0493.
- Clusters (if their charge switched): <= 1.5 (sigma/c)^2 at sigma = 1500 km/s.
- Lines: xi band 0.0011 (X54; cumulative Delta N/N ~ xi), late charge 0.01 (R541B GB5), RB1 0.1, supply budgets 0.259
  (0.10 dex). **NOT VISIBLE** if every reading <= 1.1e-5 (1e-2 x the tightest line); **VISIBLE** if any galaxy reading
  >= 0.1 x 0.259, the cosmic reading >= 0.1 x 0.0011, or the cluster reading >= 0.1 x 0.1; MARGINAL otherwise.

**M3 Already closed?** ALREADY CLOSED if the class (an event-localized charge sink at O(v^2/c^2), keyed on the count,
paid by the switch's own energy, conserving total energy) matches an INVENTORY line in mechanism AND role; else NOT
ALREADY CLOSED, naming the nearest lines and what each closes. Lines to address: MBS1 D1, CBK1, R7, CQ4, R541A-E, X54,
BI1 (ii), X14 C9, STP1, DEX1.

**M4 Action-level realisation.**
- (a) sympy, one element: H = N^2/(2 m(t)) + eps Theta(t - t_k) V(tau). Step at fixed (tau, N): Delta H = N^2 c + d with
  d = eps V(tau_k) N-independent. Delta N across [t_k - eta, t_k + eta] -> 0 as eta -> 0 (N continuous: no event
  decrement). After the event dN/dt = -eps V'(tau), the same for every element at the same tau.
- (b) impulsive term delta(t - t_k) G(tau, N): Delta N = -dG/dtau, Delta tau = dG/dN. Requiring Delta N = -Delta H(N)/c^2
  for every N forces Delta tau = tau dDelta H/dN /c^2 + g'(N), tau-dependent unless dDelta H/dN = 0.
- **NOT CONSTRUCTIBLE AS AN ACTION TERM** if (a) gives no event decrement and (b) forces a clock jump; else EXISTS.
  Reported per cell: the clock jump Delta tau ~ 2 t (delta N/N local max). Then, as an effective rule: Bianchi energy
  component (M1 d) and momentum component (M1 e).

**M5 Observables.** Held stress in pressure convention: T_rr = -W (tension), T_tt = T_pp = +W*; trace
T_kk = -W + 2 W*. Inside R_k, relative to the pre-switch dust (same T^00 under the mass defect):
delta M_dyn/M = Int T_kk dV/(M c^2), delta M_lens/M = Int T_kk dV/(2 M c^2), Delta_LD = (M_lens - M_dyn)/M =
-Int T_kk dV/(2 M c^2), with M = 1 + Q_k. Relative to ACT2 (O) (energy created): delta M/M = -E_W/(M c^2).
**HARMLESS** if every |.| <= 1e-5 (1e-3 x a 1 % lensing line, stricter than any record line) in every cell; **VISIBLE**
if any >= 1e-3; MARGINAL otherwise.

## 4. Words

Lane word, precedence top-down:
1. **INCONSISTENT** if the energy ledger cannot close with a local decrement (M1(d) residual != 0 with the exact J, or
   W_sw <= 0 / E_W <= 0 in a cell so the decrement would have to create charge, or delta N/N >= 1).
2. **ALREADY CLOSED** if M3 says so.
3. **CONSISTENT PAYMENT (ENERGY) BUT MOMENTUM UNPAID** if ENERGY PAID, MOMENTUM UNPAID, and the recoil arm is not
   RECOIL HARMLESS.
4. **CONSISTENT AND HARMLESS** if ENERGY PAID; momentum NEGLIGIBLE, PAID BY THE DECREMENT, or RECOIL HARMLESS; M2 NOT
   VISIBLE; M5 HARMLESS.
5. Otherwise **CONSISTENT BUT VISIBLE** (M2 or M5 VISIBLE) or **PARTIAL**.
Any failed known answer (KA-SKIN, KA-PI, KA-W) makes the dependent test NO VERDICT, and the lane word NO VERDICT if that
test decides it.

## 5. MUTATE (must bite)

- MT1 wrong sign: J (c^2 + v^2/2 + Phi) = -s_W. The ledger residual must be 2 s_W != 0 (energy word flips). Bites if so.
- MT2 not localized: J(x, t) = s_W(x - Delta, t - tau_d)/(...) (decrement displaced from the event, e.g. at the next
  crossing). The local residual must be != 0 at the front (sympy) while the global totals can agree. Bites if so.
- MT3 superluminal (simultaneous) switch surface: V -> 2c in every cell. The front's four-vector must turn timelike and
  the momentum word must flip to PAID BY THE DECREMENT. Bites if it flips (shows the momentum test has power).
- MT4 Lean twin: the ledger with the wrong-sign decrement and the no-pay lemma for a timelike source must fail to
  compile.

## 6. Hand estimates (before any number)

- M1: ENERGY PAID 95 % (eps_1PN ~ 1e-6). MOMENTUM UNPAID 90 % (Pi_W ~ 0.49, V/c ~ 1e-5). Recoil: BREAKS THE HELD LAW
  85 % (Delta v/v_f ~ 3-20; ~15 at log M_b 9.4 canonical k 2 z 0). Non-spherical: B0 NET LINE MET 60 % (d_10 ~ 0.01-0.05
  Mpc; an earlier hand number of ~0.2 Mpc used the full law stress, which wrongly includes the charge's self-pull).
- M2: NOT VISIBLE 95 % (held delta N/N ~ 3e-8 to 4e-7).
- M3: NOT ALREADY CLOSED 75 % (new class; its momentum residue meets BI1's B0 gate).
- M4: NOT CONSTRUCTIBLE AS AN ACTION TERM 85 %.
- M5: HARMLESS 95 % (~1e-7).
- Lane: CONSISTENT PAYMENT (ENERGY) BUT MOMENTUM UNPAID 85 %.

## 7. Outputs and rules

`python3 -I -B` scripts in this folder, run at nice -n 19; each writes .out + .json. sympy residuals stated. Lean
certificate MDF1.lean (energy ledger with decrement; no timelike decrement equals a spacelike source; front source
spacelike for V^2 < c^2; held-stress equilibrium identity; skin identity) and MDF1_MUTATE.lean (must fail), compiled from
fable_independent_2026/lean_2026 with `lake env lean FILE`. RESULT.md: words first, short plain sentences; caveats
(kappa = 1/2 FITTED; not theory closed; cold dark energy a gravitating field component, never a particle; adopts
nothing; nothing committed). Never say the data favour the framework over LCDM. Verify a fail as hard as a win.
Amendments go to AMENDMENTS.md (POST HOC if after numbers). This file is never edited after its sha256 is recorded.
