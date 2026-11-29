# STP1 FROZEN CRITERIA: the stopping term (2026-11-22)

Scratch theory lane, untracked; no commit, no push, no download, no edit of an existing file. CPU only, nice 19,
< 2 GB, aim < 2 h. Written after INVENTORY.md and before any script or number of this lane. Reads (not re-run here
before freezing): ACT2, DEX1, MBS1, CPF1, GLR1, CLA2 RESULT files and scripts. Cold dark energy is a gravitating field
component, never a particle. Footings canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2, graded separately, never
pooled. kappa = 1/2 FITTED; not theory closed. Adopts nothing.

## 1. Question

Is there an ACTION-LEVEL term that (a) pays the count switch's work W_sw (ACT2: +3.3 to +10.2 M_b v_f^2) through the
field equations, and (b) stops the arriving charge on the law's layout inside R_k (a sink for the relaxation release
R = 0.25-0.87 and the residual oscillation), with N = mu_K^2 F h/K + div P still conserved?

## 2. Base and notation

Base: ACT2's L_ACT2 in reading (O) (count n updated along flow lines, Morse index; gate Theta = Theta(n - k), k = 2, 3).
Newtonian order, units K = 4 pi G. chi = dark-energy scalar, written dimensionless as psi with
L_chi = (c^4/(16 pi G)) (psi_t^2/c^2 - |grad psi|^2) - V(psi), light (mass ~ H0). Candidate classes:

- **C-A** mu_K(n)^2 -> mu_K(n)^2 F(psi) (multiplicative, gated or ungated).
- **C-B** + Theta(n - k) g U(psi): a count-gated potential for the dark-energy scalar. Sub-case C-B0 "costless switch":
  the gated terms agree at the event (U(psi_sw) = 0 and the gated stiffness F_in(psi_sw) = 1), so the step does no
  work and the payment comes AFTER the event from U through psi's own equation.
- **C-C** a0 -> a0 exp(beta Theta(n - k) psi) inside W(|P|; a0): the held sector coupled to the dark-energy scalar
  (row 3.1, a0 tracks rho_DE, made local). This is the only class that couples to the held sector after the
  transfer, so it is the sink candidate for (b).
- **C-D** (named, not built) the same as C-B with a new heavy scalar instead of dark energy.
A class that falls into an INVENTORY line is graded ALREADY CLOSED with that line.

## 3. Tests (all by both footings)

- **T1** The action exists: sympy Euler-Lagrange equations for phi, P, Phi, psi in 3D with arbitrary M(t, x, psi),
  a(t, x, psi), gate G(t, x); Noether residual of d_t N + div(N v) = 0 must be exactly 0. Energy identity in 1+1D:
  d_t e + d_x S = -dL/dt|explicit (residual 0), so all non-conservation sits in the explicit gate.
- **T2'** Static law unchanged inside standing regions: with v = 0 the static equations reduce to the law (rows 4.1 /
  4.3; lawS_unique: s^2 + s y - y = 0 one positive root). For C-C: |delta a0 / a0| = |beta psi_static| <= 1e-3 at
  x <= x_k (local), and |beta Delta psi_cosmic| <= 1e-3 (cosmic drift from the held source since z = 3). Gives beta_max.
- **T3** Health: chi kinetic coefficient > 0; Hamiltonian bounded below (W(P; a) >= 0 for all a > 0); no gradient
  instability: the (delta P, delta psi) second variation around the static law positive at k = 1/R_k and k = 1/R_ta;
  n = 0 regions (FRW, Solar System, GW170817) identical to the adopted action (sympy difference 0 with Theta = 0).
- **T4 energy** (a) payment: the share of the switch work taken by psi AT the event (sympy, one-element Hamiltonian
  with a stepped parameter); for C-B0, whether the costless conditions can hold at every switch event for a light
  dark-energy psi: compare Delta psi_pay = sqrt(G W_sw / (c^4 R_k)) (the deformation whose gradient energy equals
  W_sw) with (i) the cosmic roll Delta psi_cos of psi between switch epochs (needs 1 + w; use DEX1's 6.3e-5 floor and
  1 + w = 1e-3), (ii) the interior's static psi at the switch front (light field, 1/r tail). PAYS if psi takes the
  step's work through the field equations at every event; NOT CONSTRUCTIBLE otherwise, with the obstruction. Sign:
  W_sw must flow out of psi and R into psi. (b) the momentum part: Pi = Delta L(R_k) / (N(R_k) g(R_k) R_k) on the law
  profile (front pressure over the weight of a column of held charge of height R_k). SIZED = computed; NOT
  NEGLIGIBLE if Pi >= 0.1.
- **T5** Background: for C-C at beta_max, the cosmic energy exchanged held <-> psi as Omega_exch, scored with a copy of
  DEX1's CBK1 machinery (DESI DR2 thinned chains, PantheonPlus / Union3 / DESY5): PASS if |Delta sigma| <= 0.01 and
  xi-equivalent inside [-0.0035, +0.0011].
- **T6 STOPPING (decisive)** 1D spherical Lagrangian shell run, adapted from GLR1's shells (conservative, held push
  A = s/(1 - s) from the held charge below, units G = a0 = M_b = 1). Cold dust shells on self-similar (eps = 1)
  cycloids, M(<shell) = 1 + Q, turnaround t_ta propto M^(3/2), normalised so the shell enclosing 1 + X_s turns around
  at x_ta at t0 = pi sqrt(x_ta^3 / (8 (1 + X_s))) (RRG1 cells). Plummer baryons, scale b = 0.3; centre reflection at
  RC = 0.05; N_sh = 500 shells, Q log-spaced in [0.05, 1.25 X_s]; start at half the innermost turnaround time; run to
  t0. A dust shell switches to held at its first apocentre after its k-th centre passage (k = 2, 3); its push then acts
  (one shared P, held weights as GLR1). Cells: log M_b 9.4, 10.45, 10.7, 10.9; z = 0; k = 2, 3; both footings
  (16 cells). Arms: CONTROL (no term), TERM (C-C at beta_max: Rayleigh radiation-reaction force
  f_i = -Gamma Sdot dS/dr_i / dq_i, Gamma = 2 beta^2 / c^5 in run units, S = Int r^2 (w - wstar)(s) dr the scalar
  charge of the held sector, so dE/dt = -Gamma Sdot^2 exactly), PC (positive control, not a term: friction -gamma v on
  held shells, gamma = v_law(x_k) / x_k).
  Readouts at t0: D_k = N(< x_k) / C_law(x_k) (C_law: the law's charge for the Plummer baryons, GLR1's Qlaw);
  f_osc = Sum_held,r<x_k dq v^2 / Sum_held,r<x_k dq g r; D_k scatter over the last 10 % of the run.
  A cell STOPS if f_osc <= 0.05 and the D_k scatter <= 0.05 D_k; it HOLDS if also D_k in [0.794, 1.26].
  Arm word per footing (8 cells): STOPS AND HOLDS if >= 7/8 cells stop and hold; STOPS OFF THE LAYOUT if >= 7/8 stop
  but fewer than 7/8 hold; DOES NOT STOP if <= 1/8 stop; PARTIAL otherwise. A cell where s reached the solvability
  edge (clip) in > 1 % of held shell-steps is NOT EVALUABLE and counts as not stopped.
  Known answers (gate the T6 words; failure -> NO VERDICT for T6): KA-C pure-dust run (no switch): R_2/R_fold within
  0.05 of 0.682 and R_3/R_fold within 0.05 of 0.535 (CPF1 KA3), from the apocentre radii at t0; KA-E energy ledger in
  CONTROL: |E(t) - E0 - Sum switch jumps| / (Sum |terms|) <= 1e-2; KA-S GLR1 static check: a held law profile at rest
  stays (max |r/r0 - 1| <= 1e-3 over 20 dynamical times).

## 4. Words

Per class, precedence top-down: ALREADY CLOSED (inventory line) > NOT CONSTRUCTIBLE (T1 fails or T4(a) obstruction for
the payment) > EXISTS BUT UNHEALTHY (T3) > EXISTS BUT BREAKS THE STATIC LAW (T2') > by (a) and T6:
STOPS AND HOLDS (pays and T6 TERM stops and holds) / PAYS BUT DOES NOT STOP / STOPS BUT DOES NOT PAY /
NEITHER PAYS NOR STOPS. Lane word = the best class word. CONTROL must be DOES NOT STOP (CPF1 b2); if CONTROL stops,
T6 has no power and the lane word for (b) is NO POWER.

## 5. Hand estimate (before any number)

- C-A: ALREADY CLOSED by DEX1 (i) (psi's canonical data are continuous across the event, so it takes no share), 90 %.
- C-B0 with a light dark-energy psi: NOT CONSTRUCTIBLE, 75 %. Delta psi_pay ~ sqrt(G W/(c^4 R)) ~ 5e-8, while the
  cosmic roll between switch epochs is ~ sqrt(3 (1 + w)) H t ~ 1e-2, and a light field's 1/r tail displaces psi at the
  front by about the interior value, so the gated stiffness is not 1 at the next event: the step costs W_sw again.
  Escape only with a heavy scalar (C-D) = a second field, MBS1 D5 class.
- C-C: the sink fraction over a Hubble time and the static distortion both scale as beta^2; their ratio is
  ~ (T_dyn / t_H)(c / v) ~ 1e2-1e4, coupling-free. So at beta_max the sink takes <= 1e-5 of the oscillation energy:
  DOES NOT STOP, 95 %. T2' binding line most likely the cosmic drift (beta_max ~ 1e2-1e3).
- Momentum part Pi: about 1/2 in the deep regime (wstar ~ s^2/2 against N g R ~ s^2), NOT NEGLIGIBLE, 80 %.
- T6 CONTROL: DOES NOT STOP (conservative, phase-mixed f_osc ~ 0.3-1), 90 %. PC: stops, D_k in band 50 %.
- Lane word: NEITHER PAYS NOR STOPS (C-C) with C-A ALREADY CLOSED and C-B0 NOT CONSTRUCTIBLE, 70 %.

## 6. MUTATE (must bite)

- M1 beta -> 1e3 beta_max in TERM (Gamma x 1e6): T6 must move toward stopping (f_osc lower than TERM in >= 7/8 cells)
  and T2' must FAIL. Bites if both.
- M2 chi kinetic sign flipped (ghost): T3 must FAIL (Hamiltonian unbounded below) and the radiation reaction
  anti-damps (Gamma < 0: f_osc rises above CONTROL). Bites if T3 fails.
- M3 (sympy) exact Lambda / psi frozen in C-B: psi's share of any post-event payment is 0 (residual of the exchange
  term along psi_t vanishes). Bites if the exchange vanishes identically.

## 7. Outputs

`python3 -I -B` scripts in this folder; each writes .out + .json. RESULT.md: words first, short plain sentences;
caveats (kappa = 1/2 FITTED; not theory closed; cold dark energy a gravitating field component, never a particle;
adopts nothing; nothing committed). Never say the data favour the framework over LCDM. Optional Lean certificate of
the key identity with a failing MUTATE twin. Amendments go to AMENDMENTS.md (POST HOC if after numbers).
