# DSW1 FROZEN CRITERIA: a dynamical switch, prove it or find it (2026-11-22)

Scratch theory lane, untracked; no commit, no push, no download, no edit of an existing file. CPU only, nice 19,
< 2 GB, aim < 2 h. Written after INVENTORY.md and before any script or number of this lane. Reads (not re-run before
freezing): ACT2, STP1, MBS1, CPF1, DEX1, GLR1 RESULT files and ACT2's act2_numbers.json (cells). Cold dark energy is a
gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2, graded
separately, never pooled. kappa = 1/2 FITTED; not theory closed. Adopts nothing.

## 1. Question

Is there a conservative action (energy, momentum by Noether; N = mu_K^2 h/K + div P conserved) in which the falling ->
standing switch is produced by the field equations (no explicit per-element rule), healthy, identical to the adopted
action where nothing crossed, with the static law unique inside standing regions, that stops infalling cold charge on
the law's layout inside R_k (D_k in [0.794, 1.26])? Or a no-go theorem?

## 2. Base and classes

Base: ACT2's L_ACT2 (Newtonian order, K = 4 pi G), mu_K = mu_out where nothing crossed, mu_in in held regions;
W(p) = (a0^2/K)(-x - ln(1 - x)), x = K p/a0 = s. sigma is a new real scalar (order parameter), kinetic (A/2)(sigma_t^2
- c_s^2 |grad sigma|^2), potential V(sigma) with minima sigma_0 (uncrossed) and sigma_in (held); mu_K = mu_K(sigma).

- **C1E** Eulerian order parameter sigma(x, t), tilted by g f(sigma) M with M a local single-stream measure built from
  the one clock: expansion theta = lap phi, own density N, acceleration |grad h|, offset h.
- **C1D** Eulerian sigma(x, t) tilted by a multi-stream measure M = Sigma(x) >= 0 (velocity dispersion or stream number
  of a multi-stream description), zero on any single stream.
- **C1L** label-carried (per-element) order parameter sigma(q, t) with a staircase potential (k wells; a counter),
  kicked at each crossing by a local measure at the element (theta spike, theta -> -infinity at a fold).
- **C2** Lagrangian-label fields: Eulerian labels X^a(x, t) (fluid EFT) or the Lagrangian map x(q, t); mu_K(det dX),
  mu_K(J), mu_K(sign J), J = det(dx/dq).
- **C3** the stream-number functional Int d^3q |J| F(sigma(x(q))) = Int d^3x N_s(x) F(sigma(x)) (and its kinetic
  6D form f(x, v)); the stream count itself as the order parameter's tilt.
- **C4** rate-independent dissipation (hysteresis potential): the non-conservative baseline only (= ACT2 reading O /
  STP1 friction PC).
A class that falls into an INVENTORY line is graded ALREADY CLOSED with that line.

## 3. Tests (by both footings where a number enters)

- **D1 conservative.** sympy, 1+1D, fields (phi, P, Phi, sigma): energy identity d_t e + d_x S = Sum EL_q q_t and
  momentum identity d_t pi + d_x T = Sum EL_q q_x hold off shell with residual exactly 0; Noether residual of
  d_t N + d_x(N v) = 0 exactly 0 for mu_K(sigma(t, x)) arbitrary. Fails if any residual != 0 or if the class is
  dissipative.
- **D2 dynamical.** No explicit x, t or label dependence in the Lagrangian (sympy: the explicit partials vanish).
- **D2' count fidelity.** The switch must act per element at its k-th crossing (k = 2, 3). Tests:
  (i) parity: is Theta(n - k) a function of the instantaneous local jet (x, v, J and all their label derivatives)?
  sympy on the exactly periodic harmonic flow x = q cos t + v0(q) sin t (J periodic, n grows by 2 per period). If two
  instants have identical jets and n differs by 2, NO (needs a memory variable);
  (ii) location: with Eulerian memory, mu_K(sigma(x)) is shared by every stream at x; an n = 0 stream entering a
  switched zone switches (spherical radial infall: every shell passes the centre). Then the class DOES NOT COUNT;
  (iii) counter ODE (C1L): one element, sigma'' = -V'(sigma) - gamma sigma' + kicks (impulse p every period T), tilted
  washboard with barriers; fidelity = fraction of a fixed (p, tilt) grid (20 x 20, p in [0.2, 4] x barrier-crossing
  impulse, tilt in [0, 0.9] x barrier) in which sigma sits in well j after kick j for j = 1, 2, 3 and stays there
  until the next kick. COUNTS if fidelity >= 0.5. Conservative arm gamma = 0.
- **D3 healthy.** (a) kinetic coefficients > 0, V bounded below, Hamiltonian bounded below; (b) no gradient
  instability (dispersion around FRW and around the static law); (c) second variation around FRW (sigma = sigma_0)
  and around the static law (sigma = sigma_in) >= 0; (d) the held region with its edge (thin wall, tension S >= 0):
  E(R) = Int_0^R 4 pi r^2 [w_sw(r) - DeltaV] dr + 4 pi R^2 S, equilibrium E'(R) = 0, stable iff E''(R) >= 0; numbers per
  cell at R = R_k with w_sw = (a0^2/K) w(s(x)) on the law profile (point-mass baryons, as ACT2; s^2 + s y - y = 0,
  y = 1/x^2), plus the dust term -K N^2/(2 mu_out^2) and the held mu_in^2 h^2/(2K) term (both reported). UNSTABLE if
  E''(R_k) < 0 in any cell; (e) well-posed: no force supported on a zero-mass set (C3: sympy derivative of |J|).
- **D4 reduces where nothing crossed.** (a) sigma = sigma_0 is an exact solution and the action equals the adopted one
  there (sympy difference 0); (b) a held region cannot expand without bound into n = 0 regions (DeltaV(empty) =
  V(sigma_0) - V(sigma_in) at zero charge must be <= 0, else a supercritical bubble converts n = 0 regions).
- **D5 static law unique inside.** With sigma = sigma_in and v = 0 the static equations are the law (lawS_unique).
- **E latent budget (C1L).** Marginal cost of adding unit charge at r to the held state, psi_A(r) = Int_r^{R_k} A dr'
  (A = a0 s/(1 - s)), over r in [0.1 R_k, R_k] per cell; any universal latent heat lambda leaves
  max |lambda - psi_A| >= (max - min)/2 per galaxy. NEEDS A SINK if that is >= 0.1 v_f^2 in any cell.
- **D6 STOPPING** only for classes passing D1-D5 and D2' and E. Harness: a copy of STP1's stp1_shells_A3.py with the
  class's term; STP1's CONTROL as the no-term baseline; STOPS AND HOLDS by STP1's T6 lines (f_osc <= 0.05, D_k scatter
  <= 0.05 D_k, D_k in [0.794, 1.26], >= 7/8 cells per footing). STP1's KA-C must pass in the copy, else D6 NO VERDICT.
  If no class qualifies, D6 is NOT RUN and STP1's ungraded CONTROL / PC words are cited as the baseline.

## 4. Words

Per class, precedence top-down: ALREADY CLOSED (inventory line) > NOT CONSERVATIVE (D1) > NOT DYNAMICAL (D2) >
CONSTRUCTIBLE BUT UNHEALTHY (D3) > BREAKS D4 / BREAKS THE STATIC LAW (D4 / D5) > DOES NOT COUNT (D2') > NEEDS A SINK (E)
> by D6: FOUND (stops and holds on both footings) / CONSTRUCTIBLE BUT DOES NOT STOP. A class may carry more than one
failing test; the word is the first in this order, the others are listed.
Lane word: FOUND if any class is FOUND; NO-GO if every class fails and the failures follow from theorems proved here
(stated with every assumption, a Lean certificate of the key step, and the assumption a future construction must
drop); otherwise the best class word.

Theorems to try (stated before any number; each may fail to be proved):
- NG-P (parity): no function of the instantaneous local jet equals Theta(n - k) for k >= 2.
- NG-E (Eulerian memory): with memory carried by fields on space, (i) location: the switch is shared by all streams
  at x; (ii) critical bubble: a static held region with a thin order-parameter wall has E''(R) = 4 pi R^2 w_sw'(R) -
  8 pi S at equilibrium, negative wherever w_sw falls outward.
- NG-L (label memory): a conservative per-element counter without an escaping continuum cannot count (trapping), and
  a universal latent heat cannot match psi_A(r) (mismatch needs a sink).

## 5. Hand estimate (before any number)

- C1E: ALREADY CLOSED (theta TK1, density R33, acceleration AKD1 / REL1, offset MK1) and DOES NOT COUNT, 85 %.
- C1D: CONSTRUCTIBLE BUT UNHEALTHY (critical bubble, D3(d)) with D4(b) broken and DOES NOT COUNT (location), 70 %.
- C1L: DOES NOT COUNT conservatively (fidelity ~ 0 at gamma = 0), NEEDS A SINK (spread ~ v_f^2), 75 %.
- C2: ALREADY CLOSED (ACT2 (V) for a step in J; own density R33 for smooth mu(J)), 85 %.
- C3: CONSTRUCTIBLE BUT UNHEALTHY (force on the caustic set, zero mass), 75 %.
- C4: NOT CONSERVATIVE, 99 %.
- w_sw falls outward at every R_k (s decreasing for point-mass baryons): 95 %. psi_A spread >= 0.1 v_f^2: 95 %.
- Lane: NO-GO (for the classes with sigma alone; open only with a per-element memory plus an escaping radiation
  continuum, i.e. a further field), 70 %; FOUND, 3 %.

## 6. MUTATE (must bite)

- M1 flip the latent sign (w -> -w, the held phase cheaper): D3(d) must turn stable (E'' > 0 for S = 0) in every cell.
- M2 parity on a non-periodic free-streaming flow x = q + v0(q) t (n <= 1): the NG-P construction must fail (no two
  instants with equal jets and different n).
- M3 counter with damping gamma > 0 (gamma = 0.5 in units of the well frequency): fidelity must rise to >= 0.5.
- M4 explicit gate Theta(t - t_k) in mu_K: the D1 energy residual must be != 0.
- Lean: STP1-style certificate of NG-E (ii)'s algebra and NG-P's no-function step; a MUTATE twin claiming E'' > 0
  must fail to compile.

## 7. Outputs

`python3 -I -B` scripts in this folder; each writes .out + .json. RESULT.md: words first, short plain sentences;
caveats (kappa = 1/2 FITTED; not theory closed; cold dark energy a gravitating field component, never a particle;
adopts nothing; nothing committed). Never say the data favour the framework over LCDM. Amendments go to
AMENDMENTS.md (POST HOC if after numbers).
