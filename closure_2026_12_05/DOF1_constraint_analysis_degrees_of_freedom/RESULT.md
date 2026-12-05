# DOF1 RESULT: constraint structure and degrees of freedom of form B (2026-12-05)

**Information only: this lane changes no gate word and adopts nothing.** kappa = 1/2 and 5.41 FITTED. Footings never
pooled (the counts and every sign below are scale-free in a0: they read the same on canonical and alt). Rule 6 and P9
stay ADOPTED. Cold dark energy is a gravitating field component, never a particle. Criteria `FROZEN_CRITERIA.md`
(cc33dcff9c), departures D1-D3 in `DEPARTURES.md`. Where the record already held a Dirac analysis (the v3 review,
raw kink, P spatial, scalar sector: INVENTORY A1) this lane is its independent review; the rest is new.

## 0. Known answers (all PASS before any graded count; `dof1_linear.out`)

| known answer | expected | R1 Dirac | R2 det degree | spectrum |
|---|---|---|---|---|
| KA1 GR on Minkowski | 2 | 2 | 2 | omega^2 = k^2 |
| KA2 GR + minimal scalar | 3 | 3 | 3 | omega^2 = k^2 (x3) |
| KA3 khronometric (alpha, beta, lambda) = (1/3, 1/5, 1/7) and (1/2, 0, 1/3) | 3 | 3 | 3 | c_T^2 = 1/(1-beta), c_s^2 = BPS formula exactly (75/92 and 1/3) |
| KA4 projectable (N = N(t)) | 3 | 3 | 3 | scalar omega = 0 pair ("dust as an integration constant") |
| KA5 P(X) in flat space | 1, c_s^2 = P_X/(P_X + 2 P_XX) | - | - | reproduced |
| KA6 R1 = R2 on every row; form U = form S on every count | | yes | yes | |

The BPS sound-speed formula and the projectable dust are GENERAL KNOWLEDGE, UNVERIFIED HERE (quoted from memory, then
reproduced by this code). Extra row, not graded: the khronometric theory at alpha = 2, beta = lambda = 0 (form B's
quadratic analogue at P = 0: J ~ |A|^2/2K is alpha = 2 in that normalisation) gives 3 with the scalar at omega = 0.
MUTATE (`dof1_linear_MUTATE.out`, GR expected 3): the known-answer gate fails, exit 1, as required.

## 1. ADM form and the printed E1-E5 (`dof1_adm.py`, `dof1_adm.out`)

Unitary gauge tau = t: Q = 1/N, A_i = d_i ln N, n.d = (d_t - N^i d_i)/N, P_0 = N Pp + N^i P_i with Pp = n.P. The form the
record varied (QX17, "form U") is, exactly,

    L = N sqrt(h) { [R3 + K_ij K^ij - K^2 - 2 Lambda + 2 mu_K^2 (1/N - 1)^2]/(4K) + P^i d_i N / N - Pp n.d ln N
                    - W(K sqrt(P_i P^i - Pp^2)) - gamma_L F(Pi_U) + lambda Pp }
    Pi_U = D_i P^i - [d_t(sqrt(h) Pp) - d_i(sqrt(h) N^i Pp)]/(N sqrt(h)) + Pp n.d ln N            (= D_i P^i at Pp = 0)

Each Euler-Lagrange expression of this Lagrangian is compared, at a rational point, with the printed equation in the
combination the chain rule gives (E4: sum over (m, n) of dg^mn/d(var) sqrt(-g) E_mn/(4K), plus (dP_0/d var) sqrt(-g) E^0
for N and N^i because P_0 = N Pp + N^i P_i; E2: sqrt(-g)(E^i + N^i E^0) for P_i and sqrt(-g) N E^0 for Pp, with
E^m = (E2 spatial)^m + n^m (E2 lambda line); E1 from lambda; E5 = box phi from a minimally coupled test scalar). W is the
exact log form, F a smooth test stiffness Pi^2/2 + Pi^4/5, lambda arbitrary (off shell), P spatial (E1 holds). 50 digits.

| configuration | E4 (10 components) | E2 (P_1-3 and the lambda line) | E1 | E5 | worst |
|---|---|---|---|---|---|
| T2 FRW, P = 0 (a(t), N(t)) | <= 5.2e-52 | 0 | 0 | 0 | 5.2e-52 |
| T1 Minkowski + perturbation (fields of t, z; lapse, 3 shifts, 3 diagonal h, 3 P, lambda, scalar; D3) | <= 2.5e-51 | <= 1.4e-51 | 0 | 0 | 2.5e-51 |
| T3 static spherical weak field (Cartesian) | <= 1.3e-52 | <= 2.0e-51 | 0 | 0 | 2.0e-51 |
| E3, Stueckelberg route, tau = t on T1 | EL_tau = -1 x d_m[sqrt(-g)(n^m rho_Q - lambda P^m/Q)], residual 0 | | | | 0 |
| E3, tau = t + pert, P_m unchanged (n.P != 0, E1 violated) | ratio -1.0092, residual **9.2e-3** | | | | 9.2e-3 |
| E3, tau = t + pert, P projected on the tilted slices (D4, labelled extra) | **NOT FINISHED**: stopped after about 15 min CPU on the time budget (`dof1_adm_E3SHELL.out`) | | | | |

**Word as frozen: MISMATCH** (worst 9.2e-3), from the one Stueckelberg row in which E1 is violated. Every E1, E2, E4,
E5 row on the three configurations is reproduced to <= 2.5e-51, and E3 is reproduced exactly at tau = t. The printed E3
is therefore checked here only at tau = t (E1 holding); whether it is an identity on the E1 shell for a tilted clock
(D4's row) is open, and off the E1 shell it is not (0.9 % residual). QX17's own E3 check used P projected on the slices
(INVENTORY A5), consistent with this.

**Form S vs form U.** The specification prints P^m A_m and Pi = div P - P.A (A projected); QX17 varied - P^m d_m l and
Pi = div P + P.d l. They differ only by terms proportional to Pp = n.P, i.e. by a shift of lambda. The printed lambda line
of E2, lambda = (1 + gamma F') n.d ln N + gamma n.d F', is form U's (checked above). In form S it would read
lambda = gamma n.d F' (by hand, not machine-checked). Counts and spectra are identical (section 3). The specification's action and its E2 lambda line
therefore come from two writings that agree on E1; this is a notation mismatch, not a physics one.

## 2. The QX17B ADM row

**Fate: CONVENTION.** On T1 and T3 (P != 0), QX17B's checker expression
J_adm = P_a (n.d l + lambda - gamma (n.d Pi - Pi n.d l)) satisfies |J_cov + J_adm| / |J| = 0 (50 digits) and
|J_cov - J_adm| / |J| = 2.000 exactly, where J_cov = -n^m h_a^n T_mn from the printed T. So QX17B's off-shell row
failed only because its J_adm carries the opposite sign to the standard J_a = -n^m h_a^n T_mn; QX17B's own reading
(RESULT.md:123-127) is confirmed component by component. J_cov is the momentum density my ADM Lagrangian produces: the
shift rows of E4 above use the printed T with the standard sign and match to <= 1.8e-52. (Off shell, my ADM
momentum constraint also carries P_i times the lambda line of E2, which vanishes on shell.) The row re-done with the
sign stated: PASS on both P != 0 configurations; it is trivially 0 = 0 on T2 (P = 0).

## 3. Hamiltonian (Dirac) analysis and the count

Per space point, phase space 30 (h_ij, pi^ij: 12; N, N^i: 8; P_i: 6; Pp, lambda: 4). Every case below has 18
constraints: 6 first class (pi_{N^i} and the momentum constraint H_i; spatial diffeomorphisms) and 12 second class.

| case | primaries (per point) | chain | first class | second class | DOF = (30 - 2 FC - SC)/2 |
|---|---|---|---|---|---|
| (a) mu_K = 0, gamma_L = 0, form U | 9: pi_{N^i}, pi_P (3), pi_lambda, pi_Pp, pi_N + (Pp term) | 9 + 7 + 1 + 1 | 6 | 12 | **3** |
| (a) same, form S | 9 | 9 + 9 | 6 | 12 | **3** |
| (b) soft side and Pi^6 branch at Pi = 0 (F'' = 0) | as (a) | as (a) | 6 | 12 | **3** |
| (b) F'' > 0 (Pi^6 at Pi > 0, the layer, the quadratic branch) | 8 (Pp acquires a momentum) | 8 + 8 + 1 + 1 | 6 | 12 | **3** |
| (c) P9, mu_K > 0 (F'' = 0 and F'' > 0) | 9 / 8 | as (a) / (b) | 6 | 12 | **3** |
| (d) P = 0 dust sector, Qbar >= 1 | as (c) | from R3 (below) | 6 | 12 | **3** |

The 12 second-class constraints: pi_N, C_N (the lapse equation), pi_P and C_P (the P equation, 3 + 3), and the
(Pp, lambda) chain of 4 (pi_lambda, Pp = 0, then a relation fixing pi_Pp or Pp's partner, then lambda). The
multipliers of pi_N and pi_P are fixed by the (N, P) block, so there is no further constraint. The Hamiltonian
constraint is not first class: it is paired with pi_N and fixes the lapse. Only the global time reparametrisation
survives as a gauge (one global pair, not a local degree of freedom; at mu_K = 0 it is the k = 0 zero of S below).
Two tensor modes plus one scalar (the khronon) at every point, in every case.

**R3, the nonlinear block (`dof1_r3.py`).** At any frozen background (N0, P0 with p = K|P0| in [0, a0), F'(Pi0) >= 0,
F''(Pi0) >= 0, any k):

    det A = - det(M_full) * S,   M_full = N0 (M_W + gamma_L F'' k k^T),  M_W = M_L Phat Phat + M_T (1 - Phat Phat)
    S = mu_K^2/(K N0^3) + kappa^2 k.M_full^-1.k + (K W')^2 Phat.M_full^-1.Phat,   kappa = 1 + gamma_L F'
    M_T = K a0/(a0 - p) > 0,  M_L = K a0^2/(a0 - p)^2 > 0                                     (residual 0)

Every term of S is >= 0 and the second is > 0 for k != 0 (Lean `schur_pos`). S = 0 at k != 0 needs kappa = 0, i.e.
F' = -1/gamma_L < 0, which the blend never reaches (F' = b f'(q) >= 0). 200,000 random points (x up to 1e9, mu_K 0 and
up to 1e9, F'' 0 and > 0): S > 0 at all (one float64 cancellation re-evaluated exactly: positive). **Independent review:**
S equals the v3 review's closed form exactly (Sherman-Morrison; `dof1_review_compare.out`, residual 0); the sign
convention is opposite.

**Where the count can jump, plainly:**
- **The switch surface (F'' = 0 <-> F'' > 0; the soft side Pi <= 0 and the Pi^6 point Pi = 0):** the constraint
  structure changes (9 primaries -> 8; Pp becomes a canonical variable when F'' > 0, and the (Pp, lambda) chain is
  reordered). RANK CHANGES, COUNT HOLDS (3 on both sides; 36 constraints, 12 FC in R1 on both sides).
- **P = 0:** no rank change at k != 0. At mu_K = 0 and k = 0, S = 0: the global time rescaling (a global mode).
- **|P| -> a0/K (|A| -> infinity):** M_L, M_T diverge, M^-1 -> 0, S -> (mu_K^2 + N0^2 a0^2)/(K N0^3) > 0: no rank
  change; a singular limit (P pinned), not a jump.
- **Q = 1:** not a rank surface of the constraint block (A_NN = mu_K^2/(K N0^3) does not depend on Q). It is where the
  khronon's frequency vanishes (section 4).
- **No surface with a count jump at k != 0 was found for the adopted theory.** The twins below show the machinery
  finds jumps where they exist.

## 4. Linear spectrum

**Minkowski (B1), cases (a), (b), (c), exact (R2):**

    mu_K = 0:  det ~ k^16 omega^4 (k^2 - omega^2)^4        mu_K > 0:  det ~ k^12 omega^4 (k^2 - omega^2)^4 (k^2 + mu_K^2)^2
    (real doubled representation; each factor counts twice)

- tensor: omega^2 = k^2 for both polarisations, c_T = c (cross-check of V3W W4a and the specification's G4);
- vector: no propagating mode;
- scalar (the khronon): **omega = 0 at every k, a Jordan pair (solutions linear in t). Zero speed.** This reproduces
  KSC1's "every mode has omega = 0" with the same determinant structure (k^2 omega^2 (k^2 + mu_K^2) at mu_K > 0), and
  C5's "2 + omega = 0 pair". No mode has infinite speed as a wave; N and P are instantaneous (elliptic constraints).
- F'' > 0 (stand-in for the quadratic branch at Pi = 0) does not change the spectrum.

**FRW, P = 0 dust branch (d), decoupled khronon (`dof1_formc.py` part d; gravity off, sub-horizon, P eliminated):**

    omega^2 = Qbar mu_K^2 (Qbar - 1) k^2 / (Qbar^2 mu_K^2 + k^2) = rho_Q k^2 / chi,   chi = (Qbar^2 mu_K^2 + k^2)/(K Qbar)

- k << mu_K Qbar: c_s^2 = (Qbar - 1)/Qbar (C5's dust speed reproduced);
- k >> mu_K Qbar: omega^2 -> mu_K^2 Qbar (Qbar - 1), a constant: **the frequency saturates and the group speed goes to
  zero** (at P9, 1/mu_K is about 200 AU);
- Qbar = 1: omega = 0 (the Minkowski result); Qbar < 1 (negative charge, excluded by I0 >= 0): omega^2 < 0, unstable,
  with a rate bounded by mu_K sqrt(Qbar (1 - Qbar)) (Lean `dust_unstable_below_one`);
- the record's form omega^2 = rho (k^2/chi - K) (KSC1:74) has this first term; its -K rho Jeans term comes from the
  mixing with the metric, not computed here.
- The frozen-point check B3 (flat metric, Qbar = 10/9) is **NOT EVALUATED**: the background is not a solution there and
  spatial diffeomorphisms came out second class (FC = 0); its tensor "mass" and scalar omega = 0 are artifacts (D3).

**Not computed here:** the spectrum about a background with P0 != 0 (galaxies). The record's statements there are
C5 / V3W W4b / H2N1-H2N5 (no ghost, no gradient instability on the graded domains, frozen-coefficient).

## 5. The Cauchy problem, stated honestly (counting and principal symbols; not a well-posedness theorem)

- **Free data on a slice:** (h_ij, pi^ij) up to spatial diffeomorphisms and the 3 momentum constraints: 2 tensor pairs and
  1 scalar pair per point.
- **Elliptic constraints solved on every slice:** the momentum constraint (GR's form on shell); the lapse equation and the
  P equation together (the (N, P) block, operator symbol S > 0; algebraic in P where F'' = 0, second order in the
  longitudinal P where F'' > 0); the lambda / Pp relations. These act instantaneously along the slice.
- **Evolution:** h_ij, pi^ij by Hamilton's equations with all multipliers fixed.
- **Linear words on Minkowski (cases (a), (b), (c)):** the tensor part is STRONGLY HYPERBOLIC (c = 1); the scalar is an
  omega = 0 Jordan pair, so the evolution system is **WEAKLY HYPERBOLIC** (real but not diagonalisable symbol). Its
  growth is linear in t and uniform in k, but strong hyperbolicity, which protects against lower-order terms, fails.
- **Case (d), Qbar > 1:** hyperbolic with speed sqrt((Qbar-1)/Qbar) below k ~ mu_K Qbar; above it the principal speed is
  zero (frequency bounded). Qbar < 1 would be unstable with a bounded rate (not Hadamard-ill-posed).
- **Not covered:** P0 != 0 backgrounds beyond the R3 symbol; nonlinear, global or shock statements (specification
  limits 1 and 6 unchanged).

## 6. Twins (all bite)

| twin | result |
|---|---|
| TW1 eta (d_t P)^2 | count 3 -> **5** (two massive P modes, omega^2 = K/eta); constraints 36 -> 28 |
| TW2 mu_K^2 -> -mu_K^2 | B1: S vanishes at k = mu_K, R1 count jumps to 2 there and R2's determinant is 0; dust: kinetic coefficient -mu_K^2/K + k^2/(K Qbar^2) < 0 for k < mu_K Qbar: **ghost** (Lean `tw2_ghost`) |
| TW3 lambda n.P dropped | form U: count 3 -> **4** (Pp couples to N-dot and the lapse becomes dynamical, omega^2 = k^2); form S at F'' = 0: count holds at 3 but the constraint list changes (36 -> 32); form S at F'' > 0: 3 -> **4** (Pp propagates, omega^2 = 1/2 in the test units) |
| TW4 planted sign in T^P (ADM check) | sign of 2 P_(m d_n) l flipped: E4 residuals up to **5.0e-2** (`dof1_adm_MUTATE.out`); bites |
| R3 MUTATE (clock term P.dN removed) | S -> 0 at mu_K = 0 and F' = 0 for every k: the lapse is gauge again (GR's count), as in the v3 review's MUTATE |

## 7. Lean (`DOF1_counts.lean`, `DOF1_counts_MUTATE.lean`)

Compiled with `lake env lean` (Mathlib v4.34.0-rc2): main file exit 0, no `sorry` (`lean_main.out`); the MUTATE file
fails on each of its 4 mutated statements (`lean_mutate.out`). Certified: the counting arithmetic of KA1-KA4, form B and
the twins; `schur_pos` (S > 0 for kappa >= 1); `dust_unstable_below_one`; `tw2_ghost`; form C's threshold ratio and
sign lemma. The constraint lists and ranks are sympy outputs, not Lean.

## 8. PROPOSED paragraph for the specification's section 3 (not applied)

> **Constraints and degrees of freedom (DOF1).** In unitary gauge the phase space has 30 dimensions per point and 18
> constraints: 6 first class (spatial diffeomorphisms) and 12 second class (the lapse and P equations with their momenta,
> and the n.P / lambda chain). The count is 3 per point: two tensor modes at c and one khronon scalar, the same in cases
> mu_K = 0 and P9, on both sides of the stiffness switch and on the P = 0 dust branch; the switch changes the constraint
> chain but not the count. On Minkowski the khronon has omega = 0 at every k (a Jordan pair, zero speed), so the linear
> system there is weakly, not strongly, hyperbolic; on the dust branch its speed is sqrt((Qbar-1)/Qbar) up to k ~ mu_K
> and zero above. The lapse and P equations are elliptic and act instantaneously on each slice. These are linear and
> frozen-coefficient statements; backgrounds with P != 0 are covered by the constraint-block symbol only.

## 9. Case (e): form C version 0, a construction programme; information only (D2)

Form C v0 as fixed in `closure_2026_12_05/FMC1_form_c_first_build/FROZEN_CRITERIA.md` section 1 (read only). Script
`dof1_formc.py` (`dof1_formc.out`); TW5 in `dof1_formc_MUTATE.out`. Units c = 1, K = 4 pi G; sigma's sector normalised
as form B's, L_sigma = mu_s^2 (Q_s - 1)^2/(2K), so rho_s = mu_s^2 (Q_s - 1)/K as FMC1 states.

**1. Two clocks, constraint structure and count.** In tau's unitary gauge sigma is a dynamical scalar. The barrier
depends on tau only through A_i = d_i ln N (no N-dot), so it adds no velocity of N or P; the (N, P) block keeps its
form with the acceleration Hessian J replaced by J_eff = J - rho_s U. sigma's kinetic coefficient is
mu_s^2 (Q_s^3 + (1 + U) g2) / (K N^2 Q_s^3) > 0, with g2 = |D sigma|^2 on tau's slices (aligned gradients: mu_s^2/(K N^2)).
So sigma adds one canonical pair and the count is **4 per point (2 tensor + the law-clock's scalar + sigma)**, with the
same 6 first-class constraints, as long as the (N, P) block's S_eff stays non-zero. Aligning the gradients
(d sigma parallel to d tau) does not remove sigma's fluctuations: the count stays 4. Only an identity sigma = f(tau)
imposed as a field relation would return 3 (that is form B with a different K(Q)).

**2. Quadratic order.**
- **sigma:** the barrier is linear in Q_s, so it leaves P_eff'' = mu_s^2/K (no ghost) and shifts
  P_eff' = mu_s^2 (Q_s - 1 - U)/K. sigma's conserved charge density is therefore mu_s^2 (Q_s - 1 - U)/K, not rho_s,
  wherever U != 0, and its sound speed is c_s^2 = (Q_s - 1 - U)/Q_s.
  - With sigma at its cosmic rate (Q_s - 1 = K rho_c/mu_s^2 = 2e-26 at the mean density, 9e-21 at 1e-21 kg/m^3) and U at
    its plateau (v_b^2/2c^2 = 2.5e-6 canonical, 3.6e-6 alt), **c_s^2 = -U: a gradient instability with |c_s| = 473 km/s
    (canonical) / 571 km/s (alt)** wherever the barrier is on.
  - If sigma relaxes so that its charge stays the dust (Q_s - 1 = U + K rho_c/mu_s^2), it is stable, but rho_s then exceeds
    the charge by mu_s^2 U/K = 2.8e-7 (canonical) / 4.1e-7 (alt) kg/m^3. Either reading is a problem for version 0 as
    written; which background applies is a nonlinear question not answered here.
- **The law-clock tau (acceleration Hessian), eigenvalues of J_eff = J - rho_s U:**
  - at A = 0 (FRW) both equal 1/K - rho_s v_b^2/a_b^2: **negative once rho_s > rho* = a_b^2/(4 pi G v_b^2)**. For
    a_b = a0/100, rho* = 2.34e-27 kg/m^3 = 0.274 rho_crit (both footings: a_b/v_b does not depend on a0). The cold share
    today is 0.974 rho*, so **the coefficient is negative for z > 0.009**. a_b = a0/10: negative for z > 3.7;
    a_b = a0/1000: negative today.
  - the (N, P) block at P = 0 then reads S_eff = mu_K^2/(K N0^3) + (k^2/N0)(1/K - rho_s v_b^2/a_b^2), which **vanishes
    at k* = a_b mu_K / (N0 sqrt(K rho_s v_b^2 - a_b^2))** once rho_s > rho*: there the second-class block is singular
    (COUNT MAY JUMP), and above k* the khronon's acceleration term flips sign (its kinetic coefficient in the decoupled
    form, as in TW2: a ghost-like sign). The mixing with gravity was not computed.
  - galaxy (|A| = y a_b): with r = K rho_s v_b^2/a_b^2 = rho_s/rho*, the longitudinal eigenvalue turns negative for
    r > 1.06 (y = 0.1), 7.7 (y = 0.5), never for y >= 1; the transverse one for r > 1.02 (y = 0.1), 1.55 (0.5), 3.96
    (y = 1, the step), 24.5 (2), 9.3e3 (10), 5.0e7 (y = 100, |A| = a0). So on the step a cold density above
    4 rho* = 9.3e-27 kg/m^3 makes the acceleration Hessian indefinite; on the plateau the threshold rises steeply.
- **Kinetic matrix about FRW (decoupled, Qbar = 1 for tau, Q_s for sigma):** diag[mu_K^2/K + k^2 (1/K - rho_s v_b^2/a_b^2),
  mu_s^2/K] with no tau-sigma cross term at quadratic order (U'(0) = 0). The first entry changes sign at k* when
  rho_s > rho*; the second is positive.

**3. The law-clock's static weak equation.** From the action (plane-symmetric static field, quadratic order, dust at
rest): (1 - j) Phi'' + mu_K^2 Phi = K rho, Psi = Phi, where j = 1 when the small-A J term is kept (the deep regime) and
j = 0 without it. So the printed div(mu grad Phi) + mu_K^2 Phi = 4 pi G rho_b has the action's sign. That sign is
Helmholtz: beyond 1/mu_K (10 Mpc at mu_K = 0.1 per Mpc, shorter by sqrt(mu) where mu(x) < 1) the response
**oscillates** (Phi ~ cos(mu_K r)/r), it does not screen. The total K(Q) charge of an isolated source at I0 = 0 is **not
zero**: its k -> 0 (regularised) value is -M_b, cancelling the source's mass; the integral itself does not converge
absolutely for the oscillating profile.

**4. sigma's dust on FRW.** U(|e dA|) = e^2 v_b^2 |dA|^2/(2 a_b^2): the first variation vanishes, so the barrier does not
change sigma's linear dust (FMC1's A2 holds), and there is no tau-sigma mixing at linear order. It does change tau's
linear equation: the term -rho_s U''(0) |dA|^2/2 reduces the law-clock's acceleration stiffness by the factor
(1 - rho_s/rho*), negative for z > 0.009 at a_b = a0/100 (item 2).

**TW5 (S(y) = y):** U = e v_b^2 |dA|/(2 a_b): a first-order, non-analytic term rho_s U'(0) |dA| enters the linear
equations. Bites.

**Reading.** Form C v0 adds one propagating scalar (count 4). Its barrier, as written, (i) gives sigma a gradient
instability at about 500 km/s wherever U is on, unless sigma's rate relaxes by U (which then makes rho_s exceed the charge by about 3e-7 kg/m^3, 1e20 times
the cosmic mean), and (ii) at a_b = a0/100 turns the law-clock's acceleration Hessian indefinite on FRW from
z of about 0.009 on (cold share above rho* = 0.274 rho_crit) and on the step in galaxies above about 4 rho*. These are
quadratic, frozen-coefficient statements without the metric mixing; they are information for FMC1, not a verdict on it.

## Compute

One or two processes, `caffeinate -i nice -n 17`, memory 34-42 % free at each heavy step, free disk 164-170 GB (floor
157 GB, D1). `dof1_linear.py` 386 s (+ 404 s MUTATE; a first run of 353 s lost its JSON to a serialisation bug and was
re-run unchanged); `dof1_adm.py` 339 s (+ 330 s MUTATE, + the D4 row; a first version stopped after 25 min, D3);
`dof1_r3.py` about 60 s (+ MUTATE); `dof1_formc.py` about 30 s (+ MUTATE); Lean about 1 min for both files; one 60 s
smoke test of the library. work/ unused (0 bytes). No network.
