# HCK1 A2 — P18M health: H2 (ghost freedom, all orders) and H1 (the screen-boundary switch) (frozen criteria, 2026-12-11)

Committed ALONE, before any A2 script, Lean file or number. Carl's decision (2026-12-11): keep pushing; data decide;
Lean certifies. Information only: adopts nothing, changes no gate word, applies no spine patch. kappa = 1/2, 5.41 and L*
FITTED. Footings never pooled (no footing enters H1 or H2; both are structural).

## 1. Read before this file (not blind)

DRV1 A20 (`SPINE.md`, origin 61a28c7a0f): P18M is a candidate, not adopted; health list H1-H4 frozen there. P18M: in a
screened region action (A) carries - sqrt(-g) mu_K^2 (Q' - 1)^2/(2K) + sqrt(-g) lambda (tau - tau'). HCK1 A1
(origin 0913ec946c): on shell tau' = tau, T^M = -T^Q; the free mirror clock is UNDETERMINED (lambda free). Action (A):
K(Q) term f(Q) = mu_K^2 (Q - 1)^2/(2K), Q = sqrt(X), X = -g^mn d_m tau d_n tau; the P-sector terms P.A, lambda_n n.P
and gamma_L F(D.P) are each at least linear in P; W(K|P|) does not contain tau. P14 (screen) reads P = 0 inside.
Expected by hand (written now): inside, the clock pair is pure gauge (zero propagating modes); the switch carries a
surface layer proportional to L_K at the boundary.

## 2. Systems

- **System H2.** Gravity (ADM) + minimally coupled matter + the clock pair (tau, tau') + multiplier lambda, with the
  mirror term multiplied by a switch s in [0, 1] (s = 1 deep inside the screen, s = 0 outside), the P-sector set to
  P = 0 (P14's reading inside the screen). P-sector fluctuations inside the screen are outside System H2: reported as
  residual R1, not graded.
- **Finite-dimensional reduction (Lean).** Homogeneous modes on a fixed unit-lapse background:
  L = a (tau_dot - 1)^2 - s a (tau'_dot - 1)^2 + s lambda (tau - tau'), a = mu_K^2/(2K) > 0, s > 0 constant.
- **Switch rule (H1, proposed).** s = sigma(Psi), sigma a step Theta(Psi - Psi_c) or a smooth monotone function into
  [0, 1], Psi a local scalar. Class W: Psi algebraic (no derivatives) in fields other than the clock pair (metric,
  matter, P-sector). Class C: Psi built from the clock pair (e.g. A.A/a0^2).

## 3. Steps (every sympy step named)

- **S1 (sympy, mechanical Dirac algorithm).** Momenta, canonical H, primary constraint p_lambda; secondary chain to
  closure for symbolic s; the bracket matrix of all constraints; classes; dof = (dim - 2 n_first - n_second)/2;
  H on the constraint surface. Check that the Lean vector field is Hamilton's (symplectic gradient of H).
- **S2 (sympy, field level, ADM).** X = (tau_dot - N^i tau_i)^2/N^2 - h^ij tau_i tau_j with symbolic N, N^i and
  symmetric h^ij (3-D), general f: on the surface tau' = tau, tau'_dot = tau_dot: (i) pi' = -s pi... in velocity form
  pi + pi'/s = 0; (ii) the clock-pair Hamiltonian density = (1 - s) x that of f alone; (iii) the momentum-constraint
  contribution = (1 - s) x that of f alone; (iv) the spatial Euler-Lagrange fluxes of tau and tau' cancel at s = 1.
- **S3 (sympy, reduced action).** Eliminating the holonomic constraint tau' = tau (lambda's equation) gives
  L_red = (1 - s) sqrt(-g) f(X) + rest; check that the Euler-Lagrange equations of the full and the reduced action
  agree on tau' = tau (lambda fixed by tau''s equation) for f = mu^2 (Q - 1)^2/(2K) on flat space with gradients.
- **S4 (sympy, energy).** Energy density of f along n: rho_K = -L_K + Q L_K' = a (Q^2 - 1) >= -a for Q >= 0;
  total clock-pair energy on the surface (1 - s) rho_K.
- **S5 (sympy, junction, step switch).** With s = Theta(Psi - Psi_c), Psi in class W: (J1) boundary terms from
  varying tau and tau' give the outside clock condition f'(X) d_N tau = 0 on Sigma; (J2) d s/d(field) gives a layer
  delta(Psi - Psi_c) (-f(X)|_Sigma) dPsi/d(field), zero iff Q|_Sigma = 1; (J3) normal stress N^m T^Q_mn at Sigma:
  N_n L_K + Q L_K' (N.n) n_n, zero iff Q = 1; (J4) layer size for the Sun at L* (information, both mu_K branches).
- **Lean (`HCK1_A2.lean`, standard axioms, zero sorry).** Legendre identity; the constraint chain along Hamilton's
  vector field; brackets of the linear constraints from the symplectic form; at s = 1 all first class, dof 0;
  at s != 1 second class (det (s - 1)^2), dof 1; H on the surface = (1 - s)(p^2/(4a) + p) >= -(1 - s) a for s <= 1;
  reduced kinetic coefficient (1 - s) a >= 0 iff s <= 1; gauge invariance of H at s = 1 (shift of tau, tau' and of
  lambda changes H by constraints only); junction: a (Q - 1)^2 = 0 iff Q = 1, and the normal stress vanishes iff Q = 1.
- **MUTATE twin (`HCK1_A2_MUTATE.lean`, must fail).** M1: s = 2 (overshoot) has kinetic coefficient >= 0;
  M2: at s = 1/2 the bracket {tau - tau', s p + p'} = 0 (first class); M3: the junction layer vanishes at Q = 2.
  sympy MUTATE (env HCK1A2_MUTATE=1): s = 2: S1 must report a negative reduced kinetic coefficient (GHOST).

## 4. Words (frozen)

**H2.** **P18M GHOST-FREE** if, for System H2: (a) S1 and Lean give the constraint classes with dof 0 at s = 1 and
dof 1 with kinetic coefficient (1 - s) a >= 0 for 0 < s < 1; (b) S2 shows the field-level surface identities (ii),
(iii) at all orders in the fields (exact, not expanded); (c) S3 equivalence holds; (d) the clock-pair Hamiltonian on
the constraint surface is (1 - s) times (A)'s own K(Q) one, bounded below by (A)'s bound (S4), and 0 at s = 1.
**GHOST (mode named)** if any mode of System H2 has a negative kinetic coefficient for s in [0, 1].
**NOT DECIDED** if (a)-(d) cannot be completed. Residual R1 (P-sector fluctuations inside the screen) is reported
beside, does not move the word, and is named in the patch.

**H1.** **SWITCH CONSISTENT** if a rule in class W satisfies: (J0) diffeomorphism invariance (so the Bianchi identity
and total conservation hold, layer included); (J1) the boundary condition on the outside clock is one condition of
the right count; (J2) any delta-function stress is explicit and finite (strength L_K|_Sigma, for H4 to bound);
(J3) Israel junction [K_ij] - h_ij [K] = -8 pi G S_ij has the J2 layer as its source and nothing else; (J4) no ghost
in the layer (effective coefficient 1 - sigma in [0, 1]). **SWITCH INCONSISTENT** if the rule in every class fails
J0-J4. **NOT BUILT** if no rule can be written. Class C is graded beside: it is INCONSISTENT if the screened region
depends on the gauge of the (pure-gauge) interior clock.

Not claimed by H1: that any class-W Psi reproduces P14's mass-independent L* (S18 / P14 stay as they are). H3 and H4
are not graded here.

## 5. Checks

K1: S1 at s = 1 reproduces HCK1 A1's "free mirror clock UNDETERMINED" (lambda free). K2: Lean axioms standard, zero
sorry, MUTATE exit 1. K3: S2 identities verified exactly (simplify to 0), not numerically. Peak RSS <= 6 GB, measured
on the job's own process tree. No lakefile edit (standalone `lake env lean`); lakefile re-read before any edit.
