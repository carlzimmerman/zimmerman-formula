# BHS1 — form B's static, spherically symmetric black hole (frozen criteria, 2026-12-10)

Committed ALONE, before any BHS1 script, Lean module or number. Carl's decision (2026-12-10): open this lane.
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED. Footings never
pooled (r_M is printed on each). Cold dark energy is a gravitating field component.

## 1. Read before this file (not blind)

DRV1 `POSTULATES.md` (P1, P9-P11, P13, P14, P16) and A7 (the carrier is v3s / QX17's action (A)); QX17A / QX17B
RESULT (field equations, ADM form, Q = 1/N for a held clock); PNX1 RESULT and FROZEN_CRITERIA section 2 (the action
term by term; action (A) has no c1, c2, c3 kinetic terms and no constant alpha_c a^2 term: khronometric
alpha = beta = lambda = 0 apart from the law's J); HLT1 RESULT (spectrum about static backgrounds,
Omega^2 = rho_tau (k^2/chi - K), chi > 0); FPC1 A5 (a held clock needs mu_K = 0 on the region); R541C (charge
flux at a hole, other model); SV2 / EQUATIONS_IN_ORDER (GW170817 bounds on the record). No BHS1 number exists.

## 2. The action (PNX1 section 2, form (A); c = 1, K = 4 pi G)

    S = Int sqrt(-g) { [R - 2 Lambda + 2 mu_K^2 (Q - 1)^2]/(4K) + P.A - W(K|P|) - gamma_L F(Pi) + lambda n.P }

Q = sqrt(-g^mn d tau d tau), n = -d tau / Q, A = n.nabla n. Maximising over P (Legendre, QX17 K0):
P.A - W = J(|A|) = (a0^2/K)[x - ln(1 + x)], x = |A|/a0. Vacuum: S_m = 0.

Couplings of record in the khronometric / Einstein-aether language: c1 = c2 = c3 = 0 (alpha = beta = lambda = 0 as
constants); the only aether-gradient dependence is J(|A|), whose Hessian about a background acceleration x acts as an
anisotropic alpha_eff = 2/(1 + x)^2 (radial), 2/(1 + x) (transverse) (PNX1 regime U). c13 = 0, so the GW170817
relation c_T = c holds identically (QX17B: tensor principal part is GR's).

## 3. What is computed

1. **Field equations (sympy).** Metric ds^2 = -e^{2A(r)} dt^2 + e^{2B(r)} dr^2 + r^2 dOmega^2; clock
   tau = q t + h(r) (static, generally tilted, hypersurface-orthogonal by construction); reduced Lagrangian
   r^2 e^{A+B} [R/(4K) - Lambda/(2K) + mu_K^2 (Q - 1)^2/(2K) + J(|A_clock|)]; Euler-Lagrange in A, B, h. The h equation
   is a first integral (flux constant C: the clock-charge flux through a sphere). Independent check: covariant
   computation (Christoffels, Einstein tensor, clock acceleration) on the candidate solution, not via the reduction.
2. **Exterior.** Candidate (by hand, below): Schwarzschild-de Sitter, clock = Painleve-Gullstrand time. Second family
   printed beside: the held clock (h' = 0) in the regime x >> 1, with the law's strong-field correction.
3. **Horizons.** Killing horizon; spin-2 / spin-1 / spin-0 horizons from the effective metrics
   g_mn + (1 - c_s^2) u_m u_n with the speeds of record at the background; universal horizon u.chi = 0. Photon sphere
   and shadow radius shift against Schwarzschild in units of M.
4. **EHT.** Fractional shadow-size deviation against (stated from memory, no network; PROVISIONAL): M87* 2017,
   |delta| <~ 0.17 (68 %; EHT 2019 Paper VI / Psaltis et al. 2020); Sgr A* 2017, delta = -0.08 +0.09/-0.09 (VLTI prior)
   and -0.04 +0.09/-0.10 (Keck prior) (EHT 2022 Paper VI).
5. **Far zone.** r_M = sqrt(GM/a0) on both footings (a0 = kappa c sqrt(G rho), rho = Omega_L rho_crit or rho_crit;
   H0 = 67.40, Omega_L = 0.6847) for M87* (6.5e9 Msun) and Sgr A* (4.0e6 Msun). Weak-field limit of the reduced
   equations with a held clock against DRV1 S2b (d/dr[r^2 mu(g/a0) g] = 4 pi G r^2 rho). Charge: the flux constant C,
   and what n = mu_K^2 (Q - 1)/K is on the solution.
6. **Health.** Ghost / gradient: the clock's spectrum about the solution (HLT1's form, cited, plus the value of rho_tau
   on the solution); universal horizon existence; naked-singularity or no-solution branches of the reduced system.

## 4. Controls

- **K0**: J = 0, mu_K = 0, Lambda = 0 (all c_i -> 0): the reduced equations must give Schwarzschild exactly
  (e^{2A} = 1 - 2M/r = e^{-2B} up to the time-scaling constant).
- **K1**: Einstein-aether reduced Lagrangian (c1..c4 general, unit aether, mostly-plus, L = R - K^{ab}_{mn} D_a u^m D_b u^n
  with Jacobson's sign conventions) must be solved by Berglund-Bhattacharyya-Mattingly 2012's c123 = 0 closed form
  (quoted from memory, before any code):
  e(r) = 1 - r0/r - r_u (r_u + r0)/r^2, u.chi = -(1 - r0/(2r)), s.chi = (r0/2 + r_u)/r,
  r_u = (r0/2)[(1 - c14)^{-1/2} - 1]; universal horizon at r0/2. If this remembered form fails the derived equations,
  K1 is reported FAIL; the form is not tuned to pass.
- **MUTATE**: (M1) c14 -> -c14 inside r_u of K1's closed form must leave a non-zero residual; (M2) the sign of the
  mu_K^2 term flipped: prediction stated here, the Painleve solution still solves (the term and its first variation
  vanish at Q = 1), but the clock's kinetic coefficient (chi's mu_K^2/K piece) changes sign (ghost); (M3) Lean twin
  `BHS1_MUTATE.lean` with wrong-sign statements must fail to build.

## 5. Words

- per item: DERIVED (sympy from the action + independent covariant check, algebra in Lean where stated) / NUMERICAL /
  CITED / OPEN;
- overall health: HEALTHY (no ghost, no gradient instability, regular at every horizon of the selected solution, no
  forced naked singularity) / UNHEALTHY (any of these fails for the solution of record) / UNDETERMINED;
- EHT: CONSISTENT if |delta_shadow| is below both bounds' 1-sigma widths; else TENSION.

## 6. Lean (library `BHS1`, `fable_independent_2026/lean_2026/BHS1/`)

The reduced equations' polynomial forms vanish on the solution; Painleve normalisation Q^2 = 1 and zero acceleration
(algebra); K1's closed form against its reduced polynomial equations; horizon locations (f(2M) = 0; spin-c_s horizon
r = 2M/c_s^2 at E = 1; u.chi = -1 != 0); photon sphere 3M and b_c = 3 sqrt 3 M; r_M^2 = GM/a0; held-clock strong field
g - g_N -> a0. Axioms: propext / Classical.choice / Quot.sound only; MUTATE twin exits 1.

## 7. By-hand guess (before any code)

- Action (A) has no aether kinetic term, so the hole is **Schwarzschild-de Sitter exactly**, with the clock on
  Painleve-Gullstrand time T (g^mn dT dT = -1, so Q = 1; a unit-norm gradient is geodesic, so A = 0, P = 0, Pi = 0;
  J, W, F, the mu_K stress and the charge all vanish). A "stealth" hole. Shadow shift 0 exactly; EHT CONSISTENT.
- u.chi = u_t = -1 everywhere: **no universal horizon**. Spin-2 horizon = Killing horizon (c_T = 1). The clock's
  k^2 speed is 0 on this background (rho_tau = 0, HLT1), so the spin-0 "sound horizon" 2M/c_0^2 is at infinity: no
  finite spin-0 horizon and no regularity condition there.
- Held-clock family: x >> 1 gives g = g_N + a0; metric shift ~ (r/r_M)^2: about 1e-13 (M87*) and 1e-16 (Sgr A*) at
  the photon sphere. The held clock is singular at the Killing horizon (|A| ~ f^{-1/2}, curvature ~ a0 |A|), so near the
  hole the clock must fall; it is also not a solution with mu_K != 0 (FPC1 A5).
- r_M: about 2.8 kpc (M87*), 0.07 kpc (Sgr A*), each footing ~10 % apart.
- Charge: flux constant C = 0 on the stealth hole; a vacuum hole carries no charge; one formed from baryons need not
  have swallowed any (the current is separate from baryon number), so C = 0 is allowed.
- Health: HEALTHY (cited HLT1 for no ghost / no gradient instability, zero principal speed), with the qualifier that
  the clock's k^2 speed is exactly zero (strong-coupling-type caveat). Guess for the overall word: HEALTHY.
