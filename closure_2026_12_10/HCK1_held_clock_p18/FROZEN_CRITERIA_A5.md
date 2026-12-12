# HCK1 A5 — P18M H3 after A4: a Q >= 1 bound, Q < 1 stationary states, a repair term (frozen criteria, 2026-12-11)

Committed ALONE, before any A5 script, Lean file or number. Carl's decision (2026-12-11): keep pushing; Lean
certifies. Information only: adopts nothing, changes no gate word, applies no spine patch. kappa = 1/2, 5.41 and L*
FITTED. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled; L* = 21.7 / 22.9 pc; mu_K
branches: constant 8.890e6 / 8.889e6 per Mpc, CTS1 1.00 / 0.765 per Mpc.

## 1. Read before this file (not blind)

- HCK1 A4 (criteria e9500a26b7, result b0eb065260): H3 ILL-POSED on frozen-coefficient states with Q0 < 1 and
  Pi0 > 0 (theta = 1), because gamma_L caps J at 1/gamma_L; Q0 < 1 with Pi0 <= 0 (theta = 0) was BOUNDED. A4 tied
  Q < 1 to Pi > 0 through the tilted-branch relation b Pi = -mu Q (Q - 1).
- QX17 (E2)-(E4): leaf P equation (1 + gamma Pi_+) A + gamma D Pi_+ = K W'(K|P|) Phat; khronon current
  nabla.[n rho_Q - lambda P/Q] = 0, rho_Q = J_P/Q + mu_K^2 (Q - 1)/K, to leading order D.P + mu_K^2 (Q - 1)/K;
  normal part lambda = (1 + gamma Pi_+) n.d ln N + gamma n.d Pi_+. Static weak gamma_L = 0 reduction:
  div[mu(|grad Phi|/a0) grad Phi] + mu_K^2 Phi = 4 pi G rho_b (unitary gauge, q = 1).
- CODEX mixed_stationary (record): on the TILTED stationary branch (v != 0) b Pi = -mu Q (Q - 1),
  (r^2 P_s)' = (B/Gamma) r^2 Pi, (b/Q)' = (N B/q) U_P, Gamma = q/(N Q), U_P = K W'(Kp) sgn P_s, e = W - p_d -
  gamma (Pi F' - F), Einstein with m' = 4 pi r^2 (e_b + e); the tilted comoving charge is d/Q with d = K p W'(Kp) >= 0;
  local solutions on annuli exist by a smooth first-order system (record's argument, stated there for Q > 1).
- Noted by hand now (before any script): the ALIGNED static branch (v = 0, tau = q t) has Q = q/N, lambda = 0 and
  the khronon equation holds identically, so the relation b Pi = -mu Q (Q - 1) is a tilted-branch relation only. On
  the aligned branch Poisson reads div[mu grad Phi] = K rho_b + mu_K^2 c^2 u, u = Q - 1 = (q - 1) - Phi/c^2, and
  the total source is K(rho_b + rho_Q). Hypotheses to test, not assumed: (H-a) with rho_b + rho_Q >= 0 the potential
  has no interior maximum, so Q attains its minimum on the boundary (a scoped barrier); (H-b) the mu_K^2 term has the
  sign that defeats a maximum principle over lengths beyond about pi/mu_K, so Q < 1 shells appear; (H-c) a direct
  uncapped A.A term with W compensated leaves every P-eliminated static functional unchanged and bounds the growth.
- The parent's brief says "keeps J uncapped where Pi < 0"; A4's cap sits where Pi > 0. Read here as: keep J
  uncapped where Pi > 0 (departure if the parent meant otherwise).

## 2. Steps

### B (item 1: a Q >= 1 bound outside the screens)

- **B1 tilted branch.** Does the tilted comoving charge d/Q, or the record relation, fix the sign of Q - 1?
  Show (Lean) that for every 0 < Q < 1, mu, gamma > 0 the relation has the root Pi = 2c/(1 + sqrt(1 + 4 gamma c)) > 0,
  c = mu Q (1 - Q), and that d/Q >= 0 for every Q > 0 and 0 <= x < 1 (no sign information on Q - 1).
- **B2 aligned branch, scoped barrier.** Lean, radial: if r^2 Phi' is nondecreasing on [a, b] (which follows from
  (r^2 Phi')' = r^2 S with S >= 0, also in Lean) then Phi(r) <= max(Phi(a), Phi(b)); so u = (q - 1) - Phi/c^2 has
  u(r) >= min(u(a), u(b)). Scope: aligned static branch, weak field, spherical, total source rho_b + rho_Q >= 0 on the
  annulus. The hypothesis is on the Newtonian flux r^2 Phi', whose divergence is r^2 K (rho_b + rho_Q) by (E4)_00
  with rho_Q = Pi + mu_K^2 c^2 u/K to leading order; so S = K(rho_b + rho_Q).
- **B3 the barrier from FRW inward.** Lean: the linear model (mu = 1) w = sin(m r)/r solves (r^2 w')' + m^2 r^2 w = 0
  for r > 0, is positive on (0, pi/m), zero at pi/m; planar sin(m z) is zero at both ends of [0, pi/m] and positive
  inside. So "Q >= 1 on the boundary implies Q >= 1 inside" fails on any interval of length pi/m (mu_K) once the total
  source can be negative. Physical lengths pi/mu_K per branch and footing.
- **B4 record static profiles (numbers; scipy solve_ivp, rtol 1e-10, atol scaled).** Aligned branch, gamma_L = 0
  reduction, full law mu(x) = x/(1 + x), u = (q - 1) - Phi/c^2 with q - 1 = Qbar - 1 (A4 S2a values):
  - E1 isolated mass M = 1 Msun, start r0 = L*, Phi(r0) = -GM/r0, flux r0^2 mu g = GM; to r0 + 4 pi/mu_K.
  - E1g galaxy M = 6e10 Msun, start r0 = 30 kpc, same start rule; to r0 + 4 pi/mu_K.
  - E2 void: rho_b = 0, regular centre g(0) = 0, u(0) = -1e-5; to the first zero of u.
  Report per profile/branch/footing: first radius with u < 0; whether u < 0 and Pi > 0 overlap (A4's theta = 1
  class), K r^2 Pi = d/dr[r^2 g/(1 + |g|/a0)]; the reader r_P = -2p(1 - p)/((2 - p)p') there (unscreened iff
  r_P >= L*); the gamma correction size (mu_K L*)^2/2 at wavelength 1/mu_K: a profile's Pi > 0 shells count only
  if this is <= 1e-2, else that row is NOT EVALUATED (gamma_L = 0 reading invalid there).
  E2 also: Pi <= 0 on the whole u < 0 ball (then gamma_L terms vanish identically and E2 is exact for the weak-field
  reduction including gamma_L); Lean B5 gives the sign step.
- **B5 (Lean, the void sign step).** If g <= 0 and the law flux r^2 g^2/(a0 + |g|) is nondecreasing, then the P flux
  r^2 a0 |g|/(a0 + |g|) is nondecreasing (pointwise derivative inequality), i.e. Pi <= 0.
- **B6 tilted example E3 (record's system, gamma_L kept exactly).** Integrate the tilted system in G = c = 1, kpc units,
  vacuum baryons, Lambda = 0, from r1 = 50 kpc to r2 = 60 kpc: m(r1) = 6e10 Msun, N(r1) = sqrt(1 - 2m/r1), P_s > 0
  with x(r1) = 0.1, q = 1.2 N Q. u(r1) = -1e-5 (CTS1) and -1e-16 (constant branch; width cap a0/(mu_K^2 w) noted).
  State variable u = Q - 1 (stable for tiny u); Pi = 2c/(1 + sqrt(1 + 4 gamma c)), b = 1 + gamma Pi. Check on the whole
  annulus: u < 0, Pi > 0, 0 < x < 1, e > 0, f > 0, Gamma > 1; residual of every equation from the dense solution
  (relative, <= 1e-6); reader r_P >= L* on the annulus.
- **B word rules.** **Q >= 1 PROVED (scope)** if B2's Lean theorem compiles (scope as stated). **Q < 1 STATIONARY
  STATES EXIST (example)** if E3 passes every B6 check on at least one branch per footing, or E1/E1g show u < 0 with
  Pi > 0 on an evaluated row; name the example and its class (Pi > 0 or Pi <= 0). Both words may be issued. The A4
  question on the void: the estimate Q - 1 = (Qbar - 1) - Phi/c^2 is REAL STATIONARY (aligned branch) if the aligned
  branch's khronon equation holds identically (checked in sympy on the static aligned ansatz: lambda = 0 and the
  current has no radial part), else ARTEFACT; and E2 says which A4 class the void's state is in.

### R (item 2: a repair in the P-sector or the J regularisation)

- **Class F (change gamma_L F).** Any F, C^2 on Pi > 0 with F''(Pi0) > 0 at a state: the cap is 1/(gamma F''(Pi0))
  (Sherman-Morrison with gamma F''). Lean: the cap and unbounded growth for every gamma F'' > 0. If every state
  Q0 < 1, Pi0 > 0 reachable by the tilted relation has F''(Pi0) > 0 unless F is linear on Pi > 0 (which removes the
  screen's gamma D Pi_+ term and so the C6 screen row), **NO REPAIR IN CLASS F**.
- **Class J (direct uncapped term).** Add (1 - s)(eps/2) A.A to (A), and replace W by W_eps with Legendre transform
  K0_eps = K0 - eps A.A/2 (K0 the law's P-eliminated function, K0'' = 1/(K(1 + u)^2) along A, K0'/|A| =
  1/(K(1 + u)) across). Convex (so W_eps exists) iff eps <= 1/(K(1 + u_max)^2) on |A| <= a0 u_max; frozen
  u_max = 100. Linear: H_eps^-1 = H^-1 - eps. Grid parameter e = eps H_l in {0.05, 0.2} (eps H_t <= 0.4 < 1).
  - R-S1: A4's S1 symbol with the repair on A4's frozen grid (both theta, both Q0), same classes; symbolic 1+1 limit.
  - R-S3: A4's S3 Lopatinskii with the repair, eta in {100, 1000}, same scan and confined minimiser; KL HOLDS rule as A4.
  - R-ghost: kinetic coefficient of the 1+1 symbol (coefficient of s^2 at P0 = A0 = 0) > 0 on the grid.
  - Rows (graded, mutation bite lines one-sided):
    - Row F (FRW, QX17 K4): A = 0 on FRW, so the term vanishes identically: PASS if the sympy FRW reduction is unchanged.
    - Row L (static law, gamma_L = 0, QX1 law S / SRA1's h): mu_rep(x) = 1 - K[eps A + K0_eps'(A)]/A from a numerical
      Legendre transform of W_eps, against x/(1 + x), x in [1e-3, 100] (200 log points), eps = 1/(2K(1 + 100)^2):
      PASS if max relative change <= 1e-8. Mutant L1 (uncompensated: W unchanged) must change it by >= 1e-3; mutant L2
      (eps = 4/(K(1 + 100)^2), beyond convexity) must change it by >= 1e-3 or fail to give a convex K0_eps.
    - Row S (screen, gamma_L > 0, linear static response chi(k)): inside the screen s = 1 (term off): unchanged. Outside,
      relative change |eps + 1/(H_eps + gamma k^2) - 1/(H + gamma k^2)|/(1/(H + gamma k^2)) over k L* in [1e-3, 10]:
      report the largest e = eps H for which it is <= 1e-6 (computed), and the growth bound at that e.
    - Row G (A4 rows): every theta = 0 state stays BOUNDED and KL holds (R-S1, R-S3).
  - Physical growth bound beside: sup rate at the Row-S e, per branch/footing, for 1 - Q = 1e-5 (not graded).
- **R word rules.** **REPAIR TERM FOUND (new assumption; rows graded)** if class J has e with: R-S1 BOUNDED on every
  state, R-S3 KL HOLDS, R-ghost positive, Rows F, L, S, G PASS and both Row-L mutants bite. Else **NO REPAIR IN CLASS**
  (naming the failed check). The repair is labelled a NEW ASSUMPTION in every file; it is not adopted.

## 3. H3 word after A5

- Without the repair: H3 stays **ILL-POSED** if a Q < 1, Pi > 0 stationary example exists (E1/E1g/E3); **WELL-POSED
  (scope)** on B2's scope.
- With the repair (new assumption): **WELL-POSED (linear, frozen coefficients)** if REPAIR TERM FOUND.

## 4. Certification and mutation

- Lean `HCK1_A5.lean` (lake env lean from fable_independent_2026/lean_2026, lakefile re-read, not edited): B1 root and
  charge sign, B2 barrier (and its derivative form), B3 Helmholtz solution with sign facts, B5 sign step, class F cap
  and unbounded growth, class J static identity, uncapped bound, convexity condition. Standard axioms only, zero sorry.
  Every theorem with hypotheses gets a non-vacuity witness (a concrete instance satisfying all hypotheses). No
  ContDiff hypothesis is used (if one is, it is at level infinity, not top).
- MUTATE twin `HCK1_A5_MUTATE.lean` must fail: barrier claimed with the mu_K term of the wrong sign (Phi bounded by
  its ends for sin), Pi claimed <= 0 for Q < 1 on the tilted branch, uncapped bound claimed with eps = 0.
- Script MUTATE (`hck1_a5.py MUTATE`): repair uncompensated (Row L must FAIL) and eps = 0 (R-S1 must be UNBOUNDED);
  the R word must move.
- Limits fixed now: weak field for B2-B5 and E1/E2; E3 relativistic but local (annulus), no centre or FRW matching;
  linear frozen coefficients for the repair; P18M switch layer and reader not re-derived with the repair; rows are the
  record's reductions, not data.
- Spine: `HCK1_A5_S12D_PATCH.md` written, not applied. Peak RSS <= 6 GB.
