# TKS1 frozen criteria: a cold stiffness keyed on the clock's own expansion

2026-12-10. Committed alone before any script, Lean file or graded number. Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; not theory closed.
Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

## 0. Question

The requirement sheet lists "a dust term keyed on the expansion theta of the clock congruence" as never graded
(SLR1 census_A.md:180; only CFG944 Theorem G is cited, and that theorem is about a gate on the law term). TCN1 closed
theta in the law term, not in the cold stiffness. The proposal: the stiffness is m(theta_e), theta_e = div v the
clock's expansion; theta_e = 3H on the cosmic mean (dust-like, large m) and theta_e = 0 in a held static zone (stiff,
small m). It is the right kind of second variable for the one-stiffness problem: it differs between the mean and a
held galaxy at the same density. This lane derives its field equations and asks one thing: with such a key, does a
static zone where the law is on exist, and is it stable?

## 1. Object

The record's weak-field Lagrangian (DJN1_A1.lean `Lm`) with the stiffness moved from the clock's phase to its
expansion. In 1+1: L = -rho S - K rho^2 / (2 m(theta_xx)) + P S_x - W(P) - Phi_x^2 / (2K) - rho_b Phi,
S = theta_t + theta_x^2/2 + Phi, v = theta_x, theta_e = v_x = theta_xx, N = rho + P_x. m smooth, nowhere zero.
The lead's hand derivation, to be checked independently (sympy) and in Lean:
- EL_rho, EL_P, EL_Phi keep their form: rho = -(m(theta_e)/K) S; S_x = W'(P); Phi_xx = K (rho_b + N). So the
  clock's equation of motion keeps its form too.
- EL_theta gains a flux: N_t + (N v)_x + Z_xx = 0, Z = K rho^2 m'(theta_e) / (2 m^2) = m'(theta_e) S^2 / (2K) on the
  lock. The charge is still conserved (shift symmetry), but it is no longer carried by the clock's flow alone. In
  three dimensions the flux is grad Z.
- Static held zone (v = 0, nothing depends on time): Z_xx = 0, that is m'(0) (S^2)_xx = 0.
- Linear modes of wavenumber k about a static state with m'(0) = 0, m''(0) = m_2, writing l_2 = m_2 Sbar^2 / (2K):
  the charge responds to the clock's divergence as dN_t = -(Nbar - l_2 k^2) theta_1.
  (a) Uniform background with gravity (Jeans swindle, no baryon perturbation, linear response):
      theta_1,t = -K c dN, c = m_0 / (k^2 + m_0): growth for k^2 < Nbar / l_2, bounded oscillation above.
  (b) A static zone with the law on (P != 0), short waves: theta_1,t = D dN with D = W''(Pbar) - K > 0, so
      theta_1,tt = -D (Nbar - l_2 k^2) theta_1: growth for k^2 > Nbar / l_2 at the rate sqrt(D (l_2 k^2 - Nbar)),
      which rises without bound in k. In a spherical zone in the stiff limit D Nbar is SHL1's T4c frequency squared.

## 2. Lean targets (file TKS1.lean, namespace TKS1; imports DJN1_A1 and reuses its jet machinery)

- L1 `lock_q`: for the Lagrangian with m applied to the slot thxx, EL_rho = 0 gives rho = -(m(theta_xx)/K) S.
- L2 `charge_flux_q`: on the shells of EL_rho and EL_theta, d_t N + d_x(N v) = -d_x d_x [ m'(theta_xx) S^2 / (2K) ].
- L3 `static_needs_flat`: if near an event theta_x = 0 and N does not depend on time, and EL_rho, EL_theta hold
  there, then m'(0) * d_x d_x (S^2) = 0 at the event. (So a static held zone with (S^2)_xx != 0 needs m'(0) = 0.)
- L4 `eom_q`: EL_P and EL_Phi are those of DJN1_A1, so d_x(v_t + v v_x) = -K (rho_b + rho) + (W''(P) - K) P_x holds
  unchanged (apply or restate DJN1_A1's `eom`; if it does not apply as stated, prove it for this Lagrangian).
- L5 mode algebra (real functions of t; D > 0, Nb > 0, l2 > 0):
  (a) `layout_mode_grows`: if k^2 > Nb / l2 and g = sqrt(D (l2 k^2 - Nb)), then th(t) = exp(g t), n(t) = (g / D) exp(g t)
      satisfy th' = D n and n' = -(Nb - l2 k^2) th.
  (b) `layout_rate_unbounded`: for every M there is k with sqrt(D (l2 k^2 - Nb)) > M.
  (c) `layout_stable_without_key`: with l2 = 0, th(t) = cos(w t), n(t) = -(w / D) sin(w t), w = sqrt(D Nb), satisfy
      the same system.
  (d) `uniform_mode_bounded`: for K > 0, m0 > 0, c = m0 / (k^2 + m0), k^2 > Nb / l2, w = sqrt(K c (l2 k^2 - Nb)):
      th(t) = cos(w t), n(t) = (w / (K c)) sin(w t) satisfy th' = -K c n and n' = -(Nb - l2 k^2) th.
- Twins, each must fail (exit 1) on the planted claim only: M1 L2 with the flux term dropped; M2 L3 concluding
  d_x d_x (S^2) = 0 with no factor m'(0); M3 L5(b) replaced by a bound (there is M with the rate <= M for all k);
  M4 L5(a) claimed for k^2 < Nb / l2 with the same real exponential.
- If L2 cannot be closed in the jet machinery, say so plainly: L1, L3 (from L2 as a hypothesis), L4, L5 still stand,
  and the charge law then rests on the sympy check alone. No silent weakening.
- Rules: standard axioms only, 0 sorryAx, no quantity defined as its target, never import ChainCert or bare Mathlib,
  lakefile.toml untouched, lean binary called directly, LEAN_NUM_THREADS=2, DJN1_A1 and its imports rebuilt from
  source into the temp dir as CTS1's build script does.

## 3. Numbers

- N1 (sympy, independent of Lean): the four EL equations of section 1 for an arbitrary smooth m, residual 0; the
  constant-m case reduces to DJN1's; the three-dimensional flux is grad Z; the two mode systems of section 1 follow
  from the linearised equations (state every approximation: linear response for (a); short waves and the stiff limit
  for (b)).
- N2 minimal family: m(theta_e) = m_0 + m_2 theta_e^2 / 2 (the simplest smooth even key). m_0 = mu_f^2 with
  mu_f = 1.00 (canonical), 0.765 (alt) per Mpc (CTS1's window, held zones). m_2 at its smallest allowed value: the
  mean, theta_e = 3 H(z), must have mu >= 17.02 per Mpc at z 2. Background as in SHL1 (h 0.65,
  Om (0.0215 + 0.11958)/0.65^2, flat). Report mu on the mean at z 0, 0.5, 1, 2, and whether the early rows printed
  in MK1 (198.25 per Mpc at z 3400; the BBN row) are met with radiation included in H; cite, do not regrade.
- N3 held zone: the law's static layout around Hernquist baryons (1e9 Msun, 1 kpc), (6e10, 3 kpc), (2e11, 5 kpc), total
  charge 59.5 M_b, stiffness mu_f: enclosed charge q(r) from the law on the baryons (stiff limit), Nbar = q' / (4 pi r^2),
  D Nbar = -d acc / d r at fixed q (SHL1 T2), Sbar(r) = -( integral of g from r to the edge of the charge
  + g_edge / (mu_f + 1 / r_edge) ) (the second term is the linear exterior tail). The lead cross-checks Sbar against
  an independent static solve afterwards.
- N4 rates: l_2 = m_2 Sbar^2 / (2K); k* = sqrt(Nbar / l_2); growth rate sqrt(D Nbar (l_2 k^2 / Nbar - 1)) at wavelengths
  0.1, 1, 10 kpc at r = 10 and 30 kpc; e-folds in 1 Gyr. Three masses, both footings.
- N5 eigenproblem beyond short waves (6e10 Msun, both footings): discretise
  v_tt = -W2(r) [ v + (1 / Nbar) d_r( l_2 r^-2 d_r(r^2 v) ) ], W2 = D Nbar, on 2 <= r <= 60 kpc with v = 0 at the ends,
  n = 400, 800, 1600 points; report the largest growth rate for each n.
- Known answers: KA1 N1 residuals are exactly 0. KA2 for point-mass baryons D Nbar = (2 g_N / r)(1 + g / a0) at
  10, 30, 100 kpc to 1e-10 relative. KA3 with m_2 = 0 the N5 operator has no growing mode (largest growth rate
  squared <= 1e-12 of the largest W2). KA4 a constant-coefficient periodic test of the N5 discretisation reproduces
  rate^2 = W2 (l_2 k^2 / Nbar - 1) at the grid's wavenumbers to 1e-8 relative.
- MUTATE (separate outputs): (a) m_2 = 0 must give no growth anywhere in N4; (b) the sign of m_2 reversed must give
  no growth in N4 for the same radii and wavelengths; (c) the flux term dropped from N1's charge law must leave a
  nonzero residual.
- Beside, not gates: (i) the wavenumber above which modes on the mean oscillate at z 0, 0.5, 2 (section 1(a) with
  the mean's Nbar and Sbar = -K Nbar / m); (ii) a flat key m = m_0 + m_4 theta_e^4 / 24 matched to the same floor:
  the background divergence theta_c at which l_2 = m''(theta_c) Sbar^2 / (2K) gives 10 e-folds per Gyr at 1 kpc
  wavelength at r = 10 and 30 kpc (6e10 Msun), compared with H0; (iii) CTS1's growth gates for the history
  mu(z) = sqrt(m(3 H(z))): run CTS1's own harness read-only if it imports cleanly, otherwise "not graded".
- One thread, nice -n 15; deterministic; wall time printed.

## 4. Gates and words (per footing)

- G-INST(mass): at r = 10 and 30 kpc, wavelength 1 kpc, the N4 rate gives more than 10 e-folds in 1 Gyr.
- G-HAD: in N5 the largest growth rate at 2n points is 1.6 to 2.4 times that at n points, for both doublings.
- **LAYOUT UNSTABLE, RATE GROWS WITH k** if G-INST passes for all three masses and G-HAD passes.
  **LAYOUT STABLE (linear)** if N4 shows no growth at any listed wavelength, radius and mass. Otherwise the rows are
  reported with no word.
- Lean: **THETA KEY EQUATIONS PROVED** if L1 to L5 build on standard axioms, 0 sorryAx, and the twins fail as
  planted (**PROVED EXCEPT L2** if L2 is not closed).
- Lane word: **CLASS CLOSED (smooth theta-keyed stiffness, stiffer at rest)** if LAYOUT UNSTABLE on both footings,
  L3 and L5 are proved, and the charge law is established (Lean L2, or sympy with the Lean gap stated);
  **OPEN (linear)** if LAYOUT STABLE; **NOT EVALUABLE** if a known answer fails.

## 5. Limits fixed in advance

- Linear analysis about a static held zone, short waves, stiff limit, Newtonian weak field. No covariant
  (unitary-gauge) health analysis; no nonlinear evolution; the mean's perturbations are not graded.
- The closed class would be: m smooth, m'(0) = 0 (forced by L3 for static zones), m''(0) > 0 (stiffer at rest than
  in motion, which is what the key is for). Keys flat to second order at rest and non-smooth keys are outside it;
  beside row (ii) says how much background motion a flat key tolerates, and is not a gate.
- The 1+1 equations are Lean statements; the spherical forms are reductions (as in SHL1).
- A stable result would not make the key a member: m_0 and m_2 stay fitted and no data row is graded here.
- G11a stays FAILS; rule 6 stays an input; the card is unchanged.

## 6. Disclosed before freezing

- The lead derived section 1 by hand before freezing, including the sign: with m''(0) > 0 the cold energy
  K rho^2 / (2 m) is lowered by a divergence of the clock's flow, so the clock's effective inertia Nbar - l_2 k^2 turns
  negative above k*; on a uniform background that gives bounded oscillation, on the law's layout it gives growth.
- The lead's hand estimate (not a result): 6e10 Msun, canonical, r = 30 kpc: k* of order a few per Mpc, and of
  order 1e4 e-folds per Gyr at 1 kpc wavelength. The lead expects LAYOUT UNSTABLE.
- Read before freezing: DJN1_A1.lean (the charge law for m(theta)), TCN1 RESULT.md, CFG944 README (Theorem G),
  SLR1 census_A.md:174-184, and SHL1's Lean result.
