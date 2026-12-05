# G9H1 FROZEN CRITERIA: the strong-field hypothesis h1 under gate G9 (neutron-star sensitivity, alpha-hat1 / alpha-hat2)

Committed alone, before any script or number of this lane. Changes go in `DEPARTURES.md` (append-only, each entry
committed alone before it is used). kappa = 1/2 and 5.41 are FITTED. Footings (canonical a0 = 9.3603e-11, alt
1.1312e-10 m/s^2) are never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never
a particle. **Information only: this lane changes no gate word, edits no file outside its folder and adopts nothing.**

Lane id checked free: `ls closure_2026_12_05 | grep -i g9h` and `git log --all --oneline | grep -i G9H1` both empty.

## Sources (read only)

- G9P1 = `closure_2026_12_04/G9P1_preferred_frame_gate_hypotheses/` (RESULT.md, FROZEN_CRITERIA.md, g9p1_direct.py,
  G9P1.lean, WEB_LOOKUP.md). Its moving-source solution: P = 0, X = Phi - chi-dot = 0 (i.e. Q - 1 = 0 at linear
  order), the khronon falls freely, the metric is GR's.
- RTS1 = `closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md` (action, E1-E5,
  stress tensors T^Q, T^W, T^P, constants).
- **Notation.** G9P1's "beta = 0" is the C1 term beta theta^2 switched off; in RTS1's action there is no theta^2 term at
  all, so G9P1's setting is RTS1's action as written (with the Pi^6 blend F, gamma_L = K L*^2 / 2, mu_K free, the
  multiplier lambda, Lambda = 0 here).
- Bounds (PROVISIONAL, as G9P1 read them; no new web read): alpha-hat1 in (-3.5e-5, 3.3e-5) (95 %);
  |alpha-hat2| < 1.6e-9 (95 %); weak-field |alpha2| < 2.4e-7 (4.8e-7 under the Nordtvedt-normalisation reading);
  LLR alpha1 in (-2.5e-4, 1.1e-4) (95 %).

## Two branches of the moving star (named before computing)

- **Branch G (free-falling clock).** P = 0, lambda = 0, unit clock rate Q = 1 (so the slices are geodesic, A = 0).
  This is the nonlinear completion of G9P1's linear moving solution.
- **Branch H (standing clock).** The clock at rest in the star's region, tau = t at v = 0, with the screened static
  hedgehog P != 0 (the record's Solar-System picture, "Cassini hedgehog").

## What is computed (in this order)

**I. Exact identity (sympy, `g9h1_identity.py`).**
- I1: W(0) = W'(0) = 0; F(0) = F'(0) = 0 for the Pi^6 blend (and for the raw quadratic stiffness).
- I2: every first derivative of the extra Lagrangian
  L_x = 2 mu_K^2 (Q - 1)^2 / (4K) + P.A - W(K|P|) - gamma_L F(Pi) + lambda n.P
  with respect to its arguments (P, A, Q, Pi, lambda, n) vanishes at P = 0, Q = 1, lambda = 0, A = 0.
- I3: RTS1's T^Q, T^W, T^P, E1, E2 and E3 evaluated at that point are identically 0 (symbolic components).
- I4: Q = 1 implies A = 0 on a curved static spherical metric with free nu(r), lambda(r): for the unit-rate khronon
  tau = t + S(r), S'^2 = e^lambda (e^-nu - 1), sympy computes Q - 1 and a_m = u^n nabla_n u_m from the covariant
  definitions; both must be exactly 0.
- Consequence to be stated if I1-I4 pass: in branch G every solution is GR + matter with an inert khronon, at every
  compactness and every v, for one star or a binary; so sigma = 0 and alpha-hat1 = alpha-hat2 = 0 exactly, provided a
  unit-rate khronon exists globally with the boundary conditions (khronon frame at rest at infinity, Q -> 1).
- Twin TI: add a planted beta theta^2 / (4K) term; its variation on the I4 khronon (theta != 0) must be non-zero.

**II. Numerical star (`g9h1_star.py`).**
- TOV star, polytrope p = K_p rho_0^Gamma, Gamma = 2 and Gamma = 3, units fixed by M = 1.4 Msun; target compactness
  C = GM / (R c^2) = 0.10, 0.15, 0.20, 0.25. A target above the stable-branch maximum of an EOS is reported as
  unreachable for that EOS (not replaced). Regular centre; the interior nu is shifted by a constant to match the
  exterior Schwarzschild at the surface.
- **KA1 (GR / branch G):** the moving star in GR is the boosted static star. On the matched numerical TOV metric, the
  khronon is built two ways: (a) the radial unit-rate khronon of I4 on the numerical metric; (b) ray tracing of timelike
  geodesics with asymptotic speed w through the star (energy E = 1/sqrt(1 - w^2)), w = 369 km/s and w = 0.01 c,
  0.05 c. On both, Q - 1 and |A| (finite differences / along the rays) and hence every extra stress must be zero to
  round-off/integration tolerance: max |Q - 1| and max |A| R / C below 1e-8 (relative). sigma = 0.
- **Twin TS (must be caught by KA1):** a planted sign error in the surface matching of nu (interior shift with the
  wrong sign). KA1's residuals must then exceed 1e-3.
- **Fold:** from the ray trace, the smallest radius at which neighbouring rays cross (axial caustic or meridional
  Jacobian zero), in units of R, per compactness and w. This decides whether the single-stream khronon exists.
- **KA3:** convergence: TOV mass and radius, KA1 residuals and the fold radius at two radial resolutions (N and 2N) and
  two outer radii (100 R and 1000 R): relative change of M, R below 1e-6, of the fold radius below 5 %.

**III. Known answer KA2 (khronometric, small coupling; `g9h1_ka2.py`, sympy).**
- The sensitivity read-off used: in the star's rest frame the GR metric is static and w-independent; to first order in
  the couplings the w-dependence of the stationary Lagrangian is L(w) = Int sqrt(-g) L_khr d^3x evaluated at the
  khronon's extremum, and L = -m(gamma) gives sigma = -d ln m / d ln gamma = 2 C2 / m, with L = ... + C2 w^2.
- Theory: (1/4K)[-lam theta^2 + alp a.a] on the weak-field static metric (Phi = Psi, first order in Phi), the khronon
  tau = t + w z + eps (psi0 + w psi1 + w^2 psi2), expanded to O(eps^2 w^2), extremised mode by mode in Fourier space.
- Known leading behaviour, quoted as GENERAL KNOWLEDGE, UNVERIFIED HERE (Foster 2007 for Einstein-aether; Yagi, Blas,
  Barausse, Yunes 2014 for khronometric): sigma = (alpha1 - 2 alpha2 / 3) Omega / m + O(C^2), Omega the Newtonian
  binding energy, with (G9P1 KA1) alpha1 = -4 alp, alpha2 = alp (alp (1 + 2 lam) - lam) / (lam (2 - alp)), i.e.
  alpha2 = (alp / 2)(alp / lam - 1) to first order in the couplings at fixed alp / lam.
- **Graded (scaling):** KA2 PASSES if the computed sigma is (i) proportional to Omega / m (hence to C at fixed EOS),
  (ii) linear in the coupling scale at fixed alp / lam, and (iii) of the form c (alpha1 - 2 alpha2 / 3) Omega / m as a
  function of alp / lam (the ratio of the alp / lam coefficient to the constant term equal to the quoted one). The
  overall constant c is information (c = 1 would match the quoted prefactor).
- **Twin TK (planted weak-field alpha1 != 0):** the same code with alp != 0 must return sigma != 0 with
  |sigma| of order |alpha1| C; with alp = lam = 0 (GR) it must return 0 exactly.
- If KA2 FAILS it is reported first. The read-off machinery is then unvalidated; the branch-G result does not use it
  (it rests on I1-I4, KA1, KA3 and the twins: the whole binary metric is GR's), so the h1 word below is not changed by
  KA2, but carries "(sensitivity read-off unvalidated)".

**IV. Sector sizes at a neutron star (numbers, both footings, each compactness):**
a0 / g_surface, a0 R / c^2, (R / L*)^2 with L* = 25 pc, the screened hedgehog acceleration G M / L*^2 against a0 and
g, the P-sector stress fraction in branch H ~ (G M / L*^2) R / c^2, (mu_K R)^2 and (mu_K a_b)^2 at the binary
separation a_b = 1.7e9 m (PSR J1738+0333), Pi / b at the surface, and the background cold-charge density ratio. In
branch G each sector is stated exactly zero (from I). In branch H the static radial screened-hedgehog equation is solved
numerically once on the TOV background (Gamma = 2, C = 0.15, both footings) and compared with the scaling estimate
(agreement to a factor 2 required for the estimate to be quoted). Branch H's first-order-in-v solution is not
attempted unless time allows; its obstacle is stated.

## The word for h1 (frozen)

- **REMOVED:** branch G holds (I1-I4 PASS, KA1 PASS, KA3 PASS, twins TI, TS bite), alpha-hat1 = alpha-hat2 = 0 lies
  inside (-3.5e-5, 3.3e-5) and below 1.6e-9 on each footing, AND the ray trace shows the unit-rate khronon single-
  stream (no fold anywhere, inside the star or within the binary's orbit), AND no branch choice is needed (branch H shown absent or equivalent). Margins: the distance from 0 to
  the nearer edge, 3.3e-5 and 1.6e-9.
- **REMOVED IN A STATED SETTING:** branch G holds as above, but either a fold exists within the binary's region (then
  the setting includes the kink hypothesis: the khronon carried as the unit-rate Hamilton-Jacobi solution with kinks,
  P = 0 across them, a jump condition the action does not fix, RTS1 limit 6) or branch H is not excluded (then the
  setting names branch G as chosen). The setting lists EOS, compactness range, sectors kept (all: law, screen, mu_K,
  multiplier; Lambda = 0; no background cold charge).
- **STANDS AS ASSUMED:** any of I1-I4, KA1, KA3 fails or a twin does not bite; the exact obstacle is stated.
- A computed alpha-hat outside a bound would be reported first, as plainly.
- Footings: the word is given per footing. Branch G's values contain neither a0 nor L*; the word is expected to be
  footing-independent, and that is stated only if the computed values show it.

## Lean

`G9H1.lean`: exact-rational comparisons of the branch-G values (alpha-hat1 = 0, alpha-hat2 = 0) with the PROVISIONAL
bounds, per footing, plus the branch-H scaling numbers' comparison (if quoted) as rationals bounded above; `G9H1_MUTATE.lean`
with failing twins, one per declaration. Compiled with `cd fable_independent_2026/lean_2026 && lake env lean
../../closure_2026_12_05/G9H1_strong_field_sensitivity/<file>.lean`; that project is never edited (no lake update /
clean); no sorry; `#print axioms` recorded. RESULT states exactly which hypotheses the certificate still carries.

## Compute

One or two processes, `caffeinate -i nice -n 17 python3 -I -B`; `memory_pressure | tail -1` at >= 20 % free before a
heavy step; free disk >= 170 GB (decimal); F/work/ under 1 GB; no network. About 3 hours.

## Commit order

criteria (this file, alone) -> identity + KA scripts and outputs -> graded outputs and twins -> Lean and compile
outputs -> RESULT.md.
