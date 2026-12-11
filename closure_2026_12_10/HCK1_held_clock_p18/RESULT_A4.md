# HCK1 A4 RESULT: P18M H3 (junction, the Q < 1 sound speed, the reader layer)

Criteria `FROZEN_CRITERIA_A4.md` (committed alone, origin e9500a26b7). Carl's decision (2026-12-11). Information only:
adopts nothing, changes no gate word, applies no spine patch. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## Verdict

**H3 ILL-POSED (the clock gradient mode on exterior states with Q < 1).**
- The record's stationary relation b Pi = -mu Q (Q - 1) (b > 0) gives Pi > 0 wherever Q < 1. There the
  gamma_L F term is active.
- The F term caps the J regularisation at 1/gamma_L, so the growth rate rises in proportion to k:
  s^2/k^2 -> 2 Q a gamma (1 - Q)/(1 + 2 Q^2 a gamma).
- No record bound excludes Q < 1 outside the screen.

Beside, scoped: **WELL-POSED (linear, frozen coefficients, background switch) on the sector Q >= 1**, where the record
relation gives Pi < 0. Bulk growth there is bounded; the junction's Kreiss-Lopatinskii condition holds with a bounded
shift; the W_g reader enters only as a background switch.

| Item | Answer |
|---|---|
| 1. Junction | **KL HOLDS**: no interface mode whose growth rises with frequency (192 frozen states). Glancing as in GR |
| 2. c_s^2 = 1 - 1/Q | **Q >= 1 NOT SHOWN**, and **J DOES NOT ABSORB** where Q < 1. J absorbs only where Pi < 0 |
| 3. Reader layer | **Not second order.** The reader must be a background switch; its cost is Q = 1 on Sigma (Bianchi) |

## Model (as frozen)

- Exterior fields:
  - phi = delta tau;
  - dP = (u_x, u_y);
  - h, a scalar proxy for the lapse, with the Einstein proxy on both sides.
- Quadratic Lagrangian, derived in sympy:
  - K(Q) = a(Q - 1)^2, giving a phi_t^2 - a(1 - 1/Q0)|grad phi|^2 plus h terms;
  - dP.dA with dA = -grad psi, psi = phi_t/Q0 + h/2;
  - the W Hessian (H_l, H_t);
  - -(gamma theta/2) dPi^2 with dPi = div dP + P0 d_x psi - A0 u_x.
- Frozen dimensionless grid: 64 parameter points x theta x m_L. Lower-order terms dropped as listed (A4-D5).

## 1. Junction (Kreiss-Lopatinskii)

- Interior (x < 0) is the GR proxy; the exterior is the full system.
- Junction data, all variational, from the switch:
  - B1: h continuous.
  - B2: the h-flux jump, Israel including the P-sector's dependence on dh through A, plus a layer term ell = -m_L psi^2/2.
  - B3: the clock's natural condition.
  - B4: where theta = 1, the natural condition gamma dPi = 0.
- Counts match: 2 decaying modes + 1 interior for 3 conditions (theta = 0); 3 + 1 for 4 (theta = 1). The exterior det
  M has degree 6 in lambda and degree 4 in s.
- Lopatinskii determinant: built on the stable subspace E^s from the linearised pencil (ordered QZ; A4-D2), rows
  normalised. Scan over Re s/eta in [0.05, 1] and Im s/eta in [-1.5, 1.5], with a confined minimiser, at
  eta = 10, 100 and 1000:

| eta | states with a zero | smallest min abs(Delta)/median |
|---|---|---|
| 10 | 48 of 192, all at real s = 0.53-0.70 (absolute) | 2.6e-14 |
| 100 | 0 | 3.2e-2 |
| 1000 | 0 | 4.4e-2 |

- The only roots are bounded interface modes, of the same size as the bounded bulk (Jeans-type) growth (0.56-1.37 at
  Q0 = 1.25, theta = 0). None scales with frequency, so **KL HOLDS** with a shift s0 of about 0.7 in grid units.
- The m_L layer term moves nothing at high frequency.
- 32 grid points of 59,904 had a decaying-root count off by one. They are all at small eta inside the bounded-growth
  zone, where a bulk root sits on the imaginary lambda axis, and were skipped.
- Glancing (Re s = 0): the pure-GR transparent interface has Delta_GR = -2 mu, mu = sqrt(s^2 + eta^2) (Lean
  `N6_value`, `N6_transparent`). It vanishes only at mu = 0, as for any second-order transmission problem. The switch
  adds no glancing zero of its own in the scan.
- Principal factorisation: the leading term of det M (theta = 0) is
  H_t k^2 s^2 sigma_E (k^2 + s^2)/(8 K Q0^2). This is the clock's J part times the metric's d'Alembertian: the J mixing
  of phi and h cancels at principal order, because J sees only psi.

## 2. c_s^2 = 1 - 1/Q: which alternative holds

- **Symbol** (1+1, P0 = A0 = 0, exact in sympy):
  - theta = 0 (Pi < 0): s^2 = 2 H_l Q a k^2 (1 - Q)/(2 H_l Q^2 a + k^2). Bounded by 2 H_l Q a (1 - Q) (A3's result;
    Lean `N4_bounded`).
  - theta = 1 (Pi > 0): s^2 = 2 Q a k^2 (H_l + gamma k^2)(1 - Q)/(2 H_l Q^2 a + 2 Q^2 a gamma k^2 + k^2). So
    s^2/k^2 -> 2 Q a gamma (1 - Q)/(1 + 2 Q^2 a gamma).
  - Why: Sherman-Morrison (checked in sympy) gives k.(H + gamma k k)^-1 k = q/(1 + gamma q) < 1/gamma (Lean `N2_cap`).
    The J coefficient that made A3's growth bounded is capped, and the Q < 1 mode grows like k (Lean `N3_lower`,
    `N3_unbounded`).
- **Grid** (frozen classes):

| State | Class | Growth at k = 1e4 |
|---|---|---|
| Q0 = 0.8, theta = 1 (record branch) | UNBOUNDED, all 32 points | G/k = 0.246-1.00. The P0 = 0 rows equal the formula exactly; P0 != 0 rows are faster (one state G/k = 1.00) |
| Q0 = 0.8, theta = 0 (off the record branch) | BOUNDED | |
| Q0 = 1.25, theta = 0 (record branch) | BOUNDED | Jeans-type, at most 1.37 in grid units |
| Q0 = 1.25, theta = 1 (off the record branch) | BOUNDED, hyperbolic | |

- **Does Q >= 1 hold wherever K(Q) is active? NOT SHOWN.**
  - (a) FRW gives Qbar > 1 for I0 > 0 (Lean `N5_frw`). Today Qbar - 1 = (3/2) Omega_c (H0/c)^2/mu_K^2 is 2.0e-8 /
    3.4e-8 on the CTS1 branch (canonical / alt) and 2.5e-22 on the constant branch.
  - (b) The record's conserved comoving charge is D + Pi, not D. Continuity keeps the sign of D + Pi, not of Q - 1.
  - (c) The record relation ties Pi > 0 to Q < 1 (Lean `N1_Qlt1_Pi_pos`, `N1_Qgt1_Pi_neg`).
  - No record bound excludes Q < 1 outside the screen. The record's own evolution solver accepts Q < 1.
  - (d) Beside, not graded: the static weak-field estimate Q - 1 = (Qbar - 1) - Phi/c^2 in a void with
    Phi/c^2 = +1e-5 gives Q - 1 = -1.0e-5 on every branch and footing.
- **J does not absorb the Q < 1 mode.** It absorbs it only off the record branch (Q < 1 with Pi < 0). On the record
  branch Q < 1 comes with Pi > 0, where gamma_L caps J.
- Beside (e), physical size for a void with 1 - Q = 1e-5, using the record's normalisation a gamma_L = (mu_K L*)^2/4:

| Branch | c_eff/c (canonical / alt) | e-fold at wavelength 1 km | e-fold at wavelength L* |
|---|---|---|---|
| constant | 3.2e-3 / 3.2e-3 | 1.7e-4 s | 3.6e3 / 3.8e3 yr |
| CTS1 | 4.9e-8 / 3.9e-8 | 11 / 14 s | 2.3e8 / 3.0e8 yr |

  The growth keeps rising toward shorter wavelengths, down to whatever cutoff the theory has.

## 3. The W_g reader layer

- **The reader uses the third metric derivative.** For a static metric with general f(r): Kr = f''^2 + 4f'^2/r^2 +
  4(1 - f)^2/r^4 and J = f (Kr'/Kr)^2. This gives d r_g/d f''' = r^4 (2M - r)/(36 M) at Schwarzschild, which is nonzero
  outside the horizon (sympy; Lean `N7_reader_third` for the product).
- **So a dynamical switch is not second order.** In (1 - sigma(Psi[g])) f(Q), the metric variation reaches order six
  wherever sigma' f != 0. For a step that is on Sigma, unless f = L_K = 0 there.
- **The reader must be a background (non-dynamical) switch.** That costs:
  - **Prior geometry.** Sigma is not varied, so A2's J0 diffeomorphism argument no longer applies.
  - **The Bianchi identity.** With no surface stress, Einstein's equations need [T_nn] = 0 across Sigma. The clock's
    normal stress is its pressure p_K = f = a(Q - 1)^2, which equals A2's L_K; inside, K(Q) + mirror = 0. So Q = 1 is
    needed on Sigma (Lean `N8_pressure_zero_iff`; energy density a(Q^2 - 1), `N8_energy`).
  - Around an isolated mass at L*, Q - 1 = GM/(c^2 L*) != 0, so the background switch is inconsistent at Sigma unless
    a surface stress is added back. That stress is what the dynamical, higher-derivative layer supplies.
  - The switch does not follow a moving or growing source by itself.

## Lean and checks

- `HCK1_A4.lean`: 12 theorems (N1 x2, N2, N3 x2, N4, N5, N6 x2, N7, N8 x2). Exit 0; axioms {propext,
  Classical.choice, Quot.sound} on all 12; 0 sorry. Maximum RSS 5.80 GB (mapped oleans; footprint 0.14 GB).
- MUTATE twin `HCK1_A4_MUTATE.lean`: exit 1, 3 errors:
  - M1, the capped J claimed to bound the growth;
  - M2, Q < 1 claimed to give Pi < 0;
  - M3, the transparent determinant claimed to be zero at mu = 1.
- sympy MUTATE (record relation sign flipped, so Q < 1 sits on theta = 0): J ABSORBS, word WELL-POSED. The word
  moves, so it bites.
- sympy: 26 s, about 120 MB.
- Departures A4-D1 to A4-D6.

## Limits

- Linear, frozen coefficients, with a scalar lapse proxy. No nonlinear estimate.
- The ILL-POSED word is a statement about the theory's exterior states that the record allows. Whether nature reaches
  Q < 1 (voids, by the beside estimate) is not graded.
- Consistency or inconsistency of a candidate says nothing about nature by itself.

Files:
- `hck1_a4.py` / `.out` / `.json`
- `hck1_a4_MUTATE.out` / `.json`
- `HCK1_A4.lean`, `HCK1_A4_MUTATE.lean`
- `hck1_a4_lean.out`, `hck1_a4_mutate_lean.out`
- `HCK1_A4_S12D_PATCH.md` (not applied)
