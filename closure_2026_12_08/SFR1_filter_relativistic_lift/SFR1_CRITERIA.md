# SFR1 frozen criteria: the relativistic lift of SFA1's filter action into C5 (khronon-QUMOND)

Frozen 2026-12-08, committed alone, before any script, derivation or number of this lane.
kappa = 1/2, 5.41 and ell are FITTED. Footings never pooled (canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2).
Information only: adopts nothing, changes no gate word. No particle is used; cold dark energy is a gravitating field.

**Not blind.** The author has read SFA1's criteria and stage 1 (local 9a7835ffd0, 6e78d34af9), SFA1's RESULT headline as
relayed by the coordinating session (origin 447d7c8bc8: GA meets every line on canonical at ell 6.49 kAU; GA alt no
window, nearest 7.50 kAU; Y1 no window on either footing), GMA1 (criteria and RESULT, code), TWA1 (criteria, RESULT,
d6), the CLOSURE_SHEET rows G4, G5, G8, G9 and the 2026-12-04 G8 package. SFA1's directory is read only.

## 1. The question

Carl's words: "keep all lanes cranking, find the healthy action". SFA1 writes the law, nu = 1/2 + sqrt(1/4 + 1/y), as a
non-relativistic action that reads a low-pass-filtered potential, Phi = phi_N + F Phi_ph[F phi_N] (SFA1 calls the
filter K; here it is **F**, because GMA1 uses K for the coupling and for the key). Put F into C5 (TWA1 / GMA1):

    S = ∫ sqrt(-g) { [R - 2 Lambda + 2 mu_K^2 (Q-1)^2]/(4K) + (1/2K) [ |A - D chi|^2 + W_Q(|D F chi|) ] } + S_matter,
    W_Q(g) = a0^2 Q(g^2/a0^2) - g^2,  Q'(z) = nu(sqrt z),  F = f(-ell^2 D^2),  D^2 the khronon leaves' Laplacian.

No screen function S appears. Is it healthy, and what are G4, G5, G9?

**Members (F^(k) = f(k^2 ell^2)):** GA exp(-k^2 ell^2/2) (primary, per SFA1's result); Y1 1/(1 + k^2 ell^2); the p-fold
local kernels P2, P4: (1 + k^2 ell^2/p)^-p (p auxiliary fields u_1..u_p, (1 - (ell^2/p) D^2) u_{j} = u_{j-1}, u_0 = chi,
F chi = u_p), local approximants of GA.

**Health points:** ell = 6.49 kAU canonical, 7.50 kAU alt (SFA1's GA points), every member at those ell.

## 2. Derivations (sympy plus operator identities; script `sfr1_derive.py`)

- **D1 placement.** (a) F in W only: the static NR limit is SFA1's equation, Laplacian(Phi - chi) = F div[(nu - 1) grad F chi],
  chi = phi_N (sympy on the linearised Fourier form, Phi = phi_N + F m F phi_N). (b) F also in the mixing term:
  then psi = F chi is a field redefinition and the static limit is the UNFILTERED law (checked). So the filter sits in W
  only; the mixing |grad(dPhi - xi-dot - dchi)|^2 is unfiltered.
- **D2 kinetic form.** GMA1's L2 with H -> H_F, H_F[a] = H0[F a], H0 the unscreened QUMOND second variation at the
  filtered background psi = F phi_N. Eliminating dPhi, dchi (mu_K = 0) gives kinetic = F H0 F (frozen Fourier: k^2 w F^2;
  random-matrix identity with indefinite H0 to 1e-12; Sylvester: inertia(F H0 F) = inertia(H0) for nonsingular F).
  General mu: GMA1's formula with w -> w F^2.
- **D3 no new degree of freedom, no Ostrogradsky.** sympy: the Laplace-Beltrami operator of a time-dependent 3-metric
  gamma_ij(t, x) acting on u contains no d/dt; Y1 / Pp: the Lagrangian with u_j and multipliers has zero velocity Hessian
  in (chi, u_j, lambda_j, Phi); GA: F = exp(ell^2 D^2/2) is an entire function of D^2 alone (power series of a
  time-derivative-free operator), so it carries no time derivative; F^ > 0 for GA, Y1, Pp (no zero, so F nonsingular).
- **D4 high-k pencil.** Frozen coefficients: omega^2 = rho~ k^2 / c_F(k), c_F = k^2 w F^2 (mu_K = 0). Where rho~ < 0
  the rate grows without bound as F -> 0 (k^2 (k ell)^2 Y1, exp(k^2 ell^2/2) GA); unfiltered it is bounded by
  sqrt(|rho~|/w). With mu_K at P9 (1e9 per Mpc): c_F -> mu^2 at large k, the rate still grows as k.

## 3. Numbers (script `sfr1_modes.py`, `nice -n 15`, one process, under 3 GB)

**B1, isolated 1 Msun (the task's background).** psi = F phi_N (enclosed fraction m_F as SFA1: GA erf form, Y1
1 - e^-t (1 + t); Pp by numerical Hankel transform). Uniform grid r in [0.02 ell, 40 ell], N = 1200 (and 600 for
convergence). Variable g = r f, radial operator T_l = d^2/dr^2 - l(l+1)/r^2 (Dirichlet), F_l = f(-ell^2 T_l) by
eigendecomposition. H0, L, V assembled with GMA1's own `coeff_matrices`, `fd_mats`, `assemble` (S = 1). Outer node
Dirichlet. rho~ = F rho_ph(psi), spherical convolution with the member's kernel (GA, Y1 closed shell forms; Pp by
quadrature). Per (footing, member, l = 0-3):
- R_T = H_F[f_T]/L[f_T], f_T Gaussian at r = ell, sigma 0.05 ell (fixed);
- n_neg and b_min of (H_F, L), and of (H0, L);
- n_neg of (V, L); min rho~ / max rho~; omega^2_min of (V, H_F) where H_F is well conditioned (Y1), else the
  Sylvester statement (H_F > 0 and V >= 0 imply omega^2 >= 0).

**B2, the Sun in the Galaxy (and a binary).** 1 Msun in a uniform field g_e = 2.32e-10 (Sun) and 1.9e-10 (binaries),
each member at the footing's ell. rho~ = F div[(nu - 1) grad psi], psi = F phi_N + g_e z, by 3D FFT on a cube of side
16 ell, N = 128 (96 for convergence), the constant flux removed before the transform. Reported: min rho~ on the shell
r in [ell, 4 ell] and its sign, the negative volume fraction there; the WKB growth rate at k ell = 1, 10, 100 for
mu_K = 0 and P9, with w = the larger response eigenvalue there (the slowest growth); the unfiltered bounded rate.

## 4. Rows and words

**G8 health** (the record's H1-H3, ARA2 rows; package 2026-12-04):
- G8a (DOF): D3.
- H1 (ghost): any negative eigenvalue of the khronon kinetic form (B1 numbers, B2 symbol k^2 w F^2).
- H2 (gradient stability): growth with a rate that is UNBOUNDED in k on B1 or B2. A bounded rate of dynamical order
  (the unfiltered theory's class) is printed beside and does not decide, as the record's D2 leaves clumping out.
- H3 (causality): carried from the record (criterion B PASSES, criterion A FAILS printed beside); not re-derived.
- Words, per footing (all members listed; the word is per member): **GHOST** (H1 fails; takes precedence) /
  **UNSTABLE** (H2 fails; added to the briefed words because GMA1 has it) / **HEALTHY** / **NOT EVALUABLE** (a control
  fails, or B2's sign differs between N 96 and 128).

**G4 (c_T = c), by derivation and scaling.** F and W live in the chi sector; with TT h (d_i h_ij = 0, trace 0) the
leaf Laplacian's first variation is -h_ij d_i d_j. Every new TT term is of the form (h x background)^2 with at most
F-suppressed derivatives, so no k^2 h^2 term: |c_T - 1| <= 2 max(W'', W'/g) g^2 / (c^4 k^2) + T^2/(c^4 k^4), at
LIGO's k (f = 100 Hz), g <= 1e-8 m/s^2, T <= 1e-20 s^-2 (generous). Line 7e-16. **PASSES / FAILS / NOT EVALUABLE.**

**G5 (slip), by scaling.** The chi sector's anisotropic stress is O(g^2) in the action's units (the filter's metric
variation adds a factor of order (ell/r)^2 <= 1 where it matters), so |Phi - Psi|/Phi <= C g r / c^2 with C = 10
(generous), evaluated at the largest GM/(c^2 r) of a lensing or Cassini test the filter touches (r >= 1 AU, Sun).
Line: Cassini's 2.3e-5 on gamma - 1. **PASSES / FAILS / NOT EVALUABLE.**

**G9 (alpha1, alpha2), by scaling.** In the NR limit a spatial convolution at fixed khronon time commutes with Galilean
boosts, so frame dependence enters at 1PN only, through the leaf tilt: the filter's argument becomes
k^2 - (w.k)^2/c^2. The anisotropic part of the planets' extra acceleration is at most C (w/c)^2 a_ph(planet), C = 10,
w = 370 km/s (CMB frame), a_ph the filtered phantom acceleration at Earth from B1's psi (radial isolated value; SFA1's
in-field numbers are not used). alpha_equiv = that over (w/c)^2 g_N(1 AU) (the record's C8 convention).
C5's own structure is carried (TWA1: |A - D chi|^2 vanishes on the slaved chi). Lines alpha1 < 1e-4, alpha2 < 4e-7.
**PASSES / FAILS / NOT EVALUABLE.**

## 5. Controls (a failed control makes the affected word NOT EVALUABLE)

- **KI (F -> identity reproduces GMA1's K1):** GMA1's own `build('canonical', 0.1, 0, 100, 'K1')` and
  `trial_quotient` (GMA1's file imported read only; nothing written there) equal GMA1's stored part to 1e-10; and on
  SFR1's grid with F = 1, R_T equals w at r = ell (radial) to 2 %.
- **KC (congruence):** n_neg(H_F, L) = n_neg(H0, L) in every B1 cell.
- **KG (planted negative filter -> ghost):** F^ = 1 - 2 exp(-(k ell - 3)^2) (negative for |k ell - 3| < 0.83).
  Note stated now: in the double-filter form F H0 F a negative F^ CANNOT make a ghost (F^2 >= 0; Sylvester), so the
  planted ghost is the single-filter form (F H0 + H0 F)/2; it must show n_neg >= 1. The double form with the same F^
  must show n_neg = 0 (information on what the congruence needs: F^ != 0, not F^ > 0).
- **KL (B2 linear tail):** at r = 4 ell, theta = 90 deg, rho~ equals the linear EFE value lambda GM (1 - 3 cos^2)/r^3
  (lambda = y nu'(y) at g_e) to 15 %.
- **KN (B1 convergence):** N 600 -> 1200 changes R_T by < 1 %.
- **MUTATE:** the filter dropped from the kinetic form only (H_F -> H0, background still filtered). B2's rate is then
  bounded; the G8 word must change if it was UNSTABLE.
- **Lean:** `SFR1.lean` certifies the word logic on integer-scaled printed numbers, exit 0; `SFR1_MUTATE.lean` (one
  sign flipped) exits 1.

## 6. By-hand expectations (before any number)

- D1-D3 as stated; kinetic form = F H0 F, congruent to H0 > 0: **no ghost**, every member, both footings (B1, B2).
- B1: phantom density of the smoothed isolated mass is >= 0 (deep MOND inside ell: m_F (nu - 1) ~ t sqrt(m_F) rises),
  so rho~ >= 0, V >= 0: no growth. B1 alone would read HEALTHY.
- B2: in the linear external-field regime rho~ = lambda d_zz phi_N F^2-smoothed, lambda ~ -0.25 (Sun, canonical), so
  rho~ < 0 in the equatorial band (theta > 54.7 deg), |rho~| ~ 1e-26 s^-2 at 10 kAU. Unfiltered (C5 at S = 1) this
  is a bounded growth of about 0.1-0.2 Myr at 10 kAU (dynamical class; information, and new to the record as far as the
  author knows). Filtered, the kinetic form loses F^2 at high k while V does not, so the rate is unbounded:
  **G8 expected UNSTABLE for every member on both footings** (GA worst), with mu_K at P9 still unbounded (rate ~ k).
  That is: congruence holds for H alone but not for the pencil (V, H); the expectation in the briefing ("health
  inherited") is expected to fail at H2, not at H1.
- G4 PASSES (bound ~1e-38); G5 PASSES (~1e-7 at 1 AU); G9 PASSES (alpha_equiv ~1e-11 or less).
- MUTATE: the word changes UNSTABLE -> HEALTHY (bounded beside).

## 7. Limits stated now

- NR weak field as GMA1 (Phi/c^2 terms dropped); mu_K = 0 primary; linear modes only; B2 is WKB on a computed sign map,
  not a global mode solve.
- G4, G5, G9 are graded by scaling with stated generous constants, not by a full PPN derivation of the filter.
- H3 is carried, not re-derived. The Pp members are approximants; P -> infinity is GA.
