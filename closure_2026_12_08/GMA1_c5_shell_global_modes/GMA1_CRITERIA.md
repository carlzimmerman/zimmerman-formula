# GMA1 frozen criteria: C5's health (G8) from a global linear mode analysis of the transition shell

2026-12-08. Written and committed alone, before any script, derivation or number of this lane.

**Standing terms.** This lane adopts nothing and changes no gate word. kappa = 1/2 and 5.41 are FITTED. Carl's decision
12-08b fixes only the core: nu(y) = 1/2 + sqrt(1/4 + 1/y) and a0 on two footings, canonical 9.3603e-11 and alt
1.1312e-10 m/s^2, never pooled. No particle is used. Light compute: one process, `nice -n 15`, under 3 GB,
checkpointed per (footing, eps, l, resolution) cell and preemptible.

## 1. The question

TWA1 (RESULT origin 14f59ad442, criteria 457b7aad5d) found C5, khronon-QUMOND,

    S_C5 = ∫ sqrt(-g) { [R - 2 Lambda + 2 mu_K^2 (Q-1)^2]/(4K) + (1/2K) [ |A - Dchi|^2 + S(K_chi) W_Q(|Dchi|) ] } + S_matter
    W_Q(g) = a0^2 Q(g^2/a0^2) - g^2,  Q'(z) = nu(sqrt z),  K_chi = c^2 sqrt((2/3) X^TF.X^TF),  X = D D chi / c^2
    S(K) = s((K - T*)/(eps T*)),  s(u) = f(1-u)/(f(1-u) + f(u)),  f(t) = exp(-1/t) (t > 0), 0 otherwise

failing only G8, on two frozen-coefficient readings (G8b literal band -1 < w < 0 of alpha_eff = 2w/(1+w); G8c the S''
lemma) at wavelengths of 2,500 to 6,000 shell widths. Its item 1: if the shell's true spectrum has no growing or
negative-norm mode, C5 passes every row. **This lane replaces the frozen-coefficient reading by a global one.**

## 2. The linear system (derived in the lane, checked by sympy; any change is a departure)

Background: a 1 Msun point mass, static, the screened QUMOND solution, chi = Phi_N = -GM/r, the khronon at rest
(xi-dot = 0). In-band T* from TWR1: 3.65e-26 s^-2 canonical, 2.982e-26 alt. Shell: K = 2GM/r^3 in (T*, (1+eps) T*).

Perturbations (NR weak field, khronon tau = t + xi; terms of relative order Phi/c^2 and (g r/c^2) dropped, with their
size printed):
- A_i = d_i(Phi - xi-dot), Q - 1 = -(Phi - xi-dot) at first order; xi enters the scalar sector only through xi-dot,
  except for the tilt term of the clock's charge: -(1/2) Pi |grad xi|^2 (Clebsch form, from Q's -|grad xi|^2 / 2).
- The clock's charge is Pi = dL/d(xi-dot) = (1/K) Delta(psi - chi); on the background it is the screened phantom
  density, rho~ = K Pi = -(1/2) delta W/delta chi with W = ∫ S W_Q (SI), including the S' double divergence.
- The quadratic Lagrangian, with H[chi] = (1/2) delta^2 W [chi] (SI), is

      L2 = (1/2K) [ -|grad dPhi|^2 + |grad(dPhi - xi-dot - dchi)|^2 + H[dchi] + mu_K^2 (dPhi - xi-dot)^2 ] - (1/2K) rho~ |grad xi|^2 / c^2-units

  dPhi and dchi carry no time derivative (constraints).

**Primary reading: mu_K = 0** (where the static limit is the law, as TWA1's G0a and RTS1 use it). Eliminating dPhi and
dchi exactly (the lane re-derives this; expected result, to be confirmed by sympy and numerically):
- the kinetic form of xi-dot is **K[a] = H[a]**, the second variation of the screened W term itself (with gravity's
  mixing included; TWA1's decoupling-limit alpha_eff = 2w/(1+w) becomes w, as in Blas-Pujolas-Sibiryakov's
  alpha/(2 - alpha));
- the potential form is **V[xi] = ∫ rho~ |grad xi|^2**;
- modes: **V xi = omega^2 H xi** (SI: omega^2 in s^-2).

**Information readings (not words):**
- (I1) decoupling limit (metric held fixed), TWA1's like-for-like: K_dec = L (L + H)^-1 H, L = -Delta. Its negative
  directions are the generalized eigenvalues b of (H, L) in (-1, 0): the global version of TWA1's band. Count printed.
- (I2) mu_K at P9 (1e9 per Mpc): the frozen-Fourier kinetic coefficient with mixing,
  k^2 (k^2 w + mu^2 (1+w)) / (k^2 - mu^2 (1+w)) (sympy), printed with the k of the shell modes against mu. Its k < mu
  sign flip is the dust's Jeans response and appears in the unscreened case too; it is not graded.

## 3. The radial problem

Per l (m = 0 suffices: the background is spherical), dchi = f(r) P_l(cos theta). The second variation is evaluated
exactly in its tensor form, per point:

    d2F = S'' W (dK)^2 + S' W d2K + 2 S' dK dW + S d2W
    dK = (2/3) X^TF.Y^TF / K,   d2K = (2/3) Y^TF.Y^TF / K - dK^2 / K
    dW = W'(g) g-hat.Z,   d2W = W''(g) (g-hat.Z)^2 + (W'(g)/g) (|Z|^2 - (g-hat.Z)^2)

with Y = grad grad dchi and Z = grad dchi in the orthonormal spherical frame, and the theta integral done by
Gauss-Legendre quadrature (exact for the polynomial integrands). This gives H_l = ∫ r^2 dr [f, f', f''] C_l(r)
[f, f', f'']^T and V_l = ∫ r^2 dr rho~ (f'^2 + l(l+1) f^2 / r^2), with the same angular weight.

**Grid and boundaries:**
- Domain r in [r_in, r_out], r_in the shell's inner edge (u = 1, where S = S' = S'' = 0: the screened core adds
  nothing to H or V, so the inner boundary is natural / free), r_out = r_s + 10 shell widths, f(r_out) = 0 (decaying).
- Uniform grid in r, N_w points per shell width, N_w = 100 and 200 (K3 halving); one extra cell at N_w = 400
  (canonical, eps 0.1, l = 0). Second-order finite differences for f', f''. At least 50 points per width everywhere.
- eps in {0.1, 0.3, 1, 3}; l in {0, 1, 2, 3}; footings canonical and alt, never pooled.
- The screened core makes H and V vanish together near u -> 1, a near-singular pencil. A regulator delta L is added to
  H with delta in {1e-6, 1e-8, 1e-10} x (the S = 1 radial stiffness w0 at r_s); a reported number is kept only if it
  moves less than 1 % across delta (otherwise it is printed as regulator-dependent and not used for a word).

## 4. What is reported per (footing, eps, l)

1. **Kinetic sign (negative-norm test), primary:** the Rayleigh quotient R_T = H[f_T] / L[f_T] of a FIXED smooth trial
   function, a Gaussian in r centred at u = 1/4 of the shell (the S'' < 0 half) with sigma = 0.05 shell widths,
   times P_l. R_T < 0 proves a negative-norm direction by min-max, globally (no WKB).
   Also printed: the number of negative generalized eigenvalues of (H, L) and the most negative one, at each N_w.
2. **The lowest omega^2:** over the finite eigenvalues of V xi = omega^2 H xi, the largest growth rate
   Gamma_max = max |Im sqrt(omega^2)| (complex omega^2 included), its growth time 1/Gamma_max, against
   (a) the system's age, 10 Gyr, and (b) the orbital period at r_s for 1 Msun and at 10 kAU.
3. **Boundedness of the energy** E = (1/2K)(H[xi-dot] + V[xi]) on the shell: BOUNDED BELOW iff H >= 0 and V >= 0 on the
   grid's functions; otherwise UNBOUNDED, with how the most negative eigenvalue of (H, L) scales with N_w (k^2 growth
   is the principal-symbol signature).

## 5. Controls (all must pass, or every word of the affected footing reads NOT EVALUABLE)

- **K0 (background):** rho~ from the assembled first variation equals the closed form at S = 1
  (div((nu - 1) grad chi)) to 1e-6 relative, and the S' double divergence carries no net charge outside the shell
  (∫ rho~ over the shell minus the S = 1 Gauss-law charge, |rel| < 1e-3).
- **K1 (unscreened QUMOND, S = 1 everywhere):** R_T > 0 for every l and footing, no negative eigenvalue of (H, L),
  and no growth (Gamma_max = 0 to 1e-6 of the S = 1 frequency sqrt(rho~ / w0)). The known healthy case.
- **K2 (planted ghost):** with S = 1 and a planted term -2 w0 |grad dchi|^2 in a band of width one shell width around
  r_s, R_T at that band is negative and the negative count is >= 1.
- **K3 (grid):** halving the step (N_w 100 -> 200) changes R_T and Gamma_max by < 1 % (the trial quotient is the
  grid-converged ghost number; the negative count is expected to grow with N_w and is not a K3 item).
- **MUTATE:** flip the sign of every S'-proportional term (the S' W_Q term in the second variation and in rho~). The
  word must change; if it does not, RESULT.md says the lane cannot see that sign, and how far R_T and Gamma_max moved.
- **Lean:** `GMA1.lean` certifies the word logic on integer-scaled printed numbers, exit 0; `GMA1_MUTATE.lean` (one
  sign flipped) exits 1.

## 6. Words, per footing (over all eps and l)

- **GHOST**: R_T < 0 for some (eps, l), K3-converged. A negative-norm mode exists. Takes precedence.
- **UNSTABLE** (with the growth time): no ghost, but Gamma_max > 0 converged with growth time shorter than 10 Gyr.
- **NO GROWING OR GHOST MODE** (C5 passes G8 on the global analysis): R_T > 0 everywhere, no negative eigenvalue of
  (H, L) at any N_w, and no growth (or growth slower than 10 Gyr, then printed).
- **NOT EVALUABLE**: a control fails, or the numbers are regulator- or grid-dependent beyond the lines above.

The per-eps words are printed too, because TSS1 (running) fits smooth widths: a word that holds only at some eps is
reported with the eps where it holds.

## 7. By-hand expectation (stated before any number)

**GHOST on both footings, at every eps and l, with H unbounded below.** Reason: at high k the principal part of H is
W k^4 [s'' K_xi^2 / eps^2 + s' H(theta)/(eps (1 + eps u))] / T*^2 (TWA1's symbol, now on chi). In the outer half of
the shell (u in (0, 1/2), next to the S = 1 side) s'' < 0 and s' < 0 while K_xi^2 >= 0 and H(theta) > 0 at every
direction, so the symbol is negative in every direction. Any shell-localised trial function of a few shell widths'
wavenumber then has H < 0 (TWA1's S'' length is 420-490 shell widths, so the k^4 term wins by about 1e5 over w0 k^2 at
k ~ 1/width; at eps = 3 the margin is smaller, of order 40/eps^4 at k ~ 1/width, so the trial quotient there is the
number to watch). With gravity's mixing the kinetic form is H itself, so this is a negative-norm direction, not a
band of k. Any C^2 monotone step has S'' < 0 and S' < 0 next to its S = 1 side, so this would hold for every smooth
screen on a key built from D D chi (which includes TSS1's family if carried into C5).

Growth: rho~ in the shell is dominated by the S' double divergence (about 500 times the S = 1 phantom density, both
signs), so V is indefinite too; a rough growth rate Gamma^2 ~ rho~ / (|alpha| k^2) at k ~ 1/width gives a growth time
of order 1 Myr, comparable to orbital periods at r_s (about 0.5 Myr). The global numbers decide.

MUTATE expectation: the radial (theta = 0) symbol is s''(4/9)/eps^2, independent of S', so flipping S' is expected
NOT to change the word; RESULT.md will then say the lane cannot see that sign.
