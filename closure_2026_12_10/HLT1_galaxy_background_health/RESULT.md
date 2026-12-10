# HLT1 RESULT: is form B's clock + law sector healthy on a galaxy background (P0 != 0)?

Lane HLT1, 2026-12-10, from Carl's decision of 2026-12-10 to keep pushing on the honest gaps. Criteria
`FROZEN_CRITERIA.md` (origin 3d6713243a, committed alone first). Departures `DEPARTURES.md` (D1-D6). Information only:
adopts nothing, changes no gate word and no spine count. kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED. Footings never
pooled. Cold dark energy is a gravitating field component.

## Words

| question | word |
|---|---|
| SKY1's conjugate pair (M1 case ii) | **ARTEFACT** of the frozen Hessian symbol |
| deep law (x0 << 1) | **HEALTHY** (bounded soft-side growth in negative-lobe regions, NOT RELEVANT) |
| transition (x0 ~ 1) | **HEALTHY** (same qualifier) |
| Newtonian (x0 >> 1) | **HEALTHY** (same qualifier) |
| inside the screen (Pi > 0, gamma_L F'' > 0) | **HEALTHY**: rho_tau >= kappa D.P > 0, gradient coefficient > 0 |
| outside the screen (Pi <= 0, stiffness off) | **HEALTHY**: zero principal speed, bounded rate where rho_tau < 0 |
| **lane word** | **HEALTHY** on both footings (every sign is scale-free in a0) |

In plain words:
- SKY1's growing mode is not physical. Its symbol (the Hessian at a point) drops terms that integrate by parts to
  gradient energy of the same size, g P0 k^2. With those terms kept, the khronon's gradient density at SKY1's point is
  exactly rho_tau = D.P + rho_d = 0, so the clock has zero speed there, as on Minkowski.
- With the Newtonian metric coupled (Poisson is the Hamiltonian constraint at PN order), the spectrum about any static
  background is Omega^2 = rho_tau (k^2/chi - K). The kinetic coefficient chi is always > 0, so there is no ghost. The
  k^2 coefficient is rho_tau G K/(K + G mu_K^2), so there is no gradient instability wherever rho_tau >= 0.
- rho_tau < 0 does happen: across the host field around every body, the law's phantom density is negative (the record's
  lobes, H4). There, the cold component being >= 0 forces Pi < 0, so the one-sided stiffness is off and the rate is
  bounded: Gamma^2 <= K |rho_tau| x across, K |rho_tau| x (x + 2) along. That is a finite rate, not a gradient
  instability.
- How fast is it? Gamma is about 1.2-1.3 times the body's own dynamical rate at that radius. A khronon element crossing
  the lobe at the system's speed grows by at most 0.23 e-folds (H5's record: <= 0.048 along paths). Only a system held
  at rest in its host's khronon frame for a Hubble time would see 0.4-180 e-folds, and H5 shows that configuration is
  not realised (the khronon streams through and carries positive charge).

## B0: SKY1's own test field, re-done (`hlt1_derive.py` -> `hlt1_derive.out`; Lagrangian re-typed from `sky1_derive.py`)

Background: 1+1 D, metric -N^2 dt^2 + dx^2 fixed, N = exp(g x), held clock Q0 = 1/N, uniform P0 with K W'(K P0) = g
(Pi0 = 0). The linear Euler-Lagrange equations vanish on it (on-shell).

| symbol | chi-chi entry at omega = 0 | khronon gradient density | lim omega^2/k^2 |
|---|---|---|---|
| SKY1's Hessian at x = 0 (K0, reproduced) | 3 P0 g k^2 | -3 P0 g (wrong sign) | -3 K P0 f2 g gamma_L/(K + f2 gamma_L mu_K^2) < 0 |
| Euler-Lagrange operator at x = 0 (this lane) | -i g k mu_K^2/K (O(k): amplitude transport) | **0 = rho_tau(0)** | **0** |

- With the leading real part, det = -omega^2 (K^2 W2 mu_K^2 + K k^2 + f2 gamma_L k^2 mu_K^2)/K: omega = 0 double, the
  Minkowski structure (K1). The imaginary parts are O(k), below the O(k^2) gradient order.
- **Why the frozen symbol fails here.** A term c(x) chi_x chi_xx in L2 equals -c'(x) chi_x^2/2 up to a total
  derivative. The Hessian at a point gives it zero weight, but it is the same order (c' ~ g P0) as the term kept. On
  Minkowski the khronon has no O(1) gradient term, so the first-order terms decide the sign. Lean
  `sky1_root_sign`: with D0 > 0, C > 0 gives omega^2 < 0 (SKY1's C = 3 K P0 g (K^2 W2 + f2 gamma_L k^2)), and C = 0
  gives omega^2 = 0 (the corrected C).
- **B0' control (P0(x) = P0 + s x, Pi0 = s, on-shell with K W' = kappa A).** The gradient density comes out as
  **kappa D.P + rho_d**, with kappa = 1 + gamma_L F'(Pi0) (DOF1's kappa), not D.P as guessed (D1). The relativistic Pi
  depends on the leaf tilt, so F(Pi) carries -gamma_L F' P.A at second order. H4 / H2N1's PN Lagrangian writes F(div P)
  with no tilt, so kappa is absent there. kappa >= 1 (Lean `kappa_ge_one`), and kappa = 1 on the soft side (F' = 0), so
  every sign below is unchanged. On the stiff side the record's coefficient D.P is a lower bound.

## B1: uniform host, gravity coupled, 3+1 D

- The quadratic PN action about **any** static background (P-bar(x), phi-bar(x) general) is exactly
  L2* = -|grad dphi|^2/2K - dXi1 div dP - rho_tau |grad dsigma|^2/2 - dP.H.dP/2 - (G/2)(div dP)^2 + mu_K^2 dXi1^2/2K, with
  rho_tau = div P-bar - mu_K^2 (phi-bar + C)/K (EL residuals 0). Its only first-order background-gradient term in the
  khronon sector is rho_tau. The Hessian symbol is therefore complete at O(k^2) for this system.
- Plane-wave determinant, H uniaxial along the host field, angle theta: one non-zero root,
  **Omega^2 = rho_tau (k^2/chi - K), chi = qH/(1 + G qH) + mu_K^2/K** (K2: the record's H2N1 S2 / H4 form, residual 0).
- Principal coefficient: **c^2 = rho_tau G K/(K + G mu_K^2)**, the same in every direction (Lean `c2_nonneg`).
- Soft side (G = 0): lim Omega^2 = K rho_tau x0 (x0 + 2 - sin^2 theta)/(1 + x0 sin^2 theta): **K rho_tau x0 across,
  K rho_tau x0 (x0 + 2) along** (K3 = H4's bounded branch; Lean `soft_rate_bounded`, `excess_across`, `excess_along`).
- At P9 (mu_K > 0) on the soft side with rho_tau < 0, the band is k > mu_K sqrt((1 + x0)/x0) (wavelengths below about
  2 pi/mu_K, about 1e-3 pc). Below it, Omega^2 -> -K rho_tau > 0: the Poisson coupling stabilises long waves (anti-Jeans).
- With rho_tau > 0 and mu_K > 0, Omega^2 < 0 at the longest k: the Jeans branch, -K rho_tau, which is the cold component's
  gravitational collapse. It is physical and not graded (criteria section 3).

**Regime table** (K = 1, rho_tau = +1 / 0 / -1, `hlt1.json` B1_regimes): 60 rows, deep / transition / Newtonian,
screen on / off, mu_K = 0 / > 0, along / across.
- Ghost rows: 0 (chi > 0 at k = 1e-3 ... 1e6).
- Gradient-instability rows: 0.
- rho_tau = 0: Omega^2 = 0 at every k (DOF1's Minkowski zero-speed pair).
- rho_tau < 0 (soft side only, `soft_side_forced`, `stiffness_off`): sup -Omega^2 / (K |rho_tau|) is 0.01 / 0.0201 in the
  deep law, 1 / 3 at the transition and 10 / 120 in the Newtonian regime (across / along).

## B2: realistic backgrounds (the law's static limit is AQUAL with mu(y) = y/(1+y), H4 A1)

- **(a) Isolated spherical body: D.P > 0 at every radius of every profile.** K r^2 D.P = d/dr[G M(r) f(y)], with
  f = nu - 1 and s = dln f/dln y in [-1, -1/2] (numerically on y in [1e-8, 1e8]; limits -1/2 and -1). So
  dln(M f)/dln r = m (1 + s) - 2 s > 0 for m = dln M/dln r in [0, 3] (Lean `spherical_phantom_pos`). Then rho_tau > 0 and
  the background is healthy, which is H2N1's B3-B5 extended to every spherical profile.
- **(b) Body in a host field (linear response, solved exactly).** K D.P = 2 G M/(x_e r^3) along the field and
  -G M (1 + x_e)^(3/2)/(x_e (2 + x_e)^(3/2) r^3) across it (Lean `lobe_across_neg`). Every body in a host field has a
  negative equatorial lobe. In the deep host the depth grows as 1/x_e: -35.6 G M/r^3 at x_e = 0.01, -0.54 at 1 and
  -0.24 at 3.

**Lobe rates** (rho_d = 0 and the host's own smooth phantom ignored: the static worst case; across the field; local
x ~ x_e; t_res = r/V; illustrative inputs, D6). Gamma/dyn compares with sqrt(G M/(4/3 pi r^3)); every row has
Gamma/dyn = 1.2-1.3.

| system | footing | r = 2 r_e: \|D.P\| (Msun/pc^3) | 1/Gamma (Gyr) | Gamma/H0 | N_res | N_H (static) |
|---|---|---|---|---|---|---|
| dwarf satellite in the MW (2e7 Msun, x_e = 0.1, 150 km/s) | canonical / alt | 4.6e-3 / 6.2e-3 | 0.195 / 0.17 | 74 / 85 | 0.036 / 0.038 | 71 / 81 |
| LMC-mass satellite (1e10, x_e = 0.3, 320 km/s) | canonical / alt | 4.0e-4 / 5.3e-4 | 0.38 / 0.33 | 38 / 43 | 0.11 / 0.12 | 36 / 42 |
| MW-mass galaxy in a group field (6e10, x_e = 0.01, 100 km/s) | canonical / alt | 2.5e-5 / 3.3e-5 | 8.4 / 7.3 | 1.7 / 2.0 | 0.22 / 0.23 | 1.7 / 1.9 |
| outer globular (1e5, x_e = 0.05, 100 km/s) | canonical / alt | 0.045 / 0.060 | 0.089 / 0.077 | 162 / 187 | 0.012 / 0.013 | 155 / 179 |

At r = 5 r_e every rate falls by 5^(3/2), about 11 (see `hlt1_derive.out`).

**Relevance (frozen rule, section 3).**
- Gamma_max t_res is at most 0.23 here. The record's lobe audit H5 gives N_path <= 0.048 and a worst radial apocentre of
  0.46. A khronon element crosses the lobe in much less than 1/Gamma because the khronon is not at rest with the
  system: the lobe pattern rides with the system while the fluid streams through it at V. So the growth is **NOT
  RELEVANT**.
- The static worst case is not small. Gamma exceeds H0 by about 2-190x, and N_H reaches 0.4-180 for a lobe held at rest
  in its host's khronon frame for a Hubble time. That configuration is the one H5 shows is not realised: a body cannot
  hold a co-moving lobe (r_cap <= 0.25 pc against lobes at >= 171 pc), and positive khronon charge cannot turn negative
  along a flow line (H5 A4).
- If a future lane found a system at rest in its host's khronon frame, this row would become RELEVANT.
- The cold component helps wherever rho_d > |D.P|, and the screen cannot cure the lobes, because it is off exactly
  where D.P < 0. Keeping it off there is also what keeps the rate bounded: MUTATE (c), the two-sided stiffness,
  reproduces H4's k-proportional ILL-POSED rate.

## Controls, MUTATE, Lean

- K0 PASS (SKY1's 3 P0 g k^2), K1 PASS (Minkowski omega = 0 double), K2 PASS (record dispersion, residual 0), K3 PASS
  (H4's bounded rate). Main run: 0 FAIL, exit 0, 13 s.
- MUTATE, one mutant at a time (`hlt1_derive_MUTATE_{a,b,c}.out`), each exit 1:
  - (a) kinetic sign flipped: 30 ghost rows (and 6 gradient-instability rows);
  - (b) Poisson dropped: the determinant no longer has the record's root (K2 FAIL);
  - (c) two-sided stiffness on the soft side: 24 gradient-instability rows.
- Lean `fable_independent_2026/lean_2026/HLT1.lean` (11 theorems): `lake env lean` exit 0 (30 s wall, peak RSS 5.8 GB,
  Mathlib import). 11/11 `#print axioms` = [propext, Classical.choice, Quot.sound]; 0 sorry (`hlt1_lean_main.out`).
  The twin `HLT1_MUTATE.lean` exits 1, and all 4 planted errors fail: kinetic flip, dropped rho_d >= 0, two-sided
  stiffness, negative rho_tau (`hlt1_lean_mutate.out`).

## Against the by-hand guess

- Right: ARTEFACT; the coupled form; no ghost; c^2 >= 0 for rho_tau >= 0; the soft side forced where rho_tau < 0; the
  bounded rates K |rho| x0 and K |rho| x0 (x0 + 2); the P9 band edge; positive spherical phantom; the P2-shaped lobes;
  lane word HEALTHY.
- Missed: the relativistic gradient density is kappa D.P + rho_d, not D.P (D1). Harmless for every sign, but the PN
  Lagrangian H4 / H2N1 graded with omits the leaf-tilt dependence of Pi.
- Missed: Gamma is about the body's own dynamical rate (Gamma/dyn ~ 1.2-1.3), not small. The static Hubble-time count
  is therefore large. Only the residence argument (H5) keeps the growth NOT RELEVANT.

## Proven / assumed / not claimed

- **Proven** (sympy; Lean for the signs and bounds):
  - SKY1's pair is an artefact;
  - the PN quadratic action about any static background, and its dispersion;
  - no ghost and no gradient instability in any regime;
  - the soft-side rate bound;
  - D.P > 0 for every spherical profile;
  - negative lobes for every body in a host field.
- **Assumed**:
  - PN order: shift, spatial curvature and tensor corrections at relative order Phi/c^2 ~ 1e-6. DOF1 gives c_T = c and no
    propagating vector on Minkowski. They could matter only where rho_tau vanishes to that order.
  - Frozen coefficients at leading WKB order, with first-order background gradients kept (B0, B1).
  - The B2 inputs are illustrative.
  - Residence times follow H5's Galilean-frame argument (rule 6's host khronon).
- **Not claimed**:
  - a covariant quadratic action with the full metric about P0 != 0;
  - nonlinear stability;
  - well-posedness of the coupled system as a theorem;
  - any change to a gate word, to S14b or to the tally.

## Files

- Lane files: `FROZEN_CRITERIA.md`, `DEPARTURES.md`, `RESULT.md`, `HLT1_SPINE_PATCH.md` (proposal).
- Script and outputs: `hlt1_derive.py` -> `hlt1_derive.out`, `hlt1.json`; run 1 `hlt1_derive_run1.out`; MUTATE
  `hlt1_derive_MUTATE_{a,b,c}.out`, `hlt1_MUTATE_{a,b,c}.json`.
- Lean logs: `hlt1_lean_main.out`, `hlt1_lean_mutate.out`.
- Lean sources: `fable_independent_2026/lean_2026/HLT1.lean`, `HLT1_MUTATE.lean`.
