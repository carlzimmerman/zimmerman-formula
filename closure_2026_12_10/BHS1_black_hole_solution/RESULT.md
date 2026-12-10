# BHS1 RESULT — form B's static, spherically symmetric black hole

Lane BHS1, 2026-12-10. Criteria `FROZEN_CRITERIA.md` (origin a3ffa49f07, committed alone first). Departures
`DEPARTURES.md` (D1-D12). Carl's decision (2026-12-10). Information only: adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED. Footings never pooled (r_M printed on each). Cold dark energy is a
gravitating field component.

## Verdict in plain words

Form B's black hole is **Schwarzschild-de Sitter exactly**, with the clock running on the free-fall (Painleve-
Gullstrand) time of observers dropped from rest far away. On that clock Q = 1 and the clock does not accelerate, so the
law's sector (P = 0), the cold term and its charge all vanish identically: a "stealth" hole. Everything else follows:
- the shadow is Schwarzschild's to all orders (shift 0): **EHT CONSISTENT** for M87* and Sgr A*;
- there is **no universal horizon** (u.chi = -1 everywhere);
- the clock's own mode has zero speed on this background (as on flat space), so there is no finite spin-0 horizon and
  no regularity condition to impose there;
- **HEALTHY** by the frozen definition, with two honest qualifiers: the clock mode is marginal (speed exactly 0), and the
  strong-field perturbation spectrum near the horizon was not computed (OPEN).

The law does not show on this clock. The law needs a held (static) clock, which needs mu_K = 0 on the region
(FPC1 A5, re-derived here). A held clock cannot reach the horizon: its leaves degenerate there and its stress diverges
logarithmically (coefficient (a0 r_g/c^2)^2, about 1e-28 for M87*). So near the hole the clock falls, and far out (r_M,
3.1 / 2.8 kpc for M87*) the law needs it held. How the one joins the other is **OPEN**: it is the same missing piece as
PNX1's held clock (rule 6 / P16 and the screen P14, physics not in the action).

## Words

| item | result | word |
|---|---|---|
| 1. field equations | reduced Lagrangian of action (A) for metric (A, B) and tilted clock tau = q t + h(r); EL in A, B, h (`bhs1_derive.py`) | **DERIVED** (sympy; K0 PASS; solution re-checked covariantly in Painleve coordinates; polynomial content in Lean) |
| 2. exterior | Schwarzschild-de Sitter + Painleve clock solves all three equations; the only residual is proportional to J'(0), which is 0 for the law | **DERIVED** |
| couplings of record | c1 = c2 = c3 = 0 (alpha = beta = lambda = 0 as constants); the clock-gradient dependence is J(|A|) only (alpha_eff = 2/(1+x)^2 radial, 2/(1+x) transverse); c13 = 0 so c_T = c (GW170817) identically | **CITED** (PNX1 section 2, QX17B) |
| 3a. Killing horizon | f(r) = 1 - 2M/r - Lambda r^2/3 = 0; r = 2M at Lambda = 0 | **DERIVED** (Lean `killing_horizon`) |
| 3b. spin-2 horizon | = Killing horizon (tensor principal part is GR's) | **CITED** (QX17B) |
| 3c. spin-1 horizon | none: the khronon (hypersurface-orthogonal clock) has no vector mode | **CITED** |
| 3d. spin-0 horizon | a mode of speed c_s on the Painleve clock has its horizon at f = 1 - c_s^2, r = 2M/c_s^2 (Lean `sound_horizon`, `sound_horizon_unique`); the clock's k^2 speed is 0 here (HLT1: c^2 = rho_tau G K/(K + G mu_K^2), rho_tau = D.P - mu_K^2(phi + C)/K = 0 on this background), so r -> infinity: no finite spin-0 horizon, no regularity condition | **DERIVED** (location) + **CITED** (speed) |
| 3e. universal horizon | u.chi = u_t = -q/Q = -1: none. In the accreting test-field branch (C != 0) u_t = 0 needs Q -> infinity, which r^2 (Q-1)/Q sqrt(q^2 - f Q^2) = const allows only at r -> 0 | **DERIVED** (Lean `ut_ne_zero`; C != 0 part hand algebra) |
| 3f. photon sphere, shadow | 3M and b_c = 3 sqrt 3 M, shift 0 against Schwarzschild | **DERIVED** (Lean `photon_sphere`, `shadow_b`) |
| 3g. EHT | M87* |delta| <~ 0.17; Sgr A* -0.08 +- 0.09 (VLTI), -0.04 +0.09/-0.10 (Keck) (from memory, PROVISIONAL); stealth delta = 0; even a held clock would give ~9 a0 GM/c^4 = 9e-14 / 1.1e-13 (M87*, can / alt) and 5.5e-17 / 6.7e-17 (Sgr A*) | **CONSISTENT** (both holes, both footings) |
| 4a. r_M = sqrt(GM/a0) | M87* (6.5e9 Msun): 3.111 kpc (canonical), 2.830 kpc (alt); Sgr A* (4.0e6 Msun): 77.2 pc (canonical), 70.2 pc (alt); a0 = 9.360e-11 / 1.1312e-10 m/s^2; r_M / L* = 124 / 113 and 3.09 / 2.81 | **NUMERICAL** (Lean `rM_unit`: G M / r_M^2 = a0) |
| 4b. AQUAL as the weak-field limit | with a held clock and mu_K = 0, the weak-field EL_B gives Psi = r Phi' and EL_A = (eps/K) d/dr[r^2 mu(g/a0) g] exactly: DRV1 S2b in vacuum. Strong field: a0 y/(y+1) <= g - g_N < a0 | **DERIVED** (sympy; Lean `weak_aqual`, `strong_field_bounds`) |
| 4c. held clock needs mu_K = 0 | the mu_K part of EL_A on a held clock is -mu_K^2 r^2 (q^2 - e^{2A}) e^{B-A}/(2K), non-zero unless the lapse is constant (FPC1 A5) | **DERIVED** |
| 4d. join of falling clock (hole) and held clock (law zone) | not a solution of action (A) found here; needs the holding force (rule 6 / P16, P14) | **OPEN** |
| 4e. charge | the h equation is a first integral: the clock-charge flux C through a sphere is constant. On the stealth hole n = mu_K^2 (Q - 1)/K = 0 and C = 0: a vacuum hole carries no charge and no hair beyond M (exterior SdS). C != 0 is steady inflow of the cold component (test field: (mu_K^2/K) r^2 (Q - 1)/Q sqrt(q^2 - f Q^2) = C); not solved | **DERIVED** (C = 0 branch) / **OPEN** (C != 0 rate) |
| 4f. hole formed from baryons | the charge current is conserved separately and has no baryon term (P9; R541C GC4): baryons alone make no charge; any cold component that fell in is behind the horizon and counts only in M | **CITED** + **DERIVED** (exterior shows M only) |
| 5a. ghost | kinetic coefficient chi = qH/(1 + G qH) + mu_K^2/K > 0 | **CITED** (HLT1); MUTATE M2 flips the mu_K^2/K piece |
| 5b. gradient instability | c^2 = 0 on this background (rho_tau = 0): marginal, as on Minkowski | **CITED** (HLT1) |
| 5c. strong-field perturbations (curvature couplings, quasinormal modes) | not computed | **OPEN** |
| 5d. universal horizon exists? | no (3e) | **DERIVED** |
| 5e. naked singularity / no-solution branch | stealth exists for every M with 9 Lambda M^2 < 1 (M < 2.2e22 Msun, SdS's own bound) and the Painleve clock exists for every r > 0 (Lean `one_sub_f_nonneg`, `pg_norm`). The held clock has no regular extension through the Killing horizon (leaves degenerate; J stress ~ (2 M^2 a0^2/K) ln(r - 2M) in EL_A and EL_B); with mu_K != 0 it is not a solution at all. No naked-singularity branch appears | **DERIVED** |
| **overall health** | regular at every horizon of the selected solution, no ghost, no gradient instability, no forced naked singularity | **HEALTHY** (qualifiers: clock mode marginal c_0 = 0; 5c OPEN) |
| **EHT** | | **CONSISTENT** |

## What was derived (`bhs1_derive.py` -> `bhs1_derive.out`, `bhs1.json`)

- Reduced Lagrangian r^2 e^{A+B}[R/(4K) - Lambda/(2K) + mu_K^2 (Q - 1)^2/(2K) + J(sigma)], with Q^2 = q^2 e^{-2A} -
  h'^2 e^{-2B}, sigma = the clock acceleration's radial component in the orthonormal frame (sigma^2 = |A|^2 checked:
  0), J generic (j1 sigma + j2 sigma^2 + j3 sigma^3). The P sector enters through its Legendre maximum
  J = P.A - W (QX17 K0); gamma_L F(Pi) is quadratic in P and drops at P = 0 (D4).
- **K0** (J = mu_K = Lambda = 0, Schwarzschild, h' = 0): residuals 0, 0, 0. **PASS.** GR's reduced equations print as
  (2 r B' + e^{2B} - 1) and (2 r A' - e^{2B} + 1), whose solution is Schwarzschild.
- **Stealth** (f = 1 - 2M/r - Lambda r^2/3, e^{2A} = f = e^{-2B}, q = 1, h' = -+ sqrt(1 - f)/f): Q = 1, sigma = 0;
  residuals 6 j1 r^2/(Lambda r^3 + 6M - 3r), 2 j1 r(-Lambda r^3 - 6M)/(...), j1 x (...): all proportional to j1 = J'(0),
  which is 0 for the law (Lean `lawJ_deriv_zero`). Holds for any j2, j3, mu_K, Lambda, M.
- **Covariant check (no reduction)**, Painleve coordinates ds^2 = -f dT^2 + 2 sqrt(1 - f) dT dr + dr^2 + r^2 dOmega^2,
  clock tau = T: g^TT = -1 (Q = 1), a_mu = 0 (all four components), max |G + Lambda g| = 0 at r = 1.5, 3, 7 (M = 1,
  Lambda = 0.01, 40 digits; the symbolic comparison prints False because sympy does not fold
  sqrt((Lambda r^3 + 6M)^2), D3), R - 4 Lambda = 0, the mu_K stress (PNX1 D1 form) is zero.
- **Held clock** (h' = 0): EL_h = 0 identically (parity), sigma = A' e^{-B}. Weak field with mu_K = 0 and the law's J:
  EL_B -> Psi = r Phi'; EL_A / d/dr[r^2 mu g] = eps/K. At the Killing horizon on Schwarzschild the law's J source in
  EL_A and EL_B has leading term (2 M^2 a0^2/K) ln(r - 2M) (the f^{-1/2} pieces cancel; criteria guess said
  f^{-1/2}).
- **Charge flux** dL/dh' (mu_K sector) = (mu_K^2/K) r^2 h' e^{A-B} (1/Q - 1); on the stealth hole 0 at r = 1.5, 3, 7.

## Controls

| control | result |
|---|---|
| K0 (c_i -> 0: Schwarzschild) | **PASS** (form B reduction, residuals 0; the aether code at c_i = 0 also 0) |
| K1 (BBM 2012 c123 = 0, frozen from memory) | **FAIL as frozen**: the remembered r_u = (r0/2)[(1 - c14)^{-1/2} - 1] leaves residuals 0.016-0.22 in the metric equations (aether equation 0) (`bhs1_k1_aether.out`). POST HOC (`bhs1_k1_posthoc.py`, D2): the same shape (e, u.chi = -(1 - r0/2r), s.chi = (r0/2 + r_u)/r, universal horizon r0/2) solves all three derived equations to 1e-15 with (1 + 2 r_u/r0)^2 = (2 - c14)/(2(1 - c13)), exact rationals at 4 coupling sets; this is the form I now recall BBM print (memory, no network). Not counted as a pass. |
| MUTATE M1 (c14 -> -c14 in r_u) | residuals stay non-zero (1e-4-2e-3): bites |
| MUTATE M2 (mu_K^2 sign flipped) | as predicted in the criteria: the stealth solution still solves (`bhs1_derive_MUTATE.out`), because the term and its first variation vanish at Q = 1; what flips is the clock's kinetic coefficient (HLT1's mu_K^2/K piece of chi) |
| MUTATE M3 (Lean twin `BHS1_MUTATE.lean`) | 6/6 mutants fail (Lambda sign, Painleve without 1/f, sound horizon at 2M c^2, photon sphere at 2M, strong field >= a0, K1 with the wrong sign of r_u); exit 1 (`bhs1_mutate_lean.out`) |

## By-hand guess (criteria section 7) against the result

Right: SdS + Painleve clock (stealth), shadow shift 0, no universal horizon, spin-2 = Killing, spin-0 at infinity, held
clock ~1e-13 / 1e-16, r_M about 2.8 / 0.07 kpc, footings ~10 % apart, C = 0, HEALTHY with the c_0 = 0 qualifier.
Wrong: the held clock's horizon divergence is logarithmic, not f^{-1/2} (that piece cancels in the lapse equation);
K1's remembered r_u. Not anticipated: a one-parameter family u_t = -E (E >= 1) of stealth clocks; E = 1 is the one that
joins the cosmic clock at rest (D7).

## Lean (library `BHS1`, `fable_independent_2026/lean_2026/BHS1/`)

| module | theorems |
|---|---|
| Stealth | `f_hasDeriv`, `hamiltonian` (r f' + f - 1 + Lambda r^2 = 0: the reduced metric equations' content), `one_sub_f_nonneg`, `pg_norm` (Q^2 = 1), `ut_ne_zero`, `lawJ_deriv` (J'(x) = x/(1+x)), `lawJ_deriv_zero`, `k1_identity`, `k1_universal_horizon` |
| Horizons | `killing_horizon`, `sound_horizon`, `sound_horizon_unique`, `photon_sphere_numerator`, `photon_sphere`, `shadow_b2`, `shadow_b` |
| FarZone | `rM_sq`, `rM_unit`, `strong_field_bounds`, `weak_aqual` |

- `lake build BHS1`: exit 0 (`bhs1_build.out`), peak RSS about 3.1 GB.
- 20/20 axioms propext / Classical.choice / Quot.sound only (`bhs1_axioms.out`); no sorry.
- MUTATE twin exit 1, 6 errors (`bhs1_mutate_lean.out`).
- The variation itself is sympy, not Lean (no Lorentzian curvature in Mathlib); Lean certifies the reduced
  equations' polynomial content on the solution, the clock normalisation, the horizon locations, the photon sphere,
  r_M and the weak-field AQUAL identity.

## What this changes

Nothing adopted; no gate word changed. For the spine: a black-hole row would read "static spherical vacuum: SdS +
Painleve clock, DERIVED; join to the law zone OPEN (rule 6 / P14)". Not applied to any DRV1 file.

## Files

`FROZEN_CRITERIA.md`, `RESULT.md`, `DEPARTURES.md`; `bhs1_derive.py` (+ `.out`, `.err`, `bhs1.json`; MUTATE
`bhs1_derive_MUTATE.out`, `bhs1_MUTATE.json`); `bhs1_k1_aether.py` (+ `.out`, `bhs1_k1.json`); `bhs1_k1_posthoc.py`
(+ `.out`, `.json`); `bhs1_numbers.py` (+ `.out`, `.json`); `bhs1_build.out`, `bhs1_axioms.out`,
`bhs1_mutate_lean.out`. Lean: `BHS1.lean`, `BHS1/Stealth.lean`, `BHS1/Horizons.lean`, `BHS1/FarZone.lean`,
`BHS1_Axioms.lean`, `BHS1_MUTATE.lean`, and the `[[lean_lib]] BHS1` lakefile block (committed alone).
