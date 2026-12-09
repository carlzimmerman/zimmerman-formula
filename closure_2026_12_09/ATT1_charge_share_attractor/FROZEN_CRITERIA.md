# ATT1 — can the cold sector's charge share be a dynamical attractor? FROZEN CRITERIA

**Frozen 2026-12-09, committed alone before any code or number.** Lane asked for in this push of
Carl's ("i dont have any core rules.. i just want to get to the truth on first principals"; more
creative routes on G0b). Information only: adopts nothing, changes no gate word. kappa = 1/2 and
5.41 stay FITTED in the record. No network.

## 0. The question

Wave 8 (`deepseek_push/AGENTS_2026_12_09_WAVE8/CLOSURE_AND_EXPLANATIONS_2026_12_09.md`, section B):
the modulus action `V = mu^2 sigma^2 / 2` is scale-invariant (`sigma -> l sigma`, `Q -> l^2 Q`), so
any charge share solves it; the topological / quantized routes are closed by
`R = (n_q/n_b)(m_q/m_p)`. In cosmology, ratios that look like initial data are often fixed by
attractors (Copeland-Liddle-Wands scaling; Amendola coupled quintessence). ATT1 asks: is there a
healthy, CMB-clean extension of form B's cold sector whose late-time attractor fixes
`r = Omega_d / Omega_b` at the measured value, with the attractor value set by **forced** constants
rather than a new fitted number?

## 1. Target and landing tolerance

* Planck 2018 (TT,TE,EE+lowE+lensing; from memory, no network): `Omega_c h^2 = 0.1200 +- 0.0012`,
  `Omega_b h^2 = 0.02237 +- 0.00015` -> `r = 5.364 +- 0.065` (errors added in quadrature,
  correlation ignored: generous).
* The record's value `5.4070` (wave 8) lies inside.
* **Landing band (frozen): r in [5.235, 5.494]** (Planck +-2 sigma). A family member lands if its
  attractor ratio falls in the band.

## 2. Families (frozen list; nothing added after numbers are seen, except as a labelled departure)

Notation: `N = ln a`, `x = kappa_G phi'/sqrt6`, `y = kappa_G sqrt(V/3)/H` (CLW variables), baryons
`rho_b`, cold sector `rho_d`, radiation `rho_r`.

| id | family | where the ratio could come from |
|---|---|---|
| F1 | CLW exponential scalar `V0 exp(-lam kappa_G phi)`, uncoupled, as the dark component | scaling point `Omega_phi = 3(1+w_bg)/lam^2` tracks the baryons through H: `r = 3/(lam^2 - 3)` in the matter era |
| F1b | scalar coupled universally to all matter (Amendola phi-MDE) | `Omega_phi = 2 beta^2 / 3`, `r = Omega_phi/(1 - Omega_phi)` |
| F1c | Amendola scaling with the scalar coupled to the baryons (`beta_b`, `lam`) | `Omega_phi = (beta(beta+lam) + 3)/(beta+lam)^2` |
| F2 | form B's modulus with a phi-dependent mass `mu(phi) = mu0 exp(-beta kappa_G phi)` (coupled to the cold sector only), baryons uncoupled | the natural extension of the record's sector |
| F3 | direct baryon <-> cold exchange `Q = H (g_b rho_b - g_d rho_d)` | fixed point `r* = g_b / g_d` |
| F4 | pre-BBN chemical equilibrium (asymmetric-type) | `r = c (m_d/m_p)`, c a group-theory number |
| F5 | stochastic-spectator equilibrium of the modulus during inflation | `<sigma^2> = 3 H_I^4 / (8 pi^2 mu^2)` |
| F6 | cold density tied to the dark-energy density (a0's origin, khronon) | `rho_d proportional to rho_DE` |

Families with a continuous dimensionless slope/coupling (F1, F1b, F1c, F3) get the forced-alphabet
landing count of section 3. F4, F5, F6 need a dimensionful new number or fail coldness by
construction; they are graded by section 4 directly and their forced landing count is 0 unless a
forced value of the new number exists in the record.

## 3. Forced-constant alphabet, size, and the look-elsewhere null

* **Atoms (9):** 1, 2, 3, 4, 6, 8, pi, kappa = 1/2, Z = 2 sqrt(8 pi/3) = 5.7888 (a0's divisor).
* **Unary ops (4):** v, sqrt v, v^2, 1/v.
* **Expressions:** U(a) alone, and U(a) op U(b) with op in {x, /, +, -}, over all ordered pairs.
  Distinct positive values (rounded to 1e-12) form the alphabet `A`; its size is reported.
* Parameter use: F1 `lam in A`, needs `lam^2 > 3`; F1b `beta in A`, needs `2 beta^2/3 < 1`;
  F1c `(beta_b, lam) in U x U` (U = unary values, both positive); F3 `g_b/g_d in A` (the ratio
  itself, so its count is the alphabet's own density at 5.4).
* **Null:** the three non-integer forced atoms are replaced by random "forced-looking" numbers
  (pi -> log-uniform [2, 4], kappa -> log-uniform [0.25, 1], Z -> log-uniform [3, 10]); the alphabet is
  rebuilt and landings counted; 2000 draws (500 for F1c). `p = P(null count >= real count)`.
  **Landings are NUMEROLOGY-LEVEL if p > 0.01.**

## 4. Health, CMB and other gates (applied to every landing member and to F2, F4, F5, F6)

| gate | requirement (frozen; literature numbers from memory, flagged) |
|---|---|
| H1 no ghost | kinetic term positive |
| H2 sound speed | `0 <= c_s^2 <= 1` |
| C1 cold | the component that is Omega_d must cluster like dust: matter-era `|w_d| <= 0.01` and sub-horizon `c_s^2 <= 1e-6` (generous) |
| C2 BBN / N_eff | non-clustering energy fraction at T ~ 1 MeV `<= 0.045` (Delta N_eff <= 0.3; conversion computed in code) |
| C3 CMB-era early dark energy | non-clustering fraction at z ~ 1100 `<= 0.02` |
| C4 CJ1 line | any amplitude-fixing quartic: `beta s^2/mu^2 <= 1.333e-6` |
| C5 fifth force on baryons | `alpha_b^2 <= 1.15e-5` (Cassini `|gamma - 1| <= 2.3e-5`) |
| C6 matter era | `|w_eff| <= 0.05` during matter domination |
| C7 baryon stability | any late baryon -> dark conversion: invisible nucleon lifetime `>= 1e29 yr` |
| C8 record untouched | background-only: rules 5 and 6 and the galaxy law are not changed (checked, stated) |

## 5. Words

* Per family: **ATTRACTOR DERIVES THE SHARE** (forced landing, passes every gate of section 4,
  p <= 0.01); **LANDS BUT FAILS HEALTH OR CMB** (forced landing, fails >= 1 gate);
  **NUMEROLOGY-LEVEL** (forced landings pass the gates but p > 0.01); **NO ATTRACTOR LANDS**
  (no forced member lands, or the family has no attractor in r).
* Lane word: DERIVES if any family DERIVES; else LANDS BUT FAILS if any family is that; else
  NUMEROLOGY-LEVEL if any; else NO ATTRACTOR LANDS. The null p is reported for every family whatever
  the word.

## 6. Controls

* **K0** reproduce wave 8: the modulus equation `sigma'' + 3 H sigma' + mu^2 sigma = 0` is linear,
  `l sigma` solves it, `rho -> l^2 rho`; the share is a free constant (sympy + numeric).
* **K1** the textbook CLW scaling point: `Omega_phi = 3(1+w)/lam^2`, for w = 0 and w = 1/3, its
  eigenvalues (stable for `lam^2 > 3(1+w)`), and numeric convergence from scattered initial data.
* **MUTATE** a planted wrong scaling value (`Omega_phi = 4/lam^2` in the matter era) must fail the
  numeric fixed-point check and the Lean mutant must fail to compile.

## 7. Lean

`ATT1.lean` (Mathlib, `lake env lean` in `fable_independent_2026/lean_2026`): the CLW w = 0 scaling
point solves the autonomous equations; `Omega = 3/lam^2 -> r = 3/(lam^2 - 3)`; `r > 3 <-> lam^2 < 4`;
the band's lam^2 interval; F3's fixed point; F2's ratio equation. `ATT1_MUTATE.lean` must fail.

## 8. By-hand guess (written before any code)

F1 is the only clean single-parameter route: the band needs `lam ~ 1.885` (lam^2 ~ 3.555). Because
`r > 3` needs `lam^2 < 4`, the same scalar has no scaling point in the radiation era and dominates it
(w = lam^2/3 - 1): BBN and the CMB fail **whatever constant sets lam**; and a rolling canonical scalar
has c_s^2 = 1, so it is not cold. Expect a handful of forced landings at chance level. F1b needs
w_eff = 0.84 (fails C6); F1c is pinned to F1 by Cassini; F2 cannot fix r (baryons uncoupled: r runs
or is marginal); F3 fails nucleon stability by ~20 orders; F4 renames 5.41 to a mass (wave 8's
5.07 GeV); F5 needs H_I and draws r at random; F6 is not cold. **Guessed lane word: LANDS BUT FAILS
HEALTH OR CMB**, with the landings also numerology-level.

## 9. Departures

Any change after the first number is a labelled departure in `RESULT.md`.
