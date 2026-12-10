# ATT1 RESULT — can the charge share be an attractor?

**Verdict: LANDS BUT FAILS HEALTH OR CMB. No attractor derives the share. Every forced-constant landing
is at chance level (numerology).** G0b stays a FAIL. Adopts nothing, changes no gate word; kappa = 1/2
and 5.41 stay FITTED. Criteria: `FROZEN_CRITERIA.md` (committed alone first, local bc5f553f31).

In plain words: the only kind of attractor that sets a dark-to-baryon ratio by itself is a scalar that
"tracks" the expansion rate. That scalar is not cold (it does not clump), and to give a ratio as big as
5.4 it must dominate the radiation era, which BBN and the CMB rule out — whatever constant is chosen.
Every other route either lets the ratio keep its starting value, needs a new number (a mass, the
inflation scale), or needs baryons to turn into dark matter ~10^18 times too slowly to ever settle.

## 1. Families

| id | family | forced landings (alphabet 1421 values) | null mean | p | gates failed | word |
|---|---|---|---|---|---|---|
| F1 | CLW exponential scalar tracking via H: `r = 3/(lam^2-3)` | **0** (band needs lam in [1.8831, 1.8903]) | 0.99 | 1.00 | C1 cold; C2/C3/C6 in every history | NO ATTRACTOR LANDS |
| F1b | universal coupling, phi-MDE: `Omega = 2 beta^2/3` | 1 (beta = 1 + 1/8) | 1.80 | 1.00 | C1, C5, C6 (w_eff = 0.84) | LANDS BUT FAILS |
| F1c | Amendola scaling, scalar coupled to baryons `(beta_b, lam)` | 4 | 6.48 | 0.98 | C1, C5 (smallest beta 0.125 vs Cassini 0.0042) | LANDS BUT FAILS |
| F2 | form B's modulus with `mu(phi)` (cold-sector coupling), baryons uncoupled | no attractor in r | – | – | – | NO ATTRACTOR LANDS |
| F3 | baryon <-> cold exchange: `r* = g_b/g_d` (stable) | 14 | 17.8 | 0.88 | C7 nucleon stability | LANDS BUT FAILS |
| F4 | pre-BBN chemical equilibrium: `r = c m_d/m_p` | needs a new mass (5.07 GeV at c = 1) | – | – | – | NO ATTRACTOR LANDS (renames, as wave 8) |
| F5 | stochastic-spectator equilibrium of the modulus | needs H_I (new number) | – | – | – | NO ATTRACTOR LANDS |
| F6 | cold density tied to rho_DE (a0's origin / khronon) | not cold (w = -1); r would run by 1101^3 | – | – | C1 | NO ATTRACTOR LANDS |

Lane word by the frozen order: **LANDS BUT FAILS HEALTH OR CMB** (F1b, F1c, F3). Every landing count is
at or below the null's mean (p 0.88-1.00), so the landings are numerology-level as well. No family
derives the share.

## 2. The findings that carry the verdict

* **F1 structural no-go (certified in Lean, `no_lam_both`).** The matter-era scaling ratio
  `r = 3/(lam^2 - 3)` exceeds 3 exactly when `lam^2 < 4`; a radiation-era scaling point exists exactly
  when `lam^2 > 4`. So the measured share forces the scalar onto its scalar-dominated branch in the
  radiation era (w = lam^2/3 - 1 = 0.185). Full histories at the record's lam = 1.8853 (radiation +
  baryons + scalar from z = 1e12):
  * scalar started tiny: BBN fine (Omega_phi = 0.004 at z = 4e9), but it then dominates —
    Omega_phi = 0.9998 at z = 1100 and r = 8655 (z = 1100), 1579 (z = 50): **never reaches the band**
    in time (the "attractor" is too slow to be one);
  * scalar started big: r = 5.4067 at z = 1100 (in the band), but Omega_phi = 0.95 at BBN.
  Either way it fails, and a canonical rolling scalar has c_s^2 = 1 (not cold: fails C1 by six orders
  under the generous 1e-6 line). The band is 0.38 % wide in lam and no forced expression hits it.
* **F2 — the natural extension of the record's own sector does not fix r.** With baryons uncoupled,
  `d ln r/dN = sqrt6 C x` has no r on the right side (Lean `f2_ratio_rate`). Numerically,
  `d ln r_final / d ln r_init = 0.990-1.000` in all 6 runs (C = +-0.05, 0.2; lam = 3, 10): the
  final ratio remembers the initial ratio (an attractor would give 0). Any r is still a solution,
  exactly like wave 8's scale invariance.
* **F3 — the exchange attractor exists but cannot be reached.** `r* = g_b/g_d` is a stable fixed point
  of `dr/dN = (1+r)(g_b - g_d r)` (Lean `f3_fixed`, `f3_slope_neg`). Late baryon -> dark conversion
  is bounded by invisible nucleon decay (>= 1e29 yr): `g_b <= 1.45e-19`, so relaxing to r* takes
  `>= 5.8e18` e-folds; about 22 exist since BBN (Lean `f3_relax_slow`). If the exchange is only early
  (thermal), it becomes F4, which renames 5.41 into a mass.
* **F5.** With wave 8's `sigma0 = 3.13e16 eV` and `mu = 1e-22 eV`, the equilibrium needs
  `H_I = 4.0e-3 eV` and `4.8e39` e-folds to equilibrate; the result is a distribution, and our patch's
  `sigma^2/<sigma^2>` is a draw with 68 % range 0.041-1.97 — a spread of ~50x in r, not a value.
  (Its isocurvature, P_S ~ 1.7e-39, is harmless; the failure is that the value is a new number and
  random.)

## 3. The look-elsewhere count (what a forced "hit" is worth)

Alphabet: 9 atoms {1, 2, 3, 4, 6, 8, pi, kappa = 1/2, Z = 2 sqrt(8 pi/3)}, 4 unary ops, 4 binary ops:
28 unary values, **1421 distinct positive expressions**. The 14 F3 values in the band include
`3 + sqrt(Z) = 5.40599` (0.02 % from the record's 5.4070), `4 + sqrt2 = 5.41421`, `3 + sqrt6`,
`sqrt3 pi`, `Z - 1/2`, `16/3`. The null (pi, kappa, Z replaced by random forced-looking numbers, 2000
draws) puts **17.8 values in the band on average; the real alphabet has 14 (p = 0.88)**. Near 5.4 the
alphabet has ~54 values per unit, so a value within 0.02 % of 5.407 turns up by chance in about one
alphabet in nine; and the record's 5.4070 is itself only known to 1.2 % (Planck 5.364 +- 0.065), so a
0.02 % match carries no weight. `3 + sqrt(Z)` is numerology, recorded so nobody re-finds it as news.

## 4. Controls

| control | result |
|---|---|
| K0 wave 8 scale invariance (sympy: EOM linear; numeric: amplitude x3 -> rho x 9.000000) | PASS |
| K1 CLW scaling `Omega = 3(1+w)/lam^2` (sympy residuals 0; lam = 4, 2.5 at w = 0 and lam = 4, 6 at w = 1/3; eigenvalues max Re -0.75 / -0.5; 20 scattered starts each converge to 1e-9) | PASS |
| MUTATE planted `Omega = 4/lam^2` at w = 0 (`att1.py --mutate`) | K1 FAILS as it must (`att1_MUTATE.json`) |
| Lean `ATT1.lean` (CLW fixed point, Omega, ratio, r > 3 <-> lam^2 < 4, radiation scaling <-> lam^2 > 4, `no_lam_both`, F2 rate, F3 fixed point / stability / relax bound, lane word) | exit 0 |
| Lean `ATT1_MUTATE.lean` (Omega = 4/lam^2) | exit 1 |

## 5. Gate C8 (record untouched)

All families are background-only additions or no-gos; none changes rules 5 and 6 or the galaxy law.
Nothing is adopted, so nothing is changed.

## 6. By-hand guess vs result

Guess: LANDS BUT FAILS HEALTH OR CMB, landings numerology-level, F1 failing BBN/CMB whatever lam.
Result: the same word. One miss: the guess expected a handful of forced F1 landings; there are none
(the band is 0.38 % wide in lam). The F1 no-go does not depend on that.

## 7. Departures

* **D1** (after the first run): F1's gates were first read from the "tiny scalar" history only; they
  are now read from both early histories (a member passes only if one history passes C2, C3, C6 and
  lands). F1's word is unchanged (0 landings) and so is the lane word.
* **D2** (after the first run): the expressions behind each hit are named in `att1.json`
  (`named_hits`), for information. No count changed.

## 8. What would change the verdict

A cold (clustering) sector whose equations see rho_b or H in a way that fixes r before BBN without a
new dimensionful number — none of the frozen families does it. The honest reading stays wave 8's: the
share is a boundary condition; turning it into an attractor costs either health/CMB (F1, F1b, F1c),
reachability (F3), or a new number (F4, F5).

## Files

`FROZEN_CRITERIA.md`, `att1.py`, `att1.json`, `run.out`, `att1_MUTATE.json`, `run_MUTATE.out`,
`ATT1.lean`, `ATT1_lean.out`, `ATT1_MUTATE.lean`, `ATT1_MUTATE_lean.out`. No network; no data fetched.
