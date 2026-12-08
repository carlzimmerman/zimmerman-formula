# SFR1 RESULT: SFA1's filter lifted into C5 (khronon-QUMOND)

**G8, as frozen: NOT EVALUABLE on both footings, every member (two frozen controls, KN and KL, failed). Beside it (D1-D3):
NO GHOST, but UNSTABLE, for every member (GA, Y1, P2, P4) on both footings at every health point (6.49 / 7.50 kAU,
6.978 kAU both, 6.732 / 7.105 kAU). G4 PASSES, G5 PASSES, G9 PASSES on both footings.**

The briefed expectation holds for the kinetic form alone and fails for the dynamics. The khronon's kinetic form is
F H0 F, congruent to unscreened QUMOND's H0, so there is no ghost. Its potential term, the clock's charge rho~ (the
filtered phantom density), is not filtered. Wherever rho~ < 0, the growth rate is sqrt(|rho~|/w)/F^(k). That is bounded
without the filter and unbounded with it: exp(k^2 ell^2/2) for GA, (1 + k^2 ell^2/p)^p for Pp. rho~ < 0 does occur in
every external field: it is the linear external-field quadrupole lambda d_zz phi_N in the equatorial band, from about
4 ell outward. Congruence (Sylvester) protects the inertia of H, not of the pencil (V, H).

Context:
- Criteria: origin 459b57dfed (local 592b4441b4), committed alone. Addendum A1 and its extension: local 970ab81c89,
  820ae5fef5, committed before any A1 number. Departures D1-D4: `DEPARTURES.md`.
- Inputs: SFA1 (criteria 7cec1814ec, RESULT 447d7c8bc8, A1 a2a5616b43, as relayed; directory read only), GMA1 (1dcad32558),
  TWA1 (14f59ad442).
- kappa = 1/2, 5.41 and ell FITTED. Adopts nothing. Changes no gate word. Footings never pooled. No particle is used.

## Derivations (`sfr1_derive.out`)

| item | result |
|---|---|
| D1 placement | F in W only reproduces SFA1's Phi = phi_N + F m F phi_N. F also in the mixing term is a field redefinition (psi = F chi) and gives back the UNFILTERED law. So the mixing \|grad(dPhi - xi-dot - dchi)\|^2 stays unfiltered. |
| D2 kinetic form | k^2 w F^2 (mu_K = 0), i.e. F H0 F. Random-matrix identity to 5e-15. Inertia(F H0 F) = inertia(H0) for any nonsingular symmetric F, even an indefinite one. With mu_K: GMA1's formula with w -> w F^2, which tends to mu^2 at large k. |
| D3 degrees of freedom | The leaves' Laplace-Beltrami operator has no d/dt (sympy, general gamma_ij(t, x)). The P2 local form has a zero velocity Hessian in (chi, u_j, lambda_j, Phi). GA's F is an entire function of D^2 alone. So: no new DOF, no Ostrogradsky mode. F^ > 0 for every member. |
| D4 pencil | omega^2 = rho~ / (w F^2). For rho~ < 0 it goes to -infinity as k -> infinity for every low-pass member, and stays finite (-rho~/w) unfiltered. |
| D5 the pointer on poles | No member adds a pole in omega or at real k. The auxiliaries are omega-independent. Pp's F^ poles at k^2 = -p/ell^2 are static Yukawa lengths ell/sqrt(p), not modes. GA's F^ is entire with no zeros. In both cases 1/F^2 is entire, so omega^2 has no pole. The difference is growth: GA's exp(k^2 ell^2) is worse than Pp's k^(4p). |

## Controls

| control | word | evidence |
|---|---|---|
| KI(a), F -> identity on GMA1's own K1 cell | PASS | R_T 0.4186731268, equal to GMA1's stored part (rel 0) |
| KI(b), F = 1 on SFR1's grid | PASS | R_T / w(ell) - 1 = 3.9e-4 / 3.7e-4 |
| KC, congruence | PASS | negative count of (H_F, L) = that of (H0, L) = 0 in all 32 B1 cells and all A1 cells |
| KG, planted negative filter | PASS | single-filter form: 22 negative modes (the band holds 22). The double form F H0 F with the same F^ has 0. A negative F^ cannot ghost the double form; only F^ = 0 would degrade it |
| KN | **FAIL as frozen** | the trial is under-resolved. D1: sign and count are grid-independent |
| KL | **FAIL as frozen** (46-124 %) | the filter spreads the inner charge. D2: the unfiltered density matches linear theory to 2 % |
| MUTATE (filter dropped from the kinetic form) | changes the word beside | UNSTABLE -> HEALTHY (bounded rate). The frozen word stays NOT EVALUABLE in both runs |
| Lean | as required | `SFR1.lean` exit 0; `SFR1_MUTATE.lean` (one rho~ sign flipped) exit 1 |

## Numbers

**B1, isolated 1 Msun** (`sfr1_modes.out`): every member, l = 0-3, both footings:
- R_T > 0, negative count 0, V >= 0;
- rho~ in [7.4e-29, 8.2e-26] s^-2 (canonical);
- Y1's omega^2_min is +6e-30.

The isolated star alone would read HEALTHY.

**B2, 1 Msun in the Galactic field** (Sun 2.32e-10, binaries 1.9e-10). Minimum of rho~ on 4-12 ell, Sun, N 128
(`sfr1_departures*.out`), in s^-2:

| footing | GA | Y1 | P2 | P4 |
|---|---|---|---|---|
| canonical, ell 6.49 kAU | -3.22e-28 at 4.3 ell | -1.08e-28 at 5.5 ell | -1.07e-28 | -1.09e-28 |
| alt, ell 7.50 kAU | -2.35e-28 | -7.8e-29 | -7.8e-29 | -7.9e-29 |
| GA at 6.978 kAU (A1) | -2.59e-28 can | -2.92e-28 alt | | |
| GA at 6.732 / 7.105 kAU (A1b) | -2.89e-28 can | -2.77e-28 alt | | |

In every row the band is equatorial and covers 55-57 % of that shell.

Growth times at the frozen shell's minimum. The rows are the same for GA at every health point:

| | GA, canonical, Sun |
|---|---|
| unfiltered (C5 at S = 1) | 1.0 Myr |
| filtered, k ell = 1 | 0.6 Myr |
| filtered, k ell = 10 | 2e-16 yr |
| filtered, k ell = 100 | 0 to double precision |
| with mu_K at P9 (rate grows as k), k ell = 1000 | 5.7e4 yr |

Y1 at k ell = 100 gives 390 yr.

**G4, G5, G9** (`sfr1_modes.out`; scaling with generous constants):

| row | bound | line | word |
|---|---|---|---|
| G4 | \|c_T - 1\| <= 1.1e-40 / 1.3e-40 | 7e-16 | PASSES |
| G5 | slip <= 9.9e-8 | 2.3e-5 | PASSES |
| G9 | alpha_equiv <= 7.0e-12 / 6.1e-12 (filtered phantom acceleration at 1 AU 4.2e-15 / 3.6e-15 m/s^2); A1 points 4.5e-12 to 5.1e-12 | alpha2 4e-7, alpha1 1e-4 | PASSES |

## Caveats

- The unfiltered comparison is itself a finding, as information: C5 at S = 1 in an external field already has a
  bounded khronon growth of about 1 Myr in the negative-charge band. This uses GMA1's linear system and is not checked
  against form B's own G8 package. The filter turns that bounded rate into an unbounded one (Hadamard ill-posed).
- Scope of the method:
  - NR weak field, linear modes;
  - B2 is WKB on a computed sign map, not a global solve;
  - mu_K = 0 is primary. P9 is information, still unbounded.
- G4, G5, G9 are scalings with stated constants, not a full PPN derivation.
- H3 is carried from the record (criterion B; A FAILS beside).
- R_T values for the filtered forms are not grid-converged. Only their sign and the negative counts are used.
- What would change the word (information): a filter on the clock's charge term as well. That needs its own action and
  criteria; the tilt term comes from Q, not from W. Or a reason rho~ cannot be negative, and none exists in an external
  field.

## Files

| file | what it holds |
|---|---|
| `SFR1_CRITERIA.md`, `SFR1_ADDENDUM_A1_CRITERIA.md`, `DEPARTURES.md` | criteria, addendum, departures |
| `sfr1_derive.py`, `.out`, `.json` | D1-D5 |
| `sfr1_modes.py`, `sfr1_modes.out`, `sfr1.json` | B1, B2, controls, G4 / G5 / G9 |
| `sfr1_modes_MUTATE.out`, `sfr1_MUTATE.json` | MUTATE |
| `sfr1_modes_A1.out` / `_A1b.out`, `sfr1_A1*.json` | addendum points |
| `sfr1_departures*.py`, `.out`, `.json` | D1-D3 |
| `SFR1.lean`, `SFR1_lean.out`; `SFR1_MUTATE.lean`, `SFR1_MUTATE_lean.out` | exit 0 / exit 1 |
