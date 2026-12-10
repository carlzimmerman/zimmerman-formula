# BST1 RESULT: self-consistency does not fix kappa, X or L*

**Verdict, in plain words.** I wrote 18 distinct self-consistency closures before solving any of them (with variants, 49 counts
per footing). In each, form B's own outputs must reproduce its inputs:
- the phantom census against the cold share;
- the background against the law;
- a body's own field against its screen;
- variational, stability and energy-condition closures.

**None of them fixes a fitted constant.**

| constant | canonical | alt | why |
|---|---|---|---|
| kappa | **NUMEROLOGY-LEVEL** | **NUMEROLOGY-LEVEL** | One closure lands: "a0 equals the Hubble cell's own Newtonian field from all matter", kappa = sqrt(2 pi/3) Omega_m, giving 0.551 / 0.456. On alt, one census variant also lands. But a random closure of the same form lands in [0.30, 0.70] 16-18 % of the time (p_glob 0.96 / 0.97). |
| X | **NO CLOSURE** | **NO CLOSURE** | 0 of 19 conditions land within Planck's 5.36 +- 0.05, or even within 2 sigma. The phantom census is a link with a free cutoff, not a closure: it spans 2.3 dex. |
| L* (form B) | **NO CLOSURE** | **NO CLOSURE** | Every body-keyed closure gives L = c r_M(M). Pal 4 needs c >= 3.3, and the closures give c = 1 to 2. The Sun and Pal 4 need disjoint coefficients, so no universal body-keyed L* exists. |
| Sun-keyed length (MUT1 member's window, beside) | NUMEROLOGY-LEVEL | NO CLOSURE | sqrt 2 r_M(Sun) = 0.0546 pc lands in the canonical window, with p_glob 0.70. |

The new mathematics tried here (fixed points of the law's own phantom against the cold share) closes at isolated
values. They are the wrong values: X* = 1.20 / 1.31 (bootstrap cell), 1.85 / 1.97 (self-consistent background) and
0.618 (onset), where the CMB says 5.36.

kappa = 1/2 and 5.41 stay FITTED. 5.41 is read as a free initial condition (Carl's decision 2026-12-10). L* stays
POSTULATE-FITTED.

Lane BST1, 2026-12-10. Carl's decision (2026-12-10). Criteria `FROZEN_CRITERIA.md` were committed alone (local
edaba5679c) before any script or computed number. There was one main run (`bst1.py` -> `bst1.out`, `bst1.json`) and its
MUTATE twin (`bst1_MUTATE.*`). Peak RSS was 0.36 GB. No network. Footings were never pooled. Cold dark energy is a
gravitating field component. **Information only. Adopts nothing. Changes no gate word.**

## 1. The closures and their solutions (kappa = 1/2 unless solving for kappa)

| id | equation (frozen) | canonical | alt | isolated? | lands? |
|---|---|---|---|---|---|
| a1 x12 | X = phantom census of halos (Sheth-Tormen, cut at R_200m x {1,2,5,10}, mean spacing, or the EFE radius; f_ret 1 or 0.5) | X(1/2) 4.18 to 769; kappa(X = 5.364) 2.7e-5 to 0.81 | X 4.61 to 845; kappa 2.2e-5 to 0.67 | a link with a free cutoff; 2.3 dex census spread | kappa: alt EFE f_ret 0.5 (0.671) only; X: none |
| a3 | X = nu(S Omega_b / kappa_eff) - 1 (Hubble cell); exact inverse kappa_eff = S Omega_b X (X + 1) | X 1.96; kappa 2.94 | X 2.20; kappa 2.43 | yes (one equation, two unknowns) | no |
| a4 | X = nu(1) - 1 (census at onset) | 0.618 = (sqrt 5 - 1)/2 | same | yes, and free of constants | no (factor 8.7 low) |
| a5 | X = nu(S (1 + X) Omega_b / kappa_eff) - 1 (bootstrap: the cold share gravitates) | X* 1.200, unique, stable (map slope -0.35); kappa(5.364) 18.7 | X* 1.312, unique, stable (-0.36); kappa 15.5 | **yes: a genuine isolated fixed point** | no |
| b1 | dOmega_m/dN = -3 Omega_m (1 - Omega_m) | fixed points 0 (stable), 1 (unstable); X absent from the flow | same | no | no |
| b2 | d ln y_H / dN = -3 + (3/2) Omega_m = 0 | root Omega_m = 2, outside [0, 1] | same | no root | no |
| b3 | X = nu(y_H(H)) - 1 with H^2 from P10 (omega_b, omega_L held) | X 1.850, h 0.612 | X 1.965, h 0.614 | yes | no |
| c1 = c6 | M_ph(<L) = M, i.e. g(L) = a0: y = 1/2, L = sqrt 2 r_M | Sun 0.0546 pc; Pal 4 9.45 pc | Sun 0.0496; Pal 4 8.60 | yes, c = 1.414 | Sun canonical (MUT1 window) only |
| c2 | the phantom's energy in the body's field = the body's binding energy | Sun: log10 L/pc = 4.5e5 (absurd); Pal 4 0.37 pc | Sun 4.1e5; Pal 4 0.31 pc | formally yes | no |
| c3 | F((y nu)^2) = y^2 (local field-energy equality) | F - y^2 > 0 for all y (min 6.7e-13 at y = 1e-8) | same | **no root** | no |
| c4 | excess law field energy inside L = Newtonian field energy outside L | c = 1.986: Sun 0.0767 pc, Pal 4 13.3 pc | Sun 0.0697, Pal 4 12.1 | yes | no |
| c5 | g_N(L) = a0: L = r_M | Sun 0.0386, Pal 4 6.68 | 0.0351, 6.08 | yes | no |
| d1 x2 | dE/dkappa = 0 (on-shell field energy, Hubble cell and census) | monotone increasing over 1e-3 to 1e3 | same | no stationary point | no |
| d2 | d(x mu)/dx = x(x + 2)/(1 + x)^2 = 0 | no positive root (sympy) | same | no | no |
| d3 | phantom density = 0 at finite y (point mass, uniform sphere) | strictly positive (no sign change over y 1e-8 to 1e8) | same | no | no |
| d4 | a0 = (4 pi/3) G rho_m c/H0: kappa_eff = S Omega_m | **kappa 0.551** | **kappa 0.456** | yes | **yes** (kappa) |
| d4 as an X link | X = kappa_eff / (S Omega_b) - 1 at kappa = 1/2 | 4.81 (11 sigma low) | 6.02 (13 sigma high) | yes | no |
| d5 | kappa_eff = S Omega_b | 0.086 | 0.071 | yes | no |

Here S = sqrt(2 pi/3), y_H = S Omega_b / kappa_eff, and r_M = sqrt(G M / a0).

Sympy checks:
- nu(1/(X(X+1))) - 1 - X = sqrt((2X+1)^2)/2 - 1/2 - X = 0 for X > 0 (printed unsimplified in `bst1.out`).
- nu(1) - 1 = (sqrt 5 - 1)/2.
- The b1/b2 fixed points.
- d2's derivative.

**The phantom census (a1) is a link, not a closure.** Phantom mass grows linearly with radius outside r_M, so the census
is set by the cutoff. The cutoff is a free length. At kappa = 1/2:
- X runs from 4.2 (EFE cut, half the baryons retained) to 845 (mean-spacing cut), a spread of 2.3 dex;
- the kappa that would give 5.364 runs over 4.6 dex.

The census's own uncertainty therefore exceeds the X window by a factor of about 300 in log width. A census cannot
fix X or kappa unless a third postulate fixes the cut. The EFE-cut variant is closest, but its ambient field g_e is a
data input (EFH1), and f_ret is free.

**How (b) differs from ATT1.** ATT1 added a scalar or exchange sector and asked whether it drives the cold-to-baryon
ratio to an attractor. b1-b3 add nothing:
- b1: form B's own conserved-charge background has no fixed point at finite r.
- b2: the law's Hubble-cell field never stops falling, since d ln y_H / dN <= -3/2.
- b3: the self-consistent background does have a unique fixed point, but at X ~ 1.9.

## 2. Look-elsewhere

**Counts per footing:**
- kappa: 18 conditions (a1 x12, a3, a5, d1 x2, d4, d5);
- X: 19 (a1 x12, a3, a4, a5, b1, b2, b3, d4 link);
- L*: 12 (c1-c6 x Sun, Pal 4).

**Null:** 1e5 randomised closures of the same complexity per class (seed 20261210), plus N2: 1e4 random windows of the
same log-width.

| constant | footing | landings | p_single | p_glob | p_N2 | word |
|---|---|---|---|---|---|---|
| kappa | canonical | 1/18 | 0.164 | 0.960 | 0.757 | NUMEROLOGY-LEVEL |
| kappa | alt | 2/18 | 0.181 | 0.972 | 0.123 | NUMEROLOGY-LEVEL |
| X | canonical | 0/19 | 0.00097 | 0.018 | (1) | NO CLOSURE |
| X | alt | 0/19 | 0.00206 | 0.038 | (1) | NO CLOSURE |
| L* form B | canonical | 0/12 | 0.146 | 0.850 | (1) | NO CLOSURE |
| L* form B | alt | 0/12 | 0.145 | 0.848 | (1) | NO CLOSURE |
| Sun MUT1 window (beside) | canonical | 2/12 (c1 = c6, one root) | 0.097 | 0.705 | 0.035 | NUMEROLOGY-LEVEL |
| Sun MUT1 window (beside) | alt | 0/12 | 0.026 | 0.268 | (1) | NO CLOSURE |

- **kappa.** The window is a factor of 2.3 wide, so about one random closure in six lands in it. d4 (kappa = sqrt(2 pi/3)
  Omega_m) is the old cosmic-coincidence relation a0 ~ c H0 Omega_m written as a fixed point. It lands, but at the
  null's base rate.
- **Universal body-keyed L\*.** The coefficient c = L/r_M would have to lie in two ranges at once:
  - canonical: the Sun needs 1.30-1.66 and Pal 4 needs 3.26-40.5;
  - alt: the Sun needs 1.60-1.91 and Pal 4 needs 3.77-44.5.
  - Neither footing's ranges overlap. Pal 4's mass range (1.84e4 to 6e4 Msun) moves its lower edge only to 2.3-2.7,
    still disjoint.
  - This is the same split HFX1 met when it used two bodies' r_M as two universal lengths.
- **Information only.** c4's energy balance gives c = 1.986. On alt that puts the Sun at 0.0697 pc, 0.7 % from HFX1's
  zero-fit erf screen at 2 r_M(Sun) = 0.0702 pc. It lies outside the frozen MUT1 window (0.0560-0.0671 pc). It is not
  a landing and not a derivation. It is an energy-balance reading of HFX1's "about 2 r_M".

## 3. Controls

- **K0 PASS.** a0_alt = 1.1312035414e-10 and a0_can = 9.3603248250e-11 match PD1's committed footings (relative error
  <= 2.2e-16), both by the closed form and by kappa c sqrt(G rho). Z = 5.7888100365. a0kit imports.
- **K1, recovery PASS.** The planted toy (X_toy = 2.1956 from (a3) at kappa = 1/2, alt, 1 % window) recovers kappa = 0.5
  exactly. MUTATE plants kappa = 1/3 and recovers 1/3.
- **K1, DERIVED clause FAILS.** The planted exact hit reads p_glob 0.044 and p_N2 0.025, so NUMEROLOGY-LEVEL. With 19
  X-conditions and a 1 % window, the null can say DERIVED only if a single random closure lands with p_single < 5.3e-4.
  So the frozen null cannot certify even a true closure of this complexity. As frozen, BST1's words are capped below
  DERIVED. **The cap changes no word.** X and L* have no landing at all. kappa's landings sit at p_single 0.16-0.18,
  above 0.01 even for a single condition.
- **MUTATE (law -> Newton, nu = 1).**
  - Every phantom-based condition loses its solution: a1 (X = 0, no kappa), a3, a4, a5, b3 (X = 0), c1, c2, c4 (no
    root) and c3 (identity, not isolated).
  - The law-free conditions keep their roots: c5, c6 (under Newton g = a0 is y = 1), d4 and d5. The frozen file
    expected c5 and c6 to be lost (DEPARTURES D2).
  - d1 stays monotone. MUTATE's kappa tally falls to 1/18 on alt (the census landing is lost).
  - Outputs are in `bst1_MUTATE.out` and `bst1_MUTATE.json`.

## 4. What this closes, and what stays open

- **Closed (BST1 class).** Self-consistency of form B's own phantom against its cold share, background or screen:
  - X: four isolated fixed points exist (a4, a5, b3, and a3 given kappa). All are below 2.2. None is 5.36.
  - kappa: the only landings are at base rate.
  - L*: no universal body-keyed length exists.
- **Not tried (counted as open):**
  - the census at z > 0 with evolving structure;
  - a time-dependent marginal-stability (Jeans) boundary of the coupled background;
  - entropy extremisation of structure over kappa;
  - a census from the record's own CFG S0 boxes (this lane used a Sheth-Tormen census on the reference linear
    spectrum).
  - The census's 2.3 dex spread makes it unlikely that any of these would turn a link into a closure without a new
    postulate for the cut.
- **Lean:** nothing is DERIVED, so there is no `[[lean_lib]] BST1` block and no lakefile edit. The exact algebra (a3's
  inverse, a4, b1, b2, d2) is checked in sympy in `bst1.py`.

Assumed:
- MUT1's and HFX1's windows as given.
- The Sheth-Tormen census on an EH98 reference spectrum, as the stand-in for the theory's structure (P10 makes the
  linear background identical at this order).
- M_Pal4 = 3.0e4 Msun (range 1.84e4 to 6e4).
- Planck 2018 densities.
