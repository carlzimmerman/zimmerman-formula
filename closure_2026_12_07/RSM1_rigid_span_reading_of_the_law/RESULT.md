**A: IDENTITIES HOLD (Lean CERTIFIED). B: PARTLY KNOWN (provisional). C1: HEURISTIC ONLY. C2: FAILS. C3: FAILS (menu, none lands). C4: SAME and DUPLICATES. C5: KDL1 C1-C5 and C7 APPLY, C6 does not. D: MOVED. Lane: an exact restatement plus a uniqueness characterisation, not a mechanism.**

# RSM1 RESULT: the rigid-span (Rindler) reading of the law

Order on record: RECORD_CHECK.md (4708afcb86); FROZEN_CRITERIA.md alone (f8d1f3c173); this commit holds Parts A-D.
Not blind (hand expectations stated in the criteria). No departures from the frozen statements (no DEPARTURES.md).
One script fault was fixed before grading: in `rsm1_mechanism.py` the self-check that Milgrom's rule equals
nu = sqrt(1 + 1/y) did not reduce (sympy left sqrt((2y + 1)^2) undenested); it was replaced by the squared form
g^2 = g_N^2 + a0 g_N (residual 0). No graded number moved.

## K0

The record's law (udp1.py line 63) is nu(y) = 1/2 + sqrt(1/4 + 1/y), i.e. g^2 / (a0 + g) = g_N, footings
9.360324825027975e-11 (canonical) and 1.1312035414413022e-10 (alt) m/s^2. MATCHES the brief.

## Part A: identities (`rsm1_identities.py`, exit 0; `--mutate` exit 1)

| id | statement | result |
|---|---|---|
| R1 | g_N = g - g / (1 + 2 L g / c^2) | symbolic 0; numeric 3.8e-15 canonical, 4.6e-15 alt |
| R2 | c^2 / g_d = c^2 / g + 2 L | symbolic 0; numeric 1.6e-13 / 1.5e-13 |
| R3 | g g_d = a0 g_N | symbolic 0 |
| R4 | g_d = a0 g / (g + a0) < a0 | symbolic 0; sup = a0 |
| R5 | s / (c^2 / a0) = 1 / (y nu (nu - 1)); constant iff nu = 1/2 + sqrt(1/4 + C/y) | symbolic; C = 1 is the record's nu |
| R6 | span = L / kappa; span = 2 L iff kappa = 1/2 | symbolic |
| R7 | Rindler: a(X + h) = a / (1 + a h / c^2); redshift and Tolman factor 1 + a h / c^2; string force at the holder m a / (1 + a h / c^2) | symbolic from the worldlines and the Rindler metric |
| R8 | RTS1's W: argmax_p [p g / K - W(p)] = a0 g / (a0 + g) = g_d | symbolic (information) |

R5 table, s(g) / (c^2 / a0) on 1e-3 <= y <= 1e2 (and the brief's metric, max |g_N(rule) / g_N - 1|):

| function | y = 1e-3 | y = 1 | y = 1e2 | range | g_N miss |
|---|---|---|---|---|---|
| record law | 1 | 1 | 1 | exactly 1 | 0 |
| McGaugh 1/(1 - exp(-sqrt y)) | 1.00008 | 1.086 | 220.2 | 1.00008-220.2 | 5.02 % (y = 5.6) |
| standard mu x/sqrt(1 + x^2) | 1.032 | 2.890 | 200.0 | 1.032-200.0 | 29.3 % (y = 0.75) |
| sqrt(1 + 1/y) | 1.032 | 1.707 | 1.995 | 1.032-1.995 | 20.0 % (y = 0.32) |

The brief's 5 % and 29 % are reproduced (5.017 %, 29.276 %). Twins bite: span L misses by 0.49 on both footings; the
rule on McGaugh's nu misses by 0.050.

Lean: `RSM1.lean` (R1, R2, R3, R4, R4_bound, R6_span, R6_half; hypotheses g, c, L, a0 > 0, the law and premise A as
hypotheses) compiles, exit 0, axioms propext / Classical.choice / Quot.sound only, no sorry (`compile.txt`).
`RSM1_MUTATE.lean` (R2 with span L) fails, exit 1, at the planted claim (`compile_MUTATE.txt`).

## Part B: prior art (`PRIOR_ART.md`, provisional)

PARTLY KNOWN. Temperature-difference sources of the MOND force are known (Milgrom astro-ph/9805346; Klinkhamer-Kopp
arXiv:1104.2022) but give nu = sqrt(1 + 1/y), not the record's function. A 2026 unvetted preprint claims
mu = x / (1 + x) from horizon boundary statistics (not a span argument). The rigid-span / added-horizon-distance
reading and the R5 uniqueness statement: NOT FOUND IN THIS SEARCH.

## Part C (`rsm1_mechanism.py`, exit 0)

| test | finding | word |
|---|---|---|
| C1 Tolman | (2 pi k c / hbar)[T_U(g) - T_U(g) / (1 + 2 L g / c^2)] = 2 L g^2 / (2 L g + c^2), identical to R1; the Unruh constant cancels. Postulated: "the baryonic field equals the flat-space Unruh temperature drop across a fixed proper span 2 L of the local rigid frame". No law of physics ties g_N to that drop; the span is free (set to 2 L by premise A). Milgrom's rule is a different function (sqrt(1 + 1/y), 0.062 dex from the law) with kappa 5.789. **C1b:** with the de Sitter (Deser-Levin) temperatures the reading invokes, c H_Lambda = 5.79 a0, g_N moves by up to 99 % (19 % at y = 1, 95 % at y = 100): the flat-Rindler reading drops a term that is not small at galactic fields. | HEURISTIC ONLY |
| C2 Komar | 4 pi r^2 N a = 4 pi G M at every r in Schwarzschild: the flux difference across any span is zero in vacuum. The real redshift excess across s is G M s / (c^2 r (r + s)) -> G M / (r c^2). For M = 1e11 Msun at g_N = a0 (12.2 kpc canonical, 11.1 kpc alt) it is 3.9e-7 / 4.3e-7 against the rule's 1.618: ratio 2.4e-7 / 2.7e-7. The rule is NOT the redshift of the galaxy's own field; it is algebraic in the local g, a statement about a tangent uniform Rindler wedge extended 2.3e6 to 2.6e6 radii, where no field is uniform. | FAILS |
| C3 de Sitter | span = R_dS, 2 R_dS, pi R_dS, 2 pi R_dS give kappa 2.894, 1.447, 0.921, 0.4607; the Deser-Levin / Milgrom rule 5.789. None within 1 % of 0.5. Needed: 5.789 R_dS canonical; alt 4.790 R_dS (rho_DE) or 5.789 c/H0. The span lies beyond the observer's de Sitter horizon on both footings. | FAILS (MENU, none lands) |
| C4 inputs | record: one chosen function (W, equivalently nu) + one scale (kappa = 1/2 FITTED). Span rule: one chosen rule (the span reading) + one length (2 L). R8: the action's K|P| is already g_d, with W's pole at p = a0 being R4's bound, so the span rule restates what the chosen W fixes. | SAME and DUPLICATES |
| C5 KDL1 | C1 VAR APPLIES (the rule holds for every span; a0 -> s a0 symmetry untouched); C2 HYP APPLIES (homogeneous); C3 FOL APPLIES (de Sitter readings give a menu, C3 above); C4 SCL APPLIES (span / R_dS = sqrt(8 pi / 3) / kappa is I1 in another unit); C5 PIW APPLIES (2 L = 2 c / sqrt(G rho) is the G-type weight-0 reading; de Sitter lengths carry odd pi-weight, hence the C3 misses); C6 ONE DOES NOT APPLY (no energy scale added); C7 WAL APPLIES (5.789 is the same decoy, read as span / R_dS). | as listed |

## Part D: the one half

**MOVED.** The one half is restated as "the span is 2 L", L = c / sqrt(G rho), which is KLN1's postulate (horizon
distance c^2 / a0 = 2 vacuum lengths), certified there as equivalent to kappa = 1/2. No stated law produces the 2 or
the bare G rho: the de Sitter native lengths miss (C3), the temperature rules give another function and 5.789 (C1),
the real field gives no span at all (C2). What the candidate adds beyond premise A: a characterisation, not an input
reduction. Among interpolation functions, the record's is the unique one (up to a0) whose rigid-frame span is
independent of g (R5), so one length carries both the form and the scale. The record's chosen W already carries
both with the same one constant (C4), so the count does not drop.

## Kill tests

K1 (R1-R4 fail): no. K2 (a rival with constant span): no. K3 (every Part C reading HEURISTIC or FAILS): YES, so the
lane's word is restatement / heuristic, not mechanism. K4 (D not FIXED): YES.

## What this does and does not show

It shows, as exact algebra certified in Lean, that the law with kappa = 1/2 can be written as "the extra field is the
total field as seen from a point 2 L farther up the local rigid (Rindler) frame", equivalently 1 / g_d = 1 / g + 1 / a0,
and that no other common interpolation function has a fixed span. It does not show why baryons would source that
difference, why the span is 2 L, or why a span 5.8 de Sitter radii long (beyond the horizon, about 2.5e6 galaxy radii)
should act on a galaxy. An exact restatement is not a derivation. kappa = 1/2 stays FITTED. Nothing is adopted.

kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
