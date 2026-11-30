# D4F1 frozen criteria: is D = 4 forced, and if so, does that make kappa = 1/2 a derivation?

Frozen 2026-11-30, committed alone before any script or number of this lane exists. Never edited; any change is a new
dated section in AMENDMENTS.md, marked "before any graded number" or POST HOC. A derivation search under
`campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_CAMPAIGN_RULES.md`. kappa = 1/2 and 5.41 FITTED. Cold dark
energy is a gravitating field component, never a particle. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## 0. Why

KPE1 (closure_2026_11_30/KPE1_kappa_premise_engine, result c4b8ec28d4) found that every exact kappa = 1/2 in its
2562-premise grammar goes through Newton's force constant: bare G (premise A) or the force-law coupling
c7(D) = 8 pi (D-3) / ((D-2) Omega_{D-2}), which equals G only at D = 4. It named two ways forward: a reason the a0 sector
sees Newton's force constant, or a reason D = 4 is forced. The owner asked for the second.

The record has one D = 4 selector, H043 (hy4_push/H043_dimension_scan.py): with the deep law g^2 = a0 g_N held fixed in
every D, flat rotation curves and the BTFR slope exclude D != 4. It used SPARC data (door D193 of H050 asks for a
data-free version). D4F1 (i) collects data-free forcing arguments, each graded in general D with its assumption named,
and (ii) asks the question that matters for kappa: once D = 4 is forced, is kappa = 1/2 then determinate, or is the
D = 4 grammar still a menu?

## 1. Part 1: forcing arguments (fixed now; each a sympy statement in integer D >= 3)

| id | argument | assumption it rests on | expected kind |
|---|---|---|---|
| F1 | gravitational waves carry D(D-3)/2 > 0 polarisations | gravity propagates (GW170817 is qualitative support, not an input) | lower bound |
| F2 | the Newtonian limit of G_ab = 8 pi G T_ab exists and attracts: Poisson coupling 8 pi (D-3)/(D-2) > 0 | GR has a Newtonian limit (no local gravity in D = 3) | lower bound |
| F3 | Lovelock: Einstein-Hilbert plus Lambda is the unique second-order metric theory; the Gauss-Bonnet term is dynamical iff D >= 5 | uniqueness of the gravitational action | upper bound |
| F4 | Ehrenfest: circular orbits under F ~ r^-(D-2) are stable iff D - 2 < 3 | stable bound Kepler orbits exist | upper bound |
| F5 | deep-MOND scale invariance (Milgrom: (t, r) -> lambda (t, r) sends g -> g / lambda) with the deep law g^2 = a0 g_N held fixed: g ~ r^-(D-2)/2 must equal r^-1 | the framework's deep law keeps its geometric-mean form in every D, and is scale invariant | exact (framework-native, data-free form of H043) |
| F5' | the same with the scale-invariant deep law written for general D, g^(D-2) = a0^(D-3) g_N | scale invariance only | expected: no selection (reported, not a forcing) |
| F6 | Huygens: sharp propagation of massless waves iff D - 1 odd and >= 3 | signals do not leave tails | parity (D even) |
| F7 | Maxwell / Yang-Mills: the F^2 action is conformally invariant and the gauge coupling dimensionless iff D = 4 | classical scale invariance of the gauge sector | exact |

**Part 1 words.**
- **D = 4 FORCED (CONDITIONAL)**: at least one pair (lower bound, upper bound) or one exact argument gives D = 4 alone.
  Every such route is listed with the assumptions it needs. "Conditional" is part of the word; none is assumption-free.
- **D NOT FORCED**: no route gives D = 4 alone.
- Each argument separately: LOWER BOUND D >= n / UPPER BOUND D <= n / EXACT D = n / PARITY / NO SELECTION, computed.

## 2. Part 2: does forcing D = 4 make kappa = 1/2 determinate?

With D = 4 granted, the S3 wall that voided KPE1's 13 D-TUNED hits is answered. The rules (section 4, determinacy)
still need the route to give one value. Part 2 re-evaluates KPE1's grammar at D = 4 (KPE1's kpe1.py imported, not
copied, grammar unchanged) in three nested restrictions, each fixed now:

- **R0** the full grammar at D = 4 (2562 premises): count of distinct kappa values, share equal to 1/2.
- **R1** premises whose coupling is one a forcing argument itself uses: F2 uses c1 (Poisson), F4 and F5 use the
  Newtonian force law (c7, equal to c0 at D = 4), F3 uses the Einstein equation (c2, c3, c4, c5). No dressing.
- **R2** the coupling the a0 sector itself uses. The framework's deep law is built on g_N = G M / r^2 (Newton's force
  constant; H043's "Newtonian field"; the BTFR v^4 = G M a0). So R2 = c7 with every conversion V1-V7, no dressing.
  The option space Omega of R2 is its 6 conversions, equal weights.

**Part 2 words (frozen).**
- **DETERMINATE 1/2**: under R2, every admissible conversion gives 1/2, or a forcing argument also selects one
  conversion that gives 1/2 (the selecting argument must be named in this file: none of F1-F7 involves a horizon, a
  temperature or a ball, so the expected answer is that none selects).
- **MENU AT D = 4**: R2 holds more than one value. Reported: the values, the share equal to 1/2, and the missing
  premise stated as one sentence (which conversion would have to be chosen, and why nothing chooses it).
- **COUPLING SUPPORTED**: TRUE if R2's coupling (Newton's force constant) is the one the a0 sector demonstrably uses in
  the record's deep law, as stated above; reported beside the word, it is not a derivation.

## 3. Known answers (all must pass, else NOT EVALUABLE)

- KA1 F1: D(D-3)/2 = 0, 2, 5 at D = 3, 4, 5.
- KA2 F2: Poisson coupling 0 at D = 3, 4 pi at D = 4.
- KA3 F3: Gauss-Bonnet dynamical at D = 5, topological at D = 4 (the order-k Lovelock term is dynamical iff D > 2k).
- KA4 F4: effective potential L^2/(2 r^2) - k / r^(D-3) has a minimum at D = 4 (Kepler) and none at D = 5 (inverse cube).
- KA5 F5 at D = 4 gives g ~ 1/r (H043's flat curves).
- KA6 Part 2 R2 at D = 4 contains kappa = 1/2 from c7.V2 and 1 from c7.V1 (KPE1).
- KA7 KPE1's known answers still pass when imported.

## 4. Twins (separate MUTATE run; the scorer exits 1 when every twin bites)

- TW1: F4 with F ~ r^-(D-1) (one dimension off). Expected: the upper bound moves to D <= 3, and the F2 + F4 pair no
  longer forces D = 4.
- TW2: F5 with the deep law g^3 = a0 g_N^2 (wrong exponent). Expected: F5 no longer gives D = 4.
- TW3: Part 2 at D = 5. Expected: R2's values all move and none is 1/2.

## 5. Lean

D4F1.lean (Mathlib, compiled with `lake env lean` in fable_independent_2026/lean_2026) certifies the integer and
rational facts: F1's count, F2's sign, F3's threshold, F4's stability condition as an integer inequality, F5's
exponent equation (D - 2)/2 = 1 iff D = 4, F7's dimension count for the gauge coupling ([g^2] = length^(D-4)), each
pair's intersection, and the R2 values at D = 4 that are rational. D4F1_MUTATE.lean (one fact flipped) must fail.

## 6. Register

One row K849 (family PS, class per word) appended to kappa_attempts_register.csv in a separate commit after the result;
kappa_campaign_lee.py rerun.

## 7. Reporting language

Allowed: "D = 4 is forced only under named assumptions; at D = 4 the a0 sector's own coupling leaves a menu of six
conversions, one of which gives 1/2". Forbidden: "kappa derived", "D = 4 derived" without its assumptions.
