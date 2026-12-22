# OVL1 frozen criteria: one field energy behind "the stronger pull wins"

2026-12-22. Committed alone, before any script or number of this lane. Carl's request (2026-12-21): aim at the galaxy problem. Information only; adopts nothing; moves no gate word.
kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) / alt (1.1312e-10 m/s^2), never pooled. Cold dark energy is a field component, never a particle.

## 1. The problem and the idea

A galaxy has room for the law's extra pull or for its normally grown cold halo, not for both added (NWT28, SYN synthesis). The rule "the stronger pull wins",

    g = max( law(b), b + c ),   law(b) = b/2 + sqrt(b^2/4 + a0 b),   b, c = Newton's pull of ordinary matter and of cold dark energy,

counts the shared part once. No complete field equation for it is on record.

**Credit, and what is not new.** The rule: CFG4, CFG34, DW2, MX1 (light cold share), NWT31 arm M (counted halo, unreviewed, not yet on main). For parallel pulls MX1 already wrote a parent (its P1: cold feels a0 c/(a0 - c) in the law zone) and showed
that the rule as a choice between two vectors has none. The rest of the action is SYN11A's (NWT9's baryon-only law, NWT3's instant clock, NWT26's shrinking reach).

**Candidate.** With A = D ln N, y = A - D eta (the cold part's own pull), u = D eta (pull that ordinary matter and light feel beyond it),

    F(x) = Int_0^x t^2/(a0+t) dt,   Fc(x) = Int_0^x a0 t/(a0+t) dt,   F + Fc = x^2/2 (Newton),
    U = Fc(|y|) + F(|y| + |u|),
    S = (1/16 pi G) Int sqrt(-g) { R - 2 Lambda + 2|A|^2 - 4 U - xi K0^2 (K/K0)^n eta^2 } + S[baryons, light, neutrinos; g] + S_cold[g_c],
    g_c = g + (1 - exp(-2 eta)) n n, and SYN11A's slicing condition on the full trace of the momentum, pi = q(t) sqrt(h).

In words: the two kinds of matter have two field energies that add up to Newton's. While the law is the stronger, each kind follows its own. When cold's pull would be the stronger, the two pulls lock together (u = 0) and the sum is Newton's.
No new field and no new number against SYN11A; its extra field phi is gone. For pulls that are not parallel the rule says nothing: the form above is the simplest convex choice, and it IS a choice.

## 2. Known before this freeze (nothing here is blind)

By hand, no script: the static equations, the max rule for parallel pulls, convexity, the sign in the lapse equation, growth of order 1 per cent or less at SYN11A's reach. From NWT31 (read, provisional): arm M with full halos passes every row but G11a in many cells; near
s 0.95, c 1: G10a 0.0559 / 0.0567, KRR 155 / 132, X-COP +0.015, G13a +0.99 / +1.09. Law alone: G10a 0.0541 / 0.0537, KRR 127.03 / 95.08. So a pass of part C except G11a is no news. News would be: the equation, its health, and where it breaks.

## 3. Tests

**A. Exact statements** (sympy, then Lean with twins that must fail)
- A1 the static weak field of S gives Psi = Phi and two equations: div(U_y) = 4 pi G (rho_b + rho_c), div(U_u) = 4 pi G rho_b + (m^2/2) eta.
- A2 parallel pulls: one and only one solution for every b > 0, c >= 0; ordinary matter and light feel max(law(b), b + c); cold feels b + c when locked and a0 c/(a0 - c) in the law zone.
- A3 within energies W(g_b, g_c) of the two pulls the rule fixes W on parallel pulls: W = F(g_b) + Fc(g_c).
- A4 U is strictly convex for all directions, so with the range term every arrangement of matter has at most one static solution.
- A5 written for the cold part's own lapse, the lapse equation keeps SYN11A's sign.

**B. Health**, lines of `closure_2026_12_21/SYN_joins_and_outside_equations/FROZEN_CRITERIA_SYN11.md` section 3, n = 8 and 10, xi as frozen there (1.29e4 / 1.17e4; 1.05e4 / 9.5e3)
- T1 two tensors and the matter, nothing else, on uneven backgrounds, both zones (corner rounded, three sizes); growth real and not rising with k. T2 one lapse (A4, A5, checked on the lattice). T3 H(z) within 0.5 per cent.
- T4 total matter at k 0.05 and 0.2 per Mpc within 2 per cent at z 2 and today, gas at k 3, z 3 within 5, from the non-linear static equation solved in boxes with the linear web.
- T5 total pull around 1e11 Msun with its counted halo within 10 per cent of the same without the range term out to 0.5 Mpc at z 0.2. T8 extra pull at 10 kpc of 1e10 Msun at z 2.5 at least 0.90 of full. T9 n(n+1)/2 e eta^2 < 2/3 in SYN11A's wells.
- T6 (fast bodies) and T7 (Solar System, screen below about 30 pc: also G1, G2, G6) are carried from SYN11A: HAND.

**C. Rows with no tuned number:** halos as counted (NWT28; hot systems NWT33), cold share 5.41/6.41, normal concentration, and the cold part's response from the theory's own pull: M_c -> M_c (0.45 + 0.38 (h + 1.16)^0.53), h = 5.41 (y/c - 1), which in the locked zone is the standard formula. No response printed beside it.
G10a <= 0.0660; X-COP |mean| <= 0.05; groups R2500 word FOLLOW; G13a |Z| <= 2 in both cells; Milky Way word (G12's published-curve rule) not FAILS; G11a KRR <= 73.68, raw D7 beside.

**D. Attacks** (own static solver, axisymmetric, no approximation of the directions)
- D1 a Milky Way-like disc in its counted halo: pull in the plane, 4 to 25 kpc, within 10 per cent of the parallel formula. Vertical pull at 1.1 kpc printed.
- D2 a small body in an outside field where the pulls are locked: forces on all matter add to M_total times the outside pull within 2 per cent (action = reaction, equal fall); the pull towards the body is inward in every direction.
- D3 does a galaxy stay in its halo? Largest holding pull over offsets up to 20 kpc for 1e9, 1e10, 6e10 Msun against 3e-12 m/s^2 (the strong end of the unequal pulls SYN12 found for group members). HELD if larger.
- D4 the cold halo, as spherical shells moving under its own law, keeps its mass inside 10 and 30 kpc within 15 per cent over 20 crossing times, and its response is compared with the formula of part C.

## 4. Words, per footing

1. Theory: HEALTHY EXCEPT HAND (T6, T7) if A1 to A5 are proved and T1 to T5, T8, T9 hold for one n / FAILS AT (test) / NOT EVALUABLE (step).
2. Rows: PASSES ALL SIX / FAILS ONLY G11a / FAILS (list).
3. Attacks: HOLDS / BREAKS (list).

"The galaxy problem has a field theory" may be said only for word 1 HEALTHY, word 2 at least FAILS ONLY G11a and word 3 HOLDS, on that footing, and only after an independent review. It would still not be a complete theory: G11a fails, the Solar System screen is carried, and two numbers (xi, n) are chosen by hand.

One change of U for directions that are not parallel is allowed, named and logged, if the first choice fails D1 to D3. Anything else that changes is a departure.

**Controls.** No cold matter returns the law alone (G10a 0.0541 / 0.0537, KRR 127.03 / 95.08); the static solvers return the parallel formula for round systems and Newton for F = 0; range term off gives runaway growth, a huge xi gives standard growth; dropping the slicing condition
adds a mode. **MUTATE:** the lock removed (U = Fc(|y|) + F(|y + u|), two separate laws): word 2 must change, exit 1.

Expected, written now: word 1 HEALTHY EXCEPT HAND 0.6, FAILS 0.2, NOT EVALUABLE 0.2; word 2 FAILS ONLY G11a 0.75; word 3 HOLDS 0.55. A complete theory 0.

Termination line: OVL1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
