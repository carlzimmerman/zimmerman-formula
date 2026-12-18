# NRM1 result — no first-principles normalisation of the TVP field gives kappa = 1/2

2026-12-18. Charter `FROZEN_CRITERIA.md` committed alone (local `43a5e2726c`) before the script.
`nrm1_normalisation.py`: normal **7/7 PASS** (exit 0); MUTATE (`KAPPA_NRM1_MUTATE=1`, the circumference
rule relabelled as dynamical) **5/7**, Z5/Z6 fail as declared (exit 1). Information only; no gate word
moves; frozen v3s kappa = 1/2 FITTED; footings never pooled (numbers given on both).

**Verdict: `NO-FIRST-PRINCIPLES-NORMALISATION`.**

## The frame

With c, G, hbar, k_B and H_Lambda the only dimensionless group is Pi = G hbar H^2/c^5 (sympy nullspace;
about 1e-122). So every candidate is a0 = c H F(Pi). AFA1 asked which *frequency* sets the scale; NRM1 asks
what sets the field's *amplitude*, the free coupling AFA1 found (route C1).

## Table (kappa = a0 / (c sqrt(G rho_Lambda)))

| route | class | kappa | canonical | alt |
|---|---|---|---|---|
| N1 thermal graviton bath at T_dS | Planck-suppressed, F ~ Pi^1/2 | 2 sqrt(5) H sqrt(G hbar)/(...) | 2.9e-62 | 3.5e-62 |
| N2 one mode per horizon volume, (3/2) k_B T_dS | Planck-suppressed, F ~ Pi^1/2 | 2 sqrt(3) H sqrt(G hbar/c^5) | 3.4e-61 | 4.1e-61 |
| N3 vacuum energy rho_Lambda c^2 as field energy | geometric | sqrt(8 pi) = 5.013 | 5.013 | 5.013 |
| N4 holographic equipartition (Verlinde 2010 bits) | geometric | sqrt(16 pi) = 7.090 | 7.090 | 7.090 |
| N5 horizon (Misner-Sharp) mass as field energy | geometric | sqrt(8 pi) = 5.013 | 5.013 | 5.013 |
| N6 critical sphere edge field | geometric | sqrt(2 pi/3) = 1.447 | 1.447 | 1.447 |
| N7 horizon surface gravity | geometric | sqrt(8 pi/3) = 2.894 | 2.894 | 2.894 |
| N8 circumference rule c^2/M1 = hbar c/(k_B T_dS) (definitional) | geometric | **1/2** | 0.5 | 0.5 |
| N9 radius rule c^2/M1 = hbar c/(2 pi k_B T_dS) | geometric | pi | pi | pi |

N3 and N5 coincide exactly (a0 = sqrt(3) c H): the horizon mass spread over the horizon volume is the
critical density.

## Reading

1. **The TVP field cannot be gravity's own thermal or quantum fluctuation.** If its amplitude is set by
   G-coupled field energy at the de Sitter temperature, hbar survives and kappa is about 1e-61 (F ~ Pi^1/2).
   This is a no-go with a margin of sixty orders: whatever carries a0, its amplitude is not set by the
   graviton bath or by equipartition of the Newtonian field.
2. **Every route where hbar and G cancel gives a pure number times cH, and none is 1/2.** The classical
   energy routes give sqrt(8 pi) and sqrt(16 pi); the horizon kinematics give sqrt(8 pi/3) and pi; the
   critical sphere gives sqrt(2 pi/3).
3. **The only 1/2 is the circumference rule**: the acceleration whose length c^2/a equals the full
   Euclidean thermal circle hbar c/(k_B T_dS) = 2 pi c/H. The Unruh/KMS reading uses the circle's
   *radius* (c/H) instead, and gives pi. So TVP-T has a clean geometric statement: **a0's thermal scale
   is set by the circumference of the de Sitter thermal circle, not its radius.** That is a restatement,
   not a derivation; it does say exactly what a derivation would have to explain.

## What this narrows

Together with AFA1: kappa = 1/2 needs (i) a field whose amplitude is classical and order-one in units of
cH (not Planck-suppressed, so not a gravitational thermal fluctuation), and (ii) a scale set by the whole
thermal circle rather than its radius. No standard route tested supplies (ii). The kappa = 1/2 claim
stays "derived given TVP-1, TVP-T and TVP-3"; frozen v3s stays FITTED.

## Limits

- The route list is the one frozen in the charter; it is not exhaustive.
- "Field energy" uses the Newtonian magnitude g^2/(8 pi G); gravitational field energy is negative, so a
  Gibbs ensemble of the Newtonian potential does not exist as such. The estimate is an order-of-magnitude
  bound for N1/N2, which fail by sixty orders either way.
- No Lean file (not part of a deposit); the closed forms are sympy-exact.
