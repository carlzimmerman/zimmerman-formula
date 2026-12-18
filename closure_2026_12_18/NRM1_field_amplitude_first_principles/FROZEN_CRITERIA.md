# NRM1 — what fixes the amplitude of the TVP field? (frozen criteria)

Written and committed alone, 2026-12-18, before any script, number or output of this lane.
Information only. Adopts nothing; no gate word moves; frozen v3s kappa = 1/2 FITTED unchanged;
footings never pooled.

## Question

AFA1 (closure_2026_12_18/AFA1_alpha_from_action) found the TVP-1 field's normalisation is a free
coupling (route C1), and TVP-T is exactly the statement that fixes it (M1 = cH/2pi). **Can a
first-principles physical normalisation of the field's amplitude, from GR plus quantum or
statistical physics, fix it, and does any give kappa = 1/2?**

## Dimensional frame (stated before computing)

With c, G, hbar, k_B and H_Lambda available, the only dimensionless group is
Pi = G hbar H^2 / c^5 (about 1e-122). Any acceleration is a0 = c H F(Pi). A route whose a0 keeps
hbar or G (F proportional to a non-zero power of Pi) is called **PLANCK-SUPPRESSED**. A route
with F a pure number is **GEOMETRIC**. Script check Z0 confirms the Pi-group by sympy (nullspace
of the dimension matrix).

## Routes (each gives a0 as the rms field, the TVP-3 second moment; kappa = a0/(c sqrt(G rho_Lambda)))

G-coupled field energy u = g^2/(8 pi G) (Newtonian field-energy density, magnitude):

- **N1 thermal graviton bath** at T_dS: u = 2 x (pi^2/30)(k_B T)^4/(hbar c)^3 (two polarisations).
- **N2 one-mode equipartition**: one mode per horizon volume per component, (3/2) k_B T_dS in
  V = (4 pi/3)(c/H)^3.
- **N3 vacuum energy as field energy**: u = rho_Lambda c^2.
- **N4 holographic equipartition** (Verlinde 2010 bit count N = A c^3/(G hbar), A = 4 pi (c/H)^2,
  E = (1/2) N k_B T_dS) spread over V.
- **N5 horizon (Misner-Sharp) mass** M = c^3/(2 G H) as field energy in V.

Geometric scales (no field energy):

- **N6 critical sphere edge field** g = G M / R^2 at R = c/H (KR21's sphere, own value).
- **N7 horizon surface gravity** cH.
- **N8 circumference rule**: c^2/a = thermal wavelength hbar c/(k_B T_dS) (the full Euclidean circle).
  **Declared DEFINITIONAL**: this is TVP-T restated geometrically (a = cH/2pi as M1, then a0 = M1
  sqrt(3 pi/8)). It cannot carry the positive word.
- **N9 radius rule**: c^2/a = thermal wavelength / (2 pi) (the Euclidean radius); taken as M1 like N8.

For N1-N7 the computed g is a0 (rms). For N8-N9 the computed a is the first moment M1 and
a0 = M1 sqrt(3 pi/8).

## Verdict words (rule only)

- **NORMALISATION-FOUND** if any non-definitional route gives |kappa - 1/2| < 1e-9.
- **NO-FIRST-PRINCIPLES-NORMALISATION** otherwise; the result then states the PLANCK-SUPPRESSED
  routes with their log10 offset and the GEOMETRIC routes with their kappa.

## Checks (normal must pass all; exit 1 on any failure)

- Z0 the Pi-group from the dimension matrix (sympy nullspace) is G hbar H^2/c^5 (one group).
- Z1 each G-coupled route's a0 computed symbolically; N3 and N5 reduce exactly to sqrt(3) c H.
- Z2 Planck-suppressed routes (N1, N2) have F proportional to Pi^(1/2) (symbolic exponent) and
  |log10(kappa/0.5)| > 30 numerically on both footings' H_Lambda.
- Z3 geometric routes' kappa exact (sympy) and none equals 1/2 except the definitional N8.
- Z4 13 numbers finite; table complete (9 routes).
- Z5 verdict from the rule only; N8 flagged definitional and excluded.
- Z6 wording: if NO-FIRST-PRINCIPLES-NORMALISATION, the output names N8 as TVP-T restated and says
  no gate word moves.

## Declared MUTATE (KAPPA_NRM1_MUTATE=1)

N8 relabelled as dynamical. Expected: the word becomes NORMALISATION-FOUND; Z5 and Z6 fail;
exit 1.

## Files

`FROZEN_CRITERIA.md` (this, committed alone), `nrm1_normalisation.py`, `nrm1_normalisation.out`,
`nrm1_normalisation_MUTATE.out`, `nrm1_results.json`, `nrm1_results_MUTATE.json`, `NRM1_RESULT.md`.
No Lean file: this lane is not part of a deposit; the closed forms are sympy-exact.
