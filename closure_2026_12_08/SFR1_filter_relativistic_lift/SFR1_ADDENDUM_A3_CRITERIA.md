# SFR1 addendum A3 frozen criteria: is the negative-charge band already covered by form B's G8 package? (information)

2026-12-08. Committed alone, before the A3 text. Not blind: written after SFR1's RESULT and A2's run; the author has
skimmed H2N3's REVIEW.md (limits L1-L5, S5) and H2N1's frozen backgrounds B1-B5 and row G4 to scope this file.
**Derivation only** (the account is near its cap): no new solver run. Adopts nothing. Changes no gate word. No new grade
of form B. kappa = 1/2, 5.41 and ell FITTED.

## Sources read

H2N3 (8ab0a4fab3) REVIEW.md; H2N5 (895076942f, `H2N5.lean`) RESULT.md; H2N1 / H2N2 frozen criteria and derivation (the
inequalities I1-I6 and the backgrounds); decision 2026-12-04 (21f11e37cc), criterion B and D2; CLOSURE_SHEET G8 row
(93242c00e9).

## Questions and method

1. Does form B's carrier (v3s, not C5) carry the same negative-charge lobes in an external field (galaxies in a host's
   or cluster's field, kpc scales; stars are screened by L*)? Method: identify form B's khronon gradient-energy
   coefficient (rho_tau) and its static source; state whether the law's external-field quadrupole enters it and what
   positive term (dust) could offset it.
2. Does the package cover it? Check each candidate: (a) a term SFR1's B2 pencil leaves out; (b) the graded
   backgrounds (do they include an external field?); (c) the bounded-rate separator S5 and decision D2; (d) advection
   of the band through the khronon frame (convective, not absolute, growth: amplification exp(Gamma R / v)); (e)
   nonlinear saturation; (f) criterion B (one global time).
   Numbers by scaling only: Sun (R ~ 30 kAU, v 370 km/s, Gamma^-1 ~ 1 Myr from A2) and a 1e11 Msun galaxy in a
   1e-10 m/s^2 field (R ~ sqrt(GM/g_e), Gamma ~ sqrt(|lambda| GM / (w R^3)), v 300 km/s).
3. Apply whatever covers the unfiltered band to SFR1's filtered UNSTABLE.

## Words

- **COVERED BY THE G8 PACKAGE (term named)**: a term, background or criterion already in the package disposes of it.
- **NOT COVERED: FLAG FOR G8**: nothing in the package does; any argument that would (e.g. advection) is new and is
  named as information, not as a cover.
- **NOT EVALUABLE**: the package's carrier cannot be related to the band by derivation.
Stated separately for (i) unfiltered C5 / form B's carrier and (ii) SFR1's filtered members.

## Expectation (by hand)

(i) NOT COVERED: FLAG FOR G8. The package's positivity uses rho_tau > 0 (I5 / row G4) on isolated backgrounds only, so
an external field was never graded. Advection would make the Sun's band harmless (about 1e-3 e-folds) but gives a
galaxy O(1) e-folds. That is new, not in the package. (ii) SFR1 stays UNSTABLE under every candidate, because its
rate is unbounded in k: advection gives exp(Gamma(k) R/v), which is unbounded.
