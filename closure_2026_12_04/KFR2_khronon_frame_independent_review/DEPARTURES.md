# KFR2 departures (append-only)

Criteria `FROZEN_CRITERIA.md` (dc2ecbe789).

- **D1 (twin T4 bites two checks, not one).** FROZEN_CRITERIA section 3 says each twin must fail its own check and leave
  the others passing. T4 (KFR1's normalisation tau = eta + chi) fails C4i as required, and also C4ii. The C4ii failure
  is a sympy positivity artefact, not physics: with a(eta) not declared positive, u^eta prints as
  sqrt(a^-2) a^... and the "same congruence" comparison does not simplify (`kfr2_TWIN_T4.out`). The criterion is not
  met to the letter; nothing in the graded run depends on it (the graded run passes C4ii with residuals 0). Not
  re-run with a changed script.
- **D2 (information added after the freeze).** An INFO block (no pass line, no word) compares the extrapolated R_3
  (JDB1 RESULT.md:75, M_b^0.336, extrapolated as JDB1 itself does) with a baryons-only Jacobi radius for a globular
  cluster, a dwarf and an LMC-like satellite, to test the proposal's "a body inside a host" against JDB1:77's own
  criterion. Written after the graded checks had run; it changes no check.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
