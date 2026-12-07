# NLW1 D2 (POST RESULT; committed alone): the owner's final-mile gate rules, received after RESULT.md was pushed

These additions reached the lane from the session running the final-mile plan **after** the criteria (origin f35b35842b),
D1 (origin 808c5e4d03) and the result (origin 008670fb2b) were pushed. They could not be frozen before any number, so
they are recorded here as a post-result reading. No number is recomputed and no frozen word is changed.

The additions:
1. Gates in order: G-NL1 lensing, G-NL2 FRW shutoff, G-NL3 Cassini, G-NL4 sorting. **Stop at the first fatal fail;
   if any gate fails, the word for the cell is CLOSED.**
2. G-NL4 targets: SPARC spirals vs the elliptical offset (QX18, +0.21 dex) and the X-COP cluster offset (QX20,
   +0.47 dex), without a hand-inserted rule 6, without violating STF2 (mu_K >= 631/Mpc) or Bullet lensing (RB1). Those
   numbers and lane ids come from the outside model and must be verified on the record before use.
3. Named representatives: Maggiore RT and Deffayet-Woodard 2512.10513.

## Re-reading under these rules (no new number)

**Deffayet-Woodard 2512.10513: CLOSED at G-NL2.**
- G-NL1 lensing **HOLDS**: Phi = Psi, gamma = 1, MGMI1 eta = 0 row (RESULT gate (i)(c)).
- G-NL2 FRW shutoff **FAILS (fatal)**: Zc(0) = 1.978 / 1.354, LAW LOST TODAY; Zc(0.5) = 63 / 43, a0 DRIFTS (RESULT
  gate (ii)). The rule says stop here.
- G-NL3 was already computed before this rule existed: it FAILS (Q2 3.114e-26 / 3.480e-26). It is printed, not needed.
- G-NL4 is **not reached**, so the QX18 / QX20 / STF2 / RB1 numbers were not used and not verified here. The
  structural reading in RESULT (iv) stands as information.

**Maggiore RT: CLOSED at G-NL1 (reading, PROVISIONAL; not computed in this lane).**
- RT's only scale is m ~ H0, entering through m^2-weighted box^-1 terms. It carries no acceleration scale, so no
  galactic boost to lensing or to dynamics is possible.
- On galactic scales (r << 1/m) its static solutions are GR plus O(m^2 r^2) corrections. This is literature level
  (Kehagias & Maggiore, arXiv:1401.8289), not read or re-derived here.
- Lensing therefore sees baryons only without MOND dynamics. With the law imposed on dynamics, that is MGMI1's eta = 1
  row (KiDS Delta chi2 +694.2 / +719.1, carried). RT does not carry the law at all.
- Promoting this from PROVISIONAL needs the RT static field equations solved for a baryonic galaxy (a short sympy
  check). That is not done here.

**Cell word (Ricci / Einstein-tensor nonlocal, both named representatives): CLOSED.** Deffayet-Woodard is CLOSED at
G-NL2, computed. Maggiore RT is CLOSED at G-NL1, PROVISIONAL.

kappa = 1/2 FITTED. Adopts nothing.
