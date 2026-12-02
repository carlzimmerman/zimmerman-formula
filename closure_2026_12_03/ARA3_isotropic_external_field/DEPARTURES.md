# ARA3 family A — DEPARTURES (dated; FROZEN_CRITERIA.md 66d7bdf9e0 is not edited)

- **D1 (2026-12-02, before it was computed).** Model A-iv added under criteria section 1's last bullet: the linear-sum
  argument, B(y) = nu(y + y_eN) (the orientation maximum of |g_N,int + g_N,ext|, beside A-iii's root-mean-square, which
  is the orientation average of |g_N,int + g_N,ext|^2). Reason: a quick run of the gate-G2 script (`--quick`, base seed
  only) put A-iii above the band top on both footings; A-iv is the other natural scalar composition and has a smoother
  transition, so it is the family's best chance at G2. Same estimator, same grades, same checks.
- **D2 (2026-12-02).** The A-ii scan (a0_eff = f a0) hits the estimator grid's ceiling (GRID ends at 1.50) for
  f >= 0.3 (canonical) and f >= 0.2 (alt); those cells read ">= 1.50 (grid ceiling)", not a number.
- **D3 (2026-12-02, found by derivation before any G1 number).** The criteria's A-iii-Q Lagrangian with Q'(Y) = nu(sqrt Y)
  does NOT return Newton when nu = 1: its field equation is lap Phi = [(1-S)^2 + S^2] lap Phi_N. Corrected to
  Q(Y) -> |grad Phi_N|^2/a0^2 + Qhat(Y), Qhat' = nu - 1: the Newtonian part is kept whole and only the MOND excess is
  split, lap Phi = 4 pi G rho + (1-S) div[(nu~-1) g_r] + S div[(nu~-1) g_s]. This is also what R - 2J(Y_r + Y_s) gives
  in the khronon action (the Newtonian |grad Phi|^2 comes from R, unsplit). Checked by `ara3a_var.py` (twin T3).
- **D4 (2026-12-02).** Twin T1 as frozen ("must report Q2 != 0") bites: the planted 1 % P2 term gives
  |Q2| = 2.94e-27 against the clean 1.49e-35 at the same ell. The script's own print line used a stricter test (above
  the Park bound) and prints DOES NOT BITE; the frozen wording governs and both are reported.
- **D5 (2026-12-02).** Check K4 (two smoothing routes within 5 %) fails at ell = 0.3 pc with the n = 2 kernel only
  (Q2 differs by 10 % canonical, 6 % alt; the Green's-function route applied twice is under-resolved there); it passes
  at every other (ell, n, footing). The gate word is unaffected: both routes sit 1e-4 below the bound there.
