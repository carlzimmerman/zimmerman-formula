# CPF1 amendments (FROZEN_CRITERIA.md is never edited; sha256 da7636587990bef2bef46cdb5492fa10616ed8c0064c29a285d1e1516e7899fb)

## A1 (POST HOC, 2026-11-21, after the first run's numbers): KA5 / M2 wording, and a reported diagnostic

- What was seen first: the first run (all five known answers PASS; MUTATE bit on M1, M2, M3).
- The frozen M2 text expected the maximum-phi (minimum-tau) envelope to "jump diverging at x = 0". It does not: it picks
  the central sheet (J = 1 - t cos q < 0, past the caustic), so u is continuous at x = 0; its jumps sit at the caustics
  x = +-0.685, and there phi itself jumps by 1.2657 (the minimum-phi envelope's phi is continuous: change 0.0016 over
  2e-3, i.e. slope u). The bite as coded (selected sheet not the uncrossed one; no converging jump at 0) holds, so M2
  still bites; only the frozen description of how was wrong.
- Added to the script, reported, never label-setting by itself: the jump table of both envelopes (`diag` lines). The
  phi jump is used in RESULT as the H12 number for the min-tau branch of candidate (a).

## A2 (POST HOC, after the first run): section 3's bound assumed a non-negative layer

- Frozen section 3 claimed N(< R_k) <= N(< R_fold) <= Q_ta. The second inequality holds for any shift-symmetric
  completion obeying R0 outside the multi-stream region (the shells outside R_fold are uncrossed, so the charge inside
  R_fold is the Lagrangian charge of the fold shell, which has turned around). The first holds only if the charge between
  R_k and R_fold is non-negative. The clock's charge N = mu_K^2 h / K + div P is sign-indefinite (its polarization part),
  so a layout with the law's charge inside R_k and a compensating negative layer outside it is not excluded by the bound.
- So the frozen "BLOCKED" reads: T*(ii) is unreachable for every completion that keeps the charge non-negative between
  R_k and R_fold. For sign-indefinite layouts the bound moves to the exterior: the mass inside R_fold, seen from outside,
  is at most M_b (1 + 1.727). A reported block (`A2` lines) computes the negative layer needed and the exterior-to-law
  mass ratio at R_fold, 100 and 300 kpc. That ratio decides H9 (reached by every candidate that meets T* this way).
- This is the record's SWT1 T1 / LFS1 / SMF1 S0b structure; A2 restates the lane's obstruction in that form.

## A3 (POST HOC): precedence of FAILS AT and PARTIAL

- Section 5 lists FAILS AT (with T* in its row order) before PARTIAL, so a candidate that meets R0, W1 and H12 but not T*
  reads FAILS AT T* literally, and PARTIAL can never apply. I read it literally. Where a candidate would read
  PARTIAL (R0, W1, H12) under the opposite precedence, RESULT says so beside the word.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
