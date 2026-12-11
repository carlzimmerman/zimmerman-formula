# BHS1 A3 patch for DRV1 row S18 (proposed, NOT applied; DRV1 files untouched)

Carl's decision (2026-12-10). Information only.

**S18, append to the row's text:** "BHS1 A3: the reduction now keeps (A)'s stiffness term -gamma_L F(Pi) (SKY1's form,
Pi = D.P, gamma_L = K L*^2/2), with P as a field and F generic. On the stealth hole P = 0, so Pi = 0. The only residual
is -gamma_L F(0) r^2, a Lambda shift that vanishes for the raw and the blend F. So Schwarzschild-de Sitter on the
Painleve clock is exact for every gamma_L >= 0 (every L*). The photon sphere, the shadow (EHT CONSISTENT) and health
(c_0 = 0: delta Pi = D.delta P does not involve delta tau) are unchanged. Lean `BHS1.Stiff`: F'(0) = 0 for both forms,
the Lambda shift, the interface steps; 50/50 standard axioms. Open items updated:
- A1's falling-core / held-law join is still impossible with gamma_L > 0 (interface sign argument);
- A2's weak-class shell family (free R) exists only at gamma_L = 0 (an upward shell has unbounded F action);
- with gamma_L > 0 the screen is the stiffened held clock (QX17C, LSB1), not a join;
- non-static clocks remain untested.

The reduction is still a sympy step with no named postulate, so S18 stays OPEN under A9; its OPEN reason is
unchanged."

Counts: unchanged (S18 OPEN).
