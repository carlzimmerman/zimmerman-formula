# ICF1 FROZEN CRITERIA: inelastic (energy-conserving) conversion at the front, no external sink
Written 2026-11-23 before any ICF1 number. Scratch, untracked. Adopts nothing. kappa = 1/2 FITTED; not theory closed.
## Claim under test (derived before this sheet, from static balance w'(s) = g_tot inside the law layout)
Converting charge at r costs psi_A(r) = [Phi(R_e) - Phi(r)] + G S/R_e (exterior tail w ~ s^2/2); the same charge falling from
rest at R_ta carries KE = [Phi(R_e) - Phi(r)] + G(M_b + S)(1/R_e - 1/R_ta), so KE - psi_A = G M_b/R_e - G(M_b+S)/R_ta, small.
If conversion absorbs the converting charge's kinetic energy into the held state (instead of adding the held energy on top),
the books nearly close with no external sink. FRW1's diagnosis (A2 runs): drag freezes converted charge where it converts
(325 shells within 0.5 r_M at the front, net push +5 % of gravity), so every drag-based run measures the drag.
## Model
icf1_shells.py = FRW1's harness + rule suffix E: at a conversion batch, cost = E_after - E_before at fixed state; the batch's
kinetic energy pays min(cost, KE) by scaling its speeds; the rest is "unpaid" (energy the gate creates). Rules:
frontW0E (FRW1 A2 front: every dust shell inside the held region converts, wall respected; seed = apo k 2), frontW0LE (same
with Lambda), apoE (count rule k 2 only, energy-conserving). Sink F0 (none) is the graded arm; F1 A 0.1 reported beside.
Cells: both footings, log M_b {9.0, 9.4, 10.45, 10.9, 11.2}, N_sh 500.
## Gates per cell (all): SKE1's G-STOP, G-HOLD, G-LAY, G-HEALTH, and G-PAY: unpaid cost per unit held charge <= 0.10 v_f^2.
## Words
Per rule and footing: FORMS WITHOUT A SINK (all five cells), PARTIAL, FAILS. Lane word MECHANISM FORMS if one rule FORMS
WITHOUT A SINK on both footings; else NOT YET, with the failing gate per cell. Twins if it forms: same rule without the E
suffix (cost not paid, F0) must not FORM; rule apo (multi-stream) with E must not FORM (coexistence lemma).
## Limits: spherical, Newtonian, radial; batch-averaged payment; RRG1 reference supply; forest/KiDS tilt not graded here (FTL1).
