# PRF1 FROZEN CRITERIA: pay-or-reflect conversion front (fully energy-conserving, no sink, no payer)
Written 2026-11-23 before any PRF1 number. Scratch, untracked. Adopts nothing. kappa = 1/2 FITTED; not theory closed.
Follows ICF1 (energy-conserving front conversion, no sink: STOP / HOLD / LAYOUT met in most cells, layout 0.014-0.09 dex, but
unpaid cost 0.23-0.97 v_f^2 per unit charge because the front converts all supply and reaches toward turnaround).
## Rule frontW0P
ICF1's frontW0E, except that each dust shell inside the held region converts only if its own kinetic energy pays its own
conversion cost (cost = E_after - E_before with only that shell switched); a shell that cannot pay and is moving inward is
reflected (v -> -v, energy-exact): the falling state cannot enter the standing region without converting. Seed = the record's
count rule (apo, k 2), paid from its kinetic energy where it can (unpaid seed cost reported). Sink F0 (none).
Expected (derived before this sheet, icf1_energy_check.out): KE - cost ~ G M_b/R_e - G(M_b + S)/R_ta, so the front stops near
R_ta/R_e = 1 + Q_law(R_e)/M_b, i.e. x_e(1 + x_e) ~ x_ta (r_M units). Reported: R_edge, R_e95, both predictions (x_ta and x_zv).
Cells: both footings, log M_b {9.0, 9.4, 10.45, 10.9, 11.2}, N_sh 500.
## Gates per cell
G-STOP, G-HEALTH (SKE1); G-PAY: total unpaid (seed + front) per unit held charge <= 0.10 v_f^2; G-RAR: |log10 g_obs/g_law(g_bar)|
<= 0.05 dex at r = x_k {0.1, 0.25, 0.5} (inside SPARC-like radii); G-HOLD and G-LAY at x_k reported, not graded (the law is
expected only inside R_e; beyond it the charge stays in the falling state by construction).
## Words
Per footing: FORMS AND PAYS (all five cells pass G-STOP, G-HEALTH, G-PAY, G-RAR), PARTIAL, FAILS. Lane word MECHANISM CLOSES
ENERGY if FORMS AND PAYS on both footings; else NOT YET with the failing gates.
## Limits: spherical, radial, Newtonian; RRG1 reference supply; forest/KiDS rows not graded here; reflection is the minimal
energy-exact boundary condition for a single-valued field, assumed, not derived from an action.
