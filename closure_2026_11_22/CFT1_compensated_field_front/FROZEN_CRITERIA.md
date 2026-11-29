# CFT1 FROZEN CRITERIA: compensated far field -- does the infall pay its own conversion, and does the halo then form?
Part A (cft1_identity.out) was computed before this sheet and is reported, not graded: with the held field's exterior energy
ending at R_ta, exact w gives KE - cost = +0.0035 to +0.038 v_f^2 per unit charge, independent of r (ICF1's tail-to-infinity
gave -0.06 to -0.49). Written 2026-11-23 before any Part B number. Scratch, untracked. Adopts nothing. kappa = 1/2 FITTED.
## Principle under test
In an expanding background a collapsed region's field is compensated beyond its zero-velocity (turnaround) surface: the held
field energy beyond R_ta is not the galaxy's. Conversion cost = full Delta E_W minus the change of the held field's energy beyond
R_cut(t) = (8 M(t) t^2/pi^2)^(1/3), M(t) = (1 + X_s)(t/t0)^(2/3) (the harness's own current turnaround radius).
## Part B model
icf1_shells.py copy; rule frontW0C = ICF1's frontW0E (every dust shell inside the held region converts, wall respected, seed apo
k 2) with the compensated cost paid from the batch's kinetic energy; the far-field part is logged as energy handed to the
background (energy bookkeeping stays exact). Sink F0 (graded); F1 0.1 reported beside. Both footings, log M_b {9.0, 9.4, 10.45,
10.9, 11.2}, N_sh 500.
## Gates per cell: SKE1's G-STOP, G-HOLD, G-LAY, G-HEALTH; G-PAY: compensated unpaid cost per unit held charge <= 0.10 v_f^2;
G-RAR |log10 g_obs/g_law| <= 0.05 dex at x_k {0.1, 0.25, 0.5}.
## Words: per footing FORMS AND PAYS (all five cells), PARTIAL, FAILS. Lane word ENERGY CLOSES AND FORMS if F0 FORMS AND PAYS on
both footings. Reported: far-field energy per unit held charge, residual f_osc, unpaid.
Limits: spherical, radial, Newtonian; the compensation radius is the harness's turnaround radius, not derived; forest/KiDS rows not
graded here (FTL1: a front converting everything fills to the fold at all epochs).
