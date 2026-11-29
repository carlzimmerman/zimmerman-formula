# ICF1 RESULT: energy-conserving front conversion forms the law layout with no sink; only the energy books fail (2026-11-23)
Scratch, untracked; criteria 471f5cbf...; N_sh 500; both footings; log M_b 9.0-11.2. Lane word NOT YET (G-PAY fails in every cell).
- frontW0E, NO sink: stops (f_osc 0.005-0.018) and lies on the law (layout 0.014-0.093 dex); D_k 0.90-1.05 at 9.0-10.45, 0.68-0.82
  at 10.9-11.2. Passes STOP/HOLD/LAYOUT/HEALTH in 6/10 (canonical 3/5, alt 4/5 by gates S,H,L); fails G-PAY everywhere: unpaid
  0.23-0.97 v_f^2 per unit held charge, rising with mass (the front converts all 74.3 M_b of supply and reaches toward turnaround).
- With Lambda (frontW0LE): same picture. With a tiny helper drag F1 0.1: all ten cells S,H,L (D_k 0.92-1.09, layout 0.011-0.024
  dex); some clip > 1e-2; G-PAY fails (0.24-0.84).
- Twin apoE (multi-stream count switch, energy-conserving): fails every cell (f_osc 0.10-0.24, dust 1.6-4.0 M_b) as the
  coexistence lemma requires.
- Independent check (icf1_energy_check.out, exact w): KE - cost = -v_f^2 R_e/R_ta (to the baryon term), independent of where
  conversion happens. Next: PRF1 (pay-or-reflect) lets energy set the front's reach.
Adopts nothing. kappa = 1/2 FITTED; not theory closed.
