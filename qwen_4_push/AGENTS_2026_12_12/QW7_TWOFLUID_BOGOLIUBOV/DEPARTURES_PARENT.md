# QW7_TWOFLUID_BOGOLIUBOV — departures and readings (parent: R4, R6)

Written after the criteria commit (e8df6a37ae); none changes a line or a word.

- **D-P1 (R4, C4 tolerance).** The f = 0 run gives 0.0540875 (canonical) / 0.0537179 (alt) against the
  committed 0.0540879 / 0.0537180: differences 4e-7 / 1e-7, inside the frozen 1e-6. The mass model adds
  one mask clause `g_model > 0`, which is identical to the record's mask at f = 0.
- **D-P2 (R4, R_out and v_vir).** R_out = the outermost measured point of each rotmod; v_vir = Vobs there
  (criteria M4, "for a rotation-supported system the same number is the observed circular speed at R_out").
  M_d,tot = M_ph(<R_out) at the galaxy's own fitted U_d, so the split moves mass and never adds it.
- **D-P3 (R6, halo boundary at z = 3).** Cosmic halos have no measured outer boundary; the boundary used
  for v_vir is the mass function's own definition (Tinker08, 200 x the mean matter density at z = 3).
  This choice is stated, not tuned; the crossing of the 1e-2 line is printed across the whole v_c grid.
- **D-P4 (R6, footing).** f_qp,cosmic(z = 3) and the BBN limit do not read a0, so R6 is one number shared
  by both footings; it is printed once and graded once for each footing with the same value.
- **D-P5 (R6, the Landau criterion; printed, NOT gated).** For a Bogoliubov condensate the Landau
  critical velocity is v_c = min_p eps(p)/p = c_s (rotons can only lower it), so v_c >= 250 km/s
  requires c_s >= 250 km/s. The frozen clause (i) reads c_s = 0 and is graded that way; beside it the
  lane prints the z = 3 Jeans cutoff at c_s = v_c (8.78 h/Mpc at 250, 5.78 h/Mpc at 380 km/s,
  comoving) and the ideal-BEC T_c at the matching mass m_eff = 0.3 m_p and the z = 3 mean density
  (2.6e-16 K, against the 2.3e6 K the matching convention assigns). The model's v_c is therefore a free
  velocity scale, not a derived condensate property: a first-principles Bogoliubov reading cannot have
  both v_c in [250, 380] km/s and a pressureless background.
