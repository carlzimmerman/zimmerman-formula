# SFR1 addendum A4 extension (stated after A4's criteria froze and after the uniform-field run; before any extension number)

2026-12-08. `SFR1_ADDENDUM_A4_CRITERIA.md` (local dc08843c35) is not edited. The uniform-field numbers already exist
(`sfr1_a4.out`). Two inputs from the coordinating session are added here: verified, not trusted.

- **KI2, an exact sign identity, used as a control.** Outside matter, 4 pi G rho_ph = lambda(y) g^.H.g^, with
  H = grad grad phi_N and g^ the unit vector along grad phi_N. Inside matter, (nu - 1) 4 pi G rho is added.
  Check: the divergence by central differences, against the identity, at 12 points of a point mass + uniform field +
  point-mass host. Line 1e-4 relative.
- **E1, the host tide.** A real host at distance D adds H_zz = -2 G M_h / D^3 along the field. Each g_e case is given a
  point-mass host, with D solving g_e = (G M_h / D^2) nu(G M_h/(D^2 a0)):
  - M_h = 1e14 Msun for the 1e11 galaxy;
  - M_h = 1e12 Msun for the 1e9 dwarf.

  The equatorial charge is lambda(y_e) (G M / r^3 - 2 G M_h / D^3). It is negative only for r < R_t = D (M/2M_h)^(1/3).
  Graded points: r_L = 2 r_e if r_L < R_t; else the geometric mean of r_e and R_t if r_e < R_t; else the band is
  absent. The dust is as frozen. An extended host's own tidal component (instead of a point mass) is a limit, stated,
  not computed.
- The word logic is unchanged. E1's word is printed beside the uniform-field word.
