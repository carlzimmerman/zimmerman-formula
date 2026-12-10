# DRV1 A9 amendment: R3n2 (frozen before its run)

Carl's decision (2026-12-10). Information only.

R3n as frozen (FROZEN_CRITERIA_A9.md section 4) FAILED (`drv1_a9_camb_frozen_run.out`: every scaled residual 1.00):
`camb.symbolic.newtonian_gauge(Delta_c)` and `(v_c)` returned the synchronous / CDM-frame variables unchanged
(v_c = 0 identically), so the test compared the wrong variables. R3n stays FAIL as frozen.

Disclosed: a diagnostic printed the raw values of the corrected variables at five eta (not the residuals) before this
file was written.

R3n2 (new frozen check, otherwise identical to R3n): delta_c^N = make_frame_invariant(Delta_c, 'Newtonian')
(= Delta_c - 3 H sigma / k), v_c^N = make_frame_invariant(v_c, 'Newtonian') (= sigma + v_c), psi = Psi_N,
phi = Phi_N, theta = k v_c^N; same CAMB setup, k values, eta grid, 4th-order differences and scaling; line 1e-3;
twin theta = -k v_c^N must FAIL. If R3n2 passes, S13d = COMPLETE-WITH-NUMERICS with P17 named; the R3n FAIL is
recorded beside it in DEPARTURES.
