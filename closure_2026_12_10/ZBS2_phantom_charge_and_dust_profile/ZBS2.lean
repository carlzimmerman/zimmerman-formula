-- ZBS2: in MUT2's carrier (khronon-QUMOND, C5) the law's phantom is the khronon's conserved charge.
-- kappa = 1/2 and 5.41 FITTED. Information only; adopts nothing; changes no gate word.
-- Linear skeleton of the sympy result (zbs2_q1.out), all quantities times K, over Int:
--   lapPhi = Lap Phi, b = Lap(psi - chi) (the law term), c = mu_K^2 psi (the clock dust term), k = K rho_b.
--   Phi equation:      lapPhi - b + c = k
--   Noether charge:    KN = b - c          (dL/dxi_t, psi = Phi - xi_t: the law term enters through psi)
--   chi equation:      b = Kph             (the screened phantom)
theorem poisson_source_is_charge (lapPhi b c k KN : Int)
    (hPhi : lapPhi - b + c = k) (hN : KN = b - c) : lapPhi = k + KN := by omega
theorem phantom_in_charge (b c KN Kph : Int) (hN : KN = b - c) (hchi : b = Kph) : KN = Kph - c := by omega
-- Fall-back numbers (G0B_DERIVE2 N1-N3, units 1e-4): the delivered fraction D_3 max 0.1208 (any seed) is short of 1
-- by more than 8x, and the S-seed range 0.0095-0.0681 / 0.0086-0.0616 is the "1-7 %" wall.
theorem wall_short : 1208 * 8 < 10000 ∧ 10000 < 1208 * 9 := by decide
theorem wall_range : 95 ≤ 681 ∧ 681 < 10000 ∧ 86 ≤ 616 ∧ 616 < 10000 := by decide
