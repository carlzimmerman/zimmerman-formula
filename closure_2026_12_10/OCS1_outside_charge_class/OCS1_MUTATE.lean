-- MUTATE twin: claims the Jeans window is open (min cap >= forest). Must fail.
-- OCS1: outside-charge-class construction from the record's clues. Information only; adopts nothing; changes no gate
-- word. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
-- Linear skeletons of the sympy results (ocs1.out), all quantities times K, over Int.
-- F1 clock: Phi equation lapPhi = k + X, X = -px - c ; xi charge N = -px - c  (px = d_x P, c = mu^2 psi)
theorem F1_in_class (lapPhi k px c X N : Int) (hX : lapPhi = k + X) (hXv : X = -px - c) (hN : N = -px - c) :
    lapPhi = k + N := by omega
-- F2 share's potential flow: X = s - px, phi charge N = -s + px, so X = -N (the polarisation sits in the number)
theorem F2_in_class (s px X N : Int) (hX : X = s - px) (hN : N = -s + px) : X = -N := by omega
-- F2 empty: the multiplier equation gives B = 0; a = d_x B; on a lattice a_i = B_{i+1} - B_i = 0
theorem F2_empty (B0 B1 a : Int) (h0 : B0 = 0) (h1 : B1 = 0) (ha : a = B1 - B0) : a = 0 := by omega
-- F3 empty: P_t + v P_x = 0 with P = 0 everywhere at t0 keeps P = 0 (one explicit Euler step on a lattice)
theorem F3_empty (P0 P1 Pnext v dt : Int) (h0 : P0 = 0) (h1 : P1 = 0) (hs : Pnext = P0 - dt * v * (P1 - P0)) :
    Pnext = 0 := by subst h0; subst h1; simp at hs; exact hs
-- Pair A numbers (units 1e-4 for ratios; 1e-2 per Mpc for mu):
-- G10a with the share present: most favourable reading max 0.8654 (canonical) / 0.8500 (alt) > lines 0.345 / 0.215
theorem g10a_fails : 3450 < 8654 ∧ 2150 < 8500 := by decide
-- Jeans window empty: min cap 2.80 / 2.22 per Mpc < forest 17.02 / 17.02 < BBN 8.89e6
theorem jeans_open : 1702 ≤ 280 ∧ 222 < 1702 ∧ 1702 < 889000000 := by decide
-- Pair C: G11a best additive layout 98.7 / 95.1 and bare law 113.7 / 126.8 all above the line 73.7 (units 0.1)
theorem g11a_fails : 737 < 987 ∧ 737 < 951 ∧ 737 < 1137 ∧ 737 < 1268 := by decide
