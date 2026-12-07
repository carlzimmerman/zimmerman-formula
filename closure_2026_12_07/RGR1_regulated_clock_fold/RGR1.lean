/- RGR1 (rgr1_symbolic.out, rgr1_fold.out, rgr1_dof.out). decide / norm_num-free Int arithmetic on printed rational
instances only (cleared denominators). Adopts nothing.
(a) C2 Poisson symbol 1 + s l^2 k^2 at l = 1: s = +1 positive at k = 1, 2; s = -1 vanishes at k = 1 (the pole).
    Claimed second factor (alpha k^4 - mu^2) at alpha = mu = 1: k = 1/2 -> (1/16 - 1) * 16 = -15 < 0 (IR band);
    k = 2 -> 16 - 1 = 15 > 0 (positive above the edge).
    C2's supremum for rho0 < 0 is K|rho0| M against the baseline K|rho0| (M - 1): M > M - 1 (M = 11).
(b) X14 zero-charge fold time w / (K Sigma_b) = 1/2 at w = 1, K Sigma_b = 2: 2 * 1 = 1 * 2 (tau_f = 1/2).
    Charged criterion: largest omega_p^2 tau_f^2 = (1/2)(1/4) = 1/8 < 1/2: the charged control must fold.
(c) Count: (30 - 2 * 6 - 12) / 2 = 3 (DOF1's per-point count, unchanged by the regulators). The twin's count 4 is
    the sympy engine's output and is not certified here.
    R3 constraint factor at mu2 = 1: e2 = +1, k^4 + 2 k^2 + 2 > 0 at k = 0, 1, 2; e2 = -1, k^4 - 2 k^2 - 2 changes sign
    between k^2 = 2 (-2) and k^2 = 3 (1): a zero (rank change) for the wrong sign. -/
namespace RGR1
theorem c2_plus_positive_k1 : (1 + 1 * 1^2 : Int) > 0 := by decide
theorem c2_plus_positive_k2 : (1 + 1 * 2^2 : Int) > 0 := by decide
theorem c2_minus_pole_k1 : (1 - 1 * 1^2 : Int) = 0 := by decide
theorem claim_band_below_edge : (1 - 16 : Int) < 0 := by decide
theorem claim_positive_above_edge : (2^4 - 1 : Int) > 0 := by decide
theorem negative_charge_sup_exceeds_baseline : (11 : Int) > 11 - 1 := by decide
theorem x14_fold_time : (2 * 1 : Int) = 1 * 2 := by decide
theorem charged_control_folds : (1 * 1 : Int) * 2 < 1 * 8 := by decide
theorem formB_count : ((30 - 2 * 6 - 12) / 2 : Int) = 3 := by decide
theorem r3_plus_k0 : (0^4 + 2 * 0^2 + 2 : Int) > 0 := by decide
theorem r3_plus_k1 : (1^4 + 2 * 1^2 + 2 : Int) > 0 := by decide
theorem r3_plus_k2 : (2^4 + 2 * 2^2 + 2 : Int) > 0 := by decide
theorem r3_minus_sign_change : (2^2 - 2 * 2 - 2 : Int) < 0 ∧ (3^2 - 2 * 3 - 2 : Int) > 0 := by decide
end RGR1
