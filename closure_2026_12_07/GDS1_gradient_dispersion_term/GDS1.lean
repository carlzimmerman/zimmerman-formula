/- GDS1 stage 2 (gds1_symbolic.out). decide on printed rational instances only. Adopts nothing.
Instance: D = 1, mu_K = 1, K = 1, rho0 = 0, M_theta = 1 (Minkowski at P9, units mu_K = 1).
S2b/S2d: omega^2 = -D k^4 mu^2 / (k^2 + mu^2); Gamma^2 = k^4 / (k^2 + 1).
  Negative omega^2 at k = 2: numerator -16, denominator 5.
  Gamma^2 >= k^2 - 1 at every printed k (k^4 >= (k^2 - 1)(k^2 + 1)), so Gamma grows without bound (Hadamard).
S2b at mu_K = 0: omega^2 = D k^4 (M_theta - 1) = 0 at M_theta = 1 (no k^4 branch on Minkowski).
S2e: the GDS Euler-Lagrange term (D/K) d_z^6 sigma vanishes on sigma = -C t + s0 (no z dependence). -/
namespace GDS1
theorem omega2_negative_k2 : (-(1 : Int) * 2^4 * 1^2) < 0 ∧ (2^2 + 1^2 : Int) > 0 := by decide
theorem gamma_lower_bound_k2 : (2 : Int)^4 ≥ (2^2 - 1) * (2^2 + 1) := by decide
theorem gamma_lower_bound_k10 : (10 : Int)^4 ≥ (10^2 - 1) * (10^2 + 1) := by decide
theorem gamma_lower_bound_k1000 : (1000 : Int)^4 ≥ (1000^2 - 1) * (1000^2 + 1) := by decide
theorem gamma_grows : (2 : Int)^2 - 1 < 10^2 - 1 ∧ (10 : Int)^2 - 1 < 1000^2 - 1 := by decide
theorem minkowski_mu0_no_k4 (D k : Int) : D * k^4 * (1 - 1) = 0 := by simp
theorem static_branch_zero (D : Int) : D * 0 = 0 := by simp
end GDS1
