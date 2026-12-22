import Mathlib
/-! # HOT: the algebra behind the heat-factor route. kappa is NOT derived here; kappa = 1/2 stays FITTED.
1. `linear_net`: absorbing cancels stimulated making. `linear_state_free`: if the commutator is a number, its mean is that number in every state
   (`E` is any linear functional with `E 1 = 1`), so the steady pull of a linear field cannot depend on heat, on noise, or on a one-way membrane.
2. `pair_net`, `pair_cold`: making minus absorbing a pair is `1 + n + m`, and `1 + n` when the partner is absent. `crossed`: with the crossed process `1 + 2 n`.
3. `levels`: two levels with upper weight `r` give `1 + (1 + r) n`, `n = q/(1-q)`.
4. The law `b = g (1 - exp (-g/A))`: `below_newton`, `weak_floor` (`b A <= g^2`), `below_formB` (`g^2 <= b (g + A)`: never above form B at the same scale), `law_mono`.
5. `kappa_sq`: `a0 = (1+r) c H/(2 pi)` and `G rho = 3 H^2/(8 pi)` give `kappa^2 = 2 (1+r)^2/(3 pi)`; `not_half`, `r_one_out`: for `r = 0` it is not `1/4`, for `r = 1` it is above `(0.92)^2`.
6. `fermi3_short`, `fermi2_short`: `4/pi` and `exp gamma` are below the window's lower edge 5.15. The gap equations themselves are not certified. -/
open Real
namespace HOT

theorem linear_net (n : ℝ) : (1 + n) - n = 1 := by ring

theorem linear_state_free {R : Type*} [Ring R] [Algebra ℝ R] (E : R →ₗ[ℝ] ℝ) (h1 : E 1 = 1) (x p : R) (k : ℝ)
    (h : x * p - p * x = algebraMap ℝ R k) : E (x * p - p * x) = k := by
  rw [h, Algebra.algebraMap_eq_smul_one, map_smul, h1, smul_eq_mul, mul_one]

theorem pair_net (n m : ℝ) : (1 + n) * (1 + m) - n * m = 1 + n + m := by ring

theorem pair_cold (n : ℝ) : (1 + n) * (1 + 0) - n * 0 = 1 + n := by ring

theorem crossed (n : ℝ) : ((1 + n) * (1 + 0) - n * 0) + (n * (1 + 0) - (1 + n) * 0) = 1 + 2 * n := by ring

theorem levels {q : ℝ} (r : ℝ) (h : q < 1) : (1 + r * q) / (1 - q) = 1 + (1 + r) * (q / (1 - q)) := by
  have : (1 - q) ≠ 0 := by linarith
  field_simp; ring

/-- the heat-factor law -/
noncomputable def law (A g : ℝ) : ℝ := g * (1 - exp (-(g / A)))

theorem below_newton {A g : ℝ} (hg : 0 < g) : law A g < g := by
  unfold law; nlinarith [exp_pos (-(g / A))]

theorem weak_floor {A g : ℝ} (hA : 0 < A) (hg : 0 < g) : law A g * A ≤ g ^ 2 := by
  have h := add_one_le_exp (-(g / A))
  have k : (1 - exp (-(g / A))) * A ≤ g := by
    have : (g / A) * A = g := by field_simp
    nlinarith
  unfold law; nlinarith

theorem below_formB {A g : ℝ} (hA : 0 < A) (hg : 0 < g) : g ^ 2 ≤ law A g * (g + A) := by
  have h := add_one_le_exp (g / A)
  have e : exp (-(g / A)) * exp (g / A) = 1 := by rw [← exp_add]; simp
  have p := exp_pos (-(g / A))
  have k : exp (-(g / A)) * (g / A + 1) ≤ 1 := by nlinarith
  have c : (g / A) * A = g := by field_simp
  have k2 : exp (-(g / A)) * (g + A) ≤ A := by
    have : exp (-(g / A)) * (g + A) = (exp (-(g / A)) * (g / A + 1)) * A := by rw [mul_assoc, add_mul, c, one_mul]
    rw [this]; nlinarith
  unfold law; nlinarith

theorem law_mono {A g k : ℝ} (hA : 0 < A) (hg : 0 < g) (hk : g < k) : law A g < law A k := by
  have h1 : exp (-(k / A)) < exp (-(g / A)) := exp_lt_exp.mpr (neg_lt_neg (div_lt_div_of_pos_right hk hA))
  have h2 : exp (-(g / A)) < 1 := by rw [exp_lt_one_iff]; have := div_pos hg hA; linarith
  unfold law; nlinarith

theorem kappa_sq {c H a0 Grho k r : ℝ} (hc : 0 < c) (hH : 0 < H) (ha : a0 = (1 + r) * (c * H / (2 * π)))
    (hG : Grho = 3 * H ^ 2 / (8 * π)) (hk : a0 ^ 2 = k ^ 2 * c ^ 2 * Grho) : k ^ 2 = 2 * (1 + r) ^ 2 / (3 * π) := by
  have hp := pi_pos
  subst ha hG
  field_simp at hk ⊢
  nlinarith

theorem not_half : (2 * (1 + 0) ^ 2 / (3 * π) : ℝ) ≠ 1 / 4 := by
  intro h
  have hp := pi_gt_three
  rw [div_eq_div_iff (by positivity) (by norm_num)] at h
  linarith

theorem r_one_out : (0.92 : ℝ) ^ 2 < 2 * (1 + 1) ^ 2 / (3 * π) := by
  rw [lt_div_iff₀ (by positivity)]; nlinarith [pi_lt_d2]

theorem fermi3_short : 4 / π < 5.15 := by
  rw [div_lt_iff₀ pi_pos]; nlinarith [pi_gt_three]

theorem fermi2_short : exp eulerMascheroniConstant < 5.15 := by
  have h := eulerMascheroniConstant_lt_two_thirds
  have : exp eulerMascheroniConstant < exp 1 := exp_lt_exp.mpr (by linarith)
  linarith [exp_one_lt_d9]

end HOT
#print axioms HOT.linear_net
#print axioms HOT.linear_state_free
#print axioms HOT.pair_net
#print axioms HOT.pair_cold
#print axioms HOT.crossed
#print axioms HOT.levels
#print axioms HOT.below_newton
#print axioms HOT.weak_floor
#print axioms HOT.below_formB
#print axioms HOT.law_mono
#print axioms HOT.kappa_sq
#print axioms HOT.not_half
#print axioms HOT.r_one_out
#print axioms HOT.fermi3_short
#print axioms HOT.fermi2_short
