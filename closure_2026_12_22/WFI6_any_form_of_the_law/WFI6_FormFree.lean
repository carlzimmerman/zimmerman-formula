import Mathlib

/-! WFI6: the arithmetic of the form-free step. No astronomy is proved here: only what follows if the pull depends on ordinary matter alone.
kappa = 1/2, 5.41 and L* are FITTED and do not enter. -/
namespace WFI6
open Real

/-- Any law, local or not: the pull is some functional of the ordinary matter's distribution. Two galaxies that pull differently at some distance
do not hold the same ordinary matter. -/
theorem different_pull_different_matter {Matter : Type*} (pull : Matter → ℝ → ℝ) (red blue : Matter) (r : ℝ)
    (h : pull red r ≠ pull blue r) : red ≠ blue := fun e => h (by rw [e])

/-- A law of Newton's pull alone: equal M / r^2, equal pull, whatever the function. -/
theorem one_curve (F : ℝ → ℝ) (G M₁ M₂ r₁ r₂ : ℝ) (h : M₁ / r₁ ^ 2 = M₂ / r₂ ^ 2) :
    F (G * (M₁ / r₁ ^ 2)) = F (G * (M₂ / r₂ ^ 2)) := by rw [h]

/-- Deep law, V^4 = k M: the mass ratio is the speed ratio to the fourth power. -/
theorem deep_law_price {k M₁ M₂ v₁ v₂ : ℝ} (hk : 0 < k) (e₁ : v₁ ^ 4 = k * M₁) (e₂ : v₂ ^ 4 = k * M₂) :
    M₁ / M₂ = (v₁ / v₂) ^ 4 := by
  rw [div_pow, e₁, e₂, mul_div_mul_left _ _ hk.ne']

/-- A law in which pull climbs with mass to the power p: the mass ratio is the pull ratio to the power 1/p. -/
theorem power_law_price {k p M₁ M₂ : ℝ} (hk : 0 < k) (hp : p ≠ 0) (h₁ : 0 < M₁) (h₂ : 0 < M₂) :
    M₁ / M₂ = ((k * M₁ ^ p) / (k * M₂ ^ p)) ^ (1 / p) := by
  rw [mul_div_mul_left _ _ hk.ne', ← div_rpow h₁.le h₂.le, ← rpow_mul (div_pos h₁ h₂).le, mul_one_div_cancel hp, rpow_one]

/-- The steeper the climb, the cheaper: a law may not claim a steeper climb than the sky shows. -/
theorem steeper_is_cheaper {R p q : ℝ} (hR : 0 < R) (hR1 : R ≤ 1) (hp : 0 < p) (hpq : p ≤ q) :
    log (1 / R) / q ≤ log (1 / R) / p :=
  div_le_div_of_nonneg_left (log_nonneg (by rw [le_div_iff₀ hR]; linarith)) hp hpq

/-- The framework's law g^2 / (a + g) = n solved for g. -/
noncomputable def pull (a n : ℝ) : ℝ := n / 2 + √(n ^ 2 / 4 + n * a)

theorem pull_solves {a n : ℝ} (ha : 0 < a) (hn : 0 < n) : pull a n ^ 2 / (a + pull a n) = n := by
  have h : 0 ≤ n ^ 2 / 4 + n * a := by positivity
  have hs := sq_sqrt h
  have hp : 0 < a + pull a n := by unfold pull; positivity
  rw [div_eq_iff hp.ne']; unfold pull; nlinarith

/-- The usual one-line rule for an outside field, inner pull = pull (n + m) - pull m, never strengthens the pull. -/
theorem outside_field_weakens {a n m : ℝ} (ha : 0 ≤ a) (hn : 0 ≤ n) (hm : 0 ≤ m) : pull a (n + m) - pull a m ≤ pull a n := by
  have hA : 0 ≤ n ^ 2 / 4 + n * a := by positivity
  have hB : 0 ≤ m ^ 2 / 4 + m * a := by positivity
  have h1 : n / 2 ≤ √(n ^ 2 / 4 + n * a) := le_sqrt_of_sq_le (by nlinarith [mul_nonneg hn ha])
  have h2 : m / 2 ≤ √(m ^ 2 / 4 + m * a) := le_sqrt_of_sq_le (by nlinarith [mul_nonneg hm ha])
  have h3 : n / 2 * (m / 2) ≤ √(n ^ 2 / 4 + n * a) * √(m ^ 2 / 4 + m * a) := mul_le_mul h1 h2 (by positivity) (sqrt_nonneg _)
  have key : √((n + m) ^ 2 / 4 + (n + m) * a) ≤ √(n ^ 2 / 4 + n * a) + √(m ^ 2 / 4 + m * a) := by
    rw [sqrt_le_left (by positivity)]; nlinarith [sq_sqrt hA, sq_sqrt hB]
  unfold pull; linarith

end WFI6

#print axioms WFI6.different_pull_different_matter
#print axioms WFI6.one_curve
#print axioms WFI6.deep_law_price
#print axioms WFI6.power_law_price
#print axioms WFI6.steeper_is_cheaper
#print axioms WFI6.pull_solves
#print axioms WFI6.outside_field_weakens
