import Mathlib

/-!
# BLW2: the window law switched on only in dense balls

Lean certifies that the conclusions follow from the premises, not the premises. `s` is the extra slope of the energy of one ball
(any continuous function), `Md` the mass at which the ball switches on, `D` the contrast.
-/

namespace BLW2
open MeasureTheory Filter Topology

/-- Extra energy of one ball holding mass `M`: nothing up to `Md`, then the extra slope summed from `Md`. -/
noncomputable def E (s : ℝ → ℝ) (Md M : ℝ) : ℝ := ∫ m in Md..(max M Md), s m

/-- **Off below the threshold.** -/
theorem off (s : ℝ → ℝ) (Md M : ℝ) (h : M ≤ Md) : E s Md M = 0 := by
  simp [E, max_eq_right h]

/-- **The energy has no jump.** -/
theorem energy_continuous (s : ℝ → ℝ) (hs : Continuous s) (Md : ℝ) : Continuous (E s Md) := by
  have h1 : Continuous fun x : ℝ => ∫ m in Md..x, s m :=
    intervalIntegral.continuous_primitive (fun a b => hs.intervalIntegrable a b) Md
  exact h1.comp (continuous_id.max continuous_const)

/-- **Silent to every order.** Below the threshold every derivative of the extra energy of a ball is zero. -/
theorem every_derivative_zero (s : ℝ → ℝ) (Md M : ℝ) (h : M < Md) (n : ℕ) : iteratedDeriv n (E s Md) M = 0 := by
  have e : E s Md =ᶠ[𝓝 M] fun _ => (0 : ℝ) := by
    filter_upwards [Iio_mem_nhds h] with x hx using off s Md x (le_of_lt hx)
  rw [e.iteratedDeriv_eq n]
  cases n <;> simp [iteratedDeriv_const]

/-- **The whole universe.** Balls `i` with mean mass `m i > 0` and bounded contrast `|b i| ≤ B`; threshold `D` times the mean with `D > 1`.
For every wave amplitude `ε` up to `(D-1)/(B+1)` the total extra energy, summed with any measure, is exactly zero. -/
theorem silent (I : Type*) [MeasurableSpace I] (μ : Measure I) (s : I → ℝ → ℝ) (m b : I → ℝ) (B D : ℝ)
    (hm : ∀ i, 0 < m i) (hb : ∀ i, |b i| ≤ B) (hB : 0 ≤ B) (hD : 1 < D) :
    ∀ ε : ℝ, |ε| ≤ (D - 1) / (B + 1) → ∫ i, E (s i) (D * m i) (m i * (1 + ε * b i)) ∂μ = 0 := by
  intro ε he
  have key : ∀ i, E (s i) (D * m i) (m i * (1 + ε * b i)) = 0 := by
    intro i
    apply off
    have h1 : ε * b i ≤ |ε| * |b i| := by rw [← abs_mul]; exact le_abs_self _
    have h2 : |ε| * |b i| ≤ (D - 1) / (B + 1) * B := mul_le_mul he (hb i) (abs_nonneg _) (by apply div_nonneg <;> linarith)
    have h3 : (D - 1) / (B + 1) * B ≤ D - 1 := by
      rw [div_mul_eq_mul_div, div_le_iff₀ (by linarith)]; nlinarith
    nlinarith [hm i]
  simp [key]

/-- **The price: a kink.** Just above the threshold the energy grows with the full extra slope at once, so the slope of the energy jumps
from `0` to `s Md`. -/
theorem slope_jumps (s : ℝ → ℝ) (hs : Continuous s) (Md : ℝ) :
    HasDerivWithinAt (E s Md) 0 (Set.Iic Md) Md ∧ HasDerivWithinAt (E s Md) (s Md) (Set.Ici Md) Md := by
  constructor
  · exact (hasDerivWithinAt_const Md (Set.Iic Md) (0 : ℝ)).congr (fun x hx => off s Md x hx) (off s Md Md le_rfl)
  · have h : HasDerivAt (fun x => ∫ m in Md..x, s m) (s Md) Md :=
      intervalIntegral.integral_hasDerivAt_right (hs.intervalIntegrable _ _) (hs.stronglyMeasurableAtFilter _ _) hs.continuousAt
    exact h.hasDerivWithinAt.congr (fun x hx => by simp [E, max_eq_left (Set.mem_Ici.mp hx)]) (by simp [E])

/-- **Why `D > 1` is needed.** With threshold at `D ≤ 1` times the mean, a positive slope and a slightly dense ball, the extra energy is not zero. -/
theorem not_silent_at_or_below_mean (D ε : ℝ) (hD : D ≤ 1) (he : 0 < ε) : 0 < E (fun _ => 1) (D * 1) (1 * (1 + ε * 1)) := by
  have h : D * 1 ≤ 1 * (1 + ε * 1) := by linarith
  simp only [E, max_eq_left h, intervalIntegral.integral_const, smul_eq_mul]; linarith

/-- **Reach.** In the weak-pull limit the share of the law left at distance `d = 2 R_D / x` is `1 - 3/(2x) + 1/(2x^3)`.
If a share of 90 per cent is left then `x ≥ 14.9`: the law is whole only inside about a seventh of the switching radius. -/
theorem reach (x : ℝ) (hx : 1 ≤ x) (h : 0.9 ≤ 1 - 3 / (2 * x) + 1 / (2 * x ^ 3)) : 14.9 ≤ x := by
  by_contra hc
  push_neg at hc
  have hx0 : 0 < x := by linarith
  have e : 1 - 3 / (2 * x) + 1 / (2 * x ^ 3) - 0.9 = (0.2 * x ^ 3 - 3 * x ^ 2 + 1) / (2 * x ^ 3) := by field_simp; ring
  have p : 0.2 * x ^ 3 - 3 * x ^ 2 + 1 < 0 := by
    have : 0.2 * x ^ 3 - 3 * x ^ 2 + 1 = x ^ 2 * (0.2 * x - 3) + 1 := by ring
    rw [this]
    rcases le_or_gt x 10 with h1 | h1
    · nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hx)]
    · nlinarith [mul_pos (sub_pos.mpr h1) (sub_pos.mpr h1)]
  have q : (0.2 * x ^ 3 - 3 * x ^ 2 + 1) / (2 * x ^ 3) < 0 := div_neg_of_neg_of_pos p (by positivity)
  linarith

end BLW2

#print axioms BLW2.energy_continuous
#print axioms BLW2.every_derivative_zero
#print axioms BLW2.silent
#print axioms BLW2.slope_jumps
#print axioms BLW2.not_silent_at_or_below_mean
#print axioms BLW2.reach
