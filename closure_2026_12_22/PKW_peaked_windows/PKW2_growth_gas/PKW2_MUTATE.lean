import Mathlib

/-!
# PKW2, FAILING TWIN (statements altered; this file must not compile): small ripples on an even medium under the peaked window law
Lean certifies that conclusions follow from premises, not the premises. One window: even density `r`, ripple `r (1 + ε a)` after smoothing, lump part `r ε b`,
so `c = ε b / (1 + ε a)`; `e` is the value of the law's function there, `m` the power of the weight.
-/
namespace PKW2
open MeasureTheory Filter Topology Asymptotics

/-- Extra energy density of one window (up to the constant -2 pi G). -/
noncomputable def W (m : ℕ) (r e a b ε : ℝ) : ℝ := (r * (1 + ε * a)) ^ 2 * e * (max (ε * b / (1 + ε * a)) 0) ^ m

/-- **One window: the extra energy is at most a constant times `|ε|^m`.** -/
theorem window_bound (m : ℕ) (r e K a b B ε : ℝ) (he : 0 ≤ e) (hK : e ≤ K) (ha : |ε * a| ≤ 1 / 2) (hb : |b| ≤ B) :
    |W m r e a b ε| ≤ (9 / 4 * (2 * B) ^ m) * (r ^ 2 * K) * |ε| ^ (m + 1) := by
  obtain ⟨h1, h2⟩ := abs_le.mp ha
  have hp : 0 < 1 + ε * a := by linarith
  have hB : 0 ≤ B := le_trans (abs_nonneg _) hb
  have hc0 : 0 ≤ max (ε * b / (1 + ε * a)) 0 := le_max_right _ _
  have hc : max (ε * b / (1 + ε * a)) 0 ≤ 2 * B * |ε| := by
    apply max_le _ (by positivity)
    rw [div_le_iff₀ hp]
    have h3 : ε * b ≤ |ε| * B := le_trans (le_abs_self _) (by rw [abs_mul]; exact mul_le_mul_of_nonneg_left hb (abs_nonneg _))
    nlinarith [mul_nonneg hB (abs_nonneg ε)]
  have hcm := pow_le_pow_left₀ hc0 hc m
  have hW : 0 ≤ W m r e a b ε := by unfold W; positivity
  rw [abs_of_nonneg hW]; unfold W
  have hr : (r * (1 + ε * a)) ^ 2 ≤ 9 / 4 * r ^ 2 := by
    have : (1 + ε * a) ^ 2 ≤ 9 / 4 := by nlinarith
    calc (r * (1 + ε * a)) ^ 2 = r ^ 2 * (1 + ε * a) ^ 2 := by ring
      _ ≤ r ^ 2 * (9 / 4) := mul_le_mul_of_nonneg_left this (sq_nonneg r)
      _ = 9 / 4 * r ^ 2 := by ring
  calc (r * (1 + ε * a)) ^ 2 * e * (max (ε * b / (1 + ε * a)) 0) ^ m
      ≤ (9 / 4 * r ^ 2) * K * (2 * B * |ε|) ^ m := by
        apply mul_le_mul (mul_le_mul hr hK he (by positivity)) hcm (pow_nonneg hc0 m)
        have : 0 ≤ K := le_trans he hK
        positivity
    _ = _ := by rw [mul_pow]; ring

/-- **All windows and places together.** `r i ^ 2 * K i` summable over windows, ripples bounded: the whole extra energy is `O(|ε|^m)`. -/
theorem total_bound {I : Type*} [MeasurableSpace I] (μ : Measure I) (m : ℕ) (r K a b : I → ℝ) (e : I → ℝ → ℝ) (A B : ℝ)
    (hA : 0 < A) (ha : ∀ i, |a i| ≤ A) (hb : ∀ i, |b i| ≤ B) (he : ∀ i ε, 0 ≤ e i ε) (hK : ∀ i ε, e i ε ≤ K i)
    (hint : Integrable (fun i => r i ^ 2 * K i) μ) (ε : ℝ) (hε : |ε| ≤ 1 / (2 * A)) :
    |∫ i, W m (r i) (e i ε) (a i) (b i) ε ∂μ| ≤ (9 / 4 * (2 * B) ^ m * ∫ i, r i ^ 2 * K i ∂μ) * |ε| ^ m := by
  have hsmall : ∀ i, |ε * a i| ≤ 1 / 2 := fun i => by
    rw [abs_mul]
    calc |ε| * |a i| ≤ 1 / (2 * A) * A := mul_le_mul hε (ha i) (abs_nonneg _) (by positivity)
      _ = 1 / 2 := by field_simp
  have h := norm_integral_le_of_norm_le (μ := μ) (f := fun i => W m (r i) (e i ε) (a i) (b i) ε)
    (g := fun i => (9 / 4 * (2 * B) ^ m) * (r i ^ 2 * K i) * |ε| ^ m) ((hint.const_mul _).mul_const _)
    (Eventually.of_forall fun i => by rw [Real.norm_eq_abs]; exact window_bound m _ _ _ _ _ B ε (he i ε) (hK i ε) (hsmall i) (hb i))
  rw [Real.norm_eq_abs, integral_mul_const, integral_const_mul] at h
  exact h

/-- **So for `m = 3` nothing is left at second order in the energy**, that is at first order in the pull: small enough ripples feel nothing extra. -/
theorem silent_at_second_order (U : ℝ → ℝ) (C δ : ℝ) (hδ : 0 < δ) (h : ∀ ε, |ε| ≤ δ → |U ε| ≤ C * |ε| ^ 2) :
    U =o[𝓝 0] fun ε => ε ^ 2 := by
  have h1 : U =O[𝓝 0] fun ε : ℝ => ε ^ 3 := by
    apply IsBigO.of_bound C
    filter_upwards [Metric.closedBall_mem_nhds (0 : ℝ) hδ] with ε hx
    have : |ε| ≤ δ := by simpa [Real.dist_eq] using hx
    simpa [Real.norm_eq_abs, abs_pow] using h ε this
  exact h1.trans_isLittleO (isLittleO_pow_pow (by norm_num))

/-- **And not less than that:** a crest with `b = 1` costs exactly `ε^m`; the silence is of order `m`, not beyond. -/
theorem order_exactly (m : ℕ) (ε : ℝ) (h : 0 < ε) : W m 1 1 0 1 ε = ε ^ (m + 1) := by simp [W, max_eq_left h.le]

/-- At `m = 2` the second order is there: `U = ε^2` is not small against `ε^2`. -/
theorem two_is_not_enough : ¬ ((fun ε : ℝ => W 3 1 1 0 1 ε) =o[𝓝 0] fun ε => ε ^ 2) := by
  intro h
  have h2 := (h.def (c := 1 / 2) (by norm_num)).filter_mono (nhdsWithin_le_nhds (s := Set.Ioi 0))
  obtain ⟨x, hx, hp⟩ := (h2.and self_mem_nhdsWithin).exists
  have hp' : (0 : ℝ) < x := hp
  simp only [order_exactly 2 x hp', Real.norm_eq_abs] at hx
  have : 0 < |x ^ 2| := by positivity
  linarith

/-- **Many small clumps and a long wave.** At a fixed lump part `p`, more even matter `ρ` always means less extra energy (`m = 3`: `ρ^2 e (p/ρ)^3`), whenever `e`
falls with its argument. The slope with respect to `ρ` therefore pushes away from places rich in clumps. -/
theorem more_background_less_energy (e : ℝ → ℝ) (β p x y : ℝ) (hβ : 0 < β) (hp : 0 < p) (hx : 0 < x) (hxy : x < y)
    (hpos : ∀ u, 0 < u → 0 < e u) (hanti : ∀ u v, 0 < u → u ≤ v → e v ≤ e u) :
    y ^ 2 * e (β * y) * (p / y) ^ 1 < x ^ 2 * e (β * x) * (p / x) ^ 1 := by
  have hy : 0 < y := hx.trans hxy
  have e1 : ∀ z : ℝ, 0 < z → z ^ 2 * e (β * z) * (p / z) ^ 3 = p ^ 3 * (e (β * z) / z) := fun z hz => by field_simp
  rw [e1 y hy, e1 x hx]
  apply mul_lt_mul_of_pos_left _ (by positivity)
  have h1 : e (β * y) ≤ e (β * x) := hanti _ _ (by positivity) (mul_le_mul_of_nonneg_left hxy.le hβ.le)
  calc e (β * y) / y ≤ e (β * x) / y := div_le_div_of_nonneg_right h1 hy.le
    _ < e (β * x) / x := div_lt_div_of_pos_left (hpos _ (by positivity)) hx hxy
end PKW2
#print axioms PKW2.window_bound
#print axioms PKW2.total_bound
#print axioms PKW2.silent_at_second_order
#print axioms PKW2.order_exactly
#print axioms PKW2.two_is_not_enough
#print axioms PKW2.more_background_less_energy
