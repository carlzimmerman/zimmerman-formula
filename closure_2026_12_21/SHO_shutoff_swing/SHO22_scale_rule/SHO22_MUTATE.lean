import Mathlib

/-!
# SHO22 MUTATE: every theorem after the line MUTATED TWINS is wrong and must fail. The scale rule applied to the energy, and thin layers

Units: accelerations in a0.  x = total pull, `simple x = x/(1+x)` = extra pull of the adopted law.
Physical premises are hypotheses or definitions, named PREMISE.  They are NOT proved here.
-/

open Filter Topology

noncomputable section

namespace SHO22

/-- The adopted law, extra pull in units of a0. -/
def simple (x : ℝ) : ℝ := x / (1 + x)

/-- PREMISE A: an energy function `W` obeys the scale rule of the map `p` with weights a, b and dropped piece g. -/
def EnergyRule (p W : ℝ → ℝ) (a b : ℝ) (g : ℝ → ℝ) : Prop :=
  ∀ x, 0 ≤ x → W (2 * x) = a * W x + b * W (p x) + g x

/-- The adopted energy function with vacuum constant V. -/
def Wad (V x : ℝ) : ℝ := V + x ^ 2 - 2 * x + 2 * Real.log (1 + x)

/-! ## A. The constant -/

/-- Homogeneous rule: the constant is zero, or the total weight is 1. -/
theorem homogeneous_zero_or_weight_one {p W : ℝ → ℝ} {a b : ℝ} (hp : p 0 = 0)
    (h : EnergyRule p W a b (fun _ => 0)) : W 0 = 0 ∨ a + b = 1 := by
  have h0 := h 0 le_rfl
  rw [mul_zero, hp] at h0
  have : W 0 * (1 - (a + b)) = 0 := by linarith
  rcases mul_eq_zero.mp this with h1 | h1
  · exact Or.inl h1
  · exact Or.inr (by linarith)

/-- Total weight 1: every constant may be added, so the constant is free. -/
theorem weight_one_free {p W : ℝ → ℝ} {a b : ℝ} {g : ℝ → ℝ} (hab : a + b = 1)
    (h : EnergyRule p W a b g) (C : ℝ) : EnergyRule p (fun x => W x + C) a b g := by
  intro x hx
  have := h x hx
  have e : C = a * C + b * C := by rw [← add_mul, hab, one_mul]
  simp only
  linarith

/-- Rule with a dropped piece: only its value at zero field enters the constant. -/
theorem constant_from_drop {p W : ℝ → ℝ} {a b : ℝ} {g : ℝ → ℝ} (hp : p 0 = 0)
    (h : EnergyRule p W a b g) : W 0 * (1 - (a + b)) = g 0 := by
  have h0 := h 0 le_rfl
  rw [mul_zero, hp] at h0
  linarith

/-- The trade: any constant C is reached by changing the dropped piece by a constant. -/
theorem every_constant_has_a_drop {p W : ℝ → ℝ} {a b : ℝ} {g : ℝ → ℝ}
    (h : EnergyRule p W a b g) (C : ℝ) :
    EnergyRule p (fun x => W x + C) a b (fun x => g x + (1 - (a + b)) * C) := by
  intro x hx
  have := h x hx
  simp only
  linarith

/-- The sum over steps, at zero field, is the geometric series of the piece dropped at zero field. -/
theorem sum_of_drops {T W g : ℝ → ℝ} {s : ℝ} (hs : |s| < 1) (hT : T 0 = 0)
    (h : ∀ x, 0 ≤ x → W x = s * W (T x) + g x) :
    HasSum (fun n : ℕ => s ^ n * g (T^[n] 0)) (W 0) := by
  have hit : ∀ n : ℕ, T^[n] 0 = 0 := fun n => Function.iterate_fixed hT n
  have h0 := h 0 le_rfl
  rw [hT] at h0
  have hne : (1 - s) ≠ 0 := by have := (abs_lt.mp hs).2; linarith
  have e : W 0 = (1 - s)⁻¹ * g 0 := by field_simp; linarith
  rw [e]
  simp only [hit]
  exact (hasSum_geometric_of_abs_lt_one hs).mul_right (g 0)

/-- The adopted energy obeys an exact rule with weights 1, 1.  The dropped piece is rational and holds the constant itself. -/
theorem adopted_energy_rule (V : ℝ) :
    EnergyRule simple (Wad V) 1 1 (fun x => 3 * x ^ 2 - 2 * x - simple x ^ 2 + 2 * simple x - V) := by
  intro x hx
  have h1 : (0:ℝ) < 1 + x := by linarith
  have h2 : (0:ℝ) < 1 + simple x := by unfold simple; positivity
  have e : Real.log (1 + 2 * x) = Real.log (1 + x) + Real.log (1 + simple x) := by
    rw [← Real.log_mul h1.ne' h2.ne']; congr 1; unfold simple; field_simp; ring
  simp only [Wad]
  rw [e]; ring

/-! ## B. Thin layers -/

/-- PREMISE B: one thin layer.  For a weak pull it takes away x^2 at leading order; nothing else about it is fixed. -/
def ThinLayer (q : ℝ → ℝ) : Prop := ∃ K δ : ℝ, 0 ≤ K ∧ 0 < δ ∧ ∀ x, 0 < x → x < δ → |q x - x + x ^ 2| ≤ K * x ^ 3

lemma layer_step {q : ℝ → ℝ} (hq : ThinLayer q) : ∃ C δ : ℝ, 0 ≤ C ∧ 0 < δ ∧
    ∀ x, 0 < x → x < δ → 0 < q x ∧ q x ≤ x ∧ |1 / q x - 1 / x - 1| ≤ C * x := by
  obtain ⟨K, δ, hK, hδ, h⟩ := hq
  refine ⟨2 * (1 + 2 * K), min δ (1 / (2 * (1 + K))), by positivity, by positivity, ?_⟩
  intro x hx hxd
  have hx1 := h x hx (lt_of_lt_of_le hxd (min_le_left _ _))
  have hx2 : x * (2 * (1 + K)) < 1 := (lt_div_iff₀ (by positivity)).mp (lt_of_lt_of_le hxd (min_le_right _ _))
  obtain ⟨l, u⟩ := abs_le.mp hx1
  have hKx : 0 ≤ K * x := by positivity
  have hxle : x ≤ 1 := by nlinarith
  have hx3 : K * x ^ 3 ≤ K * x * x := by
    have : K * x ^ 3 = K * x * x * x := by ring
    rw [this]; exact mul_le_of_le_one_right (by positivity) hxle
  have hlow : x / 2 ≤ q x := by nlinarith
  have hqpos : 0 < q x := by linarith
  have hup : q x ≤ x := by
    have : K * x ^ 3 ≤ x ^ 2 := by
      have : K * x ^ 3 = K * x * x ^ 2 := by ring
      rw [this]; exact mul_le_of_le_one_left (by positivity) (by nlinarith)
    linarith
  refine ⟨hqpos, hup, ?_⟩
  have e : 1 / q x - 1 / x - 1 = (x ^ 3 - (q x - x + x ^ 2) * (1 + x)) / (x * q x) := by
    field_simp; ring
  rw [e, abs_div, abs_of_pos (mul_pos hx hqpos), div_le_iff₀ (mul_pos hx hqpos)]
  have h3 : 0 < x ^ 3 := by positivity
  have b1 : |x ^ 3 - (q x - x + x ^ 2) * (1 + x)| ≤ x ^ 3 * (1 + 2 * K) := by
    calc |x ^ 3 - (q x - x + x ^ 2) * (1 + x)| ≤ |x ^ 3| + |(q x - x + x ^ 2) * (1 + x)| := abs_sub _ _
      _ = x ^ 3 + |q x - x + x ^ 2| * (1 + x) := by
          rw [abs_mul, abs_of_pos h3, abs_of_pos (by linarith : (0:ℝ) < 1 + x)]
      _ ≤ x ^ 3 + (K * x ^ 3) * 2 := by
          have := mul_le_mul hx1 (by linarith : 1 + x ≤ 2) (by linarith) (by positivity : 0 ≤ K * x ^ 3)
          linarith
      _ = x ^ 3 * (1 + 2 * K) := by ring
  have b2 : x ^ 3 * (1 + 2 * K) ≤ 2 * (1 + 2 * K) * x * (x * q x) := by
    have : 0 ≤ (1 + 2 * K) * x ^ 2 * (2 * q x - x) := by
      apply mul_nonneg (by positivity); linarith
    nlinarith
  exact b1.trans b2

lemma layers_bound {q : ℝ → ℝ} {C δ : ℝ} (hC : 0 ≤ C)
    (h : ∀ x, 0 < x → x < δ → 0 < q x ∧ q x ≤ x ∧ |1 / q x - 1 / x - 1| ≤ C * x)
    {z : ℝ} (hz : 0 < z) (hzd : z < δ) (k : ℕ) :
    0 < q^[k] z ∧ q^[k] z ≤ z ∧ |1 / q^[k] z - 1 / z - k| ≤ k * (C * z) := by
  induction k with
  | zero => simp [hz]
  | succ k ih =>
    obtain ⟨i1, i2, i3⟩ := ih
    obtain ⟨s1, s2, s3⟩ := h _ i1 (lt_of_le_of_lt i2 hzd)
    rw [Function.iterate_succ_apply']
    refine ⟨s1, s2.trans i2, ?_⟩
    have m : C * q^[k] z ≤ C * z := mul_le_mul_of_nonneg_left i2 hC
    push_cast
    rw [abs_le] at i3 s3 ⊢
    constructor <;> linarith [i3.1, i3.2, s3.1, s3.2]

/-- MAIN THEOREM B.  Many thin layers, whatever the law of one layer, give the adopted law. -/
theorem thin_layers {q : ℝ → ℝ} (hq : ThinLayer q) {x : ℝ} (hx : 0 < x) :
    Tendsto (fun n : ℕ => (n : ℝ) * q^[n] (x / n)) atTop (𝓝 (simple x)) := by
  obtain ⟨C, δ, hC, hδ, h⟩ := layer_step hq
  have hz : Tendsto (fun n : ℕ => x / (n : ℝ)) atTop (𝓝 0) := tendsto_const_div_atTop_nhds_zero_nat x
  have hinv : Tendsto (fun n : ℕ => 1 / ((n : ℝ) * q^[n] (x / n))) atTop (𝓝 (1 / x + 1)) := by
    rw [tendsto_iff_dist_tendsto_zero]
    have hb : Tendsto (fun n : ℕ => C * (x / (n : ℝ))) atTop (𝓝 0) := by simpa using hz.const_mul C
    refine squeeze_zero' (Eventually.of_forall fun n => dist_nonneg) ?_ hb
    filter_upwards [hz.eventually (gt_mem_nhds hδ), eventually_gt_atTop 0] with n hn hn0
    have hn' : (0:ℝ) < n := by exact_mod_cast hn0
    obtain ⟨b1, _, b3⟩ := layers_bound hC h (div_pos hx hn') hn n
    rw [Real.dist_eq]
    have e : 1 / ((n : ℝ) * q^[n] (x / n)) - (1 / x + 1) = (1 / q^[n] (x / n) - 1 / (x / n) - n) / n := by
      field_simp; ring
    rw [e, abs_div, abs_of_pos hn', div_le_iff₀ hn']
    linarith
  have hne : 1 / x + 1 ≠ 0 := by positivity
  have := hinv.inv₀ hne
  have e2 : (1 / x + 1)⁻¹ = simple x := by unfold simple; field_simp
  rw [e2] at this
  simpa using this

/-- A layer law that is odd (as a smooth law for a vector must be) cannot have a quadratic loss. -/
theorem odd_layer_no_quadratic_loss {q : ℝ → ℝ} {c K δ : ℝ} (hδ : 0 < δ) (hodd : ∀ x, q (-x) = -q x)
    (h : ∀ x, |x| < δ → |q x - x + c * x ^ 2| ≤ K * |x| ^ 3) : c = 0 := by
  by_contra hc
  have hc' : 0 < |c| := abs_pos.mpr hc
  have hKp : 0 < |K| + 1 := by positivity
  set x := min (δ / 2) (|c| / (2 * (|K| + 1))) with hxdef
  have hx : 0 < x := by positivity
  have hxδ : |x| < δ := by rw [abs_of_pos hx]; linarith [min_le_left (δ / 2) (|c| / (2 * (|K| + 1)))]
  have h1 := h x hxδ
  have h2 := h (-x) (by rwa [abs_neg])
  rw [hodd, abs_neg] at h2
  rw [abs_of_pos hx] at h1 h2
  have hsum : |2 * c * x ^ 2| ≤ 2 * (K * x ^ 3) := by
    have e : 2 * c * x ^ 2 = (q x - x + c * x ^ 2) + (-q x - -x + c * (-x) ^ 2) := by ring
    rw [e]; exact (abs_add_le _ _).trans (by linarith)
  rw [abs_mul, abs_mul, abs_of_pos (by positivity : (0:ℝ) < x ^ 2), abs_of_pos (by norm_num : (0:ℝ) < 2)] at hsum
  have h3 : |c| ≤ K * x := by
    have : |c| * x ^ 2 ≤ (K * x) * x ^ 2 := by nlinarith
    exact le_of_mul_le_mul_right this (by positivity)
  have h4 : x * (2 * (|K| + 1)) ≤ |c| := (le_div_iff₀ (by positivity)).mp (min_le_right _ _)
  have h5 : K * x ≤ |K| * x := mul_le_mul_of_nonneg_right (le_abs_self K) hx.le
  nlinarith

/-! ## C. Quadratic loss -/

/-- The pull after depth t of the loss dx/dt = -x^2. -/
def flow (x t : ℝ) : ℝ := x / (1 + t * x)

theorem flow_solves {x t : ℝ} (hx : 0 ≤ x) (ht : 0 ≤ t) : HasDerivAt (flow x) (-(flow x t) ^ 2) t := by
  have h1 : (1 + t * x) ≠ 0 := by positivity
  have hd : HasDerivAt (fun t : ℝ => 1 + t * x) x t := by
    simpa using ((hasDerivAt_id t).mul_const x).const_add 1
  have h2 := (hasDerivAt_const t x).div hd h1
  have e : -(flow x t) ^ 2 = (0 * (1 + t * x) - x * x) / (1 + t * x) ^ 2 := by
    unfold flow; rw [div_pow]; ring
  rw [e]
  exact h2

/-- Zero field loses nothing, so the lost energy cannot be a vacuum energy. -/
theorem no_loss_at_zero_field (t : ℝ) : (0:ℝ) ^ 2 - (flow 0 t) ^ 2 = 0 := by simp [flow]

/-- The lost energy at unit depth is above every bound, so it is not one number either. -/
theorem loss_unbounded (M : ℝ) : ∃ x, 0 < x ∧ M < x ^ 2 - (flow x 1) ^ 2 := by
  refine ⟨|M| + 2, by positivity, ?_⟩
  have hM := abs_nonneg M
  have h1 : 0 ≤ flow (|M| + 2) 1 := by unfold flow; positivity
  have h2 : flow (|M| + 2) 1 ≤ 1 := by
    unfold flow; rw [div_le_one (by positivity)]; linarith
  nlinarith [le_abs_self M]

/-- PREMISE C (inhomogeneous rule): unit-time flow of dx/dt = h^2 - x^2, h^2 = V/3 (sympy checks that it solves it). -/
def flowH (h x : ℝ) : ℝ := (x + h * Real.tanh h) / (1 + x * Real.tanh h / h)

/-- A dark-energy term in the loss gives a pull where there is no field. -/
theorem source_gives_pull_at_zero {h : ℝ} (hh : 0 < h) : 0 < flowH h 0 := by
  have : 0 < Real.tanh h := by
    rw [Real.tanh_eq_sinh_div_cosh]; exact div_pos (Real.sinh_pos_iff.mpr hh) (Real.cosh_pos h)
  unfold flowH; simp; positivity

/-- Depth d of the loss in units of the horizon: V = 3 d^2.  kappa = 1/2 is the same statement as d^2 = 32 pi/3. -/
theorem depth_trade {κ V d : ℝ} (hd : 0 < d) (hκ : 0 < κ) (hV : V = 3 * d ^ 2) (hk : κ ^ 2 = 8 * Real.pi / V) :
    κ = 1 / 2 ↔ d ^ 2 = 32 * Real.pi / 3 := by
  have hVp : 0 < V := by rw [hV]; positivity
  rw [eq_div_iff hVp.ne', hV] at hk
  constructor
  · rintro rfl; linarith
  · intro h
    rw [h] at hk
    have hp := Real.pi_pos
    have : κ ^ 2 = 1 / 4 := by
      have : Real.pi * (κ ^ 2 - 1 / 4) = 0 := by linarith
      rcases mul_eq_zero.mp this with h | h <;> linarith
    nlinarith

/-! # MUTATED TWINS -/

theorem homogeneous_zero_or_weight_one_MUT {p W : ℝ → ℝ} {a b : ℝ} (hp : p 0 = 0)
    (h : EnergyRule p W a b (fun _ => 0)) : W 0 = 0 ∨ a + b = 2 := by
  have h0 := h 0 le_rfl
  rw [mul_zero, hp] at h0
  have : W 0 * (1 - (a + b)) = 0 := by linarith
  rcases mul_eq_zero.mp this with h1 | h1
  · exact Or.inl h1
  · exact Or.inr (by linarith)

theorem weight_one_free_MUT {p W : ℝ → ℝ} {a b : ℝ} {g : ℝ → ℝ} (hab : a + b = 2)
    (h : EnergyRule p W a b g) (C : ℝ) : EnergyRule p (fun x => W x + C) a b g := by
  intro x hx
  have := h x hx
  have e : C = a * C + b * C := by rw [← add_mul, hab, one_mul]
  simp only
  linarith

theorem constant_from_drop_MUT {p W : ℝ → ℝ} {a b : ℝ} {g : ℝ → ℝ} (hp : p 0 = 0)
    (h : EnergyRule p W a b g) : W 0 * (1 + (a + b)) = g 0 := by
  have h0 := h 0 le_rfl
  rw [mul_zero, hp] at h0
  linarith

theorem every_constant_has_a_drop_MUT {p W : ℝ → ℝ} {a b : ℝ} {g : ℝ → ℝ}
    (h : EnergyRule p W a b g) (C : ℝ) :
    EnergyRule p (fun x => W x + C) a b (fun x => g x + (1 + (a + b)) * C) := by
  intro x hx
  have := h x hx
  simp only
  linarith

theorem sum_of_drops_MUT {T W g : ℝ → ℝ} {s : ℝ} (hs : |s| < 1) (hT : T 0 = 0)
    (h : ∀ x, 0 ≤ x → W x = s * W (T x) + g x) :
    HasSum (fun n : ℕ => s ^ n * g (T^[n] 0)) (2 * W 0) := by
  have hit : ∀ n : ℕ, T^[n] 0 = 0 := fun n => Function.iterate_fixed hT n
  have h0 := h 0 le_rfl
  rw [hT] at h0
  have hne : (1 - s) ≠ 0 := by have := (abs_lt.mp hs).2; linarith
  have e : W 0 = (1 - s)⁻¹ * g 0 := by field_simp; linarith
  rw [e]
  simp only [hit]
  exact (hasSum_geometric_of_abs_lt_one hs).mul_right (g 0)

theorem adopted_energy_rule_MUT (V : ℝ) :
    EnergyRule simple (Wad V) 1 1 (fun x => 3 * x ^ 2 - 2 * x - simple x ^ 2 + 2 * simple x + V) := by
  intro x hx
  have h1 : (0:ℝ) < 1 + x := by linarith
  have h2 : (0:ℝ) < 1 + simple x := by unfold simple; positivity
  have e : Real.log (1 + 2 * x) = Real.log (1 + x) + Real.log (1 + simple x) := by
    rw [← Real.log_mul h1.ne' h2.ne']; congr 1; unfold simple; field_simp; ring
  simp only [Wad]
  rw [e]; ring

theorem thin_layers_MUT {q : ℝ → ℝ} (hq : ThinLayer q) {x : ℝ} (hx : 0 < x) :
    Tendsto (fun n : ℕ => (n : ℝ) * q^[n] (x / n)) atTop (𝓝 (simple (2 * x))) := by
  obtain ⟨C, δ, hC, hδ, h⟩ := layer_step hq
  have hz : Tendsto (fun n : ℕ => x / (n : ℝ)) atTop (𝓝 0) := tendsto_const_div_atTop_nhds_zero_nat x
  have hinv : Tendsto (fun n : ℕ => 1 / ((n : ℝ) * q^[n] (x / n))) atTop (𝓝 (1 / x + 1)) := by
    rw [tendsto_iff_dist_tendsto_zero]
    have hb : Tendsto (fun n : ℕ => C * (x / (n : ℝ))) atTop (𝓝 0) := by simpa using hz.const_mul C
    refine squeeze_zero' (Eventually.of_forall fun n => dist_nonneg) ?_ hb
    filter_upwards [hz.eventually (gt_mem_nhds hδ), eventually_gt_atTop 0] with n hn hn0
    have hn' : (0:ℝ) < n := by exact_mod_cast hn0
    obtain ⟨b1, _, b3⟩ := layers_bound hC h (div_pos hx hn') hn n
    rw [Real.dist_eq]
    have e : 1 / ((n : ℝ) * q^[n] (x / n)) - (1 / x + 1) = (1 / q^[n] (x / n) - 1 / (x / n) - n) / n := by
      field_simp; ring
    rw [e, abs_div, abs_of_pos hn', div_le_iff₀ hn']
    linarith
  have hne : 1 / x + 1 ≠ 0 := by positivity
  have := hinv.inv₀ hne
  have e2 : (1 / x + 1)⁻¹ = simple x := by unfold simple; field_simp
  rw [e2] at this
  simpa using this

theorem odd_layer_no_quadratic_loss_MUT {q : ℝ → ℝ} {c K δ : ℝ} (hδ : 0 < δ) (hodd : ∀ x, q (-x) = -q x)
    (h : ∀ x, |x| < δ → |q x - x + c * x ^ 2| ≤ K * |x| ^ 3) : c = 1 := by
  by_contra hc
  have hc' : 0 < |c| := abs_pos.mpr hc
  have hKp : 0 < |K| + 1 := by positivity
  set x := min (δ / 2) (|c| / (2 * (|K| + 1))) with hxdef
  have hx : 0 < x := by positivity
  have hxδ : |x| < δ := by rw [abs_of_pos hx]; linarith [min_le_left (δ / 2) (|c| / (2 * (|K| + 1)))]
  have h1 := h x hxδ
  have h2 := h (-x) (by rwa [abs_neg])
  rw [hodd, abs_neg] at h2
  rw [abs_of_pos hx] at h1 h2
  have hsum : |2 * c * x ^ 2| ≤ 2 * (K * x ^ 3) := by
    have e : 2 * c * x ^ 2 = (q x - x + c * x ^ 2) + (-q x - -x + c * (-x) ^ 2) := by ring
    rw [e]; exact (abs_add_le _ _).trans (by linarith)
  rw [abs_mul, abs_mul, abs_of_pos (by positivity : (0:ℝ) < x ^ 2), abs_of_pos (by norm_num : (0:ℝ) < 2)] at hsum
  have h3 : |c| ≤ K * x := by
    have : |c| * x ^ 2 ≤ (K * x) * x ^ 2 := by nlinarith
    exact le_of_mul_le_mul_right this (by positivity)
  have h4 : x * (2 * (|K| + 1)) ≤ |c| := (le_div_iff₀ (by positivity)).mp (min_le_right _ _)
  have h5 : K * x ≤ |K| * x := mul_le_mul_of_nonneg_right (le_abs_self K) hx.le
  nlinarith

theorem flow_solves_MUT {x t : ℝ} (hx : 0 ≤ x) (ht : 0 ≤ t) : HasDerivAt (flow x) ((flow x t) ^ 2) t := by
  have h1 : (1 + t * x) ≠ 0 := by positivity
  have hd : HasDerivAt (fun t : ℝ => 1 + t * x) x t := by
    simpa using ((hasDerivAt_id t).mul_const x).const_add 1
  have h2 := (hasDerivAt_const t x).div hd h1
  have e : -(flow x t) ^ 2 = (0 * (1 + t * x) - x * x) / (1 + t * x) ^ 2 := by
    unfold flow; rw [div_pow]; ring
  rw [e]
  exact h2

theorem no_loss_at_zero_field_MUT (t : ℝ) : (0:ℝ) ^ 2 - (flow 0 t) ^ 2 = 1 := by simp [flow]

theorem loss_unbounded_MUT (M : ℝ) : ∃ x, 0 < x ∧ x ^ 2 - (flow x 1) ^ 2 < M := by
  refine ⟨|M| + 2, by positivity, ?_⟩
  have hM := abs_nonneg M
  have h1 : 0 ≤ flow (|M| + 2) 1 := by unfold flow; positivity
  have h2 : flow (|M| + 2) 1 ≤ 1 := by
    unfold flow; rw [div_le_one (by positivity)]; linarith
  nlinarith [le_abs_self M]

theorem source_gives_pull_at_zero_MUT {h : ℝ} (hh : 0 < h) : flowH h 0 < 0 := by
  have : 0 < Real.tanh h := by
    rw [Real.tanh_eq_sinh_div_cosh]; exact div_pos (Real.sinh_pos_iff.mpr hh) (Real.cosh_pos h)
  unfold flowH; simp; positivity

theorem depth_trade_MUT {κ V d : ℝ} (hd : 0 < d) (hκ : 0 < κ) (hV : V = 3 * d ^ 2) (hk : κ ^ 2 = 8 * Real.pi / V) :
    κ = 1 / 2 ↔ d ^ 2 = 16 * Real.pi / 3 := by
  have hVp : 0 < V := by rw [hV]; positivity
  rw [eq_div_iff hVp.ne', hV] at hk
  constructor
  · rintro rfl; linarith
  · intro h
    rw [h] at hk
    have hp := Real.pi_pos
    have : κ ^ 2 = 1 / 4 := by
      have : Real.pi * (κ ^ 2 - 1 / 4) = 0 := by linarith
      rcases mul_eq_zero.mp this with h | h <;> linarith
    nlinarith

end SHO22
