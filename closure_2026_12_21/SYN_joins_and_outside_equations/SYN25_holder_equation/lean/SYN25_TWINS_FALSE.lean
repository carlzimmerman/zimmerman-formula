import Mathlib

/-!
# FALSE TWIN of SYN25.lean: every theorem below has one thing in its statement made false, the lemmas and proofs are left alone.
Every theorem must fail to compile. What follows is the text of the true file.

# SYN25, part 1: the statements P1 to P6 of the frozen page

`a` is a0. `gb` is the pull of ordinary matter, `D` the held charge's own pull (its flux), `E` the push of equation 3: `D = E / (1 + E/a)`.
P2, P5 use units G = M_b = a0 = 1: a point mass 1 with held charge `X` inside radius `r`. P4, P6: `s = D/a0`, energy density `w s = -s - log (1 - s)`.
Lean certifies that the conclusions follow from the premises, not that nature uses the equation.
The theorems do not use one another, only the lemmas, so that each one of the false twin is tested on its own.
-/

namespace SYN25False

open Real Filter Topology

/-- net force per mass on held charge at radius `r`, charge `X` inside, point mass 1 -/
noncomputable def F (X r : ℝ) : ℝ := -1 / r ^ 2 + (X / r ^ 2) ^ 2 / (1 - X / r ^ 2)

/-- the push's energy density as a function of its flux `s` -/
noncomputable def w (s : ℝ) : ℝ := -s - log (1 - s)

/-! ## lemmas -/

lemma F_form {X r : ℝ} (hr : 0 < r) (h : X < r ^ 2) :
    F X r = (X * (1 + X) - r ^ 2) / (r ^ 2 * (r ^ 2 - X)) := by
  have h1 : r ^ 2 - X ≠ 0 := by linarith
  have h2 : r ≠ 0 := hr.ne'
  have h3 : 1 - X / r ^ 2 = (r ^ 2 - X) / r ^ 2 := by field_simp
  unfold F
  rw [h3]
  field_simp
  ring

lemma den_pos {X r : ℝ} (hr : 0 < r) (h : X < r ^ 2) : 0 < r ^ 2 * (r ^ 2 - X) :=
  mul_pos (by positivity) (by linarith)

lemma F_deriv {X r : ℝ} (hX : 0 < X) (hr : 0 < r) (h : r ^ 2 = X * (1 + X)) :
    HasDerivAt (F X) (-2 * (1 + X) / (X * r ^ 3)) r := by
  have hr0 : r ≠ 0 := hr.ne'
  have hX0 : X ≠ 0 := hX.ne'
  have hlt : X < r ^ 2 := by rw [h]; nlinarith
  have hd : r ^ 2 * (r ^ 2 - X) ≠ 0 := (den_pos hr hlt).ne'
  have e : F X =ᶠ[𝓝 r] fun x => (X * (1 + X) - x ^ 2) / (x ^ 2 * (x ^ 2 - X)) := by
    have h1 : ∀ᶠ x in 𝓝 r, 0 < x := lt_mem_nhds hr
    have h2 : ∀ᶠ x in 𝓝 r, X < x ^ 2 := (by fun_prop : Continuous fun x : ℝ => x ^ 2).continuousAt.eventually (lt_mem_nhds hlt)
    filter_upwards [h1, h2] with x a b using F_form a b
  have p : HasDerivAt (fun x : ℝ => x ^ 2) (2 * r) r := by simpa using hasDerivAt_pow 2 r
  have q := ((p.const_sub (X * (1 + X))).div (p.mul (p.sub_const X)) hd)
  refine (q.congr_of_eventuallyEq e).congr_deriv ?_
  have k : r ^ 2 - X = X ^ 2 := by rw [h]; ring
  have z : X * (1 + X) - r ^ 2 = 0 := by rw [h]; ring
  simp only [Pi.mul_apply, k, z, zero_mul, sub_zero]
  rw [div_eq_div_iff (by positivity) (by positivity)]
  linear_combination (-2 * r ^ 4 * X ^ 3) * h

lemma w_deriv {s : ℝ} (h : s < 1) : HasDerivAt w (s / (1 - s)) s := by
  have h1 : 1 - s ≠ 0 := by linarith
  have p : HasDerivAt (fun x : ℝ => 1 - x) (-1) s := by simpa using (hasDerivAt_id s).const_sub 1
  have q := (hasDerivAt_id s).neg.sub (p.log h1)
  refine q.congr_deriv ?_
  field_simp
  ring

lemma w_deriv2 {s : ℝ} (h : s < 1) : HasDerivAt (fun x : ℝ => x / (1 - x)) (1 / (1 - s) ^ 2) s := by
  have h1 : 1 - s ≠ 0 := by linarith
  have p : HasDerivAt (fun x : ℝ => 1 - x) (-1) s := by simpa using (hasDerivAt_id s).const_sub 1
  refine ((hasDerivAt_id s).div p h1).congr_deriv ?_
  simp

lemma w_deriv_eq {s : ℝ} (h : s < 1) : deriv w =ᶠ[𝓝 s] fun x => x / (1 - x) := by
  filter_upwards [gt_mem_nhds h] with x hx using (w_deriv hx).deriv

lemma w_close {s : ℝ} (h0 : 0 < s) (h1 : s < 1) : |w s / (s ^ 2 / 2) - 1| ≤ 2 * s / (1 - s) := by
  have k := Real.abs_log_sub_add_sum_range_le (x := s) (by rw [abs_of_pos h0]; exact h1) 2
  rw [abs_of_pos h0] at k
  have h2 : 0 < 1 - s := by linarith
  have e : w s / (s ^ 2 / 2) - 1
      = -((∑ i ∈ Finset.range 2, s ^ (i + 1) / ((i : ℝ) + 1)) + log (1 - s)) / (s ^ 2 / 2) := by
    simp only [Finset.sum_range_succ, Finset.sum_range_zero, w]
    field_simp
    push_cast
    ring
  rw [e, abs_div, abs_neg, abs_of_pos (by positivity : 0 < s ^ 2 / 2), div_le_iff₀ (by positivity)]
  refine k.trans (le_of_eq ?_)
  field_simp

lemma w_lim : Tendsto (fun s => w s / (s ^ 2 / 2)) (𝓝[>] 0) (𝓝 1) := by
  have b : Tendsto (fun s : ℝ => 2 * s / (1 - s)) (𝓝[>] 0) (𝓝 0) := by
    have c : ContinuousAt (fun s : ℝ => 2 * s / (1 - s)) 0 :=
      ContinuousAt.div (by fun_prop) (by fun_prop) (by norm_num)
    have := c.tendsto
    simp only [mul_zero, zero_div] at this
    exact this.mono_left nhdsWithin_le_nhds
  rw [tendsto_iff_dist_tendsto_zero]
  refine squeeze_zero' (Eventually.of_forall fun _ => dist_nonneg) ?_ b
  filter_upwards [Ioo_mem_nhdsGT (show (0 : ℝ) < 1 by norm_num)] with s hs
  rw [Real.dist_eq]
  exact w_close hs.1 hs.2

section pieces
variable {ι : Type*} [Fintype ι]

/-- the mean velocity of the pieces -/
noncomputable def mean (m : ι → ℝ) (v : ι → EuclideanSpace ℝ (Fin 3)) : EuclideanSpace ℝ (Fin 3) :=
  (∑ i, m i)⁻¹ • ∑ i, m i • v i

lemma mean_zero {m : ι → ℝ} (hm : ∀ i, 0 < m i) (v : ι → EuclideanSpace ℝ (Fin 3)) :
    ∑ i, m i • (v i - mean m v) = 0 := by
  rcases isEmpty_or_nonempty ι with hι | hι
  · simp
  · have hM : (∑ i, m i) ≠ 0 := (Finset.sum_pos (fun i _ => hm i) Finset.univ_nonempty).ne'
    simp only [smul_sub, Finset.sum_sub_distrib, ← Finset.sum_smul]
    rw [mean, smul_smul, mul_inv_cancel₀ hM, one_smul, sub_self]

lemma power_eq {m : ι → ℝ} (hm : ∀ i, 0 < m i) (v : ι → EuclideanSpace ℝ (Fin 3)) (γ : ℝ) :
    ∑ i, m i * inner ℝ (v i) (-(γ • (v i - mean m v))) = -γ * ∑ i, m i * ‖v i - mean m v‖ ^ 2 := by
  have z : ∑ i, m i * inner ℝ (mean m v) (v i - mean m v) = 0 := by
    have := congrArg (fun x => inner ℝ (mean m v) x) (mean_zero hm v)
    simpa [inner_sum, inner_smul_right] using this
  have t : ∀ i, m i * inner ℝ (v i) (-(γ • (v i - mean m v)))
      = -γ * (m i * ‖v i - mean m v‖ ^ 2) + -γ * (m i * inner ℝ (mean m v) (v i - mean m v)) := by
    intro i
    have s : inner ℝ (v i) (v i - mean m v)
        = ‖v i - mean m v‖ ^ 2 + inner ℝ (mean m v) (v i - mean m v) := by
      rw [← real_inner_self_eq_norm_sq, ← inner_add_left, sub_add_cancel]
    rw [inner_neg_right, inner_smul_right, s]
    ring
  rw [Finset.sum_congr rfl fun i _ => t i, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, z]
  ring

lemma sq_sum_nonneg {m : ι → ℝ} (hm : ∀ i, 0 < m i) (v : ι → EuclideanSpace ℝ (Fin 3)) :
    0 ≤ ∑ i, m i * ‖v i - mean m v‖ ^ 2 :=
  Finset.sum_nonneg fun i _ => mul_nonneg (hm i).le (by positivity)

end pieces

/-! ## P1 -/

theorem P1_rest_is_law_FALSE {a gb D E : ℝ} (ha : 0 < a) (hE : 0 < E) (hD : D = E / (1 + E / a))
    (hrest : E = gb + D) : E ^ 2 / (a - E) = gb := by
  have h : a + E ≠ 0 := by positivity
  have e : E / (1 + E / a) = a * E / (a + E) := by field_simp
  have g : gb = E - a * E / (a + E) := by rw [← e, ← hD]; linarith
  rw [g]
  field_simp
  ring

theorem P1_law_is_rest_FALSE {a gb E : ℝ} (ha : 0 < a) (hE : 0 < E) (hlaw : E ^ 2 / (a + E) = gb) :
    E = gb - E / (1 + E / a) := by
  have h : a + E ≠ 0 := by positivity
  have e : E / (1 + E / a) = a * E / (a + E) := by field_simp
  rw [e, ← hlaw]
  field_simp
  ring

/-! ## P2 -/

theorem P2_force_is_eq4_FALSE {X r D E : ℝ} (hr : 0 < r) (h : X < r ^ 2) (hE : 0 ≤ E)
    (hD : D = X / r ^ 2) (hpush : D = E / (1 + E)) : E - (1 / r ^ 2 + D) = -F X r := by
  have h1 : 1 + E ≠ 0 := by positivity
  have h2 : 1 - D ≠ 0 := by
    have : X / r ^ 2 < 1 := (div_lt_one (by positivity)).2 h
    rw [hD]; linarith
  have e : E = D / (1 - D) := by
    rw [eq_div_iff h2]
    have : D * (1 + E) = E := by rw [hpush]; field_simp
    linarith
  unfold F
  rw [← hD, e]
  field_simp
  ring

theorem P2_rest_allowed_FALSE {X : ℝ} (hX : 0 < X) :
    0 < √(X * (1 + X)) ∧ √(X * (1 + X)) ^ 2 < X := by
  refine ⟨by positivity, ?_⟩
  rw [sq_sqrt (by positivity)]
  nlinarith

theorem P2_unique_rest_FALSE {X r : ℝ} (hX : 0 < X) (hr : 0 < r) (h : X < r ^ 2) :
    F X r = 0 ↔ r = √(X * (1 - X)) := by
  rw [F_form hr h, div_eq_zero_iff, or_iff_left (den_pos hr h).ne', eq_comm (a := r),
    sqrt_eq_iff_mul_self_eq (by positivity) hr.le]
  constructor <;> intro k <;> linarith

theorem P2_outward_inside_FALSE {X r : ℝ} (hr : 0 < r) (h : X < r ^ 2) (hin : r < √(X * (1 + X))) :
    F X r < 0 := by
  rw [F_form hr h]
  have := (lt_sqrt hr.le).1 hin
  exact div_pos (by linarith) (den_pos hr h)

theorem P2_inward_outside_FALSE {X r : ℝ} (hr : 0 < r) (h : X < r ^ 2) (hout : √(X * (1 + X)) < r) :
    0 < F X r := by
  rw [F_form hr h]
  have := (sqrt_lt' hr).1 hout
  exact div_neg_of_neg_of_pos (by linarith) (den_pos hr h)

theorem P2_slope_FALSE {X : ℝ} (hX : 0 < X) :
    HasDerivAt (F X) (2 / (X ^ (5 / 2 : ℝ) * √(X + 1))) (√(X * (1 + X))) := by
  have hs : √(X * (1 + X)) ^ 2 = X * (1 + X) := sq_sqrt (by positivity)
  refine (F_deriv hX (by positivity) hs).congr_deriv ?_
  have e : X ^ (5 / 2 : ℝ) = X ^ 2 * √X := by
    rw [sqrt_eq_rpow, ← rpow_natCast X 2, ← rpow_add hX]
    norm_num
  have m : √(X * (1 + X)) = √X * √(X + 1) := by rw [add_comm 1 X, sqrt_mul hX.le]
  have c : √(X * (1 + X)) ^ 3 = X * (1 + X) * (√X * √(X + 1)) := by rw [pow_succ, hs, m]
  have p : 0 < √X := by positivity
  have q : 0 < √(X + 1) := by positivity
  rw [c, e]
  field_simp

/-! ## P3 -/

section
variable {ι : Type*} [Fintype ι]

theorem P3_momentum_kept_FALSE {m : ι → ℝ} (hm : ∀ i, 0 < m i) (v : ι → EuclideanSpace ℝ (Fin 3)) :
    ∑ i, m i • (v i + mean m v) = 0 := by
  exact mean_zero hm v

theorem P3_power_FALSE {m : ι → ℝ} (hm : ∀ i, 0 < m i) (v : ι → EuclideanSpace ℝ (Fin 3)) (γ : ℝ) :
    ∑ i, m i * inner ℝ (v i) (-(γ • (v i - mean m v))) = γ * ∑ i, m i * ‖v i - mean m v‖ ^ 2 := by
  exact power_eq hm v γ

theorem P3_only_takes_FALSE {m : ι → ℝ} (hm : ∀ i, 0 < m i) (v : ι → EuclideanSpace ℝ (Fin 3)) {γ : ℝ}
    (hγ : 0 ≤ γ) : ∑ i, m i * inner ℝ (v i) (γ • (v i - mean m v)) ≤ 0 := by
  rw [power_eq hm v γ]
  have := mul_nonneg hγ (sq_sum_nonneg hm v)
  linarith

theorem P3_none_iff_together_FALSE {m : ι → ℝ} (hm : ∀ i, 0 < m i) (v : ι → EuclideanSpace ℝ (Fin 3))
    {γ : ℝ} (hγ : 0 < γ) :
    ∑ i, m i * inner ℝ (v i) (-(γ • (v i - mean m v))) = 0 ↔ ∀ i, v i = 0 := by
  rw [power_eq hm v γ, mul_eq_zero, or_iff_right (by linarith : -γ ≠ 0),
    Finset.sum_eq_zero_iff_of_nonneg fun i _ => mul_nonneg (hm i).le (by positivity)]
  constructor
  · intro h i
    have := (mul_eq_zero.1 (h i (Finset.mem_univ i))).resolve_left (hm i).ne'
    exact sub_eq_zero.1 (norm_eq_zero.1 ((pow_eq_zero_iff two_ne_zero).1 this))
  · intro h i _
    simp [h i]

end

/-! ## P4 -/

theorem P4_second_deriv_FALSE {s : ℝ} (h1 : s < 1) : deriv (deriv w) s = 1 / (1 + s) ^ 2 := by
  rw [(w_deriv_eq h1).deriv_eq]
  exact (w_deriv2 h1).deriv

theorem P4_radial_gain_FALSE {s : ℝ} (h0 : 0 < s) (h1 : s < 1) : 0 < 1 / (1 - s) ^ 2 - 2 := by
  have h2 : 0 < 1 - s := by linarith
  rw [sub_pos, lt_div_iff₀ (by positivity)]
  nlinarith

theorem P4_sideways_gain_FALSE {s : ℝ} (h0 : 0 < s) (h1 : s < 1) :
    deriv w s / s - 1 = s / (1 + s) ∧ 0 < s / (1 - s) := by
  have h2 : 0 < 1 - s := by linarith
  rw [(w_deriv h1).deriv]
  refine ⟨?_, by positivity⟩
  field_simp
  ring

theorem P4_strictly_convex_FALSE : StrictConvexOn ℝ (Set.Ico 0 1) (fun s => w s - s ^ 2) := by
  have d : ∀ x : ℝ, x < 1 → HasDerivAt (fun s => w s - s ^ 2 / 2) (x / (1 - x) - x) x := by
    intro x hx
    have p : HasDerivAt (fun s : ℝ => s ^ 2 / 2) x x := by
      refine ((hasDerivAt_pow 2 x).div_const 2).congr_deriv ?_
      norm_num
    exact (w_deriv hx).sub p
  refine strictConvexOn_of_deriv2_pos (convex_Ico 0 1)
    (fun x hx => (d x hx.2).continuousAt.continuousWithinAt) ?_
  intro x hx
  rw [interior_Ico] at hx
  have e : deriv (fun s => w s - s ^ 2 / 2) =ᶠ[𝓝 x] fun y => y / (1 - y) - y := by
    filter_upwards [gt_mem_nhds hx.2] with y hy using (d y hy).deriv
  have f : deriv^[2] (fun s => w s - s ^ 2 / 2) x = 1 / (1 - x) ^ 2 - 1 := by
    simp only [Function.iterate_succ, Function.iterate_zero, Function.comp, id]
    rw [e.deriv_eq]
    exact ((w_deriv2 hx.2).sub (hasDerivAt_id x)).deriv
  rw [f]
  have h2 : 0 < 1 - x := by linarith [hx.2]
  rw [sub_pos, lt_div_iff₀ (by positivity)]
  nlinarith [hx.1]

/-! ## P5 -/

theorem P5_ratio_squared_FALSE {X r : ℝ} (hX : 0 < X) (hr : r = √(X * (1 + X))) :
    ((1 + X) / r ^ 2 / r) / (-deriv (F X) r) = X := by
  have h0 : 0 < r := by rw [hr]; positivity
  have hs : r ^ 2 = X * (1 + X) := by rw [hr]; exact sq_sqrt (by positivity)
  rw [(F_deriv hX h0 hs).deriv]
  field_simp

theorem P5_time_ratio_FALSE {X r : ℝ} (hX : 0 < X) (hr : r = √(X * (1 + X))) :
    (2 * π / √(-deriv (F X) r)) / (2 * π * √(r / ((1 + X) / r ^ 2))) = √X := by
  have h0 : 0 < r := by rw [hr]; positivity
  have hs : r ^ 2 = X * (1 + X) := by rw [hr]; exact sq_sqrt (by positivity)
  rw [(F_deriv hX h0 hs).deriv]
  have k : 0 < -(-2 * (1 + X) / (X * r ^ 3)) := by
    have : -(-2 * (1 + X) / (X * r ^ 3)) = 2 * (1 + X) / (X * r ^ 3) := by ring
    rw [this]; positivity
  have e : r / ((1 + X) / r ^ 2) = (-(-2 * (1 + X) / (X * r ^ 3)) * (X / 2))⁻¹ := by
    field_simp
  rw [e, sqrt_inv, sqrt_mul k.le]
  have k' := sqrt_pos.2 k
  have q : 0 < √(X / 2) := by positivity
  have hp := pi_pos
  generalize √(-(-2 * (1 + X) / (X * r ^ 3))) = A at *
  field_simp

/-! ## P6 -/

theorem P6_tension_small_FALSE :
    Tendsto (fun s : ℝ => (-s - log (1 - s)) / (s ^ 2 / 2)) (𝓝[>] 0) (𝓝 2) := by
  exact w_lim

theorem P6_warm_over_tension_FALSE :
    Tendsto (fun s : ℝ => (s / (1 - s)) ^ 2 / 2 / w s) (𝓝[>] 0) (𝓝 2) := by
  have c : Tendsto (fun s : ℝ => (1 / (1 - s)) ^ 2) (𝓝[>] 0) (𝓝 1) := by
    have c : ContinuousAt (fun s : ℝ => (1 / (1 - s)) ^ 2) 0 :=
      (ContinuousAt.div (by fun_prop) (by fun_prop) (by norm_num)).pow 2
    have := c.tendsto
    norm_num at this
    simpa using this.mono_left nhdsWithin_le_nhds
  have := c.div w_lim one_ne_zero
  rw [div_one] at this
  refine this.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with s hs
  have h : s ≠ 0 := ne_of_gt hs
  simp only [Pi.div_apply]
  rw [div_div_eq_mul_div]
  congr 1
  rw [div_pow, div_pow]
  ring

end SYN25False

#print axioms SYN25False.P1_rest_is_law_FALSE
#print axioms SYN25False.P1_law_is_rest_FALSE
#print axioms SYN25False.P2_force_is_eq4_FALSE
#print axioms SYN25False.P2_rest_allowed_FALSE
#print axioms SYN25False.P2_unique_rest_FALSE
#print axioms SYN25False.P2_outward_inside_FALSE
#print axioms SYN25False.P2_inward_outside_FALSE
#print axioms SYN25False.P2_slope_FALSE
#print axioms SYN25False.P3_momentum_kept_FALSE
#print axioms SYN25False.P3_power_FALSE
#print axioms SYN25False.P3_only_takes_FALSE
#print axioms SYN25False.P3_none_iff_together_FALSE
#print axioms SYN25False.P4_second_deriv_FALSE
#print axioms SYN25False.P4_radial_gain_FALSE
#print axioms SYN25False.P4_sideways_gain_FALSE
#print axioms SYN25False.P4_strictly_convex_FALSE
#print axioms SYN25False.P5_ratio_squared_FALSE
#print axioms SYN25False.P5_time_ratio_FALSE
#print axioms SYN25False.P6_tension_small_FALSE
#print axioms SYN25False.P6_warm_over_tension_FALSE
