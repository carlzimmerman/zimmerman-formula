import LCC28_Near
import LCC28_Radial

/-!
# LCC28, part 11: a floor under a late even slice (T5)

`floor T x = 4/5 T (1 - √(T/r))`. It is nil at r = T, goes to 4/5 T far away, and is 2/5 T at r = 4T. In flat space it bends upward more than an
even slice may, by a fixed part of `T^(3/2) r^(-5/2)`. What the field changes in the equation is smaller than that by `C/√T`. So for large T no
even slice with `f < r/2` beyond T can pass below it: at a lowest place of `f - floor` slope and second slopes would contradict the equation.
Information only; adopts nothing; moves no gate word.
-/

open Set Filter Topology Metric
open scoped Gradient InnerProductSpace

namespace LCC28

noncomputable section

variable {Z : Zone} {S : Slice} {T : ℝ}

/-- **the floor** -/
def floor (T : ℝ) (x : Space) : ℝ := 4 / 5 * T * (1 - √(T / ‖x‖))

/-- the floor as a function of r² -/
def floorH (T y : ℝ) : ℝ := 4 / 5 * T - 4 / 5 * T * √T * y ^ (-(1 / 4) : ℝ)
/-- its slope in r² -/
def floorH1 (T y : ℝ) : ℝ := 1 / 5 * T * √T * y ^ (-(5 / 4) : ℝ)
/-- its second slope in r² -/
def floorH2 (T y : ℝ) : ℝ := -(1 / 4) * T * √T * y ^ (-(9 / 4) : ℝ)

/-- `floorH1` is the slope of `floorH` -/
theorem floorH_slope (T : ℝ) {y : ℝ} (hy : 0 < y) : HasDerivAt (floorH T) (floorH1 T y) y := by
  refine (((Real.hasDerivAt_rpow_const (Or.inl hy.ne')).const_mul (4 / 5 * T * √T)).const_sub (4 / 5 * T)).congr_deriv ?_
  rw [floorH1, show (-(1 / 4) : ℝ) - 1 = -(5 / 4) by norm_num]; ring

/-- `floorH2` is the slope of `floorH1` -/
theorem floorH1_slope (T : ℝ) {y : ℝ} (hy : 0 < y) : HasDerivAt (floorH1 T) (floorH2 T y) y := by
  refine ((Real.hasDerivAt_rpow_const (Or.inl hy.ne')).const_mul (1 / 5 * T * √T)).congr_deriv ?_
  rw [floorH2, show (-(5 / 4) : ℝ) - 1 = -(9 / 4) by norm_num]; ring

/-- four times r² times the second slope is -5 times the first -/
theorem floorH2_eq (T : ℝ) {y : ℝ} (hy : 0 < y) : 4 * floorH2 T y * y = -(5 * floorH1 T y) := by
  have h : y ^ (-(9 / 4) : ℝ) * y = y ^ (-(5 / 4) : ℝ) := by
    nth_rw 2 [← Real.rpow_one y]; rw [← Real.rpow_add hy]; norm_num
  rw [floorH1, floorH2, ← h]; ring

/-- written in r² it is the same floor -/
theorem floor_eq (hT : 0 ≤ T) {x : Space} (hx : 0 < ‖x‖) : floor T x = floorH T (‖x‖ ^ 2) := by
  have h : (‖x‖ ^ 2) ^ (-(1 / 4) : ℝ) = (√‖x‖)⁻¹ := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul hx.le, ← pow_half hx]; norm_num
  rw [floor, floorH, h, Real.sqrt_div hT]; ring

/-- the slope of the floor in r², at r² -/
theorem floorH1_eq {r : ℝ} (hr : 0 < r) : floorH1 T (r ^ 2) = 1 / 5 * T * √T / (r ^ 2 * √r) := by
  have h : (r ^ 2) ^ (-(5 / 4) : ℝ) = r ^ (-(5 / 2) : ℝ) := by
    rw [← Real.rpow_two, ← Real.rpow_mul hr.le]; norm_num
  rw [floorH1, h, pow_five_half hr]; rfl

/-- far away the floor stands at 4/5 T -/
theorem floor_far (T : ℝ) : Tendsto (floor T) (cocompact Space) (𝓝 (4 / 5 * T)) := by
  have h1 : Tendsto (fun x : Space => T / ‖x‖) (cocompact Space) (𝓝 0) := (tendsto_norm_cocompact_atTop (E := Space)).const_div_atTop T
  have h2 := (Real.continuous_sqrt.tendsto 0).comp h1
  rw [Real.sqrt_zero] at h2
  have h3 := (h2.const_sub 1).const_mul (4 / 5 * T)
  rwa [sub_zero, mul_one] at h3

/-- a double sum of products is at most nine times the largest product -/
theorem nine {a b : Fin 3 → Fin 3 → ℝ} {α β : ℝ} (ha : ∀ i j, |a i j| ≤ α) (hb : ∀ i j, |b i j| ≤ β) :
    |∑ i, ∑ j, a i j * b i j| ≤ 9 * (α * β) := by
  have h : ∀ i j, |a i j * b i j| ≤ α * β := fun i j => by
    rw [abs_mul]; exact mul_le_mul (ha i j) (hb i j) (abs_nonneg _) ((abs_nonneg _).trans (ha i j))
  calc |∑ i, ∑ j, a i j * b i j| ≤ ∑ i, |∑ j, a i j * b i j| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ i : Fin 3, ∑ j : Fin 3, |a i j * b i j| := Finset.sum_le_sum fun i _ => Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ _i : Fin 3, ∑ _j : Fin 3, α * β := Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ => h i j
    _ = _ := by simp; ring

/-- **the floor bends the wrong way for an even slice:** if at a place beyond T an even slice had the floor's slope, lay below it there and bent
at least as much in every direction, the equation would fail -/
theorem floor_bends (h8 : H8 Z S) (hT1 : Z.R1 < T) (hT : (200 * Z.C) ^ 2 ≤ T) {x : Space} (hx : T ≤ ‖x‖) (h0 : 0 ≤ S.f x)
    (hf : S.f x ≤ ‖x‖ / 2) (hfT : S.f x ≤ 4 / 5 * T) (hg : ∇ S.f x = (2 * floorH1 T (‖x‖ ^ 2)) • x)
    (hH : 0 ≤ ∑ i, ∑ j, S.A x (S.f x) (∇ S.f x) i j *
      (slope2 S.f x i j - ((if i = j then 2 * floorH1 T (‖x‖ ^ 2) else 0) + 4 * floorH2 T (‖x‖ ^ 2) * (x i * x j)))) : False := by
  have hT0 : 0 < T := Z.R1_pos.trans hT1
  have hxf : x ∈ far Z.R1 := hT1.trans_le hx
  have hC := Z.C_pos
  set r := ‖x‖ with hr
  have hr0 : 0 < r := hT0.trans_le hx
  have hqT := Real.sqrt_pos.mpr hT0
  have hqr := Real.sqrt_pos.mpr hr0
  have hqq : √T ≤ √r := Real.sqrt_le_sqrt hx
  have hT2 : √T * √T = T := Real.mul_self_sqrt hT0.le
  have hr2 : √r * √r = r := Real.mul_self_sqrt hr0.le
  have hCT : 200 * Z.C ≤ √T := by rw [Real.le_sqrt (by positivity) hT0.le]; exact hT
  have hk := floorH1_eq (T := T) hr0
  have hl := floorH2_eq T (show 0 < r ^ 2 by positivity)
  set k := floorH1 T (r ^ 2) with hkdef
  set l := floorH2 T (r ^ 2)
  have hk0 : 0 < k := by rw [hk]; positivity
  -- the slope of the floor is at most 2/5
  have hkr : 2 * k * r ≤ 2 / 5 := by
    have : 2 * k * r = 2 / 5 * ((T * √T) / (r * √r)) := by rw [hk]; field_simp
    rw [this]
    have h9 : (T * √T) / (r * √r) ≤ 1 := by rw [div_le_one (by positivity)]; gcongr
    linarith
  have hp : ‖∇ S.f x‖ = 2 * k * r := by rw [hg, norm_smul, Real.norm_of_nonneg (by positivity), hr]
  have hp2 : ‖∇ S.f x‖ ≤ 1 / 2 := by rw [hp]; linarith
  have hs : 4 * k ^ 2 * r ^ 2 ≤ 4 / 25 := by nlinarith [mul_pos hk0 hr0]
  have hs0 : 0 < 4 * k ^ 2 * r ^ 2 := by positivity
  -- flat space: what the equation reads for the floor
  have e1 := round_equation (x := x) (k := k) (l := l) (by rw [← hr]; linarith)
  rw [← hr, hl] at e1
  have e2 : 3 / 7 * k ≤ 6 * k + -(5 * k) + 4 * k ^ 2 * r ^ 2 / (1 - 4 * k ^ 2 * r ^ 2) * (2 * k + -(5 * k)) := by
    have h9 : 4 * k ^ 2 * r ^ 2 / (1 - 4 * k ^ 2 * r ^ 2) ≤ 4 / 21 := by
      rw [div_le_div_iff₀ (by linarith) (by norm_num)]; linarith
    nlinarith
  -- what the field changes in it
  have e3 : ∀ i j, |(if i = j then 2 * k else 0) + 4 * l * (x i * x j)| ≤ 7 * k := fun i j => by
    have hxi : |x i| ≤ r := PiLp.norm_apply_le x i
    have hxj : |x j| ≤ r := PiLp.norm_apply_le x j
    have h9 : |4 * l * (x i * x j)| ≤ 5 * k := by
      have hl4 : |4 * l| * (r * r) = 5 * k := by
        have : |4 * l| * (r * r) = |4 * l * r ^ 2| := by
          rw [abs_mul (4 * l) (r ^ 2), abs_of_pos (by positivity : 0 < r ^ 2)]; ring
        rw [this, hl, abs_neg, abs_of_pos (by positivity)]
      rw [abs_mul (4 * l), ← hl4, abs_mul (x i)]
      gcongr
    have h10 : |(if i = j then 2 * k else 0 : ℝ)| ≤ 2 * k := by
      split_ifs
      · rw [abs_of_pos (by positivity)]
      · rw [abs_zero]; positivity
    exact (abs_add_le _ _).trans (by linarith)
  have e4 := nine (fun i j => h8.near_flat x hxf _ _ h0 hf hp2 i j) e3
  have e5 := h8.low x hxf _ _ h0 hf hp2
  have e6 := h8.even x hxf hf
  rw [← hr, pow_half hr0] at e4
  rw [← hr, pow_five_half hr0, pow_three_half hr0, hp] at e5
  have e7 : S.f x * (r ^ 2 * √r)⁻¹ ≤ 4 * k / √T := by
    calc S.f x * (r ^ 2 * √r)⁻¹ ≤ 4 / 5 * T * (r ^ 2 * √r)⁻¹ := by gcongr
      _ = 4 * k / √T := by rw [hk]; field_simp
  have e8 : 2 * k * r * (r * √r)⁻¹ ≤ 2 * k / √T := by
    have : 2 * k * r * (r * √r)⁻¹ = 2 * k / √r := by field_simp
    rw [this]; gcongr
  have e9 : (√r)⁻¹ ≤ (√T)⁻¹ := by gcongr
  have e10 : 9 * (Z.C * (√r)⁻¹ * (7 * k)) ≤ 63 * k * (Z.C * (√T)⁻¹) := by
    have : Z.C * (√r)⁻¹ ≤ Z.C * (√T)⁻¹ := by gcongr
    nlinarith
  have e11 : Z.C * (S.f x * (r ^ 2 * √r)⁻¹ + 2 * k * r * (r * √r)⁻¹) ≤ 6 * k * (Z.C * (√T)⁻¹) := by
    have h9 : Z.C * (S.f x * (r ^ 2 * √r)⁻¹ + 2 * k * r * (r * √r)⁻¹) ≤ Z.C * (4 * k / √T + 2 * k / √T) := by gcongr
    refine h9.trans (le_of_eq ?_)
    field_simp; ring
  have e12 : Z.C * (√T)⁻¹ ≤ 1 / 200 := by
    rw [← div_eq_mul_inv, div_le_iff₀ hqT]; linarith
  -- put together
  have e13 : ∑ i, ∑ j, S.A x (S.f x) (∇ S.f x) i j * ((if i = j then 2 * k else 0) + 4 * l * (x i * x j))
      = ∑ i, ∑ j, A0 (∇ S.f x) i j * ((if i = j then 2 * k else 0) + 4 * l * (x i * x j))
        + ∑ i, ∑ j, (S.A x (S.f x) (∇ S.f x) i j - A0 (∇ S.f x) i j) * ((if i = j then 2 * k else 0) + 4 * l * (x i * x j)) := by
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun j _ => by ring
  have e14 : ∑ i, ∑ j, S.A x (S.f x) (∇ S.f x) i j * (slope2 S.f x i j - ((if i = j then 2 * k else 0) + 4 * l * (x i * x j)))
      = ∑ i, ∑ j, S.A x (S.f x) (∇ S.f x) i j * slope2 S.f x i j
        - ∑ i, ∑ j, S.A x (S.f x) (∇ S.f x) i j * ((if i = j then 2 * k else 0) + 4 * l * (x i * x j)) := by
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun j _ => by ring
  rw [e14, e13] at hH
  rw [← hg] at e1
  rw [e1] at hH
  have h20 := (abs_le.mp e4).1
  have h21 := (abs_le.mp e5).1
  have h22 : k * (Z.C * (√T)⁻¹) ≤ k * (1 / 200) := by gcongr
  linarith

end

end LCC28
