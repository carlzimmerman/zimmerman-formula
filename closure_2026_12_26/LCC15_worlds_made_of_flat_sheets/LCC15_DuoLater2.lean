import LCC15_DuoLater1
/-! The clock's form, moved a little: the weight in its condition moves too. -/
open MeasureTheory Set Filter Topology
namespace LCC15
namespace DuoL
/-- what is zero on a positive weighted mean is nowhere larger than its slopes summed -/
lemma sup_of_mean {A : ℝ} (hA : 0 < A) {v f f' : ℝ → ℝ} (cv : Continuous v) (v0 : ∀ x, 0 < v x) (T : Tst A f f') (z : Rd A (fun x => v x * f x) = 0) (x : ℝ) : |f x| ≤ Rd A fun x => |f' x| := by
  have cf := T.cont
  have I : 0 < Rd A v := intervalIntegral.intervalIntegral_pos_of_pos (ii cv _ _) v0 hA
  have e : Rd A v * f x = Rd A fun y => v y * (f x - f y) := by
    have : Rd A (fun y => v y * (f x - f y)) = f x * Rd A v - Rd A fun y => v y * f y := by
      rw [← Rd_mul, ← Rd_sub (by fun_prop) (by fun_prop)]; exact Rd_congr fun y => by ring
    rw [this, z]; ring
  have b : |Rd A fun y => v y * (f x - f y)| ≤ Rd A fun y => (Rd A fun x => |f' x|) * v y := Rd_le hA.le (by fun_prop) (by fun_prop) fun y => by
    rw [abs_mul, abs_of_pos (v0 y), mul_comm]; exact mul_le_mul_of_nonneg_right (osc' hA T x y) (v0 y).le
  rw [← e, Rd_mul, abs_mul, abs_of_pos I, mul_comm] at b
  exact le_of_mul_le_mul_right b I
/-- the pointwise estimate behind `formN` -/
lemma pointN {P P0 a a0 L L0 Y Y0 ε C0 q BL u u' f f' m s : ℝ} (e0 : 0 ≤ ε) (e1 : ε ≤ 1) (hC : 0 ≤ C0) (hB : 0 ≤ BL) (hq : 0 ≤ q) (hP : |P - P0| ≤ ε) (ha : |a - a0| ≤ ε) (hL : |L - L0| ≤ ε) (hY : |Y - Y0| ≤ ε)
    (bL : |L0| ≤ BL) (hf : |f| ≤ s) (hm : |m| ≤ ε * (s * q)) :
    2 * (P0 * u' ^ 2) + a0 * u ^ 2 - L0 * u * (f - m) + C0 * (f' - Y0 * u') ^ 2 ≤ 2 * (P * u' ^ 2) + a * u ^ 2 - L * u * f + 2 * C0 * (f' - Y * u') ^ 2
      + ε * (3 + BL * q + 2 * C0) * (u ^ 2 + u' ^ 2) + ε * (1 + BL * q) * s ^ 2 := by
  have s0 : 0 ≤ s := (abs_nonneg _).trans hf
  have h1 : (P0 - P) * u' ^ 2 ≤ ε * u' ^ 2 := mul_le_mul_of_nonneg_right (by linarith [(abs_le.1 hP).1]) (sq_nonneg _)
  have h2 : (a0 - a) * u ^ 2 ≤ ε * u ^ 2 := mul_le_mul_of_nonneg_right (by linarith [(abs_le.1 ha).1]) (sq_nonneg _)
  have us : |u| * s ≤ (u ^ 2 + s ^ 2) / 2 := by nlinarith [sq_nonneg (|u| - s), sq_abs u]
  have h3 : (L - L0) * u * f ≤ ε * ((u ^ 2 + s ^ 2) / 2) := by
    refine (le_abs_self _).trans ?_
    rw [abs_mul, abs_mul, mul_assoc]
    exact mul_le_mul hL ((mul_le_mul_of_nonneg_left hf (abs_nonneg u)).trans us) (by positivity) e0
  have h4 : L0 * u * m ≤ ε * (BL * q) * ((u ^ 2 + s ^ 2) / 2) := by
    refine (le_abs_self _).trans ?_
    rw [abs_mul, abs_mul]
    calc |L0| * |u| * |m| ≤ BL * |u| * (ε * (s * q)) := by gcongr
      _ = ε * (BL * q) * (|u| * s) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_left us (by positivity)
  have h5 : (f' - Y0 * u') ^ 2 ≤ 2 * (f' - Y * u') ^ 2 + 2 * (ε * u' ^ 2) := by
    have a : ((Y - Y0) * u') ^ 2 ≤ ε * u' ^ 2 := by
      rw [mul_pow]; refine mul_le_mul_of_nonneg_right ?_ (sq_nonneg _)
      rw [← sq_abs]; nlinarith [abs_nonneg (Y - Y0)]
    nlinarith [sq_nonneg ((f' - Y * u') - (Y - Y0) * u')]
  have h6 := mul_le_mul_of_nonneg_left h5 hC
  have p1 : 0 ≤ ε * u ^ 2 := by positivity
  have p2 : 0 ≤ ε * u' ^ 2 := by positivity
  have p3 : 0 ≤ ε * s ^ 2 := by positivity
  have p4 : 0 ≤ BL * q := by positivity
  have p5 := mul_nonneg p4 p1; have p6 := mul_nonneg p4 p2; have p7 := mul_nonneg p4 p3; have p8 := mul_nonneg hC p1
  nlinarith
lemma formN {A : ℝ} (hA : 0 < A) {P a L v Y P0 a0 L0 v0 Y0 : ℝ → ℝ} (cP : Continuous P) (ca : Continuous a) (cL : Continuous L) (cv : Continuous v) (cY : Continuous Y)
    (cP0 : Continuous P0) (ca0 : Continuous a0) (cL0 : Continuous L0) (cv0 : Continuous v0) (cY0 : Continuous Y0) {c0 C0 ε low BL BY : ℝ} (e0 : 0 ≤ ε) (e1 : ε ≤ 1) (hC : 0 ≤ C0) (hlow : 0 < low) (hB : 0 ≤ BL)
    (vp : ∀ x, 0 < v x) (v0l : ∀ x, low ≤ v0 x) (bL : ∀ x, |L0 x| ≤ BL) (bY : ∀ x, |Y x| ≤ BY)
    (hP : ∀ x, |P x - P0 x| ≤ ε) (ha : ∀ x, |a x - a0 x| ≤ ε) (hL : ∀ x, |L x - L0 x| ≤ ε) (hv : ∀ x, |v x - v0 x| ≤ ε) (hY : ∀ x, |Y x - Y0 x| ≤ ε)
    (h : ∀ u u' f f' : ℝ → ℝ, Tst A u u' → Tst A f f' → Rd A (fun x => v0 x * f x) = 0 →
      c0 * Rd A (fun x => u x ^ 2 + u' x ^ 2) ≤ 2 * Rd A (fun x => P0 x * u' x ^ 2) + Rd A (fun x => a0 x * u x ^ 2) - Rd A (fun x => L0 x * u x * f x) + C0 * Rd A fun x => (f' x - Y0 x * u' x) ^ 2)
    {u u' f f' : ℝ → ℝ} (U : Tst A u u') (T : Tst A f f') (z : Rd A (fun x => v x * f x) = 0) :
    c0 * Rd A (fun x => u x ^ 2 + u' x ^ 2) ≤ 2 * Rd A (fun x => P x * u' x ^ 2) + Rd A (fun x => a x * u x ^ 2) - Rd A (fun x => L x * u x * f x) + 2 * C0 * Rd A (fun x => (f' x - Y x * u' x) ^ 2)
      + ε * ((3 + BL * low⁻¹ + 2 * C0) + (1 + BL * low⁻¹) * (2 * A ^ 2 * (1 + BY ^ 2))) * (Rd A (fun x => u x ^ 2 + u' x ^ 2) + Rd A fun x => (f' x - Y x * u' x) ^ 2) := by
  have c1 := U.cont; have c2 := U.c; have c3 := T.cont; have c4 := T.c
  set s := Rd A fun x => |f' x| with hs
  set X := Rd A fun x => u x ^ 2 + u' x ^ 2 with hX
  set W := Rd A fun x => (f' x - Y x * u' x) ^ 2 with hW
  have X0 : 0 ≤ X := Rd_nonneg hA.le fun x => by positivity
  have W0 : 0 ≤ W := Rd_nonneg hA.le fun x => by positivity
  have s0 : 0 ≤ s := Rd_nonneg hA.le fun x => abs_nonneg _
  have fs := sup_of_mean hA cv vp T z
  have I : A * low ≤ Rd A v0 := by rw [← Rd_const]; exact Rd_mono hA.le continuous_const cv0 v0l
  have I0 : 0 < Rd A v0 := lt_of_lt_of_le (by positivity) I
  set m := Rd A (fun x => v0 x * f x) / Rd A v0 with hm
  have m1 : |m| ≤ ε * (s * low⁻¹) := by
    have e : Rd A (fun x => v0 x * f x) = -Rd A fun x => (v x - v0 x) * f x := by
      have : Rd A (fun x => (v x - v0 x) * f x) = Rd A (fun x => v x * f x) - Rd A fun x => v0 x * f x := by
        rw [← Rd_sub (by fun_prop) (by fun_prop)]; exact Rd_congr fun x => by ring
      rw [this, z]; ring
    have b : |Rd A fun x => (v x - v0 x) * f x| ≤ A * (ε * s) := by
      rw [← Rd_const]
      exact Rd_le hA.le (by fun_prop) continuous_const fun x => by rw [abs_mul]; exact mul_le_mul (hv x) (fs x) (abs_nonneg _) e0
    rw [hm, abs_div, abs_of_pos I0, div_le_iff₀ I0, e, abs_neg]
    refine b.trans ?_
    calc A * (ε * s) = ε * (s * low⁻¹) * (A * low) := by field_simp
      _ ≤ _ := mul_le_mul_of_nonneg_left I (by positivity)
  have G : Tst A (fun x => f x - m) f' := (T.sub (.const m)).congr' fun x => by simp
  have gz : Rd A (fun x => v0 x * (f x - m)) = 0 := by
    have : Rd A (fun x => v0 x * (f x - m)) = Rd A (fun x => v0 x * f x) - m * Rd A v0 := by
      rw [← Rd_mul, ← Rd_sub (by fun_prop) (by fun_prop)]; exact Rd_congr fun x => by ring
    rw [this, hm, div_mul_cancel₀ _ I0.ne', sub_self]
  have key := h u u' _ f' U G gz
  have pw : Rd A (fun x => 2 * (P0 x * u' x ^ 2) + a0 x * u x ^ 2 - L0 x * u x * (f x - m) + C0 * (f' x - Y0 x * u' x) ^ 2) ≤
      Rd A fun x => 2 * (P x * u' x ^ 2) + a x * u x ^ 2 - L x * u x * f x + 2 * C0 * (f' x - Y x * u' x) ^ 2 + ε * (3 + BL * low⁻¹ + 2 * C0) * (u x ^ 2 + u' x ^ 2) + ε * (1 + BL * low⁻¹) * s ^ 2 :=
    Rd_mono hA.le (by fun_prop) (by fun_prop) fun x => pointN e0 e1 hC hB (by positivity) (hP x) (ha x) (hL x) (hY x) (bL x) (fs x) m1
  rw [Rd_add (by fun_prop) (by fun_prop), Rd_sub (by fun_prop) (by fun_prop), Rd_add (by fun_prop) (by fun_prop), Rd_mul, Rd_mul,
    Rd_add (by fun_prop) (by fun_prop), Rd_add (by fun_prop) (by fun_prop), Rd_add (by fun_prop) (by fun_prop), Rd_sub (by fun_prop) (by fun_prop), Rd_add (by fun_prop) (by fun_prop), Rd_mul, Rd_mul, Rd_mul, Rd_const] at pw
  have ss : s ^ 2 ≤ 2 * A * (1 + BY ^ 2) * (X + W) := by
    have a1 := Rd_abs_sq hA.le c4
    have a2 : Rd A (fun x => f' x ^ 2) ≤ Rd A fun x => 2 * (f' x - Y x * u' x) ^ 2 + 2 * BY ^ 2 * (u x ^ 2 + u' x ^ 2) := Rd_mono hA.le (by fun_prop) (by fun_prop) fun x => by
      have y2 : Y x ^ 2 ≤ BY ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) (bY x) 2
      nlinarith [sq_nonneg ((f' x - Y x * u' x) - Y x * u' x), mul_le_mul_of_nonneg_right y2 (sq_nonneg (u' x)), mul_nonneg (sq_nonneg BY) (sq_nonneg (u x))]
    rw [Rd_add (by fun_prop) (by fun_prop), Rd_mul, Rd_mul] at a2
    have a3 : Rd A (fun x => f' x ^ 2) ≤ 2 * (1 + BY ^ 2) * (X + W) := by nlinarith [mul_nonneg (sq_nonneg BY) W0]
    calc s ^ 2 ≤ A * Rd A fun x => f' x ^ 2 := a1
      _ ≤ A * (2 * (1 + BY ^ 2) * (X + W)) := mul_le_mul_of_nonneg_left a3 hA.le
      _ = _ := by ring
  have last : A * (ε * (1 + BL * low⁻¹) * s ^ 2) ≤ A * (ε * (1 + BL * low⁻¹) * (2 * A * (1 + BY ^ 2) * (X + W))) := by gcongr
  have w1 : 0 ≤ ε * (3 + BL * low⁻¹ + 2 * C0) * W := by positivity
  calc c0 * X ≤ _ := key
    _ ≤ _ := pw
    _ ≤ _ := by nlinarith
end DuoL
end LCC15
