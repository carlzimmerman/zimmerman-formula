import GRD1_I1
import Mathlib.Algebra.Order.Chebyshev

/-! GRD1, part I, step 2: two sums over kernels with the same numbers and the same lengths give nearly the same integral against a smooth window. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PI
variable {X Z : ℝ} {r : Row X} {r' : Row Z} {t e A B Λ : ℝ} {q : ℝ × ℝ → ℝ} {ω ω' : ℕ → ℝ} {K M K' M' : ℕ → ℝ → ℝ}

theorem prod_nu : (nu X).prod (nu Z) = (volume : Measure (ℝ × ℝ)).restrict (Ioo 0 X ×ˢ Ioo 0 Z) := by
  rw [Measure.prod_restrict, ← Measure.volume_eq_prod]
/-- a window: continuous, bounded by B, Lipschitz, zero within t of the edges -/
structure Win (X Z t B Λ : ℝ) (q : ℝ × ℝ → ℝ) : Prop where
  cont : Continuous q
  bdd : ∀ p, |q p| ≤ B
  lip : ∀ a b a' b' δ : ℝ, |a - a'| ≤ δ → |b - b'| ≤ δ → |q (a, b) - q (a', b')| ≤ Λ * δ
  off : ∀ a b : ℝ, a < t ∨ X - t < a ∨ b < t ∨ Z - t < b → q (a, b) = 0
/-- a sum over kernels -/
def dbl (r : Row X) (r' : Row Z) (n : ℕ → ℕ → ℝ) (K M : ℕ → ℝ → ℝ) (p : ℝ × ℝ) : ℝ :=
  ∑ i ∈ Finset.range r.N, ∑ j ∈ Finset.range r'.N, n i j * (K i p.1 * M j p.2)
/-- both centres are away from the edges -/
def Good (r : Row X) (r' : Row Z) (t : ℝ) (i j : ℕ) : Prop := (t / 2 ≤ r.c i ∧ r.c i ≤ X - t / 2) ∧ t / 2 ≤ r'.c j ∧ r'.c j ≤ Z - t / 2
open Classical in
/-- the area ω i ω' j of a good pair -/
def gd (r : Row X) (r' : Row Z) (t : ℝ) (ω ω' : ℕ → ℝ) (i j : ℕ) : ℝ := if Good r r' t i j then ω i * ω' j else 0

theorem q_int (hq : Win X Z t B Λ q) {f : ℝ × ℝ → ℝ} {μ : Measure (ℝ × ℝ)} (hf : Integrable f μ) : Integrable (fun p => q p * f p) μ :=
  hf.bdd_mul hq.cont.aestronglyMeasurable (Eventually.of_forall fun p => by rw [Real.norm_eq_abs]; exact hq.bdd p)

theorem one (hq : Win X Z t B Λ q) (hK : Ker r t e A ω K) (hM : Ker r' t e A ω' M) (h0 : 0 < e) (he : e ≤ t / 20) (hA : 0 ≤ A) (hB : 0 ≤ B)
    (hΛ : 0 ≤ Λ) {i j : ℕ} (hi : i < r.N) (hj : j < r'.N) (w : 0 ≤ ω i) (w' : 0 ≤ ω' j) :
    |∫ p, q p * (K i p.1 * M j p.2) ∂((nu X).prod (nu Z)) - q (r.c i, r'.c j) * (ω i * ω' j)|
      ≤ (3 * Λ * A ^ 2 + B * (A ^ 2 + A)) * e * gd r r' t ω ω' i j := by
  have hin : ∀ᵐ p ∂((nu X).prod (nu Z)), p ∈ Ioo 0 X ×ˢ Ioo 0 Z := by
    rw [prod_nu]; exact ae_restrict_mem (measurableSet_Ioo.prod measurableSet_Ioo)
  by_cases hg : Good r r' t i j
  · obtain ⟨⟨a1, a2⟩, a3, a4⟩ := hg
    have hgd : gd r r' t ω ω' i j = ω i * ω' j := ite_eq_left ⟨⟨a1, a2⟩, a3, a4⟩
    rw [hgd]
    have hKM : Integrable (fun p : ℝ × ℝ => K i p.1 * M j p.2) ((nu X).prod (nu Z)) := (hK.int i hi).mul_prod (hM.int j hj)
    have hKMa : Integrable (fun p : ℝ × ℝ => |K i p.1| * |M j p.2|) ((nu X).prod (nu Z)) := (hK.int i hi).abs.mul_prod (hM.int j hj).abs
    set c := q (r.c i, r'.c j)
    have e1 : ∫ p, q p * (K i p.1 * M j p.2) ∂((nu X).prod (nu Z))
        = (∫ p, (q p - c) * (K i p.1 * M j p.2) ∂((nu X).prod (nu Z))) + c * ((∫ s, K i s ∂nu X) * ∫ s, M j s ∂nu Z) := by
      rw [← integral_prod_mul (K i) (M j), ← integral_const_mul, ← integral_add]
      · exact integral_congr_ae (Eventually.of_forall fun p => by ring)
      · have := (q_int hq hKM).sub (hKM.const_mul c)
        exact this.congr (Eventually.of_forall fun p => by simp only [Pi.sub_apply]; ring)
      · exact hKM.const_mul c
    have e2 : |∫ p, (q p - c) * (K i p.1 * M j p.2) ∂((nu X).prod (nu Z))| ≤ Λ * (3 * e) * ((A * ω i) * (A * ω' j)) := by
      have b1 : ‖∫ p, (q p - c) * (K i p.1 * M j p.2) ∂((nu X).prod (nu Z))‖
          ≤ ∫ p : ℝ × ℝ, Λ * (3 * e) * (|K i p.1| * |M j p.2|) ∂((nu X).prod (nu Z)) := by
        refine norm_integral_le_of_norm_le (hKMa.const_mul _) ?_
        filter_upwards [hin] with p hp
        rw [Real.norm_eq_abs, abs_mul, abs_mul]
        by_cases z1 : K i p.1 = 0
        · simp [z1]
        by_cases z2 : M j p.2 = 0
        · simp [z2]
        exact mul_le_mul_of_nonneg_right (hq.lip p.1 p.2 _ _ _ (hK.supp i hi _ hp.1 z1) (hM.supp j hj _ hp.2 z2)) (by positivity)
      rw [integral_const_mul, integral_prod_mul (fun s => |K i s|) (fun s => |M j s|), Real.norm_eq_abs] at b1
      refine b1.trans (mul_le_mul_of_nonneg_left ?_ (by positivity))
      exact mul_le_mul (hK.size i hi a1 a2) (hM.size j hj a3 a4) (integral_nonneg fun _ => abs_nonneg _) (by positivity)
    have m1 := hK.mass i hi a1 a2
    have m2 := hM.mass j hj a3 a4
    have m3 : |∫ s, M j s ∂nu Z| ≤ A * ω' j := abs_integral_le_integral_abs.trans (hM.size j hj a3 a4)
    have hc : |c| ≤ B := hq.bdd _
    rw [e1]
    generalize (∫ s, K i s ∂nu X) = x at *
    generalize (∫ s, M j s ∂nu Z) = y at *
    generalize (∫ p, (q p - c) * (K i p.1 * M j p.2) ∂((nu X).prod (nu Z))) = E at *
    have e3 : |x * y - ω i * ω' j| ≤ (A * e * ω i) * (A * ω' j) + ω i * (A * e * ω' j) := by
      rw [show x * y - ω i * ω' j = (x - ω i) * y + ω i * (y - ω' j) by ring]
      refine (abs_add_le _ _).trans (add_le_add ?_ ?_)
      · rw [abs_mul]; exact mul_le_mul m1 m3 (abs_nonneg _) (by positivity)
      · rw [abs_mul, abs_of_nonneg w]; exact mul_le_mul_of_nonneg_left m2 w
    rw [show E + c * (x * y) - c * (ω i * ω' j) = E + c * (x * y - ω i * ω' j) by ring]
    refine (abs_add_le _ _).trans ((add_le_add e2 ?_).trans_eq (show Λ * (3 * e) * ((A * ω i) * (A * ω' j))
      + B * ((A * e * ω i) * (A * ω' j) + ω i * (A * e * ω' j)) = _ by ring))
    rw [abs_mul]; exact mul_le_mul hc e3 (abs_nonneg _) hB
  · have hgd : gd r r' t ω ω' i j = 0 := ite_eq_right hg
    rw [hgd, mul_zero]
    have far : (r.c i < t / 2 ∨ X - t / 2 < r.c i) ∨ (r'.c j < t / 2 ∨ Z - t / 2 < r'.c j) := by
      by_contra h; push Not at h; exact hg ⟨h.1, h.2⟩
    have z0 : q (r.c i, r'.c j) = 0 := by
      refine hq.off _ _ ?_
      rcases far with (h | h) | (h | h)
      · left; linarith
      · right; left; linarith
      · right; right; left; linarith
      · right; right; right; linarith
    have z1 : ∫ p, q p * (K i p.1 * M j p.2) ∂((nu X).prod (nu Z)) = 0 := by
      rw [integral_congr_ae (g := fun _ => (0 : ℝ)), integral_zero]
      filter_upwards [hin] with p hp
      by_cases y1 : K i p.1 = 0
      · simp [y1]
      by_cases y2 : M j p.2 = 0
      · simp [y2]
      have b1 := abs_le.1 (hK.supp i hi _ hp.1 y1)
      have b2 := abs_le.1 (hM.supp j hj _ hp.2 y2)
      have : q (p.1, p.2) = 0 := by
        refine hq.off _ _ ?_
        rcases far with (h | h) | (h | h)
        · left; linarith [b1.2]
        · right; left; linarith [b1.1]
        · right; right; left; linarith [b2.2]
        · right; right; right; linarith [b2.1]
      show q (p.1, p.2) * _ = 0
      rw [this, zero_mul]
    rw [z0, z1, zero_mul, sub_zero, abs_zero]

theorem term_int (hK : Ker r t e A ω K) (hM : Ker r' t e A ω' M) (n : ℕ → ℕ → ℝ) {i j : ℕ} (hi : i ∈ Finset.range r.N) (hj : j ∈ Finset.range r'.N) :
    Integrable (fun p : ℝ × ℝ => n i j * (K i p.1 * M j p.2)) ((nu X).prod (nu Z)) :=
  ((hK.int i (Finset.mem_range.1 hi)).mul_prod (hM.int j (Finset.mem_range.1 hj))).const_mul _
theorem dbl_int (hK : Ker r t e A ω K) (hM : Ker r' t e A ω' M) (n : ℕ → ℕ → ℝ) : Integrable (dbl r r' n K M) ((nu X).prod (nu Z)) := by
  unfold dbl
  exact integrable_finsetSum _ fun i hi => integrable_finsetSum _ fun j hj => term_int hK hM n hi hj

theorem all (hq : Win X Z t B Λ q) (hK : Ker r t e A ω K) (hM : Ker r' t e A ω' M) (h0 : 0 < e) (he : e ≤ t / 20) (hA : 0 ≤ A) (hB : 0 ≤ B)
    (hΛ : 0 ≤ Λ) (w : ∀ i < r.N, 0 ≤ ω i) (w' : ∀ j < r'.N, 0 ≤ ω' j) (n : ℕ → ℕ → ℝ) :
    |∫ p, q p * dbl r r' n K M p ∂((nu X).prod (nu Z))
        - ∑ i ∈ Finset.range r.N, ∑ j ∈ Finset.range r'.N, n i j * (q (r.c i, r'.c j) * (ω i * ω' j))|
      ≤ (3 * Λ * A ^ 2 + B * (A ^ 2 + A)) * e * ∑ i ∈ Finset.range r.N, ∑ j ∈ Finset.range r'.N, |n i j| * gd r r' t ω ω' i j := by
  have e1 : ∫ p, q p * dbl r r' n K M p ∂((nu X).prod (nu Z))
      = ∑ i ∈ Finset.range r.N, ∑ j ∈ Finset.range r'.N, n i j * ∫ p, q p * (K i p.1 * M j p.2) ∂((nu X).prod (nu Z)) := by
    unfold dbl
    simp_rw [Finset.mul_sum]
    rw [integral_finsetSum _ fun i hi => integrable_finsetSum _ fun j hj => q_int hq (term_int hK hM n hi hj)]
    refine Finset.sum_congr rfl fun i hi => ?_
    rw [integral_finsetSum _ fun j hj => q_int hq (term_int hK hM n hi hj)]
    refine Finset.sum_congr rfl fun j hj => ?_
    rw [← integral_const_mul]
    exact integral_congr_ae (Eventually.of_forall fun p => by ring)
  rw [e1, ← Finset.sum_sub_distrib, Finset.mul_sum]
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun i hi => ?_)
  rw [← Finset.sum_sub_distrib, Finset.mul_sum]
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j hj => ?_)
  rw [← mul_sub, abs_mul]
  have hi := Finset.mem_range.1 hi
  have hj := Finset.mem_range.1 hj
  refine (mul_le_mul_of_nonneg_left (one hq hK hM h0 he hA hB hΛ hi hj (w i hi) (w' j hj)) (abs_nonneg _)).trans_eq (by ring)

/-- Cauchy-Schwarz over the good pairs -/
theorem cs (ht : 0 < t) (w : ∀ i < r.N, 0 ≤ ω i) (w' : ∀ j < r'.N, 0 ≤ ω' j) (sw : ∑ i ∈ Finset.range r.N, ω i ≤ X)
    (sw' : ∑ j ∈ Finset.range r'.N, ω' j ≤ Z) (n W : ℕ → ℕ → ℝ) (hW0 : ∀ i < r.N, ∀ j < r'.N, 0 ≤ W i j)
    (hW : ∀ i < r.N, ∀ j < r'.N, t / 2 ≤ r.c i → t / 2 * (ω i * ω' j) ≤ W i j) {I : ℝ}
    (hI : ∑ i ∈ Finset.range r.N, ∑ j ∈ Finset.range r'.N, W i j * n i j ^ 2 ≤ I) :
    ∑ i ∈ Finset.range r.N, ∑ j ∈ Finset.range r'.N, |n i j| * gd r r' t ω ω' i j ≤ √(2 / t * (X * Z)) * √I := by
  have g0 : ∀ i < r.N, ∀ j < r'.N, 0 ≤ gd r r' t ω ω' i j := fun i hi j hj => by
    unfold gd; split_ifs
    · exact mul_nonneg (w i hi) (w' j hj)
    · exact le_rfl
  have s1 : ∑ i ∈ Finset.range r.N, ∑ j ∈ Finset.range r'.N, gd r r' t ω ω' i j ≤ X * Z := by
    refine le_trans ?_ (mul_le_mul sw sw' (Finset.sum_nonneg fun j hj => w' j (Finset.mem_range.1 hj)) r.L_pos.le)
    rw [Finset.sum_mul_sum]
    refine Finset.sum_le_sum fun i hi => Finset.sum_le_sum fun j hj => ?_
    unfold gd; split_ifs
    · exact le_rfl
    · exact mul_nonneg (w i (Finset.mem_range.1 hi)) (w' j (Finset.mem_range.1 hj))
  have s2 : ∑ i ∈ Finset.range r.N, ∑ j ∈ Finset.range r'.N, n i j ^ 2 * gd r r' t ω ω' i j ≤ 2 / t * I := by
    refine le_trans ?_ (mul_le_mul_of_nonneg_left hI (by positivity))
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun i hi => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun j hj => ?_
    have hi := Finset.mem_range.1 hi
    have hj := Finset.mem_range.1 hj
    unfold gd; split_ifs with hg
    · have h1 := mul_le_mul_of_nonneg_left (hW i hi j hj hg.1.1) (show 0 ≤ 2 / t by positivity)
      rw [show 2 / t * (t / 2 * (ω i * ω' j)) = ω i * ω' j by field_simp] at h1
      have := mul_le_mul_of_nonneg_left h1 (sq_nonneg (n i j))
      linarith
    · have := mul_nonneg (hW0 i hi j hj) (sq_nonneg (n i j)); rw [mul_zero]; positivity
  have s3 : (∑ i ∈ Finset.range r.N, ∑ j ∈ Finset.range r'.N, |n i j| * gd r r' t ω ω' i j) ^ 2
      ≤ (∑ i ∈ Finset.range r.N, ∑ j ∈ Finset.range r'.N, n i j ^ 2 * gd r r' t ω ω' i j)
        * ∑ i ∈ Finset.range r.N, ∑ j ∈ Finset.range r'.N, gd r r' t ω ω' i j := by
    rw [← Finset.sum_product', ← Finset.sum_product', ← Finset.sum_product']
    refine Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul _ (fun p hp => ?_) (fun p hp => ?_) (fun p _ => ?_)
    · have := Finset.mem_product.1 hp
      exact mul_nonneg (sq_nonneg _) (g0 _ (Finset.mem_range.1 this.1) _ (Finset.mem_range.1 this.2))
    · have := Finset.mem_product.1 hp
      exact g0 _ (Finset.mem_range.1 this.1) _ (Finset.mem_range.1 this.2)
    · rw [mul_pow, sq_abs]; exact le_of_eq (by ring)
  have hXZ : 0 ≤ X * Z := mul_nonneg r.L_pos.le r'.L_pos.le
  rw [← Real.sqrt_mul (by positivity)]
  refine Real.le_sqrt_of_sq_le (s3.trans ?_)
  have s0 : 0 ≤ ∑ i ∈ Finset.range r.N, ∑ j ∈ Finset.range r'.N, gd r r' t ω ω' i j :=
    Finset.sum_nonneg fun i hi => Finset.sum_nonneg fun j hj => g0 i (Finset.mem_range.1 hi) j (Finset.mem_range.1 hj)
  have s4 : 0 ≤ ∑ i ∈ Finset.range r.N, ∑ j ∈ Finset.range r'.N, n i j ^ 2 * gd r r' t ω ω' i j :=
    Finset.sum_nonneg fun i hi => Finset.sum_nonneg fun j hj => mul_nonneg (sq_nonneg _) (g0 i (Finset.mem_range.1 hi) j (Finset.mem_range.1 hj))
  exact (mul_le_mul s2 s1 s0 (s4.trans s2)).trans_eq (by ring)

/-- the constant of the comparison -/
def Cq (X Z t A B Λ : ℝ) : ℝ := 2 * (3 * Λ * A ^ 2 + B * (A ^ 2 + A)) * √(2 / t * (X * Z))
theorem Cq_nonneg (hA : 0 ≤ A) (hB : 0 ≤ B) (hΛ : 0 ≤ Λ) : 0 ≤ Cq X Z t A B Λ := by unfold Cq; positivity

/-- THE LEMMA: same numbers, same lengths, different kernels -/
theorem compare (hq : Win X Z t B Λ q) (hK : Ker r t e A ω K) (hM : Ker r' t e A ω' M) (hK' : Ker r t e A ω K') (hM' : Ker r' t e A ω' M')
    (h0 : 0 < e) (he : e ≤ t / 20) (hA : 0 ≤ A) (hB : 0 ≤ B) (hΛ : 0 ≤ Λ)
    (w : ∀ i < r.N, 0 ≤ ω i) (w' : ∀ j < r'.N, 0 ≤ ω' j) (sw : ∑ i ∈ Finset.range r.N, ω i ≤ X)
    (sw' : ∑ j ∈ Finset.range r'.N, ω' j ≤ Z) (n W : ℕ → ℕ → ℝ) (hW0 : ∀ i < r.N, ∀ j < r'.N, 0 ≤ W i j)
    (hW : ∀ i < r.N, ∀ j < r'.N, t / 2 ≤ r.c i → t / 2 * (ω i * ω' j) ≤ W i j) {I : ℝ}
    (hI : ∑ i ∈ Finset.range r.N, ∑ j ∈ Finset.range r'.N, W i j * n i j ^ 2 ≤ I) :
    |∫ p, q p * (dbl r r' n K M p - dbl r r' n K' M' p) ∂((nu X).prod (nu Z))| ≤ Cq X Z t A B Λ * e * √I := by
  have b1 := all hq hK hM h0 he hA hB hΛ w w' n
  have b2 := all hq hK' hM' h0 he hA hB hΛ w w' n
  have b3 := cs (by linarith) w w' sw sw' n W hW0 hW hI
  simp_rw [mul_sub]
  rw [integral_sub (q_int hq (dbl_int hK hM n)) (q_int hq (dbl_int hK' hM' n))]
  have b4 := mul_le_mul_of_nonneg_left b3 (show 0 ≤ (3 * Λ * A ^ 2 + B * (A ^ 2 + A)) * e by positivity)
  rw [abs_sub_comm] at b2
  refine (abs_sub_le _ _ _).trans ((add_le_add (b1.trans b4) (b2.trans b4)).trans_eq (by unfold Cq; ring))
end GRD1.PI
