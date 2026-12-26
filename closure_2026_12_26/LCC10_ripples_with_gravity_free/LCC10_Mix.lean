import LCC10_Statement
import LCC3_Tools
/-! S1, and the algebra of the metric told by N, V, h: its inverse, its volume, its lapse; gravity's part does not feel a shear of the time axis. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3

/-! ### the pieces -/
/-- the places moved by V t -/
noncomputable def sh (V : Space) : Tab := Matrix.of (Fin.cons (Fin.cons 1 fun _ => 0) fun i => Fin.cons (V i) fun j => if i = j then 1 else 0)
/-- no drift -/
noncomputable def blk (n : ℝ) (h : Shape) : Tab := Matrix.of (Fin.cons (Fin.cons n fun _ => 0) fun i => Fin.cons 0 (h i))
/-- the inverse of mix, q the inverse of h -/
noncomputable def inm (N : ℝ) (V : Space) (q : Shape) : Tab := Matrix.of
  (Fin.cons (Fin.cons (-(N ^ 2)⁻¹) fun j => V j * (N ^ 2)⁻¹) fun i => Fin.cons (V i * (N ^ 2)⁻¹) fun j => q i j - V i * V j * (N ^ 2)⁻¹)

section
variable (N n : ℝ) (V : Space) (h q : Shape) (i j : Fin 3)
@[simp] lemma sh00 : sh V 0 0 = 1 := rfl
@[simp] lemma sh0s : sh V 0 j.succ = 0 := rfl
@[simp] lemma shs0 : sh V i.succ 0 = V i := rfl
@[simp] lemma shss : sh V i.succ j.succ = if i = j then 1 else 0 := rfl
@[simp] lemma blk00 : blk n h 0 0 = n := rfl
@[simp] lemma blk0s : blk n h 0 j.succ = 0 := rfl
@[simp] lemma blks0 : blk n h i.succ 0 = 0 := rfl
@[simp] lemma blkss : blk n h i.succ j.succ = h i j := rfl
@[simp] lemma inm00 : inm N V q 0 0 = -(N ^ 2)⁻¹ := rfl
@[simp] lemma inm0s : inm N V q 0 j.succ = V j * (N ^ 2)⁻¹ := rfl
@[simp] lemma inms0 : inm N V q i.succ 0 = V i * (N ^ 2)⁻¹ := rfl
@[simp] lemma inmss : inm N V q i.succ j.succ = q i j - V i * V j * (N ^ 2)⁻¹ := rfl
@[simp] lemma mix00 : mix N V h 0 0 = -N ^ 2 + ∑ i, ∑ j, h i j * V i * V j := rfl
@[simp] lemma mix0s : mix N V h 0 j.succ = ∑ i, h i j * V i := rfl
@[simp] lemma mixs0 : mix N V h i.succ 0 = ∑ j, h i j * V j := rfl
@[simp] lemma mixss : mix N V h i.succ j.succ = h i j := rfl
end

lemma tab_ext {A B : Tab} (h00 : A 0 0 = B 0 0) (h0 : ∀ j : Fin 3, A 0 j.succ = B 0 j.succ) (h1 : ∀ i : Fin 3, A i.succ 0 = B i.succ 0) (h2 : ∀ i j : Fin 3, A i.succ j.succ = B i.succ j.succ) : A = B := by
  ext a b
  refine Fin.cases (Fin.cases h00 h0 b) (fun i => Fin.cases (h1 i) (h2 i) b) a

lemma mix_eq (N : ℝ) (V : Space) (h : Shape) : mix N V h = (sh V).transpose * blk (-N ^ 2) h * sh V := by
  refine tab_ext ?_ (fun j => ?_) (fun i => ?_) fun i j => ?_ <;>
    simp only [Matrix.mul_apply, Matrix.transpose_apply, Fin.sum_univ_succ (n := 3), sh00, sh0s, shs0, shss, blk00, blk0s, blks0, blkss, mix00, mix0s, mixs0, mixss] <;>
    simp [Fin.sum_univ_three] <;> ring

lemma det_row {M : Tab} (h : ∀ i : Fin 3, M 0 i.succ = 0) : M.det = M 0 0 * (Matrix.of fun i j : Fin 3 => M i.succ j.succ).det := by
  rw [Matrix.det_succ_row_zero, Fin.sum_univ_succ]
  simp only [h]; simp; left; rfl
lemma sh_det (V : Space) : (sh V).det = 1 := by
  rw [det_row (sh0s V)]
  have : (Matrix.of fun i j : Fin 3 => sh V i.succ j.succ) = 1 := by ext i j; simp [Matrix.one_apply]
  rw [this]; simp
lemma blk_det (n : ℝ) (h : Shape) : (blk n h).det = n * (Matrix.of h).det := by rw [det_row (blk0s n h)]; rfl
lemma mix_det (N : ℝ) (V : Space) (h : Shape) : (mix N V h).det = -(N ^ 2 * (Matrix.of h).det) := by
  rw [mix_eq, Matrix.det_mul, Matrix.det_mul, Matrix.det_transpose, sh_det, blk_det]; ring

/-- q is the inverse of h -/
def Inv (h q : Shape) : Prop := Matrix.of h * Matrix.of q = 1
lemma Inv.at {h q : Shape} (H : Inv h q) (i j : Fin 3) : h i 0 * q 0 j + h i 1 * q 1 j + h i 2 * q 2 j = if i = j then 1 else 0 := by
  have := congrFun (congrFun H i) j
  rw [Matrix.mul_apply, Fin.sum_univ_three, Matrix.one_apply] at this; exact this

lemma mix_inv {N : ℝ} (hN : N ≠ 0) (V : Space) {h q : Shape} (H : Inv h q) : (mix N V h)⁻¹ = inm N V q := by
  refine Matrix.inv_eq_right_inv ?_
  have n1 : N ^ 2 * (N ^ 2)⁻¹ = 1 := mul_inv_cancel₀ (pow_ne_zero 2 hN)
  refine tab_ext ?_ (fun j => ?_) (fun i => ?_) fun i j => ?_ <;>
    simp only [Matrix.mul_apply, Fin.sum_univ_succ (n := 3), mix00, mix0s, mixs0, mixss, inm00, inm0s, inms0, inmss, Fin.sum_univ_three]
  · rw [Matrix.one_apply_eq]; linear_combination n1
  · rw [Matrix.one_apply_ne (Fin.succ_ne_zero j).symm]
    have := H.at 0 j; have := H.at 1 j; have := H.at 2 j
    have e : V j = V 0 * (if (0 : Fin 3) = j then 1 else 0) + V 1 * (if (1 : Fin 3) = j then 1 else 0) + V 2 * (if (2 : Fin 3) = j then 1 else 0) := by fin_cases j <;> simp
    linear_combination V 0 * H.at 0 j + V 1 * H.at 1 j + V 2 * H.at 2 j - V j * n1 - e
  · rw [Matrix.one_apply_ne (Fin.succ_ne_zero i)]; ring
  · rw [Matrix.one_apply]; simp only [Fin.succ_inj]
    linear_combination H.at i j

lemma real_det {h : Shape} (H : Real3 h) : 0 < (Matrix.of h).det := H.det_pos
lemma real_symm {h : Shape} (H : Real3 h) (i j : Fin 3) : h i j = h j i := by have := H.isHermitian.apply j i; simpa using this
lemma real_inv {h : Shape} (H : Real3 h) : Inv h fun i j => (Matrix.of h)⁻¹ i j := Matrix.mul_nonsing_inv _ (isUnit_iff_ne_zero.2 (real_det H).ne')
lemma mix_symm (N : ℝ) (V : Space) {h : Shape} (H : ∀ i j, h i j = h j i) : (mix N V h).IsSymm := by
  refine tab_ext rfl (fun j => ?_) (fun i => ?_) fun i j => ?_
  · simp only [Matrix.transpose_apply, mixs0, mix0s, H j]
  · simp only [Matrix.transpose_apply, mixs0, mix0s, H i]
  · simp only [Matrix.transpose_apply, mixss, H i]
lemma lapse_of {g : Tab} {N : ℝ} (hN : 0 < N) (h : g⁻¹ 0 0 = -(N ^ 2)⁻¹) : lapse g = N := by
  unfold lapse; rw [h, neg_neg, Real.sqrt_inv, Real.sqrt_sq hN.le]; simp
lemma mix_lapse {N : ℝ} (hN : 0 < N) (V : Space) {h q : Shape} (H : Inv h q) : lapse (mix N V h) = N := lapse_of hN (by rw [mix_inv hN.ne' V H]; rfl)
lemma mix_vol {N : ℝ} (hN : 0 < N) (V : Space) {h : Shape} : vol (mix N V h) = N * √(Matrix.of h).det := by
  unfold vol; rw [mix_det, neg_neg, Real.sqrt_mul (sq_nonneg N), Real.sqrt_sq hN.le]

theorem s1 : S1 := by
  constructor
  · intro g gs hr hd
    set h : Shape := fun i j => g i.succ j.succ with hh
    have H := real_inv hr
    set q : Shape := fun i j => (Matrix.of h)⁻¹ i j
    have H' : Inv q h := by
      have : Matrix.of q * Matrix.of h = 1 := Matrix.nonsing_inv_mul _ (isUnit_iff_ne_zero.2 (real_det hr).ne')
      exact this
    set V : Space := WithLp.toLp 2 fun i => ∑ j : Fin 3, q i j * g 0 j.succ with hV
    have gt : ∀ a b, g a b = g b a := fun a b => gs.apply b a
    have hv : ∀ i : Fin 3, ∑ j, h i j * V j = g 0 i.succ := fun i => by
      have e : g 0 i.succ = g 0 (0 : Fin 3).succ * (if i = 0 then 1 else 0) + g 0 (1 : Fin 3).succ * (if i = 1 then 1 else 0) + g 0 (2 : Fin 3).succ * (if i = 2 then 1 else 0) := by fin_cases i <;> simp
      rw [e, ← H.at i 0, ← H.at i 1, ← H.at i 2]
      simp only [hV, Fin.sum_univ_three]; ring
    have hs := real_symm hr
    set n := g 0 0 - ∑ i, ∑ j, h i j * V i * V j with hn
    have ge : g = (sh V).transpose * blk n h * sh V := by
      refine tab_ext ?_ (fun j => ?_) (fun i => ?_) fun i j => ?_ <;>
        simp only [Matrix.mul_apply, Matrix.transpose_apply, Fin.sum_univ_succ (n := 3), sh00, sh0s, shs0, shss, blk00, blk0s, blks0, blkss]
      · simp only [hn, Fin.sum_univ_three]; ring
      · rw [← hv j]; simp [Fin.sum_univ_three]; rw [hs j 0, hs j 1, hs j 2]; ring
      · rw [gt, ← hv i]; simp [Fin.sum_univ_three]
      · simp [h]
    have nd : g.det = n * (Matrix.of h).det := by rw [ge, Matrix.det_mul, Matrix.det_mul, Matrix.det_transpose, sh_det, blk_det]; ring
    have n0 : n < 0 := by rw [nd] at hd; exact neg_of_mul_neg_left hd (real_det hr).le
    refine ⟨(√(-n), V, h), ⟨Real.sqrt_pos.2 (by linarith), ?_⟩, ?_⟩
    · show mix (√(-n)) V h = g
      rw [mix_eq, Real.sq_sqrt (by linarith), neg_neg, ← ge]
    · rintro ⟨N', V', h'⟩ ⟨N0, e⟩
      have eh : h' = h := by funext i j; have := congrFun (congrFun e i.succ) j.succ; exact this
      simp only at N0 e; subst eh
      have ev : V' = V := by
        ext i
        have k : ∀ j : Fin 3, ∑ l, h j l * V' l = g 0 j.succ := fun j => by have := congrFun (congrFun e j.succ) 0; rw [gt] at this; exact this
        have : V i = ∑ j : Fin 3, q i j * ∑ l, h j l * V' l := by simp only [k]; rfl
        rw [this]
        have e1 : V' i = V' 0 * (if i = 0 then 1 else 0) + V' 1 * (if i = 1 then 1 else 0) + V' 2 * (if i = 2 then 1 else 0) := by fin_cases i <;> simp
        rw [e1, ← H'.at i 0, ← H'.at i 1, ← H'.at i 2]; simp only [Fin.sum_univ_three]; ring
      subst ev
      have e0 := congrFun (congrFun e 0) 0
      rw [mix00] at e0
      have : N' = √(-n) := by rw [hn, ← e0, show -(-N' ^ 2 + ∑ i, ∑ j, h i j * V i * V j - ∑ i, ∑ j, h i j * V i * V j) = N' ^ 2 by ring, Real.sqrt_sq N0.le]
      rw [this]
  · intro N V h hN hr
    exact ⟨mix_symm N V (real_symm hr), by rw [mix_det]; have := real_det hr; have := pow_pos hN 2; nlinarith [mul_pos (pow_pos hN 2) (real_det hr)], mix_lapse hN V (real_inv hr)⟩

/-! ### gravity's part under a constant change of the axes -/
section move
variable (g : Tab) (k : Slopes)
/-- Christoffel's symbols as matrices, one for each a -/
noncomputable def Gm (a : Fin 4) : Tab := Matrix.of fun c d => Gam g k c a d
noncomputable def Lw (k : Slopes) (a : Fin 4) : Tab := Matrix.of fun d b => k a d b + k b d a - k d a b
noncomputable def Mm (G : Fin 4 → Tab) : Tab := Matrix.of fun a b => (G a * G b).trace - ∑ c, (G c).trace * G a c b
lemma Gm_eq (a : Fin 4) : Gm g k a = (1 / 2 : ℝ) • (g⁻¹ * Lw k a) := by
  ext c b; simp only [Gm, Matrix.of_apply, Gam, Matrix.smul_apply, Matrix.mul_apply, Lw, smul_eq_mul]
lemma Lag_eq : Lag g k = vol g * ∑ a, ∑ b, g⁻¹ a b * Mm (Gm g k) a b := by
  unfold Lag; congr 1
  refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
  simp only [Mm, Matrix.of_apply, Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, Gm]
  simp only [← Finset.mul_sum, Finset.sum_sub_distrib]
  congr 2
  refine Finset.sum_congr rfl fun c _ => ?_
  rw [mul_comm]

variable {A B : Tab} {K : Slopes}
lemma Lw_move (hk : ∀ c, k c = ∑ d, A d c • (A.transpose * K d * A)) (a : Fin 4) : Lw k a = ∑ f, A f a • (A.transpose * Lw K f * A) := by
  ext d b
  simp only [Lw, Matrix.of_apply, hk, Matrix.sum_apply, Matrix.smul_apply, Matrix.mul_apply, Matrix.transpose_apply, smul_eq_mul, Fin.sum_univ_four]
  ring
lemma Gm_move (hBA : B * A = 1) (g : Tab) (hk : ∀ c, k c = ∑ d, A d c • (A.transpose * K d * A)) (a : Fin 4) :
    Gm (A.transpose * g * A) k a = ∑ f, A f a • (B * Gm g K f * A) := by
  have Ai : A⁻¹ = B := Matrix.inv_eq_left_inv hBA
  have BA' : B.transpose * A.transpose = 1 := by rw [← Matrix.transpose_mul, mul_eq_one_comm.1 hBA, Matrix.transpose_one]
  rw [Gm_eq, Lw_move k hk, Matrix.mul_inv_rev, Matrix.mul_inv_rev, Ai, ← Matrix.transpose_nonsing_inv, Ai, Matrix.mul_sum, Finset.smul_sum]
  refine Finset.sum_congr rfl fun f _ => ?_
  rw [Gm_eq]
  simp only [Matrix.mul_smul, Matrix.smul_mul]
  rw [smul_comm]; congr 2
  calc B * (g⁻¹ * B.transpose) * (A.transpose * Lw K f * A) = B * g⁻¹ * (B.transpose * A.transpose) * Lw K f * A := by simp only [Matrix.mul_assoc]
    _ = B * (g⁻¹ * Lw K f) * A := by rw [BA', Matrix.mul_one]; simp only [Matrix.mul_assoc]
lemma Mm_move (hBA : B * A = 1) {G G' : Fin 4 → Tab} (h : ∀ a, G' a = ∑ f, A f a • (B * G f * A)) : Mm G' = A.transpose * Mm G * A := by
  have AB : A * B = 1 := mul_eq_one_comm.1 hBA
  have t : ∀ c, (G' c).trace = ∑ f, A f c * (G f).trace := fun c => by
    rw [h, Matrix.trace_sum]; refine Finset.sum_congr rfl fun f _ => ?_
    rw [Matrix.trace_smul, Matrix.trace_mul_cycle, AB, Matrix.one_mul, smul_eq_mul]
  have p : ∀ a b, (G' a * G' b).trace = ∑ f, ∑ e, A f a * A e b * (G f * G e).trace := fun a b => by
    rw [h a, h b, Matrix.sum_mul, Matrix.trace_sum]; refine Finset.sum_congr rfl fun f _ => ?_
    rw [Matrix.mul_sum, Matrix.trace_sum]; refine Finset.sum_congr rfl fun e _ => ?_
    rw [Matrix.smul_mul, Matrix.mul_smul, Matrix.trace_smul, Matrix.trace_smul, smul_eq_mul, smul_eq_mul, ← mul_assoc]; congr 1
    calc (B * G f * A * (B * G e * A)).trace = (B * (G f * (A * B) * G e) * A).trace := by simp only [Matrix.mul_assoc]
      _ = (G f * G e).trace := by rw [AB, Matrix.mul_one, Matrix.trace_mul_cycle, AB, Matrix.one_mul]
  have s : ∀ a b, ∑ c, (G' c).trace * G' a c b = ∑ f, ∑ e, A f a * A e b * ∑ c, (G c).trace * G f c e := fun a b => by
    have e1 : ∀ c, G' a c b = ∑ f, A f a * ∑ e, (∑ d, B c d * G f d e) * A e b := fun c => by
      rw [h a, Matrix.sum_apply]; refine Finset.sum_congr rfl fun f _ => ?_
      rw [Matrix.smul_apply, smul_eq_mul, Matrix.mul_apply]; rfl
    have e2 : ∀ d e, ∑ c, A d c * B c e = if d = e then 1 else 0 := fun d e => by have := congrFun (congrFun AB d) e; rw [Matrix.mul_apply, Matrix.one_apply] at this; exact this
    calc ∑ c, (G' c).trace * G' a c b = ∑ f, ∑ e, A f a * A e b * ∑ d, ∑ p, (∑ c, A p c * B c d) * ((G p).trace * G f d e) := by
          simp only [t, e1, Fin.sum_univ_four]; ring
      _ = _ := by
          refine Finset.sum_congr rfl fun f _ => Finset.sum_congr rfl fun e _ => ?_
          congr 1; refine Finset.sum_congr rfl fun d _ => ?_
          simp [e2]
  ext a b
  simp only [Mm, Matrix.of_apply, p, s, Matrix.mul_apply, Matrix.transpose_apply, Finset.sum_mul, ← Finset.sum_sub_distrib]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun f _ => Finset.sum_congr rfl fun e _ => by ring

lemma tr_eq (I M : Tab) : ∑ a, ∑ b, I a b * M a b = (I.transpose * M).trace := by
  simp only [Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, Matrix.transpose_apply]; exact Finset.sum_comm
/-- gravity's part, told in other axes that do not change from place to place -/
lemma Lag_move (hBA : B * A = 1) (hA : A.det = 1) (g : Tab) (hk : ∀ c, k c = ∑ d, A d c • (A.transpose * K d * A)) : Lag (A.transpose * g * A) k = Lag g K := by
  have Ai : A⁻¹ = B := Matrix.inv_eq_left_inv hBA
  have AB : A * B = 1 := mul_eq_one_comm.1 hBA
  have BA' : B.transpose * A.transpose = 1 := by rw [← Matrix.transpose_mul, AB, Matrix.transpose_one]
  have v : vol (A.transpose * g * A) = vol g := by unfold vol; rw [Matrix.det_mul, Matrix.det_mul, Matrix.det_transpose, hA]; simp
  rw [Lag_eq, Lag_eq, v, tr_eq, tr_eq, Mm_move hBA (Gm_move k hBA g hk), Matrix.mul_inv_rev, Matrix.mul_inv_rev, Ai, ← Matrix.transpose_nonsing_inv, Ai]
  congr 1
  calc ((B * (g⁻¹ * B.transpose)).transpose * (A.transpose * Mm (Gm g K) * A)).trace = (B * g⁻¹.transpose * (B.transpose * A.transpose) * Mm (Gm g K) * A).trace := by
        simp only [Matrix.transpose_mul, Matrix.transpose_transpose, Matrix.mul_assoc]
    _ = _ := by rw [BA', Matrix.mul_one, Matrix.trace_mul_comm]; simp only [← Matrix.mul_assoc]; rw [AB, Matrix.one_mul]
end move
end LCC10
