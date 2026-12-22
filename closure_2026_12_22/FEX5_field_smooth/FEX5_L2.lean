import FEX5_Statement
import FEX2_U
import FEX2_M
import Mathlib

/-! FEX5 part L2: near any solution on a ball there is a solution of the equation with a little extra stiffness.
A strongly monotone Lipschitz map on the closure of the pairs (test function, gradient) in mean square, solved by Banach's fixed point theorem. -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff NNReal
namespace FEX5.L2
open Astra63.Gap (Space)
open FEX1 (Test Potential Solves)
open FEX2.U (mu mu_nn mu_le_one)

/-! the law at one point -/

def dd (K : SOB1.Coef) : ℝ := 2 * K.c / K.a0 ^ 2

lemma dd_pos (K : SOB1.Coef) : 0 < dd K := by
  have := K.a0_pos
  have := K.c_pos
  unfold dd; positivity

/-- the flux difference is bounded by its own work: |A|^2 <= d <A, w - v> -/
lemma flux_firm (K : SOB1.Coef) (w v : Space) :
    ‖K.Df w - K.Df v‖ ^ 2 ≤ dd K * inner ℝ (K.Df w - K.Df v) (w - v) := by
  have ha := K.a0_pos
  have hd := dd_pos K
  have hw := norm_nonneg w
  have hv := norm_nonneg v
  have m1 := mu_nn ha hw
  have m2 := mu_nn ha hv
  have l1 := mu_le_one ha hw
  have l2 := mu_le_one ha hv
  have hA : K.Df w - K.Df v = dd K • (mu K.a0 ‖w‖ • w - mu K.a0 ‖v‖ • v) := by
    rw [FEX2.U.Df_eq, FEX2.U.Df_eq]; unfold dd; module
  have hi := real_inner_le_norm w v
  have key : 0 ≤ (mu K.a0 ‖w‖ * ‖w‖ - mu K.a0 ‖v‖ * ‖v‖) * ((1 - mu K.a0 ‖w‖) * ‖w‖ - (1 - mu K.a0 ‖v‖) * ‖v‖) := by
    have e1 : mu K.a0 ‖w‖ * ‖w‖ - mu K.a0 ‖v‖ * ‖v‖ =
        (‖w‖ - ‖v‖) * ((K.a0 * (‖w‖ + ‖v‖) + ‖w‖ * ‖v‖) / ((K.a0 + ‖w‖) * (K.a0 + ‖v‖))) := by
      unfold mu; field_simp; ring
    have e2 : (1 - mu K.a0 ‖w‖) * ‖w‖ - (1 - mu K.a0 ‖v‖) * ‖v‖ =
        (‖w‖ - ‖v‖) * (K.a0 ^ 2 / ((K.a0 + ‖w‖) * (K.a0 + ‖v‖))) := by
      unfold mu; field_simp; ring
    rw [e1, e2, mul_mul_mul_comm]
    exact mul_nonneg (mul_self_nonneg _) (by positivity)
  have main : 0 ≤ inner ℝ (mu K.a0 ‖w‖ • w - mu K.a0 ‖v‖ • v) ((w - v) - (mu K.a0 ‖w‖ • w - mu K.a0 ‖v‖ • v)) := by
    have e : inner ℝ (mu K.a0 ‖w‖ • w - mu K.a0 ‖v‖ • v) ((w - v) - (mu K.a0 ‖w‖ • w - mu K.a0 ‖v‖ • v)) =
        mu K.a0 ‖w‖ * (1 - mu K.a0 ‖w‖) * ‖w‖ ^ 2 + mu K.a0 ‖v‖ * (1 - mu K.a0 ‖v‖) * ‖v‖ ^ 2 -
        (mu K.a0 ‖w‖ * (1 - mu K.a0 ‖v‖) + mu K.a0 ‖v‖ * (1 - mu K.a0 ‖w‖)) * inner ℝ w v := by
      simp only [inner_sub_left, inner_sub_right, real_inner_smul_left, real_inner_smul_right, real_inner_self_eq_norm_sq,
        real_inner_comm w v, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]
      ring
    rw [e]
    have h0 : 0 ≤ mu K.a0 ‖w‖ * (1 - mu K.a0 ‖v‖) + mu K.a0 ‖v‖ * (1 - mu K.a0 ‖w‖) :=
      add_nonneg (mul_nonneg m1 (sub_nonneg.2 l2)) (mul_nonneg m2 (sub_nonneg.2 l1))
    nlinarith only [key, mul_le_mul_of_nonneg_left hi h0]
  rw [inner_sub_right, real_inner_self_eq_norm_sq] at main
  rw [hA, norm_smul, real_inner_smul_left, Real.norm_eq_abs, abs_of_pos hd, mul_pow]
  nlinarith only [mul_nonneg (mul_nonneg hd.le hd.le) main]

lemma flux_lip (K : SOB1.Coef) (w v : Space) : ‖K.Df w - K.Df v‖ ≤ dd K * ‖w - v‖ := by
  have h := flux_firm K w v
  have h1 := mul_le_mul_of_nonneg_left (real_inner_le_norm (K.Df w - K.Df v) (w - v)) (dd_pos K).le
  by_contra hc
  rw [not_le] at hc
  have h2 : 0 < ‖K.Df w - K.Df v‖ := lt_of_le_of_lt (mul_nonneg (dd_pos K).le (norm_nonneg _)) hc
  nlinarith [mul_lt_mul_of_pos_left hc h2]

lemma Df_zero (K : SOB1.Coef) : K.Df (0 : Space) = 0 := by rw [FEX2.U.Df_eq, smul_zero]

/-! a strongly monotone Lipschitz map solves its equation on a closed subspace -/

lemma zarantonello {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E] (M : Submodule ℝ E)
    (hM : IsClosed (M : Set E)) (N : E → E) (b : E) {m L : ℝ} (hm : 0 < m) (hmL : m ≤ L)
    (mono : ∀ x y, m * ‖x - y‖ ^ 2 ≤ inner ℝ (N x - N y) (x - y)) (lip : ∀ x y, ‖N x - N y‖ ≤ L * ‖x - y‖) :
    ∃ x ∈ M, ∀ y ∈ M, inner ℝ (N x - b) y = 0 := by
  have hL : 0 < L := hm.trans_le hmL
  have : CompleteSpace M := hM.completeSpace_coe
  let Φ : M → M := fun x => x - (m / L ^ 2) • M.orthogonalProjectionOnto (N x - b)
  have hq : 0 ≤ 1 - m ^ 2 / L ^ 2 := by
    rw [sub_nonneg, div_le_one (by positivity)]; exact pow_le_pow_left₀ hm.le hmL 2
  have hc : ContractingWith (Real.toNNReal (√(1 - m ^ 2 / L ^ 2))) Φ := by
    constructor
    · rw [← NNReal.coe_lt_coe, Real.coe_toNNReal _ (Real.sqrt_nonneg _), NNReal.coe_one, Real.sqrt_lt' one_pos]
      have : 0 < m ^ 2 / L ^ 2 := by positivity
      linarith
    · refine LipschitzWith.of_dist_le_mul fun x y => ?_
      rw [Real.coe_toNNReal _ (Real.sqrt_nonneg _), dist_eq_norm, dist_eq_norm]
      set p := M.orthogonalProjectionOnto (N x - N y) with hp
      have e : Φ x - Φ y = (x - y) - (m / L ^ 2) • p := by
        have : p = M.orthogonalProjectionOnto (N x - b) - M.orthogonalProjectionOnto (N y - b) := by
          rw [← map_sub, hp]; congr 1; abel
        simp only [Φ, this]; module
      have i1 : inner ℝ (x - y) p = inner ℝ (N x - N y) ((x : E) - y) := by
        rw [real_inner_comm, hp, Submodule.inner_orthogonalProjectionOnto_eq_of_mem_right]; rfl
      have i2 : ‖p‖ ≤ L * ‖x - y‖ := (M.norm_orthogonalProjectionOnto_apply_le _).trans (lip x y)
      have i3 := mono x y
      have n : ‖(x : E) - y‖ = ‖x - y‖ := rfl
      rw [n] at i3
      apply le_of_sq_le_sq _ (by positivity)
      rw [mul_pow, Real.sq_sqrt hq, e, norm_sub_sq_real, real_inner_smul_right, i1, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]
      have i4 : ‖p‖ ^ 2 ≤ L ^ 2 * ‖x - y‖ ^ 2 := by rw [← mul_pow]; exact pow_le_pow_left₀ (norm_nonneg _) i2 2
      have i5 := mul_le_mul_of_nonneg_left i4 (show 0 ≤ (m / L ^ 2) ^ 2 by positivity)
      have i6 := mul_le_mul_of_nonneg_left i3 (show 0 ≤ m / L ^ 2 by positivity)
      have e1 : (m / L ^ 2) ^ 2 * (L ^ 2 * ‖x - y‖ ^ 2) = m ^ 2 / L ^ 2 * ‖x - y‖ ^ 2 := by field_simp
      have e2 : m / L ^ 2 * (m * ‖x - y‖ ^ 2) = m ^ 2 / L ^ 2 * ‖x - y‖ ^ 2 := by ring
      rw [e1] at i5; rw [e2] at i6
      linarith
  have hf : Φ hc.fixedPoint = hc.fixedPoint := hc.fixedPoint_isFixedPt
  refine ⟨hc.fixedPoint, hc.fixedPoint.2, fun y hy => ?_⟩
  have h0 : M.orthogonalProjectionOnto (N hc.fixedPoint - b) = 0 := by
    have h1 := sub_eq_self.1 hf
    exact (smul_eq_zero.1 h1).resolve_left (by positivity)
  have := M.inner_orthogonalProjectionOnto_eq_of_mem_right ⟨y, hy⟩ (N hc.fixedPoint - b)
  rw [h0] at this
  simpa using this.symm

/-! the Hilbert space of pairs -/

abbrev LR := Lp ℝ 2 (volume : Measure Space)
abbrev LV := Lp Space 2 (volume : Measure Space)
abbrev HH := WithLp 2 (LR × LV)

def pr (p : LR) (q : LV) : HH := WithLp.toLp 2 (p, q)

lemma inner_pr (x y : HH) : inner ℝ x y = inner ℝ x.fst y.fst + inner ℝ x.snd y.snd := WithLp.prod_inner_apply x y

lemma norm_pr (x : HH) : ‖x‖ ^ 2 = ‖x.fst‖ ^ 2 + ‖x.snd‖ ^ 2 := by
  rw [← real_inner_self_eq_norm_sq, inner_pr, real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq]

lemma inner_int {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℝ F] (p q : Lp F 2 (volume : Measure Space)) {p' q' : Space → F}
    (hp : p =ᵐ[volume] p') (hq : q =ᵐ[volume] q') : inner ℝ p q = ∫ x, inner ℝ (p' x) (q' x) := by
  rw [L2.inner_def]
  refine integral_congr_ae ?_
  filter_upwards [hp, hq] with x h1 h2
  rw [h1, h2]

lemma norm_int {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℝ F] (p : Lp F 2 (volume : Measure Space)) {p' : Space → F}
    (hp : p =ᵐ[volume] p') : ‖p‖ ^ 2 = ∫ x, ‖p' x‖ ^ 2 := by
  rw [← real_inner_self_eq_norm_sq, inner_int p p hp hp]
  simp only [real_inner_self_eq_norm_sq]

lemma sub_int {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℝ F] (p q : Lp F 2 (volume : Measure Space)) {p' q' : Space → F}
    (hp : p =ᵐ[volume] p') (hq : q =ᵐ[volume] q') : ‖p - q‖ ^ 2 = ∫ x, ‖p' x - q' x‖ ^ 2 := by
  apply norm_int
  filter_upwards [Lp.coeFn_sub p q, hp, hq] with x h h1 h2
  rw [h, Pi.sub_apply, h1, h2]

lemma grad_add {φ ψ : Space → ℝ} (h : Test φ) (k : Test ψ) (x : Space) : gradient (fun y => φ y + ψ y) x = gradient φ x + gradient ψ x := by
  refine ext_inner_right ℝ fun v => ?_
  rw [inner_add_left, FEX2.U.grad_inner, FEX2.U.grad_inner, FEX2.U.grad_inner,
    fderiv_fun_add (h.1.differentiable (by simp) x) (k.1.differentiable (by simp) x)]
  rfl

lemma grad_smul {φ : Space → ℝ} (h : Test φ) (c : ℝ) (x : Space) : gradient (fun y => c * φ y) x = c • gradient φ x := by
  refine ext_inner_right ℝ fun v => ?_
  rw [real_inner_smul_left, FEX2.U.grad_inner, FEX2.U.grad_inner, fderiv_const_mul (h.1.differentiable (by simp) x)]
  rfl

/-- test functions with their gradients -/
def tests : Submodule ℝ HH where
  carrier := {z | ∃ φ, Test φ ∧ z.fst =ᵐ[volume] φ ∧ z.snd =ᵐ[volume] gradient φ}
  zero_mem' := by
    refine ⟨fun _ => 0, ⟨contDiff_const, HasCompactSupport.zero⟩, Lp.coeFn_zero _ _ _, ?_⟩
    have : gradient (fun _ : Space => (0:ℝ)) = 0 := by funext x; simp [gradient]
    rw [this]
    exact Lp.coeFn_zero _ _ _
  add_mem' := by
    rintro a b ⟨φ, h, h1, h2⟩ ⟨ψ, k, k1, k2⟩
    refine ⟨fun y => φ y + ψ y, ⟨h.1.add k.1, h.2.add k.2⟩, ?_, ?_⟩
    · filter_upwards [Lp.coeFn_add a.fst b.fst, h1, k1] with x e e1 e2
      change (a.fst + b.fst : LR) x = _
      rw [e, Pi.add_apply, e1, e2]
    · filter_upwards [Lp.coeFn_add a.snd b.snd, h2, k2] with x e e1 e2
      change (a.snd + b.snd : LV) x = _
      rw [e, Pi.add_apply, e1, e2, grad_add h k]
  smul_mem' := by
    rintro c a ⟨φ, h, h1, h2⟩
    refine ⟨fun y => c * φ y, ⟨contDiff_const.mul h.1, h.2.mul_left⟩, ?_, ?_⟩
    · filter_upwards [Lp.coeFn_smul c a.fst, h1] with x e e1
      change (c • a.fst : LR) x = _
      rw [e, Pi.smul_apply, e1, smul_eq_mul]
    · filter_upwards [Lp.coeFn_smul c a.snd, h2] with x e e1
      change (c • a.snd : LV) x = _
      rw [e, Pi.smul_apply, e1, grad_smul h]

def MM : Submodule ℝ HH := tests.topologicalClosure

lemma test_mem {φ : Space → ℝ} (h : Test φ) : MemLp φ 2 volume ∧ MemLp (gradient φ) 2 volume :=
  ⟨h.1.continuous.memLp_of_hasCompactSupport h.2, (FEX2.U.grad_cont h).1.memLp_of_hasCompactSupport (FEX2.U.grad_cont h).2⟩

lemma test_in {φ : Space → ℝ} (h : Test φ) : pr (test_mem h).1.toLp (test_mem h).2.toLp ∈ MM :=
  tests.le_topologicalClosure ⟨φ, h, MemLp.coeFn_toLp (test_mem h).1, MemLp.coeFn_toLp (test_mem h).2⟩

/-- members of the closed space are pairs of the frozen kind -/
lemma h1_of_mem {x : HH} (hx : x ∈ MM) : H1 x.fst x.snd where
  mem_w := Lp.memLp _
  mem_G := Lp.memLp _
  approx δ hδ := by
    have hx' : x ∈ closure (tests : Set HH) := by rwa [← Submodule.topologicalClosure_coe]
    obtain ⟨y, ⟨φ, h, h1, h2⟩, hy⟩ := Metric.mem_closure_iff.1 hx' (√δ) (Real.sqrt_pos.2 hδ)
    have hn : ‖y - x‖ ^ 2 < δ := by
      rw [dist_comm, dist_eq_norm] at hy
      exact (Real.lt_sqrt (norm_nonneg _)).1 hy
    rw [norm_pr] at hn
    have e1 := sub_int y.fst x.fst h1 (EventuallyEq.refl _ _)
    have e2 := sub_int y.snd x.snd h2 (EventuallyEq.refl _ _)
    have f1 : (y - x).fst = y.fst - x.fst := rfl
    have f2 : (y - x).snd = y.snd - x.snd := rfl
    rw [f1, f2] at hn
    refine ⟨φ, h, ?_, ?_⟩
    · simp only [Real.norm_eq_abs, sq_abs] at e1
      rw [← e1]; nlinarith [sq_nonneg ‖y.snd - x.snd‖]
    · rw [← e2]; nlinarith [sq_nonneg ‖y.fst - x.fst‖]

lemma mem_of_h1 {w : Space → ℝ} {G : Space → Space} (h : H1 w G) : pr h.mem_w.toLp h.mem_G.toLp ∈ MM := by
  change _ ∈ (tests.topologicalClosure : Set HH)
  rw [Submodule.topologicalClosure_coe, Metric.mem_closure_iff]
  intro δ hδ
  obtain ⟨φ, t, h1, h2⟩ := h.approx (δ ^ 2 / 2) (by positivity)
  refine ⟨pr (test_mem t).1.toLp (test_mem t).2.toLp, ⟨φ, t, MemLp.coeFn_toLp (test_mem t).1, MemLp.coeFn_toLp (test_mem t).2⟩, ?_⟩
  rw [dist_comm, dist_eq_norm]
  apply lt_of_pow_lt_pow_left₀ 2 hδ.le
  rw [norm_pr]
  have e1 := sub_int (test_mem t).1.toLp h.mem_w.toLp (MemLp.coeFn_toLp _) (MemLp.coeFn_toLp _)
  have e2 := sub_int (test_mem t).2.toLp h.mem_G.toLp (MemLp.coeFn_toLp _) (MemLp.coeFn_toLp _)
  simp only [Real.norm_eq_abs, sq_abs] at e1
  change ‖(test_mem t).1.toLp - h.mem_w.toLp‖ ^ 2 + ‖(test_mem t).2.toLp - h.mem_G.toLp‖ ^ 2 < δ ^ 2
  rw [e1, e2]; linarith

/-! the flux as a map of the Hilbert space -/

lemma flux_lipW (K : SOB1.Coef) : LipschitzWith (dd K).toNNReal (K.Df : Space → Space) :=
  LipschitzWith.of_dist_le_mul fun w v => by
    rw [Real.coe_toNNReal _ (dd_pos K).le, dist_eq_norm, dist_eq_norm]; exact flux_lip K w v

def DL (K : SOB1.Coef) (p : LV) : LV := (flux_lipW K).compLp (Df_zero K) p

lemma DL_ae (K : SOB1.Coef) (p : LV) : DL K p =ᵐ[volume] fun x => K.Df (p x) := (flux_lipW K).coeFn_compLp (Df_zero K) p

lemma DL_lip (K : SOB1.Coef) (p q : LV) : ‖DL K p - DL K q‖ ≤ dd K * ‖p - q‖ := by
  have := (flux_lipW K).norm_compLp_sub_le (Df_zero K) p q
  rwa [Real.coe_toNNReal _ (dd_pos K).le] at this

lemma DL_firm (K : SOB1.Coef) (p q : LV) : ‖DL K p - DL K q‖ ^ 2 ≤ dd K * inner ℝ (DL K p - DL K q) (p - q) := by
  rw [← real_inner_self_eq_norm_sq, L2.inner_def, L2.inner_def, ← integral_const_mul]
  refine integral_mono_ae (L2.integrable_inner _ _) ((L2.integrable_inner _ _).const_mul _) ?_
  filter_upwards [Lp.coeFn_sub (DL K p) (DL K q), Lp.coeFn_sub p q, DL_ae K p, DL_ae K q] with x h1 h2 h3 h4
  simp only [h1, h2, Pi.sub_apply, h3, h4, real_inner_self_eq_norm_sq]
  exact flux_firm K _ _

lemma scalar {d ε X Z W D S s i : ℝ} (hd : 0 < d) (hε : 0 < ε) (hε1 : ε ≤ 1) (X0 : 0 ≤ X) (Z0 : 0 ≤ Z) (w0 : 0 ≤ W) (S0 : 0 ≤ S)
    (h : W + (s + ε * (X ^ 2 - i)) = 0) (f : D ^ 2 ≤ d * s) (n0 : 0 ≤ s) (c : i ≤ X * Z) (hn : S ≤ D + ε * X) :
    W ≤ ε * Z ^ 2 ∧ S ^ 2 ≤ ε * ((2 * d + 2) * Z ^ 2) := by
  have h1 : ε * X ^ 2 ≤ ε * (X * Z) := by nlinarith only [mul_le_mul_of_nonneg_left c hε.le, h, w0, n0]
  have h2 : X ≤ Z := by
    have := le_of_mul_le_mul_left h1 hε
    by_contra hh
    rw [not_le] at hh
    nlinarith only [this, hh, Z0]
  have h3 : ε * i ≤ ε * Z ^ 2 := mul_le_mul_of_nonneg_left (c.trans (by nlinarith only [h2, Z0])) hε.le
  have h4 : X ^ 2 ≤ Z ^ 2 := pow_le_pow_left₀ X0 h2 2
  have h5 : 0 ≤ ε * X ^ 2 := by positivity
  refine ⟨by linarith, ?_⟩
  have h6 : D ^ 2 ≤ d * (ε * Z ^ 2) := f.trans (mul_le_mul_of_nonneg_left (by linarith) hd.le)
  have h7 : S ^ 2 ≤ 2 * D ^ 2 + 2 * (ε * X) ^ 2 := by
    nlinarith only [pow_le_pow_left₀ S0 hn 2, sq_nonneg (D - ε * X)]
  have h8 : (ε * X) ^ 2 ≤ ε * Z ^ 2 := by
    rw [mul_pow]
    nlinarith only [mul_le_mul_of_nonneg_left h4 (sq_nonneg ε), mul_nonneg (mul_nonneg hε.le (sub_nonneg.2 hε1)) (sq_nonneg Z)]
  linarith

/-- the regularised equation has a solution in the closed space, close to a given member (v, Gv) -/
lemma solve (K : SOB1.Coef) {ε : ℝ} (hε : 0 < ε) (hε1 : ε ≤ 1) (z : HH) (hz : z ∈ MM) : ∃ x ∈ MM,
    (∀ y ∈ MM, inner ℝ (x.fst - z.fst) y.fst + inner ℝ (DL K x.snd + ε • x.snd - DL K z.snd) y.snd = 0) ∧
    ‖x.fst - z.fst‖ ^ 2 ≤ ε * ‖z.snd‖ ^ 2 ∧
    ‖DL K x.snd + ε • x.snd - DL K z.snd‖ ^ 2 ≤ ε * ((2 * dd K + 2) * ‖z.snd‖ ^ 2) := by
  have hd := dd_pos K
  let N : HH → HH := fun x => pr x.fst (DL K x.snd + ε • x.snd)
  have nn : ∀ p q : LV, 0 ≤ inner ℝ (DL K p - DL K q) (p - q) := fun p q => by
    by_contra h
    have := DL_firm K p q
    nlinarith [sq_nonneg ‖DL K p - DL K q‖, mul_pos hd (neg_pos.2 (not_le.1 h))]
  have dN : ∀ x y : HH, N x - N y = pr (x - y).fst ((DL K x.snd - DL K y.snd) + ε • (x - y).snd) := fun x y => by
    change pr (x.fst - y.fst) ((DL K x.snd + ε • x.snd) - (DL K y.snd + ε • y.snd)) = pr (x.fst - y.fst) ((DL K x.snd - DL K y.snd) + ε • (x.snd - y.snd))
    congr 1; module
  obtain ⟨x, hx, hs⟩ := zarantonello MM tests.isClosed_topologicalClosure N (pr z.fst (DL K z.snd)) (m := ε) (L := dd K + 1) hε (by linarith)
    (fun x y => by
      rw [dN, inner_pr, norm_pr]
      change _ ≤ inner ℝ (x - y).fst (x - y).fst + inner ℝ ((DL K x.snd - DL K y.snd) + ε • (x - y).snd) (x - y).snd
      rw [inner_add_left, real_inner_smul_left, real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq]
      have := nn x.snd y.snd
      change 0 ≤ inner ℝ (DL K x.snd - DL K y.snd) (x - y).snd at this
      nlinarith [mul_nonneg (sub_nonneg.2 hε1) (sq_nonneg ‖(x - y).fst‖)])
    (fun x y => by
      apply le_of_sq_le_sq _ (by positivity)
      rw [dN, norm_pr, mul_pow, norm_pr (x - y)]
      change ‖(x - y).fst‖ ^ 2 + ‖(DL K x.snd - DL K y.snd) + ε • (x - y).snd‖ ^ 2 ≤ _
      have h1 : ‖(DL K x.snd - DL K y.snd) + ε • (x - y).snd‖ ≤ (dd K + 1) * ‖(x - y).snd‖ := by
        apply (norm_add_le _ _).trans
        have h2 := DL_lip K x.snd y.snd
        change _ ≤ dd K * ‖(x - y).snd‖ at h2
        rw [norm_smul, Real.norm_eq_abs, abs_of_pos hε]
        nlinarith [mul_le_mul_of_nonneg_right hε1 (norm_nonneg (x - y).snd)]
      have h3 := pow_le_pow_left₀ (norm_nonneg _) h1 2
      rw [mul_pow] at h3
      nlinarith [mul_nonneg (show 0 ≤ (dd K + 1) ^ 2 - 1 by nlinarith) (sq_nonneg ‖(x - y).fst‖)])
  have hs' : ∀ y ∈ MM, inner ℝ (x.fst - z.fst) y.fst + inner ℝ (DL K x.snd + ε • x.snd - DL K z.snd) y.snd = 0 := fun y hy => by
    have := hs y hy
    rw [inner_pr] at this
    exact this
  refine ⟨x, hx, hs', ?_⟩
  have h := hs' (x - z) (MM.sub_mem hx hz)
  change inner ℝ (x.fst - z.fst) (x.fst - z.fst) + inner ℝ (DL K x.snd + ε • x.snd - DL K z.snd) (x.snd - z.snd) = 0 at h
  set D := DL K x.snd - DL K z.snd with hD
  have e : DL K x.snd + ε • x.snd - DL K z.snd = D + ε • x.snd := by rw [hD]; abel
  have f := DL_firm K x.snd z.snd
  have n0 := nn x.snd z.snd
  rw [← hD] at f n0
  rw [e, inner_add_left, real_inner_smul_left, inner_sub_right x.snd, real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq] at h
  rw [e]
  have c := real_inner_le_norm x.snd z.snd
  have hn := norm_add_le D (ε • x.snd)
  rw [norm_smul, Real.norm_eq_abs, abs_of_pos hε] at hn
  exact scalar hd hε hε1 (norm_nonneg _) (norm_nonneg _) (sq_nonneg _) (norm_nonneg _) h f n0 c hn

/-! the solution cut off far out -/

lemma inner_integrable {p q : Space → Space} (hp : MemLp p 2 volume) (hq : MemLp q 2 volume) : Integrable (fun x => inner ℝ (p x) (q x)) volume := by
  refine (L2.integrable_inner (𝕜 := ℝ) hp.toLp hq.toLp).congr ?_
  filter_upwards [MemLp.coeFn_toLp hp, MemLp.coeFn_toLp hq] with x h1 h2
  rw [h1, h2]

lemma cut_h1 {u : Space → ℝ} {g : Space → Space} (hu : Potential u g) {χ : Space → ℝ} (tχ : Test χ) {R C : ℝ}
    (c0 : ∀ x, 0 ≤ χ x) (c1 : ∀ x, χ x ≤ 1) (cg : ∀ x, ‖gradient χ x‖ ≤ C) (out : ∀ x, x ∉ ball (0 : Space) R → χ x = 0 ∧ gradient χ x = 0) :
    H1 (fun x => χ x * u x) (fun x => χ x • g x + u x • gradient χ x) := by
  have hC : 0 ≤ C := (norm_nonneg _).trans (cg 0)
  have mu' : MemLp ((ball (0 : Space) R).indicator u) 2 volume := (memLp_indicator_iff_restrict measurableSet_ball).2
    ((memLp_two_iff_integrable_sq hu.meas_u.restrict).2 (hu.sq_u R))
  have mg' : MemLp ((ball (0 : Space) R).indicator g) 2 volume := (memLp_indicator_iff_restrict measurableSet_ball).2
    ((memLp_two_iff_integrable_sq_norm hu.meas_g.restrict).2 (hu.sq_g R))
  have cc := tχ.1.continuous
  have gc := (FEX2.U.grad_cont tχ).1
  have a1 : ∀ x, |χ x| ≤ 1 := fun x => by rw [abs_of_nonneg (c0 x)]; exact c1 x
  have m1 : MemLp (fun x => χ x * u x) 2 volume := by
    refine mu'.of_le_mul (c := 1) (cc.aestronglyMeasurable.mul hu.meas_u) (Eventually.of_forall fun x => ?_)
    by_cases hx : x ∈ ball (0 : Space) R
    · rw [Set.indicator_of_mem hx, norm_mul]; exact mul_le_mul_of_nonneg_right (a1 x) (norm_nonneg _)
    · rw [(out x hx).1, zero_mul, norm_zero]; positivity
  have m2 : MemLp (fun x => χ x • g x) 2 volume := by
    refine mg'.of_le_mul (c := 1) (cc.aestronglyMeasurable.smul hu.meas_g) (Eventually.of_forall fun x => ?_)
    by_cases hx : x ∈ ball (0 : Space) R
    · rw [Set.indicator_of_mem hx, norm_smul]; exact mul_le_mul_of_nonneg_right (a1 x) (norm_nonneg _)
    · rw [(out x hx).1, zero_smul, norm_zero]; positivity
  have m3 : MemLp (fun x => u x • gradient χ x) 2 volume := by
    refine mu'.of_le_mul (c := C) (hu.meas_u.smul gc.aestronglyMeasurable) (Eventually.of_forall fun x => ?_)
    by_cases hx : x ∈ ball (0 : Space) R
    · rw [Set.indicator_of_mem hx, norm_smul, mul_comm]; exact mul_le_mul_of_nonneg_right (cg x) (norm_nonneg _)
    · rw [(out x hx).2, smul_zero, norm_zero]; positivity
  refine ⟨m1, m2.add m3, fun δ hδ => ?_⟩
  obtain ⟨φ, t, h1, h2⟩ := FEX2.M.smoothApprox u g hu R (δ / (2 * C ^ 2 + 3)) (by positivity)
  obtain ⟨tp, gp⟩ := FEX2.U.prod_test tχ t 0
  simp only [sub_zero] at tp gp
  have i1 : IntegrableOn (fun x => (φ x - u x) ^ 2) (ball 0 R) volume := by
    have := FEX2.U.sq_sub (S := ball 0 R) t.1.continuous.aestronglyMeasurable hu.meas_u
      (FEX2.U.cont_ball (t.1.continuous.norm.pow 2) R) (by simpa using hu.sq_u R)
    simpa using this
  have i2 : IntegrableOn (fun x => ‖gradient φ x - g x‖ ^ 2) (ball 0 R) volume :=
    FEX2.U.sq_sub (FEX2.U.grad_cont t).1.aestronglyMeasurable hu.meas_g (FEX2.U.cont_ball ((FEX2.U.grad_cont t).1.norm.pow 2) R) (hu.sq_g R)
  rw [lt_div_iff₀ (by positivity)] at h1 h2
  have I1 : 0 ≤ ∫ x in ball (0 : Space) R, (φ x - u x) ^ 2 := integral_nonneg fun x => sq_nonneg _
  have I2 : 0 ≤ ∫ x in ball (0 : Space) R, ‖gradient φ x - g x‖ ^ 2 := integral_nonneg fun x => sq_nonneg _
  refine ⟨fun x => χ x * φ x, tp, ?_, ?_⟩
  · have : (∫ x, (χ x * φ x - χ x * u x) ^ 2) ≤ ∫ x in ball (0 : Space) R, (φ x - u x) ^ 2 := by
      rw [← integral_indicator measurableSet_ball]
      refine integral_mono_of_nonneg (Eventually.of_forall fun x => sq_nonneg _) ((integrable_indicator_iff measurableSet_ball).2 i1)
        (Eventually.of_forall fun x => ?_)
      change (χ x * φ x - χ x * u x) ^ 2 ≤ _
      by_cases hx : x ∈ ball (0 : Space) R
      · rw [Set.indicator_of_mem hx, ← mul_sub, mul_pow]
        exact mul_le_of_le_one_left (sq_nonneg _) (pow_le_one₀ (c0 x) (c1 x))
      · rw [Set.indicator_of_notMem hx, (out x hx).1]; simp
    nlinarith [mul_nonneg I1 (sq_nonneg C)]
  · have : (∫ x, ‖gradient (fun x => χ x * φ x) x - (χ x • g x + u x • gradient χ x)‖ ^ 2) ≤
        ∫ x in ball (0 : Space) R, (2 * ‖gradient φ x - g x‖ ^ 2 + 2 * C ^ 2 * (φ x - u x) ^ 2) := by
      rw [← integral_indicator measurableSet_ball]
      refine integral_mono_of_nonneg (Eventually.of_forall fun x => sq_nonneg _)
        ((integrable_indicator_iff measurableSet_ball).2 ((i2.const_mul 2).add (i1.const_mul (2 * C ^ 2)))) (Eventually.of_forall fun x => ?_)
      change ‖gradient (fun x => χ x * φ x) x - (χ x • g x + u x • gradient χ x)‖ ^ 2 ≤ _
      by_cases hx : x ∈ ball (0 : Space) R
      · rw [Set.indicator_of_mem hx, gp]
        have e : χ x • gradient φ x + φ x • gradient χ x - (χ x • g x + u x • gradient χ x) =
          χ x • (gradient φ x - g x) + (φ x - u x) • gradient χ x := by module
        have h3 := norm_add_le (χ x • (gradient φ x - g x)) ((φ x - u x) • gradient χ x)
        rw [norm_smul, norm_smul] at h3
        have h4 := mul_le_mul_of_nonneg_right (a1 x) (norm_nonneg (gradient φ x - g x))
        have h5 := mul_le_mul_of_nonneg_left (cg x) (norm_nonneg (φ x - u x))
        rw [← Real.norm_eq_abs] at h4
        have h6 := pow_le_pow_left₀ (norm_nonneg _) (h3.trans (add_le_add h4 h5)) 2
        rw [e]
        have h7 : (φ x - u x) ^ 2 = ‖φ x - u x‖ ^ 2 := by simp
        rw [h7]
        nlinarith [sq_nonneg (1 * ‖gradient φ x - g x‖ - ‖φ x - u x‖ * C)]
      · rw [Set.indicator_of_notMem hx, gp, (out x hx).1, (out x hx).2]; simp
    rw [integral_add (i2.const_mul 2) (i1.const_mul (2 * C ^ 2)), integral_const_mul, integral_const_mul] at this
    have n1 : 0 ≤ C ^ 2 * ∫ x in ball (0 : Space) R, ‖gradient φ x - g x‖ ^ 2 := by positivity
    set J1 := ∫ x in ball (0 : Space) R, (φ x - u x) ^ 2
    set J2 := ∫ x in ball (0 : Space) R, ‖gradient φ x - g x‖ ^ 2
    apply this.trans_lt
    by_contra hh
    rw [not_lt] at hh
    have k : (2 * C ^ 2 + 3) * δ ≤ (2 * C ^ 2 + 3) * (2 * J2 + 2 * C ^ 2 * J1) := mul_le_mul_of_nonneg_left hh (by positivity)
    nlinarith [mul_le_mul_of_nonneg_left h1.le (show 0 ≤ 2 * C ^ 2 by positivity)]
end FEX5.L2

namespace FEX5
open Astra63.Gap (Space)
open FEX1 (Test Potential Solves)
open L2

/-- L2: near any solution on a ball there is a solution of the equation with a little extra stiffness -/
theorem regularised (K : SOB1.Coef) : Regularised K := by
  intro f u g fc fs hu hg R η hR hη
  have hd := dd_pos K
  obtain ⟨C0, hC0, hcut⟩ := FEX2.U.cutoff
  obtain ⟨χ, tχ, c0, c1, cin, gin, gle, out⟩ := hcut R hR
  have hv := cut_h1 hu tχ c0 c1 gle out
  set v := fun x => χ x * u x with hvd
  set Gv := fun x => χ x • g x + u x • gradient χ x with hGd
  have Gin : ∀ x ∈ ball (0 : Space) R, Gv x = g x := fun x hx => by
    change χ x • g x + u x • gradient χ x = g x
    rw [cin x hx, gin x hx]; simp
  set z : HH := pr hv.mem_w.toLp hv.mem_G.toLp with hz
  have zM : z ∈ MM := mem_of_h1 hv
  have z1 : z.fst =ᵐ[volume] v := MemLp.coeFn_toLp hv.mem_w
  have z2 : z.snd =ᵐ[volume] Gv := MemLp.coeFn_toLp hv.mem_G
  set B := (2 * dd K + 2) * ‖z.snd‖ ^ 2 with hB
  have B0 : 0 ≤ B := by positivity
  have hB1 : ‖z.snd‖ ^ 2 ≤ B := by nlinarith [mul_nonneg hd.le (sq_nonneg ‖z.snd‖), sq_nonneg ‖z.snd‖]
  set ε := min 1 (η / (B + 1)) with hε
  have ε0 : 0 < ε := by positivity
  have εB : ε * B ≤ η := by
    have h1 : ε ≤ η / (B + 1) := min_le_right _ _
    rw [le_div_iff₀ (by positivity)] at h1
    linarith
  obtain ⟨x, xM, eqn, b1, b2⟩ := solve K ε0 (min_le_left _ _) z zM
  have hx := h1_of_mem xM
  have mf : MemLp f 2 volume := fc.memLp_of_hasCompactSupport fs
  -- the two differences as functions
  have d1 : (x.fst - z.fst : LR) =ᵐ[volume] fun y => x.fst y - v y := by
    filter_upwards [Lp.coeFn_sub x.fst z.fst, z1] with y h1 h2
    rw [h1, Pi.sub_apply, h2]
  have d2 : (DL K x.snd + ε • x.snd - DL K z.snd : LV) =ᵐ[volume] fun y => K.Df (x.snd y) + ε • x.snd y - K.Df (Gv y) := by
    filter_upwards [Lp.coeFn_sub (DL K x.snd + ε • x.snd) (DL K z.snd), Lp.coeFn_add (DL K x.snd) (ε • x.snd), Lp.coeFn_smul ε x.snd,
      DL_ae K x.snd, DL_ae K z.snd, z2] with y h1 h2 h3 h4 h5 h6
    rw [h1, Pi.sub_apply, h2, Pi.add_apply, h3, Pi.smul_apply, h4, h5, h6]
  have m1 : MemLp (fun y => x.fst y - v y) 2 volume := (memLp_congr_ae d1).1 (Lp.memLp _)
  have m2 : MemLp (fun y => K.Df (x.snd y) + ε • x.snd y - K.Df (Gv y)) 2 volume := (memLp_congr_ae d2).1 (Lp.memLp _)
  have m3 : MemLp (fun y => K.Df (Gv y)) 2 volume := (flux_lipW K).comp_memLp (Df_zero K) hv.mem_G
  have n1 := norm_int _ d1
  have n2 := norm_int _ d2
  refine ⟨ε, x.fst, x.snd, fun y => f y + (x.fst y - v y), ε0, hx, mf.add m1, ?_, ?_, ?_⟩
  · intro φ t ht
    have mp := test_mem t
    have h := eqn _ (test_in t)
    change inner ℝ (x.fst - z.fst) mp.1.toLp + inner ℝ (DL K x.snd + ε • x.snd - DL K z.snd) mp.2.toLp = 0 at h
    rw [inner_int _ _ d1 (MemLp.coeFn_toLp mp.1), inner_int _ _ d2 (MemLp.coeFn_toLp mp.2)] at h
    have s := (hg φ t).2
    have e : ∀ y, inner ℝ (K.Df (Gv y)) (gradient φ y) = inner ℝ (K.Df (g y)) (gradient φ y) := fun y => by
      by_cases hy : y ∈ ball (0 : Space) R
      · rw [Gin y hy]
      · have h0 : fderiv ℝ φ y = 0 := by
          by_contra h0
          exact hy (ht (support_fderiv_subset ℝ h0))
        have : gradient φ y = 0 := by simp [gradient, h0]
        rw [this, inner_zero_right, inner_zero_right]
    have i1 : Integrable (fun y => inner ℝ (K.Df (x.snd y) + ε • x.snd y - K.Df (Gv y)) (gradient φ y)) volume := inner_integrable m2 mp.2
    have i2 : Integrable (fun y => inner ℝ (K.Df (Gv y)) (gradient φ y)) volume := inner_integrable m3 mp.2
    have i3 : Integrable (fun y => (x.fst y - v y) * φ y) volume := m1.integrable_mul mp.1
    have i4 : Integrable (fun y => f y * φ y) volume := mf.integrable_mul mp.1
    have e1 : (∫ y, inner ℝ (K.Df (x.snd y) + ε • x.snd y) (gradient φ y)) =
        (∫ y, inner ℝ (K.Df (x.snd y) + ε • x.snd y - K.Df (Gv y)) (gradient φ y)) + ∫ y, inner ℝ (K.Df (Gv y)) (gradient φ y) := by
      rw [← integral_add i1 i2]
      refine integral_congr_ae (Eventually.of_forall fun y => ?_)
      change _ = inner ℝ _ _ + inner ℝ _ _
      rw [← inner_add_left, sub_add_cancel]
    have e2 : (∫ y, inner ℝ (x.fst y - v y) (φ y)) = ∫ y, (x.fst y - v y) * φ y :=
      integral_congr_ae (Eventually.of_forall fun y => by simp [mul_comm])
    have e3 : (∫ y, (f y + (x.fst y - v y)) * φ y) = (∫ y, f y * φ y) + ∫ y, (x.fst y - v y) * φ y := by
      rw [← integral_add i4 i3]
      exact integral_congr_ae (Eventually.of_forall fun y => by simp only [add_mul])
    rw [e1, e3, integral_congr_ae (Eventually.of_forall e), s]
    rw [e2] at h
    linarith
  · have h1 : (∫ y in ball (0 : Space) R, ‖K.Df (x.snd y) + ε • x.snd y - K.Df (g y)‖ ^ 2) =
        ∫ y in ball (0 : Space) R, ‖K.Df (x.snd y) + ε • x.snd y - K.Df (Gv y)‖ ^ 2 :=
      setIntegral_congr_fun measurableSet_ball fun y hy => by simp only [Gin y hy]
    rw [h1]
    refine (setIntegral_le_integral ((memLp_two_iff_integrable_sq_norm m2.1).1 m2) (Eventually.of_forall fun y => sq_nonneg _)).trans ?_
    rw [← n2]; exact b2.trans εB
  · have h1 : ∀ y, (f y + (x.fst y - v y) - f y) ^ 2 = ‖x.fst y - v y‖ ^ 2 := fun y => by simp
    simp only [h1]
    refine (setIntegral_le_integral ((memLp_two_iff_integrable_sq_norm m1.1).1 m1) (Eventually.of_forall fun y => sq_nonneg _)).trans ?_
    rw [← n1]; exact (b1.trans (mul_le_mul_of_nonneg_left hB1 ε0.le)).trans εB
end FEX5
#print axioms FEX5.regularised
