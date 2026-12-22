import FEX5_Statement
import FEX2_U
import FEX1_B
import Mathlib

/-! FEX5 part L3: with a little extra stiffness the flux of a solution has a weak derivative on every smaller ball, and it is good almost everywhere.
Proved from two other parts, F1 (SmoothPair) and L1 (StiffnessAlgebra), taken as hypotheses.
Route: difference quotients of the field are bounded in mean square; a bounded functional on a Hilbert space is an inner product, which gives the
second derivatives; the chain rule holds for smooth fields and passes to the limit; the second derivatives are symmetric, so the algebra of L1 applies. -/
noncomputable section
open MeasureTheory Metric Filter Topology Set
open scoped ContDiff ENNReal Convolution
namespace FEX5.L3
open Astra63.Gap (Space)
open FEX1 (Test)
open FEX2.U (grad_cont grad_inner mu)

/-! mean square size on all of space -/

def n2 {V : Type*} [NormedAddCommGroup V] (f : Space → V) : ℝ := (eLpNorm f 2 volume).toReal

section
variable {V : Type*} [NormedAddCommGroup V] {f g : Space → V}

lemma n2_nn : 0 ≤ n2 f := ENNReal.toReal_nonneg

lemma n2_sq (hf : MemLp f 2 volume) : n2 f ^ 2 = ∫ x, ‖f x‖ ^ 2 := by
  have h := FEX1.B.sq_eLp (μ := volume) f
  have h1 := ofReal_integral_eq_lintegral_ofReal ((memLp_two_iff_integrable_sq_norm hf.1).1 hf) (Eventually.of_forall fun x => by positivity)
  simp_rw [ENNReal.ofReal_pow (norm_nonneg _), ofReal_norm] at h1
  rw [← h1] at h
  rw [n2, ← ENNReal.toReal_pow, h, ENNReal.toReal_ofReal (integral_nonneg fun x => by positivity)]

lemma n2_add (hf : MemLp f 2 volume) (hg : MemLp g 2 volume) : n2 (fun x => f x + g x) ≤ n2 f + n2 g := by
  unfold n2
  rw [← ENNReal.toReal_add hf.2.ne hg.2.ne]
  exact ENNReal.toReal_mono (ENNReal.add_ne_top.2 ⟨hf.2.ne, hg.2.ne⟩) (eLpNorm_add_le hf.1 hg.1 (by norm_num))

lemma n2_sub (hf : MemLp f 2 volume) (hg : MemLp g 2 volume) : n2 (fun x => f x - g x) ≤ n2 f + n2 g := by
  unfold n2
  rw [← ENNReal.toReal_add hf.2.ne hg.2.ne]
  exact ENNReal.toReal_mono (ENNReal.add_ne_top.2 ⟨hf.2.ne, hg.2.ne⟩) (eLpNorm_sub_le hf.1 hg.1 (by norm_num))

lemma n2_le {W : Type*} [NormedAddCommGroup W] {k : Space → W} {c : ℝ} (hc : 0 ≤ c) (hg : MemLp g 2 volume) (h : ∀ x, ‖k x‖ ≤ c * ‖g x‖) :
    n2 k ≤ c * n2 g := by
  have h1 := eLpNorm_le_mul_eLpNorm_of_ae_le_mul (μ := volume) (Eventually.of_forall h) 2
  have h2 := ENNReal.toReal_mono (ENNReal.mul_ne_top ENNReal.ofReal_ne_top hg.2.ne) h1
  rwa [ENNReal.toReal_mul, ENNReal.toReal_ofReal hc] at h2

lemma mem_shift (hf : MemLp f 2 volume) (h : Space) : MemLp (fun x => f (x + h)) 2 volume :=
  hf.comp_measurePreserving (measurePreserving_add_right volume h)

lemma n2_shift (hf : MemLp f 2 volume) (h : Space) : n2 (fun x => f (x + h)) = n2 f := by
  unfold n2
  congr 1
  exact eLpNorm_comp_measurePreserving hf.1 (measurePreserving_add_right volume h)
end

lemma cs {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] {f g : Space → V} (hf : MemLp f 2 volume) (hg : MemLp g 2 volume) :
    Integrable (fun x => inner ℝ (f x) (g x)) volume ∧ |∫ x, inner ℝ (f x) (g x)| ≤ n2 f * n2 g := by
  have e : (fun x => inner ℝ (hf.toLp f x) (hg.toLp g x)) =ᵐ[volume] fun x => inner ℝ (f x) (g x) := by
    filter_upwards [hf.coeFn_toLp, hg.coeFn_toLp] with x h1 h2
    rw [h1, h2]
  refine ⟨(L2.integrable_inner (hf.toLp f) (hg.toLp g)).congr e, ?_⟩
  have h := abs_real_inner_le_norm (hf.toLp f) (hg.toLp g)
  rw [L2.inner_def, integral_congr_ae e, Lp.norm_toLp, Lp.norm_toLp] at h
  exact h

lemma test_mem {φ : Space → ℝ} (h : Test φ) : MemLp φ 2 volume := h.1.continuous.memLp_of_hasCompactSupport h.2
lemma grad_mem {φ : Space → ℝ} (h : Test φ) : MemLp (gradient φ) 2 volume := (grad_cont h).1.memLp_of_hasCompactSupport (grad_cont h).2

/-- a test function moves by at most the step times its slope, in mean square -/
lemma shift_diff {φ : Space → ℝ} (hφ : Test φ) (h : Space) : n2 (fun x => φ (x + h) - φ x) ≤ ‖h‖ * n2 (gradient φ) := by
  have hc : Continuous fun x => fderiv ℝ φ x := hφ.1.continuous_fderiv (by simp)
  have e (y : Space) : ‖fderiv ℝ φ y‖ₑ = ‖gradient φ y‖ₑ := by
    rw [← ofReal_norm, ← ofReal_norm]; congr 1; simp [gradient]
  have key : eLpNorm (fun x => φ (x + h) - φ x) 2 volume ^ 2 ≤ (‖h‖ₑ * eLpNorm (gradient φ) 2 volume) ^ 2 := by
    rw [mul_pow, FEX1.B.sq_eLp, FEX1.B.sq_eLp]
    calc ∫⁻ x, ‖φ (x + h) - φ x‖ₑ ^ 2 ≤ ∫⁻ x, ‖h‖ₑ ^ 2 * ∫⁻ t in Icc (0:ℝ) 1, ‖gradient φ (x + t • h)‖ₑ ^ 2 := by
          refine lintegral_mono fun x => ?_
          have := FEX1.B.seg (hφ.1.of_le (by simp)) (x + h) x
          simp_rw [e] at this
          have e2 (t : ℝ) : (1 - t) • x + t • (x + h) = x + t • h := by module
          simpa only [e2, add_sub_cancel_left] using this
      _ = ‖h‖ₑ ^ 2 * ∫⁻ x, ∫⁻ t in Icc (0:ℝ) 1, ‖gradient φ (x + t • h)‖ₑ ^ 2 := lintegral_const_mul' _ _ (by simp)
      _ = ‖h‖ₑ ^ 2 * ∫⁻ t in Icc (0:ℝ) 1, ∫⁻ x, ‖gradient φ (x + t • h)‖ₑ ^ 2 := by
          congr 1
          apply lintegral_lintegral_swap
          have : Continuous fun p : Space × ℝ => gradient φ (p.1 + p.2 • h) := (grad_cont hφ).1.comp (by fun_prop)
          exact ((ENNReal.continuous_pow 2).comp this.enorm).measurable.aemeasurable
      _ = ‖h‖ₑ ^ 2 * ∫⁻ t in Icc (0:ℝ) 1, ∫⁻ x, ‖gradient φ x‖ₑ ^ 2 := by
          congr 1
          refine lintegral_congr fun t => ?_
          exact lintegral_add_right_eq_self (fun x => ‖gradient φ x‖ₑ ^ 2) (t • h)
      _ = _ := by simp
  have k2 := (ENNReal.pow_le_pow_left_iff (by norm_num)).1 key
  have k3 := ENNReal.toReal_mono (ENNReal.mul_ne_top (by simp) (grad_mem hφ).2.ne) k2
  simpa [n2, ENNReal.toReal_mul] using k3

/-! the stiffened flux -/

def A (K : SOB1.Coef) (ε : ℝ) (v : Space) : Space := K.Df v + ε • v
def d (K : SOB1.Coef) : ℝ := 2 * K.c / K.a0 ^ 2
def L (K : SOB1.Coef) (ε : ℝ) : ℝ := 2 * d K + ε
lemma d_pos (K : SOB1.Coef) : 0 < d K := by have := K.c_pos; have := K.a0_pos; unfold d; positivity
lemma L_pos (K : SOB1.Coef) {ε : ℝ} (h : 0 < ε) : 0 < L K ε := by have := d_pos K; unfold L; positivity
lemma A_cont (K : SOB1.Coef) (ε : ℝ) : Continuous (A K ε) := by
  have := K.Df_continuous (E := Space)
  unfold A; fun_prop

lemma A_lip (K : SOB1.Coef) {ε : ℝ} (hε : 0 < ε) (x y : Space) : ‖A K ε x - A K ε y‖ ≤ L K ε * ‖x - y‖ := by
  have h := FEX2.U.flux_upper K x y
  have h1 := FEX2.U.mu_le_one K.a0_pos (show 0 ≤ ‖x‖ + ‖y‖ by positivity)
  have hd := d_pos K
  have e : A K ε x - A K ε y = (K.Df x - K.Df y) + ε • (x - y) := by unfold A; module
  have h2 : ‖ε • (x - y)‖ = ε * ‖x - y‖ := by rw [norm_smul, Real.norm_eq_abs, abs_of_pos hε]
  have h3 : 2 * d K * FEX2.U.mu K.a0 (‖x‖ + ‖y‖) * ‖x - y‖ ≤ 2 * d K * 1 * ‖x - y‖ := by gcongr
  rw [e]
  refine (norm_add_le _ _).trans ?_
  unfold L
  unfold d at *
  linarith

lemma A_mono (K : SOB1.Coef) (ε : ℝ) (x y : Space) : ε * ‖x - y‖ ^ 2 ≤ inner ℝ (A K ε x - A K ε y) (x - y) := by
  have h : 0 ≤ inner ℝ (K.Df x - K.Df y) (x - y) := by
    have ha := K.a0_pos
    have hd := d_pos K
    have hx := norm_nonneg x
    have hy := norm_nonneg y
    rw [FEX2.U.Df_eq, FEX2.U.Df_eq, inner_sub_left, inner_sub_right, inner_sub_right, real_inner_smul_left, real_inner_smul_left, real_inner_smul_left,
      real_inner_smul_left, real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq, real_inner_comm x y]
    have hi := real_inner_le_norm x y
    have m1 := FEX2.U.mu_nn ha hx
    have m2 := FEX2.U.mu_nn ha hy
    have m3 : 0 ≤ (FEX2.U.mu K.a0 ‖x‖ - FEX2.U.mu K.a0 ‖y‖) * (‖x‖ - ‖y‖) := by
      rcases le_total ‖x‖ ‖y‖ with h | h
      · exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.2 (FEX2.U.mu_mono ha hx h)) (sub_nonpos.2 h)
      · exact mul_nonneg (sub_nonneg.2 (FEX2.U.mu_mono ha hy h)) (sub_nonneg.2 h)
    change 0 ≤ d K * _ * _ - d K * _ * _ - (d K * _ * _ - d K * _ * _)
    have k1 := mul_le_mul_of_nonneg_left hi (add_nonneg m1 m2)
    have : 0 ≤ FEX2.U.mu K.a0 ‖x‖ * ‖x‖ ^ 2 + FEX2.U.mu K.a0 ‖y‖ * ‖y‖ ^ 2 - (FEX2.U.mu K.a0 ‖x‖ + FEX2.U.mu K.a0 ‖y‖) * inner ℝ x y := by
      nlinarith [mul_nonneg m3 (add_nonneg hx hy), mul_nonneg m1 (sq_nonneg (‖x‖ - ‖y‖)), mul_nonneg m2 (sq_nonneg (‖x‖ - ‖y‖)), mul_nonneg m1 hx, mul_nonneg m2 hy]
    nlinarith [mul_nonneg hd.le this]
  have e : A K ε x - A K ε y = (K.Df x - K.Df y) + ε • (x - y) := by unfold A; module
  rw [e, inner_add_left, real_inner_smul_left, real_inner_self_eq_norm_sq]
  linarith

lemma A_zero (K : SOB1.Coef) (ε : ℝ) : A K ε 0 = 0 := by simp [A, FEX2.U.Df_eq]

lemma A_mem (K : SOB1.Coef) {ε : ℝ} (hε : 0 < ε) {μ : Measure Space} {G : Space → Space} (hG : MemLp G 2 μ) : MemLp (fun x => A K ε (G x)) 2 μ := by
  refine hG.of_le_mul ((A_cont K ε).comp_aestronglyMeasurable hG.1) (c := L K ε) (Eventually.of_forall fun x => ?_)
  simpa [A_zero] using A_lip K hε (G x) 0

/-! difference quotients of the field -/

lemma test_shift {φ : Space → ℝ} (hφ : Test φ) (h : Space) : Test (fun x => φ (x + h)) ∧ ∀ x, gradient (fun x => φ (x + h)) x = gradient φ (x + h) := by
  refine ⟨⟨hφ.1.comp (contDiff_id.add contDiff_const), hφ.2.comp_homeomorph (Homeomorph.addRight h)⟩, fun x => ?_⟩
  simp only [gradient, fderiv_comp_add_right]

lemma test_sub {φ ψ : Space → ℝ} (hφ : Test φ) (hψ : Test ψ) : Test (fun x => φ x - ψ x) ∧ ∀ x, gradient (fun x => φ x - ψ x) x = gradient φ x - gradient ψ x := by
  refine ⟨⟨hφ.1.sub hψ.1, hφ.2.sub hψ.2⟩, fun x => ?_⟩
  simp only [gradient]
  rw [fderiv_fun_sub (hφ.1.differentiable (by simp) x) (hψ.1.differentiable (by simp) x), map_sub]

lemma test_mul {φ ψ : Space → ℝ} (hφ : Test φ) (hψ : Test ψ) : Test (fun x => φ x * ψ x) ∧
    ∀ x, gradient (fun x => φ x * ψ x) x = φ x • gradient ψ x + ψ x • gradient φ x := by
  have := FEX2.U.prod_test hφ hψ 0
  simpa using this

lemma cut_mem {η : Space → ℝ} (c : Continuous η) (h0 : ∀ x, 0 ≤ η x) (h1 : ∀ x, η x ≤ 1) {g : Space → Space} (hg : MemLp g 2 volume) :
    MemLp (fun x => η x • g x) 2 volume ∧ n2 (fun x => η x • g x) ≤ n2 g := by
  have h (x : Space) : ‖η x • g x‖ ≤ 1 * ‖g x‖ := by
    rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (h0 x)]
    exact mul_le_mul_of_nonneg_right (h1 x) (norm_nonneg _)
  exact ⟨hg.of_le_mul (c.aestronglyMeasurable.smul hg.1) (Eventually.of_forall h), by simpa using n2_le zero_le_one hg h⟩

set_option maxHeartbeats 1000000 in
/-- the estimate for one test function u close to the difference of the field -/
lemma core {K : SOB1.Coef} {ε R2 R M δ : ℝ} (hε : 0 < ε) (hM : 0 ≤ M) {G : Space → Space} {F : Space → ℝ}
    (hG : MemLp G 2 volume) (hF : MemLp F 2 volume) (hS : SolvesOn K ε (ball 0 R) G F) {η : Space → ℝ} (hη : Test η) (h0 : ∀ x, 0 ≤ η x) (h1 : ∀ x, η x ≤ 1)
    (hs : tsupport η ⊆ closedBall 0 R2) (hg : ∀ x, ‖gradient η x‖ ≤ M) {h : Space} (hh : ‖h‖ < R - R2) {φ : Space → ℝ} (hφ : Test φ)
    (hd : n2 (fun x => gradient φ x - G x) ≤ δ) :
    ε * n2 (fun x => η x • (G (x + h) - G x)) ^ 2 ≤
      n2 F * (‖h‖ * (n2 (fun x => η x • (G (x + h) - G x)) + 2 * δ + 2 * M * (‖h‖ * (n2 G + δ)))) + L K ε * (2 * n2 G) * (2 * δ)
        + L K ε * n2 (fun x => η x • (G (x + h) - G x)) * (2 * M * (‖h‖ * (n2 G + δ))) := by
  set D : Space → Space := fun x => G (x + h) - G x with hD
  have mD : MemLp D 2 volume := (mem_shift hG h).sub hG
  have cη := hη.1.continuous
  have mη : MemLp (fun x => η x • D x) 2 volume := (cut_mem cη h0 h1 mD).1
  set X := n2 (fun x => η x • D x) with hX
  have hδ : 0 ≤ δ := n2_nn.trans hd
  have ha : 0 ≤ n2 G := n2_nn
  have ht := norm_nonneg h
  have hL := L_pos K hε
  -- the pieces
  obtain ⟨tφ, gφ⟩ := test_shift hφ h
  obtain ⟨tu, gu⟩ := test_sub tφ hφ
  set u : Space → ℝ := fun x => φ (x + h) - φ x with hu
  have mE0 : MemLp (fun x => gradient φ x - G x) 2 volume := (grad_mem hφ).sub hG
  set E : Space → Space := fun x => gradient u x - D x with hE
  have eE : E = fun x => (gradient φ (x + h) - G (x + h)) - (gradient φ x - G x) := by funext x; simp only [hE, hD, gu, gφ]; abel
  have mE : MemLp E 2 volume := (grad_mem tu).sub mD
  have nE : n2 E ≤ 2 * δ := by
    rw [eE]
    refine (n2_sub (mem_shift mE0 h) mE0).trans ?_
    rw [n2_shift mE0 h]; linarith
  have nφ : n2 (gradient φ) ≤ n2 G + δ := by
    have := n2_add hG mE0
    simp only [add_sub_cancel] at this
    exact this.trans (by linarith)
  have nu : n2 u ≤ ‖h‖ * (n2 G + δ) := (shift_diff hφ h).trans (by gcongr)
  have nD : n2 D ≤ 2 * n2 G := by
    refine (n2_sub (mem_shift hG h) hG).trans ?_
    rw [n2_shift hG h]; linarith
  -- the test function
  obtain ⟨tq, gq⟩ := test_mul hη hη
  obtain ⟨tp, gp⟩ := test_mul tq tu
  set p : Space → ℝ := fun x => η x * η x * u x with hp
  set B : Space → Space := fun x => (2 * u x) • gradient η x with hB
  have mB : MemLp B 2 volume := by
    have c : Continuous B := (continuous_const.mul tu.1.continuous).smul (grad_cont hη).1
    exact c.memLp_of_hasCompactSupport (HasCompactSupport.smul_left (f := fun x => 2 * u x) (grad_cont hη).2)
  have nB : n2 B ≤ 2 * M * (‖h‖ * (n2 G + δ)) := by
    refine (n2_le (c := 2 * M) (by positivity) (test_mem tu) fun x => ?_).trans (by gcongr)
    rw [hB]; simp only [norm_smul, norm_mul, Real.norm_ofNat]
    nlinarith [mul_le_mul_of_nonneg_left (hg x) (norm_nonneg (u x))]
  have ep (x : Space) : gradient p x = η x • (η x • D x) + (η x * η x) • E x + η x • B x := by
    rw [gp, gq]; simp only [hE, hB]; module
  obtain ⟨mηη, nηη⟩ := cut_mem (η := fun x => η x * η x) tq.1.continuous (fun x => mul_nonneg (h0 x) (h0 x)) (fun x => mul_le_one₀ (h1 x) (h0 x) (h1 x)) mE
  obtain ⟨m1, k1⟩ := cut_mem cη h0 h1 mη
  have np : n2 (gradient p) ≤ X + 2 * δ + 2 * M * (‖h‖ * (n2 G + δ)) := by
    obtain ⟨m3, k3⟩ := cut_mem cη h0 h1 mB
    have e : gradient p = fun x => η x • (η x • D x) + (η x * η x) • E x + η x • B x := funext ep
    rw [e]
    have j1 := n2_add (f := fun x => η x • (η x • D x) + (η x * η x) • E x) (m1.add mηη) m3
    have j2 := n2_add m1 mηη
    linarith
  -- the difference of the flux
  set Q : Space → Space := fun x => A K ε (G (x + h)) - A K ε (G x) with hQ
  have mA := A_mem K hε hG
  have mQ : MemLp Q 2 volume := (mem_shift mA h).sub mA
  have lQ (x : Space) : ‖Q x‖ ≤ L K ε * ‖D x‖ := A_lip K hε _ _
  have mηQ : MemLp (fun x => η x • Q x) 2 volume := (cut_mem cη h0 h1 mQ).1
  have nQ : n2 Q ≤ L K ε * (2 * n2 G) := (n2_le hL.le mD lQ).trans (by gcongr)
  have nηQ : n2 (fun x => η x • Q x) ≤ L K ε * X := n2_le hL.le mη fun x => by
    rw [norm_smul, norm_smul]
    nlinarith [mul_le_mul_of_nonneg_left (lQ x) (norm_nonneg (η x))]
  -- the equation, tested with the shifted function
  obtain ⟨tp', gp'⟩ := test_shift tp (-h)
  obtain ⟨tψ, gψ⟩ := test_sub tp' tp
  have sp : tsupport p ⊆ closedBall 0 R2 := by
    refine (closure_mono ?_).trans hs
    intro x hx hx0
    exact hx (by simp [hp, hx0])
  have sψ : tsupport (fun x => p (x + -h) - p x) ⊆ ball 0 R := by
    have : tsupport (fun x => p (x + -h) - p x) ⊆ closedBall 0 (R2 + ‖h‖) := by
      refine closure_minimal (fun x hx => ?_) isClosed_closedBall
      rw [mem_closedBall_zero_iff]
      by_contra hc
      push Not at hc
      have z (y : Space) (hy : R2 < ‖y‖) : p y = 0 := by
        by_contra h
        have := mem_closedBall_zero_iff.1 (sp (subset_tsupport _ h)); linarith
      refine hx ?_
      have h2 := norm_sub_norm_le x h
      simp only [z x (by linarith), z (x + -h) (by rw [← sub_eq_add_neg]; linarith), sub_self]
    refine this.trans fun x hx => ?_
    rw [mem_closedBall_zero_iff] at hx; rw [mem_ball_zero_iff]; linarith
  have hEq := hS _ tψ sψ
  have t1 : |∫ x, F x * (p (x + -h) - p x)| ≤ n2 F * (‖h‖ * n2 (gradient p)) := by
    have := (cs hF (test_mem tψ)).2
    have k := shift_diff tp (-h)
    rw [norm_neg] at k
    simp only [RCLike.inner_apply, conj_trivial, mul_comm _ (F _)] at this
    exact this.trans (mul_le_mul_of_nonneg_left k n2_nn)
  have iAp := (cs mA (grad_mem tp)).1
  have iAp1 := (cs (mem_shift mA h) (grad_mem tp)).1
  have iAp' := (cs mA (mem_shift (grad_mem tp) (-h))).1
  have t2 : (∫ x, inner ℝ (Q x) (gradient p x)) = ∫ x, inner ℝ (K.Df (G x) + ε • G x) (gradient (fun x => p (x + -h) - p x) x) := by
    have e1 (x : Space) : inner ℝ (K.Df (G x) + ε • G x) (gradient (fun x => p (x + -h) - p x) x) =
        inner ℝ (A K ε (G x)) (gradient p (x + -h)) - inner ℝ (A K ε (G x)) (gradient p x) := by rw [gψ, gp', inner_sub_right]; rfl
    simp_rw [e1, hQ, inner_sub_left]
    rw [integral_sub iAp' iAp, integral_sub iAp1 iAp]
    congr 1
    have := integral_add_right_eq_self (μ := (volume : Measure Space)) (fun x => inner ℝ (A K ε (G x)) (gradient p (x + -h))) h
    simpa only [add_neg_cancel_right] using this
  -- together
  have i1 := cs mQ m1
  have i2 := cs mQ mηη
  have i3 := cs mηQ mB
  have main : (∫ x, inner ℝ (Q x) (gradient p x)) = (∫ x, inner ℝ (Q x) (η x • (η x • D x))) + (∫ x, inner ℝ (Q x) ((η x * η x) • E x)) + ∫ x, inner ℝ (η x • Q x) (B x) := by
    rw [← integral_add i1.1 i2.1, ← integral_add (f := fun x => inner ℝ (Q x) (η x • (η x • D x)) + inner ℝ (Q x) ((η x * η x) • E x)) (i1.1.add i2.1) i3.1]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    simp only [ep, inner_add_right, inner_smul_left, inner_smul_right, conj_trivial]
  have low : ε * X ^ 2 ≤ ∫ x, inner ℝ (Q x) (η x • (η x • D x)) := by
    rw [hX, n2_sq mη, ← integral_const_mul]
    refine integral_mono (((memLp_two_iff_integrable_sq_norm mη.1).1 mη).const_mul ε) i1.1 fun x => ?_
    have := mul_le_mul_of_nonneg_left (A_mono K ε (G (x + h)) (G x)) (mul_nonneg (h0 x) (h0 x))
    simp only [norm_smul, Real.norm_eq_abs, abs_of_nonneg (h0 x), inner_smul_right]
    simp only [hQ, hD]
    nlinarith
  have b2 : |∫ x, inner ℝ (Q x) ((η x * η x) • E x)| ≤ L K ε * (2 * n2 G) * (2 * δ) := by
    exact i2.2.trans (mul_le_mul nQ (nηη.trans nE) n2_nn (by positivity))
  have b3 : |∫ x, inner ℝ (η x • Q x) (B x)| ≤ L K ε * X * (2 * M * (‖h‖ * (n2 G + δ))) :=
    i3.2.trans (mul_le_mul nηQ nB n2_nn (mul_nonneg hL.le n2_nn))
  have b1 : |∫ x, F x * (p (x + -h) - p x)| ≤ n2 F * (‖h‖ * (X + 2 * δ + 2 * M * (‖h‖ * (n2 G + δ)))) :=
    t1.trans (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left np ht) n2_nn)
  rw [t2, hEq] at main
  have := abs_le.1 b1; have := abs_le.1 b2; have := abs_le.1 b3
  linarith

/-- the field's difference over a small step is at most a constant times the step -/
lemma nirenberg {K : SOB1.Coef} {ε R1 R2 R : ℝ} (hε : 0 < ε) (h1 : 0 < R1) (h12 : R1 < R2) {w : Space → ℝ} {G : Space → Space} {F : Space → ℝ}
    (hw : H1 w G) (hF : MemLp F 2 volume) (hS : SolvesOn K ε (ball 0 R) G F) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ h : Space, ‖h‖ < R - R2 → n2 ((ball (0 : Space) R1).indicator fun x => G (x + h) - G x) ≤ C * ‖h‖ := by
  let b : ContDiffBump (0 : Space) := ⟨R1, R2, h1, h12⟩
  have tb : Test (b : Space → ℝ) := ⟨b.contDiff, b.hasCompactSupport⟩
  obtain ⟨M, hM⟩ := (grad_cont tb).1.bounded_above_of_compact_support (grad_cont tb).2
  have hM0 : 0 ≤ M := (norm_nonneg _).trans (hM 0)
  have hG := hw.mem_G
  have ha : 0 ≤ n2 G := n2_nn
  have hf : 0 ≤ n2 F := n2_nn
  have hL := L_pos K hε
  set S := n2 F + 2 * M * L K ε * n2 G + 2 * M * n2 G * n2 F with hSd
  have hS0 : 0 ≤ S := by positivity
  refine ⟨S / ε + 1, by positivity, fun h hh => ?_⟩
  set X := n2 (fun x => b x • (G (x + h) - G x)) with hX
  have hX0 : 0 ≤ X := n2_nn
  have ht := norm_nonneg h
  have mD : MemLp (fun x => G (x + h) - G x) 2 volume := (mem_shift hG h).sub hG
  have mη : MemLp (fun x => b x • (G (x + h) - G x)) 2 volume := by
    refine mD.of_le (b.continuous.aestronglyMeasurable.smul mD.1) (Eventually.of_forall fun x => ?_)
    rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg b.nonneg]
    exact mul_le_of_le_one_left (norm_nonneg _) b.le_one
  have k1 : n2 ((ball (0 : Space) R1).indicator fun x => G (x + h) - G x) ≤ 1 * X := by
    refine n2_le zero_le_one mη fun x => ?_
    by_cases hx : x ∈ ball (0 : Space) R1
    · rw [indicator_of_mem hx, b.one_of_mem_closedBall (ball_subset_closedBall hx)]; simp
    · rw [indicator_of_notMem hx, norm_zero]; positivity
  have est (δ : ℝ) (hδ : 0 < δ) : ε * X ^ 2 ≤ n2 F * (‖h‖ * (X + 2 * δ + 2 * M * (‖h‖ * (n2 G + δ)))) + L K ε * (2 * n2 G) * (2 * δ)
        + L K ε * X * (2 * M * (‖h‖ * (n2 G + δ))) := by
    obtain ⟨φ, tφ, -, hφ⟩ := hw.approx (δ ^ 2) (by positivity)
    refine core (R2 := R2) (R := R) hε hM0 hG hF hS tb (fun x => b.nonneg) (fun x => b.le_one) (by rw [b.tsupport_eq]) hM hh tφ ?_
    have m : MemLp (fun x => gradient φ x - G x) 2 volume := (grad_mem tφ).sub hG
    rw [← n2_sq m] at hφ
    exact (abs_le_of_sq_le_sq' hφ.le hδ.le).2
  have lim : ε * X ^ 2 ≤ n2 F * (‖h‖ * (X + 2 * 0 + 2 * M * (‖h‖ * (n2 G + 0)))) + L K ε * (2 * n2 G) * (2 * 0)
        + L K ε * X * (2 * M * (‖h‖ * (n2 G + 0))) := by
    have c : Continuous fun δ : ℝ => n2 F * (‖h‖ * (X + 2 * δ + 2 * M * (‖h‖ * (n2 G + δ)))) + L K ε * (2 * n2 G) * (2 * δ)
        + L K ε * X * (2 * M * (‖h‖ * (n2 G + δ))) := by fun_prop
    exact ge_of_tendsto (c.continuousWithinAt (s := Ioi 0) (x := 0)) (eventually_mem_nhdsWithin.mono est)
  refine k1.trans ?_
  rw [one_mul]
  by_contra hc
  push Not at hc
  have hXt : ‖h‖ ≤ X := by
    have : 0 ≤ S / ε * ‖h‖ := by positivity
    linarith
  have hXp : 0 < X := lt_of_le_of_lt (by positivity) hc
  have k2 : ε * X ^ 2 ≤ S * ‖h‖ * X := by
    have := mul_le_mul_of_nonneg_left hXt (show 0 ≤ 2 * M * n2 G * n2 F * ‖h‖ by positivity)
    rw [hSd]; nlinarith
  have k3 : ε * X ≤ S * ‖h‖ := le_of_mul_le_mul_right (by nlinarith) hXp
  have k4 : ε * ((S / ε + 1) * ‖h‖) = S * ‖h‖ + ε * ‖h‖ := by field_simp
  have := mul_lt_mul_of_pos_left hc hε
  have : 0 ≤ ε * ‖h‖ := by positivity
  linarith

/-! the derivative of the stiffened flux -/

def B (K : SOB1.Coef) (ε : ℝ) (v x : Space) : Space :=
  (d K * mu K.a0 ‖v‖ + ε) • x + (d K * K.a0 / (K.a0 + ‖v‖) ^ 2 * (‖v‖⁻¹ * inner ℝ v x)) • v

lemma A_eq (K : SOB1.Coef) (ε : ℝ) (v : Space) : A K ε v = (d K * mu K.a0 ‖v‖ + ε) • v := by
  rw [A, FEX2.U.Df_eq, add_smul]; rfl

lemma e_norm (i : Fin 3) : ‖e i‖ = 1 := by simp [e]

lemma B_form (K : SOB1.Coef) {ε : ℝ} (hε : 0 < ε) (v : Space) : ∃ (n : Space) (m τ : ℝ), ‖n‖ = 1 ∧ 0 ≤ τ ∧ τ ≤ m ∧ m ≤ d K + ε ∧
    ∀ x, B K ε v x = m • x + (τ * inner ℝ x n) • n := by
  have ha := K.a0_pos
  have hd := d_pos K
  by_cases hv : v = 0
  · refine ⟨e 0, ε, 0, e_norm 0, le_rfl, hε.le, by linarith, fun x => ?_⟩
    simp [B, hv, mu]
  have hr : 0 < ‖v‖ := norm_pos_iff.2 hv
  have hm := FEX2.U.mu_le_one ha hr.le
  refine ⟨‖v‖⁻¹ • v, d K * mu K.a0 ‖v‖ + ε, d K * (K.a0 * ‖v‖ / (K.a0 + ‖v‖) ^ 2), ?_, by positivity, ?_, ?_, fun x => ?_⟩
  · rw [norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ hr.ne']
  · have : K.a0 * ‖v‖ / (K.a0 + ‖v‖) ^ 2 ≤ mu K.a0 ‖v‖ := by
      unfold mu
      rw [div_le_div_iff₀ (by positivity) (by positivity)]
      nlinarith [mul_pos hr hr, mul_pos (mul_pos hr hr) (show 0 < K.a0 + ‖v‖ by positivity)]
    nlinarith [mul_le_mul_of_nonneg_left this hd.le]
  · nlinarith
  · rw [B, real_inner_smul_right, real_inner_comm x v, smul_smul]
    congr 2
    field_simp

lemma B_bound (K : SOB1.Coef) {ε : ℝ} (hε : 0 < ε) (v x : Space) : ‖B K ε v x‖ ≤ 2 * (d K + ε) * ‖x‖ := by
  obtain ⟨n, m, τ, h1, h2, h3, h4, h⟩ := B_form K hε v
  rw [h]
  refine (norm_add_le _ _).trans ?_
  have hi := abs_real_inner_le_norm x n
  rw [h1, mul_one] at hi
  rw [norm_smul, norm_smul, h1, Real.norm_eq_abs, Real.norm_eq_abs, abs_mul, abs_of_nonneg h2, abs_of_nonneg (h2.trans h3)]
  have hx := norm_nonneg x
  nlinarith [mul_le_mul_of_nonneg_left hi h2, mul_le_mul_of_nonneg_right h3 hx, mul_le_mul_of_nonneg_right h4 hx]

lemma B_sub (K : SOB1.Coef) (ε : ℝ) (v x y : Space) : B K ε v (x - y) = B K ε v x - B K ε v y := by
  simp only [B, inner_sub_right]; module

lemma B_cont (K : SOB1.Coef) (ε : ℝ) : Continuous fun p : Space × Space => B K ε p.1 p.2 := by
  have ha := K.a0_pos
  have hd := d_pos K
  have h0 (p : Space × Space) : K.a0 + ‖p.1‖ ≠ 0 := by positivity
  unfold B mu
  refine Continuous.add (by fun_prop (disch := exact h0 _)) ?_
  simp_rw [mul_smul]
  refine Continuous.smul (continuous_const.div ((continuous_const.add continuous_fst.norm).pow 2) fun p => pow_ne_zero 2 (h0 p)) ?_
  rw [continuous_iff_continuousAt]
  rintro ⟨v, x⟩
  by_cases hv : v = 0
  · subst hv
    unfold ContinuousAt
    simp only [smul_zero]
    have c : Tendsto (fun p : Space × Space => ‖p.2‖ * ‖p.1‖) (𝓝 (0, x)) (𝓝 0) := by
      have : Continuous fun p : Space × Space => ‖p.2‖ * ‖p.1‖ := by fun_prop
      simpa using this.tendsto (0, x)
    refine squeeze_zero_norm (fun p => ?_) c
    rw [norm_smul, norm_smul, norm_inv, norm_norm, Real.norm_eq_abs]
    have := abs_real_inner_le_norm p.1 p.2
    by_cases h : ‖p.1‖ = 0
    · rw [h]; simp
    · have hp : 0 < ‖p.1‖ := lt_of_le_of_ne (norm_nonneg _) (Ne.symm h)
      rw [inv_mul_le_iff₀ hp]
      nlinarith
  · have : ‖v‖ ≠ 0 := norm_ne_zero_iff.2 hv
    have h1 : ContinuousAt (fun p : Space × Space => ‖p.1‖⁻¹) (v, x) := (continuous_fst.norm.continuousAt).inv₀ this
    exact h1.smul (by fun_prop)

lemma A_chain (K : SOB1.Coef) (ε : ℝ) {c : ℝ → Space} {c' : Space} (hc : HasDerivAt c c' 0) :
    HasDerivAt (fun t => A K ε (c t)) (B K ε (c 0) c') 0 := by
  have ha := K.a0_pos
  simp_rw [A_eq]
  by_cases hv : c 0 = 0
  · have e1 : B K ε (c 0) c' = ε • c' := by simp [B, hv, mu]
    rw [e1]
    simp_rw [add_smul]
    have h1 := hc.const_smul ε
    have h2 : HasDerivAt (fun t => (d K * mu K.a0 ‖c t‖) • c t) (0 : Space) 0 := by
      rw [hasDerivAt_iff_isLittleO]
      simp only [hv, smul_zero, sub_zero]
      have o1 : (fun t => d K * mu K.a0 ‖c t‖) =o[𝓝 0] fun _ => (1 : ℝ) := by
        rw [Asymptotics.isLittleO_one_iff]
        have k : ContinuousAt (fun v : Space => d K * mu K.a0 ‖v‖) (c 0) := by
          unfold mu
          have : K.a0 + ‖c 0‖ ≠ 0 := by positivity
          fun_prop (disch := assumption)
        have := k.tendsto.comp hc.continuousAt.tendsto
        simpa [hv, mu, Function.comp_def] using this
      have o2 : c =O[𝓝 0] fun t : ℝ => t := by simpa [hv] using hc.isBigO_sub
      simpa using o1.smul_isBigO o2
    exact (h2.fun_add h1).congr_deriv (zero_add _)
  · have hr : ‖c 0‖ ≠ 0 := norm_ne_zero_iff.2 hv
    have hp : 0 < ‖c 0‖ := norm_pos_iff.2 hv
    have n1 : HasDerivAt (fun t => ‖c t‖) (‖c 0‖⁻¹ * inner ℝ (c 0) c') 0 := by
      have := (hc.norm_sq).sqrt (by positivity)
      simp only [Real.sqrt_sq (norm_nonneg _)] at this
      refine this.congr_deriv ?_
      field_simp
    have hs : K.a0 + ‖c 0‖ ≠ 0 := by positivity
    have n2 : HasDerivAt (fun t => d K * mu K.a0 ‖c t‖ + ε) (d K * K.a0 / (K.a0 + ‖c 0‖) ^ 2 * (‖c 0‖⁻¹ * inner ℝ (c 0) c')) 0 := by
      refine (((n1.div (n1.const_add K.a0) hs).const_mul (d K)).add_const ε).congr_deriv ?_
      field_simp
      ring
    exact n2.smul hc

/-! from bounded difference quotients to a weak derivative -/

lemma fd_cont {φ : Space → ℝ} (h : Test φ) (v : Space) : Continuous (fun x => fderiv ℝ φ x v) ∧ HasCompactSupport (fun x => fderiv ℝ φ x v) :=
  ⟨(h.1.continuous_fderiv (by simp)).clm_apply continuous_const, h.2.fderiv_apply ℝ v⟩

lemma smul_int {μ : Measure Space} {g : Space → Space} {φ : Space → ℝ} (hg : MemLp g 2 μ) (hφ : MemLp φ 2 μ) : Integrable (fun x => φ x • g x) μ :=
  memLp_one_iff_integrable.1 (hg.smul hφ)

/-- pairing with a derivative of a test function is bounded by the test function's own size -/
lemma pair_bound {U : Set Space} (hU : MeasurableSet U) {G : Space → Space} (hG : MemLp G 2 volume) {C r : ℝ} (hC : 0 ≤ C) (hr : 0 < r)
    (hD : ∀ h : Space, ‖h‖ < r → n2 (U.indicator fun x => G (x + h) - G x) ≤ C * ‖h‖) {φ : Space → ℝ} (hφ : Test φ) (hs : tsupport φ ⊆ U)
    (v u : Space) (hu : ‖u‖ = 1) (hv : ‖v‖ = 1) : |∫ x, inner ℝ (G x) u * fderiv ℝ φ x v| ≤ C * n2 φ := by
  set g : Space → ℝ := fun x => inner ℝ (G x) u with hg
  have mg : MemLp g 2 volume := hG.inner_const u
  have lg : LocallyIntegrable g volume := mg.locallyIntegrable (by norm_num)
  set ψ : Space → ℝ := fun y => φ (-y) with hψ
  have cψ : ContDiff ℝ 1 ψ := (hφ.1.comp contDiff_neg).of_le (by simp)
  have sψ : HasCompactSupport ψ := hφ.2.comp_homeomorph (Homeomorph.neg Space)
  have hder := sψ.hasFDerivAt_convolution_right (ContinuousLinearMap.mul ℝ ℝ) lg cψ (0 : Space)
  have fψ (y : Space) : fderiv ℝ ψ y v = - fderiv ℝ φ (-y) v := by
    have : HasFDerivAt ψ ((fderiv ℝ φ (-y)).comp (-ContinuousLinearMap.id ℝ Space)) y :=
      ((hφ.1.differentiable (by simp)) (-y)).hasFDerivAt.comp y (hasFDerivAt_id y).neg
    rw [this.fderiv]; simp
  have e1 : (g ⋆[(ContinuousLinearMap.mul ℝ ℝ).precompR Space, volume] fderiv ℝ ψ) 0 v = - ∫ x, g x * fderiv ℝ φ x v := by
    rw [convolution_precompR_apply _ lg (sψ.fderiv ℝ) (cψ.continuous_fderiv (by simp)), convolution_def, ← integral_neg]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    simp only [ContinuousLinearMap.mul_apply', zero_sub, fψ, neg_neg]; ring
  have mφ := test_mem hφ
  have bd : ∀ᶠ z in 𝓝 (0 : Space), ‖(g ⋆[ContinuousLinearMap.mul ℝ ℝ, volume] ψ) z - (g ⋆[ContinuousLinearMap.mul ℝ ℝ, volume] ψ) 0‖ ≤ C * n2 φ * ‖z - 0‖ := by
    filter_upwards [ball_mem_nhds (0 : Space) hr] with z hz
    rw [mem_ball_zero_iff] at hz
    have cv (z : Space) : (g ⋆[ContinuousLinearMap.mul ℝ ℝ, volume] ψ) z = ∫ x, g (x + z) * φ x := by
      rw [convolution_def, ← integral_add_right_eq_self _ z]
      simp [hψ]
    have mD : MemLp (fun x => G (x + z) - G x) 2 volume := (mem_shift hG z).sub hG
    have mI := mD.indicator hU
    have mφu : MemLp (fun x => φ x • u) 2 volume := by
      have c : Continuous fun x => φ x • u := hφ.1.continuous.smul continuous_const
      exact c.memLp_of_hasCompactSupport (HasCompactSupport.smul_right (f := φ) hφ.2)
    have k := cs mI mφu
    have nφ : n2 (fun x => φ x • u) ≤ 1 * n2 φ := n2_le zero_le_one mφ fun x => by rw [norm_smul, hu]; simp
    have i1 : Integrable (fun x => g (x + z) * φ x) volume := by
      have := (cs (mem_shift mg z) mφ).1
      simpa [mul_comm] using this
    have i2 : Integrable (fun x => g (x + 0) * φ x) volume := by
      have := (cs mg mφ).1
      simpa [mul_comm] using this
    rw [cv, cv, ← integral_sub i1 i2, Real.norm_eq_abs, sub_zero]
    have e2 : (fun x => g (x + z) * φ x - g (x + 0) * φ x) = fun x => inner ℝ (U.indicator (fun x => G (x + z) - G x) x) (φ x • u) := by
      funext x
      by_cases hx : x ∈ U
      · rw [indicator_of_mem hx, inner_smul_right, inner_sub_left, add_zero]; simp only [hg]; ring
      · have : φ x = 0 := by
          by_contra h; exact hx (hs (subset_tsupport _ h))
        simp [this]
    rw [e2]
    calc _ ≤ _ := k.2
      _ ≤ (C * ‖z‖) * (1 * n2 φ) := mul_le_mul (hD z hz) nφ n2_nn (by positivity)
      _ = _ := by ring
  have h := hder.le_of_lip' (mul_nonneg hC n2_nn) bd
  have h2 := ContinuousLinearMap.le_opNorm ((g ⋆[(ContinuousLinearMap.mul ℝ ℝ).precompR Space, volume] fderiv ℝ ψ) 0) v
  rw [e1, hv, mul_one, Real.norm_eq_abs, abs_neg] at h2
  exact h2.trans h

/-- a linear map bounded by the size of an image in a Hilbert space is an inner product with that image -/
lemma riesz {E H : Type*} [AddCommGroup E] [Module ℝ E] [NormedAddCommGroup H] [InnerProductSpace ℝ H] [CompleteSpace H]
    (J : E →ₗ[ℝ] H) (l : E →ₗ[ℝ] ℝ) {C : ℝ} (h : ∀ x, |l x| ≤ C * ‖J x‖) : ∃ s : H, ∀ x, l x = inner ℝ s (J x) := by
  have hk : J.rangeRestrict.ker ≤ l.ker := by
    intro x hx
    rw [LinearMap.ker_rangeRestrict, LinearMap.mem_ker] at hx
    have := h x
    rw [hx, norm_zero, mul_zero] at this
    exact abs_nonpos_iff.1 this
  let m : J.range →ₗ[ℝ] ℝ := (J.rangeRestrict.ker.liftQ l hk).comp (J.rangeRestrict.quotKerEquivOfSurjective J.surjective_rangeRestrict).symm.toLinearMap
  have hm (x : E) : m (J.rangeRestrict x) = l x := by
    have : (J.rangeRestrict.quotKerEquivOfSurjective J.surjective_rangeRestrict).symm (J.rangeRestrict x) = Submodule.Quotient.mk x := by
      rw [LinearEquiv.symm_apply_eq]; rfl
    simp only [m, LinearMap.comp_apply, LinearEquiv.coe_coe, this, Submodule.liftQ_apply]
  let M : J.range →L[ℝ] ℝ := m.mkContinuous C (by
    rintro ⟨y, x, rfl⟩
    have := hm x
    change ‖m (J.rangeRestrict x)‖ ≤ _
    rw [this]; exact h x)
  obtain ⟨g, hg, -⟩ := exists_extension_norm_eq J.range M
  refine ⟨(InnerProductSpace.toDual ℝ H).symm g, fun x => ?_⟩
  rw [InnerProductSpace.toDual_symm_apply]
  exact ((hg (J.rangeRestrict x)).trans (hm x)).symm

/-- the test functions with support in U -/
def TU (U : Set Space) : Submodule ℝ (Space → ℝ) where
  carrier := {φ | Test φ ∧ tsupport φ ⊆ U}
  zero_mem' := ⟨⟨contDiff_const, HasCompactSupport.zero⟩, by simp [tsupport]⟩
  add_mem' {a b} ha hb := ⟨⟨ha.1.1.add hb.1.1, ha.1.2.add hb.1.2⟩, (tsupport_add a b).trans (union_subset ha.2 hb.2)⟩
  smul_mem' c a ha := ⟨⟨contDiff_const.smul ha.1.1, HasCompactSupport.smul_left (f := fun _ => c) ha.1.2⟩, (closure_mono (Function.support_const_smul_subset c a)).trans ha.2⟩

lemma fderiv_pair {U : Set Space} {g : Space → ℝ} (hg : MemLp g 2 volume) (v : Space) {C : ℝ}
    (h : ∀ φ, Test φ → tsupport φ ⊆ U → |∫ x, g x * fderiv ℝ φ x v| ≤ C * n2 φ) :
    ∃ s : Space → ℝ, MemLp s 2 volume ∧ ∀ φ, Test φ → tsupport φ ⊆ U → (∫ x, g x * fderiv ℝ φ x v) = - ∫ x, φ x * s x := by
  have int (φ : Space → ℝ) (hφ : Test φ) : Integrable (fun x => g x * fderiv ℝ φ x v) volume := by
    have := (cs ((fd_cont hφ v).1.memLp_of_hasCompactSupport (fd_cont hφ v).2) hg).1
    simpa using this
  let J : TU U →ₗ[ℝ] Lp ℝ 2 (volume : Measure Space) :=
    { toFun := fun φ => (test_mem φ.2.1).toLp φ.1
      map_add' := fun a b => rfl
      map_smul' := fun c a => rfl }
  let l : TU U →ₗ[ℝ] ℝ :=
    { toFun := fun φ => ∫ x, g x * fderiv ℝ φ.1 x v
      map_add' := fun a b => by
        rw [← integral_add (int _ a.2.1) (int _ b.2.1)]
        refine integral_congr_ae (Eventually.of_forall fun x => ?_)
        simp only [Submodule.coe_add]
        rw [fderiv_add (a.2.1.1.differentiable (by simp) x) (b.2.1.1.differentiable (by simp) x)]
        simp [mul_add]
      map_smul' := fun c a => by
        simp only [RingHom.id_apply, smul_eq_mul]
        rw [← integral_const_mul]
        refine integral_congr_ae (Eventually.of_forall fun x => ?_)
        simp only [Submodule.coe_smul]
        rw [fderiv_const_smul (a.2.1.1.differentiable (by simp) x)]
        simp; ring }
  obtain ⟨s, hs⟩ := riesz J l (C := C) fun φ => by
    have := h φ.1 φ.2.1 φ.2.2
    change |∫ x, g x * fderiv ℝ φ.1 x v| ≤ C * ‖(test_mem φ.2.1).toLp φ.1‖
    rw [Lp.norm_toLp]; exact this
  refine ⟨fun x => - s x, (Lp.memLp s).neg, fun φ hφ hφU => ?_⟩
  have := hs ⟨φ, hφ, hφU⟩
  change (∫ x, g x * fderiv ℝ φ x v) = inner ℝ s ((test_mem hφ).toLp φ) at this
  rw [this, L2.inner_def, ← integral_neg]
  refine integral_congr_ae ?_
  filter_upwards [(test_mem hφ).coeFn_toLp] with x hx
  rw [hx]; simp

lemma inner_e (v : Space) (i : Fin 3) : inner ℝ v (e i) = v i := by simp [e, EuclideanSpace.inner_single_right]

lemma weak_deriv {U : Set Space} (hU : MeasurableSet U) {G : Space → Space} (hG : MemLp G 2 volume) {C r : ℝ} (hC : 0 ≤ C) (hr : 0 < r)
    (hD : ∀ h : Space, ‖h‖ < r → n2 (U.indicator fun x => G (x + h) - G x) ≤ C * ‖h‖) : ∃ S : Space → Mat, SobolevOn U G S := by
  have en (i : Fin 3) : ‖e i‖ = 1 := by simp [e]
  have (i j : Fin 3) := fderiv_pair (hG.inner_const (e j)) (e i) (U := U) (C := C) fun φ h1 h2 => pair_bound hU hG hC hr hD h1 h2 (e i) (e j) (en j) (en i)
  choose s ms hs using this
  have hS (x : Space) (i j : Fin 3) : (∑ k, s i k x • e k : Space) j = s i j x := by
    rw [← inner_e, sum_inner]
    simp [e, EuclideanSpace.inner_single_right]
  have mS (i : Fin 3) : MemLp (fun x => ∑ k, s i k x • e k) 2 volume := by
    refine memLp_finsetSum _ fun k _ => ?_
    refine (ms i k).of_le_mul (c := 1) ((ms i k).1.smul_const _) (Eventually.of_forall fun x => ?_)
    rw [norm_smul, en]; linarith
  refine ⟨fun x i => ∑ k, s i k x • e k, hG.restrict U, fun i => (mS i).restrict U, fun φ hφ hφU i => ?_⟩
  have fm := (fd_cont hφ (e i)).1.memLp_of_hasCompactSupport (μ := volume) (p := 2) (fd_cont hφ (e i)).2
  have iG : Integrable (fun x => fderiv ℝ φ x (e i) • G x) volume := smul_int hG fm
  have iS : Integrable (fun x => φ x • ∑ k, s i k x • e k) volume := smul_int (mS i) (test_mem hφ)
  ext j
  rw [← inner_e, ← inner_e, inner_neg_left, real_inner_comm, ← integral_inner iG, real_inner_comm, ← integral_inner iS]
  have k := hs i j φ hφ hφU
  have e1 (x : Space) : inner ℝ (e j) (fderiv ℝ φ x (e i) • G x) = inner ℝ (G x) (e j) * fderiv ℝ φ x (e i) := by
    rw [inner_smul_right, real_inner_comm, mul_comm]
  have e2 (x : Space) : inner ℝ (e j) (φ x • ∑ k, s i k x • e k : Space) = φ x * s i j x := by
    rw [inner_smul_right, real_inner_comm, inner_e, hS]
  simp_rw [e1, e2]
  exact k

/-! the chain rule for a field with a weak derivative -/

lemma B_c (K : SOB1.Coef) (ε : ℝ) {g s : Space → Space} (hg : Continuous g) (hs : Continuous s) : Continuous fun x => B K ε (g x) (s x) :=
  Continuous.comp (g := fun p : Space × Space => B K ε p.1 p.2) (f := fun x => (g x, s x)) (B_cont K ε) (hg.prodMk hs)

lemma B_m (K : SOB1.Coef) (ε : ℝ) {μ : Measure Space} {g s : Space → Space} (hg : AEStronglyMeasurable g μ) (hs : AEStronglyMeasurable s μ) :
    AEStronglyMeasurable (fun x => B K ε (g x) (s x)) μ :=
  Continuous.comp_aestronglyMeasurable (g := fun p : Space × Space => B K ε p.1 p.2) (f := fun x => (g x, s x)) (B_cont K ε) (hg.prodMk hs)

lemma B_lim (K : SOB1.Coef) (ε : ℝ) {v : ℕ → Space} {a : Space} (h : Tendsto v atTop (𝓝 a)) (y : Space) :
    Tendsto (fun k => B K ε (v k) y) atTop (𝓝 (B K ε a y)) := ((B_c K ε continuous_id continuous_const).tendsto a).comp h

attribute [local irreducible] B

lemma l1 {μ : Measure Space} [IsFiniteMeasure μ] {f : ℕ → Space → Space} (mf : ∀ k, MemLp (f k) 2 μ)
    (h : ∀ k : ℕ, (∫ x, ‖f k x‖ ^ 2 ∂μ) < 1 / ((k : ℝ) + 1)) : Tendsto (fun k => ∫ x, ‖f k x‖ ∂μ) atTop (𝓝 0) := by
  have t : Tendsto (fun k : ℕ => √(1 / ((k : ℝ) + 1)) * (μ.real univ + 1)) atTop (𝓝 0) := by
    have := ((Real.continuous_sqrt.tendsto 0).comp (tendsto_one_div_add_atTop_nhds_zero_nat (𝕜 := ℝ))).mul_const (μ.real univ + 1)
    simpa [Function.comp_def] using this
  refine squeeze_zero (fun k => integral_nonneg fun x => norm_nonneg _) (fun k => ?_) t
  have hp : (0 : ℝ) < 1 / ((k : ℝ) + 1) := by positivity
  set s := √(1 / ((k : ℝ) + 1)) with hs
  have s0 : 0 < s := Real.sqrt_pos.2 hp
  have s2 : s ^ 2 = 1 / ((k : ℝ) + 1) := Real.sq_sqrt hp.le
  have i2 := (memLp_two_iff_integrable_sq_norm (mf k).1).1 (mf k)
  calc (∫ x, ‖f k x‖ ∂μ) ≤ ∫ x, (s + s⁻¹ * ‖f k x‖ ^ 2) ∂μ := by
        refine integral_mono ((mf k).integrable (by norm_num)).norm ((integrable_const _).add (i2.const_mul _)) fun x => ?_
        change ‖f k x‖ ≤ s + s⁻¹ * ‖f k x‖ ^ 2
        have : s * (s + s⁻¹ * ‖f k x‖ ^ 2) = s ^ 2 + ‖f k x‖ ^ 2 := by field_simp
        refine le_of_mul_le_mul_left ?_ s0
        rw [this]; nlinarith [sq_nonneg (s - ‖f k x‖), sq_nonneg s, sq_nonneg ‖f k x‖]
    _ = s * μ.real univ + s⁻¹ * ∫ x, ‖f k x‖ ^ 2 ∂μ := by
        rw [integral_add (integrable_const _) (i2.const_mul _), integral_const, integral_const_mul, smul_eq_mul, mul_comm s]
    _ ≤ s * μ.real univ + s⁻¹ * s ^ 2 := by
        have := (h k).le
        rw [← s2] at this
        gcongr
    _ = _ := by field_simp

lemma bdd_int {μ : Measure Space} {φ : Space → ℝ} (hc : Continuous φ) (hs : HasCompactSupport φ) {g : Space → Space} (hg : Integrable g μ) :
    Integrable (fun x => φ x • g x) μ := by
  obtain ⟨M, hM⟩ := hc.bounded_above_of_compact_support hs
  exact hg.bdd_smul M hc.aestronglyMeasurable (Eventually.of_forall hM)

lemma dom_lim (K : SOB1.Coef) {ε : ℝ} (hε : 0 < ε) {μ : Measure Space} {φ : Space → ℝ} (hc : Continuous φ) (hs : HasCompactSupport φ) {W : ℕ → Space → Space}
    {G s : Space → Space} (hW : ∀ k, AEStronglyMeasurable (W k) μ) (hI : Integrable s μ) (ae : ∀ᵐ x ∂μ, Tendsto (fun k => W k x) atTop (𝓝 (G x))) :
    Tendsto (fun k => ∫ x, φ x • B K ε (W k x) (s x) ∂μ) atTop (𝓝 (∫ x, φ x • B K ε (G x) (s x) ∂μ)) := by
  have hd := d_pos K
  have b : Integrable (fun x => φ x • ((2 * (d K + ε)) • s x)) μ := bdd_int (g := fun x => (2 * (d K + ε)) • s x) hc hs (hI.smul (2 * (d K + ε)))
  have m (k : ℕ) : AEStronglyMeasurable (fun x => φ x • B K ε (W k x) (s x)) μ := hc.aestronglyMeasurable.smul (B_m K ε (hW k) hI.1)
  refine tendsto_integral_of_dominated_convergence (fun x => ‖φ x • ((2 * (d K + ε)) • s x)‖) m b.norm (fun k => Eventually.of_forall fun x => ?_) ?_
  · rw [norm_smul, norm_smul, norm_smul, Real.norm_eq_abs (2 * (d K + ε)), abs_of_pos (by positivity)]
    exact mul_le_mul_of_nonneg_left (B_bound K hε _ _) (norm_nonneg _)
  · filter_upwards [ae] with x hx
    exact (B_lim K ε hx (s x)).const_smul (φ x)

/-- the weak formula passes to the limit in L1 -/
lemma l1_lim {μ : Measure Space} {φ : Space → ℝ} (hc : Continuous φ) (hs : HasCompactSupport φ) {f g D : ℕ → Space → Space} {c : ℝ}
    (hf : ∀ k, Integrable (f k) μ) (hg : ∀ k, Integrable (g k) μ) (hD : ∀ k, Integrable (D k) μ) (h : ∀ k x, ‖f k x - g k x‖ ≤ c * ‖D k x‖)
    (t : Tendsto (fun k => ∫ x, ‖D k x‖ ∂μ) atTop (𝓝 0)) : Tendsto (fun k => (∫ x, φ x • f k x ∂μ) - ∫ x, φ x • g k x ∂μ) atTop (𝓝 0) := by
  obtain ⟨M, hM⟩ := hc.bounded_above_of_compact_support hs
  have hM0 : 0 ≤ M := (norm_nonneg _).trans (hM 0)
  have t2 := t.const_mul (M * c)
  rw [mul_zero] at t2
  refine squeeze_zero_norm (fun k => ?_) t2
  rw [← integral_sub (bdd_int hc hs (hf k)) (bdd_int hc hs (hg k)), ← integral_const_mul]
  refine (norm_integral_le_integral_norm _).trans (integral_mono ((bdd_int hc hs (hf k)).sub (bdd_int hc hs (hg k))).norm ((hD k).norm.const_mul _) fun x => ?_)
  change ‖φ x • f k x - φ x • g k x‖ ≤ M * c * ‖D k x‖
  rw [← smul_sub, norm_smul, mul_assoc]
  exact mul_le_mul (hM x) (h k x) (norm_nonneg _) hM0

lemma parts_smooth (K : SOB1.Coef) (ε : ℝ) {V : Space → Space} (hV : ContDiff ℝ ∞ V) {φ : Space → ℝ} (hφ : Test φ) (i : Fin 3) :
    (∫ x, fderiv ℝ φ x (e i) • A K ε (V x)) = - ∫ x, φ x • B K ε (V x) (jac V x i) := by
  have c1 : Continuous fun x => A K ε (V x) := (A_cont K ε).comp hV.continuous
  have c2 : Continuous fun x => B K ε (V x) (jac V x i) :=
    B_c K ε hV.continuous ((hV.continuous_fderiv (by simp)).clm_apply continuous_const)
  obtain ⟨c3, s3⟩ := fd_cont hφ (e i)
  have := integral_bilinear_hasLineDerivAt_right_eq_neg_left_of_integrable (μ := (volume : Measure Space)) (B := ContinuousLinearMap.lsmul ℝ ℝ)
    (f := φ) (f' := fun x => fderiv ℝ φ x (e i)) (g := fun x => A K ε (V x)) (g' := fun x => B K ε (V x) (jac V x i)) (v := e i)
    ((c3.smul c1).integrable_of_hasCompactSupport (HasCompactSupport.smul_right (f := fun x => fderiv ℝ φ x (e i)) s3))
    ((hφ.1.continuous.smul c2).integrable_of_hasCompactSupport (HasCompactSupport.smul_right (f := φ) hφ.2))
    ((hφ.1.continuous.smul c1).integrable_of_hasCompactSupport (HasCompactSupport.smul_right (f := φ) hφ.2))
    (fun x _ => ((hφ.1.differentiable (by simp) x).hasFDerivAt.hasLineDerivAt (e i)))
    (fun x _ => by
      have h1 : HasDerivAt (fun t : ℝ => V (x + t • e i)) (jac V x i) 0 := ((hV.differentiable (by simp) x).hasFDerivAt.hasLineDerivAt (e i))
      have h2 := A_chain K ε h1
      simp only [zero_smul, add_zero] at h2
      exact h2)
  simp only [ContinuousLinearMap.lsmul_apply] at this
  rw [this, neg_neg]

set_option maxHeartbeats 1000000 in
lemma flux_deriv (hP : SmoothPair) (K : SOB1.Coef) {ε : ℝ} (hε : 0 < ε) {R' R1 : ℝ} (hR : R' < R1) {G : Space → Space} {S : Space → Mat}
    (h : SobolevOn (ball 0 R1) G S) {φ : Space → ℝ} (hφ : Test φ) (hs : tsupport φ ⊆ ball 0 R') (i : Fin 3) :
    (∫ x, fderiv ℝ φ x (e i) • A K ε (G x)) = - ∫ x, φ x • B K ε (G x) (S x i) := by
  have hK : IsCompact (closedBall (0 : Space) R') := isCompact_closedBall _ _
  have hsub : closedBall (0 : Space) R' ⊆ ball 0 R1 := closedBall_subset_ball hR
  have ex (k : ℕ) := hP _ G S isOpen_ball h _ hK hsub (1 / ((k : ℝ) + 1)) (by positivity)
  choose V sV hV hW using ex
  set μ : Measure Space := volume.restrict (closedBall (0 : Space) R') with hμ
  have fin : IsFiniteMeasure μ := ⟨by rw [hμ, Measure.restrict_apply_univ]; exact measure_closedBall_lt_top⟩
  have mG : MemLp G 2 μ := h.memV.mono_measure (Measure.restrict_mono hsub le_rfl)
  have mS : MemLp (fun x => S x i) 2 μ := (h.memP i).mono_measure (Measure.restrict_mono hsub le_rfl)
  have cm {f : Space → Space} (hf : Continuous f) : MemLp f 2 μ := by
    obtain ⟨C, hC⟩ := hK.exists_bound_of_continuousOn hf.continuousOn
    refine MemLp.of_bound hf.aestronglyMeasurable C ?_
    filter_upwards [ae_restrict_mem isClosed_closedBall.measurableSet] with x hx using hC x hx
  have cJ (k : ℕ) : Continuous fun x => jac (V k) x i := ((sV k).continuous_fderiv (by simp)).clm_apply continuous_const
  have two : (1 : ℝ≥0∞) ≤ 2 := by norm_num
  have mD (k : ℕ) : MemLp (fun x => V k x - G x) 2 μ := (cm (sV k).continuous).sub mG
  have mE (k : ℕ) : MemLp (fun x => jac (V k) x i - S x i) 2 μ := (cm (cJ k)).sub mS
  have t1 := l1 mD hV
  have t2 := l1 mE fun k => hW k i
  have aB {g s : Space → Space} (hg : AEStronglyMeasurable g μ) (hs : MemLp s 2 μ) : Integrable (fun x => B K ε (g x) (s x)) μ := by
    have m := B_m K ε hg hs.1
    exact (hs.of_le_mul m (Eventually.of_forall fun x => B_bound K hε (g x) (s x))).integrable two
  -- integrals over the ball are integrals over space
  have off {ψ : Space → ℝ} (hψ : tsupport ψ ⊆ ball 0 R') (g : Space → Space) : (∫ x, ψ x • g x) = ∫ x, ψ x • g x ∂μ := by
    refine (setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => ?_).symm
    have : ψ x = 0 := by
      by_contra hc; exact hx (ball_subset_closedBall (hψ (subset_tsupport _ hc)))
    rw [this, zero_smul]
  obtain ⟨c3, s3⟩ := fd_cont hφ (e i)
  have hs' : tsupport (fun x => fderiv ℝ φ x (e i)) ⊆ ball 0 R' := by
    refine (closure_mono ?_).trans ((tsupport_fderiv_subset ℝ).trans hs)
    intro x hx hx0
    exact hx (by simp [hx0])
  -- left side
  have l1' := l1_lim c3 s3 (f := fun k x => A K ε (V k x)) (g := fun _ x => A K ε (G x)) (D := fun k x => V k x - G x) (c := L K ε)
    (fun k => (cm ((A_cont K ε).comp (sV k).continuous)).integrable two) (fun k => (A_mem K hε mG).integrable two) (fun k => (mD k).integrable two)
    (fun k x => A_lip K hε _ _) t1
  -- a subsequence that converges at almost every point
  obtain ⟨ns, mono, ae⟩ : ∃ ns : ℕ → ℕ, StrictMono ns ∧ ∀ᵐ x ∂μ, Tendsto (fun k => V (ns k) x) atTop (𝓝 (G x)) := by
    refine TendstoInMeasure.exists_seq_tendsto_ae (tendstoInMeasure_of_tendsto_eLpNorm (p := 1) one_ne_zero (fun k => (sV k).continuous.aestronglyMeasurable) mG.1 ?_)
    have e1 (k : ℕ) : eLpNorm (V k - G) 1 μ = ENNReal.ofReal (∫ x, ‖V k x - G x‖ ∂μ) := by
      rw [eLpNorm_one_eq_lintegral_enorm, ofReal_integral_norm_eq_lintegral_enorm ((mD k).integrable two)]; rfl
    simp_rw [e1]
    simpa using ENNReal.tendsto_ofReal t1
  have l2' := l1_lim hφ.1.continuous hφ.2 (f := fun k x => B K ε (V k x) (jac (V k) x i)) (g := fun k x => B K ε (V k x) (S x i))
    (D := fun k x => jac (V k) x i - S x i) (c := 2 * (d K + ε))
    (fun k => aB (sV k).continuous.aestronglyMeasurable (cm (cJ k))) (fun k => aB (sV k).continuous.aestronglyMeasurable mS) (fun k => (mE k).integrable two)
    (fun k x => by rw [← B_sub]; exact B_bound K hε _ _) t2
  have l3 : Tendsto (fun k => ∫ x, φ x • B K ε (V (ns k) x) (S x i) ∂μ) atTop (𝓝 (∫ x, φ x • B K ε (G x) (S x i) ∂μ)) :=
    dom_lim K hε hφ.1.continuous hφ.2 (fun k => (sV (ns k)).continuous.aestronglyMeasurable) (mS.integrable two) ae
  have lim1 : Tendsto (fun k => ∫ x, fderiv ℝ φ x (e i) • A K ε (V (ns k) x) ∂μ) atTop (𝓝 (∫ x, fderiv ℝ φ x (e i) • A K ε (G x) ∂μ)) := by
    simpa using (l1'.comp mono.tendsto_atTop).add_const (∫ x, fderiv ℝ φ x (e i) • A K ε (G x) ∂μ)
  have lim2 : Tendsto (fun k => ∫ x, φ x • B K ε (V (ns k) x) (jac (V (ns k)) x i) ∂μ) atTop (𝓝 (∫ x, φ x • B K ε (G x) (S x i) ∂μ)) := by
    simpa using (l2'.comp mono.tendsto_atTop).add l3
  rw [off hs', off hs]
  refine tendsto_nhds_unique lim1 (lim2.neg.congr fun k => ?_)
  rw [← off hs, ← off hs', parts_smooth K ε (sV _) hφ i]

/-! symmetry of the second derivatives, and the end -/

lemma test_int {U : Set Space} (_hU : MeasurableSet U) {φ : Space → ℝ} (hφ : Test φ) (hs : tsupport φ ⊆ U) {g : Space → Space} (hg : MemLp g 2 (volume.restrict U)) :
    Integrable (fun x => φ x • g x) volume := by
  have h1 : IntegrableOn (fun x => φ x • g x) U volume := smul_int hg ((test_mem hφ).restrict U)
  refine (integrableOn_iff_integrable_of_support_subset fun x hx => ?_).1 h1
  refine hs (subset_tsupport _ fun h0 => hx ?_)
  simp [h0]

lemma comp_int {f : Space → Space} (hf : Integrable f volume) (j : Fin 3) : (∫ x, f x) j = ∫ x, f x j :=
  ((EuclideanSpace.proj (𝕜 := ℝ) j).integral_comp_comm hf).symm

lemma comp_mem {μ : Measure Space} {f : Space → Space} (hf : MemLp f 2 μ) (j : Fin 3) : MemLp (fun x => f x j) 2 μ :=
  (EuclideanSpace.proj (𝕜 := ℝ) j : Space →L[ℝ] ℝ).comp_memLp' hf

/-- the weak formula for one component -/
lemma weak_comp {U : Set Space} (hU : IsOpen U) {V : Space → Space} {P : Space → Mat} (h : SobolevOn U V P) {φ : Space → ℝ} (hφ : Test φ) (hs : tsupport φ ⊆ U)
    (i j : Fin 3) : (∫ x, fderiv ℝ φ x (e i) * V x j) = - ∫ x, φ x * P x i j := by
  have hs' : tsupport (fun x => fderiv ℝ φ x (e i)) ⊆ U := by
    refine (closure_mono ?_).trans ((tsupport_fderiv_subset ℝ).trans hs)
    intro x hx hx0
    exact hx (by simp [hx0])
  have tf : Test fun x => fderiv ℝ φ x (e i) := ⟨(hφ.1.fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const, (fd_cont hφ (e i)).2⟩
  have k := congrArg (fun v : Space => v j) (h.weak φ hφ hs i)
  simp only [PiLp.neg_apply] at k
  rw [comp_int (test_int hU.measurableSet tf hs' h.memV), comp_int (test_int hU.measurableSet hφ hs (h.memP i))] at k
  simpa using k

lemma loc_on {U : Set Space} {g : Space → ℝ} (hg : MemLp g 2 (volume.restrict U)) : LocallyIntegrableOn g U volume :=
  locallyIntegrableOn_of_locallyIntegrable_restrict (hg.locallyIntegrable (by norm_num))

lemma swap {w : Space → ℝ} {G : Space → Space} (hw : H1 w G) {φ : Space → ℝ} (hφ : Test φ) (i j : Fin 3) :
    (∫ x, fderiv ℝ φ x (e i) * G x j) = ∫ x, fderiv ℝ φ x (e j) * G x i := by
  have tf (i : Fin 3) : Test fun x => fderiv ℝ φ x (e i) := ⟨(hφ.1.fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const, (fd_cont hφ (e i)).2⟩
  have second (i j : Fin 3) (x : Space) : fderiv ℝ (fun x => fderiv ℝ φ x (e i)) x (e j) = fderiv ℝ (fderiv ℝ φ) x (e j) (e i) := by
    have : DifferentiableAt ℝ (fderiv ℝ φ) x := (hφ.1.fderiv_right (m := ∞) (by simp)).differentiable (by simp) x
    rw [fderiv_clm_apply this (differentiableAt_const _)]; simp
  have smooth (ψ : Space → ℝ) (hψ : Test ψ) : (∫ x, fderiv ℝ φ x (e i) * gradient ψ x j) = ∫ x, fderiv ℝ φ x (e j) * gradient ψ x i := by
    have p (i j : Fin 3) : (∫ x, fderiv ℝ φ x (e i) * gradient ψ x j) = - ∫ x, ψ x * fderiv ℝ (fderiv ℝ φ) x (e j) (e i) := by
      have := FEX1.B.parts hψ.1 (tf i) 0 (e j)
      simp only [sub_zero, grad_inner (fun x => fderiv ℝ φ x (e i)), second] at this
      rw [this, neg_neg]
      simp only [inner_e, mul_comm]
    rw [p i j, p j i]
    congr 1
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    have : IsSymmSndFDerivAt ℝ φ x := (hφ.1.contDiffAt).isSymmSndFDerivAt (by simp)
    simp only [this (e j) (e i)]
  set N := n2 (fun x => fderiv ℝ φ x (e i)) + n2 (fun x => fderiv ℝ φ x (e j)) with hN
  have small (δ : ℝ) (hδ : 0 < δ) : |(∫ x, fderiv ℝ φ x (e i) * G x j) - ∫ x, fderiv ℝ φ x (e j) * G x i| ≤ N * δ := by
    obtain ⟨ψ, tψ, -, hψ⟩ := hw.approx (δ ^ 2) (by positivity)
    have mE : MemLp (fun x => gradient ψ x - G x) 2 volume := (grad_mem tψ).sub hw.mem_G
    rw [← n2_sq mE] at hψ
    have nE : n2 (fun x => gradient ψ x - G x) ≤ δ := (abs_le_of_sq_le_sq' hψ.le hδ.le).2
    have one (i j : Fin 3) : |(∫ x, fderiv ℝ φ x (e i) * gradient ψ x j) - ∫ x, fderiv ℝ φ x (e i) * G x j| ≤ n2 (fun x => fderiv ℝ φ x (e i)) * δ := by
      have a := (cs (comp_mem (grad_mem tψ) j) (test_mem (tf i))).1
      have b := (cs (comp_mem hw.mem_G j) (test_mem (tf i))).1
      have c := (cs (comp_mem mE j) (test_mem (tf i))).2
      simp only [RCLike.inner_apply, conj_trivial] at a b c
      rw [← integral_sub a b]
      have q : n2 (fun x => (gradient ψ x - G x) j) ≤ 1 * n2 (fun x => gradient ψ x - G x) :=
        n2_le zero_le_one mE fun x => by rw [one_mul]; exact PiLp.norm_apply_le _ j
      simp only [PiLp.sub_apply, mul_sub] at c q
      refine c.trans ?_
      rw [mul_comm]
      exact mul_le_mul_of_nonneg_left (by linarith) n2_nn
    have o1 := abs_le.1 (one i j)
    have o2 := abs_le.1 (one j i)
    have := smooth ψ tψ
    rw [hN, abs_le]
    constructor <;> linarith
  have lim : |(∫ x, fderiv ℝ φ x (e i) * G x j) - ∫ x, fderiv ℝ φ x (e j) * G x i| ≤ N * 0 := by
    have c : Continuous fun δ : ℝ => N * δ := by fun_prop
    exact ge_of_tendsto (c.continuousWithinAt (s := Ioi 0) (x := 0)) (eventually_mem_nhdsWithin.mono small)
  rw [mul_zero] at lim
  exact sub_eq_zero.1 (abs_nonpos_iff.1 lim)

lemma symm {U : Set Space} (hU : IsOpen U) {w : Space → ℝ} {G : Space → Space} (hw : H1 w G) {S : Space → Mat} (h : SobolevOn U G S) :
    ∀ᵐ x : Space ∂volume, x ∈ U → ∀ i j, S x i j = S x j i := by
  have (i j : Fin 3) : ∀ᵐ x : Space ∂volume, x ∈ U → S x i j - S x j i = 0 := by
    refine hU.ae_eq_zero_of_integral_contDiff_smul_eq_zero (loc_on ((comp_mem (h.memP i) j).sub (comp_mem (h.memP j) i))) fun φ h1 h2 h3 => ?_
    have a := (test_int hU.measurableSet ⟨h1, h2⟩ h3 (h.memP i)).eval_piLp j
    have b := (test_int hU.measurableSet ⟨h1, h2⟩ h3 (h.memP j)).eval_piLp i
    simp only [PiLp.smul_apply, smul_eq_mul] at a b
    simp only [smul_eq_mul, mul_sub]
    rw [integral_sub a b]
    have k1 := weak_comp hU h ⟨h1, h2⟩ h3 i j
    have k2 := weak_comp hU h ⟨h1, h2⟩ h3 j i
    have k3 := swap hw ⟨h1, h2⟩ i j
    linarith
  filter_upwards [ae_all_iff.2 fun i => ae_all_iff.2 (this i)] with x hx hxU i j
  exact sub_eq_zero.1 (hx i j hxU)
end FEX5.L3

open Astra63.Gap (Space)
open FEX1 (Test)
open FEX2.U (grad_inner)
open FEX5 FEX5.L3

theorem FEX5.secondDerivatives (hA : FEX5.StiffnessAlgebra) (hP : FEX5.SmoothPair) (K : SOB1.Coef) : FEX5.SecondDerivatives K := by
  intro ε R w G F hε hw hF hS R' hR' hRR
  obtain ⟨C, hC, hD⟩ := nirenberg (R1 := (2 * R' + R) / 3) (R2 := (R' + 2 * R) / 3) hε (by linarith) (by linarith) hw hF hS
  obtain ⟨S, hW⟩ := weak_deriv (measurableSet_ball (x := (0 : Space)) (ε := (2 * R' + R) / 3)) hw.mem_G hC (r := R - (R' + 2 * R) / 3) (by linarith) hD
  have hsub : ball (0 : Space) R' ⊆ ball 0 ((2 * R' + R) / 3) := ball_subset_ball (by linarith)
  have hsub2 : ball (0 : Space) R' ⊆ ball 0 R := ball_subset_ball hRR.le
  have mS (i : Fin 3) : MemLp (fun x => S x i) 2 (volume.restrict (ball (0 : Space) R')) := (hW.memP i).mono_measure (Measure.restrict_mono hsub le_rfl)
  have mG : MemLp G 2 (volume.restrict (ball (0 : Space) R')) := hw.mem_G.restrict _
  have hV : SobolevOn (ball 0 R') (fun x => K.Df (G x) + ε • G x) (fun x i => B K ε (G x) (S x i)) := by
    refine ⟨A_mem K hε mG, fun i => ?_, fun φ hφ hs i => flux_deriv hP K hε (by linarith) hW hφ hs i⟩
    exact (mS i).of_le_mul (B_m K ε mG.1 (mS i).1) (Eventually.of_forall fun x => B_bound K hε (G x) (S x i))
  refine ⟨_, hV, ?_⟩
  have hdiv : ∀ᵐ x : Space ∂volume, x ∈ ball (0 : Space) R' → dv (fun i => B K ε (G x) (S x i)) - F x = 0 := by
    have mdv : MemLp (fun x => dv (fun i => B K ε (G x) (S x i))) 2 (volume.restrict (ball (0 : Space) R')) :=
      memLp_finsetSum _ fun i _ => comp_mem (hV.memP i) i
    refine isOpen_ball.ae_eq_zero_of_integral_contDiff_smul_eq_zero (loc_on (mdv.sub (hF.restrict _))) fun φ h1 h2 h3 => ?_
    have tφ : Test φ := ⟨h1, h2⟩
    have a (i : Fin 3) := (test_int measurableSet_ball tφ h3 (hV.memP i)).eval_piLp i
    have b := (cs (test_mem tφ) hF).1
    simp only [PiLp.smul_apply, smul_eq_mul] at a
    simp only [RCLike.inner_apply, conj_trivial] at b
    have k := hS φ tφ (h3.trans hsub2)
    have mV := A_mem K hε hw.mem_G
    have c (i : Fin 3) : Integrable (fun x => fderiv ℝ φ x (e i) * (A K ε (G x)) i) volume := by
      have := (cs (comp_mem mV i) ((fd_cont tφ (e i)).1.memLp_of_hasCompactSupport (fd_cont tφ (e i)).2)).1
      simpa only [RCLike.inner_apply, conj_trivial] using this
    have e1 (x : Space) : inner ℝ (K.Df (G x) + ε • G x) (gradient φ x) = ∑ i, fderiv ℝ φ x (e i) * (A K ε (G x)) i := by
      rw [PiLp.inner_apply]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [← grad_inner, inner_e]; simp [A]
    simp_rw [e1] at k
    rw [integral_finsetSum _ fun i _ => c i] at k
    have e2 (i : Fin 3) := weak_comp isOpen_ball hV tφ h3 i i
    simp only [A] at k
    simp_rw [e2] at k
    simp only [smul_eq_mul, mul_sub, dv, Finset.mul_sum]
    have b' : Integrable (fun x => φ x * F x) volume := by simpa only [mul_comm] using b
    rw [integral_sub (integrable_finsetSum _ fun i _ => a i) b', integral_finsetSum _ fun i _ => a i]
    rw [Finset.sum_neg_distrib] at k
    have e3 : (∫ x, F x * φ x) = ∫ x, φ x * F x := by simp only [mul_comm]
    linarith
  filter_upwards [symm isOpen_ball hw hW, hdiv] with x h1 h2 hx
  refine ⟨?_, sub_eq_zero.1 (h2 hx)⟩
  obtain ⟨n, m, τ, hn, h0, hle, -, hB⟩ := B_form K hε (G x)
  have := hA (S x) n m τ (h1 (hsub hx)) hn h0 hle
  simp_rw [hB]
  exact this
#print axioms FEX5.secondDerivatives
