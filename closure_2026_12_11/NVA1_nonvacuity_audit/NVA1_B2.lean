import DRV1.Assemble
import Mathlib.Analysis.Calculus.BumpFunction.InnerProduct
import Mathlib.Analysis.Calculus.BumpFunction.FiniteDimension

/-!
# NVA1 part B, file 2: witnesses for the QUMOND solve and assembly theorems (Solve2, Assemble)

Lane NVA1 (non-vacuity audit). Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.

Explicit, non-zero elements of every function class these theorems quantify over:
* `rhoT`: the tent density max(0, 1 - |y|) (continuous, support in the closed unit ball, centre of mass 0,
  total mass > 0);
* `rhoO`: the odd density rhoT(y) <y, e_0> (continuous, compact support, total mass 0, not identically 0);
* `psiB`: a smooth bump (C^3, compact support, value 1 at the origin);
* `WB`: the vector field (1 + |y|)^-3 e_0 (continuous, |W| <= 1/(1 + |y|)^3, not zero);
* `PhiN`: the radial potential Phi(x) = integral_0^|x| |V(-c s e_0)| ds, whose gradient is -V(-c x) at every x != 0:
  the hypothesis of `null_no_go` is met, so that no-go is about a real object.
-/

open MeasureTheory Filter Topology Metric

namespace NVA1.B

open DRV1

/-! ## the tent density -/

noncomputable def rhoT (y : E3) : ℝ := max 0 (1 - ‖y‖)

theorem rhoT_continuous : Continuous rhoT := by
  unfold rhoT; fun_prop

theorem rhoT_nonneg (y : E3) : 0 ≤ rhoT y := le_max_left _ _

theorem rhoT_tsupport : tsupport rhoT ⊆ closedBall 0 1 := by
  refine closure_minimal (fun y hy => ?_) isClosed_closedBall
  rw [Function.mem_support] at hy
  rw [mem_closedBall, dist_zero_right]
  by_contra h
  push Not at h
  apply hy
  unfold rhoT
  exact max_eq_left (by linarith)

theorem rhoT_compact : HasCompactSupport rhoT :=
  (isCompact_closedBall 0 1).of_isClosed_subset (isClosed_tsupport _) rhoT_tsupport

theorem rhoT_zero : rhoT 0 = 1 := by simp [rhoT]

theorem rhoT_neg (y : E3) : rhoT (-y) = rhoT y := by simp [rhoT]

theorem rhoT_mass_pos : 0 < ∫ y, rhoT y :=
  rhoT_continuous.integral_pos_of_hasCompactSupport_nonneg_nonzero rhoT_compact rhoT_nonneg
    (x := 0) (by rw [rhoT_zero]; norm_num)

theorem rhoT_com : ∫ y, rhoT y • y = 0 := by
  have h := integral_neg_eq_self (fun y : E3 => rhoT y • y) volume
  simp only [rhoT_neg, smul_neg, integral_neg] at h
  have h2 : (2 : ℝ) • ∫ y, rhoT y • y = 0 := by
    rw [two_smul]; nth_rewrite 1 [← h]; simp
  exact (smul_eq_zero.mp h2).resolve_left (by norm_num)

/-! ## the odd density (zero monopole) -/

noncomputable def rhoO (y : E3) : ℝ := rhoT y * inner ℝ y (ax 0)

theorem rhoO_continuous : Continuous rhoO := by
  unfold rhoO; exact rhoT_continuous.mul (continuous_id.inner continuous_const)

theorem rhoO_compact : HasCompactSupport rhoO := by
  unfold rhoO; exact rhoT_compact.mul_right

theorem rhoO_mass : ∫ y, rhoO y = 0 := by
  have h := integral_neg_eq_self rhoO volume
  have e : (fun y => rhoO (-y)) = fun y => -rhoO y := by
    funext y; simp [rhoO, rhoT_neg, inner_neg_left]
  rw [e, integral_neg] at h
  linarith

theorem rhoO_ne_zero : rhoO ((1 / 2 : ℝ) • ax 0) ≠ 0 := by
  have hn : ‖(1 / 2 : ℝ) • ax 0‖ = 1 / 2 := by rw [norm_smul, ax_norm]; norm_num
  have hi : inner ℝ ((1 / 2 : ℝ) • ax 0) (ax 0) = (1 / 2 : ℝ) := by
    rw [inner_smul_left, real_inner_self_eq_norm_sq, ax_norm]; norm_num
  simp only [rhoO, rhoT, hn, hi]
  norm_num

/-! ## the bump test function -/

noncomputable def bumpB : ContDiffBump (0 : E3) := ⟨1, 2, one_pos, one_lt_two⟩

noncomputable def psiB : E3 → ℝ := bumpB

theorem psiB_contDiff : ContDiff ℝ 3 psiB := bumpB.contDiff

theorem psiB_compact : HasCompactSupport psiB := bumpB.hasCompactSupport

theorem psiB_zero : psiB 0 = 1 := bumpB.one_of_mem_closedBall (mem_closedBall_self zero_le_one)

/-! ## the decaying vector field -/

noncomputable def WB (y : E3) : E3 := ((1 + ‖y‖) ^ 3)⁻¹ • ax 0

theorem WB_continuous : Continuous WB := by
  have h : Continuous (fun y : E3 => ((1 + ‖y‖) ^ 3)⁻¹) :=
    ((continuous_const.add continuous_norm).pow 3).inv₀
      (fun y => (pow_pos (by positivity : (0 : ℝ) < 1 + ‖y‖) 3).ne')
  exact h.smul continuous_const

theorem WB_decay (y : E3) : ‖WB y‖ ≤ 1 / (1 + ‖y‖) ^ 3 := by
  rw [WB, norm_smul, ax_norm, mul_one, norm_inv, Real.norm_eq_abs, abs_of_pos (by positivity)]
  rw [one_div]

theorem WB_ne_zero (y : E3) : WB y ≠ 0 := by
  unfold WB
  refine smul_ne_zero (by positivity) ?_
  rw [← norm_ne_zero_iff, ax_norm]; norm_num

/-! ## Solve2 witnesses -/

/-- `Solve2.phiW_integrable`: hypotheses met by W = WB (not zero), C = 1, at x = 0. -/
theorem w_phiW_integrable : Integrable (fun y => inner ℝ (WB y) (0 - y) / ‖0 - y‖ ^ 3) :=
  phiW_integrable WB_continuous zero_le_one WB_decay 0

/-- `Solve2.phiW_weak`: hypotheses met by W = WB, C = 1, psi = the bump. -/
theorem w_phiW_weak :
    ∫ x, PhiW WB x * lap3 psiB x = -∫ y, fderiv ℝ psiB y (WB y) :=
  phiW_weak WB_continuous zero_le_one WB_decay psiB_contDiff psiB_compact

/-- `Solve2.grad_kernel_identity`: psi = the bump. -/
theorem w_grad_kernel_identity : True := by
  have := grad_kernel_identity psiB_contDiff psiB_compact 0 (ax 0)
  trivial

/-- `Solve2.newtonPot_zero_monopole`: rho = the odd density (not identically zero, total mass 0). -/
theorem w_newtonPot_zero_monopole :
    Tendsto (fun x => ‖x‖ * newtonPot 1 rhoO x) (cocompact E3) (𝓝 0) ∧ rhoO ((1 / 2 : ℝ) • ax 0) ≠ 0 :=
  ⟨newtonPot_zero_monopole 1 rhoO_continuous rhoO_compact rhoO_mass, rhoO_ne_zero⟩

/-- `Solve2.gN_ne_zero_far`: rho = the tent, G = R = 1, x = t e_0 with t large. -/
theorem w_gN_ne_zero_far : ∃ x : E3, gN 1 rhoT x ≠ 0 := by
  set K := 603 * |(1 : ℝ)| * (∫ y, |rhoT y|) * 1 ^ 2 / (1 * ∫ y, rhoT y)
  set t := 2 + |K| + 1
  have ht1 : 1 ≤ t := by have := abs_nonneg K; linarith
  have hn : ‖t • ax 0‖ = t := by rw [norm_smul, ax_norm, mul_one, Real.norm_eq_abs, abs_of_pos (by linarith)]
  refine ⟨t • ax 0, gN_ne_zero_far rhoT_continuous one_pos rhoT_tsupport rhoT_com
    (by rw [one_mul]; exact rhoT_mass_pos) ?_ ?_⟩
  · rw [hn]; have := abs_nonneg K; linarith
  · rw [hn]
    refine lt_of_le_of_lt (le_abs_self _) ?_
    change |K| < t ^ 2
    have h2 : t ≤ t ^ 2 := by nlinarith
    linarith

/-! ## null_no_go: the hypothesis class is not empty -/

/-- the radial profile |V(-c s e_0)| -/
noncomputable def fN (a0 c s : ℝ) : ℝ := ‖phantomV a0 (-(c • (s • ax 0)))‖

/-- the radial potential -/
noncomputable def PhiN (a0 c : ℝ) (x : E3) : ℝ := ∫ s in (0 : ℝ)..‖x‖, fN a0 c s

theorem fN_continuous {a0 c : ℝ} (ha : 0 < a0) : Continuous (fN a0 c) := by
  unfold fN
  exact ((phantomV_continuous ha).comp ((continuous_id.smul continuous_const).const_smul c).neg).norm

theorem V_lin {a0 c : ℝ} (hc : 0 < c) {z : E3} (hz : z ≠ 0) :
    phantomV a0 (-(c • z)) = -(nuB (c * ‖z‖ / a0) * c) • z := by
  have hg : -(c • z) ≠ 0 := neg_ne_zero.mpr (smul_ne_zero hc.ne' hz)
  have hn : ‖-(c • z)‖ = c * ‖z‖ := by
    rw [norm_neg, norm_smul, Real.norm_eq_abs, abs_of_pos hc]
  rw [phantomV, if_neg hg, hn, smul_neg, smul_smul, neg_smul]

theorem nuB_nonneg' {y : ℝ} : 0 ≤ nuB y := by unfold nuB; positivity

theorem fN_eq {a0 c : ℝ} (hc : 0 < c) {x : E3} (hx : x ≠ 0) :
    fN a0 c ‖x‖ = nuB (c * ‖x‖ / a0) * c * ‖x‖ := by
  have hn : 0 < ‖x‖ := norm_pos_iff.mpr hx
  have hz : ‖x‖ • ax 0 ≠ 0 := smul_ne_zero hn.ne' (by rw [← norm_ne_zero_iff, ax_norm]; norm_num)
  have hnz : ‖‖x‖ • ax 0‖ = ‖x‖ := by rw [norm_smul, ax_norm, mul_one, norm_norm]
  unfold fN
  rw [V_lin hc hz, norm_smul, hnz, norm_neg, Real.norm_eq_abs,
    abs_of_nonneg (mul_nonneg nuB_nonneg' hc.le)]

/-- `Solve2.null_no_go`'s hypothesis holds for the radial potential: grad PhiN = -V(-c x) at every x != 0. -/
theorem PhiN_grad {a0 c : ℝ} (ha : 0 < a0) (hc : 0 < c) :
    ∀ x : E3, x ≠ 0 → ∀ v : E3, fderiv ℝ (PhiN a0 c) x v = -inner ℝ (phantomV a0 (-(c • x))) v := by
  intro x hx v
  have hn : 0 < ‖x‖ := norm_pos_iff.mpr hx
  have hF : HasDerivAt (fun u => ∫ s in (0 : ℝ)..u, fN a0 c s) (fN a0 c ‖x‖) ‖x‖ :=
    ((fN_continuous ha).integral_hasStrictDerivAt 0 ‖x‖).hasDerivAt
  have hg := radial_grad hx hF
  have e : PhiN a0 c = fun y : E3 => (fun u => ∫ s in (0 : ℝ)..u, fN a0 c s) ‖y‖ := rfl
  rw [e, hg.fderiv, V_lin hc hx, fN_eq hc hx]
  simp only [ContinuousLinearMap.smul_apply, innerSL_apply_apply, smul_eq_mul,
    inner_smul_left, RCLike.conj_to_real]
  field_simp

/-- `Solve2.null_no_go`: hypotheses met (a0 = c = 1, Phi = PhiN): the no-go applies to an existing potential. -/
theorem w_null_no_go : ¬ ContDiffAt ℝ 2 (PhiN 1 1) 0 :=
  null_no_go one_pos one_pos (PhiN 1 1) (PhiN_grad one_pos one_pos)

/-! ## Assemble witnesses -/

theorem w_gN_continuous : Continuous (gN 1 rhoT) := gN_continuous 1 rhoT_continuous rhoT_compact

theorem w_qumond_field_continuous : Continuous (fun x => phantomV 1 (gN 1 rhoT x)) :=
  qumond_field_continuous one_pos rhoT_continuous rhoT_compact

theorem w_Wr_continuous : Continuous (Wr 1 1 1 rhoT) :=
  Wr_continuous one_pos one_pos rhoT_continuous rhoT_compact

theorem w_Wr_decay : ∃ C, 0 ≤ C ∧ ∀ y, ‖Wr 1 1 1 rhoT y‖ ≤ C / (1 + ‖y‖) ^ 3 :=
  Wr_decay one_pos one_pos rhoT_continuous rhoT_tsupport rhoT_com (by rw [one_mul]; exact rhoT_mass_pos)

theorem w_PhiS_contDiff : ContDiff ℝ 1 (PhiS 1 1 1 1) :=
  PhiS_contDiff one_pos one_pos (by norm_num)

theorem w_PhiS_weak :
    ∫ x, PhiS 1 1 1 1 x * lap3 psiB x = ∫ y, fderiv ℝ psiB y (phantomV 1 (gs 1 1 1 y)) :=
  PhiS_weak one_pos one_pos (by norm_num) psiB_contDiff psiB_compact

theorem w_qumond_weak_solve :
    ∫ x, (PhiW (Wr 1 1 1 rhoT) x - PhiS 1 (∫ y, rhoT y) 1 1 x) * lap3 psiB x
      = -∫ y, fderiv ℝ psiB y (phantomV 1 (gN 1 rhoT y)) :=
  qumond_weak_solve one_pos one_pos rhoT_continuous rhoT_tsupport rhoT_com
    (by rw [one_mul]; exact rhoT_mass_pos) psiB_contDiff psiB_compact

/-- the witnesses are not the zero elements -/
theorem nontrivial_B2 : rhoT 0 = 1 ∧ psiB 0 = 1 ∧ WB 0 ≠ 0 ∧ rhoO ((1 / 2 : ℝ) • ax 0) ≠ 0 ∧
    0 < ∫ y, rhoT y :=
  ⟨rhoT_zero, psiB_zero, WB_ne_zero 0, rhoO_ne_zero, rhoT_mass_pos⟩

end NVA1.B
