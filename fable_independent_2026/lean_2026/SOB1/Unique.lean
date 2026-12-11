import SOB1.R3
import SOB1.Coco
import Mathlib.Analysis.Calculus.BumpFunction.InnerProduct
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics

/-!
# SOB1.Unique — A6: S2b on R^3, the uniqueness route

Criteria FROZEN_CRITERIA_A6.md (committed alone first). E3 = EuclideanSpace R (Fin 3). Fluxes act on covectors
(`D3 = E3 →L[ℝ] ℝ`), so a C^1 potential's flux is A (fderiv u x); form B's is K.Df of the Riesz gradient.

* `WeakSol A ρ u`: u is C^1 and int (D phi)(A (D u)) = - int rho phi for every C^1 phi of compact support.
* `cutoff` (U1): cutoffs eta_R (C^1, 0..1, = 1 on |x| <= R, = 0 for |x| > 2R) with |D eta_R| <= C / R.
* `unique_R3` (U2): continuous, monotone and strictly monotone A; two weak solutions for one rho whose difference w
  tends to 0 at infinity, with |w| |A(Du1) - A(Du2)| <= K |x|^-(2+eps) outside R0, coincide.
* `formB_unique_R3` (U3): SOB1's form-B flux satisfies U2's hypotheses.
* `ExistsR3` (U4): a `Prop`, NOT an axiom and NOT a named classical theorem: a weak solution in the decay class
  `InClass` (|u - uref| <= K/|x|, |A(Du) - A(Duref)| <= K/|x|^3) exists. `existsUnique_modulo`: given it, the
  solution in that class is unique.
-/

open MeasureTheory Real Set Filter Topology Metric

namespace SOB1.R3U

open SOB1.R3 (E3 vB vB_pos)

/-- covectors on E3 -/
abbrev D3 := E3 →L[ℝ] ℝ

/-- C^1 weak solution of div A(grad u) = rho on R^3 -/
def WeakSol (A : D3 → E3) (ρ u : E3 → ℝ) : Prop :=
  ContDiff ℝ 1 u ∧ ∀ φ : E3 → ℝ, ContDiff ℝ 1 φ → HasCompactSupport φ →
    ∫ x, fderiv ℝ φ x (A (fderiv ℝ u x)) = -∫ x, ρ x * φ x

/-- U1: scaled bump cutoffs -/
theorem cutoff : ∃ C : ℝ, 0 ≤ C ∧ ∀ R : ℝ, 0 < R → ∃ η : E3 → ℝ, ContDiff ℝ 1 η ∧
    (∀ x, 0 ≤ η x ∧ η x ≤ 1) ∧ (∀ x, ‖x‖ ≤ R → η x = 1) ∧ (∀ x, 2 * R < ‖x‖ → η x = 0) ∧
    (∀ x, ‖fderiv ℝ η x‖ ≤ C / R) ∧ (∀ x, ‖x‖ < R → fderiv ℝ η x = 0) ∧
    (∀ x, 2 * R < ‖x‖ → fderiv ℝ η x = 0) := by
  let b : ContDiffBump (0 : E3) := ⟨1, 2, one_pos, one_lt_two⟩
  have hb : ContDiff ℝ 1 b := b.contDiff
  obtain ⟨C, hC⟩ := (hb.continuous_fderiv (by norm_num)).bounded_above_of_compact_support
    (b.hasCompactSupport.fderiv (𝕜 := ℝ))
  refine ⟨C, (norm_nonneg _).trans (hC 0), fun R hR => ?_⟩
  have hb0 : ∀ z : E3, 2 < ‖z‖ → b z = 0 := fun z hz => by
    rw [← Function.notMem_support, b.support_eq, mem_ball_zero_iff]; exact not_lt.2 hz.le
  have hb1 : ∀ z : E3, ‖z‖ ≤ 1 → b z = 1 := fun z hz => b.one_of_mem_closedBall (by simpa using hz)
  have hn : ∀ x : E3, ‖R⁻¹ • x‖ = ‖x‖ / R := fun x => by
    rw [norm_smul, norm_inv, Real.norm_of_nonneg hR.le]; ring
  set η : E3 → ℝ := fun x => b (R⁻¹ • x)
  have hd : ∀ x, HasFDerivAt η ((fderiv ℝ b (R⁻¹ • x)).comp (R⁻¹ • ContinuousLinearMap.id ℝ E3)) x :=
    fun x => ((hb.differentiable (by norm_num)) _).hasFDerivAt.comp x ((hasFDerivAt_id x).const_smul R⁻¹)
  refine ⟨η, hb.comp (contDiff_id.const_smul R⁻¹), fun x => ⟨b.nonneg, b.le_one⟩, fun x hx => hb1 _ ?_,
    fun x hx => hb0 _ ?_, fun x => ?_, fun x hx => ?_, fun x hx => ?_⟩
  · rw [hn]; exact (div_le_one hR).2 hx
  · rw [hn, lt_div_iff₀ hR]; linarith
  · rw [(hd x).fderiv]
    refine (ContinuousLinearMap.opNorm_comp_le _ _).trans ?_
    rw [norm_smul, norm_inv, Real.norm_of_nonneg hR.le, div_eq_mul_inv]
    exact mul_le_mul (hC _) (mul_le_of_le_one_right (by positivity) ContinuousLinearMap.norm_id_le)
      (by positivity) ((norm_nonneg _).trans (hC 0))
  · have hev : η =ᶠ[𝓝 x] fun _ => (1 : ℝ) := by
      filter_upwards [(isOpen_lt continuous_norm continuous_const).mem_nhds hx] with y hy
      exact hb1 _ (by rw [hn]; exact (div_le_one hR).2 (le_of_lt hy))
    rw [hev.fderiv_eq, fderiv_const_apply]
  · have hev : η =ᶠ[𝓝 x] fun _ => (0 : ℝ) := by
      filter_upwards [(isOpen_lt continuous_const continuous_norm).mem_nhds hx] with y hy
      exact hb0 _ (by rw [hn, lt_div_iff₀ hR]; have : 2 * R < ‖y‖ := hy; linarith)
    rw [hev.fderiv_eq, fderiv_const_apply]

theorem integrable_clm {f : E3 → D3} {g : E3 → E3} (hf : Continuous f) (hg : Continuous g)
    (hs : HasCompactSupport f) : Integrable fun x => f x (g x) := by
  refine (hf.clm_apply hg).integrable_of_hasCompactSupport (hs.mono ?_)
  intro x hx; rw [Function.mem_support] at hx ⊢; intro h; exact hx (by rw [h]; rfl)

/-- U2: uniqueness on R^3 -/
theorem unique_R3 {A : D3 → E3} (hAc : Continuous A)
    (hmono : ∀ p q : D3, 0 ≤ (p - q) (A p - A q))
    (hstrict : ∀ p q : D3, (p - q) (A p - A q) = 0 → p = q)
    {ρ u1 u2 : E3 → ℝ} (h1 : WeakSol A ρ u1) (h2 : WeakSol A ρ u2)
    (hlim : Tendsto (fun x => u1 x - u2 x) (cocompact E3) (𝓝 0))
    {K R0 ε : ℝ} (hε : 0 < ε)
    (hdec : ∀ x : E3, R0 ≤ ‖x‖ →
      |u1 x - u2 x| * ‖A (fderiv ℝ u1 x) - A (fderiv ℝ u2 x)‖ ≤ K * ‖x‖ ^ (-(2 + ε))) :
    u1 = u2 := by
  set w : E3 → ℝ := fun x => u1 x - u2 x
  set D : E3 → E3 := fun x => A (fderiv ℝ u1 x) - A (fderiv ℝ u2 x)
  set F : E3 → ℝ := fun x => (fderiv ℝ u1 x - fderiv ℝ u2 x) (D x)
  have hd1 : Differentiable ℝ u1 := h1.1.differentiable (by norm_num)
  have hd2 : Differentiable ℝ u2 := h2.1.differentiable (by norm_num)
  have hw : ContDiff ℝ 1 w := h1.1.sub h2.1
  have hwd : Differentiable ℝ w := hd1.sub hd2
  have hfw : ∀ x, fderiv ℝ w x = fderiv ℝ u1 x - fderiv ℝ u2 x := fun x => fderiv_sub (hd1 x) (hd2 x)
  have hc1 : Continuous (fderiv ℝ u1) := h1.1.continuous_fderiv (by norm_num)
  have hc2 : Continuous (fderiv ℝ u2) := h2.1.continuous_fderiv (by norm_num)
  have hDc : Continuous D := (hAc.comp hc1).sub (hAc.comp hc2)
  have hFc : Continuous F := (hc1.sub hc2).clm_apply hDc
  have hF0 : ∀ x, 0 ≤ F x := fun x => hmono _ _
  have hFz : ∀ x, F x = 0 := by
    by_contra hne
    push_neg at hne
    obtain ⟨x0, hx0⟩ := hne
    have hpos : 0 < F x0 := lt_of_le_of_ne (hF0 x0) (Ne.symm hx0)
    set a := F x0 / 2
    have ha : 0 < a := by positivity
    obtain ⟨δ, hδ, hball⟩ := Metric.isOpen_iff.1 (isOpen_lt continuous_const hFc) x0
      (show a < F x0 by simp only [a]; linarith)
    set m := (volume : Measure E3).real (ball x0 δ)
    have hm : 0 < m := ENNReal.toReal_pos (measure_ball_pos _ _ hδ).ne' measure_ball_lt_top.ne
    obtain ⟨C, hC0, hcut⟩ := cutoff
    set Kp := max K 0
    have hlimR : Tendsto (fun R : ℝ => 8 * C * Kp * vB * R ^ (-ε)) atTop (𝓝 0) := by
      simpa using (tendsto_rpow_neg_atTop hε).const_mul (8 * C * Kp * vB)
    obtain ⟨R, hRsmall, hRbig⟩ := ((hlimR.eventually (gt_mem_nhds (mul_pos ha hm))).and
      (eventually_ge_atTop (max (max R0 1) (‖x0‖ + δ)))).exists
    have hR1 : 1 ≤ R := le_trans (le_trans (le_max_right _ _) (le_max_left _ _)) hRbig
    have hRR0 : R0 ≤ R := le_trans (le_trans (le_max_left _ _) (le_max_left _ _)) hRbig
    have hRx : ‖x0‖ + δ ≤ R := le_trans (le_max_right _ _) hRbig
    have hR : 0 < R := by linarith
    obtain ⟨η, hη, hη01, hη1, hη0, hηb, hηin, hηout⟩ := hcut R hR
    have hηd : Differentiable ℝ η := hη.differentiable (by norm_num)
    have hηc : Continuous (fderiv ℝ η) := hη.continuous_fderiv (by norm_num)
    have hηs : HasCompactSupport η := HasCompactSupport.intro (isCompact_closedBall 0 (2 * R))
      fun x hx => hη0 x (by rw [mem_closedBall_zero_iff] at hx; exact not_le.1 hx)
    have hηfs : HasCompactSupport (fderiv ℝ η) := hηs.fderiv (𝕜 := ℝ)
    set φ : E3 → ℝ := fun x => η x * w x
    have hφ : ContDiff ℝ 1 φ := hη.mul hw
    have hφs : HasCompactSupport φ := hηs.mul_right
    have hφc : Continuous (fderiv ℝ φ) := hφ.continuous_fderiv (by norm_num)
    have hφfs : HasCompactSupport (fderiv ℝ φ) := hφs.fderiv (𝕜 := ℝ)
    have i1 := integrable_clm hφc (hAc.comp hc1) hφfs
    have i2 := integrable_clm hφc (hAc.comp hc2) hφfs
    have e0 : ∫ x, fderiv ℝ φ x (D x) = 0 := by
      have e : (fun x => fderiv ℝ φ x (D x)) =
          fun x => fderiv ℝ φ x (A (fderiv ℝ u1 x)) - fderiv ℝ φ x (A (fderiv ℝ u2 x)) := by
        funext x; simp only [D, map_sub]
      have hs := integral_sub i1 i2
      simp only [Function.comp_apply] at hs
      rw [e, hs, h1.2 φ hφ hφs, h2.2 φ hφ hφs, sub_self]
    have hsplit : ∀ x, fderiv ℝ φ x (D x) = η x * F x + w x * fderiv ℝ η x (D x) := fun x => by
      rw [show φ = η * w from rfl, fderiv_mul (hηd x) (hwd x), hfw]
      simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply, smul_eq_mul, F]
    have iA : Integrable fun x => η x * F x :=
      (hη.continuous.mul hFc).integrable_of_hasCompactSupport hηs.mul_right
    have iB : Integrable fun x => w x * fderiv ℝ η x (D x) :=
      (hw.continuous.mul (hηc.clm_apply hDc)).integrable_of_hasCompactSupport
        (HasCompactSupport.mul_left (f := w) (hηfs.mono fun x hx => by
          rw [Function.mem_support] at hx ⊢; intro h; exact hx (by rw [h]; rfl)))
    have hsum : ∫ x, η x * F x = -∫ x, w x * fderiv ℝ η x (D x) := by
      have := e0; simp_rw [hsplit] at this; rw [integral_add iA iB] at this; linarith
    -- lower bound
    have hlow : a * m ≤ ∫ x, η x * F x := by
      have hind : Integrable ((ball x0 δ).indicator fun _ : E3 => a) :=
        (integrable_indicator_iff measurableSet_ball).2 (integrableOn_const measure_ball_lt_top.ne)
      have hle : (ball x0 δ).indicator (fun _ : E3 => a) ≤ fun x => η x * F x := fun x => by
        by_cases hx : x ∈ ball x0 δ
        · rw [indicator_of_mem hx]
          dsimp only
          have hxn : ‖x‖ ≤ R := by
            have := norm_le_of_mem_closedBall (ball_subset_closedBall (show x ∈ ball x0 δ from hx))
            have h3 : ‖x‖ ≤ ‖x0‖ + ‖x - x0‖ := by
              calc ‖x‖ = ‖x0 + (x - x0)‖ := by rw [add_sub_cancel]
                _ ≤ ‖x0‖ + ‖x - x0‖ := norm_add_le _ _
            have h4 : ‖x - x0‖ < δ := by rw [← dist_eq_norm]; exact hx
            linarith
          rw [hη1 x hxn, one_mul]; exact le_of_lt (hball hx)
        · rw [indicator_of_notMem hx]; exact mul_nonneg (hη01 x).1 (hF0 x)
      have := integral_mono hind iA hle
      rwa [integral_indicator measurableSet_ball, setIntegral_const, smul_eq_mul, mul_comm] at this
    -- upper bound
    set B := C / R * (Kp * R ^ (-(2 + ε)))
    have hB0 : 0 ≤ B := by positivity
    have hup : ∫ x, |w x * fderiv ℝ η x (D x)| ≤ (volume : Measure E3).real (closedBall 0 (2 * R)) * B := by
      have hind : Integrable ((closedBall (0 : E3) (2 * R)).indicator fun _ : E3 => B) :=
        (integrable_indicator_iff measurableSet_closedBall).2 (integrableOn_const measure_closedBall_lt_top.ne)
      have hle : (fun x => |w x * fderiv ℝ η x (D x)|) ≤ (closedBall (0 : E3) (2 * R)).indicator fun _ => B :=
        fun x => by
        by_cases h0 : fderiv ℝ η x = 0
        · simp only [h0, ContinuousLinearMap.zero_apply, mul_zero, abs_zero]
          exact indicator_nonneg (fun _ _ => hB0) x
        have hxR : R ≤ ‖x‖ := by by_contra h; exact h0 (hηin x (not_le.1 h))
        have hx2 : ‖x‖ ≤ 2 * R := by by_contra h; exact h0 (hηout x (not_le.1 h))
        rw [indicator_of_mem (mem_closedBall_zero_iff.2 hx2)]
        dsimp only
        rw [abs_mul]
        have hL := (fderiv ℝ η x).le_opNorm (D x)
        rw [Real.norm_eq_abs] at hL
        have hpow : ‖x‖ ^ (-(2 + ε)) ≤ R ^ (-(2 + ε)) := rpow_le_rpow_of_nonpos hR hxR (by linarith)
        have hdx := hdec x (hRR0.trans hxR)
        have hK : K * ‖x‖ ^ (-(2 + ε)) ≤ Kp * R ^ (-(2 + ε)) :=
          (mul_le_mul_of_nonneg_right (le_max_left K 0) (rpow_nonneg (norm_nonneg _) _)).trans
            (mul_le_mul_of_nonneg_left hpow (le_max_right K 0))
        calc |w x| * |fderiv ℝ η x (D x)| ≤ |w x| * (‖fderiv ℝ η x‖ * ‖D x‖) :=
              mul_le_mul_of_nonneg_left hL (abs_nonneg _)
          _ = ‖fderiv ℝ η x‖ * (|w x| * ‖D x‖) := by ring
          _ ≤ C / R * (Kp * R ^ (-(2 + ε))) :=
              mul_le_mul (hηb x) (hdx.trans hK) (by positivity) (by positivity)
      have := integral_mono iB.abs hind hle
      rwa [integral_indicator measurableSet_closedBall, setIntegral_const, smul_eq_mul] at this
    have hvol : (volume : Measure E3).real (closedBall 0 (2 * R)) = (2 * R) ^ 3 * vB := by
      rw [measureReal_def, Measure.addHaar_closedBall volume 0 (by positivity), finrank_euclideanSpace_fin,
        ENNReal.toReal_mul, ENNReal.toReal_ofReal (by positivity)]
      rfl
    have hpw : R ^ (-(2 + ε)) = R ^ (-ε) / R ^ 2 := by
      rw [show -(2 + ε) = -ε + -2 by ring, rpow_add hR, rpow_neg hR.le 2, rpow_two]; ring
    have hfin : (2 * R) ^ 3 * vB * B = 8 * C * Kp * vB * R ^ (-ε) := by
      simp only [B]; rw [hpw]; field_simp; ring
    have habs : -∫ x, w x * fderiv ℝ η x (D x) ≤ ∫ x, |w x * fderiv ℝ η x (D x)| :=
      (neg_le_abs _).trans (abs_integral_le_integral_abs)
    rw [hvol, hfin] at hup
    linarith
  have hgrad : ∀ x, fderiv ℝ w x = 0 := fun x => by
    rw [hfw, hstrict _ _ (hFz x), sub_self]
  have hconst : ∀ x, w x = w 0 := fun x => is_const_of_fderiv_eq_zero hwd hgrad x 0
  have hw0 : w 0 = 0 := by
    have : Tendsto (fun _ : E3 => w 0) (cocompact E3) (𝓝 0) := by
      refine hlim.congr fun x => ?_; exact hconst x
    exact tendsto_nhds_unique tendsto_const_nhds this
  funext x
  have := hconst x
  rw [hw0] at this
  exact sub_eq_zero.1 this

/-! ## U3: form B -/

theorem gB_inj {a0 : ℝ} (ha : 0 < a0) {p q : E3} (h : SOB1.gB a0 p = SOB1.gB a0 q) : p = q := by
  have hmu : ∀ s : ℝ, 0 ≤ s → DRV1.muB (s / a0) * s = s ^ 2 / (a0 + s) := fun s hs => by
    unfold DRV1.muB; field_simp
  have hn : DRV1.muB (‖p‖ / a0) * ‖p‖ = DRV1.muB (‖q‖ / a0) * ‖q‖ := by
    have := congrArg norm h
    simp only [SOB1.gB, norm_smul, Real.norm_eq_abs,
      abs_of_nonneg (SOB1.muB_nonneg' (div_nonneg (norm_nonneg p) ha.le)),
      abs_of_nonneg (SOB1.muB_nonneg' (div_nonneg (norm_nonneg q) ha.le))] at this
    exact this
  rw [hmu _ (norm_nonneg p), hmu _ (norm_nonneg q)] at hn
  have hp := norm_nonneg p
  have hq := norm_nonneg q
  have key : ‖p‖ = ‖q‖ := by
    rw [div_eq_div_iff (by positivity) (by positivity)] at hn
    by_contra hne
    rcases lt_or_gt_of_ne hne with hlt | hlt
    · have h3 : 0 < a0 * (‖p‖ + ‖q‖) + ‖p‖ * ‖q‖ := by nlinarith [mul_nonneg hp hq]
      nlinarith [mul_pos (sub_pos.2 hlt) h3]
    · have h3 : 0 < a0 * (‖p‖ + ‖q‖) + ‖p‖ * ‖q‖ := by nlinarith [mul_nonneg hp hq]
      nlinarith [mul_pos (sub_pos.2 hlt) h3]
  by_cases h0 : ‖p‖ = 0
  · have hq0 : ‖q‖ = 0 := by rw [← key]; exact h0
    rw [norm_eq_zero.1 h0, norm_eq_zero.1 hq0]
  · have hpos : 0 < DRV1.muB (‖p‖ / a0) := by
      unfold DRV1.muB; have : 0 < ‖p‖ / a0 := div_pos (lt_of_le_of_ne hp (Ne.symm h0)) ha; positivity
    simp only [SOB1.gB, ← key] at h
    exact smul_right_injective E3 hpos.ne' h

/-- form B's flux on covectors, through the Riesz map: AB p = K.Df (grad) -/
noncomputable def AB {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) (p : D3) : E3 :=
  (Box.formBCoef hG ha).Df ((InnerProductSpace.toDual ℝ E3).symm p)

theorem AB_pair {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) (p q : D3) :
    (p - q) (AB hG ha p - AB hG ha q) =
      inner ℝ ((Box.formBCoef hG ha).Df ((InnerProductSpace.toDual ℝ E3).symm p) -
        (Box.formBCoef hG ha).Df ((InnerProductSpace.toDual ℝ E3).symm q))
        ((InnerProductSpace.toDual ℝ E3).symm p - (InnerProductSpace.toDual ℝ E3).symm q) := by
  rw [real_inner_comm, ← map_sub, InnerProductSpace.toDual_symm_apply]; rfl

/-- U3 -/
theorem formB_unique_R3 {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0)
    {ρ u1 u2 : E3 → ℝ} (h1 : WeakSol (AB hG ha) ρ u1) (h2 : WeakSol (AB hG ha) ρ u2)
    (hlim : Tendsto (fun x => u1 x - u2 x) (cocompact E3) (𝓝 0))
    {K R0 ε : ℝ} (hε : 0 < ε)
    (hdec : ∀ x : E3, R0 ≤ ‖x‖ →
      |u1 x - u2 x| * ‖AB hG ha (fderiv ℝ u1 x) - AB hG ha (fderiv ℝ u2 x)‖ ≤ K * ‖x‖ ^ (-(2 + ε))) :
    u1 = u2 := by
  have hL : 0 < 1 / (4 * π * G) := by have := Real.pi_pos; positivity
  have hco := SOB1.formB_Df_coco (E := E3) hG ha
  have hAc : Continuous (AB hG ha) :=
    (Box.formBCoef hG ha).Df_continuous.comp (InnerProductSpace.toDual ℝ E3).symm.continuous
  refine unique_R3 hAc (fun p q => ?_) (fun p q hpq => ?_) h1 h2 hlim hε hdec
  · rw [AB_pair]
    have := hco ((InnerProductSpace.toDual ℝ E3).symm p) ((InnerProductSpace.toDual ℝ E3).symm q)
    nlinarith [sq_nonneg ‖(Box.formBCoef hG ha).Df ((InnerProductSpace.toDual ℝ E3).symm p) -
      (Box.formBCoef hG ha).Df ((InnerProductSpace.toDual ℝ E3).symm q)‖]
  · rw [AB_pair] at hpq
    have := hco ((InnerProductSpace.toDual ℝ E3).symm p) ((InnerProductSpace.toDual ℝ E3).symm q)
    rw [hpq, mul_zero] at this
    have hD := sub_eq_zero.1 (norm_eq_zero.1 (pow_eq_zero_iff (n := 2) (by norm_num) |>.1
      (le_antisymm this (sq_nonneg _))))
    have hκ : 0 < 2 * (Box.formBCoef hG ha).c / (Box.formBCoef hG ha).a0 ^ 2 := by
      simp only [Box.formBCoef]; have := Real.pi_pos; positivity
    rw [SOB1.Df_eq, SOB1.Df_eq] at hD
    have hg := smul_right_injective E3 hκ.ne' hD
    have := gB_inj ha (show SOB1.gB a0 _ = SOB1.gB a0 _ from hg)
    exact (InnerProductSpace.toDual ℝ E3).symm.injective this

/-! ## U4: existence as one Prop; uniqueness in the class -/

/-- the decay class against a reference potential (deep-MOND orders: |w| ~ 1/r, flux difference ~ 1/r^3) -/
def InClass (A : D3 → E3) (uref u : E3 → ℝ) : Prop :=
  ∃ K R0 : ℝ, 0 < R0 ∧ ∀ x : E3, R0 ≤ ‖x‖ →
    |u x - uref x| ≤ K / ‖x‖ ∧ ‖A (fderiv ℝ u x) - A (fderiv ℝ uref x)‖ ≤ K / ‖x‖ ^ 3

/-- U4: existence on R^3 in the class. A `Prop`, not an axiom; not proved, not a named classical theorem. -/
def ExistsR3 (A : D3 → E3) (ρ uref : E3 → ℝ) : Prop := ∃ u, WeakSol A ρ u ∧ InClass A uref u

theorem existsUnique_modulo {A : D3 → E3} (hAc : Continuous A)
    (hmono : ∀ p q : D3, 0 ≤ (p - q) (A p - A q))
    (hstrict : ∀ p q : D3, (p - q) (A p - A q) = 0 → p = q)
    {ρ uref : E3 → ℝ} (hex : ExistsR3 A ρ uref) :
    ∃! u, WeakSol A ρ u ∧ InClass A uref u := by
  obtain ⟨u, hu, hcu⟩ := hex
  refine ⟨u, ⟨hu, hcu⟩, fun v ⟨hv, hcv⟩ => ?_⟩
  obtain ⟨K1, R1, hR1, hb1⟩ := hcv
  obtain ⟨K2, R2, hR2, hb2⟩ := hcu
  set Kp := max (max K1 K2) 0
  set R0 := max R1 R2
  have hR0 : 0 < R0 := lt_max_of_lt_left hR1
  have hb : ∀ x : E3, R0 ≤ ‖x‖ → |v x - u x| ≤ 2 * Kp / ‖x‖ ∧
      ‖A (fderiv ℝ v x) - A (fderiv ℝ u x)‖ ≤ 2 * Kp / ‖x‖ ^ 3 := fun x hx => by
    have hxp : 0 < ‖x‖ := hR0.trans_le hx
    obtain ⟨a1, c1⟩ := hb1 x ((le_max_left _ _).trans hx)
    obtain ⟨a2, c2⟩ := hb2 x ((le_max_right _ _).trans hx)
    have k1 : K1 ≤ Kp := (le_max_left _ _).trans (le_max_left _ _)
    have k2 : K2 ≤ Kp := (le_max_right _ _).trans (le_max_left _ _)
    constructor
    · calc |v x - u x| = |(v x - uref x) - (u x - uref x)| := by ring_nf
        _ ≤ |v x - uref x| + |u x - uref x| := abs_sub _ _
        _ ≤ K1 / ‖x‖ + K2 / ‖x‖ := add_le_add a1 a2
        _ ≤ 2 * Kp / ‖x‖ := by
          rw [← add_div]; exact div_le_div_of_nonneg_right (by linarith) hxp.le
    · calc ‖A (fderiv ℝ v x) - A (fderiv ℝ u x)‖ =
            ‖(A (fderiv ℝ v x) - A (fderiv ℝ uref x)) - (A (fderiv ℝ u x) - A (fderiv ℝ uref x))‖ := by
            congr 1; abel
        _ ≤ _ := norm_sub_le _ _
        _ ≤ K1 / ‖x‖ ^ 3 + K2 / ‖x‖ ^ 3 := add_le_add c1 c2
        _ ≤ 2 * Kp / ‖x‖ ^ 3 := by
          rw [← add_div]; exact div_le_div_of_nonneg_right (by linarith) (by positivity)
  have hn := tendsto_norm_cocompact_atTop (E := E3)
  have hlim : Tendsto (fun x => v x - u x) (cocompact E3) (𝓝 0) := by
    refine squeeze_zero_norm' ?_ ((tendsto_const_nhds (x := 2 * Kp)).div_atTop hn)
    filter_upwards [hn.eventually_ge_atTop R0] with x hx
    rw [Real.norm_eq_abs]; exact (hb x hx).1
  refine unique_R3 hAc hmono hstrict hv hu hlim (K := 4 * Kp ^ 2) (R0 := R0) (ε := 2) two_pos fun x hx => ?_
  have hxp : 0 < ‖x‖ := hR0.trans_le hx
  obtain ⟨a, c⟩ := hb x hx
  have hr : ‖x‖ ^ (-(2 + 2 : ℝ)) = (‖x‖ ^ 4)⁻¹ := by
    rw [show (-(2 + 2 : ℝ)) = -((4 : ℕ) : ℝ) by norm_num, rpow_neg hxp.le, rpow_natCast]
  rw [hr]
  calc |v x - u x| * ‖A (fderiv ℝ v x) - A (fderiv ℝ u x)‖ ≤ (2 * Kp / ‖x‖) * (2 * Kp / ‖x‖ ^ 3) :=
        mul_le_mul a c (norm_nonneg _) (by positivity)
    _ = 4 * Kp ^ 2 * (‖x‖ ^ 4)⁻¹ := by field_simp; ring

/-! ## Witnesses: the M-lim and M-strict mutants are false statements -/

theorem weakSol_zero {u : E3 → ℝ} (hu : ContDiff ℝ 1 u) : WeakSol (fun _ => 0) 0 u :=
  ⟨hu, fun φ _ _ => by simp⟩

/-- without w -> 0 at infinity: u1 = 0 and u2 = 1 both solve (A = 0, rho = 0), with zero flux difference -/
theorem mlim_witness : WeakSol (fun _ => 0) 0 (fun _ : E3 => (0 : ℝ)) ∧ WeakSol (fun _ => 0) 0 (fun _ : E3 => (1 : ℝ)) ∧
    (fun _ : E3 => (0 : ℝ)) ≠ fun _ => 1 :=
  ⟨weakSol_zero contDiff_const, weakSol_zero contDiff_const, fun h => by simpa using congrFun h 0⟩

/-- without strict monotonicity: A = 0 is monotone; u1 = 0 and u2 = a bump both solve, w -> 0, flux difference 0 -/
theorem mstrict_witness : ∃ u2 : E3 → ℝ, WeakSol (fun _ => 0) 0 (fun _ => 0) ∧ WeakSol (fun _ => 0) 0 u2 ∧
    Tendsto (fun x => 0 - u2 x) (cocompact E3) (𝓝 0) ∧ (fun _ : E3 => (0 : ℝ)) ≠ u2 := by
  let b : ContDiffBump (0 : E3) := ⟨1, 2, one_pos, one_lt_two⟩
  refine ⟨b, weakSol_zero contDiff_const, weakSol_zero b.contDiff, ?_, fun h => ?_⟩
  · simpa using (b.hasCompactSupport.is_zero_at_infty).neg
  · have := congrFun h 0
    rw [b.one_of_mem_closedBall (by simp [b])] at this
    exact zero_ne_one this

end SOB1.R3U
