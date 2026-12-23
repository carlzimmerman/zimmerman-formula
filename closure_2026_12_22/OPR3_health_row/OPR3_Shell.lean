import S14bT_Close
import ShellChain
import Mathlib.Analysis.InnerProductSpace.Completion
import Mathlib.Analysis.Distribution.AEEqOfIntegralContDiff

/-!
# OPR3, added after the criteria were frozen: the record's shell domain is a genuine form domain

QW5 built W (closure of the smooth core on a < |x| < b, zero near |x| = b, free at |x| = a) with its isometric
gradient Gr and bounded inclusion J, and left open (its residual R1) that J is injective with dense range. Both are
proved here, and the record's chain `SPINE4.S14b.chain_of_dense_form_domain` is then instantiated on W.
-/

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal ComplexConjugate

noncomputable section

namespace OPR3.Shell

open QW5.S14bT

variable {a b : ℝ}

/-- core elements in W -/
def cor (u : SmoothShell b) : W a b := ((⟨gradFun (a := a) u, gradFun_mem u⟩ : GradImage a b) : W a b)

theorem cor_dense : DenseRange (cor (a := a) (b := b)) := by
  refine (denseRange_toW a b).mono ?_
  rintro _ ⟨⟨v, u, rfl⟩, rfl⟩
  exact ⟨u, rfl⟩

theorem Gr_cor (u : SmoothShell b) : Gr a b (cor u) = u.memLp_gradVec.toLp (gradVec u.1) := Gr_graphFun u

theorem J_cor (ha : 0 < a) (hab : a < b) (u : SmoothShell b) : Jinc ha hab (cor u) = u.memLp.toLp u.1 := by
  have h1 : Jinc ha hab (cor u) = funClass (a := a)
      (Classical.choose (⟨gradFun (a := a) u, gradFun_mem u⟩ : GradImage a b).2) := by
    rw [cor, Jinc_coe]; rfl
  rw [h1, funClass_congr ha hab (gradFun_choose (⟨gradFun (a := a) u, gradFun_mem u⟩ : GradImage a b))]
  rfl

theorem shell_open (a b : ℝ) : IsOpen (gradedShell a b) := isOpen_gradedShell a b

/-- a real test function supported in the open shell, as a core element -/
def tst (φ : X → ℝ) (h1 : ContDiff ℝ ∞ φ) (h3 : tsupport φ ⊆ gradedShell a b) : SmoothShell b :=
  ⟨fun x => (φ x : ℂ), Complex.ofRealCLM.contDiff.comp h1, by
    refine (closure_mono ?_).trans (h3.trans fun x hx => by simpa using hx.2)
    intro x hx h; exact hx (by simp [h])⟩

/-- the L^2 inclusion of the shell's form domain has dense range -/
theorem inclusion_dense (ha : 0 < a) (hab : a < b) : DenseRange (Jinc ha hab) := by
  have horth : (Jinc ha hab).rangeᗮ = ⊥ := by
    rw [Submodule.eq_bot_iff]
    intro g hg
    have hz : ∀ᵐ x ∂(volume : Measure X), x ∈ gradedShell a b → g x = 0 := by
      refine (shell_open a b).ae_eq_zero_of_integral_contDiff_smul_eq_zero ?_ fun φ h1 _ h3 => ?_
      · have : MemLp g 2 (volume.restrict (gradedShell a b)) := Lp.memLp g
        exact (locallyIntegrableOn_of_locallyIntegrable_restrict (this.locallyIntegrable (by norm_num)))
      · have h := (Submodule.mem_orthogonal _ _).1 hg (Jinc ha hab (cor (tst φ h1 h3))) ⟨_, rfl⟩
        rw [J_cor, L2.inner_def] at h
        have e : ∫ x, φ x • g x = ∫ x in gradedShell a b, φ x • g x := by
          refine (setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => ?_).symm
          rw [image_eq_zero_of_notMem_tsupport fun h => hx (h3 h), zero_smul]
        rw [e, ← h]
        refine integral_congr_ae ?_
        filter_upwards [(tst φ h1 h3).memLp.coeFn_toLp] with x hx
        rw [hx, RCLike.inner_apply]
        simp [tst, mul_comm]
    refine Lp.ext ?_
    have hz' : ∀ᵐ x ∂(volume.restrict (gradedShell a b)), g x = 0 :=
      (ae_restrict_iff' (gradedShell_measurable a b)).2 hz
    filter_upwards [hz', Lp.coeFn_zero ℂ 2 (shellMeasure a b)] with x h1 h2
    rw [h1, h2]; rfl
  have := Submodule.topologicalClosure_eq_top_iff.mpr horth
  rw [DenseRange, dense_iff_closure_eq]
  exact congrArg (fun S : Submodule ℂ (Lp ℂ 2 (shellMeasure a b)) => (S : Set (Lp ℂ 2 (shellMeasure a b)))) this

/-- integration by parts inside the open shell passes to all of W -/
theorem weak_grad (ha : 0 < a) (hab : a < b) {φ : X → ℝ} (h1 : ContDiff ℝ ∞ φ)
    (h3 : tsupport φ ⊆ gradedShell a b) (j : Fin 3) (v : W a b) :
    (∫ x in gradedShell a b, fderiv ℝ (tst φ h1 h3).1 x (EuclideanSpace.single j 1) * Jinc ha hab v x) +
      (∫ x in gradedShell a b, (tst φ h1 h3).1 x * Gr a b v x j) = 0 := by
  set t := tst φ h1 h3 with ht
  have tC : ContDiff ℝ 1 t.1 := t.contDiff.of_le (by simp)
  have tdc : Continuous fun x => fderiv ℝ t.1 x (EuclideanSpace.single j (1 : ℝ)) :=
    (tC.continuous_fderiv one_ne_zero).clm_apply continuous_const
  have tcs : HasCompactSupport t.1 := t.hasCompactSupport
  have tds : HasCompactSupport fun x => fderiv ℝ t.1 x (EuclideanSpace.single j (1 : ℝ)) :=
    (tcs.fderiv (𝕜 := ℝ)).comp_left (g := fun L : X →L[ℝ] ℂ => L (EuclideanSpace.single j 1)) rfl
  have m1 : MemLp (fun x => conj (fderiv ℝ t.1 x (EuclideanSpace.single j (1 : ℝ)))) 2 (shellMeasure a b) :=
    (Complex.continuous_conj.comp tdc).memLp_of_hasCompactSupport (tds.comp_left (g := conj) (by simp))
  have m2 : MemLp (fun x => (EuclideanSpace.single j (conj (t.1 x)) : EuclideanSpace ℂ (Fin 3))) 2
      (shellMeasure a b) := by
    refine Continuous.memLp_of_hasCompactSupport ?_
      (tcs.comp_left (g := fun z : ℂ => (EuclideanSpace.single j (conj z) : EuclideanSpace ℂ (Fin 3))) (by simp))
    refine (PiLp.continuous_toLp 2 _).comp (continuous_pi fun i => ?_)
    have hc : Continuous fun x => conj (t.1 x) := Complex.continuous_conj.comp tC.continuous
    by_cases h : i = j
    · subst h; simpa using hc
    · simpa [h] using continuous_const
  have p1 : ∀ v, inner ℂ (m1.toLp _) (Jinc ha hab v) =
      ∫ x in gradedShell a b, fderiv ℝ t.1 x (EuclideanSpace.single j 1) * Jinc ha hab v x := fun v => by
    rw [L2.inner_def]
    refine integral_congr_ae ?_
    filter_upwards [m1.coeFn_toLp] with x hx
    rw [hx, RCLike.inner_apply, Complex.conj_conj, mul_comm]
  have p2 : ∀ v, inner ℂ (m2.toLp _) (Gr a b v) = ∫ x in gradedShell a b, t.1 x * Gr a b v x j := fun v => by
    rw [L2.inner_def]
    refine integral_congr_ae ?_
    filter_upwards [m2.coeFn_toLp] with x hx
    rw [hx, EuclideanSpace.inner_single_left, Complex.conj_conj]
  rw [← p1, ← p2]
  refine cor_dense.induction_on (p := fun v => inner ℂ (m1.toLp _) (Jinc ha hab v) +
    inner ℂ (m2.toLp _) (Gr a b v) = 0) v ?_ fun u => ?_
  · exact isClosed_eq ((continuous_const.inner (Jinc ha hab).continuous).add
      (continuous_const.inner (Gr a b).continuous)) continuous_const
  · rw [p1, p2, J_cor, Gr_cor]
    have uC : ContDiff ℝ 1 u.1 := u.contDiff.of_le (by simp)
    have udc : Continuous fun x => fderiv ℝ u.1 x (EuclideanSpace.single j (1 : ℝ)) :=
      (uC.continuous_fderiv one_ne_zero).clm_apply continuous_const
    have tz : ∀ x, x ∉ gradedShell a b → t.1 x = 0 := fun x hx => by
      have : φ x = 0 := image_eq_zero_of_notMem_tsupport fun h => hx (h3 h)
      simp [ht, tst, this]
    have tsz : tsupport t.1 ⊆ gradedShell a b := by
      refine (closure_mono ?_).trans h3
      intro x hx h
      exact hx (by simp [ht, tst, h])
    have tdz : ∀ x, x ∉ gradedShell a b → fderiv ℝ t.1 x (EuclideanSpace.single j 1) = 0 := fun x hx => by
      rw [fderiv_of_notMem_tsupport ℝ fun h => hx (tsz h)]; rfl
    have e1 : ∫ x in gradedShell a b, fderiv ℝ t.1 x (EuclideanSpace.single j 1) * (u.memLp.toLp u.1 :
        Lp ℂ 2 (shellMeasure a b)) x = ∫ x, fderiv ℝ t.1 x (EuclideanSpace.single j 1) * u.1 x := by
      refine Eq.trans ?_ (setIntegral_eq_integral_of_forall_compl_eq_zero (s := gradedShell a b)
        fun x hx => by rw [tdz x hx, zero_mul])
      refine integral_congr_ae ?_
      filter_upwards [(u.memLp (a := a)).coeFn_toLp] with x hx
      rw [hx]
    have e2 : ∫ x in gradedShell a b, t.1 x * (u.memLp_gradVec.toLp (gradVec u.1) :
        Lp (EuclideanSpace ℂ (Fin 3)) 2 (shellMeasure a b)) x j =
        ∫ x, t.1 x * fderiv ℝ u.1 x (EuclideanSpace.single j 1) := by
      refine Eq.trans ?_ (setIntegral_eq_integral_of_forall_compl_eq_zero (s := gradedShell a b)
        fun x hx => by rw [tz x hx, zero_mul])
      refine integral_congr_ae ?_
      filter_upwards [(u.memLp_gradVec (a := a)).coeFn_toLp] with x hx
      rw [hx, gradVec_apply]
    rw [e1, e2, integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable
      ((tdc.mul uC.continuous).integrable_of_hasCompactSupport tds.mul_right)
      ((tC.continuous.mul udc).integrable_of_hasCompactSupport tcs.mul_right)
      ((tC.continuous.mul uC.continuous).integrable_of_hasCompactSupport tcs.mul_right)
      (fun x _ => tC.differentiable one_ne_zero x) (fun x _ => uC.differentiable one_ne_zero x)]
    exact add_neg_cancel _

/-- the L^2 inclusion of the shell's form domain is injective: W is a space of functions -/
theorem inclusion_injective (ha : 0 < a) (hab : a < b) : Function.Injective (Jinc ha hab) := by
  rw [injective_iff_map_eq_zero]
  intro v hv
  have hz : ∀ j, ∀ᵐ x ∂(volume : Measure X), x ∈ gradedShell a b → Gr a b v x j = 0 := by
    intro j
    refine (shell_open a b).ae_eq_zero_of_integral_contDiff_smul_eq_zero ?_ fun φ h1 _ h3 => ?_
    · have h0 : MemLp (fun x => (EuclideanSpace.proj j : EuclideanSpace ℂ (Fin 3) →L[ℂ] ℂ) (Gr a b v x)) 2
          (volume.restrict (gradedShell a b)) :=
        (EuclideanSpace.proj j : EuclideanSpace ℂ (Fin 3) →L[ℂ] ℂ).comp_memLp' (Lp.memLp (Gr a b v))
      exact locallyIntegrableOn_of_locallyIntegrable_restrict (h0.locallyIntegrable (by norm_num))
    · have h := weak_grad ha hab h1 h3 j v
      have e0 : ∫ x in gradedShell a b, fderiv ℝ (tst φ h1 h3).1 x (EuclideanSpace.single j 1) *
          Jinc ha hab v x = 0 := by
        rw [hv]
        refine (integral_congr_ae ?_).trans (integral_zero _ _)
        filter_upwards [Lp.coeFn_zero ℂ 2 (shellMeasure a b)] with x hx
        rw [hx]; simp
      rw [e0, zero_add] at h
      refine Eq.trans ?_ h
      refine (setIntegral_eq_integral_of_forall_compl_eq_zero (s := gradedShell a b) fun x hx => ?_).symm.trans ?_
      · rw [image_eq_zero_of_notMem_tsupport fun h => hx (h3 h), zero_smul]
      · exact integral_congr_ae (.of_forall fun x => by simp [tst])
  have hg : Gr a b v = 0 := by
    refine Lp.ext ?_
    have hz' : ∀ᵐ x ∂(volume.restrict (gradedShell a b)), ∀ j, Gr a b v x j = 0 :=
      ae_all_iff.2 fun j => (ae_restrict_iff' (gradedShell_measurable a b)).2 (hz j)
    filter_upwards [hz', Lp.coeFn_zero (EuclideanSpace ℂ (Fin 3)) 2 (shellMeasure a b)] with x h1 h2
    rw [h2]
    ext j; exact h1 j
  have := (Gr a b).norm_map v
  rw [hg, norm_zero] at this
  exact norm_eq_zero.1 this.symm

/-- the conclusion of the record's chain, word for word, for any form domain V: the variable-medium operator and the
constant-medium operator are self-adjoint, each is given by its weak form, and the inverse-order comparison holds -/
def ChainHolds {α F V : Type*} [MeasurableSpace α] {μ : Measure α} [NormedAddCommGroup F] [InnerProductSpace ℂ F]
    [CompleteSpace F] [NormedAddCommGroup V] [InnerProductSpace ℂ V] [CompleteSpace V] (D : V →ₗᵢ[ℂ] Lp F 2 μ)
    (J : V →L[ℂ] Lp ℂ 2 μ) (M : α → F →L[ℂ] F) (K c₀ : ℝ) (G : Lp ℂ 2 μ →L[ℂ] Lp ℂ 2 μ) : Prop :=
  ∃ T : (V →L[ℂ] V)ˣ,
    IsSelfAdjoint (SPINE4.S14b.operator J T) ∧ IsSelfAdjoint (SPINE4.S14b.operator J 1) ∧
    (∀ x f : Lp ℂ 2 μ, (x, f) ∈ (SPINE4.S14b.operator J T).graph ↔ ∃ u : V, J u = x ∧ ∀ v : V,
      (∫ y, inner ℂ (M y ((D u) y)) ((D v) y) ∂μ) = inner ℂ f (J v)) ∧
    (∀ x f : Lp ℂ 2 μ, (x, f) ∈ (SPINE4.S14b.operator J 1).graph ↔ ∃ u : V, J u = x ∧ ∀ v : V,
      (∫ y, inner ℂ ((D u) y) ((D v) y) ∂μ) = inner ℂ f (J v)) ∧
    G ≤ SPINE4.S14b.weakInverse J T - (K : ℂ) • SPINE4.S14b.weakInverse J 1 + G ∧
    (c₀ : ℂ) • (1 : Lp ℂ 2 μ →L[ℂ] Lp ℂ 2 μ) ≤
      SPINE4.S14b.weakInverse J T - (K : ℂ) • SPINE4.S14b.weakInverse J 1 + G

local instance wGroup (a b : ℝ) : NormedAddCommGroup (W a b) :=
  UniformSpace.Completion.instNormedAddCommGroup (GradImage a b)

local instance wInner (a b : ℝ) : InnerProductSpace ℂ (W a b) := UniformSpace.Completion.innerProductSpace

/-- THE RECORD'S CONTINUUM CHAIN ON THE ACTUAL SHELL DOMAIN: no hypothesis on the form domain is left -/
theorem shell_chain (ha : 0 < a) (hab : a < b)
    (M : X → EuclideanSpace ℂ (Fin 3) →L[ℂ] EuclideanSpace ℂ (Fin 3))
    (hm : AEStronglyMeasurable M (shellMeasure a b)) {C δ K c₀ : ℝ} (hC : ∀ᵐ x ∂(shellMeasure a b), ‖M x‖ ≤ C)
    (hδ : 0 < δ) (hK : 0 < K) (hlo : ∀ᵐ x ∂(shellMeasure a b), (δ : ℂ) • 1 ≤ M x)
    (hhi : ∀ᵐ x ∂(shellMeasure a b), M x ≤ ((K⁻¹ : ℝ) : ℂ) • 1)
    (G : Lp ℂ 2 (shellMeasure a b) →L[ℂ] Lp ℂ 2 (shellMeasure a b)) (hG : (c₀ : ℂ) • 1 ≤ G) :
    ChainHolds (V := W a b) (Gr a b) (Jinc ha hab) M K c₀ G :=
  SPINE4.S14b.chain_of_dense_form_domain (W := W a b) (Gr a b) (Jinc ha hab) (inclusion_injective ha hab)
    (inclusion_dense ha hab) M hm hC hδ hK hlo hhi G hG

end OPR3.Shell

#print axioms OPR3.Shell.inclusion_dense
#print axioms OPR3.Shell.inclusion_injective
#print axioms OPR3.Shell.shell_chain
