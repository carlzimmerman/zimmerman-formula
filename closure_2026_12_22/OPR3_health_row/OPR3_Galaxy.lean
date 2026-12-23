import OPR3_Medium
import ELV1.Galaxy5
import Mathlib.Analysis.Calculus.BumpFunction.FiniteDimension

/-!
# OPR3, parts B4, B5, W: the galaxy medium of the record, its centre included

`ELV1.D3.galG` is form B linearised about grad Phi_0 = k x/(R0^2 + r^2). It vanishes at the centre and is only known
to be continuous there. Nothing more is used.
-/

open Set Filter Topology MeasureTheory
open scoped InnerProduct ContDiff ComplexOrder MatrixOrder Matrix.Norms.L2Operator ENNReal ComplexConjugate

noncomputable section

namespace OPR3

namespace Medium

variable (m : Medium)

section Injective

variable {m} {Z : Set X3} (hG : ∀ i j, ContinuousOn (m.G i j) Zᶜ)
  (hpos : ∀ x ∈ Zᶜ, ∀ v : Fin 3 → ℝ, v ≠ 0 → 0 < ∑ i, ∑ j, m.G i j x * v i * v j)

include hG in
theorem root_cont : ContinuousOn m.root Zᶜ := by
  have h1 : ContinuousOn m.mat Zᶜ :=
    continuousOn_pi.2 fun i => continuousOn_pi.2 fun j => Complex.continuous_ofReal.comp_continuousOn (hG i j)
  exact CFC.continuousOn_sqrt.comp h1 fun x _ => m.mat_nonneg x

include hpos in
theorem root_det {x : X3} (hx : x ∈ Zᶜ) : (m.root x).det ≠ 0 := by
  intro h
  obtain ⟨v, hv, h0⟩ := Matrix.exists_mulVec_eq_zero_iff.2 h
  have h1 : (m.mat x).mulVec v = 0 := by
    rw [← m.root_mul x, ← Matrix.mulVec_mulVec, h0, Matrix.mulVec_zero]
  have h2 := m.mat_quad x v
  rw [h1, dotProduct_zero] at h2
  have h3 : ∑ i, ∑ j, m.G i j x * (v i).re * (v j).re + ∑ i, ∑ j, m.G i j x * (v i).im * (v j).im = 0 := by
    exact_mod_cast h2.symm
  have a1 := m.G_nonneg x fun i => (v i).re
  have a2 := m.G_nonneg x fun i => (v i).im
  apply hv
  have b1 : (fun i => (v i).re) = 0 := by
    by_contra hne; have := hpos x hx _ hne; linarith
  have b2 : (fun i => (v i).im) = 0 := by
    by_contra hne; have := hpos x hx _ hne; linarith
  funext i
  exact Complex.ext (congrFun b1 i) (congrFun b2 i)

include hG hpos in
theorem inv_cont (i l : Fin 3) : ContinuousOn (fun x => (m.root x)⁻¹ i l) Zᶜ := by
  have h1 := root_cont hG
  have h2 : ContinuousOn (fun x => (m.root x).det⁻¹ * (m.root x).adjugate i l) Zᶜ :=
    ((Continuous.matrix_det continuous_id).comp_continuousOn h1 |>.inv₀ fun x hx => root_det hpos hx).mul
      (((Continuous.matrix_adjugate continuous_id).matrix_elem i l).comp_continuousOn h1)
  refine h2.congr fun x _ => ?_
  rw [Matrix.inv_def, Ring.inverse_eq_inv']; rfl

include hG hpos in
/-- the test identity behind closability: for f smooth and phi supported off Z,
int d_i phi f + int phi (sqrt(G)^{-1} (sqrt(G) grad f))_i = 0, carried to the whole form domain -/
theorem test_identity (hZ : IsClosed Z) {φ : X3 → ℝ} (h1 : ContDiff ℝ ∞ φ) (h2 : HasCompactSupport φ)
    (h3 : tsupport φ ⊆ Zᶜ) (i : Fin 3) (u : m.FormDom) (hu : m.J u = 0) :
    ∫ x, φ x • ∑ l, (m.root x)⁻¹ i l * m.grad u x l = 0 := by
  have hφ : (fun x => (φ x : ℂ)) ∈ Core :=
    ⟨Complex.ofRealCLM.contDiff.comp h1, h2.comp_left (g := fun r : ℝ => (r : ℂ)) (by simp)⟩
  set φc : X3 → ℂ := fun x => (φ x : ℂ) with hφc
  -- the two test vectors
  set a : X3 → C3 := fun x => WithLp.toLp 2 fun l => conj ((φ x : ℂ) * (m.root x)⁻¹ i l) with ha
  have ha0 : ∀ x, x ∉ tsupport φ → a x = 0 := fun x hx => by
    ext l; simp [ha, image_eq_zero_of_notMem_tsupport hx]
  have hasupp : tsupport a ⊆ tsupport φ :=
    closure_minimal (fun x hx => by by_contra h; exact hx (ha0 x h)) (isClosed_tsupport φ)
  have hac : Continuous a := by
    refine ContinuousOn.continuous_of_tsupport_subset ?_ hZ.isOpen_compl (hasupp.trans h3)
    refine (PiLp.continuous_toLp 2 _).comp_continuousOn (continuousOn_pi.2 fun l => ?_)
    exact Complex.continuous_conj.comp_continuousOn
      ((Complex.continuous_ofReal.comp h1.continuous).continuousOn.mul (inv_cont hG hpos i l))
  have hacs : HasCompactSupport a := h2.of_isClosed_subset (isClosed_tsupport a) hasupp
  have haL : MemLp a 2 (volume : Measure X3) := hac.memLp_of_hasCompactSupport hacs
  set b : X3 → ℂ := fun x => ((m.K x)⁻¹ : ℝ) * conj (par φc i x) with hb
  obtain ⟨R, hR⟩ := (par_supp hφ i).isCompact.isBounded.subset_closedBall (0 : X3)
  obtain ⟨D, hD⟩ := (par_supp hφ i).exists_bound_of_continuous (par_cont hφ i)
  have hbL : MemLp b 2 m.vol := by
    refine bounded_memLp (R := R) (C := m.k0⁻¹ * D) ?_ (fun x hx => ?_) fun x _ => ?_
    · exact (Complex.measurable_ofReal.comp m.K_meas.inv).mul
        (Complex.continuous_conj.measurable.comp (par_cont hφ i).measurable)
    · have : x ∉ tsupport (par φc i) := fun h => by have := hR h; simp at this; linarith
      simp [hb, image_eq_zero_of_notMem_tsupport this]
    · rw [hb, norm_mul, RCLike.norm_conj, Complex.norm_real, Real.norm_eq_abs, abs_inv, abs_of_pos (m.K_pos x)]
      exact mul_le_mul (inv_anti₀ m.k0_pos (m.K_lower x)) (hD x) (norm_nonneg _) (inv_nonneg.2 m.k0_pos.le)
  have all : ∀ v : m.FormDom, inner ℂ (hbL.toLp b) (m.J v) + inner ℂ (haL.toLp a) (m.grad v) = 0 := by
    intro v
    refine m.cl_dense.induction_on (p := fun v => inner ℂ (hbL.toLp b) (m.J v) + inner ℂ (haL.toLp a) (m.grad v) = 0)
      v ?_ fun f => ?_
    · exact isClosed_eq ((continuous_const.inner m.J.continuous).add (continuous_const.inner m.grad.continuous))
        continuous_const
    · have e1 : inner ℂ (hbL.toLp b) (m.J (m.cl f)) = ∫ x, par φc i x * f.1 x := by
        rw [L2.inner_def, J_cl, m.integral_vol]
        refine integral_congr_ae ?_
        filter_upwards [m.ac1.ae_le hbL.coeFn_toLp, m.ac1.ae_le (core_memLp (μ := m.vol) f.2).coeFn_toLp] with x k1 k2
        have hK : (m.K x : ℂ) ≠ 0 := by exact_mod_cast (m.K_pos x).ne'
        rw [k1, k2, RCLike.inner_apply, Complex.real_smul, hb]
        simp only [map_mul, Complex.conj_conj, Complex.conj_ofReal]
        push_cast
        field_simp
      have e2 : inner ℂ (haL.toLp a) (m.grad (m.cl f)) = ∫ x, φc x * par f.1 i x := by
        rw [L2.inner_def, grad_cl]
        refine integral_congr_ae ?_
        filter_upwards [haL.coeFn_toLp, (m.flux_memLp f.2).coeFn_toLp] with x k1 k2
        rw [k1, k2]
        by_cases hx : x ∈ tsupport φ
        · have hd := root_det hpos (h3 hx)
          have hinv : (m.root x)⁻¹ * m.root x = 1 := Matrix.nonsing_inv_mul _ (isUnit_iff_ne_zero.2 hd)
          have h5 : (m.root x)⁻¹.mulVec ((m.root x).mulVec fun j => par f.1 j x) = fun j => par f.1 j x := by
            rw [Matrix.mulVec_mulVec, hinv, Matrix.one_mulVec]
          have h6 := congrFun h5 i
          simp only [Matrix.mulVec, dotProduct] at h6
          rw [← h6]
          simp only [ha, flux, PiLp.inner_apply, RCLike.inner_apply, Complex.conj_conj, hφc, Finset.mul_sum]
          refine Finset.sum_congr rfl fun l _ => ?_
          rw [Finset.sum_mul]
          exact Finset.sum_congr rfl fun j _ => by ring
        · rw [ha0 x hx, inner_zero_left, hφc]
          simp [image_eq_zero_of_notMem_tsupport hx]
      rw [e1, e2]
      have cφ : Continuous φc := hφ.1.continuous
      have cf : Continuous f.1 := f.2.1.continuous
      have ibp := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (μ := (volume : Measure X3)) (f := φc)
        (g := f.1) (v := Pi.single i 1)
        (((par_cont hφ i).mul cf).integrable_of_hasCompactSupport (par_supp hφ i).mul_right)
        ((cφ.mul (par_cont f.2 i)).integrable_of_hasCompactSupport hφ.2.mul_right)
        ((cφ.mul cf).integrable_of_hasCompactSupport hφ.2.mul_right)
        (fun x _ => hφ.1.differentiable (by simp) x) (fun x _ => f.2.1.differentiable (by simp) x)
      change _ + ∫ x, φc x * fderiv ℝ f.1 x (Pi.single i 1) = 0
      rw [ibp]
      exact add_neg_cancel _
  have := all u
  rw [hu, inner_zero_right, zero_add, L2.inner_def] at this
  rw [← this]
  refine integral_congr_ae ?_
  filter_upwards [haL.coeFn_toLp] with x k1
  rw [k1]
  simp only [ha, PiLp.inner_apply, RCLike.inner_apply, Complex.conj_conj, Complex.real_smul, Finset.mul_sum]
  exact Finset.sum_congr rfl fun l _ => by ring

include hG hpos in
/-- B4: if G is continuous and positive definite off a closed null set, the form domain is a space of functions -/
theorem inclusion_injective (hZ : IsClosed Z) (hZ0 : volume Z = 0) : Function.Injective m.J := by
  rw [injective_iff_map_eq_zero]
  intro u hu
  have hL : ∀ l, LocallyIntegrableOn (fun x => m.grad u x l) Zᶜ (volume : Measure X3) := fun l => by
    have h1 : MemLp (fun x => (EuclideanSpace.proj l : C3 →L[ℂ] ℂ) (m.grad u x)) 2 (volume : Measure X3) :=
      (EuclideanSpace.proj l : C3 →L[ℂ] ℂ).comp_memLp' (Lp.memLp (m.grad u))
    exact (h1.locallyIntegrable (by norm_num)).locallyIntegrableOn _
  have hz : ∀ i, ∀ᵐ x ∂(volume : Measure X3), x ∈ Zᶜ → ∑ l, (m.root x)⁻¹ i l * m.grad u x l = 0 := by
    intro i
    refine hZ.isOpen_compl.ae_eq_zero_of_integral_contDiff_smul_eq_zero ?_ fun φ h1 h2 h3 =>
      test_identity hG hpos hZ h1 h2 h3 i u hu
    have h := fun l => (hL l).continuousOn_mul (inv_cont hG hpos i l) hZ.isOpen_compl.isLocallyClosed
    simp only [Fin.sum_univ_three]
    exact ((h 0).add (h 1)).add (h 2)
  have hg : m.grad u = 0 := by
    refine Lp.ext ?_
    have hzz : ∀ᵐ x ∂(volume : Measure X3), x ∉ Z := measure_eq_zero_iff_ae_notMem.1 hZ0
    filter_upwards [ae_all_iff.2 hz, hzz, Lp.coeFn_zero C3 2 (volume : Measure X3)] with x h1 h2 h3
    rw [h3]
    have hd := root_det hpos (x := x) h2
    have hinv : m.root x * (m.root x)⁻¹ = 1 := Matrix.mul_nonsing_inv _ (isUnit_iff_ne_zero.2 hd)
    have h4 : (m.root x)⁻¹.mulVec (fun l => m.grad u x l) = 0 := funext fun i => h1 i h2
    have h5 : (fun l => m.grad u x l) = 0 := by
      have := congrArg (m.root x).mulVec h4
      rwa [Matrix.mulVec_mulVec, hinv, Matrix.one_mulVec, Matrix.mulVec_zero] at this
    ext l
    exact congrFun h5 l
  have := m.norm_split u
  rw [hu, hg] at this
  simpa using this

end Injective

/-- EXISTENCE AND UNIQUENESS for every medium whose form domain is a space of functions -/
theorem wellposed (hi : Function.Injective m.J) (u0 : m.FormDom) (v0 : m.HK) :
    ∃! p : (ℝ → m.FormDom) × (ℝ → m.HK), m.WeakPDE p.1 p.2 ∧ p.1 0 = u0 ∧ p.2 0 = v0 := by
  obtain ⟨u, w, h, h1, h2⟩ := wave_exists m.J_le hi m.J_dense u0 v0
  refine ⟨(u, w), ⟨(m.weakPDE_iff u w).2 h, h1, h2⟩, fun q hq => ?_⟩
  have := wave_unique m.J_le ((m.weakPDE_iff q.1 q.2).1 hq.1) h (hq.2.1.trans h1.symm) (hq.2.2.trans h2.symm)
  exact Prod.ext this.1 this.2

end Medium

/-! ## the record's galaxy -/

open ELV1.D3

theorem galG_symm {a0 k R0 : ℝ} (ha : 0 < a0) (i j : Fin 3) (x : X3) : galG a0 k R0 i j x = galG a0 k R0 j i x := by
  unfold galG
  rcases eq_or_ne (vGal k R0 x) 0 with h | h
  · rw [h, (Jv_hasFDerivAt_zero ha).fderiv]; simp
  · rw [(Jv_hasFDerivAt ha h).fderiv]
    have hr : (0 : ℝ) < ‖vGal k R0 x‖ := norm_pos_iff.2 h
    have hD : ∀ ξ : Eu 2, fderiv ℝ (fun w : Eu 2 => ‖w‖) (vGal k R0 x) ξ = inner ℝ (vGal k R0 x) ξ / ‖vGal k R0 x‖ := by
      intro ξ
      have := fderiv_norm_apply h ξ
      field_simp; linarith
    simp only [add_apply, smul_apply, ContinuousLinearMap.smulRight_apply, ContinuousLinearMap.id_apply,
      inner_add_left, real_inner_smul_left, hD, smul_eq_mul]
    rw [real_inner_comm (EuclideanSpace.single i (1 : ℝ)) (EuclideanSpace.single j (1 : ℝ))]
    ring

theorem wGal_pos {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 < k) {x : X3} (hx : x ≠ 0) (hR0 : 0 < R0) :
    0 < wGal a0 k R0 x := by
  have h1 : 0 < sq3 x := by
    obtain ⟨i, hi⟩ := Function.ne_iff.1 hx
    exact Finset.sum_pos' (fun _ _ => sq_nonneg _) ⟨i, Finset.mem_univ i, by have : x i ≠ 0 := hi; positivity⟩
  have h2 : 0 < gGal k R0 x := by unfold gGal; have := Real.sqrt_pos.2 h1; positivity
  unfold wGal; positivity

/-- the record's galaxy with any mass weight between two positive constants -/
def galaxy {a0 k R0 k0 k1 : ℝ} (ha : 0 < a0) (hk : 0 < k) (hR0 : 0 < R0) (hk0 : 0 < k0) {K : X3 → ℝ}
    (hK : Measurable K) (hK0 : ∀ x, k0 ≤ K x) (hK1 : ∀ x, K x ≤ k1) : Medium where
  K := K
  G := galG a0 k R0
  k0 := k0
  k1 := k1
  k0_pos := hk0
  K_meas := hK
  K_lower := hK0
  K_upper := hK1
  G_meas i j := (continuous_galG ha hR0 i j).measurable
  G_symm i j x := galG_symm ha i j x
  G_nonneg x v := by
    have hw : 0 ≤ wGal a0 k R0 x := by
      unfold wGal; have := gGal_nonneg (R0 := R0) hk.le x; positivity
    exact (mul_nonneg hw (Finset.sum_nonneg fun _ _ => sq_nonneg _)).trans (galG_lower ha hk.le hR0 x v)
  G_bdd R := by
    choose C hC using fun i j => (isCompact_closedBall (0 : X3) R).exists_bound_of_continuousOn
      (continuous_galG (k := k) ha hR0 i j).continuousOn
    refine ⟨∑ i, ∑ j, |C i j|, fun x hx i j => ?_⟩
    have h1 : |galG a0 k R0 i j x| ≤ |C i j| := (hC i j x (by simpa using hx)).trans (le_abs_self _)
    refine h1.trans ?_
    refine (Finset.single_le_sum (f := fun j => |C i j|) (fun _ _ => abs_nonneg _) (Finset.mem_univ j)).trans ?_
    exact Finset.single_le_sum (f := fun i => ∑ j, |C i j|)
      (fun _ _ => Finset.sum_nonneg fun _ _ => abs_nonneg _) (Finset.mem_univ i)

section

variable {a0 k R0 k0 k1 : ℝ} (ha : 0 < a0) (hk : 0 < k) (hR0 : 0 < R0) (hk0 : 0 < k0) {K : X3 → ℝ}
  (hK : Measurable K) (hK0 : ∀ x, k0 ≤ K x) (hK1 : ∀ x, K x ≤ k1)

/-- the galaxy's form domain is a space of functions; the only exceptional point is the centre -/
theorem galaxy_injective : Function.Injective (galaxy ha hk hR0 hk0 hK hK0 hK1).J := by
  refine Medium.inclusion_injective (Z := {0}) (fun i j => (continuous_galG ha hR0 i j).continuousOn)
    (fun x hx v hv => ?_) isClosed_singleton (measure_singleton _)
  have h1 : 0 < ∑ i, v i ^ 2 := by
    obtain ⟨i, hi⟩ := Function.ne_iff.1 hv
    exact Finset.sum_pos' (fun _ _ => sq_nonneg _) ⟨i, Finset.mem_univ i, by have : v i ≠ 0 := hi; positivity⟩
  exact (mul_pos (wGal_pos ha hk hx hR0) h1).trans_le (galG_lower ha hk.le hR0 x v)

/-- B5: HEALTH OF THE GALAXY ON ALL OF R^3, THE CENTRE INCLUDED -/
theorem galaxy_health :
    let m := galaxy ha hk hR0 hk0 hK hK0 hK1
    (∀ (u0 : m.FormDom) (v0 : m.HK),
      ∃! p : (ℝ → m.FormDom) × (ℝ → m.HK), m.WeakPDE p.1 p.2 ∧ p.1 0 = u0 ∧ p.2 0 = v0) ∧
    ∀ (u : ℝ → m.FormDom) (w : ℝ → m.HK), m.WeakPDE u w →
      (∀ t, 0 ≤ energy m.J u w t) ∧ (∀ s t, energy m.J u w s = energy m.J u w t) ∧
      (∀ t, ‖m.J (u t)‖ ≤ ‖m.J (u 0)‖ + Real.sqrt (2 * energy m.J u w 0) * |t|) ∧
      (∀ c lam : ℝ, 0 < c → 0 < lam → ¬ ∀ t : ℝ, 0 ≤ t → c * Real.exp (lam * t) ≤ ‖m.J (u t)‖) := by
  intro m
  refine ⟨m.wellposed (galaxy_injective ha hk hR0 hk0 hK hK0 hK1), fun u w h => ?_⟩
  obtain ⟨h1, h2, h3, h4, _⟩ := m.health h
  exact ⟨h1, h2, h3, h4⟩

/-- W: a galaxy wave whose data do not vanish at the centre, with positive energy at every time -/
theorem galaxy_witness :
    let m := galaxy ha hk hR0 hk0 hK hK0 hK1
    ∃ (f : Core) (u : ℝ → m.FormDom) (w : ℝ → m.HK), f.1 0 ≠ 0 ∧ m.WeakPDE u w ∧ u 0 = m.cl f ∧
      w 0 = m.J (m.cl f) ∧ (∀ t, 0 < energy m.J u w t) := by
  intro m
  let β : ContDiffBump (0 : X3) := ⟨1, 2, one_pos, one_lt_two⟩
  let f : Core := ⟨fun x => (β x : ℂ), Complex.ofRealCLM.contDiff.comp β.contDiff,
    β.hasCompactSupport.comp_left (g := fun r : ℝ => (r : ℂ)) (by simp)⟩
  have hf0 : f.1 0 ≠ 0 := by
    have : β 0 = 1 := β.one_of_mem_closedBall (by simp [β])
    simp [f, this]
  obtain ⟨p, ⟨h, h1, h2⟩, _⟩ := m.wellposed (galaxy_injective ha hk hR0 hk0 hK hK0 hK1) (m.cl f) (m.J (m.cl f))
  refine ⟨f, p.1, p.2, hf0, h, h1, h2, fun t => ?_⟩
  rw [(m.health h).2.1 t 0, m.energy_eq, h2]
  have hne : m.J (m.cl f) ≠ 0 := by
    intro h0
    have e1 : f.1 =ᵐ[m.vol] 0 := by
      have k1 := (Medium.core_memLp (μ := m.vol) f.2).coeFn_toLp
      rw [← m.J_cl, h0] at k1
      exact k1.symm.trans (Lp.coeFn_zero _ _ _)
    have e2 : f.1 =ᵐ[(volume : Measure X3)] fun _ => 0 := m.ac1.ae_le e1
    have e3 := (f.2.1.continuous.ae_eq_iff_eq volume continuous_const).1 e2
    exact hf0 (congrFun e3 0)
  have := norm_pos_iff.2 hne
  positivity

end

end OPR3

#print axioms OPR3.Medium.inclusion_injective
#print axioms OPR3.galaxy_injective
#print axioms OPR3.galaxy_health
#print axioms OPR3.galaxy_witness
