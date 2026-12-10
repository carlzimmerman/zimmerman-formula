import SOB1.Witness
import Mathlib.Analysis.InnerProductSpace.LaxMilgram

/-!
# SOB1.Forms — S14b: the box / Dirichlet / real analogue of G8b's continuum hypotheses

G8b (DRV1/G8bChain, H2N5) assumes, on the graded SPHERICAL shell with a regular/Neumann inner face and a Dirichlet
outer face, over COMPLEX Hilbert spaces:
  H-W: W = H^1 form domain with inner product int grad.grad; J : W -> L^2 bounded (Poincare);
  H-R: the physical inverses are J T^-1 J*, J J* (representation / uniqueness of weak solutions);
  H-T: pointwise H >= K and |Y| < 1 integrate to 0 < delta <= T <= K^-1.
Proved here on a box with Dirichlet faces, real scalars:
* B-W `bw_bounded`, `spectral_gap`: ||U|| <= lambda_min^-1/2 and int |grad u|^2 >= lambda_min ||u||^2;
* B-T `bt_lower`, `bt_upper`, `bt_symm`: for a continuous symmetric matrix field Hinv(x) with
  delta |v|^2 <= <Hinv v, v> <= kappa |v|^2, the form q(a, b) = int <Hinv Grad a, Grad b> is <T a, b> for the bounded
  operator T = Grad* M Grad on H^1_0(Q), symmetric, with delta ||a||^2 <= <T a, a> <= kappa ||a||^2;
* B-R `br_existsUnique`: for every u in L^2(Q) exactly one v in H^1_0(Q) with q(v, w) = <u, U w> for all w
  (Lax-Milgram; Mathlib's `IsCoercive.continuousLinearEquivOfBilin`).
These are NOT G8b's H-W/H-R/H-T: the domain, the inner face's boundary condition and the scalar field differ.
-/

open MeasureTheory Real Set Filter

namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n)

/-- B-W: the embedding H^1_0(Q) -> L^2(Q) is bounded with norm <= lambda_min^-1/2 -/
theorem bw_bounded (a : V n) : ‖B.U a‖ ≤ 1 / sqrt B.lmin * ‖B.Grad a‖ := by
  rw [B.U_norm, B.Grad_norm]
  exact diag_norm_le _ (by have := B.lmin_pos; positivity) B.W.m_bound a

/-- the spectral gap of the Dirichlet form: int |grad u|^2 >= lambda_min ||u||^2 -/
theorem spectral_gap (a : V n) : B.lmin * ‖B.U a‖ ^ 2 ≤ ‖B.Grad a‖ ^ 2 := by
  have h := B.poincare a
  have hl := B.lmin_pos
  rw [← div_eq_inv_mul, le_div_iff₀ hl] at h
  linarith

/-- a continuous symmetric matrix field with two-sided bounds (H^-1 of G8b) -/
structure HField (n : ℕ) where
  H : Pt n → (Vec n →L[ℝ] Vec n)
  cont : Continuous H
  δ : ℝ
  κ : ℝ
  δ_pos : 0 < δ
  Cb : ℝ
  opb : ∀ x, ‖H x‖ ≤ Cb
  lower : ∀ x v, δ * ‖v‖ ^ 2 ≤ inner ℝ (H x v) v
  upper : ∀ x v, inner ℝ (H x v) v ≤ κ * ‖v‖ ^ 2
  symm : ∀ x u v, inner ℝ (H x u) v = inner ℝ u (H x v)

variable (Hf : HField n)

theorem HField.Cb_nonneg : 0 ≤ Hf.Cb := (norm_nonneg _).trans (Hf.opb 0)

theorem Happ_meas (y : B.Y) : AEStronglyMeasurable (fun x => Hf.H x (y x)) B.μ := by
  have hc : Continuous fun p : Pt n × Vec n => Hf.H p.1 p.2 :=
    (Hf.cont.comp continuous_fst).clm_apply continuous_snd
  exact hc.comp_aestronglyMeasurable (aestronglyMeasurable_id.prodMk (Lp.aestronglyMeasurable y))

theorem Happ_memLp (y : B.Y) : MemLp (fun x => Hf.H x (y x)) 2 B.μ :=
  MemLp.of_le_mul (Lp.memLp y) (B.Happ_meas Hf y)
    (Eventually.of_forall fun x => (ContinuousLinearMap.le_opNorm _ _).trans
      (mul_le_mul_of_nonneg_right (Hf.opb x) (norm_nonneg _)))

/-- the multiplication operator y |-> Hinv(x) y(x) on L^2(Q; R^d) -/
noncomputable def Mfun (y : B.Y) : B.Y := (B.Happ_memLp Hf y).toLp _

theorem Mfun_ae (y : B.Y) : B.Mfun Hf y =ᵐ[B.μ] fun x => Hf.H x (y x) := MemLp.coeFn_toLp _

noncomputable def Mop : B.Y →L[ℝ] B.Y :=
  LinearMap.mkContinuous
    { toFun := B.Mfun Hf
      map_add' := fun y z => by
        refine Lp.ext_iff.2 ?_
        filter_upwards [B.Mfun_ae Hf (y + z), B.Mfun_ae Hf y, B.Mfun_ae Hf z, Lp.coeFn_add y z,
          Lp.coeFn_add (B.Mfun Hf y) (B.Mfun Hf z)] with x h1 h2 h3 h4 h5
        rw [h1, h5, Pi.add_apply, h2, h3, h4, Pi.add_apply, map_add]
      map_smul' := fun c y => by
        refine Lp.ext_iff.2 ?_
        filter_upwards [B.Mfun_ae Hf (c • y), B.Mfun_ae Hf y, Lp.coeFn_smul c y,
          Lp.coeFn_smul c (B.Mfun Hf y)] with x h1 h2 h3 h4
        rw [h1, RingHom.id_apply, h4, Pi.smul_apply, h2, h3, Pi.smul_apply, map_smul] }
    Hf.Cb (fun y => Lp.norm_le_mul_norm_of_ae_le_mul (by
      filter_upwards [B.Mfun_ae Hf y] with x hx
      show ‖(B.Mfun Hf y) x‖ ≤ _
      rw [hx]
      exact (ContinuousLinearMap.le_opNorm _ _).trans
        (mul_le_mul_of_nonneg_right (Hf.opb x) (norm_nonneg _))))

theorem Mop_inner (y z : B.Y) : inner ℝ (B.Mop Hf y) z = ∫ x, inner ℝ (Hf.H x (y x)) (z x) ∂B.μ := by
  rw [L2.inner_def]
  refine integral_congr_ae ?_
  filter_upwards [B.Mfun_ae Hf y] with x hx
  show inner ℝ ((B.Mfun Hf y) x) (z x) = _
  rw [hx]

theorem Mop_quad (y : B.Y) : Hf.δ * ‖y‖ ^ 2 ≤ inner ℝ (B.Mop Hf y) y ∧
    inner ℝ (B.Mop Hf y) y ≤ Hf.κ * ‖y‖ ^ 2 := by
  rw [B.Mop_inner, B.norm_sq_eq_integral]
  have hint : Integrable (fun x => inner ℝ (Hf.H x (y x)) (y x)) B.μ := by
    refine (L2.integrable_inner (𝕜 := ℝ) (B.Mop Hf y) y).congr ?_
    filter_upwards [B.Mfun_ae Hf y] with x hx
    show inner ℝ ((B.Mfun Hf y) x) (y x) = _
    rw [hx]
  constructor
  · rw [← integral_const_mul]
    exact integral_mono ((B.integrable_normsq y).const_mul _) hint fun x => Hf.lower x (y x)
  · rw [← integral_const_mul]
    exact integral_mono hint ((B.integrable_normsq y).const_mul _) fun x => Hf.upper x (y x)

/-- T = Grad* M Grad on H^1_0(Q): <T a, b> = int <Hinv Grad a, Grad b> -/
noncomputable def Top : V n →L[ℝ] V n :=
  (ContinuousLinearMap.adjoint B.Grad).comp ((B.Mop Hf).comp B.Grad)

theorem Top_inner (a b : V n) :
    inner ℝ (B.Top Hf a) b = ∫ x, inner ℝ (Hf.H x ((B.Grad a) x)) ((B.Grad b) x) ∂B.μ := by
  unfold Top
  rw [ContinuousLinearMap.comp_apply, ContinuousLinearMap.adjoint_inner_left]
  exact B.Mop_inner Hf _ _

/-- B-T (lower): <T a, a> >= delta ||a||^2 -/
theorem bt_lower (a : V n) : Hf.δ * ‖a‖ ^ 2 ≤ inner ℝ (B.Top Hf a) a := by
  have h := (B.Mop_quad Hf (B.Grad a)).1
  rw [B.Grad_norm] at h
  unfold Top
  rw [ContinuousLinearMap.comp_apply, ContinuousLinearMap.adjoint_inner_left]
  exact h

/-- B-T (upper): <T a, a> <= kappa ||a||^2 (pointwise Hinv <= K^-1 integrates to T <= K^-1) -/
theorem bt_upper (a : V n) : inner ℝ (B.Top Hf a) a ≤ Hf.κ * ‖a‖ ^ 2 := by
  have h := (B.Mop_quad Hf (B.Grad a)).2
  rw [B.Grad_norm] at h
  unfold Top
  rw [ContinuousLinearMap.comp_apply, ContinuousLinearMap.adjoint_inner_left]
  exact h

/-- B-T (symmetry): T is symmetric -/
theorem bt_symm (a b : V n) : inner ℝ (B.Top Hf a) b = inner ℝ a (B.Top Hf b) := by
  rw [B.Top_inner, real_inner_comm, B.Top_inner]
  refine integral_congr_ae (Eventually.of_forall fun x => ?_)
  dsimp only
  rw [Hf.symm, real_inner_comm]

theorem Top_coercive : IsCoercive ((innerSL ℝ).comp (B.Top Hf)) := by
  refine ⟨Hf.δ, Hf.δ_pos, fun a => ?_⟩
  have := B.bt_lower Hf a
  simp only [ContinuousLinearMap.comp_apply, innerSL_apply_apply]
  nlinarith

/-- B-R: the weak problem q(v, w) = <u, U w> for all w has exactly one solution v in H^1_0(Q) -/
theorem br_existsUnique (u : B.L2Q) :
    ∃! v : V n, ∀ w, inner ℝ (B.Top Hf v) w = inner ℝ u (B.U w) := by
  set E := (B.Top_coercive Hf).continuousLinearEquivOfBilin
  set v := E.symm (B.rvec u)
  refine ⟨v, fun w => ?_, fun v' hv' => ?_⟩
  · have h := (B.Top_coercive Hf).continuousLinearEquivOfBilin_apply v w
    simp only [ContinuousLinearMap.comp_apply, innerSL_apply_apply] at h
    rw [← h, ← B.rvec_inner]
    simp [v, E]
  · have hv : ∀ w, inner ℝ (B.Top Hf v) w = inner ℝ u (B.U w) := by
      intro w
      have h := (B.Top_coercive Hf).continuousLinearEquivOfBilin_apply v w
      simp only [ContinuousLinearMap.comp_apply, innerSL_apply_apply] at h
      rw [← h, ← B.rvec_inner]
      simp [v, E]
    have hd : inner ℝ (B.Top Hf (v' - v)) (v' - v) = 0 := by
      rw [map_sub, inner_sub_left, hv', hv, sub_self]
    have := B.bt_lower Hf (v' - v)
    rw [hd] at this
    have hδ := Hf.δ_pos
    have h0 : ‖v' - v‖ ^ 2 ≤ 0 := by nlinarith [sq_nonneg ‖v' - v‖]
    have : ‖v' - v‖ = 0 := by nlinarith [norm_nonneg (v' - v)]
    exact sub_eq_zero.1 (norm_eq_zero.1 this)

end Box

end SOB1
