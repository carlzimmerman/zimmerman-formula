import LCC10_Second
import LCC3_Link
/-! The galaxy near x0 seen through the glass: a place and time ξ in the glass is the event `back x0 l ξ`; sums over space-time go over with l^5; the whole action there is `dn` and a sum of slopes. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (dir stiff carry calm side phase spread grad lap Glued Fine cube)

/-! ### the glass -/
noncomputable def back (x0 : Space) (l : ℝ) (ξ : Event) : Event := Fin.cons (l ^ 2 * ξ 0) fun i : Fin 3 => x0 i + l * ξ i.succ
lemma glass_back (x0 : Space) {l : ℝ} (hl : l ≠ 0) (ξ : Event) : glass x0 l (back x0 l ξ) = ξ := by
  funext c; refine Fin.cases ?_ (fun i => ?_) c
  · simp only [glass, back, Fin.cons_zero]; field_simp
  · simp only [glass, back, Fin.cons_succ]; field_simp; ring
lemma back_glass (x0 : Space) {l : ℝ} (hl : l ≠ 0) (e : Event) : back x0 l (glass x0 l e) = e := by
  funext c; refine Fin.cases ?_ (fun i => ?_) c
  · simp only [glass, back, Fin.cons_zero]; field_simp
  · simp only [glass, back, Fin.cons_succ]; field_simp; ring
lemma place_back (x0 : Space) (l : ℝ) (ξ : Event) : place (back x0 l ξ) = x0 + l • place ξ := by ext i; simp [place, back]
lemma place_cont : Continuous place := placeL.continuous
/-- slopes in full size -/
def zoom (l : ℝ) (c : Fin 4) : ℝ := if c = 0 then l ^ 2 else l
@[simp] lemma zoom0 (l : ℝ) : zoom l 0 = l ^ 2 := rfl
@[simp] lemma zooms (l : ℝ) (i : Fin 3) : zoom l i.succ = l := by simp [zoom, Fin.succ_ne_zero]
lemma zoom_pos {l : ℝ} (h : 0 < l) (c : Fin 4) : 0 < zoom l c := by unfold zoom; split_ifs <;> positivity
noncomputable def backL (l : ℝ) : Event →L[ℝ] Event := ContinuousLinearMap.pi fun c => zoom l c • (ContinuousLinearMap.proj c : Event →L[ℝ] ℝ)
lemma back_d (x0 : Space) (l : ℝ) (ξ : Event) : HasFDerivAt (back x0 l) (backL l) ξ := by
  refine hasFDerivAt_pi'' fun c => ?_
  have p := (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) c).hasFDerivAt (x := ξ)
  refine Fin.cases ?_ (fun i => ?_) c
  · have p := (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0).hasFDerivAt (x := ξ)
    exact (p.const_mul (l ^ 2)).congr_fderiv (by ext v; simp [backL])
  · have p := (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) i.succ).hasFDerivAt (x := ξ)
    exact ((p.const_mul l).const_add (x0 i)).congr_fderiv (by ext v; simp [backL])
lemma glass_d (x0 : Space) {l : ℝ} (hl : l ≠ 0) (e : Event) : HasFDerivAt (glass x0 l) (backL l⁻¹) e := by
  refine hasFDerivAt_pi'' fun c => ?_
  refine Fin.cases ?_ (fun i => ?_) c
  · have p := (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0).hasFDerivAt (x := e)
    refine ((p.const_mul (l⁻¹ ^ 2)).congr_fderiv (f' := (ContinuousLinearMap.proj 0 : Event →L[ℝ] ℝ).comp (backL l⁻¹)) (by ext v; simp [backL])).congr_of_eventuallyEq (Eventually.of_forall fun z => ?_)
    simp only [glass, Fin.cons_zero]; simp; field_simp
  · have p := (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) i.succ).hasFDerivAt (x := e)
    refine (((p.sub_const (x0 i)).const_mul l⁻¹).congr_fderiv (f' := (ContinuousLinearMap.proj i.succ : Event →L[ℝ] ℝ).comp (backL l⁻¹)) (by ext v; simp [backL])).congr_of_eventuallyEq (Eventually.of_forall fun z => ?_)
    simp only [glass, Fin.cons_succ]; simp; field_simp
lemma glass_cd (x0 : Space) (l : ℝ) : ContDiff ℝ ∞ (glass x0 l) := by
  refine contDiff_pi.2 fun c => ?_
  refine Fin.cases ?_ (fun i => ?_) c
  · simp only [glass, Fin.cons_zero]; fun_prop
  · simp only [glass, Fin.cons_succ]; fun_prop
lemma back_cont (x0 : Space) : Continuous fun q : ℝ × Event => back x0 q.1 q.2 := by
  refine continuous_pi fun c => ?_
  refine Fin.cases ?_ (fun i => ?_) c
  · simp only [back, Fin.cons_zero]; fun_prop
  · simp only [back, Fin.cons_succ]; fun_prop
lemma HasD_glass (x0 : Space) {l : ℝ} (hl : l ≠ 0) {F : Event → ℝ} {e : Event} (h : DifferentiableAt ℝ F (glass x0 l e)) (c : Fin 4) : HasD c (fun z => F (glass x0 l z)) ((zoom l c)⁻¹ * D c F (glass x0 l e)) e := by
  have k := h.hasFDerivAt.comp e (glass_d x0 hl e)
  refine ⟨k.differentiableAt, ?_⟩
  change fderiv ℝ (F ∘ glass x0 l) e (Pi.single c 1) = _
  rw [k.fderiv, ContinuousLinearMap.comp_apply]
  have : backL l⁻¹ (Pi.single c 1) = (zoom l c)⁻¹ • Pi.single c 1 := by
    funext d; by_cases hd : d = c
    · subst hd; simp only [backL, ContinuousLinearMap.coe_pi', FunLike.coe_smul, Pi.smul_apply, ContinuousLinearMap.proj_apply, Pi.single_eq_same, smul_eq_mul, zoom]; split_ifs <;> simp
    · simp [backL, hd]
  rw [this, map_smul]; rfl
/-- slopes in space of what does not change in time -/
noncomputable def ds (i : Fin 3) (f : Space → ℝ) (x : Space) : ℝ := fderiv ℝ f x (EuclideanSpace.single i 1)
/-- nothing in time, f in space -/
def cz (f : Fin 3 → ℝ) : Fin 4 → ℝ := Fin.cons 0 f
lemma HasD_place {f : Space → ℝ} {e : Event} (h : DifferentiableAt ℝ f (place e)) (c : Fin 4) : HasD c (fun z => f (place z)) (cz (fun i => ds i f (place e)) c) e := by
  refine Fin.cases ?_ (fun i => ?_) c
  · exact ⟨h.hasFDerivAt.comp e placeL.hasFDerivAt |>.differentiableAt, D0_place f e⟩
  · refine ⟨h.hasFDerivAt.comp e placeL.hasFDerivAt |>.differentiableAt, ?_⟩
    have l : HasFDerivAt (fun z => f (place z)) ((fderiv ℝ f (place e)).comp placeL) e := h.hasFDerivAt.comp e placeL.hasFDerivAt
    have : place (Pi.single i.succ 1) = EuclideanSpace.single i 1 := by ext j; simp [place, Pi.single_apply]
    unfold D; rw [l.fderiv, ContinuousLinearMap.comp_apply, placeL_eq, this]; rfl

/-- sums over space-time, seen through the glass -/
lemma sum_back (x0 : Space) {l : ℝ} (hl : 0 < l) (f : Event → ℝ) : ∫ e, f e = l ^ 5 * ∫ ξ, f (back x0 l ξ) := by
  have dt : (backL l).det = l ^ 5 := by
    have : ((backL l : Event →L[ℝ] Event) : Event →ₗ[ℝ] Event) = Matrix.toLin' (Matrix.diagonal (zoom l)) := by
      ext v c; simp only [ContinuousLinearMap.coe_coe, backL, ContinuousLinearMap.coe_pi', LinearMap.comp_apply, LinearMap.single_apply, FunLike.coe_smul, Pi.smul_apply, ContinuousLinearMap.proj_apply, smul_eq_mul, Matrix.toLin'_apply, Matrix.mulVec_diagonal]
    rw [ContinuousLinearMap.det, this, LinearMap.det_toLin', Matrix.det_diagonal, Fin.prod_univ_succ]; simp; ring
  have im : back x0 l '' univ = univ := by rw [image_univ]; exact range_eq_univ.2 fun e => ⟨_, back_glass x0 hl.ne' e⟩
  have inj : InjOn (back x0 l) univ := fun a _ b _ h => by rw [← glass_back x0 hl.ne' a, h, glass_back x0 hl.ne']
  have k := integral_image_eq_integral_abs_det_fderiv_smul volume MeasurableSet.univ (fun ξ _ => (back_d x0 l ξ).hasFDerivWithinAt) inj f
  rw [im] at k
  simp only [Measure.restrict_univ, dt, abs_of_pos (pow_pos hl 5), smul_eq_mul] at k
  rw [k, integral_const_mul]
end LCC10
