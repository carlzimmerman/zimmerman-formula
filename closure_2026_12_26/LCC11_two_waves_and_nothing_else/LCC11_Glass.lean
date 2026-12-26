import LCC11_Same
/-! The state near z seen through the glass of S2, and the action on record at one event, by clock's rate, drift, shape, helper, push and matter. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC11
open LCC1 LCC3
open LCC2 hiding one
open LCC4 (HasD D_near)
open LCC9 (spread dir stiff carry calm door grad lap Fine)
open LCC10

/-! ### the glass -/
/-- full size -/
def zoom (o f : ℝ) (c : Fin 4) : ℝ := if c = 0 then o ^ 2 * f else o * f
@[simp] lemma zoom0 (o f : ℝ) : zoom o f 0 = o ^ 2 * f := rfl
@[simp] lemma zooms (o f : ℝ) (i : Fin 3) : zoom o f i.succ = o * f := by simp [zoom, Fin.succ_ne_zero]
lemma zoom_pos {o f : ℝ} (ho : 0 < o) (hf : 0 < f) (c : Fin 4) : 0 < zoom o f c := by unfold zoom; split_ifs <;> positivity
noncomputable def back (z : Event) (o f : ℝ) (ξ : Event) : Event := fun c => z c + zoom o f c * ξ c
variable {z e ξ : Event} {o f : ℝ}
lemma glass_eq (z : Event) (o f : ℝ) (e : Event) : glass z o f e = fun c => (zoom o f c)⁻¹ * (e c - z c) := by
  funext c; refine Fin.cases ?_ (fun i => ?_) c
  · simp only [glass, Fin.cons_zero, zoom0]; exact div_eq_inv_mul _ _
  · simp only [glass, Fin.cons_succ, zooms]; exact div_eq_inv_mul _ _
section
variable (ho : 0 < o) (hf : 0 < f)
include ho hf
lemma glass_back (z ξ : Event) : glass z o f (back z o f ξ) = ξ := by
  rw [glass_eq]; funext c; simp only [back, add_sub_cancel_left]; rw [← mul_assoc, inv_mul_cancel₀ (zoom_pos ho hf c).ne', one_mul]
lemma back_glass (z e : Event) : back z o f (glass z o f e) = e := by
  rw [glass_eq]; funext c; simp only [back]; rw [← mul_assoc, mul_inv_cancel₀ (zoom_pos ho hf c).ne']; ring
end
noncomputable def diag (m : Fin 4 → ℝ) : Event →L[ℝ] Event := ContinuousLinearMap.pi fun c => m c • (ContinuousLinearMap.proj c : Event →L[ℝ] ℝ)
lemma diag_single (m : Fin 4 → ℝ) (c : Fin 4) : diag m (Pi.single c 1) = m c • Pi.single c 1 := by
  funext d; by_cases hd : d = c
  · subst hd; simp [diag]
  · simp [diag, hd]
lemma back_d (z : Event) (o f : ℝ) (ξ : Event) : HasFDerivAt (back z o f) (diag (zoom o f)) ξ := hasFDerivAt_pi'' fun c =>
  ((((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) c).hasFDerivAt (x := ξ)).const_mul (zoom o f c)).const_add (z c)).congr_fderiv (by ext v; simp [diag])
lemma glass_d (z : Event) (o f : ℝ) (e : Event) : HasFDerivAt (glass z o f) (diag fun c => (zoom o f c)⁻¹) e := by
  rw [show glass z o f = fun e c => (zoom o f c)⁻¹ * (e c - z c) from funext fun e => glass_eq z o f e]
  exact hasFDerivAt_pi'' fun c => ((((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) c).hasFDerivAt (x := e)).sub_const (z c)).const_mul (zoom o f c)⁻¹).congr_fderiv (by ext v; simp [diag])
lemma glass_cd (z : Event) (o f : ℝ) : ContDiff ℝ ∞ (glass z o f) := by
  rw [show glass z o f = fun e c => (zoom o f c)⁻¹ * (e c - z c) from funext fun e => glass_eq z o f e]; fun_prop
lemma zoom_cont (c : Fin 4) : Continuous fun q : ℝ × ℝ => zoom q.1 q.2 c := by unfold zoom; split_ifs <;> fun_prop
lemma back_cont (z : Event) : Continuous fun q : (ℝ × ℝ) × Event => back z q.1.1 q.1.2 q.2 := continuous_pi fun c => by
  unfold back; exact continuous_const.add (((zoom_cont c).comp continuous_fst).mul ((continuous_apply c).comp continuous_snd))
lemma HasD_glass (z : Event) (o f : ℝ) {F : Event → ℝ} (h : DifferentiableAt ℝ F (glass z o f e)) (c : Fin 4) : HasD c (fun y => F (glass z o f y)) ((zoom o f c)⁻¹ * D c F (glass z o f e)) e := by
  have k := h.hasFDerivAt.comp e (glass_d z o f e)
  refine ⟨k.differentiableAt, ?_⟩
  change fderiv ℝ (F ∘ glass z o f) e (Pi.single c 1) = _
  rw [k.fderiv, ContinuousLinearMap.comp_apply, diag_single, map_smul]; rfl

section
variable (ho : 0 < o) (hf : 0 < f)
include ho hf
lemma diag_det : (diag (zoom o f)).det = o ^ 5 * f ^ 4 := by
  have : ((diag (zoom o f) : Event →L[ℝ] Event) : Event →ₗ[ℝ] Event) = Matrix.toLin' (Matrix.diagonal (zoom o f)) := by
    ext v c; simp only [ContinuousLinearMap.coe_coe, diag, ContinuousLinearMap.coe_pi', LinearMap.comp_apply, LinearMap.single_apply, FunLike.coe_smul, Pi.smul_apply, ContinuousLinearMap.proj_apply, smul_eq_mul, Matrix.toLin'_apply, Matrix.mulVec_diagonal]
  rw [ContinuousLinearMap.det, this, LinearMap.det_toLin', Matrix.det_diagonal, Fin.prod_univ_succ]; simp; ring
lemma back_onto (z : Event) : back z o f '' univ = univ := by rw [image_univ]; exact range_eq_univ.2 fun e => ⟨_, back_glass ho hf z e⟩
lemma back_inj (z : Event) : InjOn (back z o f) univ := fun a _ b _ h => by rw [← glass_back ho hf z a, h, glass_back ho hf]
/-- sums over space-time, seen through the glass -/
lemma sum_back (z : Event) (F : Event → ℝ) : ∫ e, F e = o ^ 5 * f ^ 4 * ∫ ξ, F (back z o f ξ) := by
  have k := integral_image_eq_integral_abs_det_fderiv_smul volume MeasurableSet.univ (fun ξ _ => (back_d z o f ξ).hasFDerivWithinAt) (back_inj ho hf z) F
  rw [back_onto ho hf] at k
  simp only [Measure.restrict_univ, diag_det ho hf, abs_of_pos (by positivity : 0 < o ^ 5 * f ^ 4), smul_eq_mul] at k
  rw [k, integral_const_mul]
lemma int_back (z : Event) {F : Event → ℝ} (h : Integrable F) : Integrable fun ξ => F (back z o f ξ) := by
  have k := integrableOn_image_iff_integrableOn_abs_det_fderiv_smul volume MeasurableSet.univ (fun ξ _ => (back_d z o f ξ).hasFDerivWithinAt) (back_inj ho hf z) F
  rw [back_onto ho hf] at k
  have k' := k.1 h.integrableOn
  have p : 0 < o ^ 5 * f ^ 4 := by positivity
  simp only [diag_det ho hf, abs_of_pos p, smul_eq_mul, integrableOn_univ] at k'
  refine (k'.const_mul (o ^ 5 * f ^ 4)⁻¹).congr (ae_of_all _ fun ξ => ?_)
  simp only; rw [← mul_assoc, inv_mul_cancel₀ p.ne', one_mul]
end

/-! ### the action on record at one event -/
section
variable {k : ℕ} (w : Law) (K : Fin k → Kind) {nu kp mu : ℝ → ℝ} {N : Event → ℝ} {V : Event → Space} {h : Event → Shape} {Y : Event → ℝ} {P Q Z Xi L : Event → Space} {v : Fin k → Event → Space}
/-- even in space -/
lemma even_D {φ : ℝ → ℝ} (h : DifferentiableAt ℝ φ (e 0)) (i : Fin 3) : HasD i.succ (fun z : Event => φ (z 0)) 0 e := by
  have k := h.hasFDerivAt.comp e ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0).hasFDerivAt (x := e))
  refine ⟨k.differentiableAt, ?_⟩
  change fderiv ℝ (φ ∘ fun z : Event => z 0) e (Pi.single i.succ 1) = 0
  rw [show fderiv ℝ (φ ∘ fun z : Event => z 0) e = _ from k.fderiv]; simp [(Fin.succ_ne_zero i).symm]
/-- the helper's two terms -/
noncomputable def help (N : ℝ) (h E : Shape) (σ : ℝ) : ℝ := 4 * (∑ i, up (qi h) E i i) * σ / N - 6 * σ ^ 2 / (√(Matrix.of h).det * N)
lemma dens_at (hp : 0 < N e) (hd : 0 < (Matrix.of (h e)).det) (hz : ∀ᶠ z in 𝓝 e, ∀ i j, h z i j = h z j i)
    (hN : ContDiffAt ℝ ∞ N e) (hV : ∀ i, ContDiffAt ℝ ∞ (fun z => V z i) e) (hh : ∀ i j, ContDiffAt ℝ ∞ (fun z => h z i j) e) (hY : DifferentiableAt ℝ Y e)
    (n1 : DifferentiableAt ℝ nu (e 0)) (k1 : DifferentiableAt ℝ kp (e 0)) (m1 : DifferentiableAt ℝ mu (e 0))
    (hsp : ∀ j, 0 < N (spot (v j) e) ∧ 0 < (Matrix.of (h (spot (v j) e))).det) :
    dens w K ⟨fun z => mix (N z) (V z) (h z), fun z => Y z / N z, fun z => nu (z 0), fun z => kp (z 0) / N z, fun z => mu (z 0), P, Q, Z, Xi, v⟩ L e
      = body { w with lam := 0 } (nu (e 0)) (kp (e 0)) (mu (e 0)) (xx N V h Y P e) + help (N e) (h e) (Ee V h e) (spread L e) / (16 * Real.pi * w.c.G) + curl N V h e / (16 * Real.pi * w.c.G)
        - ∑ j, lump ((K j).M (place e)) ((K j).m (place e)) (K j).f (kp (e 0)) (N (spot (v j) e)) (h (spot (v j) e)) (Y (spot (v j) e)) (fun i => D 0 (fun z => v j z i) e + V (spot (v j) e) i) := by
  have H := qi_inv hd
  have qs := qi_symm hz.self_of_nhds
  have dN := hN.differentiableAt (by simp)
  have r0 := Real.sqrt_pos.2 hd
  -- the even numbers' change in time is not read
  have same : LCC9.dens { w with lam := 0 } K ⟨fun z => mix (N z) (V z) (h z), fun z => Y z / N z, fun z => nu (z 0), fun z => kp (z 0) / N z, fun z => mu (z 0), P, Q, Z, Xi, v⟩ e
      = LCC9.dens { w with lam := 0 } K ⟨fun z => mix (N z) (V z) (h z), fun z => Y z / N z, fun _ => nu (e 0), fun z => kp (e 0) / N z, fun _ => mu (e 0), P, Q, Z, Xi, v⟩ e := by
    have iv : ∀ c, HasD c (fun z => (N z)⁻¹) (D c (fun z => (N z)⁻¹) e) e := fun c => hof (dN.fun_inv hp.ne')
    have a1 : ∀ i : Fin 3, D i.succ (fun z : Event => nu (z 0)) e = D i.succ (fun _ : Event => nu (e 0)) e := fun i => by rw [(even_D n1 i).v, (HasD.const _).v]
    have a2 : ∀ i : Fin 3, D i.succ (fun z : Event => mu (z 0)) e = D i.succ (fun _ : Event => mu (e 0)) e := fun i => by rw [(even_D m1 i).v, (HasD.const _).v]
    have a3 : ∀ i : Fin 3, D i.succ (fun z : Event => kp (z 0) / N z) e = D i.succ (fun z : Event => kp (e 0) / N z) e := fun i => by
      simp only [div_eq_mul_inv]; rw [(hmul (even_D k1 i) (iv i.succ)).v, ((iv i.succ).cmul (kp (e 0))).v]; ring
    unfold LCC9.dens LCC3.dens
    simp only [along, a1, a2, a3]; rfl
  unfold dens
  rw [same, dens_eq { w with lam := 0 } K (nu (e 0)) (kp (e 0)) (mu (e 0)) hp hd hz hN hV hh hY hsp]
  have li : lift (fun z => mix (N z) (V z) (h z)) L e = spread L e / (√(Matrix.of (h e)).det * N e) := by unfold lift; rw [mix_lapse hp _ H]; rfl
  simp only
  rw [Theta_mix hp H hd hz qs hN hV hh, mix_vol hp, li]
  have : N e * √(Matrix.of (h e)).det * (4 * ((∑ i, up (qi (h e)) (Ee V h e) i i) / N e) * (spread L e / (√(Matrix.of (h e)).det * N e)) - 6 * (spread L e / (√(Matrix.of (h e)).det * N e)) ^ 2)
      = help (N e) (h e) (Ee V h e) (spread L e) := by unfold help; have := hp.ne'; have := r0.ne'; field_simp
  rw [this]; ring
end
end LCC11
