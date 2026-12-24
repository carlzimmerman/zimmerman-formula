import LCC1_Push
import LCC1_Hilbert
/-! The closed slice: moves, Poincare's bound, and the closed space of slopes. Used for T7. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace ENNReal
set_option linter.unusedSectionVars false
namespace LCC1.Box
variable {L : ℝ} [hL : Fact (0 < L)]

lemma proj_add (a b : Space) : proj L (a + b) = proj L a + proj L b := by
  funext i; simp [proj]

lemma proj_cont : Continuous (proj L) := by
  refine continuous_pi fun i => ?_
  exact continuous_quot_mk.comp (by fun_prop : Continuous fun x : Space => x i)

lemma proj_onto (p : Slice L) : ∃ h : Space, proj L h = p ∧ ‖h‖ ^ 2 ≤ 3 * L ^ 2 := by
  have : ∀ i, ∃ s : ℝ, s ∈ Ico (0 : ℝ) (0 + L) ∧ (s : AddCircle L) = p i := fun i => by
    have h : p i ∈ ((↑) : ℝ → AddCircle L) '' Ico 0 (0 + L) := by rw [AddCircle.coe_image_Ico_eq]; trivial
    exact h
  choose s hs he using this
  refine ⟨WithLp.toLp 2 s, funext fun i => by simp only [proj]; exact he i, ?_⟩
  rw [EuclideanSpace.norm_sq_eq, Fin.sum_univ_three]
  have b : ∀ i, ‖s i‖ ^ 2 ≤ L ^ 2 := fun i => by
    have := hs i; rw [zero_add] at this
    rw [Real.norm_eq_abs, sq_abs]; exact pow_le_pow_left₀ this.1 this.2.le 2
  have := b 0; have := b 1; have := b 2
  simp only; linarith

lemma vol : (volume : Measure (Slice L)).real univ = L ^ 3 := by
  rw [Measure.real, volume_pi, Measure.pi_univ]
  simp [AddCircle.measure_univ, ENNReal.toReal_ofReal hL.out.le]

lemma cint {F : Type*} [NormedAddCommGroup F] {f : Slice L → F} (h : Continuous f) : Integrable f :=
  h.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace f)

lemma sq_mean {g : ℝ → ℝ} (hg : Continuous g) : (∫ t in (0 : ℝ)..1, g t) ^ 2 ≤ ∫ t in (0 : ℝ)..1, g t ^ 2 := by
  set m := ∫ t in (0 : ℝ)..1, g t with hm
  have h0 : 0 ≤ ∫ t in (0 : ℝ)..1, (g t - m) ^ 2 := intervalIntegral.integral_nonneg zero_le_one fun t _ => sq_nonneg _
  have e : ∫ t in (0 : ℝ)..1, (g t - m) ^ 2 = (∫ t in (0 : ℝ)..1, g t ^ 2) - 2 * m * m + m ^ 2 := by
    have : ∀ t, (g t - m) ^ 2 = (g t ^ 2 - 2 * m * g t) + m ^ 2 := fun t => by ring
    simp only [this]
    rw [intervalIntegral.integral_add, intervalIntegral.integral_sub, intervalIntegral.integral_const_mul, intervalIntegral.integral_const, ← hm]
    · simp
    all_goals exact Continuous.intervalIntegrable (by fun_prop) _ _
  nlinarith

lemma move {u : Slice L → ℝ} {v : Slice L → Space} (h : Grad L u v) (a : Space) (p : Slice L) :
    (u (p + proj L a) - u p) ^ 2 ≤ ‖a‖ ^ 2 * ∫ t in (0 : ℝ)..1, ‖v (p + proj L (t • a))‖ ^ 2 := by
  obtain ⟨x, rfl, -⟩ := proj_onto p
  have cg : Continuous fun t : ℝ => v (proj L x + proj L (t • a)) := h.2.1.comp (continuous_const.add (proj_cont.comp (by fun_prop)))
  have d : ∀ t : ℝ, HasDerivAt (fun t : ℝ => u (proj L (x + t • a))) ⟪v (proj L x + proj L (t • a)), a⟫ t := fun t => by
    have hl : HasDerivAt (fun t : ℝ => x + t • a) a t := by simpa using ((hasDerivAt_id t).smul_const a).const_add x
    have := (h.2.2 (x + t • a)).hasFDerivAt.comp_hasDerivAt t hl
    rw [InnerProductSpace.toDual_apply_apply, proj_add] at this; exact this
  have ci : Continuous fun t : ℝ => ⟪v (proj L x + proj L (t • a)), a⟫ := cg.inner continuous_const
  have f := intervalIntegral.integral_eq_sub_of_hasDerivAt (a := 0) (b := 1) (fun t _ => d t) (ci.intervalIntegrable _ _)
  simp only [one_smul, zero_smul, add_zero] at f
  rw [← proj_add, ← f]
  refine (sq_mean ci).trans ?_
  rw [← intervalIntegral.integral_const_mul]
  refine intervalIntegral.integral_mono_on zero_le_one ((ci.pow 2).intervalIntegrable _ _) (((cg.norm.pow 2).const_mul _).intervalIntegrable _ _) fun t _ => ?_
  rw [← sq_abs, ← mul_pow, mul_comm]
  exact pow_le_pow_left₀ (abs_nonneg _) (abs_real_inner_le_norm _ _) 2

lemma shift {u : Slice L → ℝ} {v : Slice L → Space} (h : Grad L u v) (a : Space) :
    ∫ p, (u (p + proj L a) - u p) ^ 2 ≤ ‖a‖ ^ 2 * ∫ p, ‖v p‖ ^ 2 := by
  have cu := h.1
  have cv := h.2.1
  obtain ⟨C, hC⟩ : ∃ C, ∀ p, ‖v p‖ ≤ C := by
    obtain ⟨C, hC⟩ := (isCompact_range cv.norm).bddAbove; exact ⟨C, fun p => hC ⟨p, rfl⟩⟩
  have cj : Continuous fun q : Slice L × ℝ => ‖v (q.1 + proj L (q.2 • a))‖ ^ 2 :=
    (cv.comp (continuous_fst.add (proj_cont.comp (continuous_snd.smul continuous_const)))).norm.pow 2
  have ij : Integrable (Function.uncurry fun (p : Slice L) (t : ℝ) => ‖v (p + proj L (t • a))‖ ^ 2) (volume.prod (volume.restrict (Ioc (0 : ℝ) 1))) := by
    refine Integrable.of_bound cj.aestronglyMeasurable (C ^ 2) (ae_of_all _ fun q => ?_)
    simp only [Function.uncurry, norm_pow, norm_norm]
    exact pow_le_pow_left₀ (norm_nonneg _) (hC _) 2
  have s := integral_integral_swap ij
  have il : Integrable fun p : Slice L => ∫ t in Ioc (0 : ℝ) 1, ‖v (p + proj L (t • a))‖ ^ 2 := ij.integral_prod_left
  calc ∫ p, (u (p + proj L a) - u p) ^ 2 ≤ ∫ p, ‖a‖ ^ 2 * ∫ t in Ioc (0 : ℝ) 1, ‖v (p + proj L (t • a))‖ ^ 2 := by
        refine integral_mono (cint (by fun_prop)) (il.const_mul _) fun p => ?_
        have := move h a p; rwa [intervalIntegral.integral_of_le zero_le_one] at this
    _ = ‖a‖ ^ 2 * ∫ t in Ioc (0 : ℝ) 1, ∫ p, ‖v (p + proj L (t • a))‖ ^ 2 := by rw [integral_const_mul, s]
    _ = ‖a‖ ^ 2 * ∫ t in Ioc (0 : ℝ) 1, ∫ p, ‖v p‖ ^ 2 := by
        congr 1; refine integral_congr_ae (ae_of_all _ fun t => ?_)
        exact integral_add_right_eq_self (μ := (volume : Measure (Slice L))) (fun p => ‖v p‖ ^ 2) (proj L (t • a))
    _ = _ := by rw [integral_const]; simp

/-- Poincare's bound for smooth pairs -/
lemma poin {u : Slice L → ℝ} {v : Slice L → Space} (h : Grad L u v) :
    L ^ 3 * (∫ p, u p ^ 2) - (∫ p, u p) ^ 2 ≤ 3 / 2 * L ^ 5 * ∫ p, ‖v p‖ ^ 2 := by
  have cu := h.1
  have l0 : 0 < L := hL.out
  have V0 : 0 ≤ ∫ p, ‖v p‖ ^ 2 := integral_nonneg fun p => sq_nonneg _
  have one : ∀ q : Slice L, ∫ p, (u (p + q) - u p) ^ 2 = 2 * (∫ p, u p ^ 2) - 2 * ∫ p, u p * u (p + q) := fun q => by
    have : ∀ p, (u (p + q) - u p) ^ 2 = (u (p + q) ^ 2 + u p ^ 2) - 2 * (u p * u (p + q)) := fun p => by ring
    simp only [this]
    rw [integral_sub (cint (by fun_prop)) (cint (by fun_prop)), integral_add (cint (by fun_prop)) (cint (by fun_prop)), integral_const_mul,
      integral_add_right_eq_self (μ := (volume : Measure (Slice L))) (fun p => u p ^ 2) q]; ring
  have cj : Continuous (Function.uncurry fun q p : Slice L => u p * u (p + q)) := by unfold Function.uncurry; fun_prop
  have ij : Integrable (Function.uncurry fun q p : Slice L => u p * u (p + q)) (volume.prod volume) :=
    cj.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  have two : ∫ q : Slice L, ∫ p, u p * u (p + q) = (∫ p, u p) ^ 2 := by
    rw [integral_integral_swap ij]
    simp only [integral_const_mul]
    have : ∀ p : Slice L, ∫ q, u (p + q) = ∫ q, u q := fun p => integral_add_left_eq_self (μ := (volume : Measure (Slice L))) u p
    simp only [this]; rw [integral_mul_const, sq]
  have i3 : Integrable fun q : Slice L => ∫ p, u p * u (p + q) := ij.integral_prod_left
  have three : ∫ q : Slice L, ∫ p, (u (p + q) - u p) ^ 2 ≤ ∫ _ : Slice L, 3 * L ^ 2 * ∫ p, ‖v p‖ ^ 2 := by
    refine integral_mono ?_ (integrable_const _) fun q => ?_
    · simp only [one]; exact (integrable_const _).sub (i3.const_mul 2)
    · obtain ⟨a, rfl, ha⟩ := proj_onto q
      exact (shift h a).trans (mul_le_mul_of_nonneg_right ha V0)
  simp only [one] at three
  rw [integral_sub (integrable_const _) (i3.const_mul 2), integral_const_mul (2 : ℝ) (fun q : Slice L => ∫ p, u p * u (p + q)), two, integral_const, integral_const, vol, smul_eq_mul, smul_eq_mul] at three
  nlinarith

/-! ### the space of slopes -/
variable (L) in
noncomputable abbrev Num := Lp ℝ 2 (volume : Measure (Slice L))
variable (L) in
noncomputable abbrev Vec := Lp Space 2 (volume : Measure (Slice L))

lemma cmem {F : Type*} [NormedAddCommGroup F] {f : Slice L → F} (h : Continuous f) : MemLp f 2 (volume : Measure (Slice L)) :=
  h.memLp_of_hasCompactSupport (HasCompactSupport.of_compactSpace f)

lemma grad_zero : Grad L (fun _ => 0) (fun _ => 0) := ⟨continuous_const, continuous_const, fun x => hasGradientAt_const x 0⟩
lemma grad_one : Grad L (fun _ => 1) (fun _ => 0) := ⟨continuous_const, continuous_const, fun x => hasGradientAt_const x 1⟩
lemma grad_add {u u' : Slice L → ℝ} {v v' : Slice L → Space} (h : Grad L u v) (h' : Grad L u' v') : Grad L (fun x => u x + u' x) (fun x => v x + v' x) :=
  ⟨h.1.add h'.1, h.2.1.add h'.2.1, fun x => by
    rw [hasGradientAt_iff_hasFDerivAt, map_add]; exact (h.2.2 x).hasFDerivAt.add (h'.2.2 x).hasFDerivAt⟩
lemma grad_smul (r : ℝ) {u : Slice L → ℝ} {v : Slice L → Space} (h : Grad L u v) : Grad L (fun x => r * u x) (fun x => r • v x) :=
  ⟨continuous_const.mul h.1, h.2.1.const_smul r, fun x => by
    rw [hasGradientAt_iff_hasFDerivAt, map_smul]; exact (h.2.2 x).hasFDerivAt.const_mul r⟩

variable (L) in
/-- smooth pairs (potential, slope) in the mean square -/
noncomputable def pairs : Submodule ℝ (Num L × Vec L) where
  carrier := {q | ∃ u v, Grad L u v ∧ q.1 =ᵐ[volume] u ∧ q.2 =ᵐ[volume] v}
  zero_mem' := ⟨_, _, grad_zero, Lp.coeFn_zero _ _ _, Lp.coeFn_zero _ _ _⟩
  add_mem' := by
    rintro p q ⟨u, v, h, a, b⟩ ⟨u', v', h', a', b'⟩
    exact ⟨_, _, grad_add h h', (Lp.coeFn_add _ _).trans (a.add a'), (Lp.coeFn_add _ _).trans (b.add b')⟩
  smul_mem' := by
    rintro r p ⟨u, v, h, a, b⟩
    exact ⟨_, _, grad_smul r h, (Lp.coeFn_smul _ _).trans (a.const_smul r), (Lp.coeFn_smul _ _).trans (b.const_smul r)⟩

lemma pair_mem {u : Slice L → ℝ} {v : Slice L → Space} (h : Grad L u v) : ((cmem h.1).toLp u, (cmem h.2.1).toLp v) ∈ pairs L :=
  ⟨u, v, h, (cmem h.1).coeFn_toLp, (cmem h.2.1).coeFn_toLp⟩

lemma normsq {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℝ F] (f : Lp F 2 (volume : Measure (Slice L))) : ‖f‖ ^ 2 = ∫ x, ‖f x‖ ^ 2 := by
  rw [← real_inner_self_eq_norm_sq, L2.inner_def]
  exact integral_congr_ae (ae_of_all _ fun x => real_inner_self_eq_norm_sq _)

variable (L) in
noncomputable def unit : Num L := (cmem (continuous_const (y := (1 : ℝ)))).toLp fun _ => 1
lemma unit_ae : (unit L : Slice L → ℝ) =ᵐ[volume] fun _ => 1 := MemLp.coeFn_toLp _
lemma unit_inner (f : Num L) : ⟪unit L, f⟫ = ∫ x, f x := by
  rw [L2.inner_def]; refine integral_congr_ae ?_
  filter_upwards [unit_ae (L := L)] with x hx; rw [hx]; simp
lemma unit_unit : ⟪unit L, unit L⟫ = L ^ 3 := by
  rw [unit_inner, integral_congr_ae unit_ae, integral_const, vol]; simp

lemma poin_closed {q : Num L × Vec L} (hq : q ∈ (pairs L).topologicalClosure) :
    L ^ 3 * ‖q.1‖ ^ 2 - ⟪unit L, q.1⟫ ^ 2 ≤ 3 / 2 * L ^ 5 * ‖q.2‖ ^ 2 := by
  have cl : IsClosed {q : Num L × Vec L | L ^ 3 * ‖q.1‖ ^ 2 - ⟪unit L, q.1⟫ ^ 2 ≤ 3 / 2 * L ^ 5 * ‖q.2‖ ^ 2} := by
    refine isClosed_le ?_ ?_
    · exact ((continuous_fst.norm.pow 2).const_mul _).sub ((continuous_const.inner continuous_fst).pow 2)
    · exact (continuous_snd.norm.pow 2).const_mul _
  refine closure_minimal ?_ cl hq
  rintro p ⟨u, v, h, a, b⟩
  have b1 : ∫ x, ‖p.2 x‖ ^ 2 = ∫ x, ‖v x‖ ^ 2 := integral_congr_ae (by filter_upwards [b] with x hx; rw [hx])
  have a1 : ∫ x, ‖p.1 x‖ ^ 2 = ∫ x, u x ^ 2 := integral_congr_ae (by filter_upwards [a] with x hx; rw [hx, Real.norm_eq_abs, sq_abs])
  change L ^ 3 * ‖p.1‖ ^ 2 - ⟪unit L, p.1⟫ ^ 2 ≤ 3 / 2 * L ^ 5 * ‖p.2‖ ^ 2
  rw [normsq, normsq, unit_inner, integral_congr_ae a, a1, b1]
  exact poin h

variable (L) in
/-- limits of smooth pairs whose potential has mean zero -/
noncomputable def zero : Submodule ℝ (Num L × Vec L) := (pairs L).topologicalClosure ⊓ LinearMap.ker ((innerSL ℝ (unit L)).toLinearMap ∘ₗ LinearMap.fst ℝ (Num L) (Vec L))

lemma mem_zero {q : Num L × Vec L} : q ∈ zero L ↔ q ∈ (pairs L).topologicalClosure ∧ ⟪unit L, q.1⟫ = 0 := by
  simp [zero, LinearMap.mem_ker]

lemma zero_closed : IsClosed (zero L : Set (Num L × Vec L)) := by
  have : (zero L : Set (Num L × Vec L)) = ((pairs L).topologicalClosure : Set (Num L × Vec L)) ∩ {q | ⟪unit L, q.1⟫ = 0} := by
    ext q; exact mem_zero
  rw [this]
  exact (Submodule.isClosed_topologicalClosure _).inter (isClosed_eq (continuous_const.inner continuous_fst) continuous_const)

lemma zero_bound {q : Num L × Vec L} (hq : q ∈ zero L) : ‖q.1‖ ≤ 2 * L * ‖q.2‖ := by
  have l0 : 0 < L := hL.out
  obtain ⟨a, b⟩ := mem_zero.1 hq
  have := poin_closed a
  rw [b] at this
  have e : ‖q.1‖ ^ 2 ≤ 3 / 2 * L ^ 2 * ‖q.2‖ ^ 2 := by
    have l3 : 0 < L ^ 3 := by positivity
    refine le_of_mul_le_mul_left ?_ l3; nlinarith
  refine le_of_sq_le_sq ?_ (by positivity)
  nlinarith [mul_nonneg (sq_nonneg L) (sq_nonneg ‖q.2‖)]

variable (L) in
/-- the slope as a map on those pairs -/
noncomputable def down : zero L →L[ℝ] Vec L := (ContinuousLinearMap.snd ℝ (Num L) (Vec L)).comp (zero L).subtypeL

lemma down_bound (q : zero L) : ‖q‖ ≤ (Real.toNNReal (2 * L + 1) : NNReal) * ‖down L q‖ := by
  have l0 : 0 < L := hL.out
  rw [Real.coe_toNNReal _ (by linarith)]
  have h := zero_bound q.2
  have e : ‖q‖ = max ‖q.1.1‖ ‖q.1.2‖ := rfl
  have e2 : ‖down L q‖ = ‖q.1.2‖ := rfl
  rw [e, e2]
  have := norm_nonneg q.1.2
  exact max_le (by nlinarith) (by nlinarith)

lemma down_anti : AntilipschitzWith (Real.toNNReal (2 * L + 1)) (down L) := (down L).antilipschitz_of_bound down_bound

variable (L) in
/-- all slopes in the weak sense: a closed space -/
noncomputable def slopes : Submodule ℝ (Vec L) := LinearMap.range (down L).toLinearMap

lemma slopes_closed : IsClosed (slopes L : Set (Vec L)) := by
  have : CompleteSpace (zero L) := (zero_closed (L := L)).completeSpace_coe
  have := down_anti.isClosed_range (down L).uniformContinuous
  have e : (slopes L : Set (Vec L)) = range (down L) := by ext V; exact LinearMap.mem_range
  rwa [e]

lemma slopes_mem {V : Vec L} : V ∈ slopes L ↔ ∃ U : Num L, (U, V) ∈ zero L := by
  constructor
  · rintro ⟨q, rfl⟩; exact ⟨q.1.1, q.2⟩
  · rintro ⟨U, h⟩; exact ⟨⟨(U, V), h⟩, rfl⟩

/-- taking the mean off a potential -/
lemma center {q : Num L × Vec L} (hq : q ∈ (pairs L).topologicalClosure) : (q.1 - (⟪unit L, q.1⟫ / L ^ 3) • unit L, q.2) ∈ zero L := by
  have l3 : (L : ℝ) ^ 3 ≠ 0 := pow_ne_zero _ hL.out.ne'
  have one : (unit L, (0 : Vec L)) ∈ (pairs L).topologicalClosure :=
    Submodule.le_topologicalClosure _ ⟨_, _, grad_one, unit_ae, Lp.coeFn_zero _ _ _⟩
  have := (pairs L).topologicalClosure.sub_mem hq ((pairs L).topologicalClosure.smul_mem (⟪unit L, q.1⟫ / L ^ 3) one)
  have e : q - (⟪unit L, q.1⟫ / L ^ 3) • (unit L, (0 : Vec L)) = (q.1 - (⟪unit L, q.1⟫ / L ^ 3) • unit L, q.2) := Prod.ext rfl (by simp)
  rw [e] at this
  rw [mem_zero]; refine ⟨this, ?_⟩
  simp only [inner_sub_right, real_inner_smul_right, unit_unit]; rw [div_mul_cancel₀ _ l3, sub_self]

/-- a flux that starts on any charge R -/
lemma start_flux (R : Num L) : ∃ N : Vec L, ∀ U V, (U, V) ∈ zero L → ⟪N, V⟫ = ⟪R, U⟫ := by
  have inj : Function.Injective (down L).toLinearMap := down_anti.injective
  let e : zero L ≃ₗ[ℝ] slopes L := LinearEquiv.ofInjective (down L).toLinearMap inj
  let l : slopes L →ₗ[ℝ] ℝ := ((innerSL ℝ R).toLinearMap ∘ₗ LinearMap.fst ℝ (Num L) (Vec L) ∘ₗ (zero L).subtype) ∘ₗ e.symm.toLinearMap
  have hl : ∀ s, ‖l s‖ ≤ ‖R‖ * (2 * L) * ‖s‖ := fun s => by
    obtain ⟨q, rfl⟩ := e.surjective s
    have e1 : l (e q) = ⟪R, q.1.1⟫ := by change ⟪R, (e.symm (e q)).1.1⟫ = _; rw [e.symm_apply_apply]
    have e2 : ‖e q‖ = ‖q.1.2‖ := rfl
    rw [e1, e2, mul_assoc]
    exact (norm_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_left (zero_bound q.2) (norm_nonneg _))
  obtain ⟨g, hg, -⟩ := exists_extension_norm_eq (𝕜 := ℝ) (slopes L) (l.mkContinuous _ hl)
  refine ⟨(InnerProductSpace.toDual ℝ (Vec L)).symm g, fun U V h => ?_⟩
  rw [InnerProductSpace.toDual_symm_apply]
  have := hg (e ⟨(U, V), h⟩)
  have e1 : l (e ⟨(U, V), h⟩) = ⟪R, U⟫ := by change ⟪R, (e.symm (e ⟨(U, V), h⟩)).1.1⟫ = _; rw [e.symm_apply_apply]
  rw [LinearMap.mkContinuous_apply, e1] at this
  exact this
end LCC1.Box
