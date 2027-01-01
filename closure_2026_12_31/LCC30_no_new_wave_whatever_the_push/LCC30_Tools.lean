import LCC30_Statement
/-! LCC30, tools: sums over the closed box, slopes, the slice's shape. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC30
open LCC1

/-! ### the box -/
section box
variable {E : Type*} [NormedAddCommGroup E] {L : ℝ}
lemma box_compact (L : ℝ) : IsCompact (box L) := isCompact_Icc
lemma box_meas (L : ℝ) : MeasurableSet (box L) := measurableSet_Icc
lemma ok {f : Pt → E} (h : Continuous f) : IntegrableOn f (box L) := h.continuousOn.integrableOn_compact (box_compact L)
/-- sums and differences over the box -/
lemma int_sum {κ : Type*} (s : Finset κ) {g : κ → Pt → ℝ} (h : ∀ i, Continuous (g i)) : ∫ x in box L, ∑ i ∈ s, g i x = ∑ i ∈ s, ∫ x in box L, g i x :=
  integral_finsetSum s fun i _ => ok (h i)
lemma int_add {f g : Pt → ℝ} (hf : Continuous f) (hg : Continuous g) : ∫ x in box L, (f x + g x) = (∫ x in box L, f x) + ∫ x in box L, g x := integral_add (ok hf) (ok hg)
lemma int_sub {f g : Pt → ℝ} (hf : Continuous f) (hg : Continuous g) : ∫ x in box L, (f x - g x) = (∫ x in box L, f x) - ∫ x in box L, g x := integral_sub (ok hf) (ok hg)
variable [NormedSpace ℝ E]
lemma box_vol (hL : 0 < L) : 0 < volume.real (box L) := by
  have : volume (box L) = ENNReal.ofReal L ^ 3 := by rw [box, Real.volume_Icc_pi]; simp
  rw [Measure.real, this, ENNReal.toReal_pow, ENNReal.toReal_ofReal hL.le]; positivity

lemma Glued.int {F : Type*} {f : Pt → F} (h : Glued L f) (i : Fin 3) (n : ℤ) : ∀ e, f (e + (n * L) • Pi.single i 1) = f e := by
  induction n using Int.induction_on with
  | zero => intro e; simp
  | succ n ih => intro e; rw [← ih e, ← h (e + ((n : ℤ) * L) • Pi.single i 1) i]; congr 1; push_cast; module
  | pred n ih => intro e; rw [← h (e + ((-(n : ℤ) - 1 : ℤ) * L) • Pi.single i 1) i, ← ih e]; congr 1; push_cast; module

/-- what holds in the box holds everywhere -/
lemma Glued.all {F : Type*} {f : Pt → F} (h : Glued L f) (hL : 0 < L) {p : F → Prop} (z : ∀ x ∈ box L, p (f x)) : ∀ x, p (f x) := fun e => by
  let n : Fin 3 → ℤ := fun i => -⌊e i / L⌋
  rw [← h.int 0 (n 0) e, ← h.int 1 (n 1), ← h.int 2 (n 2)]
  have k : ∀ i : Fin 3, e i + n i * L ∈ Icc 0 L := fun i => by
    have a := Int.floor_le (e i / L); have b := Int.lt_floor_add_one (e i / L)
    rw [le_div_iff₀ hL] at a; rw [div_lt_iff₀ hL] at b
    simp only [n]; push_cast; constructor <;> nlinarith
  refine z _ ⟨fun i => ?_, fun i => ?_⟩
  · have := (k i).1; fin_cases i <;> simpa [Pi.single_apply] using this
  · have := (k i).2; fin_cases i <;> simpa [Pi.single_apply] using this

lemma Glued.fderiv {f : Pt → E} (h : Glued L f) : Glued L (fderiv ℝ f) := fun x i => by
  have : (fun z => f (z + L • Pi.single i 1)) = f := funext fun z => h z i
  rw [← fderiv_comp_add_right, this]

/-- what flows out of the box flows in again -/
lemma flow (hL : 0 < L) {f : Pt → ℝ} (hf : ContDiff ℝ 1 f) (hg : Glued L f) (c : Fin 3) : ∫ x in box L, _root_.fderiv ℝ f x (Pi.single c 1) = 0 := by
  have cd : Continuous fun x => _root_.fderiv ℝ f x (Pi.single c 1) := (hf.continuous_fderiv (by simp)).clm_apply continuous_const
  have hle : (0 : Pt) ≤ fun _ => L := fun _ => hL.le
  have e1 : (fun x : Pt => ∑ i, (if i = c then _root_.fderiv ℝ f x else 0) (Pi.single i 1)) = fun x => _root_.fderiv ℝ f x (Pi.single c 1) := by
    funext x; rw [Finset.sum_eq_single c (fun i _ h => by simp [h]) (by simp)]; simp
  have key := integral_divergence_of_hasFDerivAt_off_countable' (0 : Pt) (fun _ => L) hle (fun i => if i = c then f else fun _ => 0) (fun i x => if i = c then _root_.fderiv ℝ f x else 0) ∅ countable_empty
    (fun i => by by_cases h : i = c <;> simp only [h, ite_true, ite_false] <;> [exact hf.continuous.continuousOn; exact continuousOn_const])
    (fun x _ i => by by_cases h : i = c <;> simp only [h, ite_true, ite_false] <;> [exact (hf.differentiable (by simp) x).hasFDerivAt; exact hasFDerivAt_const _ _])
    (by rw [e1]; exact cd.continuousOn.integrableOn_compact isCompact_Icc)
  rw [e1] at key
  unfold box; rw [key]
  refine Finset.sum_eq_zero fun i _ => ?_
  by_cases h : i = c
  swap
  · simp [h]
  subst h
  simp only [ite_true]
  rw [sub_eq_zero]
  refine setIntegral_congr_fun measurableSet_Icc fun x _ => ?_
  simp only [Pi.zero_apply]
  rw [← hg (i.insertNth 0 x) i]
  congr 1
  funext j
  refine Fin.succAboveCases i ?_ (fun j => ?_) j
  · simp
  · simp [Fin.succAbove_ne]

/-- never below zero, nothing in the sum: nothing anywhere in the box -/
lemma box_zero (hL : 0 < L) {f : Pt → ℝ} (hf : Continuous f) (h0 : ∀ x, 0 ≤ f x) (z : ∫ x in box L, f x = 0) : ∀ x ∈ box L, f x = 0 := by
  have a := (setIntegral_eq_zero_iff_of_nonneg_ae ((ae_restrict_iff' (box_meas L)).2 (ae_of_all _ fun x _ => h0 x)) (ok hf)).1 z
  refine Measure.eqOn_of_ae_eq a hf.continuousOn continuousOn_const ?_
  have sub : (Set.pi univ fun _ => Ioo 0 L : Set Pt) ⊆ box L := fun x hx => ⟨fun i => (hx i trivial).1.le, fun i => (hx i trivial).2.le⟩
  have ne : (interior (box L)).Nonempty := by
    refine ⟨fun _ => L / 2, interior_mono sub ?_⟩
    rw [(isOpen_set_pi finite_univ fun _ _ => isOpen_Ioo).interior_eq]
    intro i _
    exact ⟨by linarith, by linarith⟩
  have cv : Convex ℝ (box L) := convex_Icc _ _
  rw [cv.closure_interior_eq_closure_of_nonempty_interior ne]; exact subset_closure

/-- the slope of a sum over the box -/
lemma dint {g g' : ℝ → Pt → ℝ} (hg : Continuous (Function.uncurry g)) (hg' : Continuous (Function.uncurry g')) (d : ∀ s x, HasDerivAt (fun s => g s x) (g' s x) s) :
    HasDerivAt (fun s => ∫ x in box L, g s x) (∫ x in box L, g' 0 x) 0 := by
  obtain ⟨C, hC⟩ := ((isCompact_Icc (a := (-1 : ℝ)) (b := 1)).prod (box_compact L)).exists_bound_of_continuousOn hg'.continuousOn
  have c1 : ∀ s, Continuous (g s) := fun s => hg.comp (Continuous.prodMk_right s)
  have c2 : ∀ s, Continuous (g' s) := fun s => hg'.comp (Continuous.prodMk_right s)
  refine (hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume.restrict (box L)) (F := g) (F' := g') (x₀ := 0) (s := Icc (-1) 1) (bound := fun _ => C) (Icc_mem_nhds (by norm_num) (by norm_num)) ?_ ?_ ?_ ?_ ?_ ?_).2
  · exact Eventually.of_forall fun s => (c1 s).aestronglyMeasurable
  · exact ok (c1 0)
  · exact (c2 0).aestronglyMeasurable
  · exact (ae_restrict_iff' (box_meas L)).2 (ae_of_all _ fun x hx s hs => hC (s, x) ⟨hs, hx⟩)
  · exact ok continuous_const
  · exact ae_of_all _ fun x s _ => d s x
end box

/-! ### slopes -/
section slopes
variable {L : ℝ} {f g : Pt → ℝ} {x : Pt}
lemma slope_i (f : Pt → ℝ) (x : Pt) (i : Fin 3) : slope f x i = fderiv ℝ f x (Pi.single i 1) := rfl
lemma slope_v (f : Pt → ℝ) (x v : Pt) : fderiv ℝ f x v = ∑ i, v i * slope f x i := by
  have : v = ∑ i, v i • (Pi.single i 1 : Pt) := by funext j; simp [Finset.sum_apply, Pi.single_apply]
  conv_lhs => rw [this, map_sum]
  exact Finset.sum_congr rfl fun i _ => by rw [map_smul, smul_eq_mul, slope_i]
lemma slope_add (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x) : slope (fun z => f z + g z) x = slope f x + slope g x := by
  ext i; simp only [slope_i, PiLp.add_apply]; rw [fderiv_fun_add hf hg]; rfl
lemma slope_sub (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x) : slope (fun z => f z - g z) x = slope f x - slope g x := by
  ext i; simp only [slope_i, PiLp.sub_apply]; rw [fderiv_fun_sub hf hg]; rfl
lemma slope_cmul (c : ℝ) (hf : DifferentiableAt ℝ f x) : slope (fun z => c * f z) x = c • slope f x := by
  ext i; simp only [slope_i, PiLp.smul_apply]; rw [fderiv_const_mul hf]; rfl
lemma slope_const (c : ℝ) : slope (fun _ : Pt => c) x = 0 := by
  ext i; simp only [slope_i, PiLp.zero_apply]; rw [fderiv_fun_const]; rfl
lemma slope_mul (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x) : slope (fun z => f z * g z) x = f x • slope g x + g x • slope f x := by
  ext i; simp only [slope_i, PiLp.add_apply, PiLp.smul_apply]; rw [fderiv_fun_mul hf hg]; rfl
lemma slope_cont (hf : ContDiff ℝ 1 f) : Continuous (slope f) := by
  refine (PiLp.continuous_toLp 2 _).comp (continuous_pi fun i => ?_)
  exact (hf.continuous_fderiv (by simp)).clm_apply continuous_const
lemma slope_glued (hg : Glued L f) : Glued L (slope f) := fun x i => by ext j; simp only [slope_i]; rw [hg.fderiv x i]
/-- no slope anywhere: one number -/
lemma slope_nil (hf : Differentiable ℝ f) (z : ∀ x, slope f x = 0) (x y : Pt) : f x = f y :=
  is_const_of_fderiv_eq_zero (𝕜 := ℝ) hf (fun x => by ext v; rw [slope_v, z x]; simp) x y

namespace Field
variable {u w : Pt → ℝ}
lemma d (F : Field L u) : Differentiable ℝ u := F.smooth.differentiable (by simp)
lemma c1 (F : Field L u) : ContDiff ℝ 1 u := F.smooth.of_le (by simp)
lemma c (F : Field L u) : Continuous u := F.smooth.continuous
lemma sc (F : Field L u) : Continuous (slope u) := slope_cont F.c1
lemma sc' (F : Field L u) (i : Fin 3) : Continuous fun x => slope u x i := (F.c1.continuous_fderiv (by simp)).clm_apply continuous_const
lemma add (F : Field L u) (G : Field L w) : Field L fun x => u x + w x := ⟨F.smooth.add G.smooth, fun x i => by simp only [F.glued x i, G.glued x i]⟩
lemma sub (F : Field L u) (G : Field L w) : Field L fun x => u x - w x := ⟨F.smooth.sub G.smooth, fun x i => by simp only [F.glued x i, G.glued x i]⟩
lemma mul (F : Field L u) (G : Field L w) : Field L fun x => u x * w x := ⟨F.smooth.mul G.smooth, fun x i => by simp only [F.glued x i, G.glued x i]⟩
lemma const (a : ℝ) : Field L fun _ => a := ⟨contDiff_const, fun _ _ => rfl⟩
lemma cmul (a : ℝ) (F : Field L u) : Field L fun x => a * u x := (const a).mul F
/-- the change of u along v -/
lemma along (F : Field L u) (v : Pt) : Field L fun x => fderiv ℝ u x v :=
  ⟨(F.smooth.fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const, fun x i => by simp only [F.glued.fderiv x i]⟩
/-- moved by v -/
lemma move (F : Field L u) (v : Pt) : Field L fun x => u (x - v) := ⟨F.smooth.comp (contDiff_id.sub contDiff_const), fun x i => by
  rw [show x + L • Pi.single i 1 - v = (x - v) + L • Pi.single i 1 by abel]; exact F.glued _ i⟩
end Field
lemma Rate.field {N : Pt → ℝ} (H : Rate L N) : Field L N := ⟨H.smooth, H.glued⟩
/-- over the clock's rate -/
lemma Field.over {u N : Pt → ℝ} (F : Field L u) (H : Rate L N) : Field L fun x => u x / N x := ⟨F.smooth.div H.smooth fun x => (H.pos x).ne', fun x i => by simp only [F.glued x i, H.glued x i]⟩
lemma flow' (hL : 0 < L) (F : Field L f) (v : Pt) : ∫ x in box L, fderiv ℝ f x v = 0 := by
  simp only [slope_v]
  rw [int_sum Finset.univ (g := fun i x => v i * slope f x i) fun i => continuous_const.mul (F.sc' i)]
  exact Finset.sum_eq_zero fun i _ => by rw [integral_const_mul]; simp only [slope_i]; rw [flow hL F.c1 F.glued i, mul_zero]
end slopes

/-! ### the slice's shape -/
section shape
variable {L : ℝ} {h : Pt → Tab}
lemma Shape.c (H : Shape L h) : Continuous h := continuous_matrix fun i j => (H.smooth i j).continuous
lemma root_cont (H : Shape L h) : Continuous (root h) := H.c.matrix_det.sqrt
lemma root_pos (H : Shape L h) (x : Pt) : 0 < root h x := Real.sqrt_pos.2 (H.pos x).det_pos
lemma inv_cont (H : Shape L h) (i j : Fin 3) : Continuous fun x => (h x)⁻¹ i j := by
  have d : ∀ x, (h x).det ≠ 0 := fun x => (H.pos x).det_pos.ne'
  have : (fun x => (h x)⁻¹ i j) = fun x => ((h x).det)⁻¹ * (h x).adjugate i j := by funext x; rw [Matrix.inv_def, Ring.inverse_eq_inv']; rfl
  rw [this]; exact (H.c.matrix_det.inv₀ d).mul (H.c.matrix_adjugate.matrix_elem i j)
lemma dot_cont (H : Shape L h) {p q : Pt → Space} (hp : Continuous p) (hq : Continuous q) : Continuous fun x => dot h x (p x) (q x) := by
  have a : ∀ i, Continuous fun x => p x i := fun i => (PiLp.continuous_apply 2 _ i).comp hp
  have b : ∀ i, Continuous fun x => q x i := fun i => (PiLp.continuous_apply 2 _ i).comp hq
  exact continuous_finsetSum _ fun i _ => continuous_finsetSum _ fun j _ => ((inv_cont H i j).mul (a i)).mul (b j)
lemma dot_add_r (x : Pt) (p q q' : Space) : dot h x p (q + q') = dot h x p q + dot h x p q' := by simp only [dot, PiLp.add_apply, mul_add, Finset.sum_add_distrib]
lemma dot_add_l (x : Pt) (p p' q : Space) : dot h x (p + p') q = dot h x p q + dot h x p' q := by simp only [dot, PiLp.add_apply, mul_add, add_mul, Finset.sum_add_distrib]
lemma dot_smul_r (x : Pt) (c : ℝ) (p q : Space) : dot h x p (c • q) = c * dot h x p q := by
  simp only [dot, PiLp.smul_apply, smul_eq_mul, Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
lemma dot_smul_l (x : Pt) (c : ℝ) (p q : Space) : dot h x (c • p) q = c * dot h x p q := by
  simp only [dot, PiLp.smul_apply, smul_eq_mul, Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
lemma dot_sub_r (x : Pt) (p q q' : Space) : dot h x p (q - q') = dot h x p q - dot h x p q' := by simp only [dot, PiLp.sub_apply, mul_sub, Finset.sum_sub_distrib]
lemma dot_sub_l (x : Pt) (p p' q : Space) : dot h x (p - p') q = dot h x p q - dot h x p' q := by simp only [dot, PiLp.sub_apply, mul_sub, sub_mul, Finset.sum_sub_distrib]
lemma dot_zero_l (x : Pt) (q : Space) : dot h x 0 q = 0 := by simp [dot]
lemma dot_zero_r (x : Pt) (q : Space) : dot h x q 0 = 0 := by simp [dot]
lemma dot_pos (H : Shape L h) (x : Pt) {p : Space} (hp : p ≠ 0) : 0 < dot h x p p := by
  have k := (H.pos x).inv.dotProduct_mulVec_pos (x := fun i => p i) (fun h0 => hp (by ext i; exact congrFun h0 i))
  refine k.trans_eq ?_
  simp only [dotProduct, Matrix.mulVec, star_trivial, Pi.star_apply, dot, Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
lemma dot_nn (H : Shape L h) (x : Pt) (p : Space) : 0 ≤ dot h x p p := by
  by_cases hp : p = 0
  · rw [hp, dot_zero_l]
  · exact (dot_pos H x hp).le
/-- the flat slice and the even clock -/
lemma flat_shape (L : ℝ) : Shape L flat := ⟨fun _ _ => contDiff_const, fun _ _ => rfl, fun _ => Matrix.PosDef.one⟩
lemma alike_rate (L : ℝ) : Rate L alike := ⟨contDiff_const, fun _ _ => rfl, fun _ => one_pos⟩
lemma flat_root (x : Pt) : root flat x = 1 := by simp [root, flat]
lemma flat_dot (x : Pt) (p q : Space) : dot flat x p q = ⟪p, q⟫ := by
  simp only [dot, flat, inv_one, Matrix.one_apply, PiLp.inner_apply]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp [mul_comm]
end shape
end LCC30
