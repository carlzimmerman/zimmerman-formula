import LCC12_Rest
/-! E2 (b): where the clock is at rest with the body, the helper's own equation asks that it spread nowhere. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC12
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6

lemma inv_shift {g : Tab} (d : g.det ≠ 0) (s : g.IsSymm) (h : ∀ i : Fin 3, g 0 i.succ = 0) : (∀ i : Fin 3, g⁻¹ 0 i.succ = 0) ∧ ∀ i : Fin 3, g⁻¹ i.succ 0 = 0 := by
  have u := isUnit_iff_ne_zero.2 d
  have e : ∀ b, g 0 0 * g⁻¹ 0 b = if 0 = b then 1 else 0 := fun b => by
    have m : ∑ a, g 0 a * g⁻¹ a b = if 0 = b then 1 else 0 := by rw [← Matrix.mul_apply, Matrix.mul_nonsing_inv _ u, Matrix.one_apply]
    rw [← m, Fin.sum_univ_succ]; simp only [h, zero_mul, Finset.sum_const_zero, add_zero]
  have n : g 0 0 ≠ 0 := fun z => by have := e 0; rw [z, zero_mul] at this; simp at this
  have a : ∀ i : Fin 3, g⁻¹ 0 i.succ = 0 := fun i => by
    have := e i.succ; rw [ite_eq_right (Fin.succ_ne_zero i).symm] at this; exact (mul_eq_zero.1 this).resolve_left n
  exact ⟨a, fun i => by rw [← s.inv.apply]; exact a i⟩

/-- at rest, without shift, the slices do not expand -/
lemma theta_rest {h : Space → Tab} (hs : ∀ x, (h x).IsSymm) (s0 : ∀ x, ∀ i : Fin 3, h x 0 i.succ = 0) {x : Space} (d : (h x).det ≠ 0) : Theta (h x) (still h x) = 0 := by
  obtain ⟨a, b⟩ := inv_shift d (hs x) (s0 x)
  have si : ∀ i j, (h x)⁻¹ i j = (h x)⁻¹ j i := fun i j => (hs x).inv.apply j i
  have k0 : ∀ i j, still h x 0 i j = 0 := fun _ _ => rfl
  have k1 : ∀ c (i : Fin 3), still h x c 0 i.succ = 0 := fun c i => by
    refine Fin.cases rfl (fun j => ?_) c
    rw [still_succ, show (fun z => h z 0 i.succ) = fun _ => 0 from funext fun z => s0 z i]; simp
  have sk := (calm_still hs x).symm
  have k2 : ∀ c (i : Fin 3), still h x c i.succ 0 = 0 := fun c i => by rw [sk]; exact k1 c i
  generalize still h x = k at *
  unfold Theta clock dinv Gam
  generalize (h x)⁻¹ = I at *
  generalize lapse (h x) = n at *
  have a1 : I 0 1 = 0 := a 0
  have a2 : I 0 2 = 0 := a 1
  have a3 : I 0 3 = 0 := a 2
  have b1 : I 1 0 = 0 := b 0
  have b2 : I 2 0 = 0 := b 1
  have b3 : I 3 0 = 0 := b 2
  have c1 : ∀ c, k c 0 1 = 0 := fun c => k1 c 0
  have c2 : ∀ c, k c 0 2 = 0 := fun c => k1 c 1
  have c3 : ∀ c, k c 0 3 = 0 := fun c => k1 c 2
  have d1 : ∀ c, k c 1 0 = 0 := fun c => k2 c 0
  have d2 : ∀ c, k c 2 0 = 0 := fun c => k2 c 1
  have d3 : ∀ c, k c 3 0 = 0 := fun c => k2 c 2
  simp only [Fin.sum_univ_four, a1, a2, a3, b1, b2, b3, c1, c2, c3, d1, d2, d3, k0]
  ring

lemma vent_cd {l : Space → Space} (hl : ∀ i : Fin 3, ContDiff ℝ 2 fun x => l x i) : ContDiff ℝ 1 (vent l) :=
  ContDiff.sum fun i _ => ((hl i).fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const

lemma coord_cd {n : WithTop ℕ∞} {l : Space → Space} (hl : ContDiff ℝ n l) (i : Fin 3) : ContDiff ℝ n fun x => l x i := (contDiff_piLp 2).1 hl i

lemma vent_add {l V : Space → Space} {x : Space} (hl : ∀ i : Fin 3, DifferentiableAt ℝ (fun x => l x i) x) (hV : ∀ i : Fin 3, DifferentiableAt ℝ (fun x => V x i) x) (t : ℝ) :
    vent (fun x => l x + t • V x) x = vent l x + t * vent V x := by
  unfold vent
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  have e : (fun z => (l z + t • V z) i) = fun z => l z i + t * V z i := funext fun z => by simp
  rw [e, ((hl i).hasFDerivAt.fun_add ((hV i).hasFDerivAt.const_mul t)).fderiv]; simp

lemma vent_supp {V : Space → Space} (hV : Par.Test V) : HasCompactSupport (vent V) := by
  refine HasCompactSupport.intro hV.2.isCompact fun x hx => ?_
  have z : V =ᶠ[𝓝 x] fun _ => 0 := by
    filter_upwards [(isClosed_tsupport V).isOpen_compl.mem_nhds hx] with y hy using image_eq_zero_of_notMem_tsupport hy
  unfold vent
  refine Finset.sum_eq_zero fun i _ => ?_
  have : (fun y => V y i) =ᶠ[𝓝 x] fun _ => 0 := z.mono fun y hy => by simp only [hy]; rfl
  rw [this.fderiv_eq]; simp

/-- a slope t a + t^2 b at the start -/
lemma start (a b : ℝ) : HasDerivAt (fun t : ℝ => t * a + t ^ 2 * b) a 0 := by
  have := ((hasDerivAt_id (0 : ℝ)).mul_const a).fun_add (((hasDerivAt_id (0 : ℝ)).fun_pow 2).mul_const b)
  refine this.congr_deriv ?_; simp

section
variable {c : Par} {n : LCC2.Num} {mu : ℝ} {rb rc u : Space → ℝ} {l : Space → Space} {F : Fields}

/-- how the action begins to change when the helper is changed, where the clock is at rest with the body -/
lemma helper_line (hs : ∀ x, (F.h x).IsSymm) (h1 : ∀ a b, ContDiff ℝ 1 fun x => F.h x a b) (hd : ∀ x, (F.h x).det < 0) (hi : ∀ x, (F.h x)⁻¹ 0 0 < 0)
    (s0 : ∀ x, ∀ i : Fin 3, F.h x 0 i.succ = 0) (hl : ContDiff ℝ 2 l) {V : Space → Space} (hV : Par.Test V) :
    HasDerivAt (fun t : ℝ => ∫ x, (act c n mu rb rc u (fun x => l x + t • V x) F x - act c n mu rb rc u l F x)) (-(3 / (4 * Real.pi * c.G)) * ∫ x, vent l x / vol (F.h x) * vent V x) 0 := by
  have G := c.hG
  have pi := Real.pi_pos
  have l2 := coord_cd hl
  have V2 := coord_cd (hV.1.of_le (show (2 : WithTop ℕ∞) ≤ ∞ by norm_cast))
  have cv := LCC8.vol_cont h1
  have v0 := fun x => (vol_pos (hd x)).ne'
  have cl := (vent_cd l2).continuous
  have cV := (vent_cd V2).continuous
  have sV := vent_supp hV
  have i1 : Integrable fun x => vent l x / vol (F.h x) * vent V x := ((cl.div cv v0).mul cV).integrable_of_hasCompactSupport sV.mul_left
  have i2 : Integrable fun x => vent V x / vol (F.h x) * vent V x := ((cV.div cv v0).mul cV).integrable_of_hasCompactSupport sV.mul_left
  have e : ∀ (t : ℝ) x, act c n mu rb rc u (fun x => l x + t • V x) F x - act c n mu rb rc u l F x =
      t * (-(3 / (4 * Real.pi * c.G)) * (vent l x / vol (F.h x) * vent V x)) + t ^ 2 * (-(3 / (8 * Real.pi * c.G)) * (vent V x / vol (F.h x) * vent V x)) := fun t x => by
    have := v0 x
    unfold act
    rw [aid_eq _ (hd x) (hi x), aid_eq _ (hd x) (hi x), theta_rest hs s0 (hd x).ne, vent_add (fun i => (l2 i).differentiable (by simp) x) (fun i => (V2 i).differentiable (by simp) x)]
    field_simp; ring
  have e2 : (fun t : ℝ => ∫ x, (act c n mu rb rc u (fun x => l x + t • V x) F x - act c n mu rb rc u l F x)) = fun t =>
      t * (-(3 / (4 * Real.pi * c.G)) * ∫ x, vent l x / vol (F.h x) * vent V x) + t ^ 2 * (-(3 / (8 * Real.pi * c.G)) * ∫ x, vent V x / vol (F.h x) * vent V x) := funext fun t => by
    simp only [e]
    rw [integral_add ((i1.const_mul _).const_mul _) ((i2.const_mul _).const_mul _)]
    simp only [integral_const_mul]
  rw [e2]; exact start _ _
end

/-- no slope along any of the three sides: no slope at all -/
lemma flat_fd {w : Space → ℝ} (h : ∀ x, ∀ i : Fin 3, fderiv ℝ w x (EuclideanSpace.single i 1) = 0) (x : Space) : fderiv ℝ w x = 0 := by
  have g : gradient w x = 0 := by ext i; rw [← grad_coord, h]; rfl
  exact (InnerProductSpace.toDual ℝ Space).symm.map_eq_zero_iff.1 g

/-- what gives nothing with the slopes of any change is the same everywhere -/
lemma same_all {w : Space → ℝ} (hw : ContDiff ℝ 1 w) (h : ∀ (f : Space → ℝ) (i : Fin 3), Par.Test f → ∫ x, w x * fderiv ℝ f x (EuclideanSpace.single i 1) = 0) : ∀ x, w x = w 0 := by
  have z : ∀ x, ∀ i : Fin 3, fderiv ℝ w x (EuclideanSpace.single i 1) = 0 := fun x i => by
    have c : Continuous fun x => fderiv ℝ w x (EuclideanSpace.single i 1) := (hw.continuous_fderiv (by simp)).clm_apply continuous_const
    have a := ae_eq_zero_of_integral_contDiff_smul_eq_zero (μ := (volume : Measure Space)) c.locallyIntegrable fun f f1 f2 => by
      have p := (parts (f1.of_le (by simp)) f2 hw (EuclideanSpace.single i 1)).2.2
      simp only [smul_eq_mul]; rw [p, neg_eq_zero, ← h f i ⟨f1, f2⟩]
      exact integral_congr_ae (ae_of_all _ fun x => mul_comm _ _)
    exact congrFun ((Continuous.ae_eq_iff_eq volume c continuous_const).1 a) x
  exact fun x => is_const_of_fderiv_eq_zero (hw.differentiable (by simp)) (flat_fd z) x 0

lemma vent_one (f : Space → ℝ) (i : Fin 3) (x : Space) : vent (fun x => f x • EuclideanSpace.single i (1 : ℝ)) x = fderiv ℝ f x (EuclideanSpace.single i 1) := by
  unfold vent
  rw [Finset.sum_eq_single i (fun j _ hj => ?_) (by simp)]
  · congr 2; funext z; simp
  · have : (fun z => (f z • EuclideanSpace.single i (1 : ℝ)) j) = fun _ => 0 := funext fun z => by simp [hj]
    rw [this]; simp

lemma test_one {f : Space → ℝ} (hf : Par.Test f) (i : Fin 3) : Par.Test fun x => f x • EuclideanSpace.single i (1 : ℝ) := ⟨hf.1.smul contDiff_const, hf.2.smul_right⟩

theorem e2 : E2 := by
  refine ⟨fun c n mu rb rc u l h => e2a c n mu rb rc u l h, fun c n mu rb rc u l F hs h1 hd hi s0 hv hl hB => ⟨fun H => ?_, fun z V hV => ?_⟩⟩
  · have G := c.hG
    have pi := Real.pi_pos
    obtain ⟨v, v0, hv⟩ := hv
    obtain ⟨B, hB⟩ := hB
    have p := fun x => vol_pos (hd x)
    have cw : ContDiff ℝ 1 fun x => vent l x / vol (F.h x) := (vent_cd (coord_cd hl)).div (contDiff_iff_contDiffAt.2 fun x => cd_vol (fun a b => (h1 a b).contDiffAt) (hd x)) fun x => (p x).ne'
    have s := same_all cw fun f i hf => by
      have a := (helper_line (c := c) (n := n) (mu := mu) (rb := rb) (rc := rc) (u := u) hs h1 hd hi s0 hl (test_one hf i)).unique (H _ (test_one hf i))
      simp only [vent_one] at a
      exact (mul_eq_zero.1 a).resolve_left (neg_ne_zero.2 (by positivity))
    set k := vent l 0 / vol (F.h 0)
    have e : ∀ x, vent l x = k * vol (F.h x) := fun x => (div_eq_iff (p x).ne').1 (s x)
    have l1 := coord_cd (hl.of_le (show (1 : WithTop ℕ∞) ≤ 2 by norm_num))
    have up : k ≤ 0 := by
      by_contra q
      push Not at q
      have := no_even l1 hB (c := k * v) fun x => by rw [e]; exact mul_le_mul_of_nonneg_left (hv x) q.le
      linarith [mul_pos q v0]
    have lo : 0 ≤ k := by
      by_contra q
      push Not at q
      have n1 : ∀ x, vent (fun x => -l x) x = -vent l x := fun x => by
        unfold vent; rw [← Finset.sum_neg_distrib]
        refine Finset.sum_congr rfl fun i _ => ?_
        have : (fun z => (-l z) i) = fun z => -(l z i) := rfl
        rw [this, fderiv_fun_neg]; rfl
      have := no_even (l := fun x => -l x) (fun i => (l1 i).neg) (B := B) (fun x => by rw [norm_neg]; exact hB x) (c := -k * v) fun x => by
        rw [n1, e, ← neg_mul]; exact mul_le_mul_of_nonneg_left (hv x) (by linarith)
      nlinarith [mul_pos (neg_pos.2 q) v0]
    intro x; rw [e, le_antisymm up lo, zero_mul]
  · have := helper_line (c := c) (n := n) (mu := mu) (rb := rb) (rc := rc) (u := u) hs h1 hd hi s0 hl hV
    simpa only [z, zero_div, zero_mul, integral_zero, mul_zero] using this
end LCC12
