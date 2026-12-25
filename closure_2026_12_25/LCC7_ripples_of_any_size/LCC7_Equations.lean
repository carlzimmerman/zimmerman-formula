import LCC7_Vary
import LCC7_Rise
/-! S2: the action allows a ripple if and only if the three equations hold. The slope of the push needs no slope of its own. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC7
open LCC1

section
variable {c : Par} {lam : ℝ} {b : Space} {J : Set ℝ} {F : Plane}

/-- what the push adds, per N dt dz -/
noncomputable def gain (c : Par) (b : Space) (F : Plane) (t z : ℝ) : ℝ := ⟪F.P t z, grade b F t z⟫ - c.W ‖F.P t z‖

lemma act0 (c : Par) (lam : ℝ) (b : Space) (F : Plane) (t z : ℝ) : act c lam 0 b F t z = dt F.T t z * (gain c b F t z - lam / (16 * Real.pi * c.G) * theta F t z ^ 2) := by
  have n : √((F.P t z) 0 ^ 2 + (F.P t z) 1 ^ 2 + (1 - 0 * dz F.T t z ^ 2) * (F.P t z) 2 ^ 2) = ‖F.P t z‖ := by rw [EuclideanSpace.norm_eq]; simp [Fin.sum_univ_three]
  have e : (fun t z => dz F.T t z / √(1 - 0 * dz F.T t z ^ 2)) = dz F.T := by funext t z; simp
  unfold act; rw [n, e]; rfl

lemma grade_cont (hJ : IsOpen J) (h : Smooth J F) : ContinuousOn (fun p : ℝ × ℝ => grade b F p.1 p.2) (J ×ˢ univ) := by
  have := (fine hJ h).s
  exact continuousOn_const.add (this.smul continuousOn_const)

lemma gain_cont (hJ : IsOpen J) (h : Smooth J F) : ContinuousOn (fun p : ℝ × ℝ => gain c b F p.1 p.2) (J ×ˢ univ) :=
  (h.P.inner (grade_cont hJ h)).sub (c.W_cont.comp_continuousOn h.P.norm)

lemma two_cont (h : Smooth J F) : ContinuousOn (fun p : ℝ × ℝ => (F.P p.1 p.2) 2) (J ×ˢ univ) := by have := h.P; unfold Function.uncurry at this; fun_prop

lemma off_strip {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : ℝ → ℝ → E} (hf : Test J f) {p : ℝ × ℝ} (h : p.1 ∉ J) : p ∉ tsupport (Function.uncurry f) := fun k => h (hf.2.2 p k)

lemma out_vec {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : ℝ → ℝ → E} {p : ℝ × ℝ} (h : p ∉ tsupport (Function.uncurry f)) : f p.1 p.2 = 0 := image_eq_zero_of_notMem_tsupport (f := Function.uncurry f) h

/-! ### first changes -/

lemma vary_flux (hJ : IsOpen J) (h : Smooth J F) {V : ℝ → ℝ → Space} (hV : Test J V) :
    HasDerivAt (fun r : ℝ => change c lam b F { F with P := fun t z => F.P t z + r • V t z }) (∫ p : ℝ × ℝ, dt F.T p.1 p.2 * ⟪V p.1 p.2, grade b F p.1 p.2 - c.w (F.P p.1 p.2)⟫) 0 := by
  have hK : IsCompact (tsupport (Function.uncurry V)) := hV.2.1
  have O := strip_open hJ
  have sub : tsupport (Function.uncurry V) ⊆ J ×ˢ univ := fun p hp => ⟨hV.2.2 p hp, mem_univ _⟩
  have o : ∀ p, p ∉ tsupport (Function.uncurry V) → V p.1 p.2 = 0 := fun p hp => out_vec hp
  have cN : ContinuousOn (fun p : ℝ × ℝ => dt F.T p.1 p.2) (J ×ˢ univ) := (fine hJ h).N.continuousOn
  have cV : ContinuousOn (fun p : ℝ × ℝ => V p.1 p.2) (J ×ˢ univ) := hV.1.continuous.continuousOn
  have cP : ContinuousOn (fun p : ℝ × ℝ => F.P p.1 p.2) (J ×ˢ univ) := h.P
  have cg := grade_cont (b := b) hJ h
  have cw : ContinuousOn (fun p : ℝ × ℝ => c.w (F.P p.1 p.2)) (J ×ˢ univ) := c.w_lip.continuous.comp_continuousOn cP
  have e : ∀ (r : ℝ) (p : ℝ × ℝ), act c lam 0 b { F with P := fun t z => F.P t z + r • V t z } p.1 p.2 - act c lam 0 b F p.1 p.2
      = dt F.T p.1 p.2 * (r * ⟪V p.1 p.2, grade b F p.1 p.2⟫ - (c.W ‖F.P p.1 p.2 + r • V p.1 p.2‖ - c.W ‖F.P p.1 p.2‖)) := fun r p => by
    rw [act0, act0]
    show dt F.T p.1 p.2 * (⟪F.P p.1 p.2 + r • V p.1 p.2, grade b F p.1 p.2⟫ - c.W ‖F.P p.1 p.2 + r • V p.1 p.2‖ - lam / (16 * Real.pi * c.G) * theta F p.1 p.2 ^ 2) - _ = _
    unfold gain; rw [inner_add_left, real_inner_smul_left]; ring
  refine first (R := fun r p => act c lam 0 b { F with P := fun t z => F.P t z + r • V t z } p.1 p.2 - act c lam 0 b F p.1 p.2) (q := fun p => |dt F.T p.1 p.2| * (c.K * ‖V p.1 p.2‖ ^ 2)) ?_ ?_ (fun r => ?_) (fun r => rfl) fun r p => ?_
  · have k : ContinuousOn (fun p : ℝ × ℝ => ⟪V p.1 p.2, grade b F p.1 p.2 - c.w (F.P p.1 p.2)⟫) (J ×ˢ univ) := by
      have cd : ContinuousOn (fun p : ℝ × ℝ => grade b F p.1 p.2 - c.w (F.P p.1 p.2)) (J ×ˢ univ) := cg.sub cw
      exact ContinuousOn.inner (𝕜 := ℝ) cV cd
    exact whole_int hK O sub (fun p hp => by rw [o p hp, inner_zero_left, mul_zero]) (cN.mul k)
  · exact (whole_int hK O sub (fun p hp => by rw [o p hp]; simp) (cN.abs.mul (continuousOn_const.mul (cV.norm.pow 2))))
  · simp only [e]
    have k1 : ContinuousOn (fun p : ℝ × ℝ => ‖F.P p.1 p.2 + r • V p.1 p.2‖) (J ×ˢ univ) := by
      have k0 : ContinuousOn (fun p : ℝ × ℝ => F.P p.1 p.2 + r • V p.1 p.2) (J ×ˢ univ) := cP.add (cV.const_smul r)
      exact k0.norm
    have k2 : ContinuousOn (fun p : ℝ × ℝ => c.W ‖F.P p.1 p.2 + r • V p.1 p.2‖) (J ×ˢ univ) := c.W_cont.comp_continuousOn k1
    have k3 : ContinuousOn (fun p : ℝ × ℝ => c.W ‖F.P p.1 p.2‖) (J ×ˢ univ) := c.W_cont.comp_continuousOn cP.norm
    have k4 : ContinuousOn (fun p : ℝ × ℝ => ⟪V p.1 p.2, grade b F p.1 p.2⟫) (J ×ˢ univ) := cV.inner cg
    exact whole_int hK O sub (fun p hp => by rw [o p hp]; simp) (cN.mul ((continuousOn_const.mul k4).sub (k2.sub k3)))
  · simp only [e]
    have := c.W_parabola (F.P p.1 p.2) (V p.1 p.2) r
    rw [show dt F.T p.1 p.2 * (r * ⟪V p.1 p.2, grade b F p.1 p.2⟫ - (c.W ‖F.P p.1 p.2 + r • V p.1 p.2‖ - c.W ‖F.P p.1 p.2‖)) - r * (dt F.T p.1 p.2 * ⟪V p.1 p.2, grade b F p.1 p.2 - c.w (F.P p.1 p.2)⟫)
      = -(dt F.T p.1 p.2 * (c.W ‖F.P p.1 p.2 + r • V p.1 p.2‖ - c.W ‖F.P p.1 p.2‖ - r * ⟪c.w (F.P p.1 p.2), V p.1 p.2⟫)) by rw [inner_sub_right, real_inner_comm (V p.1 p.2) (c.w (F.P p.1 p.2))]; ring,
      abs_neg, abs_mul, mul_assoc]
    exact mul_le_mul_of_nonneg_left this (abs_nonneg _)

lemma vary_potential (hJ : IsOpen J) (h : Smooth J F) {f : ℝ → ℝ → ℝ} (hf : Test J f) :
    HasDerivAt (fun r : ℝ => change c lam b F { F with y := fun t z => F.y t z + r * f t z }) (∫ p : ℝ × ℝ, dz f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2)) 0 := by
  have hK : IsCompact (tsupport (Function.uncurry f)) := hf.2.1
  have e : ∀ r : ℝ, change c lam b F { F with y := fun t z => F.y t z + r * f t z } = r * ∫ p : ℝ × ℝ, dz f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) := fun r => by
    unfold change
    rw [← integral_const_mul]
    refine integral_congr_ae (ae_of_all _ fun p => ?_)
    simp only
    by_cases hp : p.1 ∈ J
    · have d1 := has_dz' ((at_pt hJ h.y hp p.2).differentiableAt (by simp))
      have d2 := has_dz' (hf.1.contDiffAt.differentiableAt (by simp) : DifferentiableAt ℝ (Function.uncurry f) (p.1, p.2))
      have d3 : dz (fun t z => F.y t z + r * f t z) p.1 p.2 = dz F.y p.1 p.2 + r * dz f p.1 p.2 := (d1.add (d2.const_mul r)).deriv
      rw [act0, act0]
      show dt F.T p.1 p.2 * (⟪F.P p.1 p.2, b + dz (fun t z => F.y t z + r * f t z) p.1 p.2 • up⟫ - c.W ‖F.P p.1 p.2‖ - lam / (16 * Real.pi * c.G) * theta F p.1 p.2 ^ 2)
        - dt F.T p.1 p.2 * (⟪F.P p.1 p.2, b + dz F.y p.1 p.2 • up⟫ - c.W ‖F.P p.1 p.2‖ - lam / (16 * Real.pi * c.G) * theta F p.1 p.2 ^ 2) = _
      rw [d3, inner_add_right, inner_add_right, real_inner_smul_right, real_inner_smul_right, inner_up]; ring
    · have k := off_strip hf hp
      rw [near_act c lam 0 b hK.isClosed.isOpen_compl (F := F) (F' := { F with y := fun t z => F.y t z + r * f t z }) (fun q hq => ⟨rfl, by simp only [at_out hq, mul_zero, add_zero], rfl⟩) p k,
        out_dz hK.isClosed (fun q hq => at_out hq) p k]
      ring
  exact (hasDerivAt_mul_const _).congr_of_eventuallyEq (Eventually.of_forall e)

/-- the first change under a change f of the clock's reading -/
noncomputable def clockSlope (c : Par) (lam : ℝ) (b : Space) (F : Plane) (f : ℝ → ℝ → ℝ) (p : ℝ × ℝ) : ℝ :=
  dt f p.1 p.2 * (gain c b F p.1 p.2 - lam / (16 * Real.pi * c.G) * theta F p.1 p.2 ^ 2) - lam / (16 * Real.pi * c.G) * (2 * dt F.T p.1 p.2 * theta F p.1 p.2 * dz (dz f) p.1 p.2)

lemma dzz_cont {f : ℝ → ℝ → ℝ} (h : ContDiff ℝ 2 (Function.uncurry f)) : Continuous (Function.uncurry (dz (dz f))) :=
  on_all (dz_cd isOpen_univ (dz_cd isOpen_univ h.contDiffOn (m := 1) (by norm_num)) (m := 0) (by simp)).continuousOn

lemma vary_clock (hJ : IsOpen J) (h : Smooth J F) {f : ℝ → ℝ → ℝ} (hf : Test J f) :
    HasDerivAt (fun r : ℝ => change c lam b F { F with T := fun t z => F.T t z + r * f t z }) (∫ p : ℝ × ℝ, clockSlope c lam b F f p) 0 := by
  have hK : IsCompact (tsupport (Function.uncurry f)) := hf.2.1
  have O := strip_open hJ
  have sub : tsupport (Function.uncurry f) ⊆ J ×ˢ univ := fun p hp => ⟨hf.2.2 p hp, mem_univ _⟩
  have o1 := out_dt (f := f) hK.isClosed fun p hp => at_out hp
  have o2 := out_dz (f := dz f) hK.isClosed (out_dz (f := f) hK.isClosed fun p hp => at_out hp)
  have fi := fine hJ h
  have cN : ContinuousOn (fun p : ℝ × ℝ => dt F.T p.1 p.2) (J ×ˢ univ) := fi.N.continuousOn
  have cth : ContinuousOn (fun p : ℝ × ℝ => theta F p.1 p.2) (J ×ˢ univ) := fi.th.continuousOn
  have cg := gain_cont (c := c) (b := b) hJ h
  have c1 : ContinuousOn (fun p : ℝ × ℝ => dt f p.1 p.2) (J ×ˢ univ) := (dt_cont (hf.1.of_le (by norm_num))).continuousOn
  have c2 : ContinuousOn (fun p : ℝ × ℝ => dz (dz f) p.1 p.2) (J ×ˢ univ) := (dzz_cont hf.1).continuousOn
  set k := lam / (16 * Real.pi * c.G) with hk
  let B : ℝ × ℝ → ℝ := fun p => -(k * (2 * theta F p.1 p.2 * dt f p.1 p.2 * dz (dz f) p.1 p.2 + dt F.T p.1 p.2 * dz (dz f) p.1 p.2 ^ 2))
  let C : ℝ × ℝ → ℝ := fun p => -(k * (dt f p.1 p.2 * dz (dz f) p.1 p.2 ^ 2))
  have iA : Integrable (clockSlope c lam b F f) := by
    refine (whole_int hK O sub (fun p hp => ?_) ?_)
    · unfold clockSlope; rw [o1 p hp, o2 p hp]; ring
    · unfold clockSlope; rw [← hk]
      exact (c1.mul (cg.sub (continuousOn_const.mul (cth.pow 2)))).sub (continuousOn_const.mul (((continuousOn_const.mul cN).mul cth).mul c2))
  have iB : Integrable B := (whole_int hK O sub (fun p hp => by simp only [B]; rw [o1 p hp, o2 p hp]; ring) (continuousOn_const.mul ((((continuousOn_const.mul cth).mul c1).mul c2).add (cN.mul (c2.pow 2)))).neg)
  have iC : Integrable C := (whole_int hK O sub (fun p hp => by simp only [C]; rw [o1 p hp, o2 p hp]; ring) (continuousOn_const.mul (c1.mul (c2.pow 2))).neg)
  have e : ∀ r : ℝ, change c lam b F { F with T := fun t z => F.T t z + r * f t z } = r * (∫ p, clockSlope c lam b F f p) + r ^ 2 * (∫ p, B p) + r ^ 3 * ∫ p, C p := fun r => by
    have j1 : Integrable fun p => r * clockSlope c lam b F f p := iA.const_mul r
    have j2 : Integrable fun p => r ^ 2 * B p := iB.const_mul _
    have j3 : Integrable fun p => r ^ 3 * C p := iC.const_mul _
    have j4 : Integrable fun p => r * clockSlope c lam b F f p + r ^ 2 * B p := j1.add j2
    unfold change
    rw [← integral_const_mul, ← integral_const_mul, ← integral_const_mul, ← integral_add j1 j2, ← integral_add j4 j3]
    refine integral_congr_ae (ae_of_all _ fun p => ?_)
    show act c lam 0 b { F with T := fun t z => F.T t z + r * f t z } p.1 p.2 - act c lam 0 b F p.1 p.2 = r * clockSlope c lam b F f p + r ^ 2 * B p + r ^ 3 * C p
    by_cases hp : p.1 ∈ J
    · have f2 : ContDiffOn ℝ 2 (Function.uncurry f) (J ×ˢ univ) := hf.1.contDiffOn
      have dT := fun (q : ℝ × ℝ) (hq : q ∈ J ×ˢ (univ : Set ℝ)) => (at_pt hJ h.T hq.1 q.2).differentiableAt (by simp)
      have df := fun (q : ℝ × ℝ) (hq : q ∈ J ×ˢ (univ : Set ℝ)) => (at_pt hJ f2 hq.1 q.2).differentiableAt (by simp)
      have mem : p ∈ J ×ˢ (univ : Set ℝ) := ⟨hp, mem_univ _⟩
      have e1 : dt (fun t z => F.T t z + r * f t z) p.1 p.2 = dt F.T p.1 p.2 + r * dt f p.1 p.2 := ((has_dt' (dT p mem)).add ((has_dt' (df p mem)).const_mul r)).deriv
      have e2 : ∀ q ∈ J ×ˢ (univ : Set ℝ), dz (fun t z => F.T t z + r * f t z) q.1 q.2 = dz F.T q.1 q.2 + r * dz f q.1 q.2 := fun q hq => ((has_dz' (dT q hq)).add ((has_dz' (df q hq)).const_mul r)).deriv
      have g1 := has_dz' ((at_pt hJ (dz_cd hJ h.T (m := 1) (by norm_num)) hp p.2).differentiableAt (by simp))
      have g2 := has_dz' ((at_pt hJ (dz_cd hJ f2 (m := 1) (by norm_num)) hp p.2).differentiableAt (by simp))
      have e3 : theta { F with T := fun t z => F.T t z + r * f t z } p.1 p.2 = theta F p.1 p.2 + r * dz (dz f) p.1 p.2 := by
        unfold theta
        rw [near_dz (g := fun t z => dz F.T t z + r * dz f t z) O e2 p mem]
        exact (g1.add (g2.const_mul r)).deriv
      rw [act0, act0, e3]
      show dt (fun t z => F.T t z + r * f t z) p.1 p.2 * (gain c b F p.1 p.2 - k * _) - _ = _
      rw [e1]; simp only [B, C, clockSlope]; rw [← hk]; ring
    · have n := off_strip hf hp
      rw [near_act c lam 0 b hK.isClosed.isOpen_compl (F := F) (F' := { F with T := fun t z => F.T t z + r * f t z }) (fun q hq => ⟨by simp only [at_out hq, mul_zero, add_zero], rfl, rfl⟩) p n]
      simp only [B, C, clockSlope]; rw [o1 p n, o2 p n]; ring
  have d : HasDerivAt (fun r : ℝ => r * (∫ p, clockSlope c lam b F f p) + r ^ 2 * (∫ p, B p) + r ^ 3 * ∫ p, C p) (∫ p, clockSlope c lam b F f p) 0 := by
    refine (((hasDerivAt_id (0 : ℝ)).mul_const _).add ((hasDerivAt_pow 2 (0 : ℝ)).mul_const _)).add ((hasDerivAt_pow 3 (0 : ℝ)).mul_const _) |>.congr_deriv ?_
    simp
  exact d.congr_of_eventuallyEq (Eventually.of_forall e)

/-! ### the push's part of the clock's equation, with no slope of the slope -/

/-- a change of the reading, given by its size in proper time -/
lemma test_mul (hJ : IsOpen J) (h : Smooth J F) {f : ℝ → ℝ → ℝ} (hf : Test J f) : Test J fun t z => dt F.T t z * f t z := by
  have hK : IsCompact (tsupport (Function.uncurry f)) := hf.2.1
  have o : ∀ p : ℝ × ℝ, p ∉ tsupport (Function.uncurry f) → dt F.T p.1 p.2 * f p.1 p.2 = 0 := fun p hp => by rw [at_out hp, mul_zero]
  exact test_of hK hf.2.2 (glue (g := fun p : ℝ × ℝ => dt F.T p.1 p.2 * f p.1 p.2) hK.isClosed (strip_open hJ) (fun p hp => ⟨hf.2.2 p hp, mem_univ _⟩) o ((fine hJ h).N.mul hf.1.contDiffOn)) o

lemma weak_up (hJ : IsOpen J) (h : Smooth J F) (pu : ∀ t ∈ J, ∀ z, grade b F t z = c.w (F.P t z)) (fl : ∀ t ∈ J, ∀ z z', dt F.T t z * (F.P t z) 2 = dt F.T t z' * (F.P t z') 2)
    (run : ∀ t ∈ J, ∀ z, 0 < dt F.T t z) {f : ℝ → ℝ → ℝ} (hf : Test J f) (f0 : ∀ t z, 0 ≤ f t z) :
    ∫ p : ℝ × ℝ, dt (fun t z => dt F.T t z * f t z) p.1 p.2 * gain c b F p.1 p.2 = ∫ p : ℝ × ℝ, dz f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * dt F.y p.1 p.2 := by
  set x : ℝ → ℝ → ℝ := fun t z => dt F.T t z * f t z with hx
  have tx : Test J x := test_mul hJ h hf
  have fi := fine hJ h
  set K := tsupport (Function.uncurry f) with hKd
  have hK : IsCompact K := hf.2.1
  have O := strip_open hJ
  have o0 : ∀ p : ℝ × ℝ, p ∉ K → f p.1 p.2 = 0 := fun p hp => at_out hp
  have o1 : ∀ p : ℝ × ℝ, p ∉ K → x p.1 p.2 = 0 := fun p hp => by simp only [hx, o0 p hp, mul_zero]
  have o2 := out_dz hK.isClosed o0
  have o3 := out_dt hK.isClosed o1
  have cN : ContinuousOn (fun p : ℝ × ℝ => dt F.T p.1 p.2) (J ×ˢ univ) := fi.N.continuousOn
  have cP := two_cont h
  have cg := gain_cont (c := c) (b := b) hJ h
  have cfz : Continuous fun p : ℝ × ℝ => dz f p.1 p.2 := dz_cont (hf.1.of_le (by norm_num))
  have cf : Continuous fun p : ℝ × ℝ => f p.1 p.2 := hf.1.continuous
  have cx : Continuous fun p : ℝ × ℝ => x p.1 p.2 := tx.1.continuous
  have cxt : Continuous fun p : ℝ × ℝ => dt x p.1 p.2 := dt_cont (tx.1.of_le (by norm_num))
  have cy : ContinuousOn (fun p : ℝ × ℝ => F.y p.1 p.2) (J ×ˢ univ) := h.y.continuousOn
  have cyt : ContinuousOn (fun p : ℝ × ℝ => dt F.y p.1 p.2) (J ×ˢ univ) := fi.yt
  have cs : ContinuousOn (fun p : ℝ × ℝ => dz F.y p.1 p.2) (J ×ˢ univ) := fi.s
  -- room for a shift in time
  have K1 : IsCompact (Prod.fst '' K) := hK.image continuous_fst
  obtain ⟨r, r0, hr⟩ := K1.exists_cthickening_subset_open hJ (by rintro _ ⟨p, hp, rfl⟩; exact hf.2.2 p hp)
  have room : ∀ p ∈ K, ∀ u ∈ Metric.closedBall (0 : ℝ) r, p.1 + u ∈ Metric.cthickening r (Prod.fst '' K) := fun p hp u hu =>
    Metric.mem_cthickening_of_dist_le _ p.1 _ _ ⟨p, hp, rfl⟩ (by rw [Real.dist_eq, add_sub_cancel_left]; simpa using hu)
  have m0 : (0 : ℝ) ∈ Metric.closedBall (0 : ℝ) r := Metric.mem_closedBall_self r0.le
  -- the two sums, moved in time
  let A : ℝ → ℝ := fun u => ∫ p : ℝ × ℝ, x (p.1 - u) p.2 * gain c b F p.1 p.2
  let E : ℝ → ℝ := fun u => ∫ p : ℝ × ℝ, dz f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * F.y (p.1 + u) p.2
  have dA : HasDerivAt A (∫ p : ℝ × ℝ, -dt x (p.1 - 0) p.2 * gain c b F p.1 p.2) 0 := by
    refine under (G := fun u p => x (p.1 - u) p.2 * gain c b F p.1 p.2) (G' := fun u p => -dt x (p.1 - u) p.2 * gain c b F p.1 p.2) (C := Metric.cthickening r (Prod.fst '' K) ×ˢ (Prod.snd '' K)) r0
      (K1.cthickening.prod (hK.image continuous_snd)) ?_ ?_ (fun u hu p hp => ?_) fun u hu p hp => ?_
    · have k : ContinuousOn (fun q : ℝ × (ℝ × ℝ) => gain c b F q.2.1 q.2.2) (Metric.closedBall 0 r ×ˢ (Metric.cthickening r (Prod.fst '' K) ×ˢ (Prod.snd '' K))) := cg.comp continuousOn_snd fun q hq => ⟨hr hq.2.1, mem_univ _⟩
      exact (cx.comp (f := fun q : ℝ × (ℝ × ℝ) => (q.2.1 - q.1, q.2.2)) (by fun_prop)).continuousOn.mul k
    · have k : ContinuousOn (fun q : ℝ × (ℝ × ℝ) => gain c b F q.2.1 q.2.2) (Metric.closedBall 0 r ×ˢ (Metric.cthickening r (Prod.fst '' K) ×ˢ (Prod.snd '' K))) := cg.comp continuousOn_snd fun q hq => ⟨hr hq.2.1, mem_univ _⟩
      exact (cxt.comp (f := fun q : ℝ × (ℝ × ℝ) => (q.2.1 - q.1, q.2.2)) (by fun_prop)).neg.continuousOn.mul k
    · have k : (p.1 - u, p.2) ∉ K := fun k => hp ⟨by have := room _ k u hu; simpa using this, ⟨_, k, rfl⟩⟩
      constructor
      · rw [show x (p.1 - u) p.2 = 0 from o1 _ k, zero_mul]
      · rw [show dt x (p.1 - u) p.2 = 0 from o3 _ k, neg_zero, zero_mul]
    · have := has_dt' (tx.1.contDiffAt.differentiableAt (by simp) : DifferentiableAt ℝ (Function.uncurry x) (p.1 - u, p.2))
      exact (this.comp_const_sub p.1 u).mul_const _
  have dE : HasDerivAt E (∫ p : ℝ × ℝ, dz f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * dt F.y (p.1 + 0) p.2) 0 := by
    have mv : MapsTo (fun q : ℝ × (ℝ × ℝ) => (q.2.1 + q.1, q.2.2)) (Metric.closedBall 0 r ×ˢ K) (J ×ˢ univ) := fun q hq => ⟨hr (room q.2 hq.2 q.1 hq.1), mem_univ _⟩
    have kk : ContinuousOn (fun q : ℝ × (ℝ × ℝ) => dz f q.2.1 q.2.2 * (dt F.T q.2.1 q.2.2 * (F.P q.2.1 q.2.2) 2)) (Metric.closedBall 0 r ×ˢ K) :=
      (cfz.continuousOn.mul (cN.mul cP)).comp continuousOn_snd fun q hq => ⟨hf.2.2 _ hq.2, mem_univ _⟩
    refine under (G := fun u p => dz f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * F.y (p.1 + u) p.2) (G' := fun u p => dz f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * dt F.y (p.1 + u) p.2) (C := K) r0 hK
      (kk.mul (cy.comp (f := fun q : ℝ × (ℝ × ℝ) => (q.2.1 + q.1, q.2.2)) (by fun_prop) mv)) (kk.mul (cyt.comp (f := fun q : ℝ × (ℝ × ℝ) => (q.2.1 + q.1, q.2.2)) (by fun_prop) mv))
      (fun u _ p hp => ⟨by rw [o2 p hp]; ring, by rw [o2 p hp]; ring⟩) fun u hu p hp => ?_
    have := has_dt' ((at_pt hJ h.y (hr (room p hp u hu)) p.2).differentiableAt (by simp))
    exact (this.comp_const_add p.1 u).const_mul _
  -- together they are least at no shift
  let I : ℝ → ℝ × ℝ → ℝ := fun u p => x p.1 p.2 * (gain c b F (p.1 + u) p.2 - (F.P p.1 p.2) 2 * dz F.y (p.1 + u) p.2)
  have both : ∀ u ∈ Metric.closedBall (0 : ℝ) r, Integrable (I u) ∧ A u + E u = ∫ p, I u p := fun u hu => by
    have Uo : IsOpen (J ×ˢ (univ : Set ℝ) ∩ (fun p : ℝ × ℝ => (p.1 + u, p.2)) ⁻¹' (J ×ˢ univ)) := O.inter (O.preimage (by fun_prop))
    have Us : K ⊆ J ×ˢ (univ : Set ℝ) ∩ (fun p : ℝ × ℝ => (p.1 + u, p.2)) ⁻¹' (J ×ˢ univ) := fun p hp => ⟨⟨hf.2.2 p hp, mem_univ _⟩, ⟨hr (room p hp u hu), mem_univ _⟩⟩
    have mv : MapsTo (fun p : ℝ × ℝ => (p.1 + u, p.2)) (J ×ˢ (univ : Set ℝ) ∩ (fun p : ℝ × ℝ => (p.1 + u, p.2)) ⁻¹' (J ×ˢ univ)) (J ×ˢ univ) := fun p hp => hp.2
    have sh : Continuous fun p : ℝ × ℝ => (p.1 + u, p.2) := by fun_prop
    have g' := cg.comp sh.continuousOn mv
    have s' := cs.comp sh.continuousOn mv
    have y' := cy.comp sh.continuousOn mv
    have NP := (cN.mul cP).mono (inter_subset_left (t := (fun p : ℝ × ℝ => (p.1 + u, p.2)) ⁻¹' (J ×ˢ univ)))
    have i1 : Integrable fun p : ℝ × ℝ => x p.1 p.2 * gain c b F (p.1 + u) p.2 := (whole_int hK Uo Us (fun p hp => by rw [o1 p hp, zero_mul]) (cx.continuousOn.mul g'))
    have i2 : Integrable fun p : ℝ × ℝ => dz f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * F.y (p.1 + u) p.2 := (whole_int hK Uo Us (fun p hp => by rw [o2 p hp]; ring) ((cfz.continuousOn.mul NP).mul y'))
    have i3 : Integrable fun p : ℝ × ℝ => f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * dz F.y (p.1 + u) p.2 := (whole_int hK Uo Us (fun p hp => by rw [o0 p hp]; ring) ((cf.continuousOn.mul NP).mul s'))
    have eI : I u = fun p : ℝ × ℝ => x p.1 p.2 * gain c b F (p.1 + u) p.2 - f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * dz F.y (p.1 + u) p.2 := funext fun p => by simp only [I, hx]; ring
    have eA : A u = ∫ p : ℝ × ℝ, x p.1 p.2 * gain c b F (p.1 + u) p.2 := by
      simp only [A]
      rw [← integral_add_right_eq_self (fun p : ℝ × ℝ => x (p.1 - u) p.2 * gain c b F p.1 p.2) (u, (0 : ℝ))]; simp
    have z : ∫ p : ℝ × ℝ, (dz f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * F.y (p.1 + u) p.2 + f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * dz F.y (p.1 + u) p.2) = 0 := by
      obtain ⟨c1, c2, -⟩ := whole (g := fun p : ℝ × ℝ => dz f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * F.y (p.1 + u) p.2 + f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * dz F.y (p.1 + u) p.2) hK Uo Us
        (fun p hp => by rw [o0 p hp, o2 p hp]; ring) (((cfz.continuousOn.mul NP).mul y').add ((cf.continuousOn.mul NP).mul s'))
      refine flat_z (m := fun t z => f t z * F.y (t + u) z * (dt F.T t 0 * (F.P t 0) 2))
        (d := fun t z => dz f t z * (dt F.T t z * (F.P t z) 2) * F.y (t + u) z + f t z * (dt F.T t z * (F.P t z) 2) * dz F.y (t + u) z) c1 c2 (fun t => ((slice_supp hK o0 t).mul_right).mul_right) fun t z => ?_
      by_cases ht : t ∈ Prod.fst '' K
      · obtain ⟨p, hp, rfl⟩ := ht
        have a1 := has_dz' (hf.1.contDiffAt.differentiableAt (by simp) : DifferentiableAt ℝ (Function.uncurry f) (p.1, z))
        have a2 := has_dz' ((at_pt hJ h.y (hr (room p hp u hu)) z).differentiableAt (by simp))
        refine ((a1.mul a2).mul_const _).congr_deriv ?_
        rw [fl p.1 (hf.2.2 p hp) z 0]; ring
      · have n : ∀ z, (t, z) ∉ K := fun z k => ht ⟨(t, z), k, rfl⟩
        have e1 : (fun z => f t z * F.y (t + u) z * (dt F.T t 0 * (F.P t 0) 2)) = fun _ => 0 := funext fun z => by rw [show f t z = 0 from o0 _ (n z)]; ring
        rw [e1, show f t z = 0 from o0 _ (n z), show dz f t z = 0 from o2 _ (n z)]
        exact (hasDerivAt_const z (0 : ℝ)).congr_deriv (by ring)
    rw [integral_add i2 i3] at z
    refine ⟨by rw [eI]; exact i1.sub i3, ?_⟩
    rw [eA, eI, integral_sub i1 i3]
    show _ + (∫ p : ℝ × ℝ, dz f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * F.y (p.1 + u) p.2) = _
    linarith
  have least : IsLocalMin (fun u => A u + E u) 0 := by
    filter_upwards [Metric.closedBall_mem_nhds (0 : ℝ) r0] with u hu
    rw [(both u hu).2, (both 0 m0).2]
    refine integral_mono (both 0 m0).1 (both u hu).1 fun p => ?_
    simp only [I, add_zero]
    by_cases hp : p ∈ K
    · have ht := hf.2.2 p hp
      refine mul_le_mul_of_nonneg_left ?_ (mul_nonneg (run _ ht _).le (f0 _ _))
      have w := c.W_below (F.P (p.1 + u) p.2) (F.P p.1 p.2)
      rw [← pu _ (hr (room p hp u hu)) p.2, inner_sub_right, real_inner_comm, real_inner_comm (F.P (p.1 + u) p.2)] at w
      have e1 : ⟪F.P p.1 p.2, grade b F p.1 p.2⟫ = ⟪F.P p.1 p.2, b⟫ + dz F.y p.1 p.2 * (F.P p.1 p.2) 2 := by unfold grade; rw [inner_add_right, real_inner_smul_right, inner_up]
      have e2 : ⟪F.P p.1 p.2, grade b F (p.1 + u) p.2⟫ = ⟪F.P p.1 p.2, b⟫ + dz F.y (p.1 + u) p.2 * (F.P p.1 p.2) 2 := by unfold grade; rw [inner_add_right, real_inner_smul_right, inner_up]
      unfold gain; rw [e1]; rw [e2] at w; linarith
    · rw [o1 p hp, zero_mul, zero_mul]
  have key := least.hasDerivAt_eq_zero (dA.add dE)
  simp only [sub_zero, add_zero, neg_mul, integral_neg] at key
  linarith

lemma weak (hJ : IsOpen J) (h : Smooth J F) (pu : ∀ t ∈ J, ∀ z, grade b F t z = c.w (F.P t z)) (fl : ∀ t ∈ J, ∀ z z', dt F.T t z * (F.P t z) 2 = dt F.T t z' * (F.P t z') 2)
    (run : ∀ t ∈ J, ∀ z, 0 < dt F.T t z) {f : ℝ → ℝ → ℝ} (hf : Test J f) :
    ∫ p : ℝ × ℝ, dt (fun t z => dt F.T t z * f t z) p.1 p.2 * gain c b F p.1 p.2 = ∫ p : ℝ × ℝ, dz f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * dt F.y p.1 p.2 := by
  have hK : IsCompact (tsupport (Function.uncurry f)) := hf.2.1
  obtain ⟨x, tx, x1⟩ := plateau hJ hK hf.2.2
  have hKx : IsCompact (tsupport (Function.uncurry x)) := tx.2.1
  have fi := fine hJ h
  -- f is a quarter of the difference of two squares
  have sq : ∀ s : ℝ, Test J fun t z => (f t z + s * x t z) ^ 2 := fun s => by
    refine test_of (hK.union hKx) (fun p hp => hp.elim (hf.2.2 p) (tx.2.2 p)) ((hf.1.add (contDiff_const.mul tx.1)).pow 2) fun p hp => ?_
    rw [at_out fun k => hp (Or.inl k), at_out fun k => hp (Or.inr k)]; ring
  have fe : ∀ t z, f t z = 1 / 4 * ((f t z + 1 * x t z) ^ 2 - (f t z + (-1) * x t z) ^ 2) := fun t z => by
    have : f t z * x t z = f t z := by
      by_cases k : (t, z) ∈ tsupport (Function.uncurry f)
      · rw [x1 _ k, mul_one]
      · rw [show f t z = 0 from at_out k, zero_mul]
    linear_combination -this
  have cN : ContinuousOn (fun p : ℝ × ℝ => dt F.T p.1 p.2) (J ×ˢ univ) := fi.N.continuousOn
  have both : ∀ g : ℝ → ℝ → ℝ, Test J g → Integrable (fun p : ℝ × ℝ => dt (fun t z => dt F.T t z * g t z) p.1 p.2 * gain c b F p.1 p.2) ∧
      Integrable fun p : ℝ × ℝ => dz g p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * dt F.y p.1 p.2 := fun g hg => by
    have kg : IsCompact (tsupport (Function.uncurry g)) := hg.2.1
    have o := fun (p : ℝ × ℝ) (hp : p ∉ tsupport (Function.uncurry g)) => at_out hp
    have sub : tsupport (Function.uncurry g) ⊆ J ×ˢ univ := fun p hp => ⟨hg.2.2 p hp, mem_univ _⟩
    refine ⟨(whole_int kg (strip_open hJ) sub (fun p hp => ?_) ((dt_cont ((test_mul hJ h hg).1.of_le (by norm_num))).continuousOn.mul (gain_cont hJ h))),
      (whole_int kg (strip_open hJ) sub (fun p hp => ?_) (((dz_cont (hg.1.of_le (by norm_num))).continuousOn.mul (cN.mul (two_cont h))).mul fi.yt))⟩
    · show dt (fun t z => dt F.T t z * g t z) p.1 p.2 * _ = 0
      rw [out_dt kg.isClosed (fun q hq => by simp only [o q hq, mul_zero]) p hp, zero_mul]
    · show dz g p.1 p.2 * _ * _ = 0
      rw [out_dz kg.isClosed o p hp]; ring
  have w1 := weak_up hJ h pu fl run (sq 1) fun _ _ => sq_nonneg _
  have w2 := weak_up hJ h pu fl run (sq (-1)) fun _ _ => sq_nonneg _
  obtain ⟨i1, j1⟩ := both _ (sq 1)
  obtain ⟨i2, j2⟩ := both _ (sq (-1))
  set g1 : ℝ → ℝ → ℝ := fun t z => (f t z + 1 * x t z) ^ 2 with hg1
  set g2 : ℝ → ℝ → ℝ := fun t z => (f t z + (-1) * x t z) ^ 2 with hg2
  have df : ∀ g : ℝ → ℝ → ℝ, Test J g → ∀ p : ℝ × ℝ, DifferentiableAt ℝ (Function.uncurry g) (p.1, p.2) := fun g hg p => hg.1.contDiffAt.differentiableAt (by simp)
  have e1 : ∀ p : ℝ × ℝ, dt (fun t z => dt F.T t z * f t z) p.1 p.2 = 1 / 4 * (dt (fun t z => dt F.T t z * g1 t z) p.1 p.2 - dt (fun t z => dt F.T t z * g2 t z) p.1 p.2) := fun p => by
    have d := ((has_dt' (df _ (test_mul hJ h (sq 1)) p)).sub (has_dt' (df _ (test_mul hJ h (sq (-1))) p))).const_mul (1 / 4)
    have : (fun t z => dt F.T t z * f t z) = fun t z => 1 / 4 * (dt F.T t z * g1 t z - dt F.T t z * g2 t z) := by funext t z; rw [fe t z]; simp only [hg1, hg2]; ring
    rw [this]; exact d.deriv
  have e2 : ∀ p : ℝ × ℝ, dz f p.1 p.2 = 1 / 4 * (dz g1 p.1 p.2 - dz g2 p.1 p.2) := fun p => by
    have d := ((has_dz' (df _ (sq 1) p)).sub (has_dz' (df _ (sq (-1)) p))).const_mul (1 / 4)
    have : f = fun t z => 1 / 4 * (g1 t z - g2 t z) := by funext t z; exact fe t z
    rw [show dz f p.1 p.2 = dz (fun t z => 1 / 4 * (g1 t z - g2 t z)) p.1 p.2 by rw [← this]]; exact d.deriv
  have l : ∫ p : ℝ × ℝ, dt (fun t z => dt F.T t z * f t z) p.1 p.2 * gain c b F p.1 p.2 = 1 / 4 * ((∫ p : ℝ × ℝ, dt (fun t z => dt F.T t z * g1 t z) p.1 p.2 * gain c b F p.1 p.2)
      - ∫ p : ℝ × ℝ, dt (fun t z => dt F.T t z * g2 t z) p.1 p.2 * gain c b F p.1 p.2) := by
    rw [← integral_sub i1 i2, ← integral_const_mul]; exact integral_congr_ae (ae_of_all _ fun p => by simp only [e1]; ring)
  have m : ∫ p : ℝ × ℝ, dz f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * dt F.y p.1 p.2 = 1 / 4 * ((∫ p : ℝ × ℝ, dz g1 p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * dt F.y p.1 p.2)
      - ∫ p : ℝ × ℝ, dz g2 p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * dt F.y p.1 p.2) := by
    rw [← integral_sub j1 j2, ← integral_const_mul]; exact integral_congr_ae (ae_of_all _ fun p => by simp only [e2]; ring)
  rw [l, m, w1, w2]

/-- the clock's first change, by parts -/
lemma clock_parts (hJ : IsOpen J) (h : Smooth J F) (pu : ∀ t ∈ J, ∀ z, grade b F t z = c.w (F.P t z)) (fl : ∀ t ∈ J, ∀ z z', dt F.T t z * (F.P t z) 2 = dt F.T t z' * (F.P t z') 2)
    (run : ∀ t ∈ J, ∀ z, 0 < dt F.T t z) {f : ℝ → ℝ → ℝ} (hf : Test J f) :
    ∫ p : ℝ × ℝ, clockSlope c lam b F (fun t z => dt F.T t z * f t z) p
      = ∫ p : ℝ × ℝ, dz f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2 * dt F.y p.1 p.2 + lam / (8 * Real.pi * c.G) * dt F.T p.1 p.2 ^ 2 * dz (theta F) p.1 p.2) := by
  have hK : IsCompact (tsupport (Function.uncurry f)) := hf.2.1
  have fi := fine hJ h
  have O := strip_open hJ
  have sub : tsupport (Function.uncurry f) ⊆ J ×ˢ univ := fun p hp => ⟨hf.2.2 p hp, mem_univ _⟩
  have o0 : ∀ p : ℝ × ℝ, p ∉ tsupport (Function.uncurry f) → f p.1 p.2 = 0 := fun p hp => at_out hp
  have o1 := out_dz hK.isClosed o0
  set x : ℝ → ℝ → ℝ := fun t z => dt F.T t z * f t z with hx
  have tx : Test J x := test_mul hJ h hf
  have ox : ∀ p : ℝ × ℝ, p ∉ tsupport (Function.uncurry f) → x p.1 p.2 = 0 := fun p hp => by simp only [hx, o0 p hp, mul_zero]
  have oxt := out_dt hK.isClosed ox
  have oxz := out_dz hK.isClosed (out_dz hK.isClosed ox)
  have N1 : ContDiffOn ℝ 1 (Function.uncurry (dt F.T)) (J ×ˢ univ) := fi.N.of_le (by norm_num)
  have fz1 : ContDiffOn ℝ 1 (Function.uncurry (dz f)) (J ×ˢ univ) := dz_cd hJ hf.1.contDiffOn (by norm_num)
  let u1 : ℝ → ℝ → ℝ := fun t z => x t z * theta F t z ^ 2
  let u2 : ℝ → ℝ → ℝ := fun t z => 2 * dt F.T t z ^ 2 * theta F t z * dz f t z
  have h1 : ContDiff ℝ 1 (Function.uncurry u1) := glue hK.isClosed O sub (fun p hp => by show x p.1 p.2 * _ = 0; rw [ox p hp, zero_mul]) ((tx.1.of_le (by norm_num)).contDiffOn.mul (fi.th.pow 2))
  have h2 : ContDiff ℝ 1 (Function.uncurry u2) := glue hK.isClosed O sub (fun p hp => by show _ * dz f p.1 p.2 = 0; rw [o1 p hp, mul_zero]) (((contDiffOn_const.mul (N1.pow 2)).mul fi.th).mul fz1)
  have t1 := total_t h1 hK fun p hp => by show x p.1 p.2 * _ = 0; rw [ox p hp, zero_mul]
  have t2 := total_z h2 hK fun p hp => by show _ * dz f p.1 p.2 = 0; rw [o1 p hp, mul_zero]
  have ou1 := out_dt (f := u1) hK.isClosed fun p hp => by show x p.1 p.2 * _ = 0; rw [ox p hp, zero_mul]
  have ou2 := out_dz (f := u2) hK.isClosed fun p hp => by show _ * dz f p.1 p.2 = 0; rw [o1 p hp, mul_zero]
  have cN : ContinuousOn (fun p : ℝ × ℝ => dt F.T p.1 p.2) (J ×ˢ univ) := fi.N.continuousOn
  have cth' : ContinuousOn (fun p : ℝ × ℝ => dz (theta F) p.1 p.2) (J ×ˢ univ) := (dz_cd hJ fi.th (m := 0) (by simp)).continuousOn
  have cfz : ContinuousOn (fun p : ℝ × ℝ => dz f p.1 p.2) (J ×ˢ univ) := fz1.continuousOn
  have i1 : Integrable fun p : ℝ × ℝ => dt x p.1 p.2 * gain c b F p.1 p.2 := (whole_int hK O sub (fun p hp => by rw [oxt p hp, zero_mul]) ((dt_cont (tx.1.of_le (by norm_num))).continuousOn.mul (gain_cont hJ h)))
  have i2 : Integrable fun p : ℝ × ℝ => dz f p.1 p.2 * (dt F.T p.1 p.2 ^ 2 * dz (theta F) p.1 p.2) := (whole_int hK O sub (fun p hp => by rw [o1 p hp, zero_mul]) (cfz.mul ((cN.pow 2).mul cth')))
  have i3 : Integrable fun p : ℝ × ℝ => dz f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * dt F.y p.1 p.2 := (whole_int hK O sub (fun p hp => by rw [o1 p hp]; ring) ((cfz.mul (cN.mul (two_cont h))).mul fi.yt))
  have i4 : Integrable fun p : ℝ × ℝ => dt u1 p.1 p.2 := (whole_int hK O sub ou1 (dt_cont h1).continuousOn)
  have i5 : Integrable fun p : ℝ × ℝ => dz u2 p.1 p.2 := (whole_int hK O sub ou2 (dz_cont h2).continuousOn)
  -- place by place
  have pt : ∀ p : ℝ × ℝ, dt x p.1 p.2 * theta F p.1 p.2 ^ 2 + 2 * dt F.T p.1 p.2 * theta F p.1 p.2 * dz (dz x) p.1 p.2 + 2 * (dz f p.1 p.2 * (dt F.T p.1 p.2 ^ 2 * dz (theta F) p.1 p.2)) = dt u1 p.1 p.2 + dz u2 p.1 p.2 := fun p => by
    by_cases hp : p ∈ tsupport (Function.uncurry f)
    · have ht := hf.2.2 p hp
      have mem := sub hp
      have dN := fun (q : ℝ × ℝ) (hq : q ∈ J ×ˢ (univ : Set ℝ)) => has_dz' ((at_pt hJ fi.N hq.1 q.2).differentiableAt (by simp))
      have df := fun (q : ℝ × ℝ) => has_dz' (hf.1.contDiffAt.differentiableAt (by simp) : DifferentiableAt ℝ (Function.uncurry f) (q.1, q.2))
      have dth := (at_pt hJ fi.th ht p.2).differentiableAt (by simp)
      have dNz := has_dz' ((at_pt hJ (dz_cd hJ fi.N (m := 1) (by norm_num)) ht p.2).differentiableAt (by simp))
      have dfz := has_dz' ((at_pt hJ fz1 ht p.2).differentiableAt (by simp))
      have a1 : ∀ q ∈ J ×ˢ (univ : Set ℝ), dz x q.1 q.2 = dz (dt F.T) q.1 q.2 * f q.1 q.2 + dt F.T q.1 q.2 * dz f q.1 q.2 := fun q hq => ((dN q hq).mul (df q)).deriv
      have a2 : dz (dz x) p.1 p.2 = dz (dz (dt F.T)) p.1 p.2 * f p.1 p.2 + dz (dt F.T) p.1 p.2 * dz f p.1 p.2 + (dz (dt F.T) p.1 p.2 * dz f p.1 p.2 + dt F.T p.1 p.2 * dz (dz f) p.1 p.2) := by
        rw [near_dz (g := fun t z => dz (dt F.T) t z * f t z + dt F.T t z * dz f t z) O a1 p mem]
        exact ((dNz.mul (df p)).add ((dN p mem).mul dfz)).deriv
      have a3 : dt u1 p.1 p.2 = dt x p.1 p.2 * theta F p.1 p.2 ^ 2 + x p.1 p.2 * (2 * theta F p.1 p.2 * dt (theta F) p.1 p.2) := by
        have d1 := has_dt' (tx.1.contDiffAt.differentiableAt (by simp) : DifferentiableAt ℝ (Function.uncurry x) (p.1, p.2))
        have := (d1.mul ((has_dt' dth).fun_pow 2)).deriv
        refine this.trans ?_
        simp only [Nat.cast_ofNat]; ring
      have a4 : dz u2 p.1 p.2 = (2 * (2 * dt F.T p.1 p.2 * dz (dt F.T) p.1 p.2) * theta F p.1 p.2 + 2 * dt F.T p.1 p.2 ^ 2 * dz (theta F) p.1 p.2) * dz f p.1 p.2 + 2 * dt F.T p.1 p.2 ^ 2 * theta F p.1 p.2 * dz (dz f) p.1 p.2 := by
        have := (((((dN p mem).fun_pow 2).const_mul 2).mul (has_dz' dth)).mul dfz).deriv
        refine this.trans ?_
        simp only [Nat.cast_ofNat, Pi.mul_apply]; ring
      rw [a2, a3, a4, theta_rate hJ h ht]; simp only [hx]; ring
    · rw [ou1 p hp, ou2 p hp, oxt p hp, oxz p hp, o1 p hp]; ring
  have tot : ∫ p : ℝ × ℝ, (dt u1 p.1 p.2 + dz u2 p.1 p.2) = 0 := by rw [integral_add i4 i5, t1, t2, add_zero]
  have w := weak hJ h pu fl run hf
  have k2 : lam / (8 * Real.pi * c.G) = 2 * (lam / (16 * Real.pi * c.G)) := by have := c.hG.ne'; have := Real.pi_pos.ne'; field_simp; ring
  set k := lam / (16 * Real.pi * c.G) with hk
  have el : ∀ p : ℝ × ℝ, clockSlope c lam b F x p = (dt x p.1 p.2 * gain c b F p.1 p.2 + 2 * k * (dz f p.1 p.2 * (dt F.T p.1 p.2 ^ 2 * dz (theta F) p.1 p.2))) - k * (dt u1 p.1 p.2 + dz u2 p.1 p.2) := fun p => by
    rw [← pt p]; unfold clockSlope; rw [← hk]; ring
  have er : ∀ p : ℝ × ℝ, dz f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2 * dt F.y p.1 p.2 + lam / (8 * Real.pi * c.G) * dt F.T p.1 p.2 ^ 2 * dz (theta F) p.1 p.2)
      = dz f p.1 p.2 * (dt F.T p.1 p.2 * (F.P p.1 p.2) 2) * dt F.y p.1 p.2 + 2 * k * (dz f p.1 p.2 * (dt F.T p.1 p.2 ^ 2 * dz (theta F) p.1 p.2)) := fun p => by rw [k2]; ring
  simp only [el, er]
  have j2 : Integrable fun p : ℝ × ℝ => 2 * k * (dz f p.1 p.2 * (dt F.T p.1 p.2 ^ 2 * dz (theta F) p.1 p.2)) := i2.const_mul _
  have j1 : Integrable fun p : ℝ × ℝ => dt x p.1 p.2 * gain c b F p.1 p.2 + 2 * k * (dz f p.1 p.2 * (dt F.T p.1 p.2 ^ 2 * dz (theta F) p.1 p.2)) := i1.add j2
  have j4 : Integrable fun p : ℝ × ℝ => k * (dt u1 p.1 p.2 + dz u2 p.1 p.2) := (i4.add i5).const_mul k
  rw [integral_sub j1 j4, integral_add i1 j2, integral_add i3 j2, integral_const_mul k, tot, mul_zero, sub_zero, w]

/-! ### the equations -/

lemma clock_cont (hJ : IsOpen J) (h : Smooth J F) : ContinuousOn (Function.uncurry fun t z => dt F.T t z * (F.P t z) 2 * dt F.y t z + lam / (8 * Real.pi * c.G) * dt F.T t z ^ 2 * dz (theta F) t z) (J ×ˢ univ) := by
  have fi := fine hJ h
  have cN : ContinuousOn (fun p : ℝ × ℝ => dt F.T p.1 p.2) (J ×ˢ univ) := fi.N.continuousOn
  have cth' : ContinuousOn (fun p : ℝ × ℝ => dz (theta F) p.1 p.2) (J ×ˢ univ) := (dz_cd hJ fi.th (m := 0) (by simp)).continuousOn
  exact ((cN.mul (two_cont h)).mul fi.yt).add ((continuousOn_const.mul (cN.pow 2)).mul cth')

theorem s2 : S2 := by
  intro c lam b J F hJ hR
  have h : Smooth J F := hR.toSmooth
  have fi := fine hJ h
  have cN : ContinuousOn (fun p : ℝ × ℝ => dt F.T p.1 p.2) (J ×ˢ univ) := fi.N.continuousOn
  have cNP : ContinuousOn (Function.uncurry fun t z => dt F.T t z * (F.P t z) 2) (J ×ˢ univ) := cN.mul (two_cont h)
  refine ⟨⟨fun R => ?_, fun E => ?_⟩, fun t ht z => theta_rate hJ h ht z, fun E y2 t ht z => ?_⟩
  · have pu : ∀ t ∈ J, ∀ z, grade b F t z = c.w (F.P t z) := fun t ht z => by
      set v := grade b F t z - c.w (F.P t z) with hv
      have cw : ContinuousOn (fun p : ℝ × ℝ => c.w (F.P p.1 p.2)) (J ×ˢ univ) := c.w_lip.continuous.comp_continuousOn h.P
      have Z := zero_of_prod (h := fun p : ℝ × ℝ => dt F.T p.1 p.2 * ⟪v, grade b F p.1 p.2 - c.w (F.P p.1 p.2)⟫) hJ (cN.mul (continuousOn_const.inner ((grade_cont hJ h).sub cw))) (fun al be a1 a2 a3 b1 b2 _ _ => by
        have tV : Test J fun t z => (al t * be z) • v := test_of (a2.isCompact.prod b2.isCompact) (fun p hp => a3 hp.1) (((a1.comp contDiff_fst).mul (b1.comp contDiff_snd)).smul contDiff_const) fun p hp => by
          show (al p.1 * be p.2) • v = 0
          rw [prod_out p hp, zero_smul]
        rw [← (vary_flux hJ h tV).unique (R.flux _ tV)]
        exact integral_congr_ae (ae_of_all _ fun p => by simp only [real_inner_smul_left]; ring)) t ht z
      have := (mul_eq_zero.1 Z).resolve_left (hR.runs t ht z).ne'
      simp only at this
      rw [← hv, inner_self_eq_zero] at this
      exact sub_eq_zero.1 this
    have fl : ∀ t ∈ J, ∀ z z', dt F.T t z * (F.P t z) 2 = dt F.T t z' * (F.P t z') 2 := dubois hJ cNP fun f hf _ => (vary_potential hJ h hf).unique (R.potential f hf)
    refine ⟨pu, fl, dubois hJ (clock_cont hJ h) fun f hf _ => ?_⟩
    rw [← clock_parts hJ h pu fl hR.runs hf]
    exact (vary_clock hJ h (test_mul hJ h hf)).unique (R.clock _ (test_mul hJ h hf))
  · refine ⟨fun f hf => ?_, fun f hf => ?_, fun V hV => ?_⟩
    · -- f = N (f/N)
      have hK : IsCompact (tsupport (Function.uncurry f)) := hf.2.1
      have o : ∀ p : ℝ × ℝ, p ∉ tsupport (Function.uncurry f) → f p.1 p.2 / dt F.T p.1 p.2 = 0 := fun p hp => by rw [at_out hp, zero_div]
      have tg : Test J fun t z => f t z / dt F.T t z := test_of hK hf.2.2 (glue (g := fun p : ℝ × ℝ => f p.1 p.2 / dt F.T p.1 p.2) hK.isClosed (strip_open hJ) (fun p hp => ⟨hf.2.2 p hp, mem_univ _⟩) o
        (hf.1.contDiffOn.div fi.N fun p hp => (hR.runs p.1 hp.1 p.2).ne')) o
      have e : (fun t z => dt F.T t z * (f t z / dt F.T t z)) = f := by
        funext t z
        by_cases ht : t ∈ J
        · rw [mul_div_cancel₀ _ (hR.runs t ht z).ne']
        · rw [show f t z = 0 from at_out (p := (t, z)) (off_strip hf ht)]; simp
      have P := clock_parts (lam := lam) hJ h E.push E.flux hR.runs tg
      rw [e, even_unseen hJ tg (clock_cont hJ h) E.clock] at P
      exact (vary_clock hJ h hf).congr_deriv P
    · exact (vary_potential hJ h hf).congr_deriv (even_unseen hJ hf cNP E.flux)
    · have z : ∫ p : ℝ × ℝ, dt F.T p.1 p.2 * ⟪V p.1 p.2, grade b F p.1 p.2 - c.w (F.P p.1 p.2)⟫ = 0 := integral_eq_zero_of_ae (ae_of_all _ fun p => by
        show dt F.T p.1 p.2 * ⟪V p.1 p.2, grade b F p.1 p.2 - c.w (F.P p.1 p.2)⟫ = 0
        by_cases ht : p.1 ∈ J
        · rw [E.push _ ht, sub_self, inner_zero_right, mul_zero]
        · rw [out_vec (f := V) (off_strip hV ht), inner_zero_left, mul_zero])
      exact (vary_flux hJ h hV).congr_deriv z
  · set q := dt F.T t 0 * (F.P t 0) 2 with hq
    have fl : ∀ z, dt F.T t z * (F.P t z) 2 = q := fun z => E.flux t ht z 0
    set Q0 := dt F.T t 0 * (F.P t 0) 2 * dt F.y t 0 + lam / (8 * Real.pi * c.G) * dt F.T t 0 ^ 2 * dz (theta F) t 0
    have e : (fun z => lam / (8 * Real.pi * c.G) * (dt F.T t z ^ 2 * dz (theta F) t z)) = fun z => Q0 - q * dt F.y t z := funext fun z => by
      have := E.clock t ht z 0
      rw [fl z] at this; linarith
    have d := (has_dz' ((at_pt hJ (dt_cd hJ y2 (m := 1) (by norm_num)) ht z).differentiableAt (by simp))).const_mul q |>.const_sub Q0
    rw [fl z, swap hJ y2 ht z]
    show _ = -(lam / (8 * Real.pi * c.G) * deriv (fun z => dt F.T t z ^ 2 * dz (theta F) t z) z)
    rw [← deriv_const_mul_field, e, d.deriv]; ring

end
end LCC7
