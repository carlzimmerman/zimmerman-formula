import LCC2_Limit
/-! U8: a bit that moves. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC2
open LCC1

/-! ### the slow limit along a path -/

/-- minus g(V,V) for V = (1/sg, v), less 1/sg^2 -/
noncomputable def zz (sg : ℝ) (m : Tab) (v : Space) : ℝ :=
  ‖v‖ ^ 2 + m 0 0 + sg * (∑ i : Fin 3, (m 0 i.succ + m i.succ 0) * v i) + sg ^ 2 * ∑ i : Fin 3, ∑ j : Fin 3, m i.succ j.succ * v i * v j

lemma pair_way {s : ℝ} (hs : 0 < s) (m : Tab) (X : ℝ → Space) (T : ℝ) :
    -pair (eta + s ^ 2 • m) (way s X T) (way s X T) = (1 + -(s ^ 2 * zz s m (deriv X T))) / s ^ 2 := by
  have w0 : way s X T 0 = 1 / s := rfl
  have w1 : way s X T 1 = deriv X T 0 := rfl
  have w2 : way s X T 2 = deriv X T 1 := rfl
  have w3 : way s X T 3 = deriv X T 2 := rfl
  have n : ‖deriv X T‖ ^ 2 = deriv X T 0 ^ 2 + deriv X T 1 ^ 2 + deriv X T 2 ^ 2 := norm3 _
  have a : ∀ a b, (eta + s ^ 2 • m) a b = eta a b + s ^ 2 * m a b := fun _ _ => rfl
  have q1 : (Fin.succ (0 : Fin 3)) = (1 : Fin 4) := rfl
  have q2 : (Fin.succ (1 : Fin 3)) = (2 : Fin 4) := rfl
  have q3 : (Fin.succ (2 : Fin 3)) = (3 : Fin 4) := rfl
  simp only [pair, zz, n, a, eta_apply, Fin.sum_univ_four, Fin.sum_univ_three, w0, w1, w2, w3, q1, q2, q3]
  generalize deriv X T = V
  simp [sg]
  field_simp; ring

lemma run_eq (f u kap : ℝ) {s : ℝ} (hs : 0 < s) (h : Space → Tab) (y : Space → ℝ) (X : ℝ → Space) (T : ℝ) :
    run f (s ^ 2 * u) (s ^ 2 * kap) s (fun x => eta + s ^ 2 • h x) (fun x => s ^ 2 * y x) X T / s + 1 / s ^ 2 + u + kap - slowRun f (fun x => pot (h x)) y X T =
      -(√(1 + -(s ^ 2 * zz s (h (X T)) (deriv X T))) - 1 - -(s ^ 2 * zz s (h (X T)) (deriv X T)) / 2) / s ^ 2
        + (zz s (h (X T)) (deriv X T) - zz 0 (h (X T)) (deriv X T)) / 2 - u * (√(1 + -(s ^ 2 * zz s (h (X T)) (deriv X T))) - 1)
        - (f * y (X T) + kap) * (lapse (eta + s ^ 2 • h (X T)) - 1) := by
  have z0 : zz 0 (h (X T)) (deriv X T) = ‖deriv X T‖ ^ 2 + h (X T) 0 0 := by simp [zz]
  rw [run, pair_way hs, Real.sqrt_div' _ (sq_nonneg s), Real.sqrt_sq hs.le, slowRun, z0, pot]
  generalize √(1 + -(s ^ 2 * zz s (h (X T)) (deriv X T))) = r
  generalize lapse (eta + s ^ 2 • h (X T)) = l
  field_simp; ring

lemma zz_near (B : ℝ) {e : ℝ} (he : 0 < e) : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ q ∈ Box B ×ˢ Metric.closedBall (0 : Space) B, |zz s q.1 q.2 - zz 0 q.1 q.2| ≤ e := by
  refine unif ((box_compact B).prod (isCompact_closedBall (0 : Space) B)) (E := fun z : ℝ × (Tab × Space) => zz z.1 z.2.1 z.2.2) (fun q _ => ?_) he
  have hm : ∀ a b, Continuous fun z : ℝ × (Tab × Space) => z.2.1 a b := fun a b => (continuous_fst.comp continuous_snd).matrix_elem a b
  have hv : ∀ i : Fin 3, Continuous fun z : ℝ × (Tab × Space) => z.2.2 i := fun i => (EuclideanSpace.proj i : Space →L[ℝ] ℝ).continuous.comp (continuous_snd.comp continuous_snd)
  have : Continuous fun z : ℝ × (Tab × Space) => zz z.1 z.2.1 z.2.2 := by
    simp only [zz, Fin.sum_univ_three]; fun_prop
  exact this.continuousAt

lemma run_near (f u kap : ℝ) {B e : ℝ} (hB : 0 ≤ B) (he : 0 < e) : ∀ᶠ s in 𝓝 (0 : ℝ), 0 < s → ∀ (h : Space → Tab) (y : Space → ℝ) (X : ℝ → Space) (T : ℝ),
    h (X T) ∈ Box B → |y (X T)| ≤ B → ‖deriv X T‖ ≤ B →
    |run f (s ^ 2 * u) (s ^ 2 * kap) s (fun x => eta + s ^ 2 • h x) (fun x => s ^ 2 * y x) X T / s + 1 / s ^ 2 + u + kap - slowRun f (fun x => pot (h x)) y X T| ≤ e := by
  let Z := B ^ 2 + B + 1
  let A := 2 + 2 * |u| + |f| * B + |kap|
  have hZ : 0 < Z := by positivity
  have hA : 0 < A := by positivity
  let d := e / A
  have hd : 0 < d := by positivity
  have sq : Tendsto (fun s : ℝ => s ^ 2) (𝓝 0) (𝓝 0) := by simpa using (continuous_pow 2 : Continuous fun s : ℝ => s ^ 2).tendsto 0
  have small : ∀ᶠ s in 𝓝 (0 : ℝ), s ^ 2 * Z ^ 2 < d ∧ s ^ 2 * Z < 1 ∧ s ^ 2 * Z < d := by
    have c1 : Continuous fun s : ℝ => s ^ 2 * Z ^ 2 := by fun_prop
    have c2 : Continuous fun s : ℝ => s ^ 2 * Z := by fun_prop
    exact (c1.continuousAt.eventually_lt continuousAt_const (by simpa using hd)).and
      ((c2.continuousAt.eventually_lt continuousAt_const (by simp)).and (c2.continuousAt.eventually_lt continuousAt_const (by simpa using hd)))
  filter_upwards [zz_near B hd, zz_near B one_pos, sq.eventually (near_lapse B hd), small] with s a1 a2 a3 a4 hs h y X T g1 g2 g3
  obtain ⟨a4, a5, a6⟩ := a4
  have g3' : deriv X T ∈ Metric.closedBall (0 : Space) B := by rwa [mem_closedBall_zero_iff]
  have b1 := a1 (h (X T), deriv X T) ⟨g1, g3'⟩
  have b2 := a2 (h (X T), deriv X T) ⟨g1, g3'⟩
  have b3 := a3 _ g1
  have z0 : zz 0 (h (X T)) (deriv X T) = ‖deriv X T‖ ^ 2 + h (X T) 0 0 := by simp [zz]
  rw [run_eq f u kap hs]
  simp only at b1 b2
  have zb : |zz s (h (X T)) (deriv X T)| ≤ Z := by
    have k1 : |zz 0 (h (X T)) (deriv X T)| ≤ B ^ 2 + B := by
      rw [z0]; refine (abs_add_le _ _).trans (add_le_add ?_ (g1 0 0))
      rw [abs_of_nonneg (sq_nonneg _)]; exact pow_le_pow_left₀ (norm_nonneg _) g3 2
    calc _ = |(zz s (h (X T)) (deriv X T) - zz 0 (h (X T)) (deriv X T)) + zz 0 (h (X T)) (deriv X T)| := by ring_nf
      _ ≤ 1 + (B ^ 2 + B) := (abs_add_le _ _).trans (add_le_add b2 k1)
      _ = Z := by simp only [Z]; ring
  generalize zz s (h (X T)) (deriv X T) = z at *
  generalize zz 0 (h (X T)) (deriv X T) = z' at *
  generalize lapse (eta + s ^ 2 • h (X T)) = l at *
  have s2 : 0 < s ^ 2 := by positivity
  have w : |s ^ 2 * z| ≤ s ^ 2 * Z := by rw [abs_mul, abs_of_pos s2]; exact mul_le_mul_of_nonneg_left zb s2.le
  have r := root_near (z := -(s ^ 2 * z)) (by linarith [(abs_le.1 (w.trans a5.le)).2])
  have r1 : |-(√(1 + -(s ^ 2 * z)) - 1 - -(s ^ 2 * z) / 2) / s ^ 2| ≤ d := by
    rw [abs_div, abs_neg, abs_of_pos s2, div_le_iff₀ s2]
    refine r.trans ?_
    have : z ^ 2 ≤ Z ^ 2 := by rw [← sq_abs z]; exact pow_le_pow_left₀ (abs_nonneg _) zb 2
    calc (-(s ^ 2 * z)) ^ 2 = s ^ 2 * (s ^ 2 * z ^ 2) := by ring
      _ ≤ s ^ 2 * (s ^ 2 * Z ^ 2) := by gcongr
      _ ≤ d * s ^ 2 := by nlinarith
  have r2 : |√(1 + -(s ^ 2 * z)) - 1| ≤ 2 * d := by
    have t : (-(s ^ 2 * z)) ^ 2 ≤ d := by
      have : z ^ 2 ≤ Z ^ 2 := by rw [← sq_abs z]; exact pow_le_pow_left₀ (abs_nonneg _) zb 2
      have hZ1 : 1 ≤ Z := by simp only [Z]; nlinarith [sq_nonneg B]
      have s1 : s ^ 2 ≤ 1 := by nlinarith
      calc (-(s ^ 2 * z)) ^ 2 = s ^ 2 * (s ^ 2 * z ^ 2) := by ring
        _ ≤ 1 * (s ^ 2 * Z ^ 2) := by gcongr
        _ ≤ d := by linarith
    calc _ = |(√(1 + -(s ^ 2 * z)) - 1 - -(s ^ 2 * z) / 2) + -(s ^ 2 * z) / 2| := by ring_nf
      _ ≤ d + d := by
        refine (abs_add_le _ _).trans (add_le_add (r.trans t) ?_)
        rw [abs_div, abs_neg, abs_two]; linarith [abs_nonneg (s ^ 2 * z)]
      _ = 2 * d := by ring
  have r3 : |(z - z') / 2| ≤ d := by rw [abs_div, abs_two]; linarith [abs_nonneg (z - z')]
  have r4 : |u * (√(1 + -(s ^ 2 * z)) - 1)| ≤ |u| * (2 * d) := by rw [abs_mul]; exact mul_le_mul_of_nonneg_left r2 (abs_nonneg _)
  have r5 : |(f * y (X T) + kap) * (l - 1)| ≤ (|f| * B + |kap|) * d := by
    rw [abs_mul]
    refine mul_le_mul ((abs_add_le _ _).trans (add_le_add ?_ le_rfl)) b3 (abs_nonneg _) (by positivity)
    rw [abs_mul]; exact mul_le_mul_of_nonneg_left g2 (abs_nonneg _)
  refine (abs_sub _ _).trans ((add_le_add ((abs_sub _ _).trans (add_le_add ((abs_add_le _ _).trans (add_le_add r1 r3)) r4)) r5).trans (le_of_eq ?_))
  simp only [d, A]; field_simp; ring

/-- the bounds along a path in a bounded time -/
lemma path_good {h : Space → Tab} {y : Space → ℝ} {X : ℝ → Space} (hh : ∀ i j, Continuous fun x => h x i j) (hy : Continuous y) (hX : ContDiff ℝ 1 X) (a b : ℝ) :
    ∀ᶠ B in atTop, ∀ T ∈ Icc a b, h (X T) ∈ Box B ∧ |y (X T)| ≤ B ∧ ‖deriv X T‖ ≤ B := by
  have K : IsCompact (Icc a b) := isCompact_Icc
  have up : ∀ {E : Type} [NormedAddCommGroup E] {f : ℝ → E}, Continuous f → ∀ᶠ B in atTop, ∀ x ∈ Icc a b, ‖f x‖ ≤ B := fun {E} _ {f} hf => by
    obtain ⟨C, hC⟩ := K.exists_bound_of_continuousOn hf.continuousOn
    filter_upwards [eventually_ge_atTop C] with B hB x hx; exact (hC x hx).trans hB
  have a1 : ∀ᶠ B in atTop, ∀ i j, ∀ T ∈ Icc a b, ‖h (X T) i j‖ ≤ B := eventually_all.2 fun i => eventually_all.2 fun j => up ((hh i j).comp hX.continuous)
  filter_upwards [a1, up (hy.comp hX.continuous), up (hX.continuous_deriv le_rfl)] with B b1 b2 b3 T hT
  exact ⟨fun i j => b1 i j T hT, b2 T hT, b3 T hT⟩

lemma run_meas (f u kap s : ℝ) {h : Space → Tab} {y : Space → ℝ} {X : ℝ → Space} (hh : ∀ i j, Continuous fun x => h x i j) (hy : Continuous y) (hX : ContDiff ℝ 1 X) :
    Measurable (run f u kap s (fun x => eta + s ^ 2 • h x) (fun x => s ^ 2 * y x) X) := by
  have m : ∀ a b, Measurable fun T => (eta + s ^ 2 • h (X T)) a b := fun a b => measurable_const.add (((hh a b).comp hX.continuous).measurable.const_mul _)
  have w : ∀ a, Measurable fun T => way s X T a := fun a => by
    refine Fin.cases (measurable_const (a := 1 / s)) (fun i => ?_) a
    exact (EuclideanSpace.proj i : Space →L[ℝ] ℝ).continuous.measurable.comp (hX.continuous_deriv le_rfl).measurable
  have p : Measurable fun T => pair (eta + s ^ 2 • h (X T)) (way s X T) (way s X T) :=
    Finset.measurable_sum _ fun a _ => Finset.measurable_sum _ fun b _ => ((m a b).mul (w a)).mul (w b)
  have yy := (hy.comp hX.continuous).measurable
  exact ((p.neg.sqrt.const_mul (1 + u)).neg).sub ((((yy.const_mul (s ^ 2)).const_mul f).add_const kap |>.mul (me_lapse m)).mul_const (1 / s))

lemma slowRun_cont (f : ℝ) {h : Space → Tab} {y : Space → ℝ} {X : ℝ → Space} (hh : ∀ i j, Continuous fun x => h x i j) (hy : Continuous y) (hX : ContDiff ℝ 1 X) :
    Continuous (slowRun f (fun x => pot (h x)) y X) := by
  have c1 := hX.continuous_deriv le_rfl
  have c2 : Continuous fun T => pot (h (X T)) := ((hh 0 0).comp hX.continuous).neg.div_const 2
  have c3 := hy.comp hX.continuous
  exact ((c1.norm.pow 2).div_const 2 |>.sub c2).sub (c3.const_mul f)

theorem u8a (f u kap a b : ℝ) (h : Space → Tab) (y : Space → ℝ) (X X' : ℝ → Space) (hab : a ≤ b) (hh : ∀ i j, Continuous fun x => h x i j)
    (hy : Continuous y) (hX : ContDiff ℝ 1 X) (hX' : ContDiff ℝ 1 X') (err : ℝ) (herr : 0 < err) : ∃ del : ℝ, 0 < del ∧ ∀ sg : ℝ, 0 < sg → sg < del →
      |(∫ T in a..b, (run f (sg ^ 2 * u) (sg ^ 2 * kap) sg (fun x => eta + sg ^ 2 • h x) (fun x => sg ^ 2 * y x) X' T
          - run f (sg ^ 2 * u) (sg ^ 2 * kap) sg (fun x => eta + sg ^ 2 • h x) (fun x => sg ^ 2 * y x) X T)) / sg
        - ∫ T in a..b, (slowRun f (fun x => pot (h x)) y X' T - slowRun f (fun x => pot (h x)) y X T)| < err := by
  obtain ⟨B, g, g', hB⟩ := ((path_good hh hy hX a b).and ((path_good hh hy hX' a b).and (eventually_ge_atTop (0 : ℝ)))).exists
  let e := err / (2 * (b - a) + 1)
  have ba : 0 ≤ b - a := by linarith
  have he : 0 < e := by positivity
  obtain ⟨del, d0, hdel⟩ := Metric.eventually_nhds_iff.1 (run_near f u kap hB he)
  refine ⟨del, d0, fun s hs hsd => ?_⟩
  have near := hdel (y := s) (by rw [Real.dist_eq, sub_zero, abs_of_pos hs]; exact hsd) hs h y
  let r : (ℝ → Space) → ℝ → ℝ := fun X => run f (s ^ 2 * u) (s ^ 2 * kap) s (fun x => eta + s ^ 2 • h x) (fun x => s ^ 2 * y x) X
  let l : (ℝ → Space) → ℝ → ℝ := fun X => slowRun f (fun x => pot (h x)) y X
  let E : (ℝ → Space) → ℝ → ℝ := fun X T => r X T / s + 1 / s ^ 2 + u + kap - l X T
  have mE : ∀ X, ContDiff ℝ 1 X → Measurable (E X) := fun X hX =>
    ((((run_meas f _ _ s hh hy hX).div_const s).add_const _).add_const _ |>.add_const _).sub (slowRun_cont f hh hy hX).measurable
  have uI : uIoc a b ⊆ Icc a b := by rw [uIoc_of_le hab]; exact Ioc_subset_Icc_self
  have iE : ∀ X, ContDiff ℝ 1 X → (∀ T ∈ Icc a b, |E X T| ≤ e) → IntervalIntegrable (E X) volume a b := fun X hX hb => by
    rw [intervalIntegrable_iff]
    refine Measure.integrableOn_of_bounded (M := e) (by rw [uIoc_of_le hab]; simp) (mE X hX).aestronglyMeasurable ?_
    exact (ae_restrict_iff' measurableSet_uIoc).2 (ae_of_all _ fun T hT => hb T (uI hT))
  have h1 : ∀ T ∈ Icc a b, |E X T| ≤ e := fun T hT => near X T (g T hT).1 (g T hT).2.1 (g T hT).2.2
  have h2 : ∀ T ∈ Icc a b, |E X' T| ≤ e := fun T hT => near X' T (g' T hT).1 (g' T hT).2.1 (g' T hT).2.2
  have j1 := iE X hX h1
  have j2 := iE X' hX' h2
  have il : IntervalIntegrable (fun T => l X' T - l X T) volume a b := ((slowRun_cont f hh hy hX').sub (slowRun_cont f hh hy hX)).intervalIntegrable _ _
  have e1 : (∫ T in a..b, (r X' T - r X T)) / s = (∫ T in a..b, (l X' T - l X T)) + ∫ T in a..b, (E X' T - E X T) := by
    rw [← intervalIntegral.integral_add il (j2.sub j1), ← intervalIntegral.integral_div]
    refine intervalIntegral.integral_congr fun T _ => ?_
    simp only [E]; ring
  change |(∫ T in a..b, (r X' T - r X T)) / s - ∫ T in a..b, (l X' T - l X T)| < err
  rw [e1, add_sub_cancel_left]
  have := intervalIntegral.norm_integral_le_of_norm_le_const (a := a) (b := b) (f := fun T => E X' T - E X T) (C := 2 * e) fun T hT => by
    rw [Real.norm_eq_abs]; refine (abs_sub _ _).trans ?_; linarith [h1 T (uI hT), h2 T (uI hT)]
  rw [Real.norm_eq_abs, abs_of_nonneg ba] at this
  have k : e * (2 * (b - a) + 1) = err := by simp only [e]; field_simp
  nlinarith

/-! ### the path -/
section path
variable {f a b : ℝ} {Phi y : Space → ℝ} {X w : ℝ → Space}

lemma path_start (hab : a < b) (hP : ContDiff ℝ 1 Phi) (hy : ContDiff ℝ 1 y) (hX : ContDiff ℝ 2 X) (hw : ContDiff ℝ ∞ w) :
    HasDerivAt (fun t : ℝ => ∫ T in a..b, slowRun f Phi y (fun T => X T + t • w T) T) 0 0 ↔
      ∫ T in a..b, (⟪deriv X T, deriv w T⟫ - ⟪gradient Phi (X T) + f • gradient y (X T), w T⟫) = 0 := by
  have cg : ∀ {F : Space → ℝ}, ContDiff ℝ 1 F → Continuous (gradient F) := fun {F} h =>
    (InnerProductSpace.toDual ℝ Space).symm.continuous.comp (h.continuous_fderiv (by simp))
  have cX := hX.continuous
  have cw := hw.continuous
  have dX : Continuous (deriv X) := hX.continuous_deriv (by norm_num)
  have dw : Continuous (deriv w) := hw.continuous_deriv (by simp)
  have gP := cg hP
  have gy := cg hy
  let G' : ℝ → ℝ → ℝ := fun t T => ⟪deriv X T + t • deriv w T, deriv w T⟫ - ⟪gradient Phi (X T + t • w T) + f • gradient y (X T + t • w T), w T⟫
  have c' : Continuous fun z : ℝ × ℝ => G' z.1 z.2 := by
    have q1 : Continuous fun z : ℝ × ℝ => X z.2 + z.1 • w z.2 := by fun_prop
    have q2 := gP.comp q1
    have q3 := gy.comp q1
    simp only [G']
    exact (((dX.comp continuous_snd).add (continuous_fst.smul (dw.comp continuous_snd))).inner (dw.comp continuous_snd)).sub ((q2.add (q3.const_smul f)).inner (cw.comp continuous_snd))
  have dv : ∀ t T : ℝ, deriv (fun T => X T + t • w T) T = deriv X T + t • deriv w T := fun t T => by
    have h1 := (hX.differentiable (by norm_num) T).hasDerivAt
    have h2 := (hw.differentiable (by simp) T).hasDerivAt
    have h3 : HasDerivAt (fun T => t • w T) (t • deriv w T) T := h2.const_smul t
    exact (h1.add h3).deriv
  have hG : ∀ t T : ℝ, HasDerivAt (fun t : ℝ => slowRun f Phi y (fun T => X T + t • w T) T) (G' t T) t := fun t T => by
    simp only [slowRun, dv]
    have l1 : HasDerivAt (fun t : ℝ => deriv X T + t • deriv w T) (deriv w T) t := by simpa using ((hasDerivAt_id t).smul_const (deriv w T)).const_add (deriv X T)
    have l2 : HasDerivAt (fun t : ℝ => X T + t • w T) (w T) t := by simpa using ((hasDerivAt_id t).smul_const (w T)).const_add (X T)
    have k1 := l1.norm_sq.div_const 2
    have k2 := ((hP.differentiable (by simp)) (X T + t • w T)).hasGradientAt.hasFDerivAt.comp_hasDerivAt t l2
    have k3 := (((hy.differentiable (by simp)) (X T + t • w T)).hasGradientAt.hasFDerivAt.comp_hasDerivAt t l2).const_mul f
    refine ((k1.fun_sub k2).fun_sub k3).congr_deriv ?_
    simp only [G', InnerProductSpace.toDual_apply_apply, inner_add_left, real_inner_smul_left]; ring
  have cG : ∀ t : ℝ, Continuous fun T => slowRun f Phi y (fun T => X T + t • w T) T := fun t => by
    simp only [slowRun, dv]
    have q1 : Continuous fun T => X T + t • w T := by fun_prop
    exact ((((dX.add (dw.const_smul t)).norm.pow 2).div_const 2).sub (hP.continuous.comp q1)).sub ((hy.continuous.comp q1).const_mul f)
  obtain ⟨C, hC⟩ := ((isCompact_Icc (a := (-1 : ℝ)) (b := 1)).prod (isCompact_Icc (a := a) (b := b))).exists_bound_of_continuousOn c'.continuousOn
  have uI : uIoc a b ⊆ Icc a b := by rw [uIoc_of_le hab.le]; exact Ioc_subset_Icc_self
  have key := (intervalIntegral.hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume) (a := a) (b := b) (F := fun t T => slowRun f Phi y (fun T => X T + t • w T) T)
    (F' := G') (x₀ := (0 : ℝ)) (s := Icc (-1) 1) (bound := fun _ => C) (Icc_mem_nhds (by norm_num) (by norm_num))
    (Eventually.of_forall fun t => (cG t).aestronglyMeasurable) ((cG 0).intervalIntegrable _ _)
    ((c'.comp (continuous_const.prodMk continuous_id)).aestronglyMeasurable)
    (ae_of_all _ fun T hT t ht => hC (t, T) ⟨ht, uI hT⟩) (continuous_const.intervalIntegrable _ _)
    (ae_of_all _ fun T _ t _ => hG t T)).2
  have e : ∫ T in a..b, G' 0 T = ∫ T in a..b, (⟪deriv X T, deriv w T⟫ - ⟪gradient Phi (X T) + f • gradient y (X T), w T⟫) := by
    simp only [G', zero_smul, add_zero]
  rw [← e]
  exact ⟨fun h => key.unique h, fun h => key.congr_deriv h⟩

lemma by_parts (hX : ContDiff ℝ 2 X) (hw : ContDiff ℝ ∞ w) (hP : Continuous (gradient Phi)) (hy : Continuous (gradient y)) (ha : w a = 0) (hb : w b = 0) :
    ∫ T in a..b, (⟪deriv X T, deriv w T⟫ - ⟪gradient Phi (X T) + f • gradient y (X T), w T⟫) =
      -∫ T in a..b, ⟪deriv (deriv X) T + (gradient Phi (X T) + f • gradient y (X T)), w T⟫ := by
  have hX' : ContDiff ℝ 1 (deriv X) := ((contDiff_succ_iff_deriv (n := 1)).1 (by simpa [one_add_one_eq_two] using hX)).2.2
  have cX := hX.continuous
  have cw := hw.continuous
  have dX := hX'.continuous
  have ddX : Continuous (deriv (deriv X)) := hX'.continuous_deriv le_rfl
  have dw : Continuous (deriv w) := hw.continuous_deriv (by simp)
  have q2 := hP.comp cX
  have q3 := hy.comp cX
  have p : ∫ T in a..b, (⟪deriv X T, deriv w T⟫ + ⟪deriv (deriv X) T, w T⟫) = ⟪deriv X b, w b⟫ - ⟪deriv X a, w a⟫ :=
    intervalIntegral.integral_eq_sub_of_hasDerivAt (f := fun T => ⟪deriv X T, w T⟫) (fun T _ =>
      ((hX'.differentiable (by simp)) T).hasDerivAt.inner ℝ ((hw.differentiable (by simp)) T).hasDerivAt)
      (((dX.inner dw).add (ddX.inner cw)).intervalIntegrable _ _)
  rw [ha, hb, inner_zero_right, inner_zero_right, sub_zero] at p
  have cV : Continuous fun T => ⟪deriv (deriv X) T + (gradient Phi (X T) + f • gradient y (X T)), w T⟫ := (ddX.add (q2.add (q3.const_smul f))).inner cw
  have cU : Continuous fun T => ⟪deriv X T, deriv w T⟫ - ⟪gradient Phi (X T) + f • gradient y (X T), w T⟫ := (dX.inner dw).sub ((q2.add (q3.const_smul f)).inner cw)
  rw [eq_neg_iff_add_eq_zero, ← p, ← intervalIntegral.integral_add (cU.intervalIntegrable _ _) (cV.intervalIntegrable _ _)]
  refine intervalIntegral.integral_congr fun T _ => ?_
  simp only [inner_add_left]; ring

theorem u8b (f a b : ℝ) (Phi y : Space → ℝ) (X : ℝ → Space) (hab : a < b) (hP : ContDiff ℝ 1 Phi) (hy : ContDiff ℝ 1 y) (hX : ContDiff ℝ 2 X) :
    (∀ w : ℝ → Space, ContDiff ℝ ∞ w → HasCompactSupport w → tsupport w ⊆ Ioo a b →
        HasDerivAt (fun t : ℝ => ∫ T in a..b, slowRun f Phi y (fun T => X T + t • w T) T) 0 0) ↔
      ∀ T ∈ Ioo a b, deriv (deriv X) T = -gradient Phi (X T) - f • gradient y (X T) := by
  have cg : ∀ {F : Space → ℝ}, ContDiff ℝ 1 F → Continuous (gradient F) := fun {F} h =>
    (InnerProductSpace.toDual ℝ Space).symm.continuous.comp (h.continuous_fderiv (by simp))
  have gP := cg hP
  have gy := cg hy
  have hX' : ContDiff ℝ 1 (deriv X) := ((contDiff_succ_iff_deriv (n := 1)).1 (by simpa [one_add_one_eq_two] using hX)).2.2
  let V : ℝ → Space := fun T => deriv (deriv X) T + (gradient Phi (X T) + f • gradient y (X T))
  have cV : Continuous V := (hX'.continuous_deriv le_rfl).add ((gP.comp hX.continuous).add ((gy.comp hX.continuous).const_smul f))
  have ends : ∀ {w : ℝ → Space}, tsupport w ⊆ Ioo a b → ∀ T, T ∉ Ioo a b → w T = 0 := fun h T hT => image_eq_zero_of_notMem_tsupport fun z => hT (h z)
  have red : ∀ w : ℝ → Space, ContDiff ℝ ∞ w → tsupport w ⊆ Ioo a b →
      (HasDerivAt (fun t : ℝ => ∫ T in a..b, slowRun f Phi y (fun T => X T + t • w T) T) 0 0 ↔ ∫ T in a..b, ⟪V T, w T⟫ = 0) := fun w h1 h3 => by
    rw [path_start hab hP hy hX h1, by_parts hX h1 gP gy (ends h3 a (by simp)) (ends h3 b (by simp)), neg_eq_zero]
  constructor
  · intro h
    have z : ∀ᵐ T, T ∈ Ioo a b → V T = 0 := by
      refine isOpen_Ioo.ae_eq_zero_of_integral_contDiff_smul_eq_zero (cV.locallyIntegrable.locallyIntegrableOn _) fun g g1 g2 g3 => ?_
      have hi : Integrable fun T => g T • V T := (g1.continuous.smul cV).integrable_of_hasCompactSupport g2.smul_right
      refine ext_inner_left ℝ fun e => ?_
      have s : tsupport (fun T => g T • e) ⊆ Ioo a b := (closure_mono fun T hT => by
        intro z; apply hT; simp only [z, zero_smul]).trans g3
      have := (red (fun T => g T • e) (g1.smul contDiff_const) s).1 (h _ (g1.smul contDiff_const) g2.smul_right s)
      rw [← integral_inner hi, inner_zero_right, ← this, intervalIntegral.integral_of_le hab.le]
      have e1 : ∀ T, T ∉ Ioc a b → ⟪e, g T • V T⟫ = 0 := fun T hT => by
        have : g T = 0 := image_eq_zero_of_notMem_tsupport fun z => hT (Ioo_subset_Ioc_self (g3 z))
        rw [this, zero_smul, inner_zero_right]
      rw [← setIntegral_eq_integral_of_forall_compl_eq_zero e1]
      refine setIntegral_congr_fun measurableSet_Ioc fun T _ => ?_
      simp only [real_inner_smul_right, real_inner_comm e]
    have z' : V =ᵐ[volume.restrict (Ioo a b)] fun _ => 0 := (ae_restrict_iff' measurableSet_Ioo).2 z
    intro T hT
    have := Measure.eqOn_open_of_ae_eq z' isOpen_Ioo cV.continuousOn continuousOn_const hT
    simp only [V] at this
    rw [eq_neg_of_add_eq_zero_left this]; abel
  · intro h w h1 _ h3
    rw [red w h1 h3]
    refine (intervalIntegral.integral_congr (g := fun _ => (0 : ℝ)) fun T _ => ?_).trans (by simp)
    by_cases hT : T ∈ Ioo a b
    · have : V T = 0 := by simp only [V]; rw [h T hT]; abel
      simp only [this, inner_zero_left]
    · simp only [ends h3 T hT, inner_zero_right]
end path

theorem u8 : U8 := ⟨u8a, u8b⟩

end LCC2
