import OWH15_Tools
/-! OWH15, proofs, part 4: the pace (U2), nature's sizes (U4), the statements are not empty (U5, U6), three altered statements are false (F1, F2, F3). Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set
open scoped RealInnerProductSpace
namespace OWH15

theorem u2 : U2 := by
  intro Ω _ S L G a nu b r X hr
  refine ⟨{ N := r • X.N, Y := r • X.Y, F := X.F, P := X.P, kap := r * X.kap, pos := fun x => mul_pos hr (X.pos x), mP := X.mP, fits := X.fits, slope := fun x => ?_, gauss := X.gauss, clock := fun f => ?_ }, fun x => rfl, fun x => rfl, rfl, rfl⟩
  · rw [map_smul, Pi.smul_apply, X.slope, smul_smul]; congr 1
    show r * -(a * (X.N : Ω → ℝ) x) = -(a * (r * (X.N : Ω → ℝ) x)); ring
  · have c := X.clock f
    have e1 : ∀ x, ⟪S.grad (r • X.N) x, S.grad f x⟫ = r * ⟪S.grad X.N x, S.grad f x⟫ := fun x => by rw [map_smul, Pi.smul_apply, real_inner_smul_left]
    have e2 : ∀ x, (G.w x * ((r • X.N : S.Fn) : Ω → ℝ) x + 2 * a ^ 2 * ((r • X.N : S.Fn) : Ω → ℝ) x * L.wt ‖X.F x‖ + b * (a * nu) * ((r • X.Y : S.Fn) : Ω → ℝ) x) * (f : Ω → ℝ) x
        = r * ((G.w x * (X.N : Ω → ℝ) x + 2 * a ^ 2 * (X.N : Ω → ℝ) x * L.wt ‖X.F x‖ + b * (a * nu) * (X.Y : Ω → ℝ) x) * (f : Ω → ℝ) x) := fun x => by
      show (G.w x * (r * (X.N : Ω → ℝ) x) + 2 * a ^ 2 * (r * (X.N : Ω → ℝ) x) * L.wt ‖X.F x‖ + b * (a * nu) * (r * (X.Y : Ω → ℝ) x)) * (f : Ω → ℝ) x = _; ring
    simp only [e1, e2]
    rw [integral_const_mul, integral_const_mul, ← mul_add, c]; ring

theorem u4 : U4 := by
  intro L y d n he y0 y1 d0 d1 n0 n1
  have r : ∀ {x t : ℝ}, 0 ≤ t → x ≤ t ^ 2 → √x ≤ t := fun h0 h => (Real.sqrt_le_left h0).2 h
  have p1 : y * d ≤ 1 / 10000 * (1 / 500) := mul_le_mul y1 d1 d0 (by norm_num)
  have p2 : y * n ≤ 1 / 10000 * (1 / 50) := mul_le_mul y1 n1 n0 (by norm_num)
  have u1 : lean (1 / 2) y d n ≤ 39 / 10000 := by
    have : √((4 * y * d + 2 * y * n) / (1 / 2)) ≤ 31 / 10000 := r (by norm_num) (by rw [div_le_iff₀ (by norm_num)]; nlinarith)
    rw [lean]; linarith
  have u0 : 0 ≤ lean (1 / 2) y d n := by rw [lean]; positivity
  have a1 : √(2 / (1 / 2 * L.eps)) ≤ 37 := r (by norm_num) (by rw [he]; norm_num)
  have a2 : √(1 / (2 * L.eps)) ≤ 13 := r (by norm_num) (by rw [he]; norm_num)
  have a3 : √(2 / (2 * (1 / 2) * L.eps)) ≤ 26 := r (by norm_num) (by rw [he]; norm_num)
  have a4 : √(d ^ 2 + 2 * lean (1 / 2) y d n ^ 2) ≤ 6 / 1000 := r (by norm_num) (by
    have := pow_le_pow_left₀ d0 d1 2; have := pow_le_pow_left₀ u0 u1 2; linarith)
  set u := lean (1 / 2) y d n
  rw [theta]
  have b1 : 2 * √(2 / (1 / 2 * L.eps)) * u * √(d ^ 2 + 2 * u ^ 2) ≤ 2 * 37 * (39 / 10000) * (6 / 1000) := by gcongr
  have b2 : 3 * n * (√(1 / (2 * L.eps)) + √(2 / (2 * (1 / 2) * L.eps))) * u ≤ 3 * (1 / 50) * (13 + 26) * (39 / 10000) := by gcongr
  linarith

theorem u5 : U5 := by
  intro Ω _ S L a nu b w G hnu hw hs
  have w0 : L.wt 0 = 0 := by simp [Law.wt]
  refine ⟨{ N := 1, Y := 0, F := 0, P := 0, kap := w, pos := fun x => one_pos, mP := measurable_const, fits := fun x => Or.inl ⟨rfl, by simp [L.hD.le]⟩, slope := fun x => by simp, gauss := fun f => ?_, clock := fun f => ?_ }, fun x => rfl, rfl, rfl⟩
  · simp [hs]
  · have : ∀ x, (G.w x * ((1 : S.Fn) : Ω → ℝ) x + 2 * a ^ 2 * ((1 : S.Fn) : Ω → ℝ) x * L.wt ‖(0 : Ω → Vec) x‖ + b * (a * nu) * ((0 : S.Fn) : Ω → ℝ) x) * (f : Ω → ℝ) x = w * (f : Ω → ℝ) x := fun x => by
      show (G.w x * 1 + 2 * a ^ 2 * 1 * L.wt ‖(0 : Vec)‖ + b * (a * nu) * 0) * _ = _
      rw [norm_zero, w0, hw]; ring
    simp only [this, S.grad_one, inner_zero_left, integral_zero, zero_add, integral_const_mul]

/-! ### a box whose sides are glued, all along one axis -/

noncomputable abbrev ax : Vec := EuclideanSpace.single 0 1
lemma ax_norm : ‖ax‖ = 1 := by simp [ax]

/-- smooth and the same after one side -/
def loops : Subalgebra ℝ (ℝ → ℝ) where
  carrier := {f | ContDiff ℝ 1 f ∧ ∀ x, f (x + 1) = f x}
  mul_mem' := fun {f g} hf hg => ⟨hf.1.mul hg.1, fun x => by simp [hf.2, hg.2]⟩
  add_mem' := fun {f g} hf hg => ⟨hf.1.add hg.1, fun x => by simp [hf.2, hg.2]⟩
  algebraMap_mem' := fun r => ⟨contDiff_const, fun x => rfl⟩

lemma per_bdd {f : ℝ → ℝ} (hc : Continuous f) (hp : ∀ x, f (x + 1) = f x) : ∃ K, ∀ x, |f x| ≤ K := by
  obtain ⟨K, hK⟩ := (isCompact_Icc (a := (0 : ℝ)) (b := 1)).exists_bound_of_continuousOn hc.continuousOn
  refine ⟨K, fun x => ?_⟩
  obtain ⟨y, hy, e⟩ := Function.Periodic.exists_mem_Ico₀ (f := f) hp one_pos x
  rw [e]; exact hK y ⟨hy.1, hy.2.le⟩

lemma der_per {f : ℝ → ℝ} (hp : ∀ x, f (x + 1) = f x) (x : ℝ) : deriv f (x + 1) = deriv f x := by
  have : (fun x => f (x + 1)) = f := funext hp
  rw [← deriv_comp_add_const, this]

noncomputable abbrev side : Measure ℝ := volume.restrict (Ioc 0 1)
instance : IsFiniteMeasure side := ⟨by simp [side]⟩
lemma side_one : side.real univ = 1 := by simp [side, Measure.real]

lemma ring_poinc {f : ℝ → ℝ} (h1 : ContDiff ℝ 1 f) (hp : ∀ x, f (x + 1) = f x) (h0 : ∫ x, f x ∂side = 0) : ∫ x, f x ^ 2 ∂side ≤ ∫ x, deriv f x ^ 2 ∂side := by
  have hd : Continuous (deriv f) := h1.continuous_deriv le_rfl
  have gd : Good (deriv f) := ⟨hd.measurable, per_bdd hd (der_per hp)⟩
  have gf : Good f := ⟨h1.continuous.measurable, per_bdd h1.continuous hp⟩
  have h0' : ∫ x in (0 : ℝ)..1, f x = 0 := by rw [intervalIntegral.integral_of_le zero_le_one]; exact h0
  -- it is zero somewhere
  have z : (0 : ℝ) ∈ range f := by
    refine mem_range_of_exists_le_of_exists_ge h1.continuous ?_ ?_
    · by_contra c; push Not at c
      exact (intervalIntegral.intervalIntegral_pos_of_pos (h1.continuous.intervalIntegrable 0 1) c zero_lt_one).ne' h0'
    · by_contra c; push Not at c
      have := intervalIntegral.intervalIntegral_pos_of_pos (h1.continuous.neg.intervalIntegrable 0 1) (fun x => neg_pos.2 (c x)) zero_lt_one
      have e : ∫ x in (0 : ℝ)..1, (-f) x = -∫ x in (0 : ℝ)..1, f x := intervalIntegral.integral_neg
      rw [e, h0', neg_zero] at this; exact lt_irrefl _ this
  obtain ⟨x0, hx0⟩ := z
  obtain ⟨y, hy, e⟩ := Function.Periodic.exists_mem_Ico₀ (f := f) hp one_pos x0
  rw [e] at hx0
  set D := ∫ x, deriv f x ^ 2 ∂side
  have b : ∀ x ∈ Ioc (0 : ℝ) 1, f x ^ 2 ≤ D := by
    intro x hx
    have a : ∫ t in y..x, deriv f t = f x := by
      rw [intervalIntegral.integral_deriv_eq_sub (fun t _ => h1.differentiable one_ne_zero t) (hd.intervalIntegrable _ _), hx0, sub_zero]
    have sub : uIoc y x ⊆ Ioc 0 1 := fun t ht => by
      rw [mem_uIoc] at ht
      rcases ht with ht | ht
      · exact ⟨hy.1.trans_lt ht.1, ht.2.trans hx.2⟩
      · exact ⟨hx.1.trans ht.1, ht.2.trans hy.2.le⟩
    have c : |f x| ≤ ∫ t, |deriv f t| ∂side := by
      rw [← a]
      refine (intervalIntegral.norm_integral_le_integral_norm_uIoc (f := deriv f)).trans ?_
      exact setIntegral_mono_set (μ := volume) (gd.abs.int (μ := side)) (ae_of_all _ fun t => abs_nonneg _) (LE.le.eventuallyLE sub)
    have q := cs (μ := side) gd.sq (Good.const 1) gd.abs (fun t => sq_nonneg _) (fun t => zero_le_one) fun t => by rw [sq_abs, mul_one]
    have one : ∫ _, (1 : ℝ) ∂side = 1 := by rw [integral_const, side_one]; simp
    rw [one, mul_one] at q
    calc f x ^ 2 = |f x| ^ 2 := (sq_abs _).symm
      _ ≤ (∫ t, |deriv f t| ∂side) ^ 2 := pow_le_pow_left₀ (abs_nonneg _) c 2
      _ ≤ D := q
  calc ∫ x, f x ^ 2 ∂side ≤ ∫ _, D ∂side := setIntegral_mono_on gf.sq.int (Good.const D).int measurableSet_Ioc b
    _ = D := by rw [integral_const, side_one]; simp

noncomputable def ring : Slice ℝ where
  vol := side
  fin := inferInstance
  Fn := loops
  grad := { toFun := fun f x => deriv (f : ℝ → ℝ) x • ax
            map_add' := fun f g => by
              funext x
              show deriv ((f : ℝ → ℝ) + (g : ℝ → ℝ)) x • ax = deriv (f : ℝ → ℝ) x • ax + deriv (g : ℝ → ℝ) x • ax
              rw [deriv_add (f.2.1.differentiable one_ne_zero x) (g.2.1.differentiable one_ne_zero x), add_smul]
            map_smul' := fun r f => by
              funext x
              show deriv (r • (f : ℝ → ℝ)) x • ax = r • (deriv (f : ℝ → ℝ) x • ax)
              rw [deriv_const_smul _ (f.2.1.differentiable one_ne_zero x), smul_eq_mul, mul_smul] }
  leib := fun f g x => by
    show deriv ((f : ℝ → ℝ) * (g : ℝ → ℝ)) x • ax = (f : ℝ → ℝ) x • (deriv (g : ℝ → ℝ) x • ax) + (g : ℝ → ℝ) x • (deriv (f : ℝ → ℝ) x • ax)
    rw [deriv_mul (f.2.1.differentiable one_ne_zero x) (g.2.1.differentiable one_ne_zero x)]; module
  meas := fun f => f.2.1.continuous.measurable
  bdd := fun f => per_bdd f.2.1.continuous f.2.2
  gmeas := fun f => (f.2.1.continuous_deriv le_rfl).measurable.smul_const ax
  gbdd := fun f => by
    obtain ⟨K, hK⟩ := per_bdd (f.2.1.continuous_deriv le_rfl) (der_per f.2.2)
    exact ⟨K, fun x => by show ‖deriv (f : ℝ → ℝ) x • ax‖ ≤ K; rw [norm_smul, ax_norm, mul_one]; exact hK x⟩
  C := 1
  hC := zero_le_one
  poinc := fun f h => by
    have : ∀ x, ‖deriv (f : ℝ → ℝ) x • ax‖ ^ 2 = deriv (f : ℝ → ℝ) x ^ 2 := fun x => by rw [norm_smul, ax_norm, mul_one, Real.norm_eq_abs, sq_abs]
    show ∫ x, (f : ℝ → ℝ) x ^ 2 ∂side ≤ 1 ^ 2 * ∫ x, ‖deriv (f : ℝ → ℝ) x • ax‖ ^ 2 ∂side
    simp only [this]; rw [one_pow, one_mul]; exact ring_poinc f.2.1 f.2.2 h

theorem u6 : U6 := ⟨ring, rfl, rfl, fun f h1 h2 => ⟨⟨f, h1, h2⟩, rfl, fun _ => rfl⟩⟩

/-! ### altered statements -/

/-- a law, and a slice with nothing on it -/
noncomputable def law1 : Law := ⟨1, 1, one_pos, one_pos, le_rfl⟩
noncomputable def void : Given ring := ⟨0, 0, fun _ => le_rfl, fun _ => le_rfl, integrable_zero _ _ _, integrable_zero _ _ _⟩

lemma theta_zero (L : Law) (m M d : ℝ) : theta L m M 0 d 0 = 0 := by simp [theta, lean]

lemma ring_ne : ring.vol ≠ 0 := fun h => by
  have : side = 0 := h
  have := side_one; simp_all

lemma ring_ex {p : ℝ → Prop} (h : ∀ᵐ x ∂ring.vol, p x) : ∃ x, p x := by
  have : NeZero ring.vol := ⟨ring_ne⟩
  exact h.exists

/-- an even flux on the empty slice, not above the threshold -/
noncomputable def flat (c : ℝ) (hc : |c| ≤ 1) : Answer ring law1 void 1 0 0 where
  N := 1
  Y := 0
  F := 0
  P := fun _ => c • ax
  kap := 0
  pos := fun x => one_pos
  mP := measurable_const
  fits := fun x => Or.inl ⟨rfl, by rw [norm_smul, ax_norm, mul_one]; exact hc⟩
  slope := fun x => by simp
  gauss := fun f => by
    have e : ∀ x, ⟪c • ax, ring.grad f x⟫ = c * deriv (f : ℝ → ℝ) x := fun x => by
      show ⟪c • ax, deriv (f : ℝ → ℝ) x • ax⟫ = _
      rw [real_inner_smul_left, real_inner_smul_right, real_inner_self_eq_norm_sq, ax_norm]; ring
    have i : ∫ x, deriv (f : ℝ → ℝ) x ∂side = 0 := by
      show ∫ x in Ioc (0 : ℝ) 1, deriv (f : ℝ → ℝ) x = 0
      rw [← intervalIntegral.integral_of_le zero_le_one, intervalIntegral.integral_deriv_eq_sub (fun t _ => f.2.1.differentiable one_ne_zero t) ((f.2.1.continuous_deriv le_rfl).intervalIntegrable _ _)]
      have := f.2.2 0; rw [zero_add] at this; rw [this, sub_self]
    simp only [e]
    rw [integral_const_mul, show ring.vol = side from rfl, i]; simp [void]
  clock := fun f => by
    have w0 : law1.wt 0 = 0 := by simp [Law.wt]
    simp [ring.grad_one, void, w0]

lemma flat_shallow (c : ℝ) (hc : |c| ≤ 1) : (flat c hc).Shallow 1 2 0 :=
  ⟨fun x => ⟨le_rfl, one_le_two⟩, 0, fun x => ⟨le_rfl, by simp [flat]⟩⟩

theorem f1 : ¬ F1 := by
  intro h
  have := h ℝ ring law1 void 1 0 0 1 2 0 (flat 0 (by simp)) (flat 1 (by simp)) one_pos le_rfl (by simp) one_pos le_rfl (flat_shallow _ _) (flat_shallow _ _) rfl (by rw [mul_zero, zero_mul, theta_zero]; exact one_pos)
  obtain ⟨x, hx⟩ := ring_ex this
  have hx : (0 : ℝ) • ax = (1 : ℝ) • ax := hx
  rw [zero_smul, one_smul] at hx
  have := ax_norm; rw [← hx, norm_zero] at this; exact zero_ne_one this

theorem f2 : ¬ F2 := by
  intro h
  obtain ⟨Z, hN, hY, -, -⟩ := u2 ℝ ring law1 void 1 0 0 2 (flat 0 (by simp)) two_pos
  have n1 : ∀ x, ((flat 0 (by simp)).N : ℝ → ℝ) x = 1 := fun x => rfl
  have y1 : ∀ x, ((flat 0 (by simp)).Y : ℝ → ℝ) x = 0 := fun x => rfl
  have := h ℝ ring law1 void 1 0 0 1 2 0 (flat 0 (by simp)) Z one_pos le_rfl (by simp) one_pos le_rfl (flat_shallow _ _)
    ⟨fun x => by rw [hN, n1]; norm_num, 0, fun x => by rw [hY, y1]; norm_num⟩ (by rw [mul_zero, zero_mul, theta_zero]; exact one_pos)
  obtain ⟨x, hx⟩ := ring_ex this
  rw [hN, n1] at hx; norm_num at hx

/-- a clock with a wave in it -/
noncomputable def wave : ring.Fn := ⟨fun x => 1 + 1 / 2 * Real.cos (2 * Real.pi * x), by fun_prop, fun x => by
  show 1 + 1 / 2 * Real.cos (2 * Real.pi * (x + 1)) = _
  rw [mul_add, mul_one, Real.cos_add_two_pi]⟩

lemma wave_der (x : ℝ) : deriv (wave : ℝ → ℝ) x = -(Real.pi * Real.sin (2 * Real.pi * x)) := by
  have h : HasDerivAt (fun x => 1 + 1 / 2 * Real.cos (2 * Real.pi * x)) (1 / 2 * (-Real.sin (2 * Real.pi * x) * (2 * Real.pi * 1))) x :=
    (((hasDerivAt_id x).const_mul (2 * Real.pi)).cos.const_mul (1 / 2)).const_add 1
  rw [show (wave : ℝ → ℝ) = fun x => 1 + 1 / 2 * Real.cos (2 * Real.pi * x) from rfl, h.deriv]; ring

lemma wave_many : Many ring 0 (fun _ => -(4 * Real.pi ^ 2)) 0 0 0 wave 0 (-(4 * Real.pi ^ 2)) := by
  refine ⟨fun f => by simp, fun f => ?_⟩
  have e1 : ∀ x, ⟪ring.grad wave x, ring.grad f x⟫ = -(Real.pi * Real.sin (2 * Real.pi * x)) * deriv (f : ℝ → ℝ) x := fun x => by
    show ⟪deriv (wave : ℝ → ℝ) x • ax, deriv (f : ℝ → ℝ) x • ax⟫ = _
    rw [real_inner_smul_left, real_inner_smul_right, real_inner_self_eq_norm_sq, ax_norm, wave_der]; ring
  have e2 : ∀ x, (((0 : ℝ → ℝ) x + -(4 * Real.pi ^ 2)) * (wave : ℝ → ℝ) x + 0 * 0 * ((0 : ring.Fn) : ℝ → ℝ) x) * (f : ℝ → ℝ) x = -(4 * Real.pi ^ 2) * (f : ℝ → ℝ) x - 2 * Real.pi ^ 2 * Real.cos (2 * Real.pi * x) * (f : ℝ → ℝ) x := fun x => by
    show ((0 + -(4 * Real.pi ^ 2)) * (1 + 1 / 2 * Real.cos (2 * Real.pi * x)) + 0 * 0 * 0) * (f : ℝ → ℝ) x = _; ring
  simp only [e1, e2]
  have hf := f.2.1.continuous
  have hd := f.2.1.continuous_deriv le_rfl
  have p : ∫ x in (0 : ℝ)..1, -(Real.pi * Real.sin (2 * Real.pi * x)) * deriv (f : ℝ → ℝ) x = ∫ x in (0 : ℝ)..1, 2 * Real.pi ^ 2 * Real.cos (2 * Real.pi * x) * (f : ℝ → ℝ) x := by
    have q := intervalIntegral.integral_mul_deriv_eq_deriv_mul (a := (0 : ℝ)) (b := 1) (u := fun x => -(Real.pi * Real.sin (2 * Real.pi * x))) (v := (f : ℝ → ℝ))
      (u' := fun x => -(2 * Real.pi ^ 2 * Real.cos (2 * Real.pi * x))) (v' := deriv (f : ℝ → ℝ))
      (fun x _ => by
        have h : HasDerivAt (fun x => -(Real.pi * Real.sin (2 * Real.pi * x))) (-(Real.pi * (Real.cos (2 * Real.pi * x) * (2 * Real.pi * 1)))) x :=
          (((hasDerivAt_id x).const_mul (2 * Real.pi)).sin.const_mul Real.pi).neg
        exact h.congr_deriv (by ring))
      (fun x _ => (f.2.1.differentiable one_ne_zero x).hasDerivAt) (Continuous.intervalIntegrable (by fun_prop) _ _) (hd.intervalIntegrable _ _)
    rw [q, mul_one, mul_zero, Real.sin_two_pi, Real.sin_zero]
    simp only [mul_zero, neg_zero, zero_mul, sub_zero, zero_sub]
    rw [← intervalIntegral.integral_neg]
    refine intervalIntegral.integral_congr fun x _ => ?_
    show -(-(2 * Real.pi ^ 2 * Real.cos (2 * Real.pi * x)) * (f : ℝ → ℝ) x) = _; ring
  have p' : ∫ x, -(Real.pi * Real.sin (2 * Real.pi * x)) * deriv (f : ℝ → ℝ) x ∂side = ∫ x, 2 * Real.pi ^ 2 * Real.cos (2 * Real.pi * x) * (f : ℝ → ℝ) x ∂side := by
    rw [intervalIntegral.integral_of_le zero_le_one, intervalIntegral.integral_of_le zero_le_one] at p; exact p
  have i1 : Integrable (fun x => -(4 * Real.pi ^ 2) * (f : ℝ → ℝ) x) side := ((Good.const _).mul (ring.good f)).int
  have i2 : Integrable (fun x => 2 * Real.pi ^ 2 * Real.cos (2 * Real.pi * x) * (f : ℝ → ℝ) x) side := by
    have c : Continuous fun x => 2 * Real.pi ^ 2 * Real.cos (2 * Real.pi * x) * (f : ℝ → ℝ) x := by fun_prop
    exact (c.integrableOn_Icc (a := 0) (b := 1)).mono_set Ioc_subset_Icc_self
  rw [show ring.vol = side from rfl, p', integral_sub i1 i2, integral_const_mul]; ring

lemma one_many : Many ring 0 (fun _ => -(4 * Real.pi ^ 2)) 0 0 0 1 0 (-(4 * Real.pi ^ 2)) := by
  refine ⟨fun f => by simp, fun f => ?_⟩
  have e : ∀ x, (((0 : ℝ → ℝ) x + -(4 * Real.pi ^ 2)) * ((1 : ring.Fn) : ℝ → ℝ) x + 0 * 0 * ((0 : ring.Fn) : ℝ → ℝ) x) * (f : ℝ → ℝ) x = -(4 * Real.pi ^ 2) * (f : ℝ → ℝ) x := fun x => by
    show ((0 + -(4 * Real.pi ^ 2)) * 1 + 0 * 0 * 0) * (f : ℝ → ℝ) x = _; ring
  simp only [e, ring.grad_one, inner_zero_left, integral_zero, zero_add, integral_const_mul]

lemma wave_mean : ∫ x, (wave : ℝ → ℝ) x ∂ring.vol = ∫ x, ((1 : ring.Fn) : ℝ → ℝ) x ∂ring.vol := by
  show ∫ x in Ioc (0 : ℝ) 1, (1 + 1 / 2 * Real.cos (2 * Real.pi * x)) = ∫ x in Ioc (0 : ℝ) 1, (1 : ℝ)
  rw [← intervalIntegral.integral_of_le zero_le_one, ← intervalIntegral.integral_of_le zero_le_one,
    intervalIntegral.integral_add (by simp) (Continuous.intervalIntegrable (by fun_prop) _ _), intervalIntegral.integral_const_mul,
    intervalIntegral.integral_comp_mul_left (fun x => Real.cos x) (by positivity), integral_cos]
  simp

/-- a claim that holds almost everywhere on the box fails nowhere on a whole stretch -/
lemma side_no {p : ℝ → Prop} {t : ℝ} (t0 : 0 < t) (t1 : t ≤ 1) (h : ∀ᵐ x ∂side, p x) (n : ∀ x ∈ Ioo 0 t, ¬ p x) : False := by
  have s : side (Ioo 0 t) = 0 := measure_mono_null n h
  have sub : Ioo (0 : ℝ) t ⊆ Ioc 0 1 := fun x hx => ⟨hx.1, by linarith [hx.2]⟩
  rw [Measure.restrict_apply measurableSet_Ioo, inter_eq_left.2 sub, Real.volume_Ioo, ENNReal.ofReal_eq_zero] at s
  linarith

lemma wave_ne : ¬ ∀ᵐ x ∂ring.vol, (wave : ℝ → ℝ) x = ((1 : ring.Fn) : ℝ → ℝ) x := fun r =>
  side_no (t := 1 / 4) (by norm_num) (by norm_num) (p := fun x => (wave : ℝ → ℝ) x = ((1 : ring.Fn) : ℝ → ℝ) x) r fun x hx h => by
    have h : 1 + 1 / 2 * Real.cos (2 * Real.pi * x) = 1 := h
    have := Real.pi_pos
    have := Real.cos_pos_of_mem_Ioo (x := 2 * Real.pi * x) ⟨by nlinarith [hx.1], by nlinarith [hx.2]⟩
    linarith

theorem f3 : ¬ F3 := fun h =>
  wave_ne (h ℝ ring 0 (fun _ => -(4 * Real.pi ^ 2)) 0 0 0 (4 * Real.pi ^ 2) 0 wave 1 0 0 _ _ (fun x => le_rfl) (integrable_zero _ _ _) (integrable_const _) (fun x => le_rfl) measurable_const (fun x => by simp)
    (by positivity) le_rfl le_rfl (by simp) wave_many one_many wave_mean)

end OWH15
