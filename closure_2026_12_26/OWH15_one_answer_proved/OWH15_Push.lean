import OWH15_Law
import OWH15_Rest
import OWH15_Statement_2
/-! OWH15, proofs, part 7: an answer that has a push exists, for every law (V5). Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set
open scoped RealInnerProductSpace
namespace OWH15

/-- a smooth step from 0 to 1 -/
noncomputable abbrev st (x : ℝ) : ℝ := Real.smoothTransition x
noncomputable abbrev cw (x : ℝ) : ℝ := Real.cos (2 * Real.pi * x)
/-- the push along the box, in units of the threshold: up where the wave is above 1/2, down where it is below -1/2, nothing between -/
noncomputable def ph (x : ℝ) : ℝ := st (cw x - 1 / 2) - st (-cw x - 1 / 2)
/-- the free part of the flux, from -1 to 1, turning where there is no push -/
noncomputable def th (x : ℝ) : ℝ := 2 * st (cw x + 1 / 2) - 1

lemma st_smooth : ContDiff ℝ 1 st := Real.smoothTransition.contDiff
lemma ph_smooth : ContDiff ℝ 1 ph := (st_smooth.comp (by fun_prop)).sub (st_smooth.comp (by fun_prop))
lemma th_smooth : ContDiff ℝ 1 th := (contDiff_const.mul (st_smooth.comp (by fun_prop))).sub contDiff_const
lemma cw_per (x : ℝ) : cw (x + 1) = cw x := by simp only [cw]; rw [mul_add, mul_one, Real.cos_add_two_pi]
lemma cw_half (x : ℝ) : cw (x + 1 / 2) = -cw x := by simp only [cw]; rw [show 2 * Real.pi * (x + 1 / 2) = 2 * Real.pi * x + Real.pi by ring, Real.cos_add_pi]
lemma ph_per (x : ℝ) : ph (x + 1) = ph x := by simp only [ph, cw_per]
lemma th_per (x : ℝ) : th (x + 1) = th x := by simp only [th, cw_per]
lemma ph_half (x : ℝ) : ph (x + 1 / 2) = -ph x := by simp only [ph, cw_half, neg_neg]; ring

lemma st0 (x : ℝ) : 0 ≤ st x := Real.smoothTransition.nonneg x
lemma st1 (x : ℝ) : st x ≤ 1 := Real.smoothTransition.le_one x

lemma ph_abs (x : ℝ) : |ph x| ≤ 1 := by
  have a := st0 (cw x - 1 / 2); have b := st1 (cw x - 1 / 2); have c := st0 (-cw x - 1 / 2); have d := st1 (-cw x - 1 / 2)
  rw [ph, abs_le]; constructor <;> linarith
lemma th_abs (x : ℝ) : |th x| ≤ 1 := by
  have a := st0 (cw x + 1 / 2); have b := st1 (cw x + 1 / 2)
  rw [th, abs_le]; constructor <;> linarith

/-- where there is a push the free part stands fast, along it -/
lemma th_ph (x : ℝ) (h : ph x ≠ 0) : th x * |ph x| = ph x := by
  rcases le_or_gt (cw x) (1 / 2) with c | c
  · rcases le_or_gt (-1 / 2) (cw x) with d | d
    · exact absurd (by rw [ph, st, st, Real.smoothTransition.zero_of_nonpos (by linarith), Real.smoothTransition.zero_of_nonpos (by linarith), sub_zero]) h
    · have e : ph x = -st (-cw x - 1 / 2) := by rw [ph, st, Real.smoothTransition.zero_of_nonpos (show cw x - 1 / 2 ≤ 0 by linarith), zero_sub]
      have f : th x = -1 := by rw [th, st, Real.smoothTransition.zero_of_nonpos (show cw x + 1 / 2 ≤ 0 by linarith)]; ring
      rw [f, e, abs_neg, abs_of_nonneg (st0 _)]; ring
  · have e : ph x = st (cw x - 1 / 2) := by rw [ph, st, st, Real.smoothTransition.zero_of_nonpos (show -cw x - 1 / 2 ≤ 0 by linarith), sub_zero]
    have f : th x = 1 := by rw [th, st, Real.smoothTransition.one_of_one_le (show 1 ≤ cw x + 1 / 2 by linarith)]; ring
    rw [f, e, abs_of_nonneg (st0 _), one_mul]

lemma ph_pos {x : ℝ} (h : x ∈ Ioo (0 : ℝ) (1 / 6)) : ph x ≠ 0 := by
  have p := Real.pi_pos
  have c : 1 / 2 < cw x := by
    rw [← Real.cos_pi_div_three]
    exact Real.cos_lt_cos_of_nonneg_of_le_pi_div_two (by have := h.1; positivity) (by linarith) (by nlinarith [h.2])
  have e : ph x = st (cw x - 1 / 2) := by rw [ph, st, st, Real.smoothTransition.zero_of_nonpos (show -cw x - 1 / 2 ≤ 0 by linarith), sub_zero]
  rw [e]; exact (Real.smoothTransition.pos_of_pos (by linarith)).ne'

lemma ph_mean : ∫ x in (0 : ℝ)..1, ph x = 0 := by
  have i : ∀ a b, IntervalIntegrable ph volume a b := fun a b => ph_smooth.continuous.intervalIntegrable a b
  have h : ∫ x in (1 / 2 : ℝ)..1, ph x = -∫ x in (0 : ℝ)..(1 / 2), ph x := by
    have := intervalIntegral.integral_comp_add_right (a := (0 : ℝ)) (b := 1 / 2) ph (1 / 2)
    rw [show (0 : ℝ) + 1 / 2 = 1 / 2 by norm_num, show (1 / 2 : ℝ) + 1 / 2 = 1 by norm_num] at this
    rw [← this, ← intervalIntegral.integral_neg]; exact intervalIntegral.integral_congr fun x _ => ph_half x
  rw [← intervalIntegral.integral_add_adjacent_intervals (i 0 (1 / 2)) (i (1 / 2) 1), h]; ring

/-- minus the sum of the push: the potential, for a = 1 and threshold 1 -/
noncomputable def po (x : ℝ) : ℝ := -∫ t in (0 : ℝ)..x, ph t

lemma po_der (x : ℝ) : HasDerivAt po (-ph x) x :=
  (intervalIntegral.integral_hasDerivAt_right (ph_smooth.continuous.intervalIntegrable _ _) (ph_smooth.continuous.stronglyMeasurableAtFilter _ _) ph_smooth.continuous.continuousAt).neg

lemma po_smooth : ContDiff ℝ 1 po := by
  rw [contDiff_one_iff_deriv]
  refine ⟨fun x => (po_der x).differentiableAt, ?_⟩
  rw [show deriv po = fun x => -ph x from funext fun x => (po_der x).deriv]; exact ph_smooth.continuous.neg

lemma po_per (x : ℝ) : po (x + 1) = po x := by
  have i : ∀ a b, IntervalIntegrable ph volume a b := fun a b => ph_smooth.continuous.intervalIntegrable a b
  have h : ∫ t in x..(x + 1), ph t = 0 := by
    rw [Function.Periodic.intervalIntegral_add_eq (f := ph) (T := 1) ph_per x 0, zero_add]; exact ph_mean
  rw [po, po, ← intervalIntegral.integral_add_adjacent_intervals (i 0 x) (i x (x + 1)), h, add_zero]

noncomputable def poF : ring.Fn := ⟨po, po_smooth, po_per⟩

theorem v5 : V5 := by
  intro L b δ hδ
  have hD := L.hD
  have he := L.he
  -- the flux along the box
  let p : ℝ → ℝ := fun x => L.D0 * th x + L.eps * (L.D0 * ph x)
  have ps : ContDiff ℝ 1 p := (contDiff_const.mul th_smooth).add (contDiff_const.mul (contDiff_const.mul ph_smooth))
  have pp : ∀ x, p (x + 1) = p x := fun x => by simp only [p, th_per, ph_per]
  have pd := ps.continuous_deriv le_rfl
  obtain ⟨K, hK⟩ := per_bdd pd (der_per pp)
  obtain ⟨K1, hK1⟩ := per_bdd po_smooth.continuous po_per
  have K0 : 0 ≤ K := (abs_nonneg _).trans (hK 0)
  have K10 : 0 ≤ K1 := (abs_nonneg _).trans (hK1 0)
  let nu := K + 1
  have nu0 : 0 < nu := by simp only [nu]; linarith
  -- the box is made weak enough
  obtain ⟨a, a0, s1, s2⟩ : ∃ a : ℝ, 0 < a ∧ a * nu * 1 ^ 2 < δ ∧ theta L 1 1 (2 * (a * L.D0 * K1)) (a * L.D0 * 1) (a * nu * 1 ^ 2) < δ := by
    have c1 : Continuous fun a : ℝ => a * nu * 1 ^ 2 := by fun_prop
    have c2 : Continuous fun a : ℝ => theta L 1 1 (2 * (a * L.D0 * K1)) (a * L.D0 * 1) (a * nu * 1 ^ 2) := by unfold theta lean; fun_prop
    have e1 := (c1.tendsto 0).eventually_lt_const (show (0 : ℝ) * nu * 1 ^ 2 < δ by simpa using hδ)
    have e2 := (c2.tendsto 0).eventually_lt_const (show theta L 1 1 (2 * (0 * L.D0 * K1)) (0 * L.D0 * 1) (0 * nu * 1 ^ 2) < δ by simpa [theta, lean] using hδ)
    have e3 := (e1.and e2).filter_mono (nhdsWithin_le_nhds (s := Ioi 0))
    obtain ⟨a, ⟨h1, h2⟩, h3⟩ := (e3.and self_mem_nhdsWithin).exists
    exact ⟨a, h3, h1, h2⟩
  let F : ℝ → Vec := fun x => (L.D0 * ph x) • ax
  have nF : ∀ x, ‖F x‖ = L.D0 * |ph x| := fun x => by simp only [F]; rw [norm_smul, ax_norm, mul_one, Real.norm_eq_abs, abs_mul, abs_of_pos hD]
  have nFle : ∀ x, ‖F x‖ ≤ L.D0 := fun x => by rw [nF]; nlinarith [ph_abs x]
  have wtm : Measurable fun x => L.wt ‖F x‖ := wt_meas L ((ph_smooth.continuous.measurable.const_mul _).smul_const ax).norm fun x => norm_nonneg _
  let Kw := (L.D0 + L.eps * L.D0) * L.D0
  have wt0 : ∀ x, 0 ≤ L.wt ‖F x‖ := fun x => wt_nonneg L (norm_nonneg _)
  have dF : ∀ x, L.disp ‖F x‖ = L.D0 + L.eps * ‖F x‖ := fun x => by
    have : ‖F x‖ / (1 + ‖F x‖) ≤ L.D0 := (div_le_self (norm_nonneg _) (by linarith [norm_nonneg (F x)])).trans (nFle x)
    rw [Law.disp, max_eq_left this]
  have wtK : ∀ x, L.wt ‖F x‖ ≤ Kw := fun x => by
    have h := wt_sub_le L le_rfl (norm_nonneg (F x))
    have z : L.wt 0 = 0 := by simp [Law.wt]
    rw [z, dF, sub_zero, sub_zero] at h
    exact h.trans (mul_le_mul (by nlinarith [nFle x]) (nFle x) (norm_nonneg _) (by positivity))
  let Y : ring.Fn := (a * L.D0) • poF
  have Yx : ∀ x, (Y : ℝ → ℝ) x = a * L.D0 * po x := fun x => rfl
  let K2 := 2 * a ^ 2 * Kw + |b| * (a * nu) * (a * L.D0 * K1)
  let w : ℝ → ℝ := fun x => K2 - 2 * a ^ 2 * L.wt ‖F x‖ - b * (a * nu) * (Y : ℝ → ℝ) x
  have Yb : ∀ x, |b * (a * nu) * (Y : ℝ → ℝ) x| ≤ |b| * (a * nu) * (a * L.D0 * K1) := fun x => by
    rw [abs_mul, abs_mul, abs_of_pos (mul_pos a0 nu0), Yx, abs_mul, abs_of_pos (mul_pos a0 hD)]
    have := hK1 x; gcongr
  have w0 : ∀ x, 0 ≤ w x := fun x => by
    have h1 := (abs_le.1 (Yb x)).2
    have h2 := mul_le_mul_of_nonneg_left (wtK x) (show 0 ≤ 2 * a ^ 2 by positivity)
    simp only [w, K2]; linarith
  have gw : Good w := ((Good.const K2).sub ((Good.const (2 * a ^ 2)).mul ⟨wtm, Kw, fun x => by rw [abs_of_nonneg (wt0 x)]; exact wtK x⟩)).sub ((Good.const (b * (a * nu))).mul (ring.good Y))
  let G : Given ring := ⟨w, fun x => nu + deriv p x, w0, fun x => by have := (abs_le.1 (hK x)).1; simp only [nu]; linarith, gw.int, ((Good.const nu).add ⟨pd.measurable, K, hK⟩).int⟩
  let X : Answer ring L G a nu b :=
    { N := 1, Y := Y, F := F, P := fun x => p x • ax, kap := K2
      pos := fun x => one_pos
      mP := ps.continuous.measurable.smul_const ax
      fits := fun x => by
        rcases eq_or_ne (ph x) 0 with z | z
        · refine Or.inl ⟨by simp only [F, z, mul_zero, zero_smul], ?_⟩
          rw [norm_smul, ax_norm, mul_one, Real.norm_eq_abs]; simp only [p, z, mul_zero, add_zero]
          rw [abs_mul, abs_of_pos hD]; nlinarith [th_abs x]
        · have n0 : 0 < |ph x| := abs_pos.2 z
          refine Or.inr ⟨?_, ?_⟩
          · rw [← norm_ne_zero_iff, nF]; positivity
          · rw [dF, nF]; simp only [F, p]; rw [smul_smul]; congr 1
            have := th_ph x z
            field_simp
            nlinarith
      slope := fun x => by
        show deriv ((a * L.D0) • po) x • ax = -(a * 1) • ((L.D0 * ph x) • ax)
        rw [deriv_const_smul _ (po_der x).differentiableAt, (po_der x).deriv, smul_smul, smul_eq_mul]; congr 1; ring
      gauss := fun f => by
        have hd := f.2.1.continuous_deriv le_rfl
        have e : ∀ x, ⟪p x • ax, ring.grad f x⟫ = p x * deriv (f : ℝ → ℝ) x := fun x => by
          show ⟪p x • ax, deriv (f : ℝ → ℝ) x • ax⟫ = _
          rw [real_inner_smul_left, real_inner_smul_right, real_inner_self_eq_norm_sq, ax_norm]; ring
        have e' : ∀ x, (nu + deriv p x - nu) * (f : ℝ → ℝ) x = deriv p x * (f : ℝ → ℝ) x := fun x => by ring
        show ∫ x, ⟪p x • ax, ring.grad f x⟫ ∂side = -∫ x, (nu + deriv p x - nu) * (f : ℝ → ℝ) x ∂side
        simp only [e, e']
        have q := intervalIntegral.integral_mul_deriv_eq_deriv_mul (a := (0 : ℝ)) (b := 1) (u := p) (v := (f : ℝ → ℝ)) (u' := deriv p) (v' := deriv (f : ℝ → ℝ))
          (fun x _ => (ps.differentiable one_ne_zero x).hasDerivAt) (fun x _ => (f.2.1.differentiable one_ne_zero x).hasDerivAt) (pd.intervalIntegrable _ _) (hd.intervalIntegrable _ _)
        have r1 := pp 0
        have r2 := f.2.2 0
        rw [zero_add] at r1 r2
        rw [r1, r2, sub_self, zero_sub, intervalIntegral.integral_of_le zero_le_one, intervalIntegral.integral_of_le zero_le_one] at q
        exact q
      clock := fun f => by
        have e : ∀ x, (w x * ((1 : ring.Fn) : ℝ → ℝ) x + 2 * a ^ 2 * ((1 : ring.Fn) : ℝ → ℝ) x * L.wt ‖F x‖ + b * (a * nu) * (Y : ℝ → ℝ) x) * (f : ℝ → ℝ) x = K2 * (f : ℝ → ℝ) x := fun x => by
          show (w x * 1 + 2 * a ^ 2 * 1 * L.wt ‖F x‖ + b * (a * nu) * (Y : ℝ → ℝ) x) * _ = _
          simp only [w]; ring
        show ∫ x, ⟪ring.grad 1 x, ring.grad f x⟫ ∂ring.vol + ∫ x, (w x * ((1 : ring.Fn) : ℝ → ℝ) x + 2 * a ^ 2 * ((1 : ring.Fn) : ℝ → ℝ) x * L.wt ‖F x‖ + b * (a * nu) * (Y : ℝ → ℝ) x) * (f : ℝ → ℝ) x ∂ring.vol = _
        simp only [e, ring.grad_one, inner_zero_left, integral_zero, zero_add, integral_const_mul] }
  refine ⟨ring, a, nu, 1, 1, 2 * (a * L.D0 * K1), G, X, a0, nu0, one_pos, by positivity, ⟨fun x => ⟨le_rfl, le_rfl⟩, -(a * L.D0 * K1), fun x => ?_⟩, s1, s2, fun h => ?_⟩
  · have h := abs_le.1 (hK1 x)
    have p1 := mul_pos a0 hD
    show -(a * L.D0 * K1) ≤ a * L.D0 * po x ∧ a * L.D0 * po x ≤ -(a * L.D0 * K1) + 2 * (a * L.D0 * K1)
    constructor <;> nlinarith
  · exact side_no (t := 1 / 6) (by norm_num) (by norm_num) (p := fun x => F x = 0) h fun x hx z => by
      have n := nF x
      rw [z, norm_zero] at n
      have := abs_pos.2 (ph_pos hx); have := mul_pos hD this; linarith

end OWH15
