import LCC25_Example

/-! LCC25, wrong on purpose, part (b): a flux that falls off only like `1/|x|`. Then the surface term
does not die: the push on all charge in a cube stays at one value, not nil, however large the cube. -/
namespace LCC25
open Finset MeasureTheory Set Filter Topology
open scoped ContDiff

/-- a smooth cap on the line: 1 within 1/4, 0 beyond 1/2 -/
noncomputable def cap : ContDiffBump (0 : ℝ) := ⟨1 / 4, 1 / 2, by norm_num, by norm_num⟩

/-- a smooth step: 0 up to 1, 1 from 2 on -/
noncomputable def step (t : ℝ) : ℝ := Real.smoothTransition (t - 1)

theorem contDiff_step : ContDiff ℝ ∞ step := Real.smoothTransition.contDiff.comp (contDiff_id.sub contDiff_const)
theorem diff_cap (t : ℝ) : DifferentiableAt ℝ cap t := (cap.contDiff (n := 1)).differentiable (by simp) t
theorem diff_step (t : ℝ) : DifferentiableAt ℝ step t := contDiff_step.differentiable (by simp) t

theorem cap_far {t : ℝ} (h : 1 / 2 < |t|) : cap t = 0 ∧ deriv cap t = 0 := by
  have h1 : ∀ᶠ s in 𝓝 t, cap s = 0 := by
    filter_upwards [(isOpen_lt continuous_const continuous_abs).mem_nhds h] with s hs
    exact cap.zero_of_le_dist (by simpa [cap, Real.dist_eq] using (show 1 / 2 < |s| from hs).le)
  exact ⟨h1.self_of_nhds, by rw [EventuallyEq.deriv_eq (f₁ := cap) (f := fun _ => 0) h1]; simp⟩

theorem step_low {t : ℝ} (h : t ≤ 1) : step t = 0 := Real.smoothTransition.zero_of_nonpos (by linarith)

theorem step_high {t : ℝ} (h : 2 < t) : step t = 1 ∧ deriv step t = 0 := by
  have h1 : ∀ᶠ s in 𝓝 t, step s = 1 := by
    filter_upwards [lt_mem_nhds h] with s hs using Real.smoothTransition.one_of_one_le (by linarith)
  exact ⟨h1.self_of_nhds, by rw [EventuallyEq.deriv_eq (f := fun _ => (1 : ℝ)) h1]; simp⟩

/-- a potential that lives in a cone about axis 0 and does not change along its rays from distance 2 on -/
noncomputable def cone (x : V) : ℝ := step (x 0) * (cap (x 1 / x 0) * cap (x 2 / x 0))

/-- its slope: a flux that is a pure slope and falls off like `1/|x|` in the cone -/
noncomputable def coneFlux (x : V) (i : Fin 3) : ℝ := D i cone x

theorem cone_low {x : V} (h : x 0 < 1) : cone =ᶠ[𝓝 x] fun _ => 0 := by
  filter_upwards [(isOpen_lt (continuous_apply (0 : Fin 3)) continuous_const).mem_nhds h] with z hz
  simp [cone, step_low (show z 0 ≤ 1 from (show z 0 < 1 from hz).le)]

theorem contDiff_cone : ContDiff ℝ ∞ cone := by
  rw [contDiff_iff_contDiffAt]
  intro x
  rcases lt_or_ge (x 0) 1 with h | h
  · exact contDiffAt_const.congr_of_eventuallyEq (cone_low h)
  · have h0 : x 0 ≠ 0 := by linarith
    have p (k : Fin 3) : ContDiffAt ℝ ∞ (fun z : V => z k) x := (contDiff_apply ℝ ℝ k).contDiffAt
    have c (k : Fin 3) : ContDiffAt ℝ ∞ (fun z : V => cap (z k / z 0)) x :=
      cap.contDiff.contDiffAt.comp x ((p k).div (p 0) h0)
    exact (contDiff_step.contDiffAt.comp x (p 0)).mul ((c 1).mul (c 2))

theorem D_cone {x : V} (h : 0 < x 0) :
    D 0 cone x = deriv step (x 0) * (cap (x 1 / x 0) * cap (x 2 / x 0))
      - step (x 0) * (((x 1 / x 0) * deriv cap (x 1 / x 0) * cap (x 2 / x 0)
        + (x 2 / x 0) * cap (x 1 / x 0) * deriv cap (x 2 / x 0)) / x 0) ∧
    D 1 cone x = step (x 0) * (deriv cap (x 1 / x 0) * cap (x 2 / x 0) / x 0) ∧
    D 2 cone x = step (x 0) * (cap (x 1 / x 0) * deriv cap (x 2 / x 0) / x 0) := by
  have p (k : Fin 3) : HasFDerivAt (fun z : V => z k) (ContinuousLinearMap.proj k : V →L[ℝ] ℝ) x :=
    (ContinuousLinearMap.proj k : V →L[ℝ] ℝ).hasFDerivAt
  have hi : HasFDerivAt (fun z : V => (z 0)⁻¹) ((-(x 0 ^ 2)⁻¹) • (ContinuousLinearMap.proj 0 : V →L[ℝ] ℝ)) x :=
    (hasDerivAt_inv h.ne').comp_hasFDerivAt x (p 0)
  have u (k : Fin 3) : HasFDerivAt (fun z : V => z k / z 0)
      (x k • ((-(x 0 ^ 2)⁻¹) • (ContinuousLinearMap.proj 0 : V →L[ℝ] ℝ)) + (x 0)⁻¹ • (ContinuousLinearMap.proj k : V →L[ℝ] ℝ)) x := by
    simpa only [div_eq_mul_inv] using (p k).fun_mul hi
  have c (k : Fin 3) := (diff_cap (x k / x 0)).hasDerivAt.comp_hasFDerivAt x (u k)
  have s := (diff_step (x 0)).hasDerivAt.comp_hasFDerivAt x (p 0)
  have t := s.mul ((c 1).mul (c 2))
  have t' : HasFDerivAt cone _ x := t
  have h0 : x 0 ≠ 0 := h.ne'
  refine ⟨?_, ?_, ?_⟩ <;>
    (unfold D; rw [t'.fderiv]; simp [-mul_eq_mul_left_iff, -mul_eq_mul_right_iff]; field_simp; try ring)

theorem contDiff_coneFlux : ContDiff ℝ ∞ coneFlux :=
  contDiff_pi.2 fun _ => (contDiff_cone.fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const

/-- the flux is a pure slope -/
theorem coneFlux_slope (x : V) (i j : Fin 3) :
    D j (fun z => coneFlux z i) x = D i (fun z => coneFlux z j) x := by
  have hs : IsSymmSndFDerivAt ℝ cone x := (contDiff_cone.contDiffAt (x := x)).isSymmSndFDerivAt (by simp)
  have hd : DifferentiableAt ℝ (fderiv ℝ cone) x :=
    (contDiff_cone.fderiv_right (m := 1) (by norm_num)).differentiable (by simp) x
  have h (a b : Fin 3) : D b (fun z => coneFlux z a) x
      = fderiv ℝ (fderiv ℝ cone) x (Pi.single b 1) (Pi.single a 1) := by
    unfold coneFlux D
    rw [fderiv_clm_apply hd (differentiableAt_const _)]
    simp
  rw [h, h, hs]

theorem coneFlux_low {x : V} (h : x 0 < 1) : coneFlux x = 0 := by
  funext i; unfold coneFlux D
  rw [(cone_low h).fderiv_eq]; simp

/-- beyond the cone there is nothing -/
theorem coneFlux_side {x : V} (k : Fin 3) (hk : k ≠ 0) (h : x 0 ≤ |x k|) : coneFlux x = 0 := by
  rcases lt_or_ge (x 0) 1 with h1 | h1
  · exact coneFlux_low h1
  · have h0 : 0 < x 0 := by linarith
    have h2 : 1 / 2 < |x k / x 0| := by
      rw [abs_div, abs_of_pos h0, lt_div_iff₀ h0]; linarith
    obtain ⟨e1, e2⟩ := cap_far h2
    obtain ⟨d0, d1, d2⟩ := D_cone h0
    funext i
    fin_cases k
    · exact absurd rfl hk
    · fin_cases i
      · exact d0.trans (by simp at e1 e2; simp [e1, e2])
      · exact d1.trans (by simp at e1 e2; simp [e2])
      · exact d2.trans (by simp at e1 e2; simp [e1])
    · fin_cases i
      · exact d0.trans (by simp at e1 e2; simp [e1, e2])
      · exact d1.trans (by simp at e1 e2; simp [e1])
      · exact d2.trans (by simp at e1 e2; simp [e2])

/-- a bound for the slopes of the cap and of the step -/
theorem slopes_bounded : ∃ B : ℝ, 0 ≤ B ∧ ∀ t, |deriv cap t| ≤ B ∧ |deriv step t| ≤ B := by
  have c1 : Continuous (deriv cap) := (cap.contDiff (n := 1)).continuous_deriv (by simp)
  have c2 : Continuous (deriv step) := contDiff_step.continuous_deriv (by simp)
  obtain ⟨B1, h1⟩ := (isCompact_Icc (a := (-1 : ℝ)) (b := 3)).exists_bound_of_continuousOn c1.continuousOn
  obtain ⟨B2, h2⟩ := (isCompact_Icc (a := (-1 : ℝ)) (b := 3)).exists_bound_of_continuousOn c2.continuousOn
  have h0 : 0 ≤ max B1 B2 := (norm_nonneg _).trans ((h1 0 (by norm_num)).trans (le_max_left _ _))
  refine ⟨max B1 B2, h0, fun t => ?_⟩
  by_cases ht : t ∈ Icc (-1 : ℝ) 3
  · exact ⟨(h1 t ht).trans (le_max_left _ _), (h2 t ht).trans (le_max_right _ _)⟩
  · rw [Set.mem_Icc, not_and_or, not_le, not_le] at ht
    constructor
    · rw [(cap_far (t := t) (by rcases ht with h | h <;> [rw [abs_of_neg (by linarith)]; rw [abs_of_pos (by linarith)]] <;> linarith)).2]
      simpa using h0
    · rcases ht with h | h
      · have : step =ᶠ[𝓝 t] fun _ => 0 := by
          filter_upwards [gt_mem_nhds (show t < 1 by linarith)] with s hs using step_low hs.le
        rw [this.deriv_eq]; simpa using h0
      · rw [(step_high (by linarith)).2]; simpa using h0

/-- the flux falls off like `1/|x|` -/
theorem coneFlux_far : ∃ K : ℝ, ∀ x, 1 ≤ ‖x‖ → ‖coneFlux x‖ ≤ K / ‖x‖ := by
  obtain ⟨B, hB, hs⟩ := slopes_bounded
  refine ⟨4 * B, fun x hx => ?_⟩
  have hx0 : 0 < ‖x‖ := by linarith
  by_cases hz : coneFlux x = 0
  · rw [hz, norm_zero]; positivity
  have h1 : 1 ≤ x 0 := by by_contra h; exact hz (coneFlux_low (not_le.1 h))
  have h0 : 0 < x 0 := by linarith
  have h2 : |x 1| < x 0 := by by_contra h; exact hz (coneFlux_side 1 (by decide) (not_lt.1 h))
  have h3 : |x 2| < x 0 := by by_contra h; exact hz (coneFlux_side 2 (by decide) (not_lt.1 h))
  have hn : ‖x‖ = x 0 := by
    refine le_antisymm ?_ ((le_abs_self _).trans (norm_le_pi_norm x 0))
    rw [pi_norm_le_iff_of_nonneg h0.le]
    intro i; rw [Real.norm_eq_abs]
    fin_cases i
    · exact (abs_of_pos h0).le
    · exact h2.le
    · exact h3.le
  have cle (t : ℝ) : |cap t| ≤ 1 := by rw [abs_of_nonneg cap.nonneg]; exact cap.le_one
  have sle (t : ℝ) : |step t| ≤ 1 := by
    show |Real.smoothTransition (t - 1)| ≤ 1
    rw [abs_of_nonneg (Real.smoothTransition.nonneg _)]; exact Real.smoothTransition.le_one _
  have u1 : |x 1 / x 0| ≤ 1 := by rw [abs_div, abs_of_pos h0, div_le_one h0]; exact h2.le
  have u2 : |x 2 / x 0| ≤ 1 := by rw [abs_div, abs_of_pos h0, div_le_one h0]; exact h3.le
  obtain ⟨d0, d1, d2⟩ := D_cone h0
  set a := x 1 / x 0
  set b := x 2 / x 0
  have q1 : |deriv cap a * cap b| ≤ B := by
    rw [abs_mul]; calc _ ≤ B * 1 := mul_le_mul (hs a).1 (cle b) (abs_nonneg _) hB
      _ = B := mul_one B
  have q2 : |cap a * deriv cap b| ≤ B := by
    rw [abs_mul]; calc _ ≤ 1 * B := mul_le_mul (cle a) (hs b).1 (abs_nonneg _) zero_le_one
      _ = B := one_mul B
  have q3 : |deriv step (x 0) * (cap a * cap b)| ≤ 2 * B / x 0 := by
    rcases lt_or_ge 2 (x 0) with h | h
    · rw [(step_high h).2, zero_mul, abs_zero]; positivity
    · rw [abs_mul, abs_mul, le_div_iff₀ h0]
      have : |cap a| * |cap b| ≤ 1 := by
        calc _ ≤ 1 * 1 := mul_le_mul (cle a) (cle b) (abs_nonneg _) zero_le_one
          _ = 1 := one_mul 1
      calc |deriv step (x 0)| * (|cap a| * |cap b|) * x 0 ≤ B * 1 * 2 := by
            gcongr; exact (hs _).2
        _ = 2 * B := by ring
  have sm (c : ℝ) (C : ℝ) (hc : |c| ≤ C) : |step (x 0) * (c / x 0)| ≤ C / x 0 := by
    rw [abs_mul, abs_div, abs_of_pos h0]
    calc _ ≤ 1 * (C / x 0) := by gcongr; exact sle _
      _ = C / x 0 := one_mul _
  rw [hn, pi_norm_le_iff_of_nonneg (by positivity)]
  intro i; rw [Real.norm_eq_abs]
  have q4 : |a * deriv cap a * cap b + b * cap a * deriv cap b| ≤ 2 * B := by
    have r1 : |a * deriv cap a * cap b| ≤ B := by
      rw [mul_assoc, abs_mul]
      calc _ ≤ 1 * B := mul_le_mul u1 q1 (abs_nonneg _) zero_le_one
        _ = B := one_mul B
    have r2 : |b * cap a * deriv cap b| ≤ B := by
      rw [mul_assoc, abs_mul]
      calc _ ≤ 1 * B := mul_le_mul u2 q2 (abs_nonneg _) zero_le_one
        _ = B := one_mul B
    exact (abs_add_le _ _).trans (by linarith)
  fin_cases i
  · show |D 0 cone x| ≤ _
    rw [d0]
    refine (abs_sub _ _).trans ((add_le_add q3 (sm _ _ q4)).trans (le_of_eq ?_))
    ring
  · show |D 1 cone x| ≤ _
    rw [d1]; exact (sm _ _ q1).trans (by gcongr; linarith)
  · show |D 2 cone x| ≤ _
    rw [d2]; exact (sm _ _ q2).trans (by gcongr; linarith)

/-! ### What goes through the surface of the cube -/

/-- what goes through the front face, per area, when its half width is taken as the unit -/
noncomputable def through (w : Fin 2 → ℝ) : ℝ :=
  ((w 0 * deriv cap (w 0) * cap (w 1) + w 1 * cap (w 0) * deriv cap (w 1)) ^ 2
    - (deriv cap (w 0) * cap (w 1)) ^ 2 - (cap (w 0) * deriv cap (w 1)) ^ 2) / 2

theorem through_outside {w : Fin 2 → ℝ} (h : 1 / 2 < |w 0| ∨ 1 / 2 < |w 1|) : through w = 0 := by
  unfold through
  rcases h with h | h <;> obtain ⟨e1, e2⟩ := cap_far h <;> simp [e1, e2]

theorem through_le (w : Fin 2 → ℝ) :
    ((deriv cap (w 0) * cap (w 1)) ^ 2 + (cap (w 0) * deriv cap (w 1)) ^ 2) / 4 ≤ -through w := by
  by_cases h : 1 / 2 < |w 0| ∨ 1 / 2 < |w 1|
  · rw [through_outside h]
    rcases h with h | h <;> obtain ⟨e1, e2⟩ := cap_far h <;> simp [e1, e2]
  · rw [not_or, not_lt, not_lt] at h
    have h0 : w 0 ^ 2 ≤ 1 / 4 := by nlinarith [abs_nonneg (w 0), sq_abs (w 0), h.1]
    have h1 : w 1 ^ 2 ≤ 1 / 4 := by nlinarith [abs_nonneg (w 1), sq_abs (w 1), h.2]
    unfold through
    set A := deriv cap (w 0) * cap (w 1) with hA
    set B := cap (w 0) * deriv cap (w 1) with hB
    have e : w 0 * deriv cap (w 0) * cap (w 1) + w 1 * cap (w 0) * deriv cap (w 1) = w 0 * A + w 1 * B := by
      rw [hA, hB]; ring
    rw [e]
    have c : (w 0 * A + w 1 * B) ^ 2 ≤ (w 0 ^ 2 + w 1 ^ 2) * (A ^ 2 + B ^ 2) := by
      nlinarith [sq_nonneg (w 0 * B - w 1 * A)]
    have c2 : (w 0 ^ 2 + w 1 ^ 2) * (A ^ 2 + B ^ 2) ≤ 1 / 2 * (A ^ 2 + B ^ 2) :=
      mul_le_mul_of_nonneg_right (by linarith) (by positivity)
    linarith

theorem continuous_through : Continuous through := by
  have c1 : Continuous (deriv cap) := (cap.contDiff (n := 1)).continuous_deriv (by simp)
  have c0 : Continuous cap := cap.continuous
  unfold through
  fun_prop

/-- it does not add up to nothing -/
theorem integral_through_neg : ∫ w, through w < 0 := by
  have hs : HasCompactSupport through := by
    refine HasCompactSupport.intro (isCompact_closedBall (0 : Fin 2 → ℝ) 1) fun w hw => through_outside ?_
    by_contra h
    rw [not_or, not_lt, not_lt] at h
    refine hw ?_
    rw [mem_closedBall_zero_iff, pi_norm_le_iff_of_nonneg zero_le_one]
    intro k; rw [Real.norm_eq_abs]
    fin_cases k
    · exact h.1.trans (by norm_num)
    · exact h.2.trans (by norm_num)
  obtain ⟨c, hc, hd⟩ := exists_deriv_eq_slope cap (show (0 : ℝ) < 1 by norm_num) cap.continuous.continuousOn
    (fun t _ => (diff_cap t).differentiableWithinAt)
  have e0 : cap (0 : ℝ) = 1 := cap.one_of_mem_closedBall (by simp [cap])
  have e1 : cap (1 : ℝ) = 0 := (cap_far (by norm_num)).1
  have h1 : 0 < ∫ w, -through w := by
    refine continuous_through.neg.integral_pos_of_hasCompactSupport_nonneg_nonzero (x := ![c, 0]) hs.neg
      (fun w => le_trans (by positivity) (through_le w)) ?_
    have := through_le ![c, 0]
    have h2 : (0 : ℝ) < ((deriv cap (![c, 0] 0) * cap (![c, 0] 1)) ^ 2
        + (cap (![c, 0] 0) * deriv cap (![c, 0] 1)) ^ 2) / 4 := by
      have : deriv cap c * cap (0 : ℝ) = -1 := by rw [hd, e0, e1]; norm_num
      simp only [Matrix.cons_val_zero, Matrix.cons_val_one, this]
      positivity
    exact (h2.trans_le this).ne'
  rw [integral_neg] at h1
  linarith

/-- the stress of the flux through the front face of the cube -/
theorem front {L : ℝ} (hL : 2 < L) (y : Fin 2 → ℝ) :
    stress E2 (coneFlux ((0 : Fin 3).insertNth L y)) 0 0 = (L ^ 2)⁻¹ * through (L⁻¹ • y) := by
  have hL0 : 0 < L := by linarith
  set x : V := (0 : Fin 3).insertNth L y with hx
  have x0 : x 0 = L := by rw [hx]; exact Fin.insertNth_apply_same (α := fun _ => ℝ) (0 : Fin 3) L y
  have x1 : x 1 = y 0 := by rw [hx]; exact Fin.insertNth_apply_succAbove (α := fun _ => ℝ) (0 : Fin 3) L y 0
  have x2 : x 2 = y 1 := by rw [hx]; exact Fin.insertNth_apply_succAbove (α := fun _ => ℝ) (0 : Fin 3) L y 1
  obtain ⟨d0, d1, d2⟩ := D_cone (x := x) (by rw [x0]; exact hL0)
  rw [x0, x1, x2, (step_high hL).1, (step_high hL).2] at d0
  rw [x0, x1, x2, (step_high hL).1] at d1 d2
  have f0 : coneFlux x 0 = D 0 cone x := rfl
  have f1 : coneFlux x 1 = D 1 cone x := rfl
  have f2 : coneFlux x 2 = D 2 cone x := rfl
  have u0 : (L⁻¹ • y) 0 = y 0 / L := by simp [div_eq_inv_mul]
  have u1 : (L⁻¹ • y) 1 = y 1 / L := by simp [div_eq_inv_mul]
  simp only [stress, D_E2, E2, ite_true, Fin.sum_univ_three, through, f0, f1, f2, d0, d1, d2, u0, u1]
  field_simp
  ring

/-- **The push that does not die.** Energy `|v|²/2`, no flux of the host. The push on all charge in the
cube of half width `L` is the same for every `L > 2`, and it is not nil. -/
theorem cone_force {L : ℝ} (hL : 2 < L) :
    ∫ x in cube L, (∑ j, D j (fun z => coneFlux z j) x) * push E2 coneFlux x 0 = ∫ w, through w := by
  have hL0 : 0 < L := by linarith
  have hd : Differentiable ℝ coneFlux := contDiff_coneFlux.differentiable (by simp)
  have hE (v : V) : DifferentiableAt ℝ E2 v := contDiff_E2.differentiable (by norm_num) v
  have hp : Differentiable ℝ (push E2 coneFlux) := by rw [push_E2]; exact hd
  have hsl (x : V) (i j : Fin 3) : D j (fun z => push E2 coneFlux z i) x = D i (fun z => push E2 coneFlux z j) x := by
    rw [push_E2]; exact coneFlux_slope x i j
  have hR (j : Fin 3) : ContDiff ℝ 1 fun z => stress E2 (coneFlux z) 0 j := by
    have c (k : Fin 3) : ContDiff ℝ 1 fun z => coneFlux z k :=
      (contDiff_pi.1 contDiff_coneFlux k).of_le (by exact_mod_cast le_top)
    simp only [stress, D_E2, E2]
    split_ifs
    · exact ((c 0).mul (c j)).sub ((ContDiff.sum fun k _ => (c k).mul (c k)).sub ((ContDiff.sum fun k _ => (c k).pow 2).div_const 2))
    · exact ((c 0).mul (c j)).sub contDiff_const
  have hdiv (x : V) : ∑ j, D j (fun z => stress E2 (coneFlux z) 0 j) x
      = (∑ j, D j (fun z => coneFlux z j) x) * push E2 coneFlux x 0 :=
    stress_divergence (hE _) (hd x) (hp x) (hsl x) 0
  have hc : Continuous fun x => ∑ j, D j (fun z => stress E2 (coneFlux z) 0 j) x :=
    continuous_finsetSum _ fun j _ => ((hR j).continuous_fderiv (by simp)).clm_apply continuous_const
  have h := integral_divergence_of_hasFDerivAt_off_countable' (fun _ => -L : V) (fun _ => L)
    (fun i => by simp; linarith) (fun j z => stress E2 (coneFlux z) 0 j)
    (fun j x => fderiv ℝ (fun z => stress E2 (coneFlux z) 0 j) x) ∅ countable_empty
    (fun j => (hR j).continuous.continuousOn) (fun x _ j => ((hR j).differentiable (by simp) x).hasFDerivAt)
    (hc.continuousOn.integrableOn_compact (isCompact_cube L))
  have h1 : ∫ x in cube L, (∑ j, D j (fun z => coneFlux z j) x) * push E2 coneFlux x 0 = _ :=
    (setIntegral_congr_fun (measurableSet_cube L) fun x _ => (hdiv x).symm).trans h
  rw [h1, Fin.sum_univ_three]
  have z0 (j : Fin 3) {x : V} (hx : coneFlux x = 0) : stress E2 (coneFlux x) 0 j = 0 := by
    simp [stress, D_E2, E2, hx]
  -- a point of a face lies on the surface, so its first coordinate is at most `L`
  have le0 {j : Fin 3} {c : ℝ} (hc : |c| = L) {y : Fin 2 → ℝ}
      (hy : y ∈ Icc ((fun _ => -L : V) ∘ j.succAbove) ((fun _ => L : V) ∘ j.succAbove)) :
      (j.insertNth c y : V) 0 ≤ L := by
    have := norm_le_pi_norm (j.insertNth c y : V) 0
    rw [norm_face hL0.le hc j hy] at this
    exact (le_abs_self _).trans this
  have side (j : Fin 3) (hj : j ≠ 0) (c : ℝ) (hc : |c| = L) :
      ∫ y in Icc ((fun _ => -L : V) ∘ j.succAbove) ((fun _ => L : V) ∘ j.succAbove),
        stress E2 (coneFlux (j.insertNth c y)) 0 j = 0 := by
    refine setIntegral_eq_zero_of_forall_eq_zero fun y hy => z0 j (coneFlux_side j hj ?_)
    rw [Fin.insertNth_apply_same, hc]; exact le0 hc hy
  have hmL : |(-L)| = L := by rw [abs_neg, abs_of_pos hL0]
  have back : ∫ y in Icc ((fun _ => -L : V) ∘ (0 : Fin 3).succAbove) ((fun _ => L : V) ∘ (0 : Fin 3).succAbove),
      stress E2 (coneFlux ((0 : Fin 3).insertNth (-L) y)) 0 0 = 0 := by
    refine setIntegral_eq_zero_of_forall_eq_zero fun y _ => z0 0 (coneFlux_low ?_)
    rw [Fin.insertNth_apply_same]; linarith
  have fr : ∫ y in Icc ((fun _ => -L : V) ∘ (0 : Fin 3).succAbove) ((fun _ => L : V) ∘ (0 : Fin 3).succAbove),
      stress E2 (coneFlux ((0 : Fin 3).insertNth L y)) 0 0 = ∫ w, through w := by
    simp only [front hL]
    rw [setIntegral_eq_integral_of_forall_compl_eq_zero, integral_const_mul,
      Measure.integral_comp_inv_smul_of_nonneg _ _ hL0.le]
    · simp; field_simp
    · intro y hy
      rw [through_outside, mul_zero]
      by_contra hn
      rw [not_or, not_lt, not_lt] at hn
      refine hy ?_
      have b (k : Fin 2) : |y k| ≤ L := by
        have : |(L⁻¹ • y) k| ≤ 1 / 2 := by fin_cases k; exacts [hn.1, hn.2]
        rw [Pi.smul_apply, smul_eq_mul, abs_mul, abs_of_pos (inv_pos.2 hL0), inv_mul_le_iff₀ hL0] at this
        linarith
      exact ⟨fun k => (abs_le.1 (b k)).1, fun k => (abs_le.1 (b k)).2⟩
  rw [fr, back, side 1 (by decide) L (abs_of_pos hL0), side 1 (by decide) (-L) hmL,
    side 2 (by decide) L (abs_of_pos hL0), side 2 (by decide) (-L) hmL]
  ring

/-- **(b)** A flux that falls off only like `1/|x|` is not enough. There is a smooth flux that is a pure
slope, falls off like `1/|x|`, and for the energy `|v|²/2` (push = flux, no push of the host) the push on
all charge in the cube of half width `L` stays at one value `-c` below nil for every `L > 2`. (The charge
of this flux is not integrable.) -/
theorem slow_fall_off_keeps_a_push : ∃ (P : V → V) (K c : ℝ), 0 < c ∧ ContDiff ℝ ∞ P ∧
    (∀ x i j, D j (fun z => push E2 P z i) x = D i (fun z => push E2 P z j) x) ∧
    (∀ x, 1 ≤ ‖x‖ → ‖P x - 0‖ ≤ K / ‖x‖) ∧ (∀ i, D i E2 0 = 0) ∧
    ∀ L, 2 < L → ∫ x in cube L, (∑ j, D j (fun z => P z j) x) * push E2 P x 0 = -c := by
  obtain ⟨K, hK⟩ := coneFlux_far
  refine ⟨coneFlux, K, -∫ w, through w, by linarith [integral_through_neg], contDiff_coneFlux,
    fun x i j => by rw [push_E2]; exact coneFlux_slope x i j, fun x hx => by rw [sub_zero]; exact hK x hx,
    fun i => by rw [D_E2]; rfl, fun L hL => by rw [neg_neg]; exact cone_force hL⟩

end LCC25
#print axioms LCC25.contDiff_cone
#print axioms LCC25.D_cone
#print axioms LCC25.coneFlux_slope
#print axioms LCC25.coneFlux_far
#print axioms LCC25.integral_through_neg
#print axioms LCC25.cone_force
#print axioms LCC25.slow_fall_off_keeps_a_push
