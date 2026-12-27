import drv1_a26_geometry
import OPR2_Main
import OPR2_Clock

/-!
# DRV1 A26, the join: J0 to J3 of `drv1_a26_statement.lean` proved, T1 and T2 proved false

With the metric free, action (A) with P = 0, no multiplier and a static clock of unit rate allows one round metric only,
Schwarzschild-de Sitter, and leaves one constant of the clock open. Information only; adopts nothing; moves no gate word.
-/

noncomputable section
namespace DRV1.A26
open BHS1.A5 BHS1.A6 HIL1 FEQ1 OPR2
open scoped ContDiff

/-- **J0.** -/
theorem rowInside : RowInside := by
  intro v
  funext a b x
  fin_cases a <;> fin_cases b <;> simp [gS, gi, gicf, Matrix.cons_val] <;> ring

/-! ## the family as a background of the action -/

section background
variable {v s : ℝ → ℝ} {I : Set ℝ}

lemma gS_smooth (hIo : IsOpen I) (hI0 : ∀ r ∈ I, 0 < r) (hv : ContDiffOn ℝ ∞ v I) (hs : ContDiffOn ℝ ∞ s I)
    (a b : Fin 4) : ContDiffOn ℝ ∞ (gS v s a b) (D6 I) := by
  intro y hy
  refine ContDiffAt.contDiffWithinAt ?_
  have hr : y 1 ≠ 0 := (hI0 _ hy.1).ne'
  have h1 : ContDiffAt ℝ ∞ (fun y : X => y 1) y := (contDiff_apply ℝ ℝ (1 : Fin 4)).contDiffAt
  have h2 : ContDiffAt ℝ ∞ (fun y : X => y 2) y := (contDiff_apply ℝ ℝ (2 : Fin 4)).contDiffAt
  have hv' : ContDiffAt ℝ ∞ (fun y : X => v (y 1)) y :=
    ContDiffAt.comp (g := v) (f := fun y : X => y 1) y ((hv _ hy.1).contDiffAt (hIo.mem_nhds hy.1)) h1
  have hs' : ContDiffAt ℝ ∞ (fun y : X => s (y 1)) y :=
    ContDiffAt.comp (g := s) (f := fun y : X => y 1) y ((hs _ hy.1).contDiffAt (hIo.mem_nhds hy.1)) h1
  have hsin : ContDiffAt ℝ ∞ (fun y : X => Real.sin (y 2)) y := Real.contDiff_sin.contDiffAt.comp y h2
  have hr2 : y 1 ^ 2 ≠ 0 := pow_ne_zero 2 hr
  have hrs : y 1 ^ 2 * Real.sin (y 2) ^ 2 ≠ 0 := mul_ne_zero hr2 (pow_ne_zero 2 hy.2.ne')
  have k1 : ContDiffAt ℝ ∞ (fun y : X => (y 1 ^ 2)⁻¹) y := (h1.pow 2).inv hr2
  have k2 : ContDiffAt ℝ ∞ (fun y : X => (y 1 ^ 2 * Real.sin (y 2) ^ 2)⁻¹) y := ((h1.pow 2).mul (hsin.pow 2)).inv hrs
  have k0 : ContDiffAt ℝ ∞ (fun _ : X => (0:ℝ)) y := contDiffAt_const
  have k3 : ContDiffAt ℝ ∞ (fun _ : X => (-1:ℝ)) y := contDiffAt_const
  fin_cases a <;> fin_cases b <;> first | exact k0 | exact k3 | exact hv' | exact hs' | exact k1 | exact k2

lemma det_gS (x : X) (hr : x 1 ≠ 0) (hs : Real.sin (x 2) ≠ 0) :
    det4 (mat (gS v s) x) = -(s (x 1) + v (x 1) ^ 2) * ((x 1 ^ 2 * Real.sin (x 2))⁻¹) ^ 2 := by
  rw [gS_eq_gP, det_gP x hr hs]

lemma gS_norm (x : X) : ∑ a, ∑ b, gS v s a b x * pd a Tc x * pd b Tc x = -1 := by
  simp [Fin.sum_univ_four, pdT, gS, Matrix.cons_val]

lemma gS_mbg (hIo : IsOpen I) (hI0 : ∀ r ∈ I, 0 < r) (hv : ContDiffOn ℝ ∞ v I) (hs : ContDiffOn ℝ ∞ s I)
    (hp : ∀ r ∈ I, 0 < s r + v r ^ 2) : MBg (D6 I) (gS v s) Tc lam0 where
  bg :=
    { hU := isOpen_D6 hIo
      smooth := gS_smooth hIo hI0 hv hs
      symm := by intro a b x _; fin_cases a <;> fin_cases b <;> rfl
      det := by
        intro x hx
        rw [det_gS x (hI0 _ hx.1).ne' hx.2.ne']
        have h1 : 0 < x 1 ^ 2 * Real.sin (x 2) := mul_pos (pow_pos (hI0 _ hx.1) 2) hx.2
        have h2 : 0 < ((x 1 ^ 2 * Real.sin (x 2))⁻¹) ^ 2 := pow_pos (inv_pos.mpr h1) 2
        have h3 := mul_pos (hp _ hx.1) h2
        linarith }
  tau_smooth := (contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffOn
  lam_smooth := contDiffOn_const
  timelike := fun x _ => by rw [gS_norm x]; norm_num

/-- two derivatives of a smooth function on an open range -/
lemma two_derivs (hIo : IsOpen I) (hv : ContDiffOn ℝ ∞ v I) :
    (∀ r ∈ I, HasDerivAt v (deriv v r) r) ∧ ∀ r ∈ I, HasDerivAt (deriv v) (deriv (deriv v) r) r := by
  have hv1 : ContDiffOn ℝ ∞ (deriv v) I := ((contDiffOn_infty_iff_deriv_of_isOpen hIo).mp hv).2
  exact ⟨fun r hr => (((hv r hr).contDiffAt (hIo.mem_nhds hr)).differentiableAt (by simp)).hasDerivAt,
    fun r hr => (((hv1 r hr).contDiffAt (hIo.mem_nhds hr)).differentiableAt (by simp)).hasDerivAt⟩

lemma fam (hIo : IsOpen I) (hI0 : ∀ r ∈ I, 0 < r) (hv : ContDiffOn ℝ ∞ v I) (hs : ContDiffOn ℝ ∞ s I)
    (hp : ∀ r ∈ I, 0 < s r + v r ^ 2) :
    Fam I v (deriv v) (deriv (deriv v)) (fun r => s r + v r ^ 2) (deriv fun r => s r + v r ^ 2)
      (deriv (deriv fun r => s r + v r ^ 2)) := by
  have hq : ContDiffOn ℝ ∞ (fun r => s r + v r ^ 2) I := hs.add (hv.pow 2)
  exact ⟨hIo, hI0, hp, (two_derivs hIo hv).1, (two_derivs hIo hv).2, (two_derivs hIo hq).1, (two_derivs hIo hq).2⟩

end background

/-! ## J1 -/

/-- what the curvature says: s = f and s + v^2 = E^2 on an open range of radii (connected or not) solve the equations -/
lemma ein_zero {v s : ℝ → ℝ} {I : Set ℝ} {M Lam E : ℝ} (hIo : IsOpen I) (hI0 : ∀ r ∈ I, 0 < r)
    (hv : ContDiffOn ℝ ∞ v I) (hs : ContDiffOn ℝ ∞ s I) (hE : 0 < E)
    (h : ∀ r ∈ I, s r = fS M Lam r ∧ s r + v r ^ 2 = E ^ 2) :
    ∀ x ∈ D6 I, ∀ m n, EinG (gS v s) Lam m n x = 0 := by
  intro x hx m n
  have hp : ∀ r ∈ I, 0 < s r + v r ^ 2 := fun r hr => by rw [(h r hr).2]; positivity
  have H := fam hIo hI0 hv hs hp
  rw [gS_eq_gP, Ein_gP H Lam hx]
  have hr := hx.1
  have hr0 : x 1 ≠ 0 := (hI0 _ hr).ne'
  have hd := H.dv
  have hd1 := H.dv1
  have hE2 : E ^ 2 ≠ 0 := by positivity
  -- p is the constant E^2
  have p1 : ∀ r ∈ I, deriv (fun r => s r + v r ^ 2) r = 0 := fun r hr => by
    refine ((hasDerivAt_const r (E ^ 2)).congr_of_eventuallyEq ?_).deriv
    filter_upwards [hIo.mem_nhds hr] with t ht using (h t ht).2
  have p2 : deriv (deriv fun r => s r + v r ^ 2) (x 1) = 0 := by
    refine ((hasDerivAt_const (x 1) (0:ℝ)).congr_of_eventuallyEq ?_).deriv
    filter_upwards [hIo.mem_nhds hr] with t ht using p1 t ht
  have p0 := (h _ hr).2
  have p1' := p1 _ hr
  -- v^2 = w + E^2 - 1 and its two derivatives
  have hv2 : ∀ r ∈ I, v r ^ 2 = wS M Lam r + (E ^ 2 - 1) := fun r hr => by
    have a := h r hr
    rw [a.1, fS_eq] at a
    linarith [a.2]
  have h2 : ∀ r ∈ I, 2 * (v r * deriv v r) = w1S M Lam r := fun r hr => by
    have a : HasDerivAt (fun t => v t ^ 2) (2 * (v r * deriv v r)) r := by
      refine ((hd r hr).pow 2).congr_deriv ?_; push_cast; ring
    have b := (w_hasDeriv (M := M) (Lam := Lam) (hI0 _ hr).ne').add_const (E ^ 2 - 1)
    refine a.unique (b.congr_of_eventuallyEq ?_)
    filter_upwards [hIo.mem_nhds hr] with t ht using hv2 t ht
  have h3 : 2 * (deriv v (x 1) ^ 2 + v (x 1) * deriv (deriv v) (x 1)) = w2S M Lam (x 1) := by
    have a : HasDerivAt (fun t => 2 * (v t * deriv v t))
        (2 * (deriv v (x 1) ^ 2 + v (x 1) * deriv (deriv v) (x 1))) (x 1) := by
      refine (((hd _ hr).mul (hd1 _ hr)).const_mul 2).congr_deriv ?_; ring
    have b := w1_hasDeriv (M := M) (Lam := Lam) hr0
    refine a.unique (b.congr_of_eventuallyEq ?_)
    filter_upwards [hIo.mem_nhds hr] with t ht using h2 t ht
  have e1 := hv2 _ hr
  have e2 := h2 _ hr
  have k0 := hw0 (M := M) (Lam := Lam) hr0
  have k2 := hw2 (M := M) (Lam := Lam) hr0
  have z1 : Lam * x 1 ^ 2 + E ^ 2 - 2 * x 1 * v (x 1) * deriv v (x 1) - v (x 1) ^ 2 - 1 = 0 := by
    linear_combination k0 - e1 - x 1 * e2
  have z2 : Lam * x 1 - x 1 * v (x 1) * deriv (deriv v) (x 1) - x 1 * deriv v (x 1) ^ 2 - 2 * v (x 1) * deriv v (x 1) = 0 := by
    linear_combination -(k2 / 2) - x 1 / 2 * h3 - e2
  fin_cases m <;> fin_cases n <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, ET, Matrix.cons_val, p0, p1', p2]
  · linear_combination (-(E ^ 2)⁻¹ * (x 1 ^ 2)⁻¹ * (E ^ 2 - v (x 1) ^ 2)) * z1
  · linear_combination ((E ^ 2)⁻¹ * (x 1 ^ 2)⁻¹ * v (x 1)) * z1
  · linear_combination ((E ^ 2)⁻¹ * (x 1 ^ 2)⁻¹ * v (x 1)) * z1
  · linear_combination ((E ^ 2)⁻¹ * (x 1 ^ 2)⁻¹) * z1
  · linear_combination (((E ^ 2) ^ 2)⁻¹ * x 1 * (E ^ 2) ^ 2) * z2
  · linear_combination (Real.sin (x 2) ^ 2 * ((E ^ 2) ^ 2)⁻¹ * x 1 * (E ^ 2) ^ 2) * z2

/-- **J1.** the metric is free and comes out as Schwarzschild-de Sitter; one constant of the clock is left. -/
theorem metricForced : MetricForced := by
  intro Lam mu gam K hK W F dF0 hWF I v s hIo hIc hIp hv hs hp
  have hI0 : ∀ r ∈ I, 0 < r := fun r hr => hIp hr
  have H := fam hIo hI0 hv hs hp
  rw [unit_clock_iff hK hWF (gS_mbg hIo hI0 hv hs hp) (fun x _ => gS_norm x)]
  constructor
  · intro h
    -- the two equations at each radius: Y = 0 and p' = 0
    have key : ∀ r ∈ I, Lam * r ^ 2 + (s r + v r ^ 2) - 2 * r * v r * deriv v r - v r ^ 2 - 1 = 0 ∧
        deriv (fun r => s r + v r ^ 2) r = 0 := by
      intro r hr
      have hx : (![0, r, Real.pi / 2, 0] : X) ∈ D6 I := by
        refine ⟨by simpa using hr, ?_⟩
        simp [Matrix.cons_val]
      have hr0 := (hI0 _ hr).ne'
      have hp0 := (hp _ hr).ne'
      have h11 := h _ hx 1 1
      have h00 := h _ hx 0 0
      have h01 := h _ hx 0 1
      rw [gS_eq_gP, Ein_gP H Lam hx] at h11 h00 h01
      simp only [ET, Matrix.cons_val] at h11 h00 h01
      set p := s r + v r ^ 2 with hpdef
      set d := deriv (fun r => s r + v r ^ 2) r
      have c : p⁻¹ * (r ^ 2)⁻¹ ≠ 0 := mul_ne_zero (inv_ne_zero hp0) (inv_ne_zero (pow_ne_zero 2 hr0))
      have y1 : Lam * r ^ 2 + p - 2 * r * v r * deriv v r - v r ^ 2 - 1 = 0 := by
        refine (mul_eq_zero.mp ?_).resolve_left c
        linear_combination h11
      have y2 : p * (d * r) = 0 := by
        have q : p⁻¹ * (r ^ 2)⁻¹ * (p * (Lam * r ^ 2 + p - 2 * r * v r * deriv v r - v r ^ 2 - 1 + d * r)) = 0 := by
          linear_combination -h00 + v r * h01
        have q' := (mul_eq_zero.mp q).resolve_left c
        rw [y1] at q'
        linear_combination q'
      exact ⟨y1, (mul_eq_zero.mp ((mul_eq_zero.mp y2).resolve_left hp0)).resolve_right hr0⟩
    rcases I.eq_empty_or_nonempty with he | ⟨r0, hr0⟩
    · exact ⟨1, 0, one_pos, fun r hr => by simp [he] at hr⟩
    · have hpc : ∀ r ∈ I, s r + v r ^ 2 = s r0 + v r0 ^ 2 := fun r hr =>
        hIo.is_const_of_deriv_eq_zero hIc (fun t ht => (H.dp t ht).differentiableAt.differentiableWithinAt)
          (fun t ht => (key t ht).2) hr hr0
      have hE : 0 < s r0 + v r0 ^ 2 := hp r0 hr0
      set P0 := s r0 + v r0 ^ 2
      have hder : ∀ r ∈ I, HasDerivAt (fun r => r * v r ^ 2 - Lam * r ^ 3 / 3 - (P0 - 1) * r) 0 r := by
        intro r hr
        have h1 := (((hasDerivAt_id r).mul ((H.dv r hr).pow 2)).sub
          ((((hasDerivAt_id r).pow 3).const_mul Lam).div_const 3)).sub ((hasDerivAt_id r).const_mul (P0 - 1))
        refine h1.congr_deriv ?_
        have ep : (v ^ 2) r = v r ^ 2 := rfl
        have k := (key r hr).1
        rw [hpc r hr] at k
        rw [ep]
        try simp only [id]
        push_cast
        linear_combination -k
      have hc : ∀ r ∈ I, r * v r ^ 2 - Lam * r ^ 3 / 3 - (P0 - 1) * r =
          r0 * v r0 ^ 2 - Lam * r0 ^ 3 / 3 - (P0 - 1) * r0 := fun r hr =>
        hIo.is_const_of_deriv_eq_zero hIc (fun t ht => (hder t ht).differentiableAt.differentiableWithinAt)
          (fun t ht => (hder t ht).deriv) hr hr0
      refine ⟨Real.sqrt P0, (r0 * v r0 ^ 2 - Lam * r0 ^ 3 / 3 - (P0 - 1) * r0) / 2, Real.sqrt_pos.mpr hE, fun r hr => ?_⟩
      have hr' := (hI0 _ hr).ne'
      refine ⟨?_, by rw [Real.sq_sqrt hE.le]; exact hpc r hr⟩
      rw [← hc r hr]
      have e := hpc r hr
      unfold fS
      field_simp
      linear_combination 3 * e
  · rintro ⟨E, M, hE, h⟩
    exact ein_zero hIo hI0 hv hs hE h

/-- a cross-check: OPR2's converse on flat slices is the case s = 1 - v^2 of J1. -/
theorem flowForced_again : OPR2.FlowForced := by
  intro Lam mu gam K hK W F dF0 hWF I v hIo hIc hIp hv
  have hs : ContDiffOn ℝ ∞ (fun r => 1 - v r ^ 2) I := contDiffOn_const.sub (hv.pow 2)
  rw [← rowInside v]
  rw [metricForced Lam mu gam K hK W F dF0 hWF I v _ hIo hIc hIp hv hs (fun r _ => by simp)]
  constructor
  · rintro ⟨E, M, -, h⟩
    refine ⟨M, fun r hr => ?_⟩
    have a := (h r hr).1
    unfold fS at a
    linarith
  · rintro ⟨M, h⟩
    refine ⟨1, M, one_pos, fun r hr => ⟨?_, by ring⟩⟩
    show 1 - v r ^ 2 = fS M Lam r
    rw [h r hr]; unfold fS; ring

/-! ## J2: it is the hole, whatever the clock's constant -/

section hole
variable {M Lam E σ : ℝ}

/-- the slope of the clock that reads E T + h(r) on the row's own hole -/
def hS (M Lam E σ : ℝ) (v : ℝ → ℝ) (r : ℝ) : ℝ := σ * (E ^ 2 - 1) / (σ * v r + E * Real.sqrt (wS M Lam r))

lemma hS_den {v : ℝ → ℝ} {r : ℝ} (hE : 0 < E) (hf : fS M Lam r < 1) (hv : 0 ≤ σ * v r) :
    0 < wS M Lam r ∧ 0 < σ * v r + E * Real.sqrt (wS M Lam r) := by
  have hw : 0 < wS M Lam r := by rw [fS_eq] at hf; linarith
  exact ⟨hw, add_pos_of_nonneg_of_pos hv (mul_pos hE (Real.sqrt_pos.mpr hw))⟩

/-- the two equations that the slope has to solve: unit rate, and the new flow -/
lemma hS_eqs {v : ℝ → ℝ} {r : ℝ} (hE : 0 < E) (hσ : σ ^ 2 = 1) (hf : fS M Lam r < 1) (hv : 0 ≤ σ * v r)
    (h2 : fS M Lam r + v r ^ 2 = E ^ 2) :
    -E ^ 2 + 2 * E * vS σ M Lam r * hS M Lam E σ v r + (1 - vS σ M Lam r ^ 2) * hS M Lam E σ v r ^ 2 = -1 ∧
      E * vS σ M Lam r + (1 - vS σ M Lam r ^ 2) * hS M Lam E σ v r = v r := by
  obtain ⟨hw, hd⟩ := hS_den hE hf hv
  have q1 : Real.sqrt (wS M Lam r) ^ 2 = wS M Lam r := Real.sq_sqrt hw.le
  have q2 : v r ^ 2 = E ^ 2 - 1 + Real.sqrt (wS M Lam r) ^ 2 := by rw [q1]; rw [fS_eq] at h2; linarith
  have e1 : hS M Lam E σ v r * (σ * v r + E * Real.sqrt (wS M Lam r)) = σ * (E ^ 2 - 1) := by
    unfold hS; exact div_mul_cancel₀ _ hd.ne'
  unfold vS
  set V := Real.sqrt (wS M Lam r)
  set h := hS M Lam E σ v r
  set D := σ * v r + E * V with hD
  constructor
  · have z : D ^ 2 * (-E ^ 2 + 2 * E * (σ * V) * h + (1 - (σ * V) ^ 2) * h ^ 2 + 1) = 0 := by
      rw [hD] at e1 ⊢
      linear_combination (2 * E * σ * V * (σ * v r + E * V) + (1 - σ ^ 2 * V ^ 2) * (h * (σ * v r + E * V) +
        σ * (E ^ 2 - 1))) * e1 - (E ^ 2 - 1) * q2 + (E ^ 2 - 1) * (-(v r) ^ 2 + 2 * σ * v r * E * V +
          2 * E ^ 2 * V ^ 2 + (E ^ 2 - 1) - V ^ 2 * (E ^ 2 - 1) * (σ ^ 2 + 1)) * hσ
    linarith [(mul_eq_zero.mp z).resolve_left (pow_ne_zero 2 hd.ne')]
  · have z : D * (E * (σ * V) + (1 - (σ * V) ^ 2) * h - v r) = 0 := by
      rw [hD] at e1 ⊢
      linear_combination (1 - σ ^ 2 * V ^ 2) * e1 - σ * q2 + (E * V * v r - σ * V ^ 2 * (E ^ 2 - 1)) * hσ
    linarith [(mul_eq_zero.mp z).resolve_left hd.ne']

lemma hS_smooth {v : ℝ → ℝ} {I : Set ℝ} (hIo : IsOpen I) (hI0 : ∀ r ∈ I, 0 < r) (hE : 0 < E)
    (hv : ContDiffOn ℝ ∞ v I) (h : ∀ r ∈ I, fS M Lam r < 1 ∧ 0 ≤ σ * v r) : ContDiffOn ℝ ∞ (hS M Lam E σ v) I := by
  intro r hr
  refine ContDiffAt.contDiffWithinAt ?_
  have hr0 : r ≠ 0 := (hI0 r hr).ne'
  obtain ⟨hw, hd⟩ := hS_den hE (h r hr).1 (h r hr).2
  have hwc : ContDiffAt ℝ ∞ (wS M Lam) r := by unfold wS; fun_prop (disch := assumption)
  have hvc : ContDiffAt ℝ ∞ v r := (hv r hr).contDiffAt (hIo.mem_nhds hr)
  unfold hS
  exact contDiffAt_const.div ((contDiffAt_const.mul hvc).add (contDiffAt_const.mul (hwc.sqrt hw.ne'))) hd.ne'

/-- a smooth function on an open interval has a smooth primitive -/
lemma primitive {q : ℝ → ℝ} {I : Set ℝ} (hIo : IsOpen I) (hIc : IsPreconnected I) (hq : ContDiffOn ℝ ∞ q I) :
    ∃ h : ℝ → ℝ, ContDiffOn ℝ ∞ h I ∧ ∀ r ∈ I, HasDerivAt h (q r) r := by
  rcases I.eq_empty_or_nonempty with he | ⟨r0, hr0⟩
  · exact ⟨fun _ => 0, contDiffOn_const, fun r hr => by simp [he] at hr⟩
  · have hc := hq.continuousOn
    have hd : ∀ r ∈ I, HasDerivAt (fun r => ∫ t in r0..r, q t) (q r) r := fun r hr => by
      have hsub : Set.uIcc r0 r ⊆ I := hIc.ordConnected.uIcc_subset hr0 hr
      exact intervalIntegral.integral_hasDerivAt_right ((hc.mono hsub).intervalIntegrable)
        (hc.stronglyMeasurableAtFilter hIo r hr) (hc.continuousAt (hIo.mem_nhds hr))
    refine ⟨_, ?_, hd⟩
    rw [contDiffOn_infty_iff_deriv_of_isOpen hIo]
    exact ⟨fun r hr => (hd r hr).differentiableAt.differentiableWithinAt, hq.congr fun r hr => (hd r hr).deriv⟩

/-- the derivatives of the change of clock -/
lemma pd_otherClock {h : ℝ → ℝ} {h1 : ℝ} {x : X} (hh : HasDerivAt h h1 (x 1)) (a c : Fin 4) :
    pd c (fun y => otherClock E h y a) x =
      (![![E, h1, 0, 0], ![0, 1, 0, 0], ![0, 0, 1, 0], ![0, 0, 0, 1]] : Fin 4 → Fin 4 → ℝ) a c := by
  refine pd_of_hasDerivAt ?_
  fin_cases a
  · show HasDerivAt (fun t => E * Function.update x c t 0 + h (Function.update x c t 1)) _ (x c)
    fin_cases c
    · simpa using ((hasDerivAt_id (x 0)).const_mul E).add_const (h (x 1))
    · simpa using hh.const_add (E * x 0)
    · simpa using hasDerivAt_const (x 2) (E * x 0 + h (x 1))
    · simpa using hasDerivAt_const (x 3) (E * x 0 + h (x 1))
  · show HasDerivAt (fun t => Function.update x c t 1) _ (x c)
    fin_cases c
    · simpa using hasDerivAt_const (x 0) (x 1)
    · simpa using hasDerivAt_id' (x 1)
    · simpa using hasDerivAt_const (x 2) (x 1)
    · simpa using hasDerivAt_const (x 3) (x 1)
  · show HasDerivAt (fun t => Function.update x c t 2) _ (x c)
    fin_cases c
    · simpa using hasDerivAt_const (x 0) (x 2)
    · simpa using hasDerivAt_const (x 1) (x 2)
    · simpa using hasDerivAt_id' (x 2)
    · simpa using hasDerivAt_const (x 3) (x 2)
  · show HasDerivAt (fun t => Function.update x c t 3) _ (x c)
    fin_cases c
    · simpa using hasDerivAt_const (x 0) (x 3)
    · simpa using hasDerivAt_const (x 1) (x 3)
    · simpa using hasDerivAt_const (x 2) (x 3)
    · simpa using hasDerivAt_id' (x 3)

end hole

/-- **J2.** -/
theorem sameHole : SameHole := by
  intro M Lam E I v s hE hIo hIc hIp hv h
  have hI0 : ∀ r ∈ I, 0 < r := fun r hr => hIp hr
  constructor
  · intro x hx hf u
    have hr0 := (hI0 _ hx.1).ne'
    obtain ⟨hs, hp⟩ := h _ hx.1
    have hE2 : E ^ 2 ≠ 0 := by positivity
    have hp0 : s (x 1) + v (x 1) ^ 2 ≠ 0 := by rw [hp]; exact hE2
    have L := low_gP (v := v) (v1 := v) (v2 := v) (p := fun r => s r + v r ^ 2) (p1 := v) (p2 := v) x hr0 hx.2.ne' hp0
    rw [gS_eq_gP]
    simp only [L, Fin.sum_univ_four, gT, Matrix.cons_val, hp]
    have key : v (x 1) ^ 2 + fS M Lam (x 1) - E ^ 2 = 0 := by rw [← hs]; linarith
    have he : (E ^ 2)⁻¹ * E ^ 2 - 1 = 0 := by rw [inv_mul_cancel₀ hE2]; ring
    have hφ : fS M Lam (x 1) * (fS M Lam (x 1))⁻¹ - 1 = 0 := by rw [mul_inv_cancel₀ hf]; ring
    have r1 : ((u 0 - v (x 1) / fS M Lam (x 1) * u 1) / E) ^ 2 =
        (E ^ 2)⁻¹ * (u 0 - v (x 1) * (fS M Lam (x 1))⁻¹ * u 1) ^ 2 := by
      rw [div_pow]; simp only [div_eq_mul_inv]; ring
    rw [r1, div_eq_mul_inv (u 1 ^ 2)]
    set F := fS M Lam (x 1)
    set φ := F⁻¹
    set e := (E ^ 2)⁻¹
    set V := v (x 1)
    linear_combination (u 0 ^ 2 * e + u 1 ^ 2 * φ * e) * key + (u 0 ^ 2 + u 1 ^ 2 * φ) * he +
      (-(2 * e * V * u 0 * u 1) + u 1 ^ 2 * (-e + φ * e * V ^ 2)) * hφ
  · intro σ hσ hb
    obtain ⟨k, hk, hkd⟩ := primitive hIo hIc (hS_smooth (M := M) (Lam := Lam) (E := E) (σ := σ) hIo hI0 hE hv hb)
    refine ⟨k, hk, fun x hx a b => ?_⟩
    have hr0 := (hI0 _ hx.1).ne'
    obtain ⟨hs, hp⟩ := h _ hx.1
    rw [hs] at hp
    obtain ⟨q1, q2⟩ := hS_eqs hE hσ (hb _ hx.1).1 (hb _ hx.1).2 hp
    have hw := (hS_den hE (hb _ hx.1).1 (hb _ hx.1).2).1
    have q3 : s (x 1) = 1 - vS σ M Lam (x 1) ^ 2 := by
      rw [hs, fS_eq]; unfold vS; rw [mul_pow, hσ, Real.sq_sqrt hw.le]; ring
    simp only [pd_otherClock (hkd _ hx.1)]
    set V := vS σ M Lam (x 1)
    set H := hS M Lam E σ v (x 1)
    have g0 : ∀ c d, giS σ M Lam c d x = gicf (vS σ M Lam) (vS σ M Lam) (vS σ M Lam) (x 1) (x 2) c d := fun c d => rfl
    simp only [g0]
    fin_cases a <;> fin_cases b <;>
      simp [Fin.sum_univ_four, gS, otherClock, gicf, Matrix.cons_val]
    · linear_combination -q1
    · linear_combination -q2
    · linear_combination -q2
    · linear_combination q3

/-! ## J3: the clock's constant is free -/

section free
variable {M Lam E : ℝ} {I : Set ℝ}

lemma fS_smooth (hI0 : ∀ r ∈ I, 0 < r) : ContDiffOn ℝ ∞ (fS M Lam) I := by
  intro r hr
  have hr0 : r ≠ 0 := (hI0 r hr).ne'
  refine ContDiffAt.contDiffWithinAt ?_
  unfold fS; fun_prop (disch := assumption)

lemma vE_smooth (hIo : IsOpen I) (h : ∀ r ∈ I, 0 < r ∧ fS M Lam r < E ^ 2) :
    ContDiffOn ℝ ∞ (fun r => Real.sqrt (E ^ 2 - fS M Lam r)) I := by
  intro r hr
  have hf := (fS_smooth (M := M) (Lam := Lam) (fun r hr => (h r hr).1) r hr).contDiffAt (hIo.mem_nhds hr)
  exact (ContDiffAt.sqrt (contDiffAt_const.sub hf) (by linarith [(h r hr).2])).contDiffWithinAt

lemma vE_sq {r : ℝ} (h : fS M Lam r < E ^ 2) : fS M Lam r + Real.sqrt (E ^ 2 - fS M Lam r) ^ 2 = E ^ 2 := by
  rw [Real.sq_sqrt (by linarith)]; ring

lemma gE_mbg (hE : 0 < E) (hIo : IsOpen I) (h : ∀ r ∈ I, 0 < r ∧ fS M Lam r < E ^ 2) :
    MBg (D6 I) (gE E M Lam) Tc lam0 :=
  gS_mbg hIo (fun r hr => (h r hr).1) (vE_smooth hIo h) (fS_smooth fun r hr => (h r hr).1)
    (fun r hr => by rw [vE_sq (h r hr).2]; positivity)

end free

/-- **J3.** -/
theorem clockFree : ClockFree := by
  intro Lam mu gam K M E hE W F dF0 hWF I hIo h
  have hI0 : ∀ r ∈ I, 0 < r := fun r hr => (h r hr).1
  have hbg := gE_mbg hE hIo h
  have h1 : ∀ x ∈ D6 I, ∑ a, ∑ b, gE E M Lam a b x * pd a Tc x * pd b Tc x = -1 := fun x _ => gS_norm x
  refine ⟨hbg, unit_clock_stationary hWF hbg h1 (ein_zero hIo hI0 (vE_smooth hIo h) (fS_smooth hI0) hE
    fun r hr => ⟨rfl, vE_sq (h r hr).2⟩), fun x hx => ⟨unit_Qc h1 hx, fun m => unit_A hbg h1 hx m,
      fun m => unit_clockCur h1 mu K hx m, fun a b => ?_, ?_⟩⟩
  · exact pd0 (fun r θ => gE E M Lam a b ![0, r, θ, 0]) x
  · have hQ := unit_Q (Gf := gE E M Lam) (tau := Tc) (lam := lam0) (U := D6 I) h1 hx
    unfold Jet.nl
    rw [hQ]
    simp [bj, cj, pdT]

/-! ## the altered statements are false -/

lemma wf0 : WF (fun _ => 0) (fun _ => 0) 0 :=
  ⟨rfl, hasDerivAt_const _ _, Filter.Eventually.of_forall fun _ => continuousAt_const, rfl, hasDerivAt_const _ _,
    Filter.Eventually.of_forall fun _ => continuousAt_const⟩

/-- **T1 is false**: the clock is not forced onto Painleve-Gullstrand time. -/
theorem clockForced_false : ¬ ClockForced := by
  intro H
  have h : ∀ r ∈ Set.Ioi (0:ℝ), 0 < r ∧ fS 1 0 r < (2:ℝ) ^ 2 := fun r hr => by
    refine ⟨hr, ?_⟩
    have : 0 < 2 * 1 / r := div_pos (by norm_num) hr
    unfold fS; linarith
  have hst := (clockFree 0 0 0 1 1 2 (by norm_num) _ _ 0 wf0 _ isOpen_Ioi h).2.1
  obtain ⟨M, hM⟩ := H 0 0 0 1 one_ne_zero _ _ 0 wf0 (Set.Ioi 0) _ _ isOpen_Ioi isPreconnected_Ioi subset_rfl
    (vE_smooth isOpen_Ioi h) (fS_smooth fun r hr => hr) (fun r hr => by rw [vE_sq (h r hr).2]; norm_num) hst
  have a := (hM 1 (by norm_num)).2
  rw [vE_sq (h 1 (by norm_num)).2] at a
  norm_num at a

/-- **T2 is false**: the action's own cosmological constant is the only one that works. -/
theorem otherLambda_false : ¬ OtherLambda := by
  intro H
  have h : ∀ r ∈ Set.Ioi (0:ℝ), 0 < r ∧ fS 0 1 r < (1:ℝ) ^ 2 := fun r hr => by
    refine ⟨hr, ?_⟩
    have : 0 < r ^ 2 := pow_pos hr 2
    unfold fS; norm_num; linarith
  have hst := H 0 1 0 0 1 0 1 one_ne_zero one_pos one_ne_zero _ _ 0 wf0 _ isOpen_Ioi h
  obtain ⟨E, M, -, hM⟩ := (metricForced 0 0 0 1 one_ne_zero _ _ 0 wf0 (Set.Ioi 0) _ _ isOpen_Ioi isPreconnected_Ioi
    subset_rfl (vE_smooth isOpen_Ioi h) (fS_smooth fun r hr => hr)
    (fun r hr => by rw [vE_sq (h r hr).2]; norm_num)).mp hst
  have a := (hM 1 (by norm_num)).1
  have b := (hM 2 (by norm_num)).1
  unfold fS at a b
  norm_num at a b
  linarith

end DRV1.A26
end
