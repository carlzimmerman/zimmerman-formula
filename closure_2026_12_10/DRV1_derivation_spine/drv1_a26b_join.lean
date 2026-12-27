import drv1_a26b_geometry
import drv1_a26_join

/-!
# DRV1 A26, second join: J4 to J7 of `drv1_a26b_statement.lean` proved, T3 proved false

With the area radius free as well, a static clock of unit rate, P = 0 and no multiplier, action (A) allows
Schwarzschild-de Sitter and, for Lam > 0 only, a space whose area radius is 1/sqrt(Lam) everywhere.
Information only; adopts nothing; moves no gate word.
-/

noncomputable section
namespace DRV1.A26
open BHS1.A5 BHS1.A6 HIL1 FEQ1 OPR2
open scoped ContDiff

section background
variable {v s R : ℝ → ℝ} {I : Set ℝ}

lemma gR_smooth (hIo : IsOpen I) (hR0 : ∀ y ∈ I, 0 < R y) (hv : ContDiffOn ℝ ∞ v I) (hs : ContDiffOn ℝ ∞ s I)
    (hR : ContDiffOn ℝ ∞ R I) (a b : Fin 4) : ContDiffOn ℝ ∞ (gR v s R a b) (D6 I) := by
  intro y hy
  refine ContDiffAt.contDiffWithinAt ?_
  have h1 : ContDiffAt ℝ ∞ (fun y : X => y 1) y := (contDiff_apply ℝ ℝ (1 : Fin 4)).contDiffAt
  have h2 : ContDiffAt ℝ ∞ (fun y : X => y 2) y := (contDiff_apply ℝ ℝ (2 : Fin 4)).contDiffAt
  have hc : ∀ {f : ℝ → ℝ}, ContDiffOn ℝ ∞ f I → ContDiffAt ℝ ∞ (fun y : X => f (y 1)) y := fun {f} hf =>
    ContDiffAt.comp (g := f) (f := fun y : X => y 1) y ((hf _ hy.1).contDiffAt (hIo.mem_nhds hy.1)) h1
  have hsin : ContDiffAt ℝ ∞ (fun y : X => Real.sin (y 2)) y := Real.contDiff_sin.contDiffAt.comp y h2
  have hr2 : R (y 1) ^ 2 ≠ 0 := pow_ne_zero 2 (hR0 _ hy.1).ne'
  have hrs : R (y 1) ^ 2 * Real.sin (y 2) ^ 2 ≠ 0 := mul_ne_zero hr2 (pow_ne_zero 2 hy.2.ne')
  have k1 : ContDiffAt ℝ ∞ (fun y : X => (R (y 1) ^ 2)⁻¹) y := ((hc hR).pow 2).inv hr2
  have k2 : ContDiffAt ℝ ∞ (fun y : X => (R (y 1) ^ 2 * Real.sin (y 2) ^ 2)⁻¹) y :=
    (((hc hR).pow 2).mul (hsin.pow 2)).inv hrs
  have k0 : ContDiffAt ℝ ∞ (fun _ : X => (0:ℝ)) y := contDiffAt_const
  have k3 : ContDiffAt ℝ ∞ (fun _ : X => (-1:ℝ)) y := contDiffAt_const
  fin_cases a <;> fin_cases b <;> first | exact k0 | exact k3 | exact hc hv | exact hc hs | exact k1 | exact k2

lemma gR_norm (x : X) : ∑ a, ∑ b, gR v s R a b x * pd a Tc x * pd b Tc x = -1 := by
  simp [Fin.sum_univ_four, pdT, gR, Matrix.cons_val]

lemma gR_mbg (hIo : IsOpen I) (hv : ContDiffOn ℝ ∞ v I) (hs : ContDiffOn ℝ ∞ s I) (hR : ContDiffOn ℝ ∞ R I)
    (hp : ∀ y ∈ I, 0 < R y ∧ 0 < s y + v y ^ 2) : MBg (D6 I) (gR v s R) Tc lam0 where
  bg :=
    { hU := isOpen_D6 hIo
      smooth := gR_smooth hIo (fun y hy => (hp y hy).1) hv hs hR
      symm := by intro a b x _; fin_cases a <;> fin_cases b <;> rfl
      det := by
        intro x hx
        rw [gR_eq_gQ, det_gQ x (hp _ hx.1).1.ne' hx.2.ne']
        have h1 : 0 < R (x 1) ^ 2 * Real.sin (x 2) := mul_pos (pow_pos (hp _ hx.1).1 2) hx.2
        have h2 : 0 < ((R (x 1) ^ 2 * Real.sin (x 2))⁻¹) ^ 2 := pow_pos (inv_pos.mpr h1) 2
        have h3 := mul_pos (hp _ hx.1).2 h2
        linarith }
  tau_smooth := (contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffOn
  lam_smooth := contDiffOn_const
  timelike := fun x _ => by rw [gR_norm x]; norm_num

lemma famR (hIo : IsOpen I) (hv : ContDiffOn ℝ ∞ v I) (hs : ContDiffOn ℝ ∞ s I) (hR : ContDiffOn ℝ ∞ R I)
    (hp : ∀ y ∈ I, 0 < R y ∧ 0 < s y + v y ^ 2) :
    FamR I v (deriv v) (deriv (deriv v)) (fun y => s y + v y ^ 2) (deriv fun y => s y + v y ^ 2)
      (deriv (deriv fun y => s y + v y ^ 2)) R (deriv R) (deriv (deriv R)) := by
  have hq : ContDiffOn ℝ ∞ (fun y => s y + v y ^ 2) I := hs.add (hv.pow 2)
  exact ⟨hIo, fun y hy => (hp y hy).1, fun y hy => (hp y hy).2, (two_derivs hIo hv).1, (two_derivs hIo hv).2,
    (two_derivs hIo hq).1, (two_derivs hIo hq).2, (two_derivs hIo hR).1, (two_derivs hIo hR).2⟩

end background

/-- **J4.** the radius is free, and only Schwarzschild-de Sitter and a constant radius are left. -/
theorem radiusFree : RadiusFree := by
  intro Lam mu gam K hK W F dF0 hWF I v s R hIo hIc hIn hv hs hR hp hst
  have H := famR hIo hv hs hR hp
  rw [unit_clock_iff hK hWF (gR_mbg hIo hv hs hR hp) (fun x _ => gR_norm x)] at hst
  set P : ℝ → ℝ := fun y => s y + v y ^ 2 with hPdef
  -- the two equations at each y
  have key : ∀ y ∈ I, Lam * R y ^ 2 + P y * deriv R y ^ 2 - 2 * R y * deriv R y * v y * deriv v y -
      2 * R y * deriv (deriv R) y * v y ^ 2 - deriv R y ^ 2 * v y ^ 2 - 1 = 0 ∧
        2 * P y * deriv (deriv R) y + deriv P y * deriv R y = 0 := by
    intro y hy
    have hx : (![0, y, Real.pi / 2, 0] : X) ∈ D6 I := by
      refine ⟨by simpa using hy, ?_⟩
      simp [Matrix.cons_val]
    have hR0 := (hp _ hy).1.ne'
    have hp0 : P y ≠ 0 := (hp _ hy).2.ne'
    have h11 := hst _ hx 1 1
    have h00 := hst _ hx 0 0
    have h01 := hst _ hx 0 1
    rw [gR_eq_gQ, Ein_gQ H Lam hx] at h11 h00 h01
    simp only [tabE, Matrix.cons_val] at h11 h00 h01
    have c : (P y)⁻¹ * (R y ^ 2)⁻¹ ≠ 0 := mul_ne_zero (inv_ne_zero hp0) (inv_ne_zero (pow_ne_zero 2 hR0))
    have y1 : Lam * R y ^ 2 + P y * deriv R y ^ 2 - 2 * R y * deriv R y * v y * deriv v y -
        2 * R y * deriv (deriv R) y * v y ^ 2 - deriv R y ^ 2 * v y ^ 2 - 1 = 0 := by
      refine (mul_eq_zero.mp ?_).resolve_left c
      linear_combination h11
    have y2 : P y * (R y * (2 * P y * deriv (deriv R) y + deriv P y * deriv R y)) = 0 := by
      have q : (P y)⁻¹ * (R y ^ 2)⁻¹ * (P y * (Lam * R y ^ 2 + P y * deriv R y ^ 2 - 2 * R y * deriv R y * v y * deriv v y -
          2 * R y * deriv (deriv R) y * v y ^ 2 - deriv R y ^ 2 * v y ^ 2 - 1 +
            R y * (2 * P y * deriv (deriv R) y + deriv P y * deriv R y))) = 0 := by
        linear_combination -h00 + v y * h01
      have q' := (mul_eq_zero.mp q).resolve_left c
      rw [y1] at q'
      linear_combination q'
    exact ⟨y1, (mul_eq_zero.mp ((mul_eq_zero.mp y2).resolve_left hp0)).resolve_left hR0⟩
  -- R'^2 p is one constant
  have hPd : ∀ y ∈ I, HasDerivAt (fun y => deriv R y ^ 2 * P y) 0 y := fun y hy => by
    refine (((H.dq1 y hy).pow 2).mul (H.dp y hy)).congr_deriv ?_
    have ep : ((deriv R) ^ 2) y = deriv R y ^ 2 := rfl
    rw [ep]
    push_cast
    linear_combination deriv R y * (key y hy).2
  obtain ⟨y0, hy0⟩ := hIn
  have hPc : ∀ y ∈ I, deriv R y ^ 2 * P y = deriv R y0 ^ 2 * P y0 := fun y hy =>
    hIo.is_const_of_deriv_eq_zero hIc (fun t ht => (hPd t ht).differentiableAt.differentiableWithinAt)
      (fun t ht => (hPd t ht).deriv) hy hy0
  set P0 := deriv R y0 ^ 2 * P y0 with hP0
  have hP0n : 0 ≤ P0 := mul_nonneg (sq_nonneg _) (hp y0 hy0).2.le
  rcases hP0n.eq_or_lt with h0 | hpos
  · -- constant radius
    right
    have hR1 : ∀ y ∈ I, deriv R y = 0 := fun y hy => by
      have e := hPc y hy
      rw [← h0] at e
      exact pow_eq_zero_iff (two_ne_zero) |>.mp ((mul_eq_zero.mp e).resolve_right (hp y hy).2.ne')
    have hL : ∀ y ∈ I, Lam * R y ^ 2 = 1 := fun y hy => by
      obtain ⟨k1, k2⟩ := key y hy
      have hR2 : deriv (deriv R) y = 0 := by
        rw [hR1 y hy] at k2
        have := (hp y hy).2.ne'
        have k3 : P y * deriv (deriv R) y = 0 := by linear_combination k2 / 2
        exact (mul_eq_zero.mp k3).resolve_left this
      rw [hR1 y hy, hR2] at k1
      linear_combination k1
    have hLpos : 0 < Lam := by
      have a := hL y0 hy0
      have b : 0 < R y0 ^ 2 := pow_pos (hp y0 hy0).1 2
      by_contra hn
      have := mul_nonpos_of_nonpos_of_nonneg (not_lt.mp hn) b.le
      linarith
    refine ⟨hLpos, fun y hy => ?_⟩
    have hy' := (hp y hy).1
    have e : Lam = ((R y)⁻¹) ^ 2 := by
      have a := hL y hy
      have b := hy'.ne'
      field_simp
      linear_combination a
    rw [e, Real.sqrt_sq (inv_nonneg.mpr hy'.le), inv_inv]
  · -- the radius changes everywhere
    left
    have hR1 : ∀ y ∈ I, deriv R y ≠ 0 := fun y hy h => by
      have e := hPc y hy
      rw [h] at e
      have : P0 = 0 := by rw [← e]; ring
      exact hpos.ne' this
    have hder : ∀ y ∈ I, HasDerivAt (fun y => R y * (deriv R y * v y) ^ 2 - Lam * R y ^ 3 / 3 - (P0 - 1) * R y) 0 y := by
      intro y hy
      have h1 := (((H.dq y hy).mul (((H.dq1 y hy).mul (H.dv y hy)).pow 2)).sub
        ((((H.dq y hy).pow 3).const_mul Lam).div_const 3)).sub ((H.dq y hy).const_mul (P0 - 1))
      refine h1.congr_deriv ?_
      have ep : ((deriv R * v) ^ 2) y = (deriv R y * v y) ^ 2 := rfl
      have eq : (deriv R * v) y = deriv R y * v y := rfl
      rw [ep, eq]
      push_cast
      linear_combination (-deriv R y) * (key y hy).1 + deriv R y * hPc y hy
    have hc : ∀ y ∈ I, R y * (deriv R y * v y) ^ 2 - Lam * R y ^ 3 / 3 - (P0 - 1) * R y =
        R y0 * (deriv R y0 * v y0) ^ 2 - Lam * R y0 ^ 3 / 3 - (P0 - 1) * R y0 := fun y hy =>
      hIo.is_const_of_deriv_eq_zero hIc (fun t ht => (hder t ht).differentiableAt.differentiableWithinAt)
        (fun t ht => (hder t ht).deriv) hy hy0
    refine ⟨Real.sqrt P0, (R y0 * (deriv R y0 * v y0) ^ 2 - Lam * R y0 ^ 3 / 3 - (P0 - 1) * R y0) / 2,
      Real.sqrt_pos.mpr hpos, fun y hy => ⟨hR1 y hy, ?_, by rw [Real.sq_sqrt hpos.le]; exact hPc y hy⟩⟩
    have hR0 := (hp y hy).1.ne'
    rw [← hc y hy]
    have e : deriv R y ^ 2 * (s y + v y ^ 2) = P0 := hPc y hy
    unfold fS
    field_simp
    linear_combination 3 * e

/-- **J5.** -/
theorem radiusLine : RadiusLine := by
  intro M Lam E I v s R hE h x hx hf u
  obtain ⟨hR0, hR1, hs, hp⟩ := h _ hx.1
  have hE2 : E ^ 2 ≠ 0 := by positivity
  have hp0 : s (x 1) + v (x 1) ^ 2 ≠ 0 := fun h0 => hE2 (by rw [← hp, h0, mul_zero])
  have L := low_gQ (v := v) (v1 := v) (v2 := v) (p := fun r => s r + v r ^ 2) (p1 := v) (p2 := v) (q := R) (q1 := v)
    (q2 := v) x hR0.ne' hx.2.ne' hp0
  rw [gR_eq_gQ]
  have hpi : (s (x 1) + v (x 1) ^ 2)⁻¹ = deriv R (x 1) ^ 2 * (E ^ 2)⁻¹ := by
    rw [← hp, mul_inv, ← mul_assoc, mul_inv_cancel₀ (pow_ne_zero 2 hR1), one_mul]
  simp only [L, Fin.sum_univ_four, tabL, Matrix.cons_val, hpi]
  have key : (deriv R (x 1) * v (x 1)) ^ 2 + fS M Lam (R (x 1)) - E ^ 2 = 0 := by rw [← hs, ← hp]; ring
  have he : (E ^ 2)⁻¹ * E ^ 2 - 1 = 0 := by rw [inv_mul_cancel₀ hE2]; ring
  have hφ : fS M Lam (R (x 1)) * (fS M Lam (R (x 1)))⁻¹ - 1 = 0 := by rw [mul_inv_cancel₀ hf]; ring
  have r1 : ((u 0 - deriv R (x 1) * v (x 1) / fS M Lam (R (x 1)) * (deriv R (x 1) * u 1)) / E) ^ 2 =
      (E ^ 2)⁻¹ * (u 0 - deriv R (x 1) * v (x 1) * (fS M Lam (R (x 1)))⁻¹ * (deriv R (x 1) * u 1)) ^ 2 := by
    rw [div_pow]; simp only [div_eq_mul_inv]; ring
  rw [r1, div_eq_mul_inv ((deriv R (x 1) * u 1) ^ 2)]
  set F := fS M Lam (R (x 1))
  set φ := F⁻¹
  set e := (E ^ 2)⁻¹
  set D := deriv R (x 1)
  set V := v (x 1)
  linear_combination (u 0 ^ 2 * e + (D * u 1) ^ 2 * φ * e) * key + (u 0 ^ 2 + (D * u 1) ^ 2 * φ) * he +
    (-(2 * e * (D * V) * u 0 * (D * u 1)) + (D * u 1) ^ 2 * (-e + φ * e * (D * V) ^ 2)) * hφ

/-! ## J6: the second case is real -/

section other
variable {Lam : ℝ}

lemma other_pos (hL : 0 < Lam) : ∀ y ∈ (Set.univ : Set ℝ),
    0 < (fun _ : ℝ => (Real.sqrt Lam)⁻¹) y ∧ 0 < (fun y => 1 - Lam * y ^ 2) y + (fun y => Real.sqrt Lam * y) y ^ 2 := by
  intro y _
  have hq := Real.sqrt_pos.mpr hL
  refine ⟨inv_pos.mpr hq, ?_⟩
  show 0 < 1 - Lam * y ^ 2 + (Real.sqrt Lam * y) ^ 2
  rw [mul_pow, Real.sq_sqrt hL.le]
  norm_num

lemma other_smooth : ContDiffOn ℝ ∞ (fun y => Real.sqrt Lam * y) Set.univ ∧
    ContDiffOn ℝ ∞ (fun y : ℝ => 1 - Lam * y ^ 2) Set.univ ∧ ContDiffOn ℝ ∞ (fun _ : ℝ => (Real.sqrt Lam)⁻¹) Set.univ :=
  ⟨(contDiff_const.mul contDiff_id).contDiffOn, (contDiff_const.sub (contDiff_const.mul (contDiff_id.pow 2))).contDiffOn,
    contDiffOn_const⟩

lemma other_fam (hL : 0 < Lam) : FamR Set.univ (fun y => Real.sqrt Lam * y) (fun _ => Real.sqrt Lam) (fun _ => 0)
    (fun y => 1 - Lam * y ^ 2 + (Real.sqrt Lam * y) ^ 2) (fun _ => 0) (fun _ => 0) (fun _ => (Real.sqrt Lam)⁻¹) (fun _ => 0)
      (fun _ => 0) := by
  refine ⟨isOpen_univ, fun y hy => (other_pos hL y hy).1, fun y hy => (other_pos hL y hy).2, fun y _ => ?_,
    fun y _ => hasDerivAt_const _ _, fun y _ => ?_, fun y _ => hasDerivAt_const _ _, fun y _ => hasDerivAt_const _ _,
      fun y _ => hasDerivAt_const _ _⟩
  · simpa using (hasDerivAt_id' y).const_mul (Real.sqrt Lam)
  · have e : (fun y : ℝ => 1 - Lam * y ^ 2 + (Real.sqrt Lam * y) ^ 2) = fun _ => 1 := by
      funext y; rw [mul_pow, Real.sq_sqrt hL.le]; ring
    rw [e]; exact hasDerivAt_const _ _

/-- **J6.** -/
theorem otherSpace : OtherSpace := by
  intro Lam mu gam K hL W F dF0 hWF
  have hbg := gR_mbg isOpen_univ (other_smooth (Lam := Lam)).1 other_smooth.2.1 other_smooth.2.2 (other_pos hL)
  refine ⟨hbg, unit_clock_stationary hWF hbg (fun x _ => gR_norm x) fun x hx m n => ?_⟩
  have hq := Real.sqrt_pos.mpr hL
  have h2 : Real.sqrt Lam ^ 2 = Lam := Real.sq_sqrt hL.le
  have hi : Lam * ((Real.sqrt Lam)⁻¹) ^ 2 - 1 = 0 := by
    rw [inv_pow, h2, mul_inv_cancel₀ hL.ne']; ring
  have hx1 : 1 - Lam * x 1 ^ 2 + (Real.sqrt Lam * x 1) ^ 2 = 1 := by rw [mul_pow, h2]; ring
  rw [gR_eq_gQ, Ein_gQ (other_fam hL) Lam hx]
  fin_cases m <;> fin_cases n <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, tabE, Matrix.cons_val, hx1]
  · linear_combination (-((((Real.sqrt Lam)⁻¹) ^ 2)⁻¹) * (1 - (Real.sqrt Lam * x 1) ^ 2)) * hi
  · linear_combination ((((Real.sqrt Lam)⁻¹) ^ 2)⁻¹ * (Real.sqrt Lam * x 1)) * hi
  · linear_combination ((((Real.sqrt Lam)⁻¹) ^ 2)⁻¹ * (Real.sqrt Lam * x 1)) * hi
  · linear_combination ((((Real.sqrt Lam)⁻¹) ^ 2)⁻¹) * hi
  · linear_combination (-(((Real.sqrt Lam)⁻¹) ^ 2)) * h2
  · linear_combination (-(Real.sin (x 2) ^ 2 * ((Real.sqrt Lam)⁻¹) ^ 2)) * h2

end other

/-- **J7.** -/
theorem noUniversalHorizonAtAll : NoUniversalHorizonAtAll := by
  intro v s R x
  have h1 : ∀ x ∈ (Set.univ : Set X), ∑ a, ∑ b, gR v s R a b x * pd a Tc x * pd b Tc x = -1 := fun x _ => gR_norm x
  refine ⟨unit_Qc h1 (Set.mem_univ x), ?_⟩
  have hQ := unit_Q (Gf := gR v s R) (tau := Tc) (lam := lam0) (U := Set.univ) h1 (Set.mem_univ x)
  unfold Jet.nl
  rw [hQ]
  simp [bj, cj, pdT]

/-- **T3 is false**: the sentence frozen first, taken at its word, fails for Lam > 0. -/
theorem noOther_false : ¬ NoOther := by
  intro H
  have hL : (0:ℝ) < 1 := one_pos
  have hst := (otherSpace 1 0 0 1 hL _ _ 0 wf0).2
  obtain ⟨E, M, hE, h⟩ := H 1 0 0 1 one_ne_zero _ _ 0 wf0 Set.univ _ _ _ isOpen_univ isPreconnected_univ Set.univ_nonempty
    other_smooth.1 other_smooth.2.1 other_smooth.2.2 (other_pos hL) hst
  have a := (h 0 (Set.mem_univ 0)).2
  simp only [deriv_const] at a
  have : 0 < E ^ 2 := by positivity
  linarith

/-- a cross-check through the second set of tables: J4 with R(y) = y gives the "only if" half of J1 again. -/
theorem metricForced_again : ∀ Lam mu gam K : ℝ, K ≠ 0 → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 → ∀ (I : Set ℝ) (v s : ℝ → ℝ),
    IsOpen I → IsPreconnected I → I ⊆ Set.Ioi 0 → ContDiffOn ℝ ∞ v I → ContDiffOn ℝ ∞ s I → (∀ r ∈ I, 0 < s r + v r ^ 2) →
      Stationary Lam mu gam K W F (D6 I) (gS v s) Tc →
        ∃ E M : ℝ, 0 < E ∧ ∀ r ∈ I, s r = fS M Lam r ∧ s r + v r ^ 2 = E ^ 2 := by
  intro Lam mu gam K hK W F dF0 hWF I v s hIo hIc hIp hv hs hp hst
  rcases I.eq_empty_or_nonempty with he | hIn
  · exact ⟨1, 0, one_pos, fun r hr => by simp [he] at hr⟩
  have e : gS v s = gR v s (fun y => y) := rfl
  rw [e] at hst
  rcases radiusFree Lam mu gam K hK W F dF0 hWF I v s (fun y => y) hIo hIc hIn hv hs contDiffOn_id
    (fun y hy => ⟨hIp hy, hp y hy⟩) hst with ⟨E, M, hE, h⟩ | ⟨-, h⟩
  · refine ⟨E, M, hE, fun r hr => ?_⟩
    have a := h r hr
    simp only [deriv_id'', one_pow, one_mul] at a
    exact a.2
  · obtain ⟨y0, hy0⟩ := hIn
    obtain ⟨ε, hε, hb⟩ := Metric.isOpen_iff.mp hIo y0 hy0
    have h1 := h y0 hy0
    have h2 := h (y0 + ε / 2) (hb (by simp [abs_of_pos hε, hε]))
    linarith

end DRV1.A26
end
