import drv1_a27_clocks

/-!
# DRV1 A27: the clause of the frozen sentence that the second reader found false, and what holds instead

Written AFTER the second reader's report; not among the frozen statements. The sentence says of Painleve-Gullstrand time (the
clock with E = 1) that it "exists where f is at most 1". With M and Lambda of opposite signs there is one radius r0 where
f = 1, r0^3 = -6M/Lambda. The flow of that clock would cross the radii with (dr/dT)^2 = 1 - f, which has a simple zero there,
so dr/dT has no derivative at r0, not even from the side where f is at most 1 (`pgCorner`): no smooth clock. On an open range
of radii that clock exists if and only if f is below 1 all over it, or M = Lambda = 0 (`pgExactly`).
For M > 0 and Lambda >= 0, the hole of the row, f is below 1 everywhere (`holeBelowOne`), and the corner does not occur.
Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
-/

noncomputable section
namespace DRV1.A27
open BHS1.A5 BHS1.A6 HIL1 FEQ1 OPR2 DRV1.A26
open Filter Set
open scoped Topology ContDiff

/-- where f = 1, the slope of 1 - f is Lambda r. -/
lemma slope_at_one {M Lam r : ℝ} (hr : 0 < r) (h : fS M Lam r = 1) :
    HasDerivAt (fun r => 1 - fS M Lam r) (Lam * r) r := by
  have h1 := ((hasDerivAt_const r (2 * M)).div (hasDerivAt_id r) hr.ne').add (((hasDerivAt_pow 2 r).const_mul Lam).div_const 3)
  have h2 : 2 * M = -(Lam * r ^ 3 / 3) := by
    unfold fS at h; field_simp at h; linarith
  refine (h1.congr_of_eventuallyEq (Eventually.of_forall fun t => ?_)).congr_deriv ?_
  · simp only [fS, Pi.add_apply, Pi.div_apply, id]; ring
  · simp only [id, h2]; field_simp; norm_num; ring

/-- a function whose square is 1 - f has no derivative where f = 1, unless Lambda = 0. -/
lemma no_slope {M Lam r v' : ℝ} {S : Set ℝ} {v : ℝ → ℝ} (hr : 0 < r) (h : fS M Lam r = 1) (hS : UniqueDiffWithinAt ℝ S r)
    (hrS : r ∈ S) (hv : HasDerivWithinAt v v' S r) (e : ∀ t ∈ S, v t ^ 2 = 1 - fS M Lam t) : Lam = 0 := by
  have h0 : v r = 0 := by
    have := e r hrS; rw [h, sub_self] at this; exact pow_eq_zero_iff two_ne_zero |>.mp this
  have h1 : HasDerivWithinAt (fun t => 1 - fS M Lam t) (((2 : ℕ) : ℝ) * v r ^ (2 - 1) * v') S r :=
    (hv.pow 2).congr (fun t ht => (e t ht).symm) (e r hrS).symm
  have h2 := hS.eq_deriv S h1 (slope_at_one hr h).hasDerivWithinAt
  rw [h0] at h2
  have h3 : Lam * r = 0 := by rw [← h2]; norm_num
  exact (mul_eq_zero.mp h3).resolve_right hr.ne'

/-- **The corner.** With M and Lambda of opposite signs there is a radius with f = 1 at which no function whose square is
1 - f, wherever f is at most 1, has a derivative, not even from that side. -/
theorem pgCorner (M Lam : ℝ) (h : M * Lam < 0) : ∃ r0, 0 < r0 ∧ fS M Lam r0 = 1 ∧
    ¬ ∃ v : ℝ → ℝ, (∀ r, 0 < r → fS M Lam r ≤ 1 → v r ^ 2 = 1 - fS M Lam r) ∧
      DifferentiableWithinAt ℝ v {r | 0 < r ∧ fS M Lam r ≤ 1} r0 := by
  have hL : Lam ≠ 0 := fun e => by simp [e] at h
  have hq : 0 < -6 * M / Lam := by
    have : -6 * M / Lam = 6 * (-(M * Lam)) / Lam ^ 2 := by field_simp
    rw [this]; exact div_pos (by linarith) (by positivity)
  obtain ⟨r0, h0, h3⟩ : ∃ r0 : ℝ, 0 < r0 ∧ r0 ^ 3 = -6 * M / Lam :=
    ⟨(-6 * M / Lam) ^ (((3 : ℕ) : ℝ)⁻¹), Real.rpow_pos_of_pos hq _, Real.rpow_inv_natCast_pow hq.le (by norm_num)⟩
  have hM : M = -(Lam * r0 ^ 3 / 6) := by rw [h3]; field_simp
  have f1 : ∀ r, 0 < r → 1 - fS M Lam r = Lam * (r - r0) * ((r ^ 2 + r * r0 + r0 ^ 2) / (3 * r)) := fun r hr => by
    rw [hM]; unfold fS; field_simp; ring
  have one : fS M Lam r0 = 1 := by have := f1 r0 h0; rw [sub_self, mul_zero, zero_mul] at this; linarith
  refine ⟨r0, h0, one, ?_⟩
  rintro ⟨v, e, d⟩
  have le : ∀ r, 0 < r → 0 ≤ Lam * (r - r0) → fS M Lam r ≤ 1 := fun r hr hs => by
    have := f1 r hr
    have : 0 ≤ Lam * (r - r0) * ((r ^ 2 + r * r0 + r0 ^ 2) / (3 * r)) := mul_nonneg hs (by positivity)
    linarith
  have hS : UniqueDiffWithinAt ℝ {r | 0 < r ∧ fS M Lam r ≤ 1} r0 := by
    rcases lt_or_gt_of_ne hL with hn | hp
    · refine (uniqueDiffOn_Icc (show r0 / 2 < r0 by linarith) r0 ⟨by linarith, le_rfl⟩).mono fun r hr => ?_
      have : 0 < r := by linarith [hr.1]
      exact ⟨this, le r this (mul_nonneg_of_nonpos_of_nonpos hn.le (by linarith [hr.2]))⟩
    · refine (uniqueDiffOn_Icc (show r0 < r0 + 1 by linarith) r0 ⟨le_rfl, by linarith⟩).mono fun r hr => ?_
      have : 0 < r := by linarith [hr.1]
      exact ⟨this, le r this (mul_nonneg hp.le (by linarith [hr.1]))⟩
  exact hL (no_slope h0 one hS ⟨h0, one.le⟩ d.hasDerivWithinAt fun t ht => e t ht.1 ht.2)

/-- **What holds instead.** On an open connected range of radii, off the axis, there is a smooth round clock of unit rate with
E = 1 that makes the action stationary, if and only if f is below 1 all over the range, or space is flat. -/
theorem pgExactly : ∀ Lam mu gam K : ℝ, K ≠ 0 → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 → ∀ (M : ℝ) (I : Set ℝ), IsOpen I →
    IsPreconnected I → I ⊆ Ioi 0 →
      ((∃ v : ℝ → ℝ, ContDiffOn ℝ ∞ v I ∧ Stationary Lam mu gam K W F (D6 I) (gS v (fS M Lam)) Tc ∧
          ∀ x ∈ D6 I, rate v (fS M Lam) x ^ 2 = 1 - fS M Lam (x 1)) ↔
        (∀ r ∈ I, fS M Lam r < 1) ∨ (M = 0 ∧ Lam = 0)) := by
  intro Lam mu gam K hK W F dF0 hWF M I hIo hIc hIp
  have hI0 : ∀ r ∈ I, 0 < r := fun r hr => hIp hr
  constructor
  · rintro ⟨v, sm, -, rt⟩
    have e : ∀ r ∈ I, v r ^ 2 = 1 - fS M Lam r := fun r hr => by
      have hx : (![0, r, Real.pi / 2, 0] : X) ∈ D6 I := by
        refine ⟨hr, ?_⟩
        show 0 < Real.sin (Real.pi / 2)
        rw [Real.sin_pi_div_two]; exact one_pos
      have := rt _ hx
      rw [rate_eq, neg_sq] at this
      exact this
    by_contra hno
    rw [not_or] at hno
    obtain ⟨h1, h2⟩ := hno
    push Not at h1
    obtain ⟨r, hr, hf⟩ := h1
    have one : fS M Lam r = 1 := le_antisymm (by linarith [e r hr, pow_two_nonneg (v r)]) hf
    have d := ((sm.differentiableOn (by simp)) r hr).hasDerivWithinAt
    have hL := no_slope (hI0 r hr) one (hIo.uniqueDiffWithinAt hr) hr d e
    refine h2 ⟨?_, hL⟩
    have r0 := (hI0 r hr).ne'
    unfold fS at one; rw [hL] at one; field_simp at one; linarith
  · intro h
    have key : ∀ r ∈ I, 0 ≤ 1 - fS M Lam r := fun r hr => by
      rcases h with h | ⟨rfl, rfl⟩
      · exact (sub_pos.mpr (h r hr)).le
      · simp [fS]
    have sm : ContDiffOn ℝ ∞ (fun r => Real.sqrt (1 - fS M Lam r)) I := by
      rcases h with h | ⟨rfl, rfl⟩
      · exact (contDiffOn_const.sub (fS_smooth hI0)).sqrt fun r hr => (sub_pos.mpr (h r hr)).ne'
      · simpa [fS] using (contDiffOn_const : ContDiffOn ℝ ∞ (fun _ : ℝ => (0:ℝ)) I)
    have rt : ∀ x ∈ D6 I, rate (fun r => Real.sqrt (1 - fS M Lam r)) (fS M Lam) x ^ 2 = 1 - fS M Lam (x 1) := fun x hx => by
      rw [rate_eq, neg_sq]; exact Real.sq_sqrt (key _ hx.1)
    refine ⟨_, sm, (everyClock Lam mu gam K hK W F dF0 hWF M I _ hIo hIc hIp sm fun r hr => ?_).mpr
      ⟨1, one_pos, fun x hx => by rw [one_pow]; exact rt x hx⟩, rt⟩
    show 0 < fS M Lam r + Real.sqrt (1 - fS M Lam r) ^ 2
    rw [Real.sq_sqrt (key r hr)]; linarith

/-- for M > 0 and Lambda >= 0 the corner does not occur: f is below 1 at every radius. -/
theorem holeBelowOne (M Lam r : ℝ) (hM : 0 < M) (hL : 0 ≤ Lam) (hr : 0 < r) : fS M Lam r < 1 := by
  have h1 : 0 < 2 * M / r := by positivity
  have h2 : 0 ≤ Lam * r ^ 2 / 3 := by positivity
  unfold fS; linarith

end DRV1.A27

#print axioms DRV1.A27.pgCorner
#print axioms DRV1.A27.pgExactly
#print axioms DRV1.A27.holeBelowOne
