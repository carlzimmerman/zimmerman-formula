import drv1_a27_statement
import drv1_a26_join
import OPR2_Main
import OPR2_Clock

/-!
# DRV1 A27, clocks: C1, T5 and R7 of `drv1_a27_statement.lean`

C1 rests on A26's J1 (`DRV1.A26.metricForced`), R7 on OPR2's `photon_sphere`. T5's counterexample is M = 1,
Lambda = 3/64, E = 1/2: f has its largest value 1/4 at r = 4, and v = ((r - 4)/8) sqrt((r + 8)/r) changes its sign there.
Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
-/

noncomputable section
namespace DRV1.A27
open BHS1.A5 BHS1.A6 HIL1 FEQ1 OPR2 DRV1.A26
open Filter Set
open scoped Topology ContDiff

/-- the clock's flow crosses the radii at the rate -v. -/
lemma rate_eq (v s : ℝ → ℝ) (x : X) : rate v s x = -v (x 1) := by
  unfold rate gS
  simp [pdT]

/-- **C1.** -/
theorem everyClock : EveryClock := by
  intro Lam mu gam K hK W F dF0 hWF M I v hIo hIc hIp hv hp
  have hI0 : ∀ r ∈ I, 0 < r := fun r hr => hIp hr
  rw [metricForced Lam mu gam K hK W F dF0 hWF I v (fS M Lam) hIo hIc hIp hv (fS_smooth hI0) hp]
  constructor
  · rintro ⟨E, M', hE, h⟩
    refine ⟨E, hE, fun x hx => ?_⟩
    have := (h (x 1) hx.1).2
    rw [rate_eq, neg_sq]; linarith
  · rintro ⟨E, hE, h⟩
    refine ⟨E, M, hE, fun r hr => ⟨rfl, ?_⟩⟩
    have hx : (![0, r, Real.pi / 2, 0] : X) ∈ D6 I := by
      refine ⟨hr, ?_⟩
      show 0 < Real.sin (Real.pi / 2)
      rw [Real.sin_pi_div_two]; exact one_pos
    have := h _ hx
    rw [rate_eq, neg_sq] at this
    have e : v r ^ 2 = E ^ 2 - fS M Lam r := this
    linarith

/-- the clock that stands still at r = 4 for M = 1, Lambda = 3/64. -/
def vStill (r : ℝ) : ℝ := (r - 4) / 8 * Real.sqrt ((r + 8) / r)

lemma vStill_sq {r : ℝ} (hr : 0 < r) : vStill r ^ 2 = (1 / 2) ^ 2 - fS 1 (3 / 64) r := by
  unfold vStill fS
  rw [mul_pow, Real.sq_sqrt (by positivity)]
  field_simp; ring

lemma vStill_smooth : ContDiffOn ℝ ∞ vStill (Ioi 0) := by
  intro r hr
  have h0 : (0:ℝ) < r := hr
  have h1 : (r + 8) / r ≠ 0 := by positivity
  have h2 : ContDiffAt ℝ ∞ (fun r : ℝ => (r + 8) / r) r := (contDiffAt_id.add contDiffAt_const).div contDiffAt_id h0.ne'
  exact (((contDiffAt_id.sub contDiffAt_const).div_const 8).mul (h2.sqrt h1)).contDiffWithinAt

/-- **T5 is false**: A26's clause on clocks leaves out the clock that stands still where f is largest. -/
theorem oldClocks_false : ¬ OldClocks := by
  intro H
  have hp : ∀ r ∈ Ioi (0:ℝ), 0 < fS 1 (3 / 64) r + vStill r ^ 2 := fun r hr => by
    rw [vStill_sq hr]; norm_num
  have hst := (everyClock (3 / 64) 0 0 1 one_ne_zero _ _ 0 wf0 1 (Ioi 0) vStill isOpen_Ioi isPreconnected_Ioi subset_rfl
    vStill_smooth hp).mpr ⟨1 / 2, by norm_num, fun x hx => by rw [rate_eq, neg_sq]; exact vStill_sq hx.1⟩
  obtain ⟨E, -, -, h | h⟩ := H (3 / 64) 0 0 1 one_ne_zero _ _ 0 wf0 1 (Ioi 0) vStill one_pos isOpen_Ioi isPreconnected_Ioi
    subset_rfl vStill_smooth hp hst
  · have h1 := h 1 (by norm_num)
    have h2 : vStill 1 < 0 := by
      unfold vStill
      exact mul_neg_of_neg_of_pos (by norm_num) (Real.sqrt_pos.mpr (by norm_num))
    rw [h1] at h2
    exact absurd h2 (not_lt.mpr (Real.sqrt_nonneg _))
  · have h1 := h 5 (by norm_num)
    have h2 : 0 < vStill 5 := by
      unfold vStill
      exact mul_pos (by norm_num) (Real.sqrt_pos.mpr (by norm_num))
    rw [h1] at h2
    exact absurd h2 (not_lt.mpr (neg_nonpos.mpr (Real.sqrt_nonneg _)))

/-- **R7.** -/
theorem circles : Circles := by
  intro s M Lam hs hM x hx hc
  have key := photon_sphere s M Lam hs x hx hc
  have h3 : fS M Lam (3 * M) = (1 - 9 * M ^ 2 * Lam) / 3 := by
    unfold fS; field_simp; ring
  constructor
  · rintro ⟨kT, kP, hT, hP, hn, ha⟩
    obtain ⟨hr, e⟩ := (key kT kP hT).mp ⟨hn, ha⟩
    refine ⟨hr, ?_⟩
    rw [hr, h3] at e
    have h1 : 0 < (3 * M) ^ 2 * kP ^ 2 := by positivity
    have h2 : 0 < kT ^ 2 := by positivity
    rw [e] at h1
    by_contra hn
    have := mul_nonpos_of_nonpos_of_nonneg (show (1 - 9 * M ^ 2 * Lam) / 3 ≤ 0 by linarith) h2.le
    linarith
  · rintro ⟨hr, hL⟩
    have hf : 0 < fS M Lam (3 * M) := by rw [h3]; linarith
    refine ⟨1, Real.sqrt (fS M Lam (3 * M)) / (3 * M), one_ne_zero, (div_pos (Real.sqrt_pos.mpr hf) (by linarith)).ne', ?_⟩
    refine (key 1 _ one_ne_zero).mpr ⟨hr, ?_⟩
    rw [hr, div_pow, Real.sq_sqrt hf.le]
    field_simp

end DRV1.A27
end
