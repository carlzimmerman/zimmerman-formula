/-
GFL2N_Paper: the formulas of the paper on a lone galaxy grown out of lumps (sections 1 and 2).
Certifies the mathematics only: no run, no reading and no verdict. That a galaxy settles is shown by programs, not here. Inputs taken as given: a round body at rest, in which the push balances the pull on calm
charge, and in which flux and pull are those of the mass inside (the mean density of calm charge is left out).
Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 are FITTED.
-/
import Mathlib
open Real Set MeasureTheory
namespace GFL2N
noncomputable section

/-! ### The law, equation (1) -/
/-- the pull that the law gives for Newton's pull x of ordinary matter -/
def law (a0 x : ℝ) : ℝ := (x + √(x ^ 2 + 4 * a0 * x)) / 2

theorem law_pos {a0 x : ℝ} (ha : 0 < a0) (hx : 0 < x) : 0 < law a0 x := by unfold law; positivity

/-- equation (1) has one positive answer, and it is `law` -/
theorem law_iff {a0 x g : ℝ} (ha : 0 < a0) (hx : 0 < x) (hg : 0 < g) : g ^ 2 / (a0 + g) = x ↔ g = law a0 x := by
  have hs : √(x ^ 2 + 4 * a0 * x) ^ 2 = x ^ 2 + 4 * a0 * x := Real.sq_sqrt (by positivity)
  have hp := Real.sqrt_nonneg (x ^ 2 + 4 * a0 * x)
  rw [div_eq_iff (by positivity)]
  unfold law
  constructor
  · intro h
    have h1 : (2 * g - x) ^ 2 = √(x ^ 2 + 4 * a0 * x) ^ 2 := by rw [hs]; linear_combination 4 * h
    have h2 : 0 ≤ 2 * g - x := by
      by_contra hn
      push Not at hn
      nlinarith [mul_pos ha hx, mul_pos hg hx]
    have h3 := (sq_eq_sq₀ h2 hp).1 h1
    linarith
  · intro h
    have h1 : √(x ^ 2 + 4 * a0 * x) = 2 * g - x := by linarith
    rw [h1] at hs
    linear_combination hs / 4

/-! ### The push, equation (2) and the lines under it -/
/-- the flux (in units of a0) that goes with a push of E times a0: D0 the threshold, eps = 0.003 in the paper -/
def flux (D0 eps E : ℝ) : ℝ := max D0 (E / (1 + E)) + eps * E

theorem flux_grows {D0 eps E F : ℝ} (he : 0 < eps) (hE : 0 ≤ E) (h : E < F) : flux D0 eps E < flux D0 eps F := by
  have h1 : E / (1 + E) ≤ F / (1 + F) := by
    rw [div_le_div_iff₀ (by linarith) (by linarith)]
    nlinarith
  have h2 := max_le_max (le_refl D0) h1
  have h3 := mul_lt_mul_of_pos_left h he
  unfold flux
  linarith

/-- from the threshold on, every flux has exactly one push -/
theorem one_push {D0 eps D : ℝ} (he : 0 < eps) (h0 : 0 ≤ D0) (hD : D0 ≤ D) : ∃! E : ℝ, 0 ≤ E ∧ flux D0 eps E = D := by
  have hd : 0 ≤ D / eps := div_nonneg (h0.trans hD) he.le
  have hc : ContinuousOn (flux D0 eps) (Icc 0 (D / eps)) := by
    unfold flux
    refine ContinuousOn.add (ContinuousOn.sup continuousOn_const (ContinuousOn.div continuousOn_id (by fun_prop) ?_)) (by fun_prop)
    intro x hx
    have := hx.1
    positivity
  have hl : flux D0 eps 0 ≤ D := by unfold flux; simpa [h0] using hD
  have hr : D ≤ flux D0 eps (D / eps) := by
    have h1 : eps * (D / eps) = D := by field_simp
    have h2 := le_max_left D0 (D / eps / (1 + D / eps))
    unfold flux
    linarith
  obtain ⟨E, hE, h⟩ := intermediate_value_Icc hd hc ⟨hl, hr⟩
  refine ⟨E, ⟨hE.1, h⟩, ?_⟩
  rintro F ⟨hF, h'⟩
  rcases lt_trichotomy F E with q | q | q
  · have := flux_grows (D0 := D0) he hF q; linarith
  · exact q
  · have := flux_grows (D0 := D0) he hE.1 q; linarith

/-- the push lets go where the pull is 0.08 a0: with the threshold 0.0741 the law's own part begins above that -/
theorem push_ends {E : ℝ} (hE : 0 ≤ E) (h : (0.0741 : ℝ) ≤ E / (1 + E)) : 0.08 ≤ E := by
  rw [le_div_iff₀ (by linarith)] at h
  linarith

/-- a round body at rest: g the pull of all matter, gN of ordinary matter, gc of calm charge. Balance: the push is as strong as the pull, E = g/a0. The flux is gc/a0. Then equation (1) holds but for eps g. -/
theorem settled_law {a0 g gN gc D0 eps : ℝ} (ha : 0 < a0) (hg : 0 < g) (hsum : g = gN + gc) (hq : flux D0 eps (g / a0) = gc / a0) (hD : D0 ≤ g / a0 / (1 + g / a0)) :
    g ^ 2 / (a0 + g) = gN + eps * g := by
  unfold flux at hq
  rw [max_eq_right hD] at hq
  have h1 : g / a0 / (1 + g / a0) = g / (a0 + g) := by field_simp
  rw [h1] at hq
  have h2 : gc = a0 * (g / (a0 + g)) + eps * g := by
    have h3 : gc = a0 * (gc / a0) := by field_simp
    rw [h3, ← hq]
    field_simp
  have h4 : gN = g - gc := by linarith
  rw [h4, h2]
  field_simp
  ring

/-- how much that is: at most 4.05 per cent of g^2/(a0 + g), the law's own side of equation (1), down to the edge at 0.08 a0 -/
theorem settled_within {a0 g : ℝ} (ha : 0 < a0) (hg : 0.08 * a0 ≤ g) : 0.003 * g ≤ 0.0405 * (g ^ 2 / (a0 + g)) := by
  have h0 : 0 < g := by linarith
  rw [← mul_div_assoc, le_div_iff₀ (by linarith)]
  nlinarith

/-- why the stand-in is exact for round bodies: any push that points away from the middle and depends on the distance alone, h = f(r) x/r, is minus the slope of a potential -/
theorem round_push_has_potential {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] {f : ℝ → ℝ} (hf : Continuous f) {x : V} (hx : x ≠ 0) :
    HasFDerivAt (fun z : V => -∫ t in (0 : ℝ)..‖z‖, f t) (-(f ‖x‖ • (‖x‖⁻¹ • innerSL ℝ x))) x := by
  have hn : ‖x‖ ≠ 0 := norm_ne_zero_iff.2 hx
  have h1 : HasFDerivAt (fun z : V => ‖z‖) (‖x‖⁻¹ • innerSL ℝ x) x := by
    have h := ((hasStrictFDerivAt_norm_sq x).hasFDerivAt).sqrt (by positivity)
    have h2 : (fun z : V => √(‖z‖ ^ 2)) = fun z : V => ‖z‖ := by funext z; exact Real.sqrt_sq (norm_nonneg z)
    rw [h2] at h
    refine h.congr_fderiv ?_
    rw [Real.sqrt_sq (norm_nonneg x)]
    ext y
    simp
    field_simp
  have h2 : HasDerivAt (fun r : ℝ => ∫ t in (0 : ℝ)..r, f t) (f ‖x‖) ‖x‖ := intervalIntegral.integral_hasDerivAt_right (hf.intervalIntegrable _ _) (hf.stronglyMeasurableAtFilter _ _) hf.continuousAt
  exact (h2.comp_hasFDerivAt x h1).neg

/-! ### The ball of ordinary matter and the edge R -/
/-- ordinary matter inside r -/
def ball (M a r : ℝ) : ℝ := M * r ^ 2 / (r + a) ^ 2

/-- with a = 8 (root 2 - 1) kpc half of it lies inside 8 kpc -/
theorem half_inside_8 (M : ℝ) : ball M (8 * (√2 - 1)) 8 = M / 2 := by
  have h : √2 ^ 2 = (2 : ℝ) := Real.sq_sqrt (by norm_num)
  have h1 : (8 + 8 * (√2 - 1)) ^ 2 = (128 : ℝ) := by linear_combination 64 * h
  unfold ball
  rw [h1]
  ring

/-- its pull -/
theorem ball_pull {G M a r : ℝ} (ha : 0 < a) (hr : 0 < r) : G * ball M a r / r ^ 2 = G * M / (r + a) ^ 2 := by unfold ball; field_simp

/-- the edge R, where the law's pull falls to 0.08 a0 (GM: Newton's constant times the ball's mass) -/
theorem edge {GM a a0 R : ℝ} (hG : 0 < GM) (h0 : 0 < a0) (ha : 0 < a) (hR : 0 < R) : law a0 (GM / (R + a) ^ 2) = 0.08 * a0 ↔ (R + a) ^ 2 = 1.08 * GM / (0.0064 * a0) := by
  have h1 := law_iff (g := 0.08 * a0) h0 (show 0 < GM / (R + a) ^ 2 by positivity) (by positivity)
  rw [eq_comm, ← h1, eq_div_iff (by positivity), eq_div_iff (by positivity)]
  have h2 : (0.08 * a0) ^ 2 / (a0 + 0.08 * a0) = 0.0064 * a0 / 1.08 := by
    rw [div_eq_div_iff (by positivity) (by norm_num)]
    ring
  rw [h2]
  constructor <;> intro h
  · have h3 : GM = 0.0064 * a0 / 1.08 * (R + a) ^ 2 := h.symm
    rw [h3]; ring
  · have h3 : GM = (R + a) ^ 2 * (0.0064 * a0) / 1.08 := by rw [h]; ring
    rw [h3]; ring

/-! ### A meeting of two calm bits: q = 0.15 in the paper -/
section meeting
variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
def after (q : ℝ) (v w : V) : V := v - (q / 2) • (v - w)

/-- the motion of the pair is kept -/
theorem pair_kept (q : ℝ) (v w : V) : after q v w + after q w v = v + w := by unfold after; module
/-- the relative speed is cut by the share q -/
theorem speed_cut {q : ℝ} (h1 : q ≤ 1) (v w : V) : ‖after q v w - after q w v‖ = (1 - q) * ‖v - w‖ := by
  have h : after q v w - after q w v = (1 - q) • (v - w) := by unfold after; module
  rw [h, norm_smul, Real.norm_of_nonneg (by linarith)]
/-- what the pair loses in squares of speed: q (2 - q) / 2 of the square of the relative speed -/
theorem energy_lost (q : ℝ) (v w : V) : ‖v‖ ^ 2 + ‖w‖ ^ 2 - (‖after q v w‖ ^ 2 + ‖after q w v‖ ^ 2) = q * (2 - q) / 2 * ‖v - w‖ ^ 2 := by
  have e (a b : V) : ‖a‖ ^ 2 + ‖b‖ ^ 2 = (‖a + b‖ ^ 2 + ‖a - b‖ ^ 2) / 2 := by have := parallelogram_law_with_norm ℝ a b; nlinarith
  have h : after q v w - after q w v = (1 - q) • (v - w) := by unfold after; module
  rw [e v w, e (after q v w), pair_kept, h, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]
  ring
end meeting

/-! ### The miss d and its line (section 2) -/
def miss (pull a0 x : ℝ) : ℝ := logb 10 (pull / law a0 x)

/-- no miss is the law itself -/
theorem no_miss {pull a0 x : ℝ} (hp : 0 < pull) (ha : 0 < a0) (hx : 0 < x) : miss pull a0 x = 0 ↔ pull ^ 2 / (a0 + pull) = x := by
  have hl := law_pos ha hx
  rw [law_iff ha hx hp]
  unfold miss
  constructor
  · intro h
    rcases Real.logb_eq_zero.1 h with h | h | h | h | h | h
    all_goals first | (norm_num at h; done) | skip
    · exact absurd h (by positivity)
    · exact (div_eq_one_iff_eq hl.ne').1 h
    · have : 0 < pull / law a0 x := by positivity
      linarith
  · intro h
    rw [h, div_self hl.ne', Real.logb_one]

/-- "on the law", |d| at most 0.10, is a pull between 10^-0.1 and 10^0.1 times the law's -/
theorem on_the_law {pull a0 x : ℝ} (hp : 0 < pull) (ha : 0 < a0) (hx : 0 < x) :
    |miss pull a0 x| ≤ 0.1 ↔ (10 : ℝ) ^ (-0.1 : ℝ) * law a0 x ≤ pull ∧ pull ≤ (10 : ℝ) ^ (0.1 : ℝ) * law a0 x := by
  have hl := law_pos ha hx
  have hq : 0 < pull / law a0 x := by positivity
  unfold miss
  rw [abs_le, Real.le_logb_iff_rpow_le (by norm_num) hq, Real.logb_le_iff_le_rpow (by norm_num) hq, le_div_iff₀ hl, div_le_iff₀ hl]

end
end GFL2N
