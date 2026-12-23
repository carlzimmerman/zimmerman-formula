import Mathlib
/-! HEQ3: the push that costs a fixed energy per volume and so ends by itself. H1 to H3 of FROZEN_CRITERIA.md. Units with a0 = 1 and 4 pi G = 1.
Information only; kappa = 1/2, 5.41 and L* are FITTED. -/
namespace HEQ3
open Real Set MeasureTheory

/-- what the push must be worth at the end of its zone, per volume, at strength E -/
noncomputable def p (E : ℝ) : ℝ := E ^ 2 / (1 + E) - E + log (1 + E)

theorem p_deriv {E : ℝ} (h : 0 ≤ E) : HasDerivAt p (E / (1 + E) ^ 2) E := by
  have h1 : (1 : ℝ) + E ≠ 0 := by positivity
  have a : HasDerivAt (fun x : ℝ => 1 + x) 1 E := by simpa using (hasDerivAt_id E).const_add 1
  have k := ((((hasDerivAt_id E).pow 2).div a h1).sub (hasDerivAt_id E)).add (a.log h1)
  refine (k.congr_deriv ?_)
  simp only [id, Pi.pow_apply]; field_simp; ring

/-- H1. p rises strictly, from p 0 = 0 -/
theorem p_strict : StrictMonoOn p (Ici 0) := by
  refine strictMonoOn_of_deriv_pos (convex_Ici 0) (fun x hx => (p_deriv hx).continuousAt.continuousWithinAt) fun x hx => ?_
  rw [interior_Ici] at hx
  rw [(p_deriv (le_of_lt hx)).deriv]; have : (0 : ℝ) < x := hx; positivity

theorem p_zero : p 0 = 0 := by simp [p]

/-- H1, the use. Where the push falls outward (y strictly falling and positive), the end condition p (y r) = b holds at one radius at most. -/
theorem end_unique {y : ℝ → ℝ} (hy : StrictAntiOn y (Ioi 0)) (h0 : ∀ r, 0 < r → 0 ≤ y r) {b r s : ℝ} (hr : 0 < r) (hs : 0 < s) (a : p (y r) = b) (c : p (y s) = b) : r = s :=
  hy.injOn hr hs (p_strict.injOn (h0 r hr) (h0 s hs) (a.trans c.symm))

/-- H2. A smooth cost that starts flat at zero, is somewhere above zero and stays bounded must bend downward somewhere: there its second derivative is negative. -/
theorem plateau_must_bend {K : ℝ → ℝ} (d : Differentiable ℝ K) (d1 : Differentiable ℝ (deriv K)) (k0 : K 0 = 0) {x B : ℝ} (hx : 0 < x) (kx : 0 < K x) (hB : ∀ y, 0 ≤ y → K y ≤ B) :
    ∃ y, 0 < y ∧ deriv (deriv K) y < 0 := by
  by_contra H
  push Not at H
  have mono : MonotoneOn (deriv K) (Ici 0) := monotoneOn_of_deriv_nonneg (convex_Ici 0) d1.continuous.continuousOn d1.differentiableOn fun y hy => by rw [interior_Ici] at hy; exact H y hy
  obtain ⟨c, hc, e⟩ := exists_deriv_eq_slope K hx d.continuous.continuousOn d.differentiableOn
  rw [k0, sub_zero, sub_zero] at e
  have s0 : 0 < deriv K c := by rw [e]; positivity
  have far : ∀ y, c < y → K c + deriv K c * (y - c) ≤ K y := by
    intro y hy
    obtain ⟨u, hu, e2⟩ := exists_deriv_eq_slope K hy d.continuous.continuousOn d.differentiableOn
    have m := mono (mem_Ici.2 hc.1.le) (mem_Ici.2 (hc.1.trans hu.1).le) hu.1.le
    rw [e2, le_div_iff₀ (sub_pos.2 hy)] at m; linarith
  have t := far (c + (B - K c + 1) / deriv K c) (by have : 0 ≤ B - K c := sub_nonneg.2 (hB c hc.1.le)
                                                    have : 0 < (B - K c + 1) / deriv K c := by positivity
                                                    linarith)
  have b := hB (c + (B - K c + 1) / deriv K c) (by have : 0 ≤ B - K c := sub_nonneg.2 (hB c hc.1.le)
                                                   have := hc.1; positivity)
  have : deriv K c * (c + (B - K c + 1) / deriv K c - c) = B - K c + 1 := by field_simp; ring
  linarith

/-- H3. With the step, zero push rests at any density. P >= 0 is the push's own energy, rho the charge (at most r), b the cost. Every change xi that is somewhere not zero
    on a set of positive size, and everywhere smaller than b/r, raises J. -/
theorem zero_rests {X : Type*} [MeasurableSpace X] (m : Measure X) {P rho xi : X → ℝ} {b r : ℝ} (hP : ∀ x, 0 ≤ P x) (h0 : ∀ x, 0 ≤ rho x) (hr : ∀ x, rho x ≤ r) (rp : 0 < r)
    (small : ∀ x, |xi x| < b / r) (size : 0 < m {x | xi x ≠ 0}) (fin : Integrable (fun x => P x + {x | xi x ≠ 0}.indicator (fun _ => b) x + rho x * xi x) m) :
    0 < ∫ x, (P x + {x | xi x ≠ 0}.indicator (fun _ => b) x + rho x * xi x) ∂m := by
  have pos : ∀ x, xi x ≠ 0 → 0 < P x + {x | xi x ≠ 0}.indicator (fun _ => b) x + rho x * xi x := by
    intro x hx
    rw [indicator_of_mem (show x ∈ {x | xi x ≠ 0} from hx)]
    have a : rho x * |xi x| < b := by
      have := (lt_div_iff₀ rp).1 (small x)
      nlinarith [abs_nonneg (xi x), hr x, mul_le_mul_of_nonneg_right (hr x) (abs_nonneg (xi x))]
    have c : -(rho x * |xi x|) ≤ rho x * xi x := by nlinarith [neg_abs_le (xi x), h0 x, mul_le_mul_of_nonneg_left (neg_abs_le (xi x)) (h0 x)]
    linarith [hP x]
  have non : ∀ x, 0 ≤ P x + {x | xi x ≠ 0}.indicator (fun _ => b) x + rho x * xi x := by
    intro x
    by_cases hx : xi x = 0
    · simp [hx, hP x]
    · exact (pos x hx).le
  rw [integral_pos_iff_support_of_nonneg non fin]
  exact size.trans_le (measure_mono fun x hx => (pos x hx).ne')

/-- With form B's stiffness instead of the step zero does not rest: any charge at all makes some small xi pay. -/
theorem twin_stiff_zero_moves {mu rho : ℝ} (hm : 0 < mu) (hr : 0 < rho) : ∀ e > 0, ∃ xi, xi ≠ 0 ∧ |xi| < e ∧ mu ^ 2 * xi ^ 2 / 2 + rho * xi < 0 := by
  intro e he
  set t := min (e / 2) (rho / mu ^ 2) with ht
  have t0 : 0 < t := by positivity
  have t1 : t ≤ rho / mu ^ 2 := min_le_right _ _
  refine ⟨-t, by linarith [t0] |> fun h : (0:ℝ) < t => neg_ne_zero.2 h.ne', by rw [abs_neg, abs_of_pos t0]; exact (min_le_left _ _).trans_lt (by linarith), ?_⟩
  rw [le_div_iff₀ (by positivity)] at t1
  nlinarith

/-- Small waves: w^2 (K2 + A k^2) = c k^2 with c, A > 0. If the cost bends down by K2 < 0, waves longer than sqrt(-K2/A) grow. -/
theorem bent_waves_grow {K2 A c k w2 : ℝ} (hc : 0 < c) (hk : 0 < k) (h : K2 + A * k ^ 2 < 0) (e : w2 * (K2 + A * k ^ 2) = c * k ^ 2) : w2 < 0 := by
  by_contra n
  have : w2 * (K2 + A * k ^ 2) ≤ 0 := mul_nonpos_of_nonneg_of_nonpos (not_lt.1 n) h.le
  have : 0 < c * k ^ 2 := by positivity
  linarith
end HEQ3
#print axioms HEQ3.p_strict
#print axioms HEQ3.end_unique
#print axioms HEQ3.plateau_must_bend
#print axioms HEQ3.zero_rests
#print axioms HEQ3.twin_stiff_zero_moves
#print axioms HEQ3.bent_waves_grow
