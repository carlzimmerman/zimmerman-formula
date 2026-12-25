/-
OCLN_Paper: the other formulas of the paper OCLN (the strength A, the report's plot, motions across the sky, lost fast stars, an outside pull).
Certifies the algebra, not the physics, no measurement and no verdict. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED.
-/
import Mathlib
open Real MeasureTheory Set Filter Topology
namespace OCLN
noncomputable section

/-! ### The strength A, equation (3) -/
/-- A with log s = log sN + A (log sR - log sN); sN Newton's speed, sR the relation's -/
def strength (sN sR s : ℝ) : ℝ := (log s - log sN) / (log sR - log sN)

theorem strength_solves {sN sR s A : ℝ} (hN : 0 < sN) (h : sN < sR) : log s = log sN + A * (log sR - log sN) ↔ A = strength sN sR s := by
  have hd : 0 < log sR - log sN := by linarith [Real.log_lt_log hN h]
  unfold strength
  rw [eq_div_iff hd.ne']
  constructor <;> intro h <;> linarith

/-- 0 is Newton, 1 is the relation, and a faster cluster has a larger A -/
theorem strength_marks {sN sR : ℝ} (hN : 0 < sN) (h : sN < sR) :
    strength sN sR sN = 0 ∧ strength sN sR sR = 1 ∧ StrictMonoOn (strength sN sR) (Ioi 0) := by
  have hd : 0 < log sR - log sN := by linarith [Real.log_lt_log hN h]
  refine ⟨by simp [strength], by unfold strength; exact div_self hd.ne', fun x hx y _ hxy => ?_⟩
  unfold strength
  have := Real.log_lt_log hx hxy
  exact (div_lt_div_iff_of_pos_right hd).2 (by linarith)

/-- clusters of one strength A: how speed goes with mass M and size R when Newton's speed goes as M^(1/2) R^(-1/2) and the relation's as M^(1/4).
So A = 1 gives the slopes 1/4 and 0, A = 0 gives 1/2 and -1/2 -/
theorem strength_slopes {A kN kR M R : ℝ} (h1 : 0 < kN) (h2 : 0 < kR) (hM : 0 < M) (hR : 0 < R) :
    log (kN * M ^ (1 / 2 : ℝ) * R ^ (-(1 / 2) : ℝ)) + A * (log (kR * M ^ (1 / 4 : ℝ)) - log (kN * M ^ (1 / 2 : ℝ) * R ^ (-(1 / 2) : ℝ)))
      = (1 - A) * log kN + A * log kR + (1 / 2 - A / 4) * log M - (1 - A) / 2 * log R := by
  have a := Real.rpow_pos_of_pos hM (1 / 2)
  have b := Real.rpow_pos_of_pos hR (-(1 / 2))
  have c := Real.rpow_pos_of_pos hM (1 / 4)
  rw [Real.log_mul (by positivity) b.ne', Real.log_mul h1.ne' a.ne', Real.log_mul h2.ne' c.ne', Real.log_rpow hM, Real.log_rpow hR, Real.log_rpow hM]
  ring

/-! ### The report's plot, equation (1) -/
def gobs (s R : ℝ) : ℝ := 3 * s ^ 2 / R
def gbar (GM R : ℝ) : ℝ := GM / (2 * R ^ 2)

/-- **the size stands on both axes:** clusters of the same speed and mass but of any sizes line up along gobs ~ sqrt(gbar),
the very slope of the relation at weak pull, whatever their speed is -/
theorem size_on_both_axes {s GM R : ℝ} (hG : 0 < GM) (hR : 0 < R) : gobs s R = 3 * s ^ 2 * √(2 / GM) * √(gbar GM R) := by
  unfold gobs gbar
  rw [mul_assoc, ← Real.sqrt_mul (by positivity), show 2 / GM * (GM / (2 * R ^ 2)) = (1 / R) ^ 2 by field_simp, Real.sqrt_sq (by positivity)]
  ring

/-- the report's own formulas at weak pull: gobs = sqrt(g+ gbar) asks for sigma^2 = sqrt(g+ G M / 2) / 3, no size in it -/
theorem report_deep {s GM R gd : ℝ} (hG : 0 < GM) (hR : 0 < R) (hg : 0 < gd) : gobs s R = √(gd * gbar GM R) ↔ s ^ 2 = √(gd * GM / 2) / 3 := by
  have : √(gd * gbar GM R) = √(gd * GM / 2) / R := by
    unfold gbar
    rw [show gd * (GM / (2 * R ^ 2)) = gd * GM / 2 / R ^ 2 by field_simp, Real.sqrt_div (by positivity), Real.sqrt_sq hR.le]
  rw [this]; unfold gobs
  rw [div_left_inj' hR.ne']
  constructor <;> intro h <;> linarith

/-- and Newton in the report's formulas: sigma^2 = G M / (6 R) -/
theorem report_newton {s GM R : ℝ} (hR : 0 < R) : gobs s R = gbar GM R ↔ s ^ 2 = GM / (6 * R) := by
  unfold gobs gbar
  rw [div_eq_div_iff (by positivity) (by positivity), eq_div_iff (by positivity)]
  constructor
  · intro h
    have : R * (s ^ 2 * (6 * R)) = R * GM := by linear_combination h
    exact mul_left_cancel₀ hR.ne' this
  · intro h; linear_combination R * h

/-! ### Motions across the cluster's own motion -/
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
/-- motion on the sky of a star at distance D in the direction u (a unit vector), with the velocity V: the part of V across the line of sight, over D -/
def onSky (u V : E) (D : ℝ) : E := (1 / D) • (V - inner ℝ V u • u)

/-- **the part across the cluster's own motion does not know the star's depth in the cluster:** along a direction n on the sky (across u) that is also across the cluster's velocity V,
a star with velocity V + v shows v's part alone, at any distance -/
theorem across_part {u V v n : E} {D : ℝ} (hu : inner ℝ u n = 0) (hV : inner ℝ V n = 0) : inner ℝ (onSky u (V + v) D) n = inner ℝ v n / D := by
  unfold onSky
  rw [inner_smul_left, inner_sub_left, inner_smul_left, hu, inner_add_left, hV]
  simp; ring

/-! ### Fast stars lost softly -/
/-- bell curve of two parts of the speed, spread s, not normed -/
def bell (s x y : ℝ) : ℝ := exp (-(x ^ 2 + y ^ 2) / (2 * s ^ 2))

theorem bell_sum {s : ℝ} (hs : 0 < s) : ∫ p : ℝ × ℝ, bell s p.1 p.2 = 2 * π * s ^ 2 := by
  have h : ∀ p : ℝ × ℝ, bell s p.1 p.2 = exp (-(1 / (2 * s ^ 2)) * p.1 ^ 2) * exp (-(1 / (2 * s ^ 2)) * p.2 ^ 2) := by
    intro p; unfold bell; rw [← Real.exp_add]; congr 1; ring
  simp_rw [h]
  rw [Measure.volume_eq_prod, integral_prod_mul (fun x : ℝ => exp (-(1 / (2 * s ^ 2)) * x ^ 2)) (fun x : ℝ => exp (-(1 / (2 * s ^ 2)) * x ^ 2)), integral_gaussian,
    Real.mul_self_sqrt (by have := Real.pi_pos; positivity)]
  field_simp

/-- a list that keeps a star of speed (x, y) with chance exp(-(x^2+y^2)/(2 c^2)) turns a bell of spread s into a bell of spread r, 1/r^2 = 1/s^2 + 1/c^2 -/
theorem soft_loss {s c r : ℝ} (h : 1 / r ^ 2 = 1 / s ^ 2 + 1 / c ^ 2) (x y : ℝ) : bell s x y * bell c x y = bell r x y := by
  unfold bell
  rw [← Real.exp_add]; congr 1
  have e : ∀ t : ℝ, -(x ^ 2 + y ^ 2) / (2 * t ^ 2) = -(x ^ 2 + y ^ 2) / 2 * (1 / t ^ 2) := by intro t; ring
  rw [e, e, e, h]; ring

/-- **and keeps the share (r/s)^2 of the stars** -/
theorem kept_share {s c r : ℝ} (hs : 0 < s) (hr : 0 < r) (h : 1 / r ^ 2 = 1 / s ^ 2 + 1 / c ^ 2) :
    (∫ p : ℝ × ℝ, bell s p.1 p.2 * bell c p.1 p.2) / (∫ p : ℝ × ℝ, bell s p.1 p.2) = (r / s) ^ 2 := by
  simp_rw [soft_loss h]
  rw [bell_sum hs, bell_sum hr]
  have := Real.pi_pos
  field_simp

/-- the paper's numbers: read 0.272 where the relation asks 0.680: 5.2 to 5.3 stars missing for each one listed; at a quarter of the mass (relation's speed down by sqrt 2) 2.1 to 2.2;
a loss width of 0.6 of the spread loses between 0.73 and 0.74 of the stars -/
theorem missing_numbers : (5.2 : ℝ) < (0.680 / 0.272) ^ 2 - 1 ∧ ((0.680 : ℝ) / 0.272) ^ 2 - 1 < 5.3 ∧ (2.1 : ℝ) < (0.680 / 0.272) ^ 2 / 2 - 1 ∧ ((0.680 : ℝ) / 0.272) ^ 2 / 2 - 1 < 2.2 ∧
    (0.73 : ℝ) < 1 / (1 + 0.6 ^ 2) ∧ (1 : ℝ) / (1 + 0.6 ^ 2) < 0.74 := by norm_num

/-! ### An outside pull in MOND, taken in a simple way -/
/-- mu(x) = x/(1+x), the same curve as g^2/(a0+g) = gN; its slope d ln mu / d ln x is 1/(1+x) -/
theorem mu_slope {x : ℝ} (hx : 0 < x) : HasDerivAt (fun x : ℝ => x / (1 + x)) (1 / (1 + x) * (x / (1 + x)) / x) x := by
  refine ((hasDerivAt_id x).div ((hasDerivAt_id x).const_add 1) (by simp only [id]; positivity)).congr_deriv ?_
  simp only [id]; field_simp; ring

/-- pull over Newton's for a small body in an outside pull q (in units of a0): between 1/(mu sqrt(1+L)) and 1/mu, by direction; L = 1/(1+q). These two forms are taken from the literature, not proved here.
For outside pulls of 1.8 to 2.32e-10 and both values of a0 both lie between 1.2 and 1.65 -/
theorem outside_pull {q : ℝ} (h1 : 1.8 / 1.13 ≤ q) (h2 : q ≤ 2.32 / 0.936) : 1.2 < (1 + 1 / q) / √(1 + 1 / (1 + q)) ∧ 1 + 1 / q < 1.65 ∧ (1 + 1 / q) / √(1 + 1 / (1 + q)) ≤ 1 + 1 / q := by
  have hq1 : (1.59 : ℝ) < q := lt_of_lt_of_le (by norm_num) h1
  have hq2 : q < 2.48 := lt_of_le_of_lt h2 (by norm_num)
  have hq : 0 < q := by linarith
  have b : 1 / q < 0.63 := by rw [div_lt_iff₀ hq]; linarith
  have c0 : 0 < 1 / (1 + q) := by positivity
  have p : 0 < 1 / q := by positivity
  have s1 : √(1 + 1 / (1 + q)) < (1 + 1 / q) / 1.2 := by
    rw [Real.sqrt_lt' (by positivity), ← sub_pos]
    have : ((1 + 1 / q) / 1.2) ^ 2 - (1 + 1 / (1 + q)) = (1 + 3 * q + 0.12 * q ^ 2 - 0.44 * q ^ 3) / (1.44 * q ^ 2 * (1 + q)) := by field_simp; ring
    rw [this]
    refine div_pos ?_ (by positivity)
    nlinarith [mul_pos hq hq, mul_pos (mul_pos hq hq) (sub_pos.2 hq2), mul_pos hq (sub_pos.2 hq2)]
  have s0 : 1 ≤ √(1 + 1 / (1 + q)) := by rw [Real.one_le_sqrt]; linarith
  refine ⟨?_, by linarith, div_le_self (by linarith) s0⟩
  rw [lt_div_iff₀ (by linarith)]
  rw [lt_div_iff₀ (by norm_num)] at s1
  linarith

end
end OCLN
