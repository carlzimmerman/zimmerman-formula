/-
CIRN_Disc: what a turning disc of satellites shows on the sky (paper CIRN, "In plain words" and sections 3 and 4).
Certifies the mathematics only: no measurement, no simulated sky, no fit and no verdict. Taken as given: satellites on a disc go round in circles about its axis, all in the same sense, and the axis points
in a random direction on the sky. From `turned_pair` on the places on the sky are held fixed and only the axis is turned: that is the paper's second way of building discs. A place on the sky is a complex number (kpc from the big galaxy); angles are in radians unless a name says degrees.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED.
-/
import Mathlib
open Real MeasureTheory Set Matrix
namespace CIRN
noncomputable section

theorem neg_scale {A x : ℝ} (h : 0 < A) : A * x < 0 ↔ x < 0 := by
  rw [← not_le, ← not_le, not_iff_not]; exact mul_nonneg_iff_of_pos_left h

/-! ### A disc seen from any side -/
/-- speed along the line of sight n of a satellite at r that circles about the axis z at the rate om -/
def los (n z r : Fin 3 → ℝ) (om : ℝ) : ℝ := n ⬝ᵥ (om • (z ⨯₃ r))
/-- the direction on the sky at right angles to the axis of the disc as seen -/
def across (n z : Fin 3 → ℝ) : Fin 3 → ℝ := n ⨯₃ z
/-- the place on the sky: r without its part along the line of sight n (n of length 1) -/
def onSky (n r : Fin 3 → ℝ) : Fin 3 → ℝ := r - (n ⬝ᵥ r) • n

/-- the direction `across` does lie on the sky -/
theorem across_on_sky (n z : Fin 3 → ℝ) : n ⬝ᵥ across n z = 0 := dot_self_cross n z

/-- The speed towards or away from us depends only on where a satellite stands to one side of a line through the big galaxy. -/
theorem los_eq (n z r : Fin 3 → ℝ) (om : ℝ) : los n z r om = om * (across n z ⬝ᵥ onSky n r) := by
  have h : n ⬝ᵥ (z ⨯₃ r) = across n z ⬝ᵥ r := by
    rw [triple_product_permutation, triple_product_permutation, dotProduct_comm]; rfl
  have h0 : across n z ⬝ᵥ n = 0 := by rw [dotProduct_comm]; exact across_on_sky n z
  unfold los onSky
  rw [dotProduct_smul, dotProduct_sub, dotProduct_smul, h0, h]
  simp

/-- "Seen from the side, those on the left would come towards us while those on the right went away." -/
theorem one_side_goes {om : ℝ} (h : 0 < om) (n z r : Fin 3 → ℝ) :
    (0 < los n z r om ↔ 0 < across n z ⬝ᵥ onSky n r) ∧ (los n z r om < 0 ↔ across n z ⬝ᵥ onSky n r < 0) := by
  rw [los_eq]
  exact ⟨mul_pos_iff_of_pos_left h, neg_scale h⟩

/-- Two satellites of one disc that stand exactly opposite on the sky, at any distances and with any two rates of turning, go against each other (unless they stand on the axis as seen, where neither comes nor goes). -/
theorem opposite_against {n z r s : Fin 3 → ℝ} {om om' c : ℝ} (h : 0 < om) (h' : 0 < om') (hc : 0 < c) (hs : onSky n s = -c • onSky n r) (hr : los n z r om ≠ 0) :
    los n z r om * los n z s om' < 0 := by
  have e : los n z s om' = -(om' * c / om) * los n z r om := by
    rw [los_eq, los_eq, hs, dotProduct_smul]; field_simp; simp
  rw [e]
  have h1 : 0 < los n z r om ^ 2 := by positivity
  have h2 : 0 < om' * c / om := by positivity
  nlinarith

/-! ### The axis in a random direction on the sky -/
/-- how far the place x lies along the direction psi on the sky; its sign says on which side of the axis a satellite stands, and so whether it comes or goes -/
def side (x : ℂ) (psi : ℝ) : ℝ := x.re * cos psi + x.im * sin psi
/-- share of all directions psi, all round, for which P holds -/
def chance (P : ℝ → Prop) : ℝ := (∫ psi in (0 : ℝ)..2 * π, {psi | P psi}.indicator (fun _ => (1 : ℝ)) psi) / (2 * π)
/-- how far two places are from standing exactly opposite, in degrees: 0 is opposite, 180 the same direction -/
def off (x y : ℂ) : ℝ := 180 - InnerProductGeometry.angle x y * (180 / π)

theorem side_mul (x q : ℂ) (psi : ℝ) : side (x * q) psi = ‖x‖ * ‖q‖ * cos (x.arg + q.arg - psi) := by
  have h1 := Complex.norm_mul_cos_arg x; have h2 := Complex.norm_mul_sin_arg x; have h3 := Complex.norm_mul_cos_arg q; have h4 := Complex.norm_mul_sin_arg q
  unfold side
  rw [Complex.mul_re, Complex.mul_im, cos_sub, cos_add, sin_add, ← h1, ← h2, ← h3, ← h4]
  ring

theorem side_polar (x : ℂ) (psi : ℝ) : side x psi = ‖x‖ * cos (x.arg - psi) := by
  have := side_mul x 1 psi
  simpa using this

/-- a full turn may start anywhere -/
theorem turn_shift {P Q : ℝ → Prop} (hP : ∀ t, P (t + 2 * π) ↔ P t) (c : ℝ) (h : ∀ s, P (s + c) ↔ Q s) : chance P = chance Q := by
  unfold chance
  congr 1
  have p : Function.Periodic ({psi | P psi}.indicator (fun _ => (1 : ℝ))) (2 * π) := by
    intro t
    by_cases q : P t
    · rw [indicator_of_mem (show t + 2 * π ∈ {psi | P psi} from (hP t).2 q), indicator_of_mem (show t ∈ {psi | P psi} from q)]
    · rw [indicator_of_notMem (show t + 2 * π ∉ {psi | P psi} from fun k => q ((hP t).1 k)), indicator_of_notMem (show t ∉ {psi | P psi} from q)]
  have a := p.intervalIntegral_add_eq 0 c
  rw [zero_add] at a
  rw [a, show c + 2 * π = 2 * π + c by ring, show (∫ x in c..2 * π + c, {psi | P psi}.indicator (fun _ => (1 : ℝ)) x) = ∫ x in (0 + c)..2 * π + c, {psi | P psi}.indicator (fun _ => (1 : ℝ)) x by rw [zero_add],
    ← intervalIntegral.integral_comp_add_right]
  refine intervalIntegral.integral_congr fun s _ => ?_
  by_cases q : Q s
  · rw [indicator_of_mem (show s + c ∈ {psi | P psi} from (h s).2 q), indicator_of_mem (show s ∈ {psi | Q psi} from q)]
  · rw [indicator_of_notMem (show s + c ∉ {psi | P psi} from fun k => q ((h s).1 k)), indicator_of_notMem (show s ∉ {psi | Q psi} from q)]

/-- a condition that holds just on a known piece B of the turn holds for the share |B|/(2 pi) of it -/
theorem chance_of {P : ℝ → Prop} {B : Set ℝ} (hB : MeasurableSet B) (h : ∀ s ∈ Ioo 0 (2 * π), (P s ↔ s ∈ B)) (hs : B ⊆ Ioc 0 (2 * π)) : chance P = volume.real B / (2 * π) := by
  unfold chance
  congr 1
  have two : (0 : ℝ) ≤ 2 * π := by positivity
  rw [intervalIntegral.integral_congr_Ioo_of_le (g := B.indicator (fun _ => (1 : ℝ))) two ?_, intervalIntegral.integral_of_le two, setIntegral_indicator hB, inter_eq_right.2 hs]
  · simp
  · intro s q
    by_cases k : s ∈ B
    · rw [indicator_of_mem k, indicator_of_mem (show s ∈ {psi | P psi} from (h s q).2 k)]
    · rw [indicator_of_notMem k, indicator_of_notMem (show s ∉ {psi | P psi} from fun z => k ((h s q).1 z))]

theorem sin_neg_second_half {s : ℝ} (h1 : π < s) (h2 : s < 2 * π) : sin s < 0 := by
  have := sin_pos_of_pos_of_lt_pi (x := s - π) (by linarith) (by linarith)
  rw [sin_sub_pi] at this
  linarith

theorem sine_pair {d : ℝ} (h0 : 0 ≤ d) (h1 : d ≤ π) : chance (fun s => sin s * sin (s - d) < 0) = d / π := by
  have hpi := pi_pos
  rw [chance_of (B := Ioo 0 d ∪ Ioo π (π + d)) (measurableSet_Ioo.union measurableSet_Ioo)]
  · rw [measureReal_union (Set.disjoint_left.2 fun x a b => by have := a.2; have := b.1; linarith) measurableSet_Ioo measure_Ioo_lt_top.ne measure_Ioo_lt_top.ne, Real.volume_real_Ioo_of_le h0, Real.volume_real_Ioo_of_le (by linarith)]
    field_simp; ring
  · intro s hs
    obtain ⟨a, b⟩ := hs
    constructor
    · intro q
      by_contra k
      simp only [mem_union, mem_Ioo, not_or, not_and, not_lt] at k
      obtain ⟨k1, k2⟩ := k
      have k1 := k1 a
      rcases le_or_gt s π with c | c
      · have := sin_nonneg_of_nonneg_of_le_pi a.le c
        have := sin_nonneg_of_nonneg_of_le_pi (x := s - d) (by linarith) (by linarith)
        nlinarith
      · have k2 := k2 c
        have u := sin_neg_second_half c b
        have v : sin (s - d) ≤ 0 := by
          have := sin_nonneg_of_nonneg_of_le_pi (x := s - d - π) (by linarith) (by linarith)
          rw [sin_sub_pi] at this; linarith
        nlinarith
    · rintro (⟨-, k⟩ | ⟨k1, k2⟩)
      · have u := sin_pos_of_pos_of_lt_pi a (by linarith)
        have v := sin_neg_of_neg_of_neg_pi_lt (x := s - d) (by linarith) (by linarith)
        exact mul_neg_of_pos_of_neg u v
      · have u := sin_neg_second_half k1 b
        have v := sin_pos_of_pos_of_lt_pi (x := s - d) (by linarith) (by linarith)
        exact mul_neg_of_neg_of_pos u v
  · rintro s (⟨a, b⟩ | ⟨a, b⟩) <;> constructor <;> linarith

/-- Two satellites at fixed places on the sky, turning about an axis that points in a random direction on the sky, stand on different sides of it, and so go against each other, with the chance (angle between them)/pi, whatever their distances.
This is not the chance for two satellites that truly lie on one thin disc seen from a random side: those crowd along the disc's long axis as seen, and near opposite they go against each other more often (the paper's first way; no theorem here covers it, see cirn_disc_view.py). -/
theorem turned_pair {x y : ℂ} (hx : x ≠ 0) (hy : y ≠ 0) : chance (fun psi => side x psi * side y psi < 0) = InnerProductGeometry.angle x y / π := by
  have nx : 0 < ‖x‖ := norm_pos_iff.2 hx
  have ny : 0 < ‖y / x‖ := norm_pos_iff.2 (div_ne_zero hy hx)
  have e : ∀ psi, side y psi = ‖x‖ * ‖y / x‖ * cos (x.arg + (y / x).arg - psi) := fun psi => by rw [← side_mul, mul_div_cancel₀ y hx]
  have ang : InnerProductGeometry.angle x y = |(y / x).arg| := by rw [InnerProductGeometry.angle_comm, Complex.angle_eq_abs_arg hy hx]
  have per : ∀ t, (side x (t + 2 * π) * side y (t + 2 * π) < 0 ↔ side x t * side y t < 0) := fun t => by simp [side]
  have b1 := Complex.neg_pi_lt_arg (y / x)
  have b2 := Complex.arg_le_pi (y / x)
  have sg : ∀ {A u v : ℝ}, 0 < A → (A * (u * v) < 0 ↔ u * v < 0) := fun h => neg_scale h
  rcases le_total 0 (y / x).arg with q | q
  · rw [ang, abs_of_nonneg q, ← sine_pair q b2]
    refine turn_shift per (x.arg - π / 2) fun s => ?_
    rw [side_polar, e, show x.arg - (s + (x.arg - π / 2)) = π / 2 - s by ring, show x.arg + (y / x).arg - (s + (x.arg - π / 2)) = π / 2 - (s - (y / x).arg) by ring, cos_pi_div_two_sub, cos_pi_div_two_sub,
      show ‖x‖ * sin s * (‖x‖ * ‖y / x‖ * sin (s - (y / x).arg)) = (‖x‖ * (‖x‖ * ‖y / x‖)) * (sin s * sin (s - (y / x).arg)) by ring]
    exact sg (by positivity)
  · rw [ang, abs_of_nonpos q, ← sine_pair (neg_nonneg.2 q) (by linarith)]
    refine turn_shift per (x.arg + (y / x).arg - π / 2) fun s => ?_
    rw [side_polar, e, show x.arg - (s + (x.arg + (y / x).arg - π / 2)) = π / 2 - (s - -(y / x).arg) by ring, show x.arg + (y / x).arg - (s + (x.arg + (y / x).arg - π / 2)) = π / 2 - s by ring, cos_pi_div_two_sub, cos_pi_div_two_sub,
      show ‖x‖ * sin (s - -(y / x).arg) * (‖x‖ * ‖y / x‖ * sin s) = (‖x‖ * (‖x‖ * ‖y / x‖)) * (sin s * sin (s - -(y / x).arg)) by ring]
    exact sg (by positivity)

/-- The same in degrees, as the programs use it: at the angle a from exactly opposite the chance is 1 - a/180. -/
theorem turned_pair_degrees {x y : ℂ} (hx : x ≠ 0) (hy : y ≠ 0) : chance (fun psi => side x psi * side y psi < 0) = 1 - off x y / 180 := by
  rw [turned_pair hx hy]; unfold off; have := pi_pos; field_simp; ring

/-- A satellite of the disc and a companion that does not belong to it, whatever its speed v: one half. -/
theorem mixed_pair {x : ℂ} (hx : x ≠ 0) {v : ℝ} (hv : v ≠ 0) : chance (fun psi => side x psi * v < 0) = 1 / 2 := by
  have nx : 0 < ‖x‖ := norm_pos_iff.2 hx
  have hpi := pi_pos
  have per : ∀ t, (side x (t + 2 * π) * v < 0 ↔ side x t * v < 0) := fun t => by simp [side]
  have k : ∀ s, (side x (s + (x.arg - π / 2)) * v < 0 ↔ sin s * v < 0) := fun s => by
    rw [side_polar, show x.arg - (s + (x.arg - π / 2)) = π / 2 - s by ring, cos_pi_div_two_sub, mul_assoc]
    exact neg_scale nx
  rw [turn_shift per _ k]
  rcases lt_or_gt_of_ne hv with q | q
  · rw [chance_of (B := Ioo 0 π) measurableSet_Ioo, Real.volume_real_Ioo_of_le hpi.le]
    · field_simp; ring
    · rintro s ⟨a, b⟩
      constructor
      · intro z
        refine ⟨a, ?_⟩
        by_contra c
        have : sin s ≤ 0 := by
          have := sin_nonneg_of_nonneg_of_le_pi (x := s - π) (by linarith) (by linarith)
          rw [sin_sub_pi] at this; linarith
        nlinarith
      · rintro ⟨-, c⟩
        exact mul_neg_of_pos_of_neg (sin_pos_of_pos_of_lt_pi a c) q
    · rintro s ⟨a, b⟩; constructor <;> linarith
  · rw [chance_of (B := Ioo π (2 * π)) measurableSet_Ioo, Real.volume_real_Ioo_of_le (by linarith)]
    · field_simp; ring
    · rintro s ⟨a, b⟩
      constructor
      · intro z
        refine ⟨?_, b⟩
        by_contra c
        have := sin_nonneg_of_nonneg_of_le_pi a.le (not_lt.1 c)
        nlinarith
      · rintro ⟨c, -⟩
        exact mul_neg_of_neg_of_pos (sin_neg_second_half c b) q
    · rintro s ⟨a, b⟩; constructor <;> linarith

end
end CIRN
