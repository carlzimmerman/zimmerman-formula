import Mathlib

/-!
# RCL1: the rules that passed the final check, in Lean

2026-12-31. The page of rules is `closure_2026_12_29/LTF1_the_final_check/RULES.md`
(the law of LTS3 as two programs ran it; both sets, P and J, were graded a clean pass).
This file writes the mathematics of that page down and proves what follows from it.

What Lean certifies here: that the statements below follow from the rules as written.
What it can not certify: that the rules are true of nature, that the programs obey them,
or that the rules follow from one action. The rules are INPUT, set by hand; kappa = 1/2 and
5.41 are FITTED. The law at rest is certified apart, in `closure_2026_12_30/GC1_gravity_certificate`.

Numbers of the page are written as fractions: 0.85 = 17/20, eps = 3/1000, b = 752/10000,
D0 = 740741/10000000.

RCL1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
-/

namespace RCL1

noncomputable section

/-! ## 0. Two helpers on division -/

private lemma div_le_of {D D0 c : ℝ} (hD0 : 0 < D0) (h : D ≤ c * D0) : D / D0 ≤ c := by
  have hne : D0 ≠ 0 := hD0.ne'
  have hq : D / D0 * D0 = D := by field_simp
  by_contra hc
  push_neg at hc
  nlinarith [mul_lt_mul_of_pos_right hc hD0]

private lemma le_div_of {D D0 c : ℝ} (hD0 : 0 < D0) (h : c * D0 ≤ D) : c ≤ D / D0 := by
  have hne : D0 ≠ 0 := hD0.ne'
  have hq : D / D0 * D0 = D := by field_simp
  by_contra hc
  push_neg at hc
  nlinarith [mul_lt_mul_of_pos_right hc hD0]

/-! ## 1. The law's curve and its root (RULES.md, sections 2 and 5)

`E` is the whole pull and `D` the pull of the cold charge, both over a0.
The page's curve is `D = E/(1+E) + eps E`. -/

/-- The cold field that goes with a whole pull `E`. -/
def curve (eps E : ℝ) : ℝ := E / (1 + E) + eps * E

/-- "The positive root of D = E/(1+E) + eps E", written out. -/
def root (eps D : ℝ) : ℝ :=
  (-(1 + eps - D) + Real.sqrt ((1 + eps - D) ^ 2 + 4 * eps * D)) / (2 * eps)

private lemma root_aux {eps D : ℝ} (he : 0 < eps) (hD : 0 ≤ D) :
    ∃ s : ℝ, 0 ≤ s ∧ s ^ 2 = (1 + eps - D) ^ 2 + 4 * eps * D ∧
      2 * eps * root eps D = s - (1 + eps - D) := by
  refine ⟨Real.sqrt ((1 + eps - D) ^ 2 + 4 * eps * D), Real.sqrt_nonneg _, Real.sq_sqrt ?_, ?_⟩
  · nlinarith [mul_nonneg he.le hD, sq_nonneg (1 + eps - D)]
  · have hne : (2 * eps) ≠ 0 := by positivity
    unfold root
    first | (field_simp; ring) | field_simp

/-- The root is never negative. -/
theorem root_nonneg {eps D : ℝ} (he : 0 < eps) (hD : 0 ≤ D) : 0 ≤ root eps D := by
  obtain ⟨s, hs0, hs2, hr⟩ := root_aux he hD
  have hx : (1 + eps - D) ≤ s := by
    by_contra h
    push_neg at h
    nlinarith [mul_pos (sub_pos.mpr h) (show (0:ℝ) < (1 + eps - D) + s by linarith),
      mul_nonneg he.le hD]
  by_contra h
  push_neg at h
  nlinarith [mul_pos he (neg_pos.mpr h)]

/-- The root lies on the curve. -/
theorem curve_root {eps D : ℝ} (he : 0 < eps) (hD : 0 ≤ D) : curve eps (root eps D) = D := by
  obtain ⟨s, hs0, hs2, hr⟩ := root_aux he hD
  have hE0 : 0 ≤ root eps D := root_nonneg he hD
  have hs : s = 2 * eps * root eps D + (1 + eps - D) := by linarith
  have h2 : (2 * eps * root eps D + (1 + eps - D)) ^ 2 = (1 + eps - D) ^ 2 + 4 * eps * D := by
    rw [← hs]; exact hs2
  have h3 : eps * (eps * root eps D ^ 2 + (1 + eps - D) * root eps D - D) = 0 := by
    linear_combination (1 / 4) * h2
  have hq : eps * root eps D ^ 2 + (1 + eps - D) * root eps D - D = 0 := by
    rcases mul_eq_zero.mp h3 with h | h
    · exact absurd h he.ne'
    · exact h
  have h1 : (1 + root eps D) ≠ 0 := by intro h; linarith
  unfold curve
  rw [div_add' _ _ _ h1, div_eq_iff h1]
  linear_combination hq

/-- On whole pulls that are not negative the curve rises strictly. -/
theorem curve_strictMonoOn {eps : ℝ} (he : 0 < eps) : StrictMonoOn (curve eps) (Set.Ici 0) := by
  intro x hx y hy hxy
  have hx0 : (0:ℝ) ≤ x := hx
  have hy0 : (0:ℝ) ≤ y := hy
  have h1x : (1 + x) ≠ 0 := by intro h; linarith
  have h1y : (1 + y) ≠ 0 := by intro h; linarith
  have h1 : y / (1 + y) - x / (1 + x) = (y - x) / ((1 + x) * (1 + y)) := by
    first | (field_simp; ring) | field_simp
  have h2 : 0 < (y - x) / ((1 + x) * (1 + y)) :=
    div_pos (by linarith) (mul_pos (by linarith) (by linarith))
  show x / (1 + x) + eps * x < y / (1 + y) + eps * y
  nlinarith [mul_pos he (sub_pos.mpr hxy)]

/-- So the root is the only pull, not negative, that lies on the curve: the page's
"positive root" names one number and no other. -/
theorem root_unique {eps D E : ℝ} (he : 0 < eps) (hD : 0 ≤ D) (hE : 0 ≤ E)
    (h : curve eps E = D) : E = root eps D :=
  (curve_strictMonoOn he).injOn (Set.mem_Ici.mpr hE) (Set.mem_Ici.mpr (root_nonneg he hD))
    (h.trans (curve_root he hD).symm)

/-- The stars' pull that goes with a whole pull `E` on the curve (section 5: E - D = g). -/
theorem stars_pull {eps E : ℝ} (hE : 0 ≤ E) :
    (E - curve eps E) * (1 + E) = E ^ 2 - eps * E * (1 + E) := by
  have h1 : (1 + E) ≠ 0 := by intro h; linarith
  unfold curve
  first | (field_simp; ring) | field_simp

/-- With eps = 0 the curve is the law of form B, g (1 + E) = E^2 in units of a0. -/
theorem formB_at_zero_eps {E : ℝ} (hE : 0 ≤ E) : (E - curve 0 E) * (1 + E) = E ^ 2 := by
  rw [stars_pull hE]; ring

/-- The floor D0 meets the curve (without eps) at E1 = D0/(1 - D0), the page's edge. -/
theorem floor_meets_curve {D0 : ℝ} (h : D0 < 1) : curve 0 (D0 / (1 - D0)) = D0 := by
  have h1 : (1 - D0) ≠ 0 := by intro h'; linarith
  have h2 : 1 + D0 / (1 - D0) = 1 / (1 - D0) := by
    first | (field_simp; ring) | field_simp
  have h3 : (1 + D0 / (1 - D0)) ≠ 0 := by rw [h2]; exact one_div_ne_zero h1
  unfold curve
  rw [zero_mul, add_zero, div_eq_iff h3, h2]
  first | (field_simp; ring) | field_simp

/-! ## 2. The push (section 2) -/

/-- "E(D) = 0 for D up to D0; above, the smaller of (D - D0)/eps and the positive root." -/
def push (D0 eps D : ℝ) : ℝ := if D ≤ D0 then 0 else min ((D - D0) / eps) (root eps D)

theorem push_floor {D0 eps D : ℝ} (h : D ≤ D0) : push D0 eps D = 0 := by
  unfold push; rw [if_pos h]

/-- The push is never negative. -/
theorem push_nonneg {D0 eps D : ℝ} (he : 0 < eps) (hD0 : 0 ≤ D0) : 0 ≤ push D0 eps D := by
  unfold push
  split_ifs with h
  · exact le_refl 0
  · push_neg at h
    exact le_min (div_nonneg (by linarith) he.le) (root_nonneg he (by linarith))

/-- No jump at the floor: just above D0 the push is at most (D - D0)/eps. -/
theorem push_le_ramp {D0 eps D : ℝ} (h : D0 < D) : push D0 eps D ≤ (D - D0) / eps := by
  unfold push; rw [if_neg (not_le.mpr h)]; exact min_le_left _ _

/-- The push never exceeds the law's root. -/
theorem push_le_root {D0 eps D : ℝ} (he : 0 < eps) (hD : 0 ≤ D) :
    push D0 eps D ≤ root eps D := by
  unfold push
  split_ifs with h
  · exact root_nonneg he hD
  · exact min_le_right _ _

/-- Where the root is the smaller of the two, the push lies on the law's curve. -/
theorem push_on_curve {D0 eps D : ℝ} (he : 0 < eps) (hD0 : 0 ≤ D0) (h : D0 < D)
    (hr : root eps D ≤ (D - D0) / eps) : curve eps (push D0 eps D) = D := by
  unfold push
  rw [if_neg (not_le.mpr h), min_eq_right hr]
  exact curve_root he (by linarith)

/-! ## 3. The wall (section 2): S = t^2 (3 - 2t), t = 2D/D0 - 1 cut to 0..1 -/

def ramp (D0 D : ℝ) : ℝ := max 0 (min 1 (2 * D / D0 - 1))

def wall (D0 D : ℝ) : ℝ := ramp D0 D ^ 2 * (3 - 2 * ramp D0 D)

theorem ramp_mem (D0 D : ℝ) : 0 ≤ ramp D0 D ∧ ramp D0 D ≤ 1 :=
  ⟨le_max_left _ _, max_le zero_le_one (min_le_left _ _)⟩

/-- The wall lies between 0 and 1. -/
theorem wall_mem (D0 D : ℝ) : 0 ≤ wall D0 D ∧ wall D0 D ≤ 1 := by
  obtain ⟨h0, h1⟩ := ramp_mem D0 D
  unfold wall
  constructor
  · exact mul_nonneg (sq_nonneg _) (by linarith)
  · nlinarith [mul_nonneg (sq_nonneg (1 - ramp D0 D))
      (show (0:ℝ) ≤ 1 + 2 * ramp D0 D by linarith)]

/-- No wall below half the floor. -/
theorem wall_zero {D0 D : ℝ} (hD0 : 0 < D0) (h : D ≤ D0 / 2) : wall D0 D = 0 := by
  have h1 : D / D0 ≤ 1 / 2 := div_le_of hD0 (by linarith)
  have hc : 2 * D / D0 = 2 * (D / D0) := by ring
  have h2 : 2 * D / D0 - 1 ≤ 0 := by linarith
  have h3 : ramp D0 D = 0 := max_eq_left ((min_le_right _ _).trans h2)
  unfold wall
  rw [h3]; ring

/-- The wall is whole from the floor upward. -/
theorem wall_one {D0 D : ℝ} (hD0 : 0 < D0) (h : D0 ≤ D) : wall D0 D = 1 := by
  have h1 : 1 ≤ D / D0 := le_div_of hD0 (by linarith)
  have hc : 2 * D / D0 = 2 * (D / D0) := by ring
  have h2 : 1 ≤ 2 * D / D0 - 1 := by linarith
  have h3 : ramp D0 D = 1 := by
    unfold ramp
    rw [min_eq_left h2]
    exact max_eq_right zero_le_one
  unfold wall
  rw [h3]; ring

/-- Between half the floor and the floor the wall is the page's polynomial. -/
theorem wall_on_ramp {D0 D : ℝ} (hD0 : 0 < D0) (h1 : D0 / 2 ≤ D) (h2 : D ≤ D0) :
    wall D0 D = (2 * D / D0 - 1) ^ 2 * (3 - 2 * (2 * D / D0 - 1)) := by
  have ha : 1 / 2 ≤ D / D0 := le_div_of hD0 (by linarith)
  have hb : D / D0 ≤ 1 := div_le_of hD0 (by linarith)
  have hc : 2 * D / D0 = 2 * (D / D0) := by ring
  have h3 : ramp D0 D = 2 * D / D0 - 1 := by
    unfold ramp
    rw [min_eq_right (by linarith), max_eq_right (by linarith)]
  unfold wall
  rw [h3]

/-- The page's slope of the wall, "b S'(D) = 12 b t (1 - t)/D0", without the b. -/
theorem wall_slope (D0 D : ℝ) (hD0 : D0 ≠ 0) :
    HasDerivAt (fun y : ℝ => (2 * y / D0 - 1) ^ 2 * (3 - 2 * (2 * y / D0 - 1)))
      (12 * (2 * D / D0 - 1) * (1 - (2 * D / D0 - 1)) / D0) D := by
  have ht : HasDerivAt (fun y : ℝ => 2 * y / D0 - 1) (2 / D0) D := by
    have h := (((hasDerivAt_id' D).const_mul 2).div_const D0).sub_const 1
    simpa using h
  have hp := (ht.pow 2).mul ((ht.const_mul 2).const_sub 3)
  refine hp.congr_deriv ?_
  first
    | (norm_num; field_simp; ring)
    | (simp; field_simp; ring)
    | (field_simp; ring)

/-- The slope of the wall is largest in the middle of the ramp: 12 t (1 - t) is at most 3. -/
theorem wall_slope_le (t : ℝ) : 12 * t * (1 - t) ≤ 3 := by
  nlinarith [sq_nonneg (2 * t - 1)]

/-! ## 4. Who may join what (section 3) -/

inductive Halo
  | galaxy
  | cluster

/-- "Only a bit that the galaxy holds may join the galaxy. Only a bit that it does not hold
may join the cluster." -/
def mayJoin (held : Prop) : Halo → Prop
  | Halo.galaxy => held
  | Halo.cluster => ¬ held

/-- Every bit may join one of the two halos and never both. -/
theorem mayJoin_exactly_one (held : Prop) :
    (mayJoin held Halo.galaxy ∧ ¬ mayJoin held Halo.cluster) ∨
      (¬ mayJoin held Halo.galaxy ∧ mayJoin held Halo.cluster) := by
  by_cases h : held <;> simp [mayJoin, h]

/-! ## 5. Meetings (section 4)

`w` is the speed of one bit against the other; all cold bits weigh the same, so a pair has
`w^2/4` for each unit of one bit's mass. -/

/-- Rules 2 and 5, a broken bit settles: `w'^2 = (0.85 w)^2 - 4 max(H, 0)`. -/
def healSq (w H : ℝ) : ℝ := (17 / 20 * w) ^ 2 - 4 * max H 0

/-- Rules 4 and 8, calm bits break: `w'^2 = w^2 - 4 cost`. -/
def breakSq (w cost : ℝ) : ℝ := w ^ 2 - 4 * cost

/-- Settling keeps the books: motion before = motion after + height paid + lost warmth. -/
theorem heal_books (w H : ℝ) :
    w ^ 2 / 4 = healSq w H / 4 + max H 0 + (1 - (17 / 20 : ℝ) ^ 2) * w ^ 2 / 4 := by
  unfold healSq; ring

/-- The warmth lost in settling is never negative. -/
theorem heal_warmth_nonneg (w : ℝ) : 0 ≤ (1 - (17 / 20 : ℝ) ^ 2) * w ^ 2 / 4 := by
  nlinarith [sq_nonneg w]

/-- Settling never speeds a pair up. -/
theorem heal_slower (w H : ℝ) : healSq w H ≤ w ^ 2 := by
  unfold healSq
  nlinarith [le_max_right H 0, sq_nonneg w]

/-- Breaking keeps the books exactly: motion before = motion after + the cost. -/
theorem break_books (w cost : ℝ) : w ^ 2 / 4 = breakSq w cost / 4 + cost := by
  unfold breakSq; ring

/-- "If w^2/4 < cost: nothing": breaking happens exactly when the new speed is real. -/
theorem break_allowed (w cost : ℝ) : cost ≤ w ^ 2 / 4 ↔ 0 ≤ breakSq w cost := by
  unfold breakSq
  constructor <;> intro h <;> linarith

/-- Breaking never speeds a pair up, the cost being a sum of `max(-H, 0)`. -/
theorem break_slower {w cost : ℝ} (hc : 0 ≤ cost) : breakSq w cost ≤ w ^ 2 := by
  unfold breakSq; linarith

/-- A touch, `w' = 0.85 w`, never speeds a pair up. -/
theorem touch_slower (w : ℝ) : (17 / 20 * w) ^ 2 ≤ w ^ 2 := by
  nlinarith [sq_nonneg w]

/-- "The pair's mean velocity stays": whatever the new speed `c` along `n`, two bits of the
same weight keep the sum of their velocities. -/
theorem meeting_keeps_momentum {V : Type*} [AddCommGroup V] [Module ℝ V] (v1 v2 n : V) (c : ℝ) :
    ((1 / 2 : ℝ) • (v1 + v2) + c • n) + ((1 / 2 : ℝ) • (v1 + v2) - c • n) = v1 + v2 := by
  rw [add_add_sub_cancel, ← add_smul]
  norm_num

/-- The odds of a meeting in a time step, with `x = k rho h`. -/
def odds (x : ℝ) : ℝ := 1 - Real.exp (-x)

/-- The odds are odds. -/
theorem odds_mem {x : ℝ} (hx : 0 ≤ x) : 0 ≤ odds x ∧ odds x < 1 := by
  unfold odds
  have h1 : Real.exp (-x) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
  have h2 : 0 < Real.exp (-x) := Real.exp_pos _
  constructor <;> linarith

/-- "Every 4 million years or oftener": two short steps give the odds of the long one, so
the rule does not depend on how the time is cut. -/
theorem odds_add (x y : ℝ) : odds (x + y) = 1 - (1 - odds x) * (1 - odds y) := by
  unfold odds
  rw [neg_add, Real.exp_add]
  ring

/-! ## 6. Set J: the shape a cold part remembers (section 6)

`a c d` are the entries of `H`, the part of the shape across the direction from the middle;
`q` and `hnn` as on the page. -/

/-- The page's `S^2`. -/
def strainSq (a c d q hnn : ℝ) : ℝ :=
  ((a + d) ^ 2 - 4 * (a * d - c ^ 2)) / (8 * (a * d - c ^ 2)) + q / (2 * (hnn - q))

/-- A fresh shape, h = 1, carries no shape energy. -/
theorem strain_fresh : strainSq 1 0 1 0 1 = 0 := by
  unfold strainSq; norm_num

/-- For a proper shape (`det H > 0`, `q ≥ 0`, `h_nn > q`) the shape energy is never negative. -/
theorem strain_nonneg {a c d q hnn : ℝ} (hdet : 0 < a * d - c ^ 2) (hq : 0 ≤ q)
    (hs : 0 < hnn - q) : 0 ≤ strainSq a c d q hnn := by
  unfold strainSq
  exact add_nonneg
    (div_nonneg (by nlinarith [sq_nonneg (a - d), sq_nonneg c]) (by linarith))
    (div_nonneg hq (by linarith))

/-- "A body that turns as a whole gains no shape energy": for a pure turning (`L^T = -L`)
the flow `dh/dt = -(L^T h + h L)` leaves a fresh shape as it is. -/
theorem turning_keeps_fresh_shape {n : ℕ} (L : Matrix (Fin n) (Fin n) ℝ)
    (hL : L.transpose = -L) : -(L.transpose * 1 + 1 * L) = 0 := by
  rw [hL]; simp

/-! ## 7. The page's numbers -/

def pageD0 : ℝ := 740741 / 10000000

def pageEps : ℝ := 3 / 1000

def pageB : ℝ := 752 / 10000

/-- The page's numbers meet the conditions the theorems above ask for (and those of GC1). -/
theorem page_numbers : 0 < pageEps ∧ pageEps < pageD0 ∧ pageD0 < 1 ∧ 0 < pageB := by
  unfold pageEps pageD0 pageB; norm_num

/-- The page's edge, E1 = D0/(1 - D0), is 0.08 to one part in a million. -/
theorem page_edge : (2 / 25 : ℝ) ≤ pageD0 / (1 - pageD0) ∧
    pageD0 / (1 - pageD0) < 2 / 25 + 1 / 1000000 := by
  unfold pageD0; constructor <;> norm_num

/-- The wall's push back is strongest in the middle of the ramp, 3 b / D0, about 3.05 a0. -/
theorem page_wall_peak : (304 / 100 : ℝ) < 3 * pageB / pageD0 ∧ 3 * pageB / pageD0 < 305 / 100 := by
  unfold pageB pageD0; constructor <;> norm_num

end

end RCL1

#print axioms RCL1.root_unique
#print axioms RCL1.push_on_curve
#print axioms RCL1.floor_meets_curve
#print axioms RCL1.formB_at_zero_eps
#print axioms RCL1.wall_mem
#print axioms RCL1.wall_one
#print axioms RCL1.wall_zero
#print axioms RCL1.wall_on_ramp
#print axioms RCL1.wall_slope
#print axioms RCL1.mayJoin_exactly_one
#print axioms RCL1.heal_books
#print axioms RCL1.heal_slower
#print axioms RCL1.break_books
#print axioms RCL1.break_allowed
#print axioms RCL1.meeting_keeps_momentum
#print axioms RCL1.odds_add
#print axioms RCL1.odds_mem
#print axioms RCL1.strain_nonneg
#print axioms RCL1.strain_fresh
#print axioms RCL1.turning_keeps_fresh_shape
#print axioms RCL1.page_numbers
#print axioms RCL1.page_edge
#print axioms RCL1.page_wall_peak
#print axioms RCL1.root_nonneg
#print axioms RCL1.curve_root
#print axioms RCL1.curve_strictMonoOn
#print axioms RCL1.stars_pull
#print axioms RCL1.push_floor
#print axioms RCL1.push_nonneg
#print axioms RCL1.push_le_ramp
#print axioms RCL1.push_le_root
#print axioms RCL1.ramp_mem
#print axioms RCL1.wall_slope_le
#print axioms RCL1.heal_warmth_nonneg
#print axioms RCL1.break_slower
#print axioms RCL1.touch_slower
