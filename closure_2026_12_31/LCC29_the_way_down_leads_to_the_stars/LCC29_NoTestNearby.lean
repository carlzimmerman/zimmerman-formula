import LCC29_ToTheStars

/-!
# LCC29, part 4: no test near the bit can replace the way down (T4)

Two bodies with the same stars and, seen from outside, the same calm charge: an even ball of calm charge,
once small, once wide. Around the small one the way down ends in the small ball, where there are no stars.
In the wide one it ends at the stars, which sit inside it, off its middle.

Then two bodies that are alike everywhere but in one ball between the bit and the stars. So it is not enough to
look at both ends of the way.

Lean checks mathematics, not nature. Information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC29
noncomputable section
open Set Filter Topology
open scoped NNReal Gradient

/-- A direction. -/
def e1 : Space := EuclideanSpace.single 0 1

@[simp] theorem norm_e1 : ‖e1‖ = 1 := by simp [e1]

theorem norm_smul_e1 (a : ℝ) : ‖a • e1‖ = |a| := by rw [norm_smul, norm_e1, mul_one, Real.norm_eq_abs]

theorem norm_sub_e1 (a b : ℝ) : ‖a • e1 - b • e1‖ = |a - b| := by rw [← sub_smul, norm_smul_e1]

/-- The stars of both bodies: an even ball of mass 1 and radius 1 with its middle at the distance 2. -/
def someStars : Piece := evenBall ((2 : ℝ) • e1) 1 1 zero_le_one one_pos

/-- Calm charge 20 in a small ball, radius 1/2, about the origin. -/
def smallCalm : Piece := evenBall 0 20 (1 / 2) (by norm_num) (by norm_num)

/-- The same calm charge 20 in a wide ball, radius 5, about the origin. The stars are inside it. -/
def wideCalm : Piece := evenBall 0 20 5 (by norm_num) (by norm_num)

def smallBody : Body := ⟨[someStars], [smallCalm]⟩
def wideBody : Body := ⟨[someStars], [wideCalm]⟩

theorem smallBody_pull (G : ℝ) (y : Space) :
    smallBody.pull G y = someStars.pull G y + smallCalm.pull G y := by simp [Body.pull, smallBody]

theorem wideBody_pull (G : ℝ) (y : Space) :
    wideBody.pull G y = someStars.pull G y + wideCalm.pull G y := by simp [Body.pull, wideBody]

/-- Outside radius 5 the two heaps of calm charge pull alike and have the same potential. -/
theorem same_from_outside (G : ℝ) {y : Space} (hy : 5 ≤ ‖y‖) :
    smallCalm.pull G y = wideCalm.pull G y ∧ smallCalm.pot G y = wideCalm.pot G y := by
  have h1 : smallCalm.R ≤ ‖y - smallCalm.c‖ := by
    show (1 / 2 : ℝ) ≤ ‖y - 0‖; rw [sub_zero]; linarith
  have h2 : wideCalm.R ≤ ‖y - wideCalm.c‖ := by
    show (5 : ℝ) ≤ ‖y - 0‖; rw [sub_zero]; exact hy
  have m1 : smallCalm.mass = 20 := evenBall_mass ..
  have m2 : wideCalm.mass = 20 := evenBall_mass ..
  rw [Piece.pull_outside _ h1, Piece.pull_outside _ h2, Piece.pot_outside _ h1, Piece.pot_outside _ h2,
    m1, m2]
  exact ⟨rfl, rfl⟩

/-- The stars pull nowhere more than `G`. -/
theorem someStars_le {G : ℝ} (hG : 0 ≤ G) (y : Space) : ‖someStars.pull G y‖ ≤ G := by
  have h := someStars.norm_pull_le hG y
  have e : G * (someStars.D * someStars.R) = G := by
    show G * ((1 : ℝ) / 1 ^ 3 * 1) = G; norm_num
  rwa [e] at h

/-- Outside the small ball the whole pull of the first body has an inward part. -/
theorem smallBody_inward {G : ℝ} (hG : 0 < G) {y : Space} (hy : 1 / 2 ≤ ‖y - 0‖) :
    inner ℝ (smallBody.pull G y) (y - 0) < 0 := by
  rw [smallBody_pull, inner_add_left]
  have hc : smallCalm.c = 0 := rfl
  have h1 : inner ℝ (smallCalm.pull G y) (y - 0) = -(G * (20 / ‖y - 0‖)) := by
    have h2 := smallCalm.pull_inner_self (G := G) y
    have h3 : smallCalm.M ‖y - smallCalm.c‖ = 20 := by
      have : smallCalm.R ≤ ‖y - smallCalm.c‖ := hy
      rw [smallCalm.edge this]; exact evenBall_mass ..
    rw [h3, hc] at h2; exact h2
  have h4 := real_inner_le_norm (someStars.pull G y) (y - 0)
  rw [sub_zero] at *
  have hy0 : 0 < ‖y‖ := by linarith
  have h5 : ‖someStars.pull G y‖ * ‖y‖ < G * (20 / ‖y‖) := by
    rw [mul_div_assoc', lt_div_iff₀ hy0]
    rcases le_total ‖y‖ 4 with h | h
    · have h6 := someStars_le hG.le y
      calc ‖someStars.pull G y‖ * ‖y‖ * ‖y‖ ≤ G * 4 * 4 := by gcongr
        _ < G * 20 := by linarith
    · have hs : ‖y‖ / 2 ≤ ‖y - someStars.c‖ := by
        have h7 := norm_sub_norm_le y someStars.c
        have h8 : ‖someStars.c‖ = 2 := by
          show ‖(2 : ℝ) • e1‖ = 2; rw [norm_smul_e1]; norm_num
        rw [h8] at h7; linarith
      have hs1 : someStars.R ≤ ‖y - someStars.c‖ := by show (1 : ℝ) ≤ _; linarith
      have hm : someStars.M someStars.R = 1 := evenBall_mass ..
      rw [someStars.norm_pull hG.le, someStars.edge hs1, hm]
      have h9 : 1 / ‖y - someStars.c‖ ^ 2 ≤ 1 / (‖y‖ / 2) ^ 2 :=
        one_div_le_one_div_of_le (by positivity) (by gcongr)
      have h10 : G * (1 / ‖y - someStars.c‖ ^ 2) * ‖y‖ * ‖y‖ ≤ G * (1 / (‖y‖ / 2) ^ 2) * ‖y‖ * ‖y‖ := by
        gcongr
      have h11 : G * (1 / (‖y‖ / 2) ^ 2) * ‖y‖ * ‖y‖ = G * 4 := by
        field_simp; norm_num
      linarith
  linarith

/-- **In the first body every way down ends in the small ball of calm charge**, from everywhere. -/
theorem smallBody_leads {G : ℝ} (hG : 0 < G) (x : Space) : LeadsTo (smallBody.pull G) x 0 (1 / 2) := by
  obtain ⟨g, hg⟩ := exists_way (smallBody.tame hG.le) x
  exact ⟨g, hg, hg.leads (smallBody.tame hG.le).continuous (by norm_num) fun y hy => smallBody_inward hG hy⟩

/-- So no way down in it leads to the stars. -/
theorem smallBody_never_to_the_stars {G : ℝ} (hG : 0 < G) (x : Space) :
    ¬ LeadsTo (smallBody.pull G) x ((2 : ℝ) • e1) 1 := by
  intro h
  refine one_foot_only (smallBody.tame hG.le) (R := 1 / 2) (R' := 1) (s := 0) (s' := (2 : ℝ) • e1) ?_
    ⟨smallBody_leads hG x, h⟩
  rw [zero_sub, norm_neg, norm_smul_e1]; norm_num

/-- **In the second body every way down leads to the stars**, from everywhere. -/
theorem wideBody_leads {G : ℝ} (hG : 0 < G) (x : Space) :
    LeadsTo (wideBody.pull G) x ((2 : ℝ) • e1) (1 / 2) := by
  have ns : ‖(2 : ℝ) • e1‖ = 2 := by rw [norm_smul_e1]; norm_num
  refine leads_to_the_stars hG.le wideBody (by norm_num) (fun p hp => ?_) (fun y hy => ?_) x
  · obtain rfl : p = someStars := by simpa [wideBody] using hp
    rfl
  set s : Space := (2 : ℝ) • e1 with hs
  have e1' : pullOf G wideBody.calm y = wideCalm.pull G y := by simp [wideBody]
  have e2 : pullOf G wideBody.stars y = someStars.pull G y := by simp [wideBody]
  rw [e1', e2, someStars.norm_pull hG.le]
  have hc : someStars.c = s := rfl
  rw [hc]
  set r := ‖y - s‖ with hr
  have hr0 : 0 < r := by linarith
  -- the stars' side
  have hst : G * (someStars.M r / r ^ 2) * r = G * (someStars.M r / r) := by field_simp
  rw [hst]
  have hM : someStars.M r = (min r 1) ^ 3 := by show 1 * (min r 1 / 1) ^ 3 = _; rw [div_one, one_mul]
  have hMpos : 0 < someStars.M r := by rw [hM]; exact pow_pos (lt_min hr0 one_pos) 3
  -- the calm charge's side
  set k := wideCalm.M ‖y - wideCalm.c‖ / ‖y - wideCalm.c‖ ^ 3 with hk
  have hk0 : 0 ≤ k := div_nonneg (wideCalm.M_nonneg (norm_nonneg _)) (by positivity)
  have hk1 : k ≤ 4 / 25 := by
    have hD : wideCalm.D = 4 / 25 := by show (20 : ℝ) / 5 ^ 3 = 4 / 25; norm_num
    rw [hk]
    rcases (norm_nonneg (y - wideCalm.c)).eq_or_lt with h | h
    · rw [← h]; norm_num
    · rw [div_le_iff₀ (by positivity), ← hD]; exact wideCalm.M_le h.le
  have hp : wideCalm.pull G y = -(G * k) • y := by
    have : y - wideCalm.c = y := sub_zero y
    unfold Piece.pull; rw [← hk, this]
  rw [hp, real_inner_smul_left]
  have q1 : (inner ℝ y (y - s) : ℝ) = r ^ 2 + inner ℝ s (y - s) := by
    have : y = (y - s) + s := by abel
    conv_lhs => rw [this]
    rw [add_sub_cancel_right, inner_add_left, real_inner_self_eq_norm_sq]
  have q2 : -(2 * r) ≤ (inner ℝ s (y - s) : ℝ) := by
    have := neg_le_of_abs_le (abs_real_inner_le_norm s (y - s))
    rw [ns] at this; exact this
  have q3 : -1 ≤ (inner ℝ y (y - s) : ℝ) := by rw [q1]; nlinarith [sq_nonneg (r - 1)]
  have hpos : 0 < G * (someStars.M r / r) := by positivity
  rcases le_or_gt 0 (inner ℝ y (y - s) : ℝ) with h | h
  · have : 0 ≤ G * k * inner ℝ y (y - s) := by positivity
    linarith
  · have hr2 : r < 2 := by
      by_contra h2
      push Not at h2
      have : 0 ≤ r * (r - 2) := mul_nonneg hr0.le (by linarith)
      rw [q1] at h; nlinarith
    have h3 : 4 / 25 < someStars.M r / r := by
      rw [lt_div_iff₀ hr0, hM]
      rcases le_total r 1 with h4 | h4
      · rw [min_eq_left h4]
        have : 1 / 4 ≤ r ^ 2 := by nlinarith
        calc 4 / 25 * r < r ^ 2 * r := by gcongr; linarith
          _ = r ^ 3 := by ring
      · rw [min_eq_right h4]; linarith
    have h5 : -(G * k) * inner ℝ y (y - s) ≤ G * (4 / 25) := by
      have h6 : k * -(inner ℝ y (y - s) : ℝ) ≤ 4 / 25 * 1 :=
        mul_le_mul hk1 (by linarith) (by linarith) (by norm_num)
      have := mul_le_mul_of_nonneg_left h6 hG.le
      linarith
    have h7 := mul_lt_mul_of_pos_left h3 hG
    linarith

/-- **T4, the two bodies.** They have the same stars. At every place outside radius 5 the pull and the
potential of the calm charge are the same in both. Yet in the one the way down leads to the stars from every
place, in the other from none. -/
theorem two_bodies {G : ℝ} (hG : 0 < G) :
    smallBody.stars = wideBody.stars ∧
    (∀ y : Space, 5 ≤ ‖y‖ → pullOf G smallBody.calm y = pullOf G wideBody.calm y ∧
      potOf G smallBody.calm y = potOf G wideBody.calm y) ∧
    (∀ x, LeadsTo (wideBody.pull G) x ((2 : ℝ) • e1) 1) ∧
    (∀ x, ¬ LeadsTo (smallBody.pull G) x ((2 : ℝ) • e1) 1) := by
  refine ⟨rfl, fun y hy => ?_, fun x => (wideBody_leads hG x).mono (by norm_num),
    smallBody_never_to_the_stars hG⟩
  have := same_from_outside G hy
  simpa [smallBody, wideBody] using this

/-- A place from which a ball of radius `r` stays outside radius 5. -/
theorem ball_outside {r : ℝ} {x y : Space} (hx : 5 + r ≤ ‖x‖) (hy : y ∈ Metric.ball x r) : 5 ≤ ‖y‖ := by
  rw [mem_ball_iff_norm] at hy
  have h1 : ‖x‖ ≤ ‖y‖ + ‖y - x‖ := by
    have : x = y - (y - x) := by abel
    conv_lhs => rw [this]
    exact norm_sub_le _ _
  linarith

/-- **T4, no test near the bit.** Let a test be given the stars in full (every piece of them, where they are
and how big the ball is that counts as "the stars"), the place `x` of the bit, and the pull and the potential
of the calm charge at every place of the ball of radius `r` about the bit, `r` as large as one likes. No such
test says for every body whether the way down from `x` leads to the stars. -/
theorem no_test_nearby {G : ℝ} (hG : 0 < G) (r : ℝ) :
    ¬ ∃ test : List Piece → Space → ℝ → (x : Space) → (Metric.ball x r → Space) →
        (Metric.ball x r → ℝ) → Prop,
      ∀ (b : Body) (s : Space) (R : ℝ) (x : Space),
        test b.stars s R x (fun y => pullOf G b.calm y) (fun y => potOf G b.calm y) ↔
          LeadsTo (b.pull G) x s R := by
  rintro ⟨test, h⟩
  obtain ⟨_, same, yes, no⟩ := two_bodies hG
  set x : Space := (5 + |r|) • e1 with hx
  have hxn : 5 + r ≤ ‖x‖ := by
    rw [hx, norm_smul_e1, abs_of_nonneg (by positivity)]; have := le_abs_self r; linarith
  have h1 := h smallBody ((2 : ℝ) • e1) 1 x
  have h2 := h wideBody ((2 : ℝ) • e1) 1 x
  have e1' : (fun y : Metric.ball x r => pullOf G smallBody.calm y) =
      fun y : Metric.ball x r => pullOf G wideBody.calm y :=
    funext fun y => (same y (ball_outside hxn y.2)).1
  have e2 : (fun y : Metric.ball x r => potOf G smallBody.calm y) =
      fun y : Metric.ball x r => potOf G wideBody.calm y :=
    funext fun y => (same y (ball_outside hxn y.2)).2
  rw [e1', e2] at h1
  exact no x (h1.1 (h2.2 (yes x)))

/-- **Nor does memory help.** Let the test also be given what these fields were at every time. In a body at rest
they were always the same, so it learns nothing more. -/
theorem no_test_nearby_with_memory {G : ℝ} (hG : 0 < G) (r : ℝ) :
    ¬ ∃ test : List Piece → Space → ℝ → (x : Space) → (ℝ → Metric.ball x r → Space) →
        (ℝ → Metric.ball x r → ℝ) → Prop,
      ∀ (b : Body) (s : Space) (R : ℝ) (x : Space),
        test b.stars s R x (fun _ y => pullOf G b.calm y) (fun _ y => potOf G b.calm y) ↔
          LeadsTo (b.pull G) x s R := by
  rintro ⟨test, h⟩
  exact no_test_nearby hG r ⟨fun L s R x f φ => test L s R x (fun _ => f) fun _ => φ, h⟩

/-! ## The same for a test that looks at both ends of the way -/

/-- Two even balls of the same mass about the same middle pull alike outside the wider one. -/
theorem even_balls_alike (G : ℝ) {c y : Space} {m R R' : ℝ} (hm : 0 ≤ m) (hR : 0 < R) (hR' : 0 < R')
    (h : R ≤ ‖y - c‖) (h' : R' ≤ ‖y - c‖) :
    (evenBall c m R hm hR).pull G y = (evenBall c m R' hm hR').pull G y ∧
      (evenBall c m R hm hR).pot G y = (evenBall c m R' hm hR').pot G y := by
  rw [(evenBall c m R hm hR).pull_outside h, (evenBall c m R' hm hR').pull_outside h',
    (evenBall c m R hm hR).pot_outside h, (evenBall c m R' hm hR').pot_outside h', evenBall_mass, evenBall_mass]
  exact ⟨rfl, rfl⟩

/-- On the line through the middles of two round pieces the pull goes along the line. -/
theorem pull_on_the_line (G : ℝ) (p : Piece) {a : ℝ} (hc : p.c = a • e1) (z : ℝ) :
    p.pull G (z • e1) = (-(G * (p.M |z - a| / |z - a| ^ 3)) * (z - a)) • e1 := by
  unfold Piece.pull
  rw [hc, norm_sub_e1, ← sub_smul, smul_smul]

/-- **A bit behind a small heavy lump never gets past it.** Stars: mass 1, radius 1, about the origin. A ball of calm
charge, mass 1/5, radius `d/4`, at the distance `d ≥ 4`. From the place at the distance `2 d`, straight behind it, the
way down never comes nearer to the stars than `3 d / 4`. -/
theorem caught_behind_the_lump {G : ℝ} (hG : 0 < G) {d : ℝ} (hd : 4 ≤ d) :
    ¬ LeadsTo ((Body.mk [evenBall 0 1 1 zero_le_one one_pos]
      [evenBall (d • e1) (1 / 5) (d / 4) (by norm_num) (by linarith)]).pull G) ((2 * d) • e1) 0 1 := by
  set p : Piece := evenBall 0 1 1 zero_le_one one_pos with hp
  set q : Piece := evenBall (d • e1) (1 / 5) (d / 4) (by norm_num) (by linarith) with hq
  set F := (Body.mk [p] [q]).pull G with hFd
  have hT : Tame F := (Body.mk [p] [q]).tame hG.le
  have hd0 : 0 < d := by linarith
  -- the pull on the line, as a field on the numbers
  set f : ℝ → ℝ := fun z => -(G * (p.M |z - 0| / |z - 0| ^ 3)) * (z - 0) +
    -(G * (q.M |z - d| / |z - d| ^ 3)) * (z - d) with hf
  have hline : ∀ z : ℝ, F (z • e1) = f z • e1 := fun z => by
    have h1 := pull_on_the_line G p (a := 0) (by rw [zero_smul]; rfl) z
    have h2 := pull_on_the_line G q (a := d) rfl z
    have h3 : F (z • e1) = p.pull G (z • e1) + q.pull G (z • e1) := by simp [hFd, Body.pull]
    rw [h3, h1, h2, ← add_smul]
  have hfT : Tame f := by
    obtain ⟨⟨K, hK⟩, B, hB⟩ := hT
    refine ⟨⟨K, LipschitzWith.of_dist_le_mul fun z w => ?_⟩, B, fun z => ?_⟩
    · have h1 := hK.dist_le_mul (z • e1) (w • e1)
      rw [hline, hline, dist_eq_norm, dist_eq_norm, norm_sub_e1, norm_sub_e1] at h1
      rw [Real.dist_eq, Real.dist_eq]; exact h1
    · have h1 := hB (z • e1)
      rw [hline, norm_smul_e1] at h1; exact h1
  obtain ⟨h, hh⟩ := exists_way hfT (2 * d)
  have hg : IsWay F ((2 * d) • e1) fun t => h t • e1 :=
    ⟨by show h 0 • e1 = _; rw [hh.start], fun t ht => by
      show HasDerivWithinAt (fun t => h t • e1) (F (h t • e1)) (Ici 0) t
      rw [hline]; exact (hh.down t ht).smul_const e1⟩
  -- at the near edge of the lump the lump wins, at the start both pull toward the stars
  have near : 0 < f (3 / 4 * d) := by
    have m1 : p.M |3 / 4 * d - 0| = 1 := by
      have : p.R ≤ |3 / 4 * d - 0| := by show (1 : ℝ) ≤ _; rw [sub_zero, abs_of_pos (by positivity)]; linarith
      rw [p.edge this]; exact evenBall_mass ..
    have a2 : |3 / 4 * d - d| = d / 4 := by
      rw [show 3 / 4 * d - d = -(d / 4) by ring, abs_neg, abs_of_pos (by positivity)]
    have m2 : q.M (d / 4) = 1 / 5 := evenBall_mass ..
    have e : f (3 / 4 * d) = 64 * G / (45 * d ^ 2) := by
      show -(G * (p.M |3 / 4 * d - 0| / |3 / 4 * d - 0| ^ 3)) * (3 / 4 * d - 0) +
        -(G * (q.M |3 / 4 * d - d| / |3 / 4 * d - d| ^ 3)) * (3 / 4 * d - d) = _
      rw [m1, a2, m2, sub_zero, abs_of_pos (show 0 < 3 / 4 * d by positivity)]
      field_simp; ring
    rw [e]; positivity
  have far : f (2 * d) < 0 := by
    have m1 := p.M_nonneg (abs_nonneg (2 * d - 0))
    have a2 : |2 * d - d| = d := by rw [show 2 * d - d = d by ring, abs_of_pos hd0]
    have m2 : q.M d = 1 / 5 := by
      rw [q.edge (show d / 4 ≤ d by linarith)]; exact evenBall_mass ..
    have h1 : 0 ≤ G * (p.M |2 * d - 0| / |2 * d - 0| ^ 3) * (2 * d - 0) := by
      have : 0 ≤ 2 * d - 0 := by linarith
      positivity
    have h2 : 0 < G * (q.M |2 * d - d| / |2 * d - d| ^ 3) * (2 * d - d) := by
      rw [a2, m2, show 2 * d - d = d by ring]; positivity
    show -(G * (p.M |2 * d - 0| / |2 * d - 0| ^ 3)) * (2 * d - 0) +
        -(G * (q.M |2 * d - d| / |2 * d - d| ^ 3)) * (2 * d - d) < 0
    linarith
  have stay : ∀ t, 0 ≤ t → ‖h t - 11 / 8 * d‖ ≤ 5 / 8 * d := fun t ht =>
    hh.stays (by rw [Real.norm_eq_abs, show 2 * d - 11 / 8 * d = 5 / 8 * d by ring, abs_of_pos (by positivity)])
      (fun y hy => by
        rw [Real.norm_eq_abs] at hy
        have hin : (inner ℝ (f y) (y - 11 / 8 * d) : ℝ) = (y - 11 / 8 * d) * f y := by simp [inner]
        rw [hin]
        rcases eq_or_eq_neg_of_abs_eq hy with h1 | h1
        · have : y = 2 * d := by linarith
          rw [h1, this]; exact mul_neg_of_pos_of_neg (by positivity) far
        · have : y = 3 / 4 * d := by linarith
          rw [h1, this]; exact mul_neg_of_neg_of_pos (by linarith) near) ht
  intro hL
  obtain ⟨T, hT0, H⟩ := (hg.leadsTo_iff hT).1 hL
  have h1 := H T (le_refl T)
  have h2 := stay T hT0
  rw [sub_zero, norm_smul_e1] at h1
  rw [Real.norm_eq_abs, abs_le] at h2
  have h3 := (abs_le.1 h1).2
  linarith [h2.1]

/-- **Alike everywhere but in one ball between the bit and the stars.** For every `r` there are two bodies with the
same stars, and a place `x`. Outside a ball `(c, ρ)` the pulls and the potentials of the calm charge are the same
functions; the bit and the middle of the stars both lie farther than `r` from that ball. In the first body the way down
from `x` leads to the stars, in the second it does not. -/
theorem alike_but_for_one_ball {G : ℝ} (hG : 0 < G) (r : ℝ) :
    ∃ (b b' : Body) (s x c : Space) (R ρ : ℝ), b.stars = b'.stars ∧ (∀ p ∈ b.stars, p.c = s ∧ 0 < p.M R) ∧
      ρ + r < ‖x - c‖ ∧ ρ + r < ‖s - c‖ ∧
      (∀ y, ρ ≤ ‖y - c‖ → pullOf G b.calm y = pullOf G b'.calm y ∧ potOf G b.calm y = potOf G b'.calm y) ∧
      LeadsTo (b.pull G) x s R ∧ ¬ LeadsTo (b'.pull G) x s R := by
  obtain ⟨d, hd4, hdr⟩ : ∃ d : ℝ, 4 ≤ d ∧ r < d / 2 :=
    ⟨4 * (|r| + 1), by linarith [abs_nonneg r], by linarith [abs_nonneg r, le_abs_self r]⟩
  have hd0 : 0 < d := by linarith
  refine ⟨⟨[evenBall 0 1 1 zero_le_one one_pos], [evenBall (d • e1) (1 / 5) (d / 2) (by norm_num) (by linarith)]⟩,
    ⟨[evenBall 0 1 1 zero_le_one one_pos], [evenBall (d • e1) (1 / 5) (d / 4) (by norm_num) (by linarith)]⟩,
    0, (2 * d) • e1, d • e1, 1, d / 2, rfl, fun p hp => ?_, ?_, ?_, fun y hy => ?_, ?_,
    caught_behind_the_lump hG hd4⟩
  · obtain rfl := List.mem_singleton.1 hp
    refine ⟨rfl, ?_⟩
    show (0 : ℝ) < 1 * (min 1 1 / 1) ^ 3; norm_num
  · rw [norm_sub_e1, show 2 * d - d = d by ring, abs_of_pos hd0]; linarith
  · rw [zero_sub, norm_neg, norm_smul_e1, abs_of_pos hd0]; linarith
  · have h := even_balls_alike G (c := d • e1) (y := y) (m := 1 / 5) (by norm_num) (show 0 < d / 2 by linarith)
      (show 0 < d / 4 by linarith) hy (by linarith)
    simpa using h
  · refine too_light_for_a_foot hG (stars := [evenBall 0 1 1 zero_le_one one_pos]) (near := []) (s := 0)
      (by norm_num) (by linarith) one_pos (fun p hp => by obtain rfl := List.mem_singleton.1 hp; rfl) ?_ _
    have h1 : inside ([evenBall 0 1 1 zero_le_one one_pos] ++ []) 1 = 1 := by
      have h2 : (evenBall 0 1 1 zero_le_one one_pos).M 1 = 1 := evenBall_mass ..
      simp [inside, h2]
    rw [h1, sub_zero, norm_smul_e1, abs_of_pos hd0]
    have : 0 < d ^ 2 := by positivity
    linarith [show (d / 2) ^ 2 = d ^ 2 / 4 by ring]

/-- **Nor is it enough to look round the bit and round the stars.** A test is given all stars in full, and the pull and
the potential of the calm charge within `r` of the bit and within `r` of the middle of the stars. For no `r` is there
one that is right for every body. What decides can lie in between, on the way. -/
theorem no_test_at_both_ends {G : ℝ} (hG : 0 < G) (r : ℝ) :
    ¬ ∃ test : List Piece → (s : Space) → ℝ → (x : Space) → (Metric.ball x r → Space) → (Metric.ball x r → ℝ) →
        (Metric.ball s r → Space) → (Metric.ball s r → ℝ) → Prop,
      ∀ (b : Body) (s : Space) (R : ℝ) (x : Space),
        test b.stars s R x (fun y => pullOf G b.calm y) (fun y => potOf G b.calm y)
            (fun y => pullOf G b.calm y) (fun y => potOf G b.calm y) ↔ LeadsTo (b.pull G) x s R := by
  rintro ⟨test, h⟩
  obtain ⟨b, b', s, x, c, R, ρ, hst, _, hx, hs, same, yes, no⟩ := alike_but_for_one_ball hG r
  have out : ∀ z : Space, ρ + r < ‖z - c‖ → ∀ y ∈ Metric.ball z r, ρ ≤ ‖y - c‖ := fun z hz y hy => by
    rw [mem_ball_iff_norm] at hy
    have h1 := norm_sub_norm_le (z - c) (z - y)
    rw [show z - c - (z - y) = y - c by abel, norm_sub_rev z y] at h1; linarith
  have f : ∀ z : Space, ρ + r < ‖z - c‖ →
      (fun y : Metric.ball z r => pullOf G b.calm y) = fun y : Metric.ball z r => pullOf G b'.calm y := fun z hz =>
    funext fun y => (same y (out z hz y y.2)).1
  have φ : ∀ z : Space, ρ + r < ‖z - c‖ →
      (fun y : Metric.ball z r => potOf G b.calm y) = fun y : Metric.ball z r => potOf G b'.calm y := fun z hz =>
    funext fun y => (same y (out z hz y y.2)).2
  have h1 := (h b s R x).2 yes
  rw [f x hx, φ x hx, f s hs, φ s hs, hst] at h1
  exact no ((h b' s R x).1 h1)

end
end LCC29
