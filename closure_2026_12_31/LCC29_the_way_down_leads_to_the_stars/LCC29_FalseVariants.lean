import LCC29_NoTestNearby
import LCC29_MarkMore

/-!
# LCC29, part 7: altered statements, each proved false, and examples that meet the hypotheses

Lean checks mathematics, not nature. Information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC29
noncomputable section
open Set Filter Topology
open scoped NNReal Gradient

/-! ## 1. One body that shows T1, T2, T3 and T5 at once

Stars: mass 1, radius 1, about the origin. Round them calm charge 4, radius 3. At the distance 20 a torn-off
round piece of calm charge 3, radius 1. -/

def homeStars : Piece := evenBall 0 1 1 zero_le_one one_pos
def homeHalo : Piece := evenBall 0 4 3 (by norm_num) (by norm_num)
def tornPiece : Piece := evenBall ((20 : ℝ) • e1) 3 1 (by norm_num) one_pos

/-- The galaxy with its torn-off piece. -/
def tornGalaxy : Body := ⟨[homeStars], [homeHalo] ++ [tornPiece]⟩

private lemma galaxy_in : ∀ q ∈ [homeStars] ++ [homeHalo], ‖q.c - (0 : Space)‖ + q.R ≤ 3 := by
  intro q hq
  simp only [List.cons_append, List.nil_append, List.mem_cons, List.not_mem_nil, or_false] at hq
  rcases hq with rfl | rfl
  · show ‖(0 : Space) - 0‖ + 1 ≤ 3; rw [sub_zero, norm_zero]; norm_num
  · show ‖(0 : Space) - 0‖ + 3 ≤ 3; rw [sub_zero, norm_zero]; norm_num

private lemma galaxy_mass : massOf ([homeStars] ++ [homeHalo]) = 5 := by
  have h1 : homeStars.mass = 1 := evenBall_mass ..
  have h2 : homeHalo.mass = 4 := evenBall_mass ..
  simp only [List.cons_append, List.nil_append, massOf_cons, massOf_nil, h1, h2]; norm_num

private lemma torn_mass : tornPiece.mass = 3 := evenBall_mass ..

private lemma torn_far : ‖tornPiece.c - (0 : Space)‖ = 20 := by
  show ‖(20 : ℝ) • e1 - 0‖ = 20; rw [sub_zero, norm_smul_e1]; norm_num

/-- **T2 speaks of something**: the torn-off piece of this body keeps what starts in it, and nothing that
starts in it leads to the stars. -/
theorem torn_piece_keeps {G : ℝ} (hG : 0 < G) {x : Space} (hx : ‖x - (20 : ℝ) • e1‖ ≤ 1) :
    LeadsTo (tornGalaxy.pull G) x ((20 : ℝ) • e1) 1 ∧ ¬ LeadsTo (tornGalaxy.pull G) x 0 1 := by
  have hT := tornGalaxy.tame hG.le
  obtain ⟨g, hg⟩ := exists_way hT x
  have h : ∀ t, 0 ≤ t → ‖g t - tornPiece.c‖ ≤ tornPiece.R ∧ 3 < ‖g t - (0 : Space)‖ := fun t ht =>
    foot_of_a_round_piece_with_numbers hG (stars := [homeStars]) (near := [homeHalo]) (q := tornPiece)
      (s := 0) (a := 3) galaxy_in (by rw [torn_far]; show 10 * (2 * (1 : ℝ)) ≤ 20; norm_num)
      (by rw [torn_far]; norm_num) (by rw [torn_mass]; norm_num)
      (by rw [torn_mass, galaxy_mass]; norm_num) hx hg ht
  refine ⟨⟨g, hg, 0, le_refl 0, fun t ht => (h t ht).1⟩, fun hL => ?_⟩
  obtain ⟨T, hT0, H⟩ := (hg.leadsTo_iff hT).1 hL
  have h1 := (h T hT0).2
  have h2 := H T (le_refl T)
  linarith

/-- The other forms of T2 can be met too. The same body meets, in this order: the demand of the general form, that
of the potentials, the numbers for a part of any shape, the demand for a round galaxy, that for one round piece, and
that of (g). -/
theorem T2_demands_can_be_met :
    (∀ q ∈ [homeStars] ++ [homeHalo], ‖q.c - (0 : Space)‖ + q.R ≤ 3) ∧
    (∀ q ∈ [tornPiece], ‖q.c - (20 : ℝ) • e1‖ + q.R ≤ 1) ∧
    massOf ([homeStars] ++ [homeHalo]) * (2 + 1) ^ 3 < massOf [tornPiece] * (2 - 1) * (20 - 2 - 3) ^ 2 ∧
    massOf ([homeStars] ++ [homeHalo]) * (1 / (20 - 2 - 3) - 1 / (20 + 1 + 3)) <
      tornPiece.mass * (1 / 1 - 1 / 2) ∧
    massOf ([homeStars] ++ [homeHalo]) ≤ 2 * massOf [tornPiece] ∧
    inside ([homeStars] ++ [homeHalo]) (20 + 2) * (2 + 1) ^ 3 < massOf [tornPiece] * (2 - 1) * (20 - 2) ^ 2 ∧
    massOf ([homeStars] ++ [homeHalo]) * 1 ^ 2 < tornPiece.mass * (20 - 1 - 3) ^ 2 ∧
    inside ([homeStars] ++ [homeHalo]) (20 + 1) * 1 ^ 2 < 3 * (20 - 1) ^ 2 := by
  have h1 : massOf [tornPiece] = 3 := by simp [torn_mass]
  have h2 : ∀ r : ℝ, 3 ≤ r → inside ([homeStars] ++ [homeHalo]) r = 5 := fun r hr => by
    have i1 : homeStars.M r = 1 := by
      rw [homeStars.edge (show (1 : ℝ) ≤ r by linarith)]; exact evenBall_mass ..
    have i2 : homeHalo.M r = 4 := by
      rw [homeHalo.edge (show (3 : ℝ) ≤ r from hr)]; exact evenBall_mass ..
    simp only [inside, List.cons_append, List.nil_append, List.map_cons, List.map_nil, List.sum_cons,
      List.sum_nil, i1, i2]
    norm_num
  rw [galaxy_mass, h1, torn_mass, h2 _ (by norm_num), h2 _ (by norm_num)]
  refine ⟨galaxy_in, fun q hq => ?_, by norm_num, by norm_num, by norm_num, by norm_num, by norm_num,
    by norm_num⟩
  obtain rfl : q = tornPiece := by simpa using hq
  show ‖(20 : ℝ) • e1 - (20 : ℝ) • e1‖ + 1 ≤ 1
  rw [sub_self, norm_zero]; norm_num

/-- And the demand of the general barrier: a lone ball, a place at the distance 2, the sphere of radius 3. -/
theorem barrier_can_be_met : ∃ (b : Body) (x p : Space) (ρ : ℝ), ‖x - p‖ < ρ ∧
    ∀ y, ‖y - p‖ = ρ → b.pot 1 x < b.pot 1 y := by
  have hx : ‖(2 : ℝ) • e1 - (0 : Space)‖ = 2 := by rw [sub_zero, norm_smul_e1]; norm_num
  refine ⟨⟨[homeStars], []⟩, (2 : ℝ) • e1, 0, 3, by rw [hx]; norm_num, fun y hy => ?_⟩
  have h1 : homeStars.pot 1 ((2 : ℝ) • e1) = -(1 * homeStars.mass / ‖(2 : ℝ) • e1 - homeStars.c‖) :=
    homeStars.pot_outside (by show (1 : ℝ) ≤ ‖(2 : ℝ) • e1 - (0 : Space)‖; rw [hx]; norm_num)
  have h2 : homeStars.pot 1 y = -(1 * homeStars.mass / ‖y - homeStars.c‖) :=
    homeStars.pot_outside (by show (1 : ℝ) ≤ ‖y - (0 : Space)‖; rw [hy]; norm_num)
  have hm : homeStars.mass = 1 := evenBall_mass ..
  have hc : homeStars.c = 0 := rfl
  simp only [Body.pot, potOf_cons, potOf_nil, add_zero]
  rw [h1, h2, hm, hc, hx, hy]; norm_num

/-- The demand of the halo that stays is met by the body with the torn-off piece, out to the edge of its halo. -/
theorem halo_that_stays_can_be_met {r : ℝ} (h1 : 1 ≤ r) (h3 : r ≤ 3) :
    massOf [tornPiece] / (20 - 3 - 1) ^ 2 + 9 / 100 ≤ inside ([homeStars] ++ [homeHalo]) r / r ^ 2 := by
  have hm : massOf [tornPiece] = 3 := by
    have : tornPiece.mass = 3 := evenBall_mass ..
    simp [this]
  have i1 : homeStars.M r = 1 := by
    rw [homeStars.edge (show (1 : ℝ) ≤ r from h1)]; exact evenBall_mass ..
  have i2 : 0 ≤ homeHalo.M r := homeHalo.M_nonneg (by linarith)
  have i3 : 1 ≤ inside ([homeStars] ++ [homeHalo]) r := by
    simp only [inside, List.cons_append, List.nil_append, List.map_cons, List.map_nil, List.sum_cons,
      List.sum_nil, i1]
    linarith
  have h4 : 1 / 9 ≤ inside ([homeStars] ++ [homeHalo]) r / r ^ 2 :=
    div_le_div₀ (by linarith) i3 (by positivity) (by nlinarith)
  rw [hm]
  refine le_trans ?_ h4
  norm_num

/-- **The torn-off piece has a wall of its own**: the sphere of twice its radius. At a place on its surface the
potential is below all values on that sphere, and the stars lie outside. So the demands for a part of any shape can be
met. -/
theorem torn_piece_has_a_wall :
    (21 : ℝ) • e1 ∈ Metric.ball ((20 : ℝ) • e1) 2 ∧
    (∀ y ∈ frontier (Metric.ball ((20 : ℝ) • e1) 2), tornGalaxy.pot 1 ((21 : ℝ) • e1) < tornGalaxy.pot 1 y) ∧
    ∀ y ∈ Metric.ball ((20 : ℝ) • e1) 2, 1 < ‖y - (0 : Space)‖ := by
  have e : ∀ y, tornGalaxy.pot 1 y = homeStars.pot 1 y + (homeHalo.pot 1 y + tornPiece.pot 1 y) := fun y => by
    simp [Body.pot, tornGalaxy]
  have hs : ∀ y : Space, 1 ≤ ‖y‖ → homeStars.pot 1 y = -(1 / ‖y‖) := fun y hy => by
    have h := homeStars.pot_outside (G := 1) (x := y) (by show (1 : ℝ) ≤ ‖y - (0 : Space)‖; rwa [sub_zero])
    have hm : homeStars.mass = 1 := evenBall_mass ..
    have hc : homeStars.c = 0 := rfl
    rw [h, hm, hc, sub_zero, one_mul]
  have hh : ∀ y : Space, 3 ≤ ‖y‖ → homeHalo.pot 1 y = -(4 / ‖y‖) := fun y hy => by
    have h := homeHalo.pot_outside (G := 1) (x := y) (by show (3 : ℝ) ≤ ‖y - (0 : Space)‖; rwa [sub_zero])
    have hm : homeHalo.mass = 4 := evenBall_mass ..
    have hc : homeHalo.c = 0 := rfl
    rw [h, hm, hc, sub_zero, one_mul]
  have ht : ∀ y : Space, 1 ≤ ‖y - (20 : ℝ) • e1‖ → tornPiece.pot 1 y = -(3 / ‖y - (20 : ℝ) • e1‖) :=
    fun y hy => by
      have h := tornPiece.pot_outside (G := 1) (x := y) hy
      have hc : tornPiece.c = (20 : ℝ) • e1 := rfl
      rw [h, torn_mass, hc, one_mul]
  have n20 : ‖(20 : ℝ) • e1‖ = 20 := by rw [norm_smul_e1]; norm_num
  have n21 : ‖(21 : ℝ) • e1‖ = 21 := by rw [norm_smul_e1]; norm_num
  have n1 : ‖(21 : ℝ) • e1 - (20 : ℝ) • e1‖ = 1 := by rw [norm_sub_e1]; norm_num
  have far : ∀ y : Space, ‖y - (20 : ℝ) • e1‖ ≤ 2 → 18 ≤ ‖y‖ := fun y hy => by
    have h := norm_sub_norm_le ((20 : ℝ) • e1) y
    rw [norm_sub_rev, n20] at h; linarith
  refine ⟨by rw [mem_ball_iff_norm, n1]; norm_num, fun y hy => ?_, fun y hy => ?_⟩
  · rw [frontier_ball _ (by norm_num), mem_sphere_iff_norm] at hy
    have h1 := far y hy.le
    rw [e, e, hs _ (by rw [n21]; norm_num), hh _ (by rw [n21]; norm_num), ht _ (by rw [n1]), n21, n1,
      hs _ (by linarith), hh _ (by linarith), ht _ (by rw [hy]; norm_num), hy]
    have h2 : 1 / ‖y‖ ≤ 1 / 18 := one_div_le_one_div_of_le (by norm_num) h1
    have h3 : 4 / ‖y‖ = 4 * (1 / ‖y‖) := by ring
    rw [h3]; linarith
  · rw [mem_ball_iff_norm] at hy
    have h1 := far y hy.le
    rw [sub_zero]; linarith

/-- Between 1 and 3 from the origin the pull of this body points inward. -/
theorem tornGalaxy_inward {G : ℝ} (hG : 0 < G) {y : Space} (h1 : 1 ≤ ‖y - 0‖) (h3 : ‖y - 0‖ ≤ 3) :
    inner ℝ (tornGalaxy.pull G y) (y - 0) ≤ -(G / 9) := by
  have e : tornGalaxy.pull G y = homeStars.pull G y + (homeHalo.pull G y + tornPiece.pull G y) := by
    simp [Body.pull, tornGalaxy]
  have a1 : inner ℝ (homeStars.pull G y) (y - 0) = -(G * (1 / ‖y - 0‖)) := by
    have h := homeStars.pull_inner_self (G := G) y
    have hm : homeStars.M ‖y - homeStars.c‖ = 1 := by
      have : homeStars.R ≤ ‖y - homeStars.c‖ := h1
      rw [homeStars.edge this]; exact evenBall_mass ..
    rw [hm] at h; exact h
  have a2 : inner ℝ (homeHalo.pull G y) (y - 0) ≤ 0 :=
    never_pulls_away hG.le homeHalo (about_is_hollow (s := 0) rfl) y
  have a3 : ‖tornPiece.pull G y‖ ≤ G * (3 / 16 ^ 2) := by
    have h4 : (16 : ℝ) ≤ ‖y - tornPiece.c‖ := by
      have h5 := norm_sub_norm_le tornPiece.c y
      have h6 := torn_far
      rw [sub_zero] at h3 h6
      rw [h6, norm_sub_rev] at h5; linarith
    have h7 : tornPiece.R ≤ ‖y - tornPiece.c‖ := by show (1 : ℝ) ≤ _; linarith
    have h8 : tornPiece.M tornPiece.R = 3 := torn_mass
    rw [tornPiece.norm_pull hG.le, tornPiece.edge h7, h8]
    refine mul_le_mul_of_nonneg_left ?_ hG.le
    exact div_le_div_of_nonneg_left (by norm_num) (by norm_num) (by gcongr)
  have a4 : inner ℝ (tornPiece.pull G y) (y - 0) ≤ G * (3 / 16 ^ 2) * 3 :=
    (real_inner_le_norm _ _).trans (mul_le_mul a3 h3 (norm_nonneg _) (by positivity))
  have a5 : G * (1 / 3) ≤ G * (1 / ‖y - 0‖) := by
    refine mul_le_mul_of_nonneg_left ?_ hG.le
    exact one_div_le_one_div_of_le (by linarith) h3
  rw [e, inner_add_left, inner_add_left, a1]
  linarith

/-- **T1 in the same body**: what starts in the halo that sits round the stars leads to them, the torn-off
piece notwithstanding. -/
theorem home_halo_leads {G : ℝ} (hG : 0 < G) {x : Space} (hx : ‖x - 0‖ ≤ 3) :
    LeadsTo (tornGalaxy.pull G) x 0 1 := by
  obtain ⟨g, hg⟩ := exists_way (tornGalaxy.tame hG.le) x
  exact ⟨g, hg, hg.comes_in (κ := G / 9) (by positivity) zero_le_one (by norm_num) hx
    fun y h1 h3 => tornGalaxy_inward hG h1 h3⟩

/-- **T5 in the same body**: one continuous field between 0 and 1, above nil in the whole halo round the stars
and nil in the whole torn-off piece. -/
theorem the_mark_tells_the_torn_piece {G μ : ℝ} (hG : 0 < G) (hμ : 0 < μ) :
    Continuous (mark (tornGalaxy.pull G) (Metric.closedBall 0 1) μ) ∧
    (∀ x : Space, ‖x - 0‖ ≤ 3 → 0 < mark (tornGalaxy.pull G) (Metric.closedBall 0 1) μ x) ∧
    ∀ x : Space, ‖x - (20 : ℝ) • e1‖ ≤ 1 → mark (tornGalaxy.pull G) (Metric.closedBall 0 1) μ x = 0 := by
  have hT := tornGalaxy.tame hG.le
  have inward : ∀ y : Space, ‖y - 0‖ = 1 → inner ℝ (tornGalaxy.pull G y) (y - 0) < 0 := fun y hy => by
    have h1 := tornGalaxy_inward hG (y := y) hy.ge (by rw [hy]; norm_num)
    have h2 : 0 < G / 9 := by positivity
    linarith
  refine ⟨mark_continuous hT hμ inward, fun x hx => ?_, fun x hx => ?_⟩
  · rw [mark_pos_iff, comes_iff_leads inward]; exact home_halo_leads hG hx
  · refine mark_of_never fun h => ?_
    exact (torn_piece_keeps hG hx).2 ((comes_iff_leads inward).1 h)

/-- **T1 speaks of something**: stars with a millionth of the mass of their halo, and a halo 100 times wider
than they are. From everywhere the way down leads to them. -/
theorem few_stars_are_enough {G : ℝ} (hG : 0 < G) (x : Space) :
    LeadsTo ((Body.mk [evenBall 0 1 1 zero_le_one one_pos]
      [evenBall 0 1000000 100 (by norm_num) (by norm_num)]).pull G) x 0 1 := by
  refine halo_leads_to_its_stars hG _ one_pos (fun p hp => ?_) ⟨_, List.mem_cons_self .., ?_⟩
    (fun p hp => ?_) x
  · obtain rfl := List.mem_singleton.1 hp; rfl
  · show (0 : ℝ) < 1 * (min 1 1 / 1) ^ 3; norm_num
  · obtain rfl := List.mem_singleton.1 hp; exact Or.inr (about_is_hollow rfl)

/-- **T1 (a) speaks of something** too: in the same body every way down tends to the middle of the stars. -/
theorem few_stars_draw_to_their_middle {G : ℝ} (hG : 0 < G) {x : Space} {g : ℝ → Space}
    (hg : IsWay ((Body.mk [evenBall 0 1 1 zero_le_one one_pos]
      [evenBall 0 1000000 100 (by norm_num) (by norm_num)]).pull G) x g) : Tendsto g atTop (𝓝 0) := by
  refine halo_tends_to_its_stars hG _ (fun p hp => ?_) (fun r hr => ⟨_, List.mem_cons_self .., ?_⟩)
    (fun p hp => ?_) hg
  · obtain rfl := List.mem_singleton.1 hp; rfl
  · show (0 : ℝ) < 1 * (min r 1 / 1) ^ 3
    have := lt_min hr one_pos; positivity
  · obtain rfl := List.mem_singleton.1 hp; exact about_is_hollow rfl

/-- **The demand of T1 (c) can be met** by calm charge that does not lie round the stars: an even ball with a
hundredth of their mass, at the distance 4 of their radii. -/
theorem robust_demand_can_be_met {y : Space} (hy : 1 ≤ ‖y - 0‖) :
    inner ℝ (pullOf 1 [evenBall ((4 : ℝ) • e1) (1 / 100) 1 (by norm_num) one_pos] y) (y - 0) <
      ‖pullOf 1 [evenBall 0 1 1 zero_le_one one_pos] y‖ * ‖y - 0‖ := by
  set p : Piece := evenBall 0 1 1 zero_le_one one_pos with hp
  set q : Piece := evenBall ((4 : ℝ) • e1) (1 / 100) 1 (by norm_num) one_pos with hq
  have hqn : ‖q.c - 0‖ = 4 := by
    show ‖(4 : ℝ) • e1 - 0‖ = 4; rw [sub_zero, norm_smul_e1]; norm_num
  have hy0 : 0 < ‖y - 0‖ := by linarith
  have e1' : pullOf 1 [q] y = q.pull 1 y := by simp
  have e2 : pullOf 1 [p] y = p.pull 1 y := by simp
  have hst : ‖p.pull 1 y‖ * ‖y - 0‖ = 1 / ‖y - 0‖ := by
    have h1 : p.M ‖y - p.c‖ = 1 := by
      have : p.R ≤ ‖y - p.c‖ := hy
      rw [p.edge this]; exact evenBall_mass ..
    have h2 : p.c = 0 := rfl
    rw [p.norm_pull zero_le_one, h1, h2]; field_simp
  rw [e1', e2, hst]
  rcases le_or_gt 4 ‖y - 0‖ with h4 | h4
  · -- far out the light piece pulls inward too
    have h5 := never_pulls_away_outside zero_le_one q (s := 0) (y := y) (by rw [hqn]; exact h4)
    have : 0 < 1 / ‖y - 0‖ := by positivity
    linarith
  · have h5 : ‖q.pull 1 y‖ ≤ 1 / 100 := by
      have h6 := q.norm_pull_le zero_le_one y
      have h7 : (1 : ℝ) * (q.D * q.R) = 1 / 100 := by
        show (1 : ℝ) * (1 / 100 / 1 ^ 3 * 1) = 1 / 100; norm_num
      rwa [h7] at h6
    have h8 := real_inner_le_norm (q.pull 1 y) (y - 0)
    have h9 : ‖q.pull 1 y‖ * ‖y - 0‖ ≤ 1 / 100 * 4 := mul_le_mul h5 h4.le (norm_nonneg _) (by norm_num)
    have h10 : 1 / 4 < 1 / ‖y - 0‖ := one_div_lt_one_div_of_lt hy0 h4
    linarith

/-! ## 2. T1 altered -/

/-- An even shell of stars or calm charge: nothing inside `r1`. -/
def evenShell (c : Space) (m r1 R : ℝ) (hm : 0 ≤ m) (h1 : 0 ≤ r1) (hR : r1 < R) : Piece where
  c := c
  M r := m / (R ^ 3 - r1 ^ 3) * (max r1 (min r R) ^ 3 - r1 ^ 3)
  R := R
  D := m / (R ^ 3 - r1 ^ 3)
  edge_pos := h1.trans_lt hR
  nil := by rw [min_eq_left (h1.trans hR.le), max_eq_left h1]; ring
  mono r s hr hrs := by
    have h0 : 0 ≤ m / (R ^ 3 - r1 ^ 3) :=
      div_nonneg hm (by have := pow_le_pow_left₀ h1 hR.le 3; linarith)
    have h2 : max r1 (min r R) ≤ max r1 (min s R) := max_le_max_left _ (min_le_min_right R hrs)
    have h3 := pow_le_pow_left₀ (h1.trans (le_max_left r1 (min r R))) h2 3
    exact mul_le_mul_of_nonneg_left (by linarith) h0
  dens r s hr hrs := by
    have h0 : 0 ≤ m / (R ^ 3 - r1 ^ 3) :=
      div_nonneg hm (by have := pow_le_pow_left₀ h1 hR.le 3; linarith)
    have hs : 0 ≤ s := hr.trans hrs
    have key : max r1 (min s R) ^ 3 - max r1 (min r R) ^ 3 ≤ s ^ 3 - r ^ 3 := by
      have hrs3 := pow_le_pow_left₀ hr hrs 3
      have hmono : min r R ^ 3 ≤ max r1 (min r R) ^ 3 :=
        pow_le_pow_left₀ (le_min hr (h1.trans hR.le)) (le_max_right _ _) 3
      have hlow : r1 ^ 3 ≤ max r1 (min r R) ^ 3 := pow_le_pow_left₀ h1 (le_max_left _ _) 3
      rcases le_total (min s R) r1 with h | h
      · rw [max_eq_left h]; linarith
      · rw [max_eq_right h]
        rcases le_total r R with h2 | h2
        · rw [min_eq_left h2] at hmono
          have h4 : min s R ^ 3 ≤ s ^ 3 := pow_le_pow_left₀ (le_min hs (h1.trans hR.le)) (min_le_left _ _) 3
          rw [min_eq_left h2]; linarith
        · rw [min_eq_right h2] at hmono
          have h4 : min s R ^ 3 ≤ R ^ 3 :=
            pow_le_pow_left₀ (le_min hs (h1.trans hR.le)) (min_le_right _ _) 3
          rw [min_eq_right h2]; linarith
    calc m / (R ^ 3 - r1 ^ 3) * (max r1 (min s R) ^ 3 - r1 ^ 3)
          - m / (R ^ 3 - r1 ^ 3) * (max r1 (min r R) ^ 3 - r1 ^ 3)
        = m / (R ^ 3 - r1 ^ 3) * (max r1 (min s R) ^ 3 - max r1 (min r R) ^ 3) := by ring
      _ ≤ m / (R ^ 3 - r1 ^ 3) * (s ^ 3 - r ^ 3) := mul_le_mul_of_nonneg_left key h0
  edge r hr := by rw [min_eq_right hr, min_self]

/-- Where nothing pulls, a bit rests. -/
theorem rests {F : Space → Space} {x : Space} (h : F x = 0) : IsWay F x fun _ => x :=
  ⟨rfl, fun t _ => by rw [h]; exact (hasDerivAt_const t x).hasDerivWithinAt⟩

/-- **T1 as it was handed over is false.** "All pieces round about the same `s`, star mass above nil, then
every way down tends to `s`": if the stars are a hollow shell, a bit in the hollow is not pulled and stays
where it is. -/
theorem T1_to_the_letter_is_false :
    ¬ ∀ (b : Body) (s : Space), (∀ p ∈ b.stars, p.c = s) → (∀ p ∈ b.calm, p.c = s) → 0 < massOf b.stars →
      ∀ (x : Space) (g : ℝ → Space), IsWay (b.pull 1) x g → Tendsto g atTop (𝓝 s) := by
  intro h
  set p : Piece := evenShell 0 1 1 2 zero_le_one zero_le_one (by norm_num) with hp
  have hm : p.mass = 1 := by
    show (1 : ℝ) / (2 ^ 3 - 1 ^ 3) * (max 1 (min 2 2) ^ 3 - 1 ^ 3) = 1; norm_num
  have h0 : (Body.mk [p] []).pull 1 ((1 / 2 : ℝ) • e1) = 0 := by
    have hM : p.M ‖(1 / 2 : ℝ) • e1 - p.c‖ = 0 := by
      have : ‖(1 / 2 : ℝ) • e1 - p.c‖ = 1 / 2 := by
        show ‖(1 / 2 : ℝ) • e1 - 0‖ = 1 / 2; rw [sub_zero, norm_smul_e1]; norm_num
      rw [this]
      show (1 : ℝ) / (2 ^ 3 - 1 ^ 3) * (max 1 (min (1 / 2) 2) ^ 3 - 1 ^ 3) = 0
      norm_num
    have h2 : p.pull 1 ((1 / 2 : ℝ) • e1) = 0 := by unfold Piece.pull; rw [hM]; simp
    simp only [Body.pull, pullOf_cons, pullOf_nil, h2, add_zero]
  have h1 := h ⟨[p], []⟩ 0 (fun q hq => by obtain rfl := List.mem_singleton.1 hq; rfl) (by simp)
    (by simp [hm]) _ _ (rests h0)
  have h2 := tendsto_nhds_unique h1 tendsto_const_nhds
  have h3 : ‖(1 / 2 : ℝ) • e1‖ = 0 := by rw [← h2, norm_zero]
  rw [norm_smul_e1] at h3; norm_num at h3

/-- **A halo without stars has a foot too, and no stars are there.** Calm charge alone, round about `c`: every
way down tends to `c`. So no ball of stars that does not reach `c` is led to. -/
theorem calm_charge_alone {G : ℝ} (hG : 0 < G) (L : List Piece) {c : Space} (about : ∀ p ∈ L, p.c = c)
    (some_mass : ∀ r, 0 < r → ∃ p ∈ L, 0 < p.M r) (x : Space) :
    (∀ g, IsWay ((Body.mk [] L).pull G) x g → Tendsto g atTop (𝓝 c)) ∧
      ∀ s R, R < ‖c - s‖ → ¬ LeadsTo ((Body.mk [] L).pull G) x s R := by
  have e : (Body.mk [] L).pull G = (Body.mk L []).pull G := by
    funext y; simp [Body.pull]
  rw [e]
  have h1 : ∀ g, IsWay ((Body.mk L []).pull G) x g → Tendsto g atTop (𝓝 c) := fun g hg =>
    halo_tends_to_its_stars hG (Body.mk L []) about some_mass (by simp) hg
  refine ⟨h1, fun s R hR h => ?_⟩
  obtain ⟨g, hg, T, _, H⟩ := h
  have h2 : ‖c - s‖ ≤ R := by
    refine le_of_tendsto (((h1 g hg).sub_const s).norm) ?_
    filter_upwards [eventually_ge_atTop T] with t ht using H t ht
  linarith

/-- **T1 for stars that do not sit at the foot of their halo is false, if their pull is the weaker one.** The halo
is one round piece of calm charge, of any shape; the star ball lies off its middle. If at every distance `r` from its
middle, from `η` out to `S`, it pulls harder (by some `κ`) than the stars pull anywhere, then the way down from every
place within `S` ends within `η` of that middle and not at the stars: the rule lets all of it go. -/
theorem stars_off_the_foot {G : ℝ} (hG : 0 ≤ G) {stars : List Piece} {q : Piece} {s : Space} {R S η B κ : ℝ}
    (hη : 0 < η) (hηS : η ≤ S) (hκ : 0 < κ) (weak : ∀ y, ‖pullOf G stars y‖ ≤ B)
    (strong : ∀ r, η ≤ r → r ≤ S → B + κ ≤ G * (q.M r / r ^ 2)) (off : η + R < ‖q.c - s‖) {x : Space}
    (hx : ‖x - q.c‖ ≤ S) :
    LeadsTo ((Body.mk stars [q]).pull G) x q.c η ∧ ¬ LeadsTo ((Body.mk stars [q]).pull G) x s R := by
  have hT := (Body.mk stars [q]).tame hG
  obtain ⟨g, hg⟩ := exists_way hT x
  have h1 : LeadsTo ((Body.mk stars [q]).pull G) x q.c η := by
    refine ⟨g, hg, hg.comes_in (κ := κ * η) (by positivity) hη.le hηS hx fun y hy1 hy2 => ?_⟩
    have hy0 : 0 < ‖y - q.c‖ := hη.trans_le hy1
    have e : (Body.mk stars [q]).pull G y = pullOf G stars y + q.pull G y := by simp [Body.pull]
    have a1 := (real_inner_le_norm (pullOf G stars y) (y - q.c)).trans
      (mul_le_mul_of_nonneg_right (weak y) hy0.le)
    have a2 : inner ℝ (q.pull G y) (y - q.c) = -(G * (q.M ‖y - q.c‖ / ‖y - q.c‖ ^ 2) * ‖y - q.c‖) := by
      rw [q.pull_inner_self]; field_simp
    have a3 := mul_le_mul_of_nonneg_right (strong _ hy1 hy2) hy0.le
    have a4 := mul_le_mul_of_nonneg_left hy1 hκ.le
    rw [e, inner_add_left, a2]
    linarith
  exact ⟨h1, fun h2 => one_foot_only hT (by linarith) ⟨h1, h2⟩⟩

/-- **The same for an even ball** of calm charge, mass `m`, radius `S`; in it stars, mass `n`, radius `R`, at the
distance `h` from its middle. It is enough that the stars are so light that `n S³ < m R² η` for some `η` with
`η + R < h`. -/
theorem few_stars_off_the_middle {G : ℝ} (hG : 0 < G) {c s : Space} {m S n R η : ℝ} (hm : 0 ≤ m) (hS : 0 < S)
    (hn : 0 ≤ n) (hR : 0 < R) (hη : 0 < η) (hηS : η ≤ S) (light : n * S ^ 3 < m * R ^ 2 * η)
    (off : η + R < ‖c - s‖) {x : Space} (hx : ‖x - c‖ ≤ S) :
    LeadsTo ((Body.mk [evenBall s n R hn hR] [evenBall c m S hm hS]).pull G) x c η ∧
      ¬ LeadsTo ((Body.mk [evenBall s n R hn hR] [evenBall c m S hm hS]).pull G) x s R := by
  have gap : 0 < m * η / S ^ 3 - n / R ^ 2 := by
    rw [sub_pos, div_lt_div_iff₀ (by positivity) (by positivity)]; linarith
  refine stars_off_the_foot hG.le (q := evenBall c m S hm hS) (B := G * (n / R ^ 2))
    (κ := G * (m * η / S ^ 3 - n / R ^ 2)) hη hηS (by positivity) (fun y => ?_) (fun r h1 h2 => ?_) off hx
  · have h2 := (evenBall s n R hn hR).norm_pull_le hG.le y
    have h3 : G * ((evenBall s n R hn hR).D * (evenBall s n R hn hR).R) = G * (n / R ^ 2) := by
      show G * (n / R ^ 3 * R) = _; field_simp
    rw [h3] at h2; simpa using h2
  · have hr : 0 < r := hη.trans_le h1
    have h3 : (evenBall c m S hm hS).M r = m * (r / S) ^ 3 := by
      show m * (min r S / S) ^ 3 = _; rw [min_eq_left h2]
    have h4 : m * (r / S) ^ 3 / r ^ 2 = m / S ^ 3 * r := by field_simp
    have h5 : m * η / S ^ 3 = m / S ^ 3 * η := by ring
    have h6 := mul_le_mul_of_nonneg_left h1 (show 0 ≤ m / S ^ 3 by positivity)
    rw [h3, h4, ← mul_add]
    exact mul_le_mul_of_nonneg_left (by linarith) hG.le

/-- The same with numbers: a halo ten times as wide as the stars, their middle two of their radii off its
middle. If the stars have less than a thousandth of the mass of the halo, no way down from the halo leads to
them. -/
theorem few_stars_off_the_middle_with_numbers {G : ℝ} (hG : 0 < G) {c s : Space} {m n R : ℝ} (hm : 0 ≤ m)
    (hn : 0 ≤ n) (hR : 0 < R) (light : 1000 * n < m) (off : 2 * R ≤ ‖c - s‖) {x : Space}
    (hx : ‖x - c‖ ≤ 10 * R) :
    ¬ LeadsTo ((Body.mk [evenBall s n R hn hR] [evenBall c m (10 * R) hm (by linarith)]).pull G) x s R := by
  have hm0 : 0 < m := by linarith
  have h0 : 0 ≤ 1000 * n / m := by positivity
  have h1 : 1000 * n / m < 1 := (div_lt_one hm0).2 light
  have h2 : (1000 * n / m + 1) / 2 * R < R := by
    have := mul_lt_mul_of_pos_right (show (1000 * n / m + 1) / 2 < 1 by linarith) hR
    linarith
  refine (few_stars_off_the_middle hG (η := (1000 * n / m + 1) / 2 * R) hm (by linarith) hn hR (by positivity)
    (by linarith) ?_ (by linarith) hx).2
  have h3 := mul_lt_mul_of_pos_right (show 1000 * n < (1000 * n + m) / 2 by linarith) (show 0 < R ^ 3 by positivity)
  have h4 : m * R ^ 2 * ((1000 * n / m + 1) / 2 * R) = (1000 * n + m) / 2 * R ^ 3 := by field_simp
  rw [h4]
  linarith [show n * (10 * R) ^ 3 = 1000 * n * R ^ 3 by ring]

/-! ## 3. T2 and T3 altered -/

/-- **T2 without its inequality is false.** Stars of mass 1, radius 1; a torn-off piece of calm charge, mass
1/100, radius 1, at the distance 4. It lies apart, like the piece in T2, but it is too light: from every place,
its own middle too, the way down leads to the stars. -/
theorem without_the_inequality :
    ¬ ∀ (stars : Piece) (q : Piece) (s : Space), stars.c = s → stars.R + q.R < ‖q.c - s‖ → 0 < q.mass →
      ¬ LeadsTo ((Body.mk [stars] [q]).pull 1) q.c s stars.R := by
  intro h
  set p : Piece := evenBall 0 1 1 zero_le_one one_pos with hp
  set q : Piece := evenBall ((4 : ℝ) • e1) (1 / 100) 1 (by norm_num) one_pos with hq
  have hqn : ‖q.c‖ = 4 := by show ‖(4 : ℝ) • e1‖ = 4; rw [norm_smul_e1]; norm_num
  refine h p q 0 rfl (by rw [sub_zero, hqn]; show (1 : ℝ) + 1 < 4; norm_num)
    (by rw [hq, evenBall_mass]; norm_num) ?_
  refine too_light_for_a_foot one_pos (stars := [p]) (near := []) (s := 0) (by norm_num) one_pos one_pos
    (fun p' hp' => by obtain rfl := List.mem_singleton.1 hp'; rfl) ?_ _
  have h1 : inside ([p] ++ []) 1 = 1 := by
    have h2 : p.M 1 = 1 := evenBall_mass 0 1 1 zero_le_one one_pos
    simp [inside, h2]
  have h3 : ‖(4 : ℝ) • e1 - 0‖ = 4 := by rw [sub_zero]; exact hqn
  rw [h1, h3]; norm_num

/-- **T3 with "comes to" in place of "leads to" is false.** Two star bodies lie apart: the heavy small ball
and the light ball of T4, both of stars now. The way down from the middle of the light one comes to both: it
starts in the one and ends in the other. -/
theorem comes_to_both :
    ∃ (b : Body) (x s s' : Space) (R R' : ℝ), R + R' < ‖s - s'‖ ∧
      ComesTo (b.pull 1) x (Metric.closedBall s R) ∧ ComesTo (b.pull 1) x (Metric.closedBall s' R') := by
  refine ⟨⟨[someStars, smallCalm], []⟩, (2 : ℝ) • e1, 0, (2 : ℝ) • e1, 1 / 2, 1, ?_, ?_, ?_⟩
  · rw [zero_sub, norm_neg, norm_smul_e1]; norm_num
  · have e : (Body.mk [someStars, smallCalm] []).pull 1 = smallBody.pull 1 := by
      funext y; simp [Body.pull, smallBody]
    rw [e]; exact (smallBody_leads one_pos _).comesTo
  · obtain ⟨g, hg⟩ := exists_way ((Body.mk [someStars, smallCalm] []).tame zero_le_one) ((2 : ℝ) • e1)
    exact ⟨g, hg, 0, le_refl 0, by rw [hg.start]; exact Metric.mem_closedBall_self zero_le_one⟩

/-- **"At least one foot" is false as well.** Between two equal balls of stars there is a place where the pulls
cancel. A bit there rests for ever and leads to neither. (So "one foot only" can not be made "exactly one".) -/
theorem no_foot_at_all :
    ∃ (b : Body) (x s s' : Space) (R R' : ℝ), b.stars.length = 2 ∧ b.calm = [] ∧
      ¬ LeadsTo (b.pull 1) x s R ∧ ¬ LeadsTo (b.pull 1) x s' R' := by
  set p : Piece := evenBall ((3 : ℝ) • e1) 1 1 zero_le_one one_pos with hp
  set q : Piece := evenBall ((-3 : ℝ) • e1) 1 1 zero_le_one one_pos with hq
  have hT := (Body.mk [p, q] []).tame zero_le_one
  have h0 : (Body.mk [p, q] []).pull 1 0 = 0 := by
    have n1 : ‖(0 : Space) - p.c‖ = 3 := by
      show ‖(0 : Space) - (3 : ℝ) • e1‖ = 3; rw [zero_sub, norm_neg, norm_smul_e1]; norm_num
    have n2 : ‖(0 : Space) - q.c‖ = 3 := by
      show ‖(0 : Space) - (-3 : ℝ) • e1‖ = 3; rw [zero_sub, norm_neg, norm_smul_e1]; norm_num
    have m1 : p.M 3 = q.M 3 := rfl
    have c1 : p.c = (3 : ℝ) • e1 := rfl
    have c2 : q.c = (-3 : ℝ) • e1 := rfl
    simp only [Body.pull, pullOf_cons, pullOf_nil, add_zero]
    unfold Piece.pull
    rw [n1, n2, m1, c1, c2]; module
  have hrest := rests h0
  refine ⟨⟨[p, q], []⟩, 0, (3 : ℝ) • e1, (-3 : ℝ) • e1, 1, 1, rfl, rfl, fun h => ?_, fun h => ?_⟩
  · obtain ⟨T, _, H⟩ := (hrest.leadsTo_iff hT).1 h
    have := H T (le_refl T)
    rw [zero_sub, norm_neg, norm_smul_e1] at this; norm_num at this
  · obtain ⟨T, _, H⟩ := (hrest.leadsTo_iff hT).1 h
    have := H T (le_refl T)
    rw [zero_sub, norm_neg, norm_smul_e1] at this; norm_num at this

/-! ## 4. T4 altered -/

/-- **If the whole way may be read, T4 is false.** Two pulls that agree at every place of the way down from
`x` give the same answer. So what T4 forbids to a test near the bit, a test along the way can do. -/
theorem whole_way_decides {F F' : Space → Space} (hF : Tame F) (hF' : Tame F') {x : Space} {g : ℝ → Space}
    (hg : IsWay F x g) (same : ∀ t, 0 ≤ t → F (g t) = F' (g t)) (s : Space) (R : ℝ) :
    LeadsTo F x s R ↔ LeadsTo F' x s R := by
  have hg' : IsWay F' x g := ⟨hg.start, fun t ht => by rw [← same t ht]; exact hg.down t ht⟩
  rw [hg.leadsTo_iff hF, hg'.leadsTo_iff hF']

/-! ## 5. T5 and T6 altered

In all of them the body is the first one of T4: the stars are the ball of radius 1 about `2 e1`, and the way
down leads to the small ball about the origin. -/

/-- From the origin the way down never comes to the stars. -/
theorem never_from_the_origin {G : ℝ} (hG : 0 < G) :
    ¬ ComesTo (smallBody.pull G) 0 (Metric.closedBall ((2 : ℝ) • e1) 1) := by
  have hT := smallBody.tame hG.le
  obtain ⟨g, hg⟩ := exists_way hT 0
  rw [hg.comesTo_iff hT]
  rintro ⟨t, ht, hin⟩
  rw [mem_closedBall_iff_norm] at hin
  have h1 : ‖g t - 0‖ ≤ 1 / 2 := hg.stays (by rw [sub_zero, norm_zero]; norm_num)
    (fun y hy => smallBody_inward hG hy.ge) ht
  have h2 : ‖(2 : ℝ) • e1‖ = 2 := by rw [norm_smul_e1]; norm_num
  have h3 := norm_sub_norm_le ((2 : ℝ) • e1) (g t)
  rw [norm_sub_rev] at h3
  rw [sub_zero] at h1
  linarith

/-- **T5 with `μ = 0` is false**: the field that is 1 everywhere is a bounded mark, and it is above nil at a
place from which the way down never comes to the stars. -/
theorem without_fading :
    ∃ (b : Body) (s x : Space) (R : ℝ) (lam : Space → ℝ), IsMark (b.pull 1) (Metric.closedBall s R) 0 lam ∧
      (∀ x, |lam x| ≤ 1) ∧ 0 < lam x ∧ ¬ ComesTo (b.pull 1) x (Metric.closedBall s R) := by
  refine ⟨smallBody, (2 : ℝ) • e1, 0, 1, fun _ => 1, ⟨fun _ _ => rfl, ?_, ?_⟩, fun x => by simp,
    one_pos, never_from_the_origin one_pos⟩
  · intro x g _ T _ _; exact continuousOn_const
  · intro x g _ T _ _; rw [zero_mul]; exact hasDerivAt_const T _

/-- **T5 without the bound is false**: there is a mark, with `μ` as one likes, that is above nil at a place from
which the way down never comes to the stars. -/
theorem without_the_bound (μ : ℝ) :
    ∃ (b : Body) (s x : Space) (R : ℝ) (lam : Space → ℝ), IsMark (b.pull 1) (Metric.closedBall s R) μ lam ∧
      0 < lam x ∧ ¬ ComesTo (b.pull 1) x (Metric.closedBall s R) := by
  have hT := smallBody.tame zero_le_one
  have hK : IsClosed (Metric.closedBall ((2 : ℝ) • e1) 1) := Metric.isClosed_closedBall
  -- a place in the small ball where something pulls: its surface, on the far side
  set x0 : Space := (-(1 / 2) : ℝ) • e1 with hx0
  have hn : ‖x0 - 0‖ = 1 / 2 := by rw [sub_zero, hx0, norm_smul_e1, abs_neg]; norm_num
  have hpull : smallBody.pull 1 x0 ≠ 0 := by
    intro h0
    have h1 := smallBody_inward one_pos (y := x0) hn.ge
    rw [h0, inner_zero_left] at h1; exact lt_irrefl _ h1
  have hnever : ¬ ComesTo (smallBody.pull 1) x0 (Metric.closedBall ((2 : ℝ) • e1) 1) := by
    obtain ⟨g, hg⟩ := exists_way hT x0
    rw [hg.comesTo_iff hT]
    rintro ⟨t, ht, hin⟩
    rw [mem_closedBall_iff_norm] at hin
    have h1 : ‖g t - 0‖ ≤ 1 / 2 := hg.stays hn.le (fun y hy => smallBody_inward one_pos hy.ge) ht
    have h2 : ‖(2 : ℝ) • e1‖ = 2 := by rw [norm_smul_e1]; norm_num
    have h3 := norm_sub_norm_le ((2 : ℝ) • e1) (g t)
    rw [norm_sub_rev] at h3
    rw [sub_zero] at h1
    linarith
  obtain ⟨lam, h1, h2⟩ := other_marks_without_bound hT (smallBody.pot_slope zero_le_one) hK μ hnever hpull
  exact ⟨smallBody, _, x0, 1, lam, h1, by rw [h2]; exact one_pos, hnever⟩

/-- **T5 as it was handed over is false: a jump on arrival must be forbidden.** The field that is 1 at the stars
and nil outside is bounded and runs with `d/dt lam = μ lam` as long as the stars are not reached; but it is nil
at places from which the way down leads to the stars. -/
theorem T5_to_the_letter_is_false (μ : ℝ) :
    ∃ (b : Body) (s x : Space) (R : ℝ) (lam : Space → ℝ),
      (∀ y ∈ Metric.closedBall s R, lam y = 1) ∧
      (∀ y g, IsWay (b.pull 1) y g → ∀ T, 0 < T → (∀ t, 0 ≤ t → t ≤ T → g t ∉ Metric.closedBall s R) →
        HasDerivAt (fun t => lam (g t)) (μ * lam (g T)) T) ∧
      (∀ y, |lam y| ≤ 1) ∧ lam x = 0 ∧ LeadsTo (b.pull 1) x s R := by
  classical
  set K := Metric.closedBall ((2 : ℝ) • e1) 1 with hKd
  have hK : IsClosed K := Metric.isClosed_closedBall
  refine ⟨wideBody, (2 : ℝ) • e1, (4 : ℝ) • e1, 1, fun y => if y ∈ K then 1 else 0, fun y hy => ?_, ?_, ?_,
    ?_, (wideBody_leads one_pos _).mono (by norm_num)⟩
  · show (if y ∈ K then (1 : ℝ) else 0) = 1; rw [ite_eq_left hy]
  · intro y g hg T hT free
    have h1 : ∀ᶠ t in 𝓝 T, g t ∉ K :=
      (hg.both hT).continuousAt.eventually (hK.isOpen_compl.mem_nhds (free T hT.le (le_refl T)))
    have h2 : (fun t => if g t ∈ K then (1 : ℝ) else 0) =ᶠ[𝓝 T] fun _ => 0 := by
      filter_upwards [h1] with t ht; rw [ite_eq_right ht]
    show HasDerivAt (fun t => if g t ∈ K then (1 : ℝ) else 0) (μ * if g T ∈ K then (1 : ℝ) else 0) T
    rw [ite_eq_right (free T hT.le (le_refl T)), mul_zero]
    exact (hasDerivAt_const T (0 : ℝ)).congr_of_eventuallyEq h2
  · intro y
    show |if y ∈ K then (1 : ℝ) else 0| ≤ 1
    split_ifs <;> simp
  · have : (4 : ℝ) • e1 ∉ K := by
      rw [hKd, mem_closedBall_iff_norm, norm_sub_e1]; norm_num
    show (if (4 : ℝ) • e1 ∈ K then (1 : ℝ) else 0) = 0
    rw [ite_eq_right this]

/-- **T5 (d) without the inward surface is false**: a light ball of stars beside a heavy foot. In the ball the
mark is 1, but the way down from its middle leaves it and ends elsewhere. So the mark says "comes to", and only
with an inward surface "leads to". -/
theorem without_the_inward_surface {μ : ℝ} :
    ∃ (b : Body) (s x : Space) (R : ℝ), (∀ p ∈ b.stars, p.c = s ∧ 0 < p.M R) ∧
      mark (b.pull 1) (Metric.closedBall s R) μ x = 1 ∧ ¬ LeadsTo (b.pull 1) x s R := by
  refine ⟨smallBody, (2 : ℝ) • e1, (2 : ℝ) • e1, 1, fun p hp => ?_, ?_, smallBody_never_to_the_stars one_pos _⟩
  · obtain rfl : p = someStars := by simpa [smallBody] using hp
    refine ⟨rfl, ?_⟩
    show (0 : ℝ) < 1 * (min 1 1 / 1) ^ 3; norm_num
  · exact (mark_isMark (smallBody.tame zero_le_one) Metric.isClosed_closedBall μ).at_stars _
      (Metric.mem_closedBall_self zero_le_one)

/-- **T6 with `ν = 0` is false**: with the stars taken away (`K` empty) the field that is 1 everywhere stays so
for ever. -/
theorem in_time_without_fading :
    ∃ (b : Body) (u : ℝ → Space → ℝ), IsMarkInTime (b.pull 1) ∅ 1 0 u ∧ ∀ t x, u t x = 1 := by
  refine ⟨smallBody, fun _ _ => 1, ⟨fun _ _ _ _ => rfl, ?_, ?_⟩, fun _ _ => rfl⟩
  · intro x g _ t T _ _ _; exact continuousOn_const
  · intro x g _ t T _ _ _; rw [zero_mul]; exact hasDerivAt_const T _

end
end LCC29
