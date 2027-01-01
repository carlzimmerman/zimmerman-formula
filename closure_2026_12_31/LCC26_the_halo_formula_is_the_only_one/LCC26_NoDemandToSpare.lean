import LCC26_EnergyAlone

/-!
# LCC26, part 5: where the statement as given was wrong, and that no demand can be dropped

(a) As it was given, T1 is false: a bit at rest where nothing pulls stays there for ever, and demand (A)
says nothing of it, in no class of halos whatever.
(b) For each demand a test that meets the others and is not the rule.
(c) The inside of the halos is needed: round lone points of charge are not enough.
(d) "Three numbers" is needed: with one more number from the place other tests pass.

Lean checks mathematics, not nature. LCC26; information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC26
noncomputable section
open Set Filter Topology
open scoped NNReal Gradient

/-! ## 1. The corner: at rest where nothing pulls -/

section corner
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]

/-- A bit that is at rest where nothing pulls stays there, for all times before and after. True in every
steady field, round or not, whose pull is Lipschitz. -/
theorem rest_is_for_ever {W : E → ℝ} {K : ℝ≥0} (hK : LipschitzWith K (∇ W)) {x v : ℝ → E}
    (hm : Motion W x v) {t0 : ℝ} (h1 : v t0 = 0) (h2 : ∇ W (x t0) = 0) (t : ℝ) :
    x t = x t0 ∧ v t = 0 := by
  have hl : LipschitzWith (max 1 K) (fun q : E × E => (q.2, -(∇ W q.1))) := by
    have a : LipschitzWith K (fun q : E × E => -(∇ W q.1)) := by
      have := (hK.comp (LipschitzWith.prod_fst (α := E) (β := E))).neg
      rwa [mul_one] at this
    exact (LipschitzWith.prod_snd (α := E) (β := E)).prodMk a
  have h := ODE_solution_unique_univ (v := fun _ q => (q.2, -(∇ W q.1))) (s := fun _ => univ) (t₀ := t0)
    (f := fun t => (x t, v t)) (g := fun _ => (x t0, 0)) (fun _ => hl.lipschitzOnWith)
    (fun t => ⟨(hm.vel t).prodMk (hm.acc t), mem_univ _⟩)
    (fun t => ⟨by
      have := hasDerivAt_const t ((x t0, 0) : E × E)
      refine this.congr_deriv ?_
      show (0 : E × E) = (0, -(∇ W (x t0)))
      rw [h2, neg_zero]; rfl, mem_univ _⟩) (by simp [h1])
  have := congrFun h t
  simpa using this

/-- "Held if at rest where nothing pulls and `W < 0`; else not held." -/
def restTest : Test := fun s W g => s = 0 ∧ g = 0 ∧ W < 0

theorem restTest_meets_A {C : Set (E → ℝ)} (hC : ∀ W ∈ C, ∃ K, LipschitzWith K (∇ W)) :
    SameAlongOrbits C restTest := by
  intro W hW x v hm
  obtain ⟨K, hK⟩ := hC W hW
  have key : ∀ t t', restTest.says W (x t) (v t) → restTest.says W (x t') (v t') := by
    rintro t t' ⟨h1, h2, h3⟩
    have h := rest_is_for_ever hK hm (norm_eq_zero.mp h1) (norm_eq_zero.mp h2) t'
    exact ⟨by rw [h.2, norm_zero], by rw [h.1]; exact h2, by rw [h.1]; exact h3⟩
  exact fun t t' => ⟨key t t', key t' t⟩

/-- **T1 as it was given is false.** In no class of steady fields with Lipschitz pulls does it hold: the
test "held if at rest where nothing pulls" meets (A), (B) and (C) to the letter, and holds no bit that
moves or that is pulled, however deep it sits. Two repairs are needed: (C) has to be asked where something
pulls, and the bit at rest where nothing pulls has to be left out of the conclusion. -/
theorem as_given_is_false {C : Set (E → ℝ)} (hC : ∀ W ∈ C, ∃ K, LipschitzWith K (∇ W)) :
    SameAlongOrbits C restTest ∧ NoNewNumber restTest ∧ (∃ g, restTest 0 (-1) g) ∧
      (∃ g, ¬ restTest 1 0 g) ∧ ∀ s W g, (0 < s ∨ 0 < g) → ¬ restTest s W g := by
  refine ⟨restTest_meets_A hC, ?_, ⟨0, rfl, rfl, by norm_num⟩, ⟨0, fun h => one_ne_zero h.1⟩, ?_⟩
  · intro l s W g hl _ _
    have h2 : 0 < l ^ 2 := by positivity
    unfold restTest
    constructor
    · rintro ⟨h3, h4, h5⟩
      exact ⟨(mul_eq_zero.mp h3).resolve_left hl.ne', h4, by
        by_contra hc; push Not at hc; nlinarith [mul_nonneg h2.le hc]⟩
    · rintro ⟨h3, h4, h5⟩
      exact ⟨by rw [h3, mul_zero], h4, mul_neg_of_pos_of_neg h2 h5⟩
  · rintro s W g (h | h) ⟨h1, h2, _⟩
    · exact h.ne' h1
    · exact h.ne' h2

/-- The second repair is needed by itself: with (C) asked where something pulls, a test can still say
"no" to the bit at rest where nothing pulls and be the rule for all others. -/
def ruleButRest : Test := fun s W g => s ^ 2 / 2 + W < 0 ∧ ¬ (s = 0 ∧ g = 0)

theorem rest_stays_free {C : Set (E → ℝ)} (hC : ∀ W ∈ C, ∃ K, LipschitzWith K (∇ W))
    (hC' : ∀ W ∈ C, Differentiable ℝ W) :
    SameAlongOrbits C ruleButRest ∧ NoNewNumber ruleButRest ∧ HoldsAtRest univ ruleButRest ∧
      LetsFly univ ruleButRest ∧ ¬ ruleButRest 0 (-1) 0 ∧ rule 0 (-1) 0 := by
  refine ⟨?_, ?_, ⟨1, mem_univ _, one_pos, by norm_num, fun h => one_ne_zero h.2⟩, ?_, fun h => h.2 ⟨rfl, rfl⟩,
    by unfold rule; norm_num⟩
  · intro W hW x v hm t t'
    obtain ⟨K, hK⟩ := hC W hW
    have key : ∀ t t', (‖v t‖ = 0 ∧ ‖∇ W (x t)‖ = 0) → (‖v t'‖ = 0 ∧ ‖∇ W (x t')‖ = 0) := by
      rintro t t' ⟨h1, h2⟩
      have h := rest_is_for_ever hK hm (norm_eq_zero.mp h1) (norm_eq_zero.mp h2) t'
      exact ⟨by rw [h.2, norm_zero], by rw [h.1]; exact h2⟩
    unfold Test.says ruleButRest
    rw [hm.energy (hC' W hW) t t', show (‖v t‖ = 0 ∧ ‖∇ W (x t)‖ = 0) ↔ (‖v t'‖ = 0 ∧ ‖∇ W (x t')‖ = 0) from
      ⟨key t t', key t' t⟩]
  · intro l s W g hl hs hg
    have h1 := rule_meets_B l s W g hl hs hg
    unfold rule at h1
    unfold ruleButRest
    rw [h1, mul_eq_zero, or_iff_right hl.ne']
  · obtain ⟨s, hs, H⟩ := rule_meets_C2 (G := univ) fun ε hε => ⟨ε / 2, mem_univ _, by linarith, by linarith⟩
    refine ⟨s, hs, fun ε hε => ?_⟩
    obtain ⟨W, g, a1, a2, a3, a4, a5, a6⟩ := H ε hε
    exact ⟨W, g, a1, a2, a3, a4, a5, fun h => a6 h.1⟩

end corner

/-- The pull of a round potential is Lipschitz in space, not only along a line. -/
theorem Round.lipschitz_pull {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]
    {w f : ℝ → ℝ} (h : Round w f) : ∃ K, LipschitzWith K (∇ (pot (E := E) w)) := by
  obtain ⟨K, hK⟩ := h.lip
  have hsize : ∀ r, |f r| ≤ K * |r| := by
    intro r
    have := hK.dist_le_mul r 0
    rwa [Real.dist_eq, Real.dist_eq, h.pull_middle, sub_zero, sub_zero] at this
  have hval : ∀ x : E, ∇ (pot w) x = (f ‖x‖ / ‖x‖) • x := fun x => (h.hasGradientAt x).gradient
  have hn : ∀ x : E, ‖(f ‖x‖ / ‖x‖) • x‖ ≤ K * ‖x‖ := by
    intro x
    rw [← hval, h.norm_pull]
    simpa using hsize ‖x‖
  refine ⟨3 * K, LipschitzWith.of_dist_le_mul fun x y => ?_⟩
  rw [dist_eq_norm, dist_eq_norm, hval, hval]
  push_cast
  have hK0 : (0 : ℝ) ≤ K := K.2
  rcases eq_or_ne x 0 with rfl | hx
  · rw [smul_zero, zero_sub, zero_sub, norm_neg, norm_neg]
    exact (hn y).trans (by nlinarith [mul_nonneg hK0 (norm_nonneg y)])
  rcases eq_or_ne y 0 with rfl | hy
  · rw [smul_zero, sub_zero, sub_zero]
    exact (hn x).trans (by nlinarith [mul_nonneg hK0 (norm_nonneg x)])
  have hx0 : 0 < ‖x‖ := norm_pos_iff.mpr hx
  have hy0 : 0 < ‖y‖ := norm_pos_iff.mpr hy
  have hd : |‖x‖ - ‖y‖| ≤ ‖x - y‖ := abs_norm_sub_norm_le x y
  have e : (f ‖x‖ / ‖x‖) • x - (f ‖y‖ / ‖y‖) • y =
      ((f ‖x‖ - f ‖y‖) / ‖x‖) • x + (f ‖y‖ / ‖y‖) • ((x - y) + ((‖y‖ - ‖x‖) / ‖x‖) • x) := by
    rw [smul_add, smul_sub, smul_smul]
    have e1 : f ‖x‖ / ‖x‖ = (f ‖x‖ - f ‖y‖) / ‖x‖ + f ‖y‖ / ‖y‖ + f ‖y‖ / ‖y‖ * ((‖y‖ - ‖x‖) / ‖x‖) := by
      field_simp; ring
    rw [e1, add_smul, add_smul]
    abel
  have b1 : ‖((f ‖x‖ - f ‖y‖) / ‖x‖) • x‖ ≤ K * ‖x - y‖ := by
    rw [norm_smul, Real.norm_eq_abs, abs_div, abs_of_pos hx0, div_mul_cancel₀ _ hx0.ne']
    have := hK.dist_le_mul ‖x‖ ‖y‖
    rw [Real.dist_eq, Real.dist_eq] at this
    exact this.trans (mul_le_mul_of_nonneg_left hd hK0)
  have b2 : ‖(x - y) + ((‖y‖ - ‖x‖) / ‖x‖) • x‖ ≤ 2 * ‖x - y‖ := by
    refine (norm_add_le _ _).trans ?_
    rw [norm_smul, Real.norm_eq_abs, abs_div, abs_of_pos hx0, div_mul_cancel₀ _ hx0.ne', abs_sub_comm]
    linarith
  have b3 : |f ‖y‖ / ‖y‖| ≤ K := by
    rw [abs_div, abs_of_pos hy0, div_le_iff₀ hy0]
    simpa [abs_of_pos hy0] using hsize ‖y‖
  have b4 : ‖(f ‖y‖ / ‖y‖) • ((x - y) + ((‖y‖ - ‖x‖) / ‖x‖) • x)‖ ≤ K * (2 * ‖x - y‖) := by
    rw [norm_smul, Real.norm_eq_abs]
    exact mul_le_mul b3 b2 (norm_nonneg _) hK0
  rw [e]
  calc _ ≤ _ := norm_add_le _ _
    _ ≤ K * ‖x - y‖ + K * (2 * ‖x - y‖) := add_le_add b1 b4
    _ = 3 * K * ‖x - y‖ := by ring

theorem allBalls_lipschitz : ∀ W ∈ allBalls, ∃ K, LipschitzWith K (∇ W) := by
  rintro _ ⟨μ, R, hμ, hR, rfl⟩
  exact (ball_round hμ.le hR).lipschitz_pull

/-- The corner, for the real round halos that were asked for. -/
theorem as_given_is_false_even_balls : ∃ T : Test, SameAlongOrbits allBalls T ∧ NoNewNumber T ∧
    (∃ g, T 0 (-1) g) ∧ (∃ g, ¬ T 1 0 g) ∧ ∀ s W g, (0 < s ∨ 0 < g) → ¬ T s W g :=
  ⟨restTest, as_given_is_false allBalls_lipschitz⟩

/-- **A second corner, for halos with gravity alone.** There `W < 0` at every place, so "false at `W = 0`"
asks nothing of any bit in them: the test "`W < 0`", which holds every bit at any speed, meets (A) on all even
balls, (B), and (C) as it was given, also where something pulls. So for gravity alone the second half of (C)
has to be asked at depths as near to nil as one likes (`LetsFly`). With the push in the class `W = 0` does
occur, and (C) will do as it was given (`one_rule_with_push`). -/
theorem flies_by_at_nil_asks_nothing : SameAlongOrbits allBalls (fun _ W _ => W < 0) ∧
    NoNewNumber (fun _ W _ => W < 0) ∧ (∃ g, 0 < g ∧ (fun _ W _ => W < 0 : Test) 0 (-1) g) ∧
    (∃ g, 0 < g ∧ ¬ (fun _ W _ => W < 0 : Test) 1 0 g) ∧
    (fun _ W _ => W < 0 : Test) 2 (-1) 1 ∧ ¬ rule 2 (-1) 1 := by
  refine ⟨?_, ?_, ⟨1, one_pos, by norm_num⟩, ⟨1, one_pos, lt_irrefl _⟩, by norm_num, by unfold rule; norm_num⟩
  · rintro _ ⟨μ, R, hμ, hR, rfl⟩ x v _ t t'
    exact iff_of_true (evenBall_neg hμ hR _) (evenBall_neg hμ hR _)
  · intro l s W g hl _ _
    have h2 : 0 < l ^ 2 := by positivity
    show l ^ 2 * W < 0 ↔ W < 0
    constructor
    · intro h; by_contra hc; push Not at hc; nlinarith [mul_nonneg h2.le hc]
    · intro h; exact mul_neg_of_pos_of_neg h2 h

/-- **At `s^2/2 + W = 0` nothing can be decided:** with `≤` in place of `<` all demands are met too. -/
theorem zero_energy_stays_free : SameAlongOrbits allBalls (fun s W _ => s ^ 2 / 2 + W ≤ 0) ∧
    NoNewNumber (fun s W _ => s ^ 2 / 2 + W ≤ 0) ∧ HoldsAtRest univ (fun s W _ => s ^ 2 / 2 + W ≤ 0) ∧
    LetsFly univ (fun s W _ => s ^ 2 / 2 + W ≤ 0) ∧ ((2 : ℝ) ^ 2 / 2 + -2 ≤ 0) ∧ ¬ rule 2 (-2) 1 := by
  refine ⟨energy_test_meets_A (fun e => e ≤ 0) allBalls_differentiable, ?_,
    ⟨1, mem_univ _, one_pos, by norm_num⟩, ⟨1, one_pos, fun ε hε => ⟨-(min ε 1 / 4), ε / 2, ?_, ?_, by linarith,
      by linarith, mem_univ _, ?_⟩⟩, by norm_num, by unfold rule; norm_num⟩
  · intro l s W g hl _ _
    have h1 : (l * s) ^ 2 / 2 + l ^ 2 * W = l ^ 2 * (s ^ 2 / 2 + W) := by ring
    have h2 : 0 < l ^ 2 := by positivity
    show (l * s) ^ 2 / 2 + l ^ 2 * W ≤ 0 ↔ s ^ 2 / 2 + W ≤ 0
    rw [h1]
    constructor
    · intro h; by_contra hc; push Not at hc; nlinarith [mul_pos h2 hc]
    · intro h; exact mul_nonpos_of_nonneg_of_nonpos h2.le h
  · have := min_le_left ε 1
    have : 0 < min ε 1 := lt_min hε one_pos
    linarith
  · have : 0 < min ε 1 := lt_min hε one_pos
    linarith
  · have := min_le_right ε 1
    push Not
    linarith

/-! ## 2. No demand can be dropped -/

/-- "It is not the rule": some bit that moves or is pulled is bound, and the test does not hold it. -/
def MissesABoundBit (T : Test) : Prop :=
  ∃ s W g, 0 ≤ s ∧ W < 0 ∧ 0 < g ∧ s ^ 2 / 2 + W < 0 ∧ ¬ T s W g

private lemma lets_fly_of {T : Test} (h : ∀ W g, -(1 / 2) ≤ W → W < 0 → 0 < g → ¬ T 1 W g) :
    LetsFly univ T := by
  refine ⟨1, one_pos, fun ε hε => ?_⟩
  have h1 : 0 < min ε 1 := lt_min hε one_pos
  have h2 := min_le_left ε 1
  have h3 := min_le_right ε 1
  exact ⟨-(min ε 1 / 2), ε / 2, by linarith, by linarith, by linarith, by linarith, mem_univ _,
    h _ _ (by linarith) (by linarith) (by linarith)⟩

/-- A number times `l²` is below nil if and only if the number is. -/
theorem scale_neg {l e : ℝ} (hl : 0 < l) : l ^ 2 * e < 0 ↔ e < 0 := by
  have h2 : 0 < l ^ 2 := by positivity
  constructor
  · intro h; by_contra hc; push Not at hc; nlinarith [mul_nonneg h2.le hc]
  · intro h; exact mul_neg_of_pos_of_neg h2 h

/-- **(A) can not be dropped:** "slower than `√|W|`", `s^2 + W < 0`, meets (B) and (C). -/
theorem without_A : NoNewNumber (fun s W _ => s ^ 2 + W < 0) ∧
    HoldsAtRest univ (fun s W _ => s ^ 2 + W < 0) ∧ LetsFly univ (fun s W _ => s ^ 2 + W < 0) ∧
    MissesABoundBit (fun s W _ => s ^ 2 + W < 0) := by
  refine ⟨?_, ⟨1, mem_univ _, one_pos, by norm_num⟩, lets_fly_of ?_,
    ⟨1, -3 / 4, 1, by norm_num, by norm_num, one_pos, by norm_num, by norm_num⟩⟩
  · intro l s W g hl _ _
    show (l * s) ^ 2 + l ^ 2 * W < 0 ↔ s ^ 2 + W < 0
    rw [show (l * s) ^ 2 + l ^ 2 * W = l ^ 2 * (s ^ 2 + W) by ring]
    exact scale_neg hl
  · intro W g h1 _ _
    push Not
    linarith

/-- And on real halos that test does change its answer along an orbit. -/
theorem without_A_it_changes : ¬ SameAlongFalls allBalls (fun s W _ => s ^ 2 + W < 0) := by
  intro hA
  obtain ⟨h1, h2, h3, s, W, g, h4, h5, h6, h7, h8⟩ := without_A
  exact h8 ((one_rule balls_rich hA h1 h2 h3 h4 h5 h6.le (Or.inr h6) h7.ne).mpr h7)

/-- **(B) can not be dropped:** "energy below a number of its own" meets (A) and (C). -/
theorem without_B : SameAlongOrbits allBalls (fun s W _ => s ^ 2 / 2 + W < -(1 / 2)) ∧
    HoldsAtRest univ (fun s W _ => s ^ 2 / 2 + W < -(1 / 2)) ∧
    LetsFly univ (fun s W _ => s ^ 2 / 2 + W < -(1 / 2)) ∧
    MissesABoundBit (fun s W _ => s ^ 2 / 2 + W < -(1 / 2)) := by
  refine ⟨energy_test_meets_A (fun e => e < -(1 / 2)) allBalls_differentiable,
    ⟨1, mem_univ _, one_pos, by norm_num⟩, lets_fly_of ?_,
    ⟨0, -1 / 4, 1, le_rfl, by norm_num, one_pos, by norm_num, by norm_num⟩⟩
  intro W g h1 _ _
  push Not
  linarith

/-- **The first half of (C) can not be dropped:** "no bit is held" meets all else. -/
theorem without_C1 : SameAlongOrbits allBalls (fun _ _ _ => False) ∧ NoNewNumber (fun _ _ _ => False) ∧
    LetsFly univ (fun _ _ _ => False) ∧ MissesABoundBit (fun _ _ _ => False) :=
  ⟨energy_test_meets_A (fun _ => False) allBalls_differentiable, fun _ _ _ _ _ _ _ => Iff.rfl,
    lets_fly_of fun _ _ _ _ _ => not_false,
    ⟨0, -1, 1, le_rfl, by norm_num, one_pos, by norm_num, not_false⟩⟩

/-- **The second half of (C) can not be dropped:** "every bit is held" meets all else. -/
theorem without_C2 : SameAlongOrbits allBalls (fun _ _ _ => True) ∧ NoNewNumber (fun _ _ _ => True) ∧
    HoldsAtRest univ (fun _ _ _ => True) ∧ ¬ rule 2 (-1) 1 :=
  ⟨energy_test_meets_A (fun _ => True) allBalls_differentiable, fun _ _ _ _ _ _ _ => Iff.rfl,
    ⟨1, mem_univ _, one_pos, trivial⟩, by unfold rule; norm_num⟩

/-- A test that knows one thing that is not at the place: the depth `d` of the middle of the halo.
"Held if the energy is below a tenth of that depth." -/
def knowsTheMiddle (d : ℝ) : Test := fun s W _ => s ^ 2 / 2 + W < -(d / 10)

/-- **"Reads only the place" can not be dropped.** A test that also knows the depth of the middle of its
halo, `3 μ / (2 R)`, meets (A) in every even ball, has no new number in it (all depths are scaled
together), holds a bit at rest on the surface of every ball, lets fly every bit that is not bound, and
in every ball there are bound bits that it does not hold. -/
theorem without_the_place :
    (∀ μ R, 0 < μ → 0 < R → SameAlongOrbits {evenBall μ R} (knowsTheMiddle (3 * μ / (2 * R)))) ∧
    (∀ l d s W g, 0 < l → (knowsTheMiddle (l ^ 2 * d) (l * s) (l ^ 2 * W) g ↔ knowsTheMiddle d s W g)) ∧
    (∀ μ R, 0 < μ → 0 < R → ∀ x : Space, ‖x‖ = R →
      (knowsTheMiddle (3 * μ / (2 * R))).says (evenBall μ R) x 0) ∧
    (∀ d s W g, 0 < d → 0 ≤ s ^ 2 / 2 + W → ¬ knowsTheMiddle d s W g) ∧
    (∀ μ R, 0 < μ → 0 < R → ∃ x : Space, rule.says (evenBall μ R) x 0 ∧
      ¬ (knowsTheMiddle (3 * μ / (2 * R))).says (evenBall μ R) x 0) := by
  refine ⟨fun μ R hμ hR => ?_, fun l d s W g hl => ?_, fun μ R hμ hR x hx => ?_, fun d s W g hd he => ?_,
    fun μ R hμ hR => ?_⟩
  · refine energy_test_meets_A (fun e => e < -(3 * μ / (2 * R) / 10)) ?_
    rintro _ rfl
    exact (ball_round hμ.le hR).differentiable
  · unfold knowsTheMiddle
    have h2 : 0 < l ^ 2 := by positivity
    have h1 : (l * s) ^ 2 / 2 + l ^ 2 * W < -(l ^ 2 * d / 10) ↔
        l ^ 2 * (s ^ 2 / 2 + W + d / 10) < 0 := by
      constructor <;> intro h <;> linarith
    rw [h1, scale_neg hl]
    constructor <;> intro h <;> linarith
  · unfold Test.says knowsTheMiddle
    rw [evenBall_out hR hx.ge, hx, norm_zero]
    have h1 : 0 < μ / R := by positivity
    have h2 : 3 * μ / (2 * R) = 3 / 2 * (μ / R) := by ring
    rw [h2, neg_div]
    linarith
  · unfold knowsTheMiddle
    push Not
    linarith
  · -- at rest at a distance of ten radii
    obtain ⟨n, hn⟩ := exists_norm_eq Space (show (0 : ℝ) ≤ 10 * R by positivity)
    refine ⟨n, ?_, ?_⟩ <;>
      simp only [Test.says, rule, knowsTheMiddle, norm_zero] <;>
      rw [evenBall_out hR (by rw [hn]; linarith), hn]
    · have : 0 < μ / (10 * R) := by positivity
      rw [neg_div]; linarith
    · push Not
      have h1 : 0 < μ / R := by positivity
      have h2 : 3 * μ / (2 * R) = 3 / 2 * (μ / R) := by ring
      have h3 : -μ / (10 * R) = -(1 / 10) * (μ / R) := by field_simp
      rw [h2, h3]; linarith

/-! ## 3. The inside of the halos is needed -/

/-- The potential of a lone point of charge. -/
def point (μ : ℝ) (x : Space) : ℝ := -μ / ‖x‖

theorem point_hasGradientAt {μ : ℝ} (hμ : 0 ≤ μ) {x : Space} (hx : x ≠ 0) :
    HasGradientAt (point μ) ((μ / ‖x‖ ^ 3) • x) x := by
  have hx0 : 0 < ‖x‖ := norm_pos_iff.mpr hx
  have hR : 0 < ‖x‖ / 2 := by positivity
  have h := (ball_round hμ hR).hasGradientAt x
  have e : ballF μ (‖x‖ / 2) ‖x‖ / ‖x‖ = μ / ‖x‖ ^ 3 := by
    rw [ballF_out hx0 (by linarith)]; field_simp
  rw [e] at h
  refine h.congr_of_eventuallyEq ?_
  have : ∀ᶠ y : Space in 𝓝 x, ‖x‖ / 2 < ‖y‖ :=
    continuous_norm.continuousAt.eventually (lt_mem_nhds (by linarith))
  filter_upwards [this] with y hy
  exact (evenBall_out hR hy.le).symm

/-- There are orbits about a point that keep off it, for example the circle of radius 1 about `μ = 1`. -/
theorem circle_about_a_point : ∃ x v : ℝ → Space, Motion (point 1) x v ∧ ∀ t, x t ≠ 0 := by
  have hb := (EuclideanSpace.basisFun (Fin 3) ℝ).orthonormal
  set a : Space := EuclideanSpace.basisFun (Fin 3) ℝ 0
  set b : Space := EuclideanSpace.basisFun (Fin 3) ℝ 1
  have ha1 : ‖a‖ = 1 := hb.1 0
  have hb1 : ‖b‖ = 1 := hb.1 1
  have hab : inner ℝ a b = 0 := hb.2 (by decide)
  have hn : ∀ t : ℝ, ‖Real.cos t • a + Real.sin t • b‖ = 1 := by
    intro t
    have h1 : ‖Real.cos t • a + Real.sin t • b‖ ^ 2 = 1 := by
      rw [norm_add_sq_real, norm_smul, norm_smul, ha1, hb1, real_inner_smul_left, real_inner_smul_right, hab,
        Real.norm_eq_abs, Real.norm_eq_abs, mul_one, mul_one, sq_abs, sq_abs]
      linarith [Real.cos_sq_add_sin_sq t]
    have h2 := norm_nonneg (Real.cos t • a + Real.sin t • b)
    nlinarith
  have h0 : ∀ t : ℝ, Real.cos t • a + Real.sin t • b ≠ 0 := by
    intro t h
    have := hn t
    rw [h, norm_zero] at this
    exact zero_ne_one this
  refine ⟨fun t => Real.cos t • a + Real.sin t • b, fun t => -Real.sin t • a + Real.cos t • b,
    ⟨fun t => ((Real.hasDerivAt_cos t).smul_const a).add ((Real.hasDerivAt_sin t).smul_const b), fun t => ?_⟩, h0⟩
  refine (((Real.hasDerivAt_sin t).neg.smul_const a).add ((Real.hasDerivAt_cos t).smul_const b)).congr_deriv ?_
  rw [(point_hasGradientAt zero_le_one (h0 t)).gradient, hn t, one_pow, div_one, one_smul, neg_add, neg_smul,
    neg_smul]

/-- "Held if the energy is below a tenth of `-√μ`", read off at the place: outside all charge `|W|/√g`
is `√μ`, a speed squared made of the mass and a0. -/
def readsTheMass : Test := fun s W g => s ^ 2 / 2 + W < -(|W| / (10 * √g))

/-- **Points of charge are not enough.** On lone points of any mass, for all orbits that keep off the
point, the test above meets (A), (B) and (C), and it does not hold bits that are bound. So it is the
inside of the halos that makes the rule the only one. -/
theorem points_are_not_enough :
    (∀ μ, 0 < μ → ∀ x v : ℝ → Space, Motion (point μ) x v → (∀ t, x t ≠ 0) →
      ∀ t t', readsTheMass.says (point μ) (x t) (v t) ↔ readsTheMass.says (point μ) (x t') (v t')) ∧
    NoNewNumber readsTheMass ∧ HoldsAtRest univ readsTheMass ∧ LetsFly univ readsTheMass ∧
    MissesABoundBit readsTheMass := by
  refine ⟨?_, ?_, ⟨1, mem_univ _, one_pos, ?_⟩, lets_fly_of ?_,
    ⟨0, -1, 1 / 10000, le_rfl, by norm_num, by norm_num, by norm_num, ?_⟩⟩
  · intro μ hμ x v hm hx t t'
    have hen := hm.energy_on fun t => (point_hasGradientAt hμ.le (hx t)).differentiableAt
    have hread : ∀ t, readsTheMass.says (point μ) (x t) (v t) ↔
        ‖v t‖ ^ 2 / 2 + point μ (x t) < -(√μ / 10) := by
      intro t
      have h0 : 0 < ‖x t‖ := norm_pos_iff.mpr (hx t)
      unfold Test.says readsTheMass
      have h1 : ‖∇ (point μ) (x t)‖ = μ / ‖x t‖ ^ 2 := by
        rw [(point_hasGradientAt hμ.le (hx t)).gradient, norm_smul, Real.norm_eq_abs,
          abs_of_pos (by positivity)]
        field_simp
      have h2 : |point μ (x t)| = μ / ‖x t‖ := by
        unfold point; rw [neg_div, abs_neg, abs_of_pos (by positivity)]
      have h3 : √(μ / ‖x t‖ ^ 2) = √μ / ‖x t‖ := by
        rw [Real.sqrt_div hμ.le, Real.sqrt_sq h0.le]
      have h4 : μ / ‖x t‖ / (10 * (√μ / ‖x t‖)) = √μ / 10 := by
        have h5 : 0 < √μ := Real.sqrt_pos.mpr hμ
        have h6 : √μ * √μ = μ := Real.mul_self_sqrt hμ.le
        field_simp
        nlinarith
      rw [h1, h2, h3, h4]
    rw [hread, hread, hen t t']
  · intro l s W g hl _ _
    unfold readsTheMass
    have h2 : 0 < l ^ 2 := by positivity
    have h1 : (l * s) ^ 2 / 2 + l ^ 2 * W < -(|l ^ 2 * W| / (10 * √g)) ↔
        l ^ 2 * (s ^ 2 / 2 + W + |W| / (10 * √g)) < 0 := by
      rw [abs_mul, abs_of_pos h2, mul_div_assoc]
      constructor <;> intro h <;> linarith
    rw [h1, scale_neg hl]
    constructor <;> intro h <;> linarith
  · unfold readsTheMass
    rw [Real.sqrt_one]; norm_num
  · intro W g h1 h2 hg
    unfold readsTheMass
    push Not
    have : 0 ≤ |W| / (10 * √g) := by positivity
    linarith
  · unfold readsTheMass
    have : √(1 / 10000 : ℝ) = 1 / 100 := by
      rw [show (1 / 10000 : ℝ) = (1 / 100) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    rw [this]; norm_num

/-! ## 4. Three numbers and no more -/

/-- The density at the place, as `4 π G ρ`: even inside the ball, nil outside. -/
def density (μ R : ℝ) (x : Space) : ℝ := if ‖x‖ ≤ R then 3 * μ / R ^ 3 else 0

/-- From depth, pull and density at ONE place inside an even ball or outside it the square of its mass
can be read off. -/
def massSq (W g d : ℝ) : ℝ := if 0 < d then ((3 * g ^ 2 / d - 2 * W) / 3) ^ 3 * (3 / d) else W ^ 4 / g ^ 2

/-- A test with a fourth number, the density at the place: "bound, and `100 e^2` is more than the mass"
(the mass times a0 is a speed to the fourth). -/
def readsDensity (s W g d : ℝ) : Prop := s ^ 2 / 2 + W < 0 ∧ massSq W g d < 10 ^ 4 * (s ^ 2 / 2 + W) ^ 4

/-- **T1 is a statement on tests that read three numbers.** With a fourth number from the same place, the
density, another test meets (A) on all SINGLE even balls and for all orbits, has no new number in it (lengths
go with `l^2`, so densities with `1/l^2`), holds bits at rest, lets fly every bit that is not bound, and is
not the rule. (`LCC26_Density.lean`: with (A) asked of two balls, one inside the other, this door is shut.
`LCC26_Direction.lean`: the same story for a test that reads which way the bit moves.
`LCC26_AllFive.lean`: a test that reads all of these at once.) -/
theorem a_fourth_number_breaks_it :
    (∀ μ R, 0 < μ → 0 < R → ∀ x v : ℝ → Space, Motion (evenBall μ R) x v → ∀ t t',
      (readsDensity ‖v t‖ (evenBall μ R (x t)) ‖∇ (evenBall μ R) (x t)‖ (density μ R (x t)) ↔
       readsDensity ‖v t'‖ (evenBall μ R (x t')) ‖∇ (evenBall μ R) (x t')‖ (density μ R (x t')))) ∧
    (∀ l s W g d, 0 < l → (readsDensity (l * s) (l ^ 2 * W) g (d / l ^ 2) ↔ readsDensity s W g d)) ∧
    readsDensity 0 (-1) 1 0 ∧ (∀ s W g d, 0 ≤ s ^ 2 / 2 + W → ¬ readsDensity s W g d) ∧
    (rule 0 (-1) (1 / 1000) ∧ ¬ readsDensity 0 (-1) (1 / 1000) 0) := by
  refine ⟨?_, ?_, ?_, fun s W g d he h => absurd h.1 (not_lt.mpr he), by unfold rule; norm_num, ?_⟩
  · intro μ R hμ hR x v hm t t'
    have h := ball_halo hμ hR
    have hmass : ∀ y : Space, massSq (evenBall μ R y) ‖∇ (evenBall μ R) y‖ (density μ R y) = μ ^ 2 := by
      intro y
      have hg : ‖∇ (evenBall μ R) y‖ = ballF μ R ‖y‖ := by
        rw [evenBall, h.norm_pull]
        refine abs_of_nonneg ?_
        rcases (norm_nonneg y).eq_or_lt with h0 | h0
        · rw [← h0, h.pull_middle]
        · exact (h.pulls _ h0).le
      rw [hg]
      unfold massSq density
      rcases le_or_gt ‖y‖ R with hy | hy
      · rw [ite_eq_left hy, ite_eq_left (by positivity), evenBall_in hy, ballF_in (by rwa [abs_norm])]
        field_simp
        ring
      · have hy0 : 0 < ‖y‖ := hR.trans hy
        rw [ite_eq_right (not_le.mpr hy), ite_eq_right (lt_irrefl _), evenBall_out hR hy.le,
          ballF_out hy0 hy.le]
        field_simp
    have hen : ‖v t‖ ^ 2 / 2 + evenBall μ R (x t) = ‖v t'‖ ^ 2 / 2 + evenBall μ R (x t') :=
      hm.energy h.differentiable t t'
    unfold readsDensity
    rw [hmass, hmass, hen]
  · intro l s W g d hl
    have h2 : 0 < l ^ 2 := by positivity
    have e1 : (l * s) ^ 2 / 2 + l ^ 2 * W = l ^ 2 * (s ^ 2 / 2 + W) := by ring
    have e2 : massSq (l ^ 2 * W) g (d / l ^ 2) = l ^ 8 * massSq W g d := by
      unfold massSq
      have : 0 < d / l ^ 2 ↔ 0 < d := by
        constructor
        · intro h; by_contra hc; push Not at hc; exact absurd h (not_lt.mpr (div_nonpos_of_nonpos_of_nonneg hc h2.le))
        · intro h; positivity
      simp only [this]
      split_ifs with hd
      · field_simp
      · field_simp
    unfold readsDensity
    rw [e1, e2, scale_neg hl]
    have h8 : 0 < l ^ 8 := by positivity
    have e3 : (10 : ℝ) ^ 4 * (l ^ 2 * (s ^ 2 / 2 + W)) ^ 4 = l ^ 8 * (10 ^ 4 * (s ^ 2 / 2 + W) ^ 4) := by ring
    rw [e3, mul_lt_mul_iff_right₀ h8]
  · unfold readsDensity massSq
    norm_num
  · unfold readsDensity massSq
    norm_num

end
end LCC26
