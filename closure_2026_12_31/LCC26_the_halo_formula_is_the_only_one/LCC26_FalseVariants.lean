import LCC26_NoDemandToSpare
import LCC26_TheRule
import LCC26_ColoursMet
import LCC26_Touch

/-!
# LCC26, part 10: false variants, each one refuted

Every theorem here says that an ALTERED form of T1 to T4 is false: another number in place of 1/2, a demand
left out, another factor at the push, an energy that likes one colour, a touch without motion against each
other. (`mutate.py` does a second check: it alters the true statements in the files and Lean must refuse.)

Lean checks mathematics, not nature. LCC26; information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC26
noncomputable section
open Set Matrix
open scoped Gradient

/-! ## T1 -/

/-- **No other number than one half.** Put `c s² + W < 0` in place of `s²/2 + W < 0`, for example `c = 1`.
On the straight falls through even balls it meets (A), and lets fly a bit far away, for `c = 1/2` only. -/
theorem only_one_half (c : ℝ) : (SameAlongFalls allBalls (fun s W _ => c * s ^ 2 + W < 0) ∧
    LetsFly univ (fun s W _ => c * s ^ 2 + W < 0)) ↔ c = 1 / 2 := by
  constructor
  · rintro ⟨hA, hC2⟩
    by_contra hc
    have hB : NoNewNumber (fun s W _ => c * s ^ 2 + W < 0) := by
      intro l s W g hl _ _
      have h2 : 0 < l ^ 2 := by positivity
      show c * (l * s) ^ 2 + l ^ 2 * W < 0 ↔ c * s ^ 2 + W < 0
      rw [show c * (l * s) ^ 2 + l ^ 2 * W = l ^ 2 * (c * s ^ 2 + W) by ring]
      constructor
      · intro h; by_contra hn; push Not at hn; nlinarith [mul_nonneg h2.le hn]
      · intro h; exact mul_neg_of_pos_of_neg h2 h
    have hC1 : HoldsAtRest univ (fun s W _ => c * s ^ 2 + W < 0) :=
      ⟨1, mem_univ _, one_pos, by norm_num⟩
    have hc0 : 0 < c := by
      obtain ⟨s, hs, H⟩ := hC2
      obtain ⟨W, g, _, h2, _, _, _, h3⟩ := H 1 one_pos
      by_contra hn
      push Not at hn
      refine h3 ?_
      have : c * s ^ 2 ≤ 0 := mul_nonpos_of_nonpos_of_nonneg hn (sq_nonneg s)
      show c * s ^ 2 + W < 0
      linarith
    have key := one_rule balls_rich hA hB hC1 hC2 (s := 1) (W := -(c + 1 / 2) / 2) (g := 1) zero_le_one
      (by linarith) zero_le_one (Or.inl one_pos) (by intro h; exact hc (by linarith))
    have key' : c * 1 ^ 2 + -(c + 1 / 2) / 2 < 0 ↔ (1 : ℝ) ^ 2 / 2 + -(c + 1 / 2) / 2 < 0 := key
    rcases lt_or_gt_of_ne hc with h | h
    · have := key'.mp (by linarith)
      linarith
    · have := key'.mpr (by linarith)
      linarith
  · rintro rfl
    have e : (fun s W _ => 1 / 2 * s ^ 2 + W < 0 : Test) = rule := by
      funext s W g
      unfold rule
      rw [show 1 / 2 * s ^ 2 + W = s ^ 2 / 2 + W by ring]
    rw [e]
    exact ⟨demands_can_be_met.1.falls, demands_can_be_met.2.2.2⟩

/-- "The test is the rule", for every bit where something pulls. -/
def IsTheRule (T : Test) : Prop :=
  ∀ s W g, 0 ≤ s → W < 0 → 0 < g → s ^ 2 / 2 + W ≠ 0 → (T s W g ↔ s ^ 2 / 2 + W < 0)

private lemma not_the_rule {T : Test} (h : MissesABoundBit T) : ¬ IsTheRule T := by
  obtain ⟨s, W, g, h1, h2, h3, h4, h5⟩ := h
  exact fun H => h5 ((H s W g h1 h2 h3 h4.ne).mpr h4)

/-- "(A) can be left out" is false. -/
theorem false_without_A :
    ¬ ∀ T : Test, NoNewNumber T → HoldsAtRest univ T → LetsFly univ T → IsTheRule T := fun H =>
  not_the_rule without_A.2.2.2 (H _ without_A.1 without_A.2.1 without_A.2.2.1)

/-- "(B) can be left out" is false. -/
theorem false_without_B :
    ¬ ∀ T : Test, SameAlongOrbits allBalls T → HoldsAtRest univ T → LetsFly univ T → IsTheRule T := fun H =>
  not_the_rule without_B.2.2.2 (H _ without_B.1 without_B.2.1 without_B.2.2.1)

/-- "The first half of (C) can be left out" is false. -/
theorem false_without_C1 :
    ¬ ∀ T : Test, SameAlongOrbits allBalls T → NoNewNumber T → LetsFly univ T → IsTheRule T := fun H =>
  not_the_rule without_C1.2.2.2 (H _ without_C1.1 without_C1.2.1 without_C1.2.2.1)

/-- "The second half of (C) can be left out" is false. -/
theorem false_without_C2 :
    ¬ ∀ T : Test, SameAlongOrbits allBalls T → NoNewNumber T → HoldsAtRest univ T → IsTheRule T := fun H =>
  without_C2.2.2.2 ((H _ without_C2.1 without_C2.2.1 without_C2.2.2.1 2 (-1) 1 (by norm_num) (by norm_num)
    one_pos (by norm_num)).mp trivial)

/-- "It may know one number of the halo as a whole" is false: `T d` is a test that also knows the depth `d`
of the middle. -/
theorem false_without_the_place : ¬ ∀ T : ℝ → Test,
    (∀ μ R, 0 < μ → 0 < R → SameAlongOrbits {evenBall μ R} (T (3 * μ / (2 * R)))) →
    (∀ l d s W g, 0 < l → (T (l ^ 2 * d) (l * s) (l ^ 2 * W) g ↔ T d s W g)) →
    (∀ μ R, 0 < μ → 0 < R → ∀ x : Space, ‖x‖ = R → (T (3 * μ / (2 * R))).says (evenBall μ R) x 0) →
    (∀ d s W g, 0 < d → 0 ≤ s ^ 2 / 2 + W → ¬ T d s W g) → ∀ d, 0 < d → IsTheRule (T d) := by
  intro H
  obtain ⟨h1, h2, h3, h4, _⟩ := without_the_place
  have := H knowsTheMiddle h1 h2 h3 h4 1 one_pos 0 (-1 / 20) 1 le_rfl (by norm_num) one_pos (by norm_num)
  have h5 := this.mpr (by norm_num)
  unfold knowsTheMiddle at h5
  norm_num at h5

/-- T1 as it was given, to the letter, is false on all even balls: "true at `s = 0, W = -1`, some `g`" and
"false at `s = 1, W = 0`, some `g`" do not do. -/
theorem false_as_given : ¬ ∀ T : Test, SameAlongOrbits allBalls T → NoNewNumber T → (∃ g, T 0 (-1) g) →
    (∃ g, ¬ T 1 0 g) → ∀ s W g, 0 ≤ s → 0 ≤ g → s ^ 2 / 2 + W ≠ 0 → (T s W g ↔ s ^ 2 / 2 + W < 0) := by
  intro H
  obtain ⟨T, h1, h2, h3, h4, h5⟩ := as_given_is_false_even_balls
  exact h5 0 (-1) 1 (Or.inr one_pos) ((H T h1 h2 h3 h4 0 (-1) 1 le_rfl zero_le_one (by norm_num)).mpr (by norm_num))

/-! ## T2 -/

/-- "The rule may be written with a factor `c` other than the one the bit feels" is false. With `σ = 1`,
`c = 0`: the height of the push can not be left out for a calm bit. With `σ = 0`, `c = 1`: a bit that does
not feel the push must not be charged with it. -/
theorem false_with_another_factor {σ c : ℝ} (hc : c ≠ σ) : ¬ ∀ μ' : ℝ, 0 < μ' → ∀ x v : ℝ → Space,
    (∀ t, HasDerivAt x (v t) t) →
    (∀ t, HasDerivAt v (∇ (fun y => -evenBall 1 1 y) (x t) - σ • ∇ (fun y => -evenBall μ' 1 y) (x t)) t) →
    ∀ t t', ‖v t‖ ^ 2 / 2 + c * -evenBall μ' 1 (x t) < -evenBall 1 1 (x t) ↔
      ‖v t'‖ ^ 2 / 2 + c * -evenBall μ' 1 (x t') < -evenBall 1 1 (x t') := by
  intro H
  obtain ⟨μ', h1, x, v, h2, h3, ⟨t, h4⟩, ⟨t', h5⟩⟩ := wrong_factor_fails hc
  exact h5 ((H μ' h1 x v h2 h3 t t').mp h4)

/-! ## T3 -/

/-- "Any energy will do" is false: one that likes a mixture of colours makes one halo of two. -/
theorem false_if_colours_differ : ¬ ∀ (E : (Fin 2 → Matrix (Fin 2) (Fin 2) ℂ) → ℝ) (z : ℝ → Fin 2 → Fin 2 → ℂ),
    Turning 1 (fun _ : Fin 2 => (1 : ℝ)) (fun _ b => b) (fun _ => E) z →
    total (fun _ : Fin 2 => (1 : ℝ)) (z 0) = (1 : ℝ) • colour ![1, 0] + (1 : ℝ) • colour ![0, 1] →
    ∀ t, ¬ ∃ c : Fin 2 → ℂ, ∀ b, ∃ l : ℂ, z t b = l • c := by
  intro H
  obtain ⟨h1, h2, h3, _⟩ := without_alike_two_become_one
  exact H _ _ h1 h2 _ ⟨_, h3⟩

/-- "The parts need not be positive" is false: with a part that is Hermitian but not positive, a one-colour
charge is a sum of parts that are not of that colour. -/
theorem false_if_parts_not_positive : ¬ ∀ N1 N2 : Matrix (Fin 2) (Fin 2) ℂ, N1.IsHermitian → N2.IsHermitian →
    N1 + N2 = colour ![1, 0] → ∃ l : ℝ, N1 = l • colour ![1, 0] := by
  intro H
  obtain ⟨l, hl⟩ := H (colour ![0, 1]) (colour ![1, 0] - colour ![0, 1]) (colour_herm _)
    ((colour_herm _).sub (colour_herm _)) (by abel)
  have h1 := congrFun (congrFun hl 1) 1
  rw [colour_entry] at h1
  simp [colour, vecMulVec_apply] at h1

/-! ## T4 -/

/-- "It holds also if the two fluids do not move against each other" is false. -/
theorem false_without_motion : ¬ ∀ (uj uk Hj Hk : ℝ), Hj < 0 → Hk < 0 → ¬ MayEnd uj uk Hj Hk .inJ .inJ :=
  fun H => H 0 0 (-1) (-1) (by norm_num) (by norm_num) (without_motion.mpr le_rfl)

/-- "Both can break as soon as `w²/2` pays for the two heights" is false: it is `w²/4`. -/
theorem false_with_a_half : ¬ ∀ (uj uk Hj Hk : ℝ),
    (MayEnd uj uk Hj Hk .broken .broken ↔ -(Hj + Hk) ≤ ‖uj - uk‖ ^ 2 / 2) := by
  intro H
  have h1 := (H 1 0 (-1 / 5) (-1 / 5)).mpr (by norm_num)
  have h2 := both_break.mp h1
  norm_num at h2

/-- "It holds for unequal masses" is false: the first bit goes over, the second, twice as heavy, breaks. -/
theorem false_for_unequal_masses : ¬ ∀ (uj uk Hj Hk v1 v2 : ℝ), uj - uk ≠ 0 → Hj < 0 → Hk < 0 →
    After.inK.moves uj uk v1 → After.broken.moves uj uk v2 → v1 + 2 * v2 = uj + 2 * uk →
    ¬ ‖v1‖ ^ 2 / 2 + After.inK.height Hj Hk + 2 * (‖v2‖ ^ 2 / 2 + After.broken.height Hj Hk) ≤
      ‖uj‖ ^ 2 / 2 + Hj + 2 * (‖uk‖ ^ 2 / 2 + Hk) := by
  intro H
  obtain ⟨uj, uk, Hj, Hk, h1, h2, h3, v1, v2, h4, h5, h6, h7⟩ := without_equal_mass
  exact H uj uk Hj Hk v1 v2 h1 h2 h3 h4 h5 h6 h7

end
end LCC26
