import Mathlib

/-!
# LCC26, part 8 (T4): what a touch of two calm bits can do

Two bits of equal mass touch. The first is calm in halo `j` and moves with its fluid, velocity `uj`; the
second is calm in halo `k`, velocity `uk`. `Hj`, `Hk` are the heights of the two pushes at the place.
Afterwards each bit is calm in `j`, or calm in `k`, and then moves with that halo's fluid and has its
height, or it is broken, with any velocity and height nil.

Lean checks mathematics, not nature. LCC26; information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC26
noncomputable section

variable {V : Type*} [NormedAddCommGroup V]

/-- What a bit can be after a touch. -/
inductive After
  | inJ
  | inK
  | broken
  deriving DecidableEq

/-- Its height then. -/
def After.height (Hj Hk : ℝ) : After → ℝ
  | .inJ => Hj
  | .inK => Hk
  | .broken => 0

/-- Its velocity then: that of the halo's fluid if it is calm, any if it is broken. -/
def After.moves (uj uk : V) : After → V → Prop
  | .inJ, v => v = uj
  | .inK, v => v = uk
  | .broken, _ => True

/-- The touch may end with the first bit `a` and the second `b`: there are velocities that fit, with the
momentum kept and with kinetic energy plus height not above what it was. -/
def MayEnd (uj uk : V) (Hj Hk : ℝ) (a b : After) : Prop :=
  ∃ v1 v2 : V, a.moves uj uk v1 ∧ b.moves uj uk v2 ∧ v1 + v2 = uj + uk ∧
    ‖v1‖ ^ 2 / 2 + a.height Hj Hk + (‖v2‖ ^ 2 / 2 + b.height Hj Hk) ≤
      ‖uj‖ ^ 2 / 2 + Hj + (‖uk‖ ^ 2 / 2 + Hk)

variable {uj uk : V} {Hj Hk : ℝ}

/-- "Nothing happens" is always allowed. -/
theorem nothing_may_happen : MayEnd uj uk Hj Hk .inJ .inK :=
  ⟨uj, uk, rfl, rfl, rfl, le_rfl⟩

/-- "They change places" is always allowed; it costs nothing. -/
theorem they_may_change_places : MayEnd uj uk Hj Hk .inK .inJ :=
  ⟨uk, uj, rfl, rfl, add_comm _ _, by simp only [After.height]; linarith⟩

/-- **The second bit can not go over by itself**, nor can both end in halo `j`. It is the momentum alone
that forbids it: no height, high or low, helps. -/
theorem not_both_in_j (hw : uj - uk ≠ 0) : ¬ MayEnd uj uk Hj Hk .inJ .inJ := by
  rintro ⟨v1, v2, h1, h2, h3, _⟩
  simp only [After.moves] at h1 h2
  rw [h1, h2] at h3
  exact hw (sub_eq_zero.mpr (add_left_cancel h3))

/-- **The first bit can not go over by itself**, nor can both end in halo `k`. -/
theorem not_both_in_k (hw : uj - uk ≠ 0) : ¬ MayEnd uj uk Hj Hk .inK .inK := by
  rintro ⟨v1, v2, h1, h2, h3, _⟩
  simp only [After.moves] at h1 h2
  rw [h1, h2] at h3
  exact hw (sub_eq_zero.mpr (add_right_cancel h3).symm)

/-- **The second bit breaks alone** if and only if its height was not negative. -/
theorem second_breaks_alone : MayEnd uj uk Hj Hk .inJ .broken ↔ 0 ≤ Hk := by
  constructor
  · rintro ⟨v1, v2, h1, _, h3, h4⟩
    simp only [After.moves] at h1
    rw [h1] at h3 h4
    rw [add_left_cancel h3] at h4
    simp only [After.height] at h4
    linarith
  · intro h
    exact ⟨uj, uk, rfl, trivial, rfl, by simp only [After.height]; linarith⟩

/-- **The first bit breaks alone** if and only if its height was not negative. -/
theorem first_breaks_alone : MayEnd uj uk Hj Hk .broken .inK ↔ 0 ≤ Hj := by
  constructor
  · rintro ⟨v1, v2, _, h2, h3, h4⟩
    simp only [After.moves] at h2
    rw [h2] at h3 h4
    rw [add_right_cancel h3] at h4
    simp only [After.height] at h4
    linarith
  · intro h
    exact ⟨uj, uk, trivial, rfl, rfl, by simp only [After.height]; linarith⟩

/-- The first bit goes over and the second breaks: only if the height in `j` was not negative. -/
theorem first_over_second_breaks : MayEnd uj uk Hj Hk .inK .broken ↔ 0 ≤ Hj := by
  constructor
  · rintro ⟨v1, v2, h1, _, h3, h4⟩
    simp only [After.moves] at h1
    rw [h1, add_comm uj uk] at h3
    rw [h1, add_left_cancel h3] at h4
    simp only [After.height] at h4
    linarith
  · intro h
    exact ⟨uk, uj, rfl, trivial, add_comm _ _, by simp only [After.height]; linarith⟩

/-- The second bit goes over and the first breaks: only if the height in `k` was not negative. -/
theorem second_over_first_breaks : MayEnd uj uk Hj Hk .broken .inJ ↔ 0 ≤ Hk := by
  constructor
  · rintro ⟨v1, v2, _, h2, h3, h4⟩
    simp only [After.moves] at h2
    rw [h2, add_comm uj uk] at h3
    rw [h2, add_right_cancel h3] at h4
    simp only [After.height] at h4
    linarith
  · intro h
    exact ⟨uk, uj, trivial, rfl, add_comm _ _, by simp only [After.height]; linarith⟩

/-- So no touch changes how many calm bits a halo has, but by breaking bits. -/
theorem counts_change_only_by_breaking (hw : uj - uk ≠ 0) {a b : After}
    (h : MayEnd uj uk Hj Hk a b) (ha : a ≠ .broken) (hb : b ≠ .broken) :
    (a = .inJ ∧ b = .inK) ∨ (a = .inK ∧ b = .inJ) := by
  cases a <;> cases b
  · exact absurd h (not_both_in_j hw)
  · exact Or.inl ⟨rfl, rfl⟩
  · exact absurd rfl hb
  · exact Or.inr ⟨rfl, rfl⟩
  · exact absurd h (not_both_in_k hw)
  · exact absurd rfl hb
  · exact absurd rfl ha
  · exact absurd rfl ha
  · exact absurd rfl ha

/-- **If the two fluids do not move against each other,** a bit can go over by itself: to the halo whose
push is the lower one. -/
theorem without_motion : MayEnd uj uj Hj Hk .inJ .inJ ↔ Hj ≤ Hk := by
  constructor
  · rintro ⟨v1, v2, h1, h2, _, h4⟩
    simp only [After.moves] at h1 h2
    rw [h1, h2] at h4
    simp only [After.height] at h4
    linarith
  · intro h
    exact ⟨uj, uj, rfl, rfl, rfl, by simp only [After.height]; linarith⟩

variable [InnerProductSpace ℝ V]

private lemma two_squares (x y : V) : ‖x‖ ^ 2 / 2 + ‖y‖ ^ 2 / 2 = ‖x + y‖ ^ 2 / 4 + ‖x - y‖ ^ 2 / 4 := by
  have := parallelogram_law_with_norm ℝ x y
  nlinarith

/-- **Both break** if and only if the motion against each other pays for the two heights. -/
theorem both_break : MayEnd uj uk Hj Hk .broken .broken ↔ -(Hj + Hk) ≤ ‖uj - uk‖ ^ 2 / 4 := by
  constructor
  · rintro ⟨v1, v2, _, _, h3, h4⟩
    simp only [After.height] at h4
    have e1 := two_squares v1 v2
    have e2 := two_squares uj uk
    rw [h3] at e1
    have := sq_nonneg ‖v1 - v2‖
    linarith
  · intro h
    refine ⟨(1 / 2 : ℝ) • (uj + uk), (1 / 2 : ℝ) • (uj + uk), trivial, trivial, ?_, ?_⟩
    · rw [← add_smul]; norm_num
    · simp only [After.height]
      have e1 := two_squares ((1 / 2 : ℝ) • (uj + uk)) ((1 / 2 : ℝ) • (uj + uk))
      have e2 := two_squares uj uk
      rw [sub_self, norm_zero, ← add_smul] at e1
      norm_num at e1 ⊢
      linarith

/-- If both break, they fly apart no faster than `√(w² + 4 (Hj + Hk))`. -/
theorem speed_apart {v1 v2 : V} (h3 : v1 + v2 = uj + uk)
    (h4 : ‖v1‖ ^ 2 / 2 + ‖v2‖ ^ 2 / 2 ≤ ‖uj‖ ^ 2 / 2 + Hj + (‖uk‖ ^ 2 / 2 + Hk)) :
    ‖v1 - v2‖ ^ 2 ≤ ‖uj - uk‖ ^ 2 + 4 * (Hj + Hk) := by
  have e1 := two_squares v1 v2
  have e2 := two_squares uj uk
  rw [h3] at e1
  linarith

/-- That speed is reached, with the direction of `w` kept and no energy lost: `w'² = w² + 4 (Hj + Hk)`. For two
heights below nil this is the payment `w'² = w² - 4 cost` that the law of touches has for two bits that break. -/
theorem speed_apart_reached (hw : uj - uk ≠ 0) (h : -(Hj + Hk) ≤ ‖uj - uk‖ ^ 2 / 4) :
    ∃ v1 v2 : V, v1 + v2 = uj + uk ∧ (∃ l : ℝ, 0 ≤ l ∧ v1 - v2 = l • (uj - uk)) ∧
      ‖v1 - v2‖ ^ 2 = ‖uj - uk‖ ^ 2 + 4 * (Hj + Hk) ∧
      ‖v1‖ ^ 2 / 2 + ‖v2‖ ^ 2 / 2 = ‖uj‖ ^ 2 / 2 + Hj + (‖uk‖ ^ 2 / 2 + Hk) := by
  have hw0 : 0 < ‖uj - uk‖ := norm_pos_iff.mpr hw
  have hq : 0 ≤ (‖uj - uk‖ ^ 2 + 4 * (Hj + Hk)) / ‖uj - uk‖ ^ 2 := div_nonneg (by linarith) (by positivity)
  obtain ⟨l, hl0, hl⟩ : ∃ l : ℝ, 0 ≤ l ∧ l ^ 2 * ‖uj - uk‖ ^ 2 = ‖uj - uk‖ ^ 2 + 4 * (Hj + Hk) :=
    ⟨_, Real.sqrt_nonneg _, by rw [Real.sq_sqrt hq]; field_simp⟩
  have e1 : (1 / 2 : ℝ) • (uj + uk) + (l / 2) • (uj - uk) + ((1 / 2 : ℝ) • (uj + uk) - (l / 2) • (uj - uk)) =
      uj + uk := by module
  have e2 : (1 / 2 : ℝ) • (uj + uk) + (l / 2) • (uj - uk) - ((1 / 2 : ℝ) • (uj + uk) - (l / 2) • (uj - uk)) =
      l • (uj - uk) := by module
  have e3 : ‖l • (uj - uk)‖ ^ 2 = ‖uj - uk‖ ^ 2 + 4 * (Hj + Hk) := by
    rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, hl]
  refine ⟨_, _, e1, ⟨l, hl0, e2⟩, by rw [e2, e3], ?_⟩
  have h1 := two_squares ((1 / 2 : ℝ) • (uj + uk) + (l / 2) • (uj - uk))
    ((1 / 2 : ℝ) • (uj + uk) - (l / 2) • (uj - uk))
  have h2 := two_squares uj uk
  rw [e1, e2, e3] at h1
  linarith

/-- **T4. All that a touch can do when both heights are negative:** nothing, an exchange of places, or both
bits break; and the last only if the motion against each other pays for both heights. -/
theorem touch_negative_heights (hw : uj - uk ≠ 0) (hj : Hj < 0) (hk : Hk < 0) (a b : After) :
    MayEnd uj uk Hj Hk a b ↔ (a = .inJ ∧ b = .inK) ∨ (a = .inK ∧ b = .inJ) ∨
      (a = .broken ∧ b = .broken ∧ -(Hj + Hk) ≤ ‖uj - uk‖ ^ 2 / 4) := by
  cases a <;> cases b
  · simpa using not_both_in_j hw
  · simpa using nothing_may_happen
  · simpa using mt second_breaks_alone.mp (not_le.mpr hk)
  · simpa using they_may_change_places
  · simpa using not_both_in_k hw
  · simpa using mt first_over_second_breaks.mp (not_le.mpr hj)
  · simpa using mt second_over_first_breaks.mp (not_le.mpr hk)
  · simpa using mt first_breaks_alone.mp (not_le.mpr hj)
  · simpa using both_break

/-- The whole table, for heights of any sign. -/
theorem touch_table (hw : uj - uk ≠ 0) (a b : After) : MayEnd uj uk Hj Hk a b ↔
    match a, b with
    | .inJ, .inK => True
    | .inK, .inJ => True
    | .inJ, .inJ => False
    | .inK, .inK => False
    | .inJ, .broken => 0 ≤ Hk
    | .broken, .inK => 0 ≤ Hj
    | .inK, .broken => 0 ≤ Hj
    | .broken, .inJ => 0 ≤ Hk
    | .broken, .broken => -(Hj + Hk) ≤ ‖uj - uk‖ ^ 2 / 4 := by
  cases a <;> cases b
  · exact iff_false_intro (not_both_in_j hw)
  · exact iff_true_intro nothing_may_happen
  · exact second_breaks_alone
  · exact iff_true_intro they_may_change_places
  · exact iff_false_intro (not_both_in_k hw)
  · exact first_over_second_breaks
  · exact second_over_first_breaks
  · exact first_breaks_alone
  · exact both_break

/-! ## No demand can be dropped -/

/-- **If the momentum need not be kept,** a bit can go over by itself. -/
theorem without_momentum : ∃ (uj uk : ℝ) (Hj Hk : ℝ), uj - uk ≠ 0 ∧ Hj < 0 ∧ Hk < 0 ∧
    ∃ v1 v2 : ℝ, After.inK.moves uj uk v1 ∧ After.inK.moves uj uk v2 ∧
      ‖v1‖ ^ 2 / 2 + After.inK.height Hj Hk + (‖v2‖ ^ 2 / 2 + After.inK.height Hj Hk) ≤
        ‖uj‖ ^ 2 / 2 + Hj + (‖uk‖ ^ 2 / 2 + Hk) :=
  ⟨1, 0, -1, -1, by norm_num, by norm_num, by norm_num, 0, 0, rfl, rfl, by norm_num [After.height]⟩

/-- **If energy may come from nowhere,** one bit can break alone at negative heights. -/
theorem without_energy : ∃ (uj uk : ℝ) (Hj Hk : ℝ), uj - uk ≠ 0 ∧ Hj < 0 ∧ Hk < 0 ∧
    (∃ v1 v2 : ℝ, After.inJ.moves uj uk v1 ∧ After.broken.moves uj uk v2 ∧ v1 + v2 = uj + uk) ∧
    ¬ MayEnd uj uk Hj Hk .inJ .broken :=
  ⟨1, 0, -1, -1, by norm_num, by norm_num, by norm_num, ⟨1, 0, rfl, trivial, rfl⟩,
    mt second_breaks_alone.mp (by norm_num)⟩

/-- **Equal masses are needed.** If the second bit has twice the mass of the first, the first can go over
while the second breaks, at heights that are both negative: here `w = 4`, `Hj = Hk = -1`. -/
theorem without_equal_mass : ∃ (uj uk : ℝ) (Hj Hk : ℝ), uj - uk ≠ 0 ∧ Hj < 0 ∧ Hk < 0 ∧
    ∃ v1 v2 : ℝ, After.inK.moves uj uk v1 ∧ After.broken.moves uj uk v2 ∧
      v1 + 2 * v2 = uj + 2 * uk ∧
      ‖v1‖ ^ 2 / 2 + After.inK.height Hj Hk + 2 * (‖v2‖ ^ 2 / 2 + After.broken.height Hj Hk) ≤
        ‖uj‖ ^ 2 / 2 + Hj + 2 * (‖uk‖ ^ 2 / 2 + Hk) :=
  ⟨4, 0, -1, -1, by norm_num, by norm_num, by norm_num, 0, 2, rfl, trivial, by norm_num,
    by norm_num [After.height]⟩

/-- The words of T4 are not empty: two bits at `w = 4` with heights `-1` may both break, and at `w = 2` with
the same heights they just may, at `w = 1` they may not. -/
theorem touch_can_be_met : MayEnd (4 : ℝ) 0 (-1) (-1) .broken .broken ∧
    MayEnd (√8 : ℝ) 0 (-1) (-1) .broken .broken ∧ ¬ MayEnd (1 : ℝ) 0 (-1) (-1) .broken .broken := by
  refine ⟨both_break.mpr (by norm_num), both_break.mpr ?_, mt both_break.mp (by norm_num)⟩
  rw [sub_zero, Real.norm_eq_abs, sq_abs, Real.sq_sqrt (by norm_num)]; norm_num

end
end LCC26
