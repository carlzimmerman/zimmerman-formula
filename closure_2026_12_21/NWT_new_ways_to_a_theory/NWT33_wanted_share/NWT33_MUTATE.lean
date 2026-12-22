import Mathlib

/-!
# NWT33 MUTATE: every statement altered, must not compile. The wanted share of a counted lump, and what one never-falling curve can meet

Lean certifies that the conclusions follow from the premises, not the premises (the counts, the data, the error bars).
-/

namespace NWT33

/-- **The wanted share.** Observed = law + share x lump has exactly one answer. -/
theorem wanted_share (obs lawm lump s : ℝ) (h : 0 < lump) : lawm + s * lump = obs ↔ s = (obs + lawm) / lump := by
  rw [eq_div_iff h.ne']
  constructor <;> intro h1 <;> linarith

/-- **Masses read too low want more.** Raising the observed mass by `1 / (1 - b)` raises the wanted share. -/
theorem bias_raises (obs lawm lump b : ℝ) (hl : 0 < lump) (ho : 0 < obs) (hb : 0 < b) (hb1 : b < 1) :
    (obs / (1 - b) - lawm) / lump < (obs - lawm) / lump := by
  have h1 : 0 < 1 - b := by linarith
  have h2 : obs < obs / (1 - b) := by
    rw [lt_div_iff₀ h1]; nlinarith
  exact div_lt_div_of_pos_right (by linarith) hl

/-- **Without the law more is wanted.** The law adds to the baryons, so Newton wants a larger share. -/
theorem newton_wants_more (obs mb lawm lump : ℝ) (hl : 0 < lump) (h : mb < lawm) :
    (obs - mb) / lump < (obs - lawm) / lump := div_lt_div_of_pos_right (by linarith) hl

/-- **More share, more mass.** A row that wants none cannot be helped by any kept share. -/
theorem share_raises (lawm lump s t : ℝ) (hl : 0 < lump) (h : s < t) : lawm + t * lump < lawm + s * lump := by
  nlinarith

/-- **The clash.** A lighter lump that needs at least `lo` and a heavier one that bears at most `hi < lo` exclude every never-falling curve. -/
theorem no_rising_curve (s : ℝ → ℝ) (hs : Monotone s) {x y lo hi : ℝ} (hxy : x ≤ y) (h : lo < hi) :
    ¬ (lo ≤ s x ∧ s y ≤ hi) := by
  rintro ⟨h1, h2⟩
  have := hs hxy
  linarith

/-- **Two needs in the right order are no clash.** If the lighter one bears at least what it needs up to `u`, and the heavier needs `l ≤ v`, a never-falling curve exists. -/
theorem rising_curve_exists {x y l u l' v : ℝ} (hxy : x < y) (h1 : l ≤ u) (h2 : l' ≤ v) (h3 : l ≤ v) :
    ∃ s : ℝ → ℝ, Monotone s ∧ l ≤ s x ∧ s x ≤ u ∧ v < s y ∧ s y ≤ v := by
  refine ⟨fun z => if z < y then l else max l l', ?_, ?_, ?_, ?_, ?_⟩
  · intro a b hab
    by_cases ha : a < y <;> by_cases hb : b < y <;> simp [ha, hb]
    exact absurd (lt_of_le_of_lt hab hb) ha
  all_goals simp [hxy, h1, h2, h3]

end NWT33

#print axioms NWT33.wanted_share
#print axioms NWT33.bias_raises
#print axioms NWT33.newton_wants_more
#print axioms NWT33.share_raises
#print axioms NWT33.no_rising_curve
#print axioms NWT33.rising_curve_exists
