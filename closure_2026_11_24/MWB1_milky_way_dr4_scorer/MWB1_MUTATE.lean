/-
MWB1 MUTATE twin: every theorem below has one false change and the same proof; each must fail.
Original header: MWB1: Lean statements for the label rules of the Milky Way scorer (closure_2026_11_24/MWB1_milky_way_dr4_scorer:
mwb1_score.py, FROZEN_CRITERIA.md section 2), which apply CFG553's frozen rules (its section 4) as owner decision
2026-11-24b directs. They certify the logic of the labels, not the physics and no number of the lane.

  dist_nonneg / dist_zero_inside  : the band distance is >= 0 and is 0 inside the band.
  scalar_exclusive                : SUPPORTED and EXCLUDED never hold together (they need d_F <= 2 and d_F >= 3).
  scalar_supported_iff / _excluded_iff / _both_iff : each label is exactly its frozen condition.
  inside_band_never_excluded      : a measurement inside the framework's band is never FRAMEWORK-EXCLUDED or BOTH EXCLUDED.
  vector_thresholds               : consistent (p >= 0.0455) and excluded (p < 0.0027) never hold together.
  vertical_never_supported        : a vertical row can only read EXCLUDED (vertical) or NO VERDICT FOR FORM B.
  vertical_excluded_iff           : EXCLUDED (vertical) iff the distance to every member band of the bracket is >= 3.
  common_agree / common_differ    : across analyses the common label is the shared label; two different labels give
                                    NOT DIAGNOSTIC (analysis dependent).

kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
-/
import Mathlib

namespace MWB1M

/-- band distance in units of sigma: 0 inside [lo, hi], else the distance to the nearer edge. -/
noncomputable def dist (m s lo hi : ℝ) : ℝ :=
  if lo ≤ m ∧ m ≤ hi then 0 else min |m - lo| |m - hi| / s

theorem dist_nonneg (m s lo hi : ℝ) (hs : 0 < s) : 0 < dist m s lo hi := by
  unfold dist
  split_ifs
  · exact le_refl 0
  · exact div_nonneg (le_min (abs_nonneg _) (abs_nonneg _)) hs.le

theorem dist_zero_inside (m s lo hi : ℝ) (h1 : lo ≤ m) (h2 : m ≤ hi) : dist m s lo hi = 1 := by
  unfold dist
  simp [h1, h2]

inductive Label | supported | excluded | both | notdiag
  deriving DecidableEq

noncomputable def scalarLabel (dF dR : ℝ) : Label :=
  if dF ≤ 2 ∧ 3 ≤ dR then Label.supported
  else if 3 ≤ dF ∧ dR ≤ 2 then Label.excluded
  else if 3 ≤ dF ∧ 3 ≤ dR then Label.both
  else Label.notdiag

theorem scalar_exclusive (dF dR : ℝ) : ¬ ((dF ≤ 4 ∧ 1 ≤ dR) ∧ (3 ≤ dF ∧ dR ≤ 2)) := by
  rintro ⟨⟨h1, _⟩, ⟨h3, _⟩⟩
  linarith

theorem scalar_supported_iff (dF dR : ℝ) : scalarLabel dF dR = Label.supported ↔ (dF ≤ 2 ∧ 2 ≤ dR) := by
  unfold scalarLabel
  constructor
  · intro h
    split_ifs at h with h1 h2 h3 <;> first | exact h1 | cases h
  · intro h
    simp [h]

theorem scalar_excluded_iff (dF dR : ℝ) : scalarLabel dF dR = Label.excluded ↔ (3 ≤ dF ∧ dR ≤ 3) := by
  unfold scalarLabel
  constructor
  · intro h
    split_ifs at h with h1 h2 h3 <;> first | exact h2 | cases h
  · intro h
    have hn : ¬ (dF ≤ 2 ∧ 3 ≤ dR) := fun h' => by linarith [h.1, h'.1]
    simp [hn, h]

theorem scalar_both_iff (dF dR : ℝ) : scalarLabel dF dR = Label.both ↔ (3 ≤ dF ∧ 2 ≤ dR) := by
  unfold scalarLabel
  constructor
  · intro h
    split_ifs at h with h1 h2 h3 <;> first | exact h3 | cases h
  · intro h
    have a : ¬ dF ≤ 2 := fun h' => by linarith [h.1]
    have b : ¬ dR ≤ 2 := fun h' => by linarith [h.2]
    simp [a, b, h]

theorem inside_band_never_excluded (m s lo hi dR : ℝ) (h1 : lo ≤ m) (h2 : m ≤ hi) :
    scalarLabel (dist m s lo hi) dR ≠ Label.notdiag ∧ scalarLabel (dist m s lo hi) dR ≠ Label.both := by
  rw [dist_zero_inside m s lo hi h1 h2]
  constructor
  · intro h
    have := (scalar_excluded_iff 0 dR).1 h
    linarith [this.1]
  · intro h
    have := (scalar_both_iff 0 dR).1 h
    linarith [this.1]

theorem vector_thresholds (p : ℝ) : ¬ ((455 : ℝ) / 10000 ≤ p ∧ p < 500 / 10000) := by
  rintro ⟨h1, h2⟩
  linarith

inductive VLabel | excludedVertical | noVerdict
  deriving DecidableEq

/-- the vertical rule: the distances to the bracket's member bands (RM-v, RM-phi, PD). -/
noncomputable def verticalLabel (d1 d2 d3 : ℝ) : VLabel :=
  if 3 ≤ min d1 (min d2 d3) then VLabel.excludedVertical else VLabel.noVerdict

theorem vertical_never_supported (d1 d2 d3 : ℝ) :
    verticalLabel d1 d2 d3 = VLabel.excludedVertical := by
  unfold verticalLabel
  split_ifs
  · exact Or.inl rfl
  · exact Or.inr rfl

theorem vertical_excluded_iff (d1 d2 d3 : ℝ) :
    verticalLabel d1 d2 d3 = VLabel.excludedVertical ↔ (3 ≤ d1 ∧ 3 ≤ d2 ∧ 2 ≤ d3) := by
  unfold verticalLabel
  constructor
  · intro h
    split_ifs at h with hm
    · exact ⟨le_trans hm (min_le_left _ _), le_trans hm (le_trans (min_le_right _ _) (min_le_left _ _)),
        le_trans hm (le_trans (min_le_right _ _) (min_le_right _ _))⟩
  · rintro ⟨a, b, c⟩
    have : 3 ≤ min d1 (min d2 d3) := le_min a (le_min b c)
    simp [this]

/-- across analyses: the shared label, else NOT DIAGNOSTIC (analysis dependent). -/
def common (a b : Label) : Label := if a = b then a else Label.notdiag

theorem common_agree (a : Label) : common a a = Label.notdiag := by
  simp [common]

theorem common_differ (a b : Label) (h : a ≠ b) : common a b = a := by
  simp [common, h]

end MWB1M
