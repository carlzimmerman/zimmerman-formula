/-
DR4LIT7: the kill-only vertical rule and the inequality that decides each P3 label, with the read values as
explicit hypotheses. Lane deepseek_push/AGENTS_2026_12_21_DR4_SWING2/DR4LIT7_third_party_dr4_mw_score,
charter FROZEN_CRITERIA.md section 8 (inherited verbatim from DR4LIT6). Information only.

The values are Khoperskov, Kordopatis, van de Ven & Steinmetz, arXiv:2612.26826, read verbatim:
  abstract, p. 1      rho_DM = 0.0117 +- 0.0008 M_sun pc^-3 (68% statistical);
  Table C.1, p. 17    slow 0.0118 (0.0112-0.0125), fast 0.0116 (0.0109-0.0123).
The band edges are CFG553's sealed P3_rho_dark_Msun_pc3 census bands (footings never pooled):
  canonical  RM-v 0.008169-0.008815, RM-phi 0.006466-0.006913, PD 0.052256-0.053795
  alt        RM-v 0.009093-0.009830, RM-phi 0.007293-0.007823, PD 0.061007-0.062414

This file certifies the logic of the labels and the arithmetic of the deciding inequalities. It certifies no
physics and moves no gate word. kappa = 1/2 FITTED; footings never pooled. No axiom declarations.
-/
import Mathlib

namespace DR4LIT7

/-- the band distance in units of sigma: (lo - m)/s below, (m - hi)/s above, 0 inside (MWB1 section 2). -/
noncomputable def gap (m s lo hi : ℝ) : ℝ :=
  if m < lo then (lo - m) / s else if hi < m then (m - hi) / s else 0

/-- above a band, the distance is the gap over sigma. -/
theorem gap_above (m s lo hi : ℝ) (h1 : lo ≤ hi) (h : hi < m) : gap m s lo hi = (m - hi) / s := by
  unfold gap
  have h2 : ¬ m < lo := by linarith
  simp [h2, h]

/-- below a band, the distance is the gap over sigma. -/
theorem gap_below (m s lo hi : ℝ) (h : m < lo) : gap m s lo hi = (lo - m) / s := by
  unfold gap
  simp [h]

/-- inside a band the distance is zero (the boundary cases). -/
theorem gap_inside (m s lo hi : ℝ) (h1 : lo ≤ m) (h2 : m ≤ hi) : gap m s lo hi = 0 := by
  unfold gap
  have h2' : ¬ m < lo := by linarith
  have h3 : ¬ hi < m := by linarith
  simp [h2', h3]

inductive VLabel | excludedVertical | noVerdict
  deriving DecidableEq

/-- the vertical rule of MWB1 section 2: the bracket is the union of RM-v, RM-phi and PD. -/
noncomputable def verticalLabel (d1 d2 d3 : ℝ) : VLabel :=
  if 3 ≤ min d1 (min d2 d3) then VLabel.excludedVertical else VLabel.noVerdict

/-- (a) the kill-only rule: a vertical row never reads SUPPORTED. -/
theorem vertical_never_supported (d1 d2 d3 : ℝ) :
    verticalLabel d1 d2 d3 = VLabel.excludedVertical ∨ verticalLabel d1 d2 d3 = VLabel.noVerdict := by
  unfold verticalLabel
  split_ifs
  · exact Or.inl rfl
  · exact Or.inr rfl

/-- (a) EXCLUDED (vertical) iff the distance is >= 3 from every member band of the bracket. -/
theorem vertical_excluded_iff (d1 d2 d3 : ℝ) :
    verticalLabel d1 d2 d3 = VLabel.excludedVertical ↔ (3 ≤ d1 ∧ 3 ≤ d2 ∧ 3 ≤ d3) := by
  unfold verticalLabel
  constructor
  · intro h
    split_ifs at h with hm
    · exact ⟨le_trans hm (min_le_left _ _),
        le_trans hm (le_trans (min_le_right _ _) (min_le_left _ _)),
        le_trans hm (le_trans (min_le_right _ _) (min_le_right _ _))⟩
  · rintro ⟨a, b, c⟩
    have : 3 ≤ min d1 (min d2 d3) := le_min a (le_min b c)
    simp [this]

/-- else NO VERDICT: one member band closer than 3 sigma already decides it. -/
theorem vertical_no_verdict_of_one (d1 d2 d3 : ℝ) (h : d1 < 3) :
    verticalLabel d1 d2 d3 = VLabel.noVerdict := by
  unfold verticalLabel
  have : ¬ (3 ≤ min d1 (min d2 d3)) := by
    intro hh
    have hle : min d1 (min d2 d3) ≤ d1 := min_le_left _ _
    linarith
  simp [this]

/-- the read values (hypotheses, not axioms). -/
def rhoPrimary : ℝ := 0.0117   -- Khoperskov et al., abstract, p. 1
def sigPrimary : ℝ := 0.0008
def rhoSlow : ℝ := 0.0118      -- Table C.1, slow solution, p. 17
def sigSlow : ℝ := 0.00065     -- (0.0125 - 0.0112)/2
def rhoFast : ℝ := 0.0116      -- Table C.1, fast solution, p. 17
def sigFast : ℝ := 0.0007      -- (0.0123 - 0.0109)/2

/-- (b) canonical: 0.0117 is 3.61 sigma above the nearest member band (RM-v) -> EXCLUDED (vertical). -/
theorem canonical_P3_excluded :
    verticalLabel (gap rhoPrimary sigPrimary 0.008169 0.008815)
                  (gap rhoPrimary sigPrimary 0.006466 0.006913)
                  (gap rhoPrimary sigPrimary 0.052256 0.053795) = VLabel.excludedVertical := by
  rw [vertical_excluded_iff]
  refine ⟨?_, ?_, ?_⟩
  · rw [gap_above _ _ _ _ (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast]) (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast])]; norm_num [rhoPrimary, sigPrimary]
  · rw [gap_above _ _ _ _ (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast]) (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast])]; norm_num [rhoPrimary, sigPrimary]
  · rw [gap_below _ _ _ _ (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast])]; norm_num [rhoPrimary, sigPrimary]

/-- (b) alt: the deciding inequality. 0.0117 - 0.009830 = 0.00187 < 3 x 0.0008 = 0.0024 -> NO VERDICT. -/
theorem alt_P3_deciding :
    ¬ (3 ≤ gap rhoPrimary sigPrimary 0.009093 0.00983) := by
  rw [gap_above _ _ _ _ (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast]) (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast])]
  norm_num [rhoPrimary, sigPrimary]

/-- (b) alt label: the nearest band is RM-v, at 2.34 sigma -> NO VERDICT FOR FORM B. -/
theorem alt_P3_no_verdict :
    verticalLabel (gap rhoPrimary sigPrimary 0.009093 0.00983)
                  (gap rhoPrimary sigPrimary 0.007293 0.007823)
                  (gap rhoPrimary sigPrimary 0.061007 0.062414) = VLabel.noVerdict := by
  apply vertical_no_verdict_of_one (d2 := gap rhoPrimary sigPrimary 0.007293 0.007823)
    (d3 := gap rhoPrimary sigPrimary 0.061007 0.062414)
  rw [gap_above _ _ _ _ (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast]) (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast])]
  norm_num [rhoPrimary, sigPrimary]

/-- (b) slow solution, canonical: 0.0118 is 4.59 sigma above RM-v -> EXCLUDED (vertical). -/
theorem canonical_P3_slow_excluded :
    verticalLabel (gap rhoSlow sigSlow 0.008169 0.008815)
                  (gap rhoSlow sigSlow 0.006466 0.006913)
                  (gap rhoSlow sigSlow 0.052256 0.053795) = VLabel.excludedVertical := by
  rw [vertical_excluded_iff]
  refine ⟨?_, ?_, ?_⟩
  · rw [gap_above _ _ _ _ (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast]) (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast])]; norm_num [rhoSlow, sigSlow]
  · rw [gap_above _ _ _ _ (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast]) (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast])]; norm_num [rhoSlow, sigSlow]
  · rw [gap_below _ _ _ _ (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast])]; norm_num [rhoSlow, sigSlow]

/-- (b) slow solution, alt: 0.0118 - 0.009830 = 0.00197 >= 3 x 0.00065 = 0.00195 -> EXCLUDED. -/
theorem alt_P3_slow_excluded :
    verticalLabel (gap rhoSlow sigSlow 0.009093 0.00983)
                  (gap rhoSlow sigSlow 0.007293 0.007823)
                  (gap rhoSlow sigSlow 0.061007 0.062414) = VLabel.excludedVertical := by
  rw [vertical_excluded_iff]
  refine ⟨?_, ?_, ?_⟩
  · rw [gap_above _ _ _ _ (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast]) (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast])]; norm_num [rhoSlow, sigSlow]
  · rw [gap_above _ _ _ _ (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast]) (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast])]; norm_num [rhoSlow, sigSlow]
  · rw [gap_below _ _ _ _ (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast])]; norm_num [rhoSlow, sigSlow]

/-- (b) fast solution, canonical: 0.0116 is 3.98 sigma above RM-v -> EXCLUDED (vertical). -/
theorem canonical_P3_fast_excluded :
    verticalLabel (gap rhoFast sigFast 0.008169 0.008815)
                  (gap rhoFast sigFast 0.006466 0.006913)
                  (gap rhoFast sigFast 0.052256 0.053795) = VLabel.excludedVertical := by
  rw [vertical_excluded_iff]
  refine ⟨?_, ?_, ?_⟩
  · rw [gap_above _ _ _ _ (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast]) (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast])]; norm_num [rhoFast, sigFast]
  · rw [gap_above _ _ _ _ (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast]) (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast])]; norm_num [rhoFast, sigFast]
  · rw [gap_below _ _ _ _ (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast])]; norm_num [rhoFast, sigFast]

/-- (b) fast solution, alt: 0.0116 - 0.009830 = 0.00177 < 3 x 0.0007 = 0.0021 -> NO VERDICT. -/
theorem alt_P3_fast_no_verdict :
    verticalLabel (gap rhoFast sigFast 0.009093 0.00983)
                  (gap rhoFast sigFast 0.007293 0.007823)
                  (gap rhoFast sigFast 0.061007 0.062414) = VLabel.noVerdict := by
  apply vertical_no_verdict_of_one (d2 := gap rhoFast sigFast 0.007293 0.007823)
    (d3 := gap rhoFast sigFast 0.061007 0.062414)
  rw [gap_above _ _ _ _ (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast]) (by norm_num [rhoPrimary, sigPrimary, rhoSlow, sigSlow, rhoFast, sigFast])]
  norm_num [rhoFast, sigFast]

end DR4LIT7

#print axioms DR4LIT7.canonical_P3_excluded
#print axioms DR4LIT7.alt_P3_no_verdict
#print axioms DR4LIT7.alt_P3_slow_excluded
#print axioms DR4LIT7.alt_P3_fast_no_verdict
#print axioms DR4LIT7.vertical_never_supported
