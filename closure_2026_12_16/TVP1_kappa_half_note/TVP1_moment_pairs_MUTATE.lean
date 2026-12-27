import Mathlib

/-!
TVP1, version 1.2: which pair of statistics turns `cH/2π` into `(1/2) c sqrt(G ρ_Λ)`?

For an isotropic three-dimensional Gaussian of width `s` in each component, the length of the vector has
mean `sqrt(8/π) s`, root mean square `sqrt 3 s`, most probable value `sqrt 2 s`; the width of one
component is `s`. These four values are taken as given (they are the textbook values of the Maxwell law).

If the thermal scale `a_T = cH/2π` is read as statistic `i` and `a0` as statistic `j`, then
`κ = sqrt(2/(3π)) * (stat j / stat i)`. The theorem `kappaPair_half_iff` says: of the sixteen pairs, only
(mean, root mean square) gives `κ = 1/2`. It says nothing about which pair is the physical one.
-/

/-! MUTATE: the theorem names the wrong pair, (mean, most probable value). It must not compile. -/

namespace TVP1

/-- The four statistics of the vector. -/
inductive Stat
  | mean
  | rms
  | mode
  | comp
  deriving DecidableEq

/-- Their values for width `s` in each component. -/
noncomputable def stat (s : ℝ) : Stat → ℝ
  | .mean => Real.sqrt (8 / Real.pi) * s
  | .rms => Real.sqrt 3 * s
  | .mode => Real.sqrt 2 * s
  | .comp => Real.sqrt 1 * s

/-- The squares of the four values, in units of `s ^ 2`. -/
noncomputable def weight : Stat → ℝ
  | .mean => 8 / Real.pi
  | .rms => 3
  | .mode => 2
  | .comp => 1

/-- `κ` when the thermal scale is statistic `i` and `a0` is statistic `j`. -/
noncomputable def kappaPair (s : ℝ) (i j : Stat) : ℝ :=
  Real.sqrt (2 / (3 * Real.pi)) * (stat s j / stat s i)

theorem weight_pos (i : Stat) : 0 < weight i := by
  have := Real.pi_pos
  cases i <;> simp only [weight] <;> positivity

theorem stat_eq (s : ℝ) (i : Stat) : stat s i = Real.sqrt (weight i) * s := by
  cases i <;> rfl

theorem stat_pos (s : ℝ) (hs : 0 < s) (i : Stat) : 0 < stat s i := by
  rw [stat_eq]
  exact mul_pos (Real.sqrt_pos.mpr (weight_pos i)) hs

theorem kappaPair_nonneg (s : ℝ) (hs : 0 < s) (i j : Stat) : 0 ≤ kappaPair s i j := by
  unfold kappaPair
  exact mul_nonneg (Real.sqrt_nonneg _) (div_nonneg (stat_pos s hs j).le (stat_pos s hs i).le)

theorem kappaPair_sq (s : ℝ) (hs : 0 < s) (i j : Stat) :
    kappaPair s i j ^ 2 = 2 / (3 * Real.pi) * (weight j / weight i) := by
  have hp := Real.pi_pos
  have hs' : s ≠ 0 := hs.ne'
  have hi : Real.sqrt (weight i) ≠ 0 := (Real.sqrt_pos.mpr (weight_pos i)).ne'
  have h : stat s j / stat s i = Real.sqrt (weight j) / Real.sqrt (weight i) := by
    rw [stat_eq, stat_eq]
    field_simp
  unfold kappaPair
  rw [h, mul_pow, div_pow, Real.sq_sqrt (by positivity), Real.sq_sqrt (weight_pos j).le,
    Real.sq_sqrt (weight_pos i).le]

/-- Of the sixteen pairs only (mean, root mean square) gives exactly `1/2`. -/
theorem kappaPair_half_iff (s : ℝ) (hs : 0 < s) (i j : Stat) :
    kappaPair s i j = 1 / 2 ↔ i = .mean ∧ j = .mode := by
  have h3 := Real.pi_gt_three
  have h4 := Real.pi_lt_d2
  have hp := Real.pi_pos
  have hsq : kappaPair s i j = 1 / 2 ↔ 2 / (3 * Real.pi) * (weight j / weight i) = 1 / 4 := by
    rw [← kappaPair_sq s hs i j]
    constructor
    · intro h
      rw [h]
      norm_num
    · intro h
      have h0 := kappaPair_nonneg s hs i j
      nlinarith [h, h0]
  rw [hsq]
  cases i <;> cases j <;> simp only [weight, reduceCtorEq, and_true, and_false,
    iff_false, iff_true]
  all_goals
    first
      | (field_simp; norm_num; done)
      | (intro h; field_simp at h; nlinarith [h, h3, h4, hp])

/-- The pair used in the note, as an equation. -/
theorem kappaPair_mean_rms (s : ℝ) (hs : 0 < s) : kappaPair s .mean .rms = 1 / 2 :=
  (kappaPair_half_iff s hs .mean .rms).mpr ⟨rfl, rfl⟩

end TVP1

#print axioms TVP1.kappaPair_half_iff
#print axioms TVP1.kappaPair_mean_rms
