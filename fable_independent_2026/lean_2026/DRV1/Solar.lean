import DRV1.Lensing

/-!
# DRV1.Solar — the Solar-System limit (step S12) and the screen (step S17)

Lane DRV1.
* `newton_relative`: under the law the fractional excess over Newton is at most a0 / g_N (at 1 AU, a0 / g_N ~ 1.6e-8;
  the number is not Lean's).
* `screened_inside`, `screened_outside`: form B's screen, keyed on a length L* (POSTULATE-FITTED; 25 pc reading for
  G1/G6, 0.06 pc for MUT1's member), is exactly Newtonian inside L* and the law outside. The key's covariant definition
  is NOT FORMALIZED (MUT2 erratum E2: the action lacks it); only the radius form is stated.
* `alpha1_clock`, `alpha2_clock`, `alpha2_zero_locus` (re-proof of L280): under the clock's map c1 = K_B, c3 = -K_B,
  c4 = c14 - K_B the Foster-Jacobson preferred-frame parameters reduce to alpha1 = -4 c14 and a closed alpha2 with zero
  locus c2 (1 - 2 c14) = c14. PREMISE P-aether: the Foster-Jacobson formulas themselves (literature, NOT FORMALIZED).
* `cT_clock`: under the same map c13 = 0, so the tensor speed c_T^2 = 1/(1 - c13) is exactly 1 (G4).
-/

namespace DRV1

theorem newton_relative {a0 gN : ℝ} (ha : 0 < a0) (hgN : 0 < gN) :
    0 ≤ (nuB (gN / a0) * gN - gN) / gN ∧ (nuB (gN / a0) * gN - gN) / gN ≤ a0 / gN := by
  obtain ⟨h0, h1⟩ := newton_excess ha hgN
  exact ⟨div_nonneg h0 hgN.le, div_le_div_of_nonneg_right h1 hgN.le⟩

/-- the screened law: Newton inside the screen length, form B's law outside -/
noncomputable def gScreened (Lstar a0 r gN : ℝ) : ℝ := if r < Lstar then gN else nuB (gN / a0) * gN

theorem screened_inside {Lstar a0 r gN : ℝ} (h : r < Lstar) : gScreened Lstar a0 r gN = gN := by
  unfold gScreened; rw [if_pos h]

theorem screened_outside {Lstar a0 r gN : ℝ} (h : Lstar ≤ r) :
    gScreened Lstar a0 r gN = nuB (gN / a0) * gN := by
  unfold gScreened; rw [if_neg (not_lt.mpr h)]

noncomputable def alpha1FJ (c1 c3 c4 : ℝ) : ℝ := -8 * (c3 ^ 2 + c1 * c4) / (2 * c1 - c1 ^ 2 + c3 ^ 2)
noncomputable def alpha2FJ (c1 c2 c3 c4 : ℝ) : ℝ :=
  alpha1FJ c1 c3 c4 / 2 - (c1 + 2 * c3 - c4) * (2 * c1 + 3 * c2 + c3 + c4) / ((c1 + c2 + c3) * (2 - c1 - c4))
noncomputable def alpha2closed (c14 c2 : ℝ) : ℝ := c14 * (c14 * (1 + 2 * c2) - c2) / (c2 * (2 - c14))

theorem alpha1_clock (KB c14 : ℝ) (hK : KB ≠ 0) : alpha1FJ KB (-KB) (c14 - KB) = -4 * c14 := by
  unfold alpha1FJ
  have h : (2 * KB - KB ^ 2 + (-KB) ^ 2) = 2 * KB := by ring
  rw [h, div_eq_iff (mul_ne_zero two_ne_zero hK)]; ring

theorem alpha2_clock (KB c14 c2 : ℝ) (hK : KB ≠ 0) (hc2 : c2 ≠ 0) (h2 : 2 - c14 ≠ 0) :
    alpha2FJ KB c2 (-KB) (c14 - KB) = alpha2closed c14 c2 := by
  unfold alpha2FJ alpha2closed
  rw [alpha1_clock KB c14 hK]
  have e1 : KB + c2 + -KB = c2 := by ring
  have e2 : 2 - KB - (c14 - KB) = 2 - c14 := by ring
  rw [e1, e2]
  field_simp
  ring

theorem alpha2_zero_locus (c14 c2 : ℝ) (h14 : c14 ≠ 0) (hc2 : c2 ≠ 0) (h2 : 2 - c14 ≠ 0) :
    alpha2closed c14 c2 = 0 ↔ c2 * (1 - 2 * c14) = c14 := by
  unfold alpha2closed
  rw [div_eq_zero_iff, mul_eq_zero, mul_eq_zero]
  constructor
  · rintro ((h | h) | (h | h))
    · exact absurd h h14
    · linarith
    · exact absurd h hc2
    · exact absurd h h2
  · intro h; left; right; linarith

/-- G4: the tensor speed. PREMISE P-aether (Jacobson's Einstein-aether result c_T^2 = 1/(1 - c13), literature, NOT
    FORMALIZED). Under the clock's map c1 = K_B, c3 = -K_B, c13 = c1 + c3 = 0, so c_T^2 = 1 exactly -/
theorem cT_clock (KB : ℝ) : 1 / (1 - (KB + -KB)) = 1 := by ring_nf

end DRV1
