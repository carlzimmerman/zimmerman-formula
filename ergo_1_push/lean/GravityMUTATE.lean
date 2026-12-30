import GravityFirstPrinciples

/-!
Deliberately false twins of the ERGO1 certificate. This file MUST NOT compile.
Each statement negates or distorts one load-bearing conclusion; the build requires
a non-zero exit and records the errors. No false statement is part of the certificate.
-/

namespace ErgoGravity

/-- False twin of the ceiling selection theorem: b=2 is not selected. -/
theorem mutant_ceiling_selects_two {a0 b : ℝ}
    (ha0 : 0 < a0) (hb : 0 < b) (hceil : CalmCeiling a0 b) : b = 2 := by
  have h := (ceiling_iff_b_eq_one ha0 hb).mp hceil
  exact h

/-- False twin of the static law: the denominator is a0+g, not a0+2g. -/
theorem mutant_formB_wrong_denominator {a0 gN gc : ℝ}
    (ha0 : 0 < a0) (hgN : 0 ≤ gN) (hgc : 0 ≤ gc)
    (hbal : CalmBalance a0 1 gN gc) :
    gN = totalPull gN gc ^ 2 / (a0 + 2 * totalPull gN gc) := by
  unfold totalPull
  have hden : a0 + 2 * (gN + gc) ≠ 0 := by nlinarith
  apply (eq_div_iff hden).2
  unfold CalmBalance at hbal
  nlinarith

/-- False twin of the shell ratio: the numerator is 1-D0, not 2-D0. -/
theorem mutant_edge_shell_ratio {a0 gN gc D0 : ℝ}
    (ha0 : 0 < a0) (hgN : 0 < gN) (hD0 : 0 < D0) (hD01 : D0 < 1)
    (hgc : gc = D0 * a0) (hbal : CalmBalance a0 1 gN gc) :
    gc / gN = (2 - D0) / D0 := by
  have h := edge_shell_ratio ha0 hgN hD0 hD01 hgc hbal
  rw [h]

/-- False twin of the vacuum normalisation. -/
theorem mutant_kappa_third {c G rho rs a0 : ℝ}
    (h : VacuumLengthLaw c G rho rs a0) :
    kappaOf c G rho a0 = 1 / 3 := by
  have hk := kappa_half_of_vacuumLengthLaw h
  exact hk

/-- False twin of the rival-kernel exclusion. -/
theorem mutant_a0line_allowed {a0 gN gc : ℝ}
    (ha0 : 0 < a0) (hgN : 0 < gN) (hgc : 0 ≤ gc)
    (hbal : CalmBalance a0 1 gN gc) :
    A0Line a0 gN (totalPull gN gc) := by
  have h := formB_not_a0line ha0 hgN hgc hbal
  exact h

/-- False twin of the exact calm bound: the calm pull is not above the ceiling. -/
theorem mutant_calm_above_ceiling {a0 gN gc : ℝ}
    (ha0 : 0 < a0) (hgN : 0 < gN) (hgc : 0 ≤ gc)
    (hbal : CalmBalance a0 1 gN gc) : a0 ≤ gc := by
  have h := (calm_exact_bounds ha0 hgN hgc hbal).1
  linarith

/-- False twin of the BTFR correction: form B uses g/a0, not g_N/a0. -/
theorem mutant_btfr_correction {a0 gN gc G M r v : ℝ}
    (ha0 : 0 < a0) (hgN : 0 ≤ gN) (hgc : 0 ≤ gc)
    (hr : 0 < r) (hbal : CalmBalance a0 1 gN gc)
    (hnewton : gN = G * M / r ^ 2)
    (horbit : v ^ 2 = r * totalPull gN gc) :
    v ^ 4 = G * M * a0 * (1 + gN / a0) := by
  have h := exact_btfr_correction ha0 hgN hgc hr hbal hnewton horbit
  exact h

/-- False twin of the SdS negative control. -/
theorem mutant_sds_horizon {G M c Λ rho rs : ℝ}
    (hG : 0 < G) (hM : 0 ≤ M) (hc : 0 < c) (hrs : 0 < rs)
    (hcurv : 1 / rs ^ 2 = G * rho / c ^ 2)
    (hΛ : Λ = 8 * Real.pi * G * rho / c ^ 2) :
    0 ≤ kottlerLapse G M c Λ rs := by
  have h := no_sds_horizon_at_vacuum_length hG hM hc hrs hcurv hΛ
  linarith

/-- False twin of the edge-radius power of D0. -/
theorem mutant_edge_radius_sq {a0 G Mb re D0 : ℝ}
    (ha0 : 0 < a0) (hG : 0 < G) (hD0 : 0 < D0) (hD01 : D0 < 1)
    (hMb : Mb = re ^ 2 * (a0 * D0 ^ 2 / (1 - D0)) / G) :
    re ^ 2 = G * Mb / a0 * (1 - D0) / D0 := by
  have hden : (1 : ℝ) - D0 ≠ 0 := by linarith
  rw [hMb]
  field_simp [ha0.ne', hG.ne', hD0.ne', hden]
  <;> ring

/-- False twin of the non-degenerate calm root at unit inputs. -/
theorem mutant_calmRoot_zero_at_one : calmRoot 1 1 1 = 0 := by
  have h := calmRoot_pos (a0 := 1) (b := 1) (gN := 1)
    (by norm_num) (by norm_num) (by norm_num)
  linarith

end ErgoGravity