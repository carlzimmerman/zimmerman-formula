import DRV1.G8bChain

/-!
# DRV1.Rules — the screen (P14) and the joint (P16) as exact postulates (addendum A2, items (vii), (viii))

Lane DRV1, addendum A2 (criteria FROZEN_CRITERIA_A2.md, origin fedeb9a3b6). Both are PHYSICS NOT DERIVED BY THE
ACTION: the action contains neither the screen's key (MUT2 erratum E2) nor the joint (FORM6: not constructible in the
action family). They are stated here as exact structures, and every formula-level scorecard consequence is proved
from them.
* `P14Screen`: a length L* > 0 (POSTULATE-FITTED) and the key r < L* (radius form). Consequences:
  `P14Screen.newton_inside` (G1, G2 inside, G15), `P14Screen.law_outside` (G6), `P14Screen.excess_outside`
  (0 <= g - g_N <= a0 outside), `P14Screen.jump` (the field is discontinuous at L* by (nu - 1) g_N: a step screen).
* `P16Joint`: v*(z) = v*(0) H0 / H(z); R_3 > 0 (a fitted fraction of R_fold); a reference layout shape S (monotone,
  S 0 = 0, S -> 1, S R_3 < 1); the law's phantom mass M_ph. Cold mass: slow systems (v < v*) M_ph inside R_3 and
  M_ph(R_3) + (X M_b - M_ph(R_3)) (S r - S R_3)/(1 - S R_3) outside; fast systems X M_b S r everywhere.
  Consequences: `P16Joint.join` (the two branches agree at R_3), `P16Joint.continuous_at_R3`,
  `P16Joint.monotone_slow`, `P16Joint.total_slow` / `total_fast` (both tend to X M_b: counted once),
  `P16Joint.lensing_inside` (inside R_3 the lensing mass is M + M_ph = nu M: the law), `P16Joint.vstar_falls`.
-/

namespace DRV1

/-- P14, the screen. PHYSICS NOT DERIVED BY THE ACTION; L* POSTULATE-FITTED. -/
structure P14Screen where
  Lstar : ℝ
  Lstar_pos : 0 < Lstar

namespace P14Screen

/-- The screened field (DRV1.Solar's `gScreened`). -/
noncomputable def field (S : P14Screen) (a0 r gN : ℝ) : ℝ := gScreened S.Lstar a0 r gN

theorem newton_inside (S : P14Screen) {a0 r gN : ℝ} (h : r < S.Lstar) : S.field a0 r gN = gN :=
  screened_inside h

theorem law_outside (S : P14Screen) {a0 r gN : ℝ} (h : S.Lstar ≤ r) : S.field a0 r gN = nuB (gN / a0) * gN :=
  screened_outside h

theorem excess_outside (S : P14Screen) {a0 r gN : ℝ} (ha : 0 < a0) (hg : 0 < gN) (h : S.Lstar ≤ r) :
    0 ≤ S.field a0 r gN - gN ∧ S.field a0 r gN - gN ≤ a0 := by
  rw [S.law_outside h]; exact newton_excess ha hg

/-- The screen is a step: at L* the field jumps from g_N to nu g_N. -/
theorem jump (S : P14Screen) {a0 gN : ℝ} (ha : 0 < a0) (hg : 0 < gN) :
    S.field a0 S.Lstar gN - gN = (nuB (gN / a0) - 1) * gN ∧ 0 < (nuB (gN / a0) - 1) * gN := by
  refine ⟨by rw [S.law_outside le_rfl]; ring, mul_pos ?_ hg⟩
  have : 0 < gN / a0 := div_pos hg ha
  unfold nuB
  have h1 : (1 : ℝ) / 4 < 1 / 4 + 1 / (gN / a0) := by have := one_div_pos.mpr this; linarith
  have h2 : Real.sqrt (1 / 4) < Real.sqrt (1 / 4 + 1 / (gN / a0)) := Real.sqrt_lt_sqrt (by norm_num) h1
  have h3 : Real.sqrt (1 / 4) = 1 / 2 := by
    rw [show (1 : ℝ) / 4 = (1 / 2) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  linarith

end P14Screen

/-- P16, the joint (rule 6). PHYSICS NOT DERIVED BY THE ACTION; v*(0) and the R_3 fraction POSTULATE-FITTED. -/
structure P16Joint where
  vstar0 : ℝ
  H0 : ℝ
  Hz : ℝ → ℝ
  R3 : ℝ
  R3_pos : 0 < R3
  S : ℝ → ℝ
  S_mono : Monotone S
  S_cont : Continuous S
  S_zero : S 0 = 0
  S_lt : S R3 < 1
  S_lim : Filter.Tendsto S Filter.atTop (nhds 1)

namespace P16Joint

/-- v*(z) = v*(0) H0 / H(z). -/
noncomputable def vstar (J : P16Joint) (z : ℝ) : ℝ := J.vstar0 * J.H0 / J.Hz z

/-- Outer branch of a slow system. -/
noncomputable def outer (J : P16Joint) (XMb : ℝ) (Mph : ℝ → ℝ) (r : ℝ) : ℝ :=
  Mph J.R3 + (XMb - Mph J.R3) * (J.S r - J.S J.R3) / (1 - J.S J.R3)

/-- The cold mass profile. -/
noncomputable def Mcold (J : P16Joint) (XMb : ℝ) (Mph : ℝ → ℝ) (slow : Prop) [Decidable slow] (r : ℝ) : ℝ :=
  if slow then (if r ≤ J.R3 then Mph r else J.outer XMb Mph r) else XMb * J.S r

/-- The two branches of a slow system agree at R_3. -/
theorem join (J : P16Joint) (XMb : ℝ) (Mph : ℝ → ℝ) : J.outer XMb Mph J.R3 = Mph J.R3 := by
  unfold outer; simp

/-- The slow profile is continuous at R_3 when M_ph is. -/
theorem continuous_at_R3 (J : P16Joint) (XMb : ℝ) (Mph : ℝ → ℝ) (hM : ContinuousAt Mph J.R3) :
    ContinuousAt (fun r => if r ≤ J.R3 then Mph r else J.outer XMb Mph r) J.R3 := by
  have ho : ContinuousAt (J.outer XMb Mph) J.R3 := by
    unfold outer; exact (continuousAt_const.add
      ((continuousAt_const.mul (J.S_cont.continuousAt.sub continuousAt_const)).div_const _))
  have hj := J.join XMb Mph
  refine ContinuousAt.congr (f := fun r => if r ≤ J.R3 then Mph r else J.outer XMb Mph r) ?_ (by rfl)
  rw [ContinuousAt, show (if J.R3 ≤ J.R3 then Mph J.R3 else J.outer XMb Mph J.R3) = Mph J.R3 by simp]
  have h1 : Filter.Tendsto Mph (nhdsWithin J.R3 (Set.Iic J.R3)) (nhds (Mph J.R3)) := hM.tendsto.mono_left
    nhdsWithin_le_nhds
  have h2 : Filter.Tendsto (J.outer XMb Mph) (nhdsWithin J.R3 (Set.Ioi J.R3)) (nhds (Mph J.R3)) := by
    rw [← hj]; exact ho.tendsto.mono_left nhdsWithin_le_nhds
  have hU : nhds J.R3 = nhdsWithin J.R3 (Set.Iic J.R3) ⊔ nhdsWithin J.R3 (Set.Ioi J.R3) := by
    rw [← nhdsWithin_union, Set.Iic_union_Ioi, nhdsWithin_univ]
  rw [hU]
  refine Filter.Tendsto.sup ?_ ?_
  · refine h1.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with r hr
    simp [Set.mem_Iic.mp hr]
  · refine h2.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with r hr
    simp [not_le.mpr (Set.mem_Ioi.mp hr)]

/-- The slow profile is monotone if M_ph is monotone and the outer share is non-negative. -/
theorem monotone_slow (J : P16Joint) (XMb : ℝ) (Mph : ℝ → ℝ) (hM : Monotone Mph) (hX : Mph J.R3 ≤ XMb) :
    Monotone (fun r => if r ≤ J.R3 then Mph r else J.outer XMb Mph r) := by
  have hd : 0 < 1 - J.S J.R3 := by linarith [J.S_lt]
  have hc : 0 ≤ (XMb - Mph J.R3) / (1 - J.S J.R3) := div_nonneg (by linarith) hd.le
  have ho : ∀ r, J.outer XMb Mph r = Mph J.R3 + (XMb - Mph J.R3) / (1 - J.S J.R3) * (J.S r - J.S J.R3) := by
    intro r; unfold outer; ring
  intro a b hab
  simp only
  by_cases hb : b ≤ J.R3
  · have ha : a ≤ J.R3 := le_trans hab hb
    simp [ha, hb]; exact hM hab
  · by_cases ha : a ≤ J.R3
    · simp only [ha, hb, if_true, if_false]
      rw [ho]
      have : J.S J.R3 ≤ J.S b := J.S_mono (le_of_lt (not_le.mp hb))
      have := mul_nonneg hc (sub_nonneg.mpr this)
      linarith [hM ha]
    · simp only [ha, hb, if_false]
      rw [ho, ho]
      have := mul_le_mul_of_nonneg_left (sub_le_sub_right (J.S_mono hab) (J.S J.R3)) hc
      linarith

/-- Counted once, slow systems: the outer profile tends to X M_b. -/
theorem total_slow (J : P16Joint) (XMb : ℝ) (Mph : ℝ → ℝ) :
    Filter.Tendsto (J.outer XMb Mph) Filter.atTop (nhds XMb) := by
  have hd : 1 - J.S J.R3 ≠ 0 := by linarith [J.S_lt]
  have h := ((J.S_lim.sub_const (J.S J.R3)).const_mul (XMb - Mph J.R3)).div_const (1 - J.S J.R3)
  have h2 := h.const_add (Mph J.R3)
  have e : Mph J.R3 + (XMb - Mph J.R3) * (1 - J.S J.R3) / (1 - J.S J.R3) = XMb := by field_simp; ring
  rw [e] at h2
  refine h2.congr (fun r => ?_)
  unfold outer; ring

/-- Counted once, fast systems: X M_b S r tends to X M_b. -/
theorem total_fast (J : P16Joint) (XMb : ℝ) : Filter.Tendsto (fun r => XMb * J.S r) Filter.atTop (nhds XMb) := by
  simpa using J.S_lim.const_mul XMb

/-- Inside R_3 the slow system's cold mass is the law's phantom mass, so the lensing mass is M + M_ph = nu M. -/
theorem lensing_inside (J : P16Joint) (XMb : ℝ) (y M : ℝ) {r : ℝ} (hr : r ≤ J.R3) :
    M + (if True then (if r ≤ J.R3 then (fun _ => (nuB y - 1) * M) r
      else J.outer XMb (fun _ => (nuB y - 1) * M) r) else XMb * J.S r) = nuB y * M := by
  simp [hr]; ring

/-- v*(z) falls as H(z) grows (v*(0) > 0, H0 > 0). -/
theorem vstar_falls (J : P16Joint) (hv : 0 < J.vstar0) (hH0 : 0 < J.H0) {z1 z2 : ℝ}
    (h1 : 0 < J.Hz z1) (h12 : J.Hz z1 ≤ J.Hz z2) : J.vstar z2 ≤ J.vstar z1 := by
  unfold vstar
  exact div_le_div_of_nonneg_left (by positivity) h1 h12

end P16Joint

end DRV1
