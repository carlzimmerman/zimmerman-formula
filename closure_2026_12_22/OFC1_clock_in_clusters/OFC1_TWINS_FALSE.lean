import Mathlib
/-! # OFC1, altered copies: Lean must REFUSE each of the three theorems below (exit 1)
The two helper lemmas are unchanged and must pass. The proofs are those of `OFC1.lean`; in (iii) the lemma name `div_le_iff₀` is turned
to `le_div_iff₀` so that the refusal comes from the inequality and not from a rewrite that finds nothing.
A refused proof does not show that a statement is false; `OFC1.lean` proves that these three are (`edge_three_false`, `edge_no_pull_false`, `law_reversed_false`). -/
open Real Set Filter Topology
namespace OFC1F

/-- `x cos x <= sin x` on `[0, pi]` -/
theorem A_nonneg {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ π) : 0 ≤ sin x - x * cos x := by
  have hd : ∀ y : ℝ, HasDerivAt (fun y => sin y - y * cos y) (y * sin y) y := fun y =>
    ((hasDerivAt_sin y).sub ((hasDerivAt_id y).mul (hasDerivAt_cos y))).congr_deriv (by simp only [id]; ring)
  have hm : MonotoneOn (fun y => sin y - y * cos y) (Icc 0 π) := by
    refine monotoneOn_of_deriv_nonneg (convex_Icc 0 π) (by fun_prop) (fun y _ => (hd y).differentiableAt.differentiableWithinAt) fun y hy => ?_
    rw [interior_Icc] at hy; rw [(hd y).deriv]
    exact mul_nonneg hy.1.le (sin_pos_of_pos_of_lt_pi hy.1 hy.2).le
  simpa using hm (left_mem_Icc.2 pi_pos.le) ⟨h0, h1⟩ h0

/-- mean value: `m r / r = psi c * c^2` for some `c` below `r` -/
theorem mass_slope {R : ℝ} {psi m : ℝ → ℝ} (hm : ContinuousOn m (Icc 0 R))
    (dm : ∀ r ∈ Ioo 0 R, HasDerivAt m (psi r * r ^ 2) r) (m0 : m 0 = 0) {r : ℝ} (hr : 0 < r) (hrR : r ≤ R) :
    ∃ c ∈ Ioo 0 r, m r / r = psi c * c ^ 2 := by
  obtain ⟨c, hc, e⟩ := exists_hasDerivAt_eq_slope m (fun r => psi r * r ^ 2) hr
    (hm.mono (Icc_subset_Icc_right hrR)) (fun x hx => dm x ⟨hx.1, hx.2.trans_le hrR⟩)
  exact ⟨c, hc, by rw [e, m0, sub_zero, sub_zero]⟩

/-- (i) 3 in place of pi -/
theorem edge_three {mu R : ℝ} {psi dpsi m : ℝ → ℝ} (hmu : 0 < mu) (hR : 0 < R)
    (cpsi : ContinuousOn psi (Icc 0 R)) (cm : ContinuousOn m (Icc 0 R))
    (dψ : ∀ r ∈ Ioo 0 R, HasDerivAt psi (dpsi r) r)
    (dm : ∀ r ∈ Ioo 0 R, HasDerivAt m (psi r * r ^ 2) r)
    (pull : ∀ r ∈ Ioo 0 R, dpsi r ≤ -(mu ^ 2 * m r / r ^ 2))
    (pos : ∀ r ∈ Ioo 0 R, 0 < psi r) (m0 : m 0 = 0) (hend : 0 ≤ psi R) : mu * R ≤ 3 := by
  by_contra hcon
  have hlt : π < mu * R := not_le.1 hcon
  obtain ⟨k, hk⟩ : ∃ k, k = π / R := ⟨_, rfl⟩
  have hk0 : 0 < k := by rw [hk]; exact div_pos pi_pos hR
  have hkR : k * R = π := by rw [hk]; field_simp
  have hkmu : k < mu := by rw [hk, div_lt_iff₀ hR]; exact hlt
  obtain ⟨B, hB⟩ := isCompact_Icc.exists_bound_of_continuousOn cpsi
  have cq : ContinuousOn (fun r => m r / r) (Icc 0 R) := by
    intro r hr
    rcases hr.1.eq_or_lt with h | h
    · subst h
      have hb : ∀ r ∈ Icc 0 R, ‖m r / r‖ ≤ B * r ^ 2 := by
        intro r hr
        have hB0 : 0 ≤ B := (norm_nonneg _).trans (hB r hr)
        rcases hr.1.eq_or_lt with h | h
        · subst h; simp
        · obtain ⟨c, hc, e⟩ := mass_slope cm dm m0 h hr.2
          have h1 := hB c ⟨hc.1.le, hc.2.le.trans hr.2⟩
          rw [e, norm_mul, norm_of_nonneg (sq_nonneg c)]
          exact mul_le_mul h1 (pow_le_pow_left₀ hc.1.le hc.2.le 2) (sq_nonneg c) hB0
      have hl : Tendsto (fun r : ℝ => B * r ^ 2) (𝓝[Icc 0 R] 0) (𝓝 0) := by
        have : Continuous fun r : ℝ => B * r ^ 2 := by fun_prop
        simpa using (this.tendsto 0).mono_left nhdsWithin_le_nhds
      have := squeeze_zero_norm' (eventually_mem_nhdsWithin.mono hb) hl
      simpa [ContinuousWithinAt] using this
    · exact (cm r hr).div continuousWithinAt_id h.ne'
  have cH : ContinuousOn (fun r => psi r * (sin (k * r) - k * r * cos (k * r)) - mu ^ 2 * (m r / r) * sin (k * r)) (Icc 0 R) :=
    (cpsi.mul (by fun_prop)).sub ((continuousOn_const.mul cq).mul (by fun_prop))
  have anti : StrictAntiOn (fun r => psi r * (sin (k * r) - k * r * cos (k * r)) - mu ^ 2 * (m r / r) * sin (k * r)) (Icc 0 R) := by
    refine strictAntiOn_of_deriv_neg (convex_Icc 0 R) cH fun r hr => ?_
    rw [interior_Icc] at hr
    have r0 : r ≠ 0 := hr.1.ne'
    have hkr0 : 0 < k * r := mul_pos hk0 hr.1
    have hkr1 : k * r < π := by rw [← hkR]; exact mul_lt_mul_of_pos_left hr.2 hk0
    have dk : HasDerivAt (fun r => k * r) k r := by simpa using (hasDerivAt_id r).const_mul k
    have hA : HasDerivAt (fun r => sin (k * r) - k * r * cos (k * r)) (k ^ 2 * r * sin (k * r)) r :=
      (dk.sin.sub (dk.mul dk.cos)).congr_deriv (by ring)
    have hq : HasDerivAt (fun r => m r / r) (psi r * r - m r / r ^ 2) r :=
      ((dm r hr).div (hasDerivAt_id r) r0).congr_deriv (by simp only [id]; field_simp)
    have hH := ((dψ r hr).mul hA).sub ((hq.const_mul (mu ^ 2)).mul dk.sin)
    have e : deriv (fun r => psi r * (sin (k * r) - k * r * cos (k * r)) - mu ^ 2 * (m r / r) * sin (k * r)) r
        = (dpsi r + mu ^ 2 * m r / r ^ 2) * (sin (k * r) - k * r * cos (k * r)) + (k ^ 2 - mu ^ 2) * (psi r * r * sin (k * r)) := by
      refine hH.deriv.trans ?_
      field_simp; ring
    rw [e]
    have p1 : (dpsi r + mu ^ 2 * m r / r ^ 2) * (sin (k * r) - k * r * cos (k * r)) ≤ 0 :=
      mul_nonpos_of_nonpos_of_nonneg (by linarith [pull r hr]) (A_nonneg hkr0.le hkr1.le)
    have p2 : (k ^ 2 - mu ^ 2) * (psi r * r * sin (k * r)) < 0 :=
      mul_neg_of_neg_of_pos (by nlinarith) (mul_pos (mul_pos (pos r hr) hr.1) (sin_pos_of_pos_of_lt_pi hkr0 hkr1))
    linarith
  have h := anti (left_mem_Icc.2 hR.le) (right_mem_Icc.2 hR.le) hR
  simp only [hkR, mul_zero, sin_zero, sin_pi, cos_pi, zero_mul, sub_zero] at h
  nlinarith [mul_nonneg hend pi_pos.le]

/-- (ii) without the hypothesis that the law never weakens gravity -/
theorem edge_no_pull {mu R : ℝ} {psi dpsi m : ℝ → ℝ} (hmu : 0 < mu) (hR : 0 < R)
    (cpsi : ContinuousOn psi (Icc 0 R)) (cm : ContinuousOn m (Icc 0 R))
    (dψ : ∀ r ∈ Ioo 0 R, HasDerivAt psi (dpsi r) r)
    (dm : ∀ r ∈ Ioo 0 R, HasDerivAt m (psi r * r ^ 2) r)
    (pos : ∀ r ∈ Ioo 0 R, 0 < psi r) (m0 : m 0 = 0) (hend : 0 ≤ psi R) : mu * R ≤ π := by
  by_contra hcon
  have hlt : π < mu * R := not_le.1 hcon
  obtain ⟨k, hk⟩ : ∃ k, k = π / R := ⟨_, rfl⟩
  have hk0 : 0 < k := by rw [hk]; exact div_pos pi_pos hR
  have hkR : k * R = π := by rw [hk]; field_simp
  have hkmu : k < mu := by rw [hk, div_lt_iff₀ hR]; exact hlt
  obtain ⟨B, hB⟩ := isCompact_Icc.exists_bound_of_continuousOn cpsi
  have cq : ContinuousOn (fun r => m r / r) (Icc 0 R) := by
    intro r hr
    rcases hr.1.eq_or_lt with h | h
    · subst h
      have hb : ∀ r ∈ Icc 0 R, ‖m r / r‖ ≤ B * r ^ 2 := by
        intro r hr
        have hB0 : 0 ≤ B := (norm_nonneg _).trans (hB r hr)
        rcases hr.1.eq_or_lt with h | h
        · subst h; simp
        · obtain ⟨c, hc, e⟩ := mass_slope cm dm m0 h hr.2
          have h1 := hB c ⟨hc.1.le, hc.2.le.trans hr.2⟩
          rw [e, norm_mul, norm_of_nonneg (sq_nonneg c)]
          exact mul_le_mul h1 (pow_le_pow_left₀ hc.1.le hc.2.le 2) (sq_nonneg c) hB0
      have hl : Tendsto (fun r : ℝ => B * r ^ 2) (𝓝[Icc 0 R] 0) (𝓝 0) := by
        have : Continuous fun r : ℝ => B * r ^ 2 := by fun_prop
        simpa using (this.tendsto 0).mono_left nhdsWithin_le_nhds
      have := squeeze_zero_norm' (eventually_mem_nhdsWithin.mono hb) hl
      simpa [ContinuousWithinAt] using this
    · exact (cm r hr).div continuousWithinAt_id h.ne'
  have cH : ContinuousOn (fun r => psi r * (sin (k * r) - k * r * cos (k * r)) - mu ^ 2 * (m r / r) * sin (k * r)) (Icc 0 R) :=
    (cpsi.mul (by fun_prop)).sub ((continuousOn_const.mul cq).mul (by fun_prop))
  have anti : StrictAntiOn (fun r => psi r * (sin (k * r) - k * r * cos (k * r)) - mu ^ 2 * (m r / r) * sin (k * r)) (Icc 0 R) := by
    refine strictAntiOn_of_deriv_neg (convex_Icc 0 R) cH fun r hr => ?_
    rw [interior_Icc] at hr
    have r0 : r ≠ 0 := hr.1.ne'
    have hkr0 : 0 < k * r := mul_pos hk0 hr.1
    have hkr1 : k * r < π := by rw [← hkR]; exact mul_lt_mul_of_pos_left hr.2 hk0
    have dk : HasDerivAt (fun r => k * r) k r := by simpa using (hasDerivAt_id r).const_mul k
    have hA : HasDerivAt (fun r => sin (k * r) - k * r * cos (k * r)) (k ^ 2 * r * sin (k * r)) r :=
      (dk.sin.sub (dk.mul dk.cos)).congr_deriv (by ring)
    have hq : HasDerivAt (fun r => m r / r) (psi r * r - m r / r ^ 2) r :=
      ((dm r hr).div (hasDerivAt_id r) r0).congr_deriv (by simp only [id]; field_simp)
    have hH := ((dψ r hr).mul hA).sub ((hq.const_mul (mu ^ 2)).mul dk.sin)
    have e : deriv (fun r => psi r * (sin (k * r) - k * r * cos (k * r)) - mu ^ 2 * (m r / r) * sin (k * r)) r
        = (dpsi r + mu ^ 2 * m r / r ^ 2) * (sin (k * r) - k * r * cos (k * r)) + (k ^ 2 - mu ^ 2) * (psi r * r * sin (k * r)) := by
      refine hH.deriv.trans ?_
      field_simp; ring
    rw [e]
    have p1 : (dpsi r + mu ^ 2 * m r / r ^ 2) * (sin (k * r) - k * r * cos (k * r)) ≤ 0 :=
      mul_nonpos_of_nonpos_of_nonneg (by linarith [pull r hr]) (A_nonneg hkr0.le hkr1.le)
    have p2 : (k ^ 2 - mu ^ 2) * (psi r * r * sin (k * r)) < 0 :=
      mul_neg_of_neg_of_pos (by nlinarith) (mul_pos (mul_pos (pos r hr) hr.1) (sin_pos_of_pos_of_lt_pi hkr0 hkr1))
    linarith
  have h := anti (left_mem_Icc.2 hR.le) (right_mem_Icc.2 hR.le) hR
  simp only [hkR, mul_zero, sin_zero, sin_pi, cos_pi, zero_mul, sub_zero] at h
  nlinarith [mul_nonneg hend pi_pos.le]

/-- (iii) the inequality reversed -/
theorem law_reversed {g a0 gN : ℝ} (hg : 0 < g) (ha : 0 < a0) (law : g ^ 2 / (a0 + g) = gN) : g ≤ gN := by
  rw [← law, le_div_iff₀ (by positivity)]; nlinarith [mul_pos hg ha]

end OFC1F
