import W2B_Statement
/-! W2-B covariant gate: proofs.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L*
FITTED; footings never pooled. -/
open Real Set Filter Topology
open scoped Asymptotics

namespace W2B

lemma taylor2 (Q : ℝ → ℝ) (hQ : ContDiff ℝ 2 Q) :
    (fun s : ℝ => Q s - (Q 0 + deriv Q 0 * s + (deriv (deriv Q) 0) / 2 * s ^ 2))
      =o[𝓝[>] 0] (fun s => s ^ 2) := by
  have h := (taylor_isLittleO_univ (x₀ := (0 : ℝ)) hQ)
  have h2 : (fun x : ℝ => Q x - taylorWithinEval Q 2 univ 0 x) =o[𝓝[>] 0]
      (fun x => (x - 0) ^ 2) := h.mono nhdsWithin_le_nhds
  convert h2 using 2
  · rw [taylor_within_apply]
    simp [iteratedDerivWithin_univ, Finset.sum_range_succ, iteratedDeriv_succ',
      iteratedDeriv_zero]
    ring_nf
  · ring

lemma taylor3 (Q : ℝ → ℝ) (hQ : ContDiff ℝ 3 Q) :
    (fun s : ℝ => Q s - (Q 0 + deriv Q 0 * s + (deriv (deriv Q) 0) / 2 * s ^ 2
      + (deriv (deriv (deriv Q)) 0) / 6 * s ^ 3))
      =o[𝓝[>] 0] (fun s => s ^ 3) := by
  have h := (taylor_isLittleO_univ (x₀ := (0 : ℝ)) hQ)
  have h2 : (fun x : ℝ => Q x - taylorWithinEval Q 3 univ 0 x) =o[𝓝[>] 0]
      (fun x => (x - 0) ^ 3) := h.mono nhdsWithin_le_nhds
  convert h2 using 2
  · rw [taylor_within_apply]
    simp [iteratedDerivWithin_univ, Finset.sum_range_succ, iteratedDeriv_succ',
      iteratedDeriv_zero]
    ring_nf
  · ring

/-- `Equal` fixes the first three Taylor coefficients at `0+`. -/
lemma equal_coeffs_aux (Q : ℝ → ℝ) (a0 : ℝ) (ha : 0 < a0) (hQ : ContDiff ℝ 3 Q)
    (hEq : Equal Q a0) :
    Q 0 = 0 ∧ deriv Q 0 = 1 ∧ deriv (deriv Q) 0 = -2 / a0 := by
  have hid : Tendsto (fun s : ℝ => s) (𝓝[>] 0) (𝓝 0) := by
    exact (tendsto_id (x := 𝓝[>] (0 : ℝ))).mono_right nhdsWithin_le_nhds
  have hsq : Tendsto (fun s : ℝ => s ^ 2) (𝓝[>] 0) (𝓝 0) := by
    simpa using hid.pow 2
  have hcont : Continuous Q := hQ.continuous
  have hQlim : Tendsto Q (𝓝[>] 0) (𝓝 (Q 0)) :=
    (hcont.tendsto 0).mono_left nhdsWithin_le_nhds
  have hprod : Tendsto (fun s : ℝ => s ^ 2 * ((s - Q s) / s ^ 2)) (𝓝[>] 0) (𝓝 0) := by
    have := hsq.mul hEq
    simpa using this
  have hsubeq : (fun s : ℝ => s ^ 2 * ((s - Q s) / s ^ 2)) =ᶠ[𝓝[>] 0]
      fun s => s - Q s := by
    filter_upwards [self_mem_nhdsWithin] with s hs
    have hs' : s ≠ 0 := ne_of_gt hs
    field_simp [hs']
  have hsub : Tendsto (fun s : ℝ => s - Q s) (𝓝[>] 0) (𝓝 0) :=
    hprod.congr' hsubeq
  have hQlim0 : Tendsto Q (𝓝[>] 0) (𝓝 0) := by
    have h := hid.sub hsub
    simpa [sub_sub_cancel] using h
  have hQ0 : Q 0 = 0 := tendsto_nhds_unique hQlim hQlim0
  have hEqdiv : Tendsto (fun s : ℝ => (s - Q s) / s) (𝓝[>] 0) (𝓝 0) := by
    have h := hid.mul hEq
    have hEq' : (fun s : ℝ => s * ((s - Q s) / s ^ 2)) =ᶠ[𝓝[>] 0]
        fun s => (s - Q s) / s := by
      filter_upwards [self_mem_nhdsWithin] with s hs
      have hs' : s ≠ 0 := ne_of_gt hs
      field_simp [hs']
    simpa using h.congr' hEq'
  have hQdiv : Tendsto (fun s : ℝ => Q s / s) (𝓝[>] 0) (𝓝 1) := by
    have h : (fun s : ℝ => 1 - (s - Q s) / s) =ᶠ[𝓝[>] 0]
        fun s => Q s / s := by
      filter_upwards [self_mem_nhdsWithin] with s hs
      have hs' : s ≠ 0 := ne_of_gt hs
      field_simp [hs']; ring
    have h1 : Tendsto (fun s : ℝ => 1 - (s - Q s) / s) (𝓝[>] 0) (𝓝 1) := by
      have := (tendsto_const_nhds (x := (1 : ℝ)) (f := 𝓝[>] (0 : ℝ))).sub hEqdiv
      simpa using this
    exact h1.congr' h
  have hdiff : Differentiable ℝ Q := hQ.differentiable (by norm_num)
  have hderiv : HasDerivAt Q (deriv Q 0) 0 := (hdiff 0).hasDerivAt
  have hlittle := hderiv.isLittleO
  have hddiv0 : Tendsto (fun s : ℝ => (Q s - Q 0 - (s - 0) * deriv Q 0) / (s - 0))
      (𝓝 0) (𝓝 0) := hlittle.tendsto_div_nhds_zero
  have hddiv : Tendsto (fun s : ℝ => (Q s - Q 0 - s * deriv Q 0) / s)
      (𝓝[>] 0) (𝓝 0) := by
    simpa using hddiv0.mono_left nhdsWithin_le_nhds
  have hdiffq : Tendsto (fun s : ℝ => Q s / s - deriv Q 0) (𝓝[>] 0) (𝓝 0) := by
    refine hddiv.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have hs' : s ≠ 0 := ne_of_gt hs
    rw [hQ0]
    field_simp [hs']; ring
  have hsubq : Tendsto (fun s : ℝ => Q s / s - deriv Q 0) (𝓝[>] 0)
      (𝓝 (1 - deriv Q 0)) := by
    have := hQdiv.sub (tendsto_const_nhds (x := deriv Q 0) (f := 𝓝[>] (0 : ℝ)))
    simpa using this
  have hq1 : deriv Q 0 = 1 := by
    have huniq : (0 : ℝ) = 1 - deriv Q 0 := tendsto_nhds_unique hdiffq hsubq
    linarith
  have hT2 := taylor2 Q (by exact hQ.of_le (by norm_num))
  have hT2lim : Tendsto
      (fun s : ℝ => (Q s - (Q 0 + deriv Q 0 * s + (deriv (deriv Q) 0) / 2 * s ^ 2)) / s ^ 2)
      (𝓝[>] 0) (𝓝 0) := hT2.tendsto_div_nhds_zero
  have hA : Tendsto (fun s : ℝ => (Q s - s) / s ^ 2) (𝓝[>] 0)
      (𝓝 ((deriv (deriv Q) 0) / 2)) := by
    have hshift : Tendsto
        (fun s : ℝ => (Q s - (Q 0 + deriv Q 0 * s + (deriv (deriv Q) 0) / 2 * s ^ 2)) / s ^ 2
          + (deriv (deriv Q) 0) / 2)
        (𝓝[>] 0) (𝓝 (0 + (deriv (deriv Q) 0) / 2)) :=
      hT2lim.add (tendsto_const_nhds (x := (deriv (deriv Q) 0) / 2) (f := 𝓝[>] (0 : ℝ)))
    have heq : (fun s : ℝ => (Q s - (Q 0 + deriv Q 0 * s + (deriv (deriv Q) 0) / 2 * s ^ 2)) / s ^ 2
          + (deriv (deriv Q) 0) / 2) =ᶠ[𝓝[>] 0] fun s => (Q s - s) / s ^ 2 := by
      filter_upwards [self_mem_nhdsWithin] with s hs
      have hs' : s ≠ 0 := ne_of_gt hs
      rw [hQ0, hq1]
      field_simp [hs']; ring
    have := hshift.congr' heq
    simpa using this
  have hB : Tendsto (fun s : ℝ => (Q s - s) / s ^ 2) (𝓝[>] 0) (𝓝 (-(1 / a0))) := by
    have h := hEq.neg
    have heq : (fun s : ℝ => -((s - Q s) / s ^ 2)) =ᶠ[𝓝[>] 0]
        fun s => (Q s - s) / s ^ 2 := by
      filter_upwards [self_mem_nhdsWithin] with s hs
      have hs' : s ≠ 0 := ne_of_gt hs
      field_simp [hs']; ring
    simpa using h.congr' heq
  have hq2 : deriv (deriv Q) 0 = -2 / a0 := by
    have huniq : (deriv (deriv Q) 0) / 2 = -(1 / a0) := tendsto_nhds_unique hA hB
    have ha' : a0 ≠ 0 := ha.ne'
    field_simp [ha'] at huniq ⊢
    linarith
  exact ⟨hQ0, hq1, hq2⟩

/-- Ratio expansion: if `Q = s + q2 s^2 + q3 s^3 + o(s^3)` and
`Q' = 1 + 2 q2 s + 3 q3 s^2 + o(s^2)`, then `Q/(sQ')` has the stated second
order expansion. -/
lemma ratio_lemma (Q Q' : ℝ → ℝ) (q2 q3 : ℝ)
    (hA : Tendsto (fun s => (Q s - (s + q2 * s ^ 2 + q3 * s ^ 3)) / s ^ 3)
      (𝓝[>] 0) (𝓝 0))
    (hB : Tendsto (fun s => (Q' s - (1 + 2 * q2 * s + 3 * q3 * s ^ 2)) / s ^ 2)
      (𝓝[>] 0) (𝓝 0)) :
    Tendsto (fun s => (Q s / (s * Q' s) - (1 - q2 * s + (2 * q2 ^ 2 - 2 * q3) * s ^ 2)) / s ^ 2)
      (𝓝[>] 0) (𝓝 0) := by
  let P : ℝ → ℝ := fun s => 1 - q2 * s + (2 * q2 ^ 2 - 2 * q3) * s ^ 2
  let baseQ : ℝ → ℝ := fun s => s + q2 * s ^ 2 + q3 * s ^ 3
  let baseQ' : ℝ → ℝ := fun s => 1 + 2 * q2 * s + 3 * q3 * s ^ 2
  let u : ℝ → ℝ := fun s => (Q s - baseQ s) / s ^ 3
  let v : ℝ → ℝ := fun s => (Q' s - baseQ' s) / s ^ 2
  have hu : Tendsto u (𝓝[>] 0) (𝓝 0) := hA
  have hv : Tendsto v (𝓝[>] 0) (𝓝 0) := hB
  have hcontbase' : Continuous baseQ' := by fun_prop
  have hbase' : Tendsto baseQ' (𝓝[>] 0) (𝓝 1) := by
    simpa [baseQ'] using (hcontbase'.tendsto 0).mono_left nhdsWithin_le_nhds
  have hcontP : Continuous P := by fun_prop
  have hPlim : Tendsto P (𝓝[>] 0) (𝓝 1) := by
    simpa [P] using (hcontP.tendsto 0).mono_left nhdsWithin_le_nhds
  have hQ'eq : (fun s => Q' s) =ᶠ[𝓝[>] 0] fun s => baseQ' s + s ^ 2 * v s := by
    filter_upwards [self_mem_nhdsWithin] with s hs
    have hs' : s ≠ 0 := ne_of_gt hs
    simp only [v, baseQ']
    field_simp [hs']; ring
  have hsqv : Tendsto (fun s => s ^ 2 * v s) (𝓝[>] 0) (𝓝 0) := by
    have h0 : Tendsto (fun s : ℝ => s) (𝓝[>] 0) (𝓝 0) := by
      exact (tendsto_id (x := 𝓝[>] (0 : ℝ))).mono_right nhdsWithin_le_nhds
    have hsq : Tendsto (fun s : ℝ => s ^ 2) (𝓝[>] 0) (𝓝 0) := by simpa using h0.pow 2
    simpa using hsq.mul hv
  have hQ'lim : Tendsto Q' (𝓝[>] 0) (𝓝 1) := by
    have hsum : Tendsto (fun s => baseQ' s + s ^ 2 * v s) (𝓝[>] 0) (𝓝 (1 + 0)) :=
      hbase'.add hsqv
    rw [add_zero] at hsum
    exact hsum.congr' (by filter_upwards [hQ'eq] with s hs; exact hs.symm)
  let C3 : ℝ := 4 * q2 ^ 3 - 7 * q2 * q3
  let C4 : ℝ := (2 * q2 ^ 2 - 2 * q3) * (3 * q3)
  let R : ℝ → ℝ := fun s => (Q s - s * P s * Q' s) / s ^ 3
  have hR0 : Tendsto (fun s => -C3 * s - C4 * s ^ 2 + u s - P s * v s) (𝓝[>] 0) (𝓝 0) := by
    have hcontlin : Continuous (fun s : ℝ => -C3 * s - C4 * s ^ 2) := by fun_prop
    have hlin : Tendsto (fun s : ℝ => -C3 * s - C4 * s ^ 2) (𝓝[>] 0) (𝓝 0) := by
      simpa using (hcontlin.tendsto 0).mono_left nhdsWithin_le_nhds
    have hPv : Tendsto (fun s => P s * v s) (𝓝[>] 0) (𝓝 0) := by
      simpa using hPlim.mul hv
    have := (hlin.add hu).sub hPv
    simpa using this
  have hR : Tendsto R (𝓝[>] 0) (𝓝 0) := by
    refine hR0.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have hs' : s ≠ 0 := ne_of_gt hs
    simp only [R, u, v, P, baseQ, baseQ', C3, C4]
    field_simp [hs']
    ring
  have hQ'ne : ∀ᶠ s in 𝓝[>] 0, Q' s ≠ 0 := by
    have hclose := (Metric.tendsto_nhds).mp hQ'lim 1 (by norm_num)
    filter_upwards [hclose] with s hs hzero
    rw [hzero] at hs
    norm_num at hs
  have hfinal : Tendsto (fun s => R s / Q' s) (𝓝[>] 0) (𝓝 0) := by
    have h := hR.div hQ'lim one_ne_zero
    simpa [Pi.div_def] using h
  refine hfinal.congr' ?_
  filter_upwards [self_mem_nhdsWithin, hQ'ne] with s hs hne
  have hs' : s ≠ 0 := ne_of_gt hs
  simp only [R, P]
  field_simp [hs', hne]

lemma weak_field_expansion_aux (Q : ℝ → ℝ) (a0 : ℝ) (ha : 0 < a0)
    (hQ : ContDiff ℝ 3 Q) (hEq : Equal Q a0) :
    Tendsto (fun s => (Q s / (s * deriv Q s) - (1 + s / a0)) / s ^ 2)
      (𝓝[>] 0) (𝓝 (2 / a0 ^ 2 - (deriv (deriv (deriv Q)) 0) / 3)) := by
  obtain ⟨hQ0, hq1, hq2⟩ := equal_coeffs_aux Q a0 ha hQ hEq
  let q2 : ℝ := -1 / a0
  let q3 : ℝ := (deriv (deriv (deriv Q)) 0) / 6
  have hq2' : deriv (deriv Q) 0 = 2 * q2 := by rw [hq2]; simp [q2]; ring
  have hT3 := taylor3 Q hQ
  have hT3lim : Tendsto
      (fun s : ℝ => (Q s - (Q 0 + deriv Q 0 * s + (deriv (deriv Q) 0) / 2 * s ^ 2
        + (deriv (deriv (deriv Q)) 0) / 6 * s ^ 3)) / s ^ 3)
      (𝓝[>] 0) (𝓝 0) := hT3.tendsto_div_nhds_zero
  have hA : Tendsto (fun s => (Q s - (s + q2 * s ^ 2 + q3 * s ^ 3)) / s ^ 3)
      (𝓝[>] 0) (𝓝 0) := by
    refine hT3lim.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have hs' : s ≠ 0 := ne_of_gt hs
    simp only [q2, q3]
    rw [hQ0, hq1]
    have : (deriv (deriv Q) 0) / 2 = -1 / a0 := by rw [hq2]; ring
    rw [this]
    field_simp [hs']; ring
  have hQ'cont : ContDiff ℝ 2 (deriv Q) := hQ.deriv'
  have hT2 := taylor2 (deriv Q) hQ'cont
  have hT2lim : Tendsto
      (fun s : ℝ => (deriv Q s - (deriv Q 0 + deriv (deriv Q) 0 * s
        + (deriv (deriv (deriv Q)) 0) / 2 * s ^ 2)) / s ^ 2)
      (𝓝[>] 0) (𝓝 0) := hT2.tendsto_div_nhds_zero
  have hB : Tendsto (fun s => (deriv Q s - (1 + 2 * q2 * s + 3 * q3 * s ^ 2)) / s ^ 2)
      (𝓝[>] 0) (𝓝 0) := by
    refine hT2lim.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have hs' : s ≠ 0 := ne_of_gt hs
    simp only [q3]
    rw [hq1, hq2]
    simp only [q2]
    field_simp [ha.ne', hs']; ring
  have hrat := ratio_lemma Q (deriv Q) q2 q3 hA hB
  let L : ℝ := 2 * q2 ^ 2 - 2 * q3
  have hL : Tendsto (fun s => (Q s / (s * deriv Q s) - (1 + s / a0)) / s ^ 2)
      (𝓝[>] 0) (𝓝 L) := by
    have heq : (fun s : ℝ => (Q s / (s * deriv Q s) - (1 - q2 * s + L * s ^ 2)) / s ^ 2 + L)
        =ᶠ[𝓝[>] 0] fun s => (Q s / (s * deriv Q s) - (1 - q2 * s)) / s ^ 2 := by
      filter_upwards [self_mem_nhdsWithin] with s hs
      have hs' : s ≠ 0 := ne_of_gt hs
      field_simp [hs']; ring
    have hshift : Tendsto
        (fun s : ℝ => (Q s / (s * deriv Q s) - (1 - q2 * s + L * s ^ 2)) / s ^ 2 + L)
        (𝓝[>] 0) (𝓝 (0 + L)) :=
      hrat.add (tendsto_const_nhds (x := L) (f := 𝓝[>] (0 : ℝ)))
    have hlim : Tendsto (fun s : ℝ => (Q s / (s * deriv Q s) - (1 - q2 * s)) / s ^ 2)
        (𝓝[>] 0) (𝓝 L) := by
      have := hshift.congr' heq
      simpa using this
    have heq2 : (fun s : ℝ => (Q s / (s * deriv Q s) - (1 - q2 * s)) / s ^ 2)
        =ᶠ[𝓝[>] 0] fun s => (Q s / (s * deriv Q s) - (1 + s / a0)) / s ^ 2 := by
      filter_upwards with s
      simp only [q2]; ring
    exact hlim.congr' heq2
  have hLexp : L = 2 / a0 ^ 2 - (deriv (deriv (deriv Q)) 0) / 3 := by
    simp only [L, q2, q3]
    field_simp [ha.ne']; ring
  rw [← hLexp]
  simpa using hL

lemma superluminal_aux (Q : ℝ → ℝ) (a0 : ℝ) (ha : 0 < a0)
    (hQ : ContDiff ℝ 3 Q) (hEq : Equal Q a0) :
    ∀ᶠ s in 𝓝[>] 0, 1 < Q s / (s * deriv Q s) := by
  have hExp := weak_field_expansion_aux Q a0 ha hQ hEq
  have hid : Tendsto (fun s : ℝ => s) (𝓝[>] 0) (𝓝 0) := by
    exact (tendsto_id (x := 𝓝[>] (0 : ℝ))).mono_right nhdsWithin_le_nhds
  have hg : Tendsto (fun s => (Q s / (s * deriv Q s) - 1) / s) (𝓝[>] 0) (𝓝 (1 / a0)) := by
    have heq : (fun s : ℝ => (Q s / (s * deriv Q s) - 1) / s)
        =ᶠ[𝓝[>] 0] fun s => 1 / a0
          + s * ((Q s / (s * deriv Q s) - (1 + s / a0)) / s ^ 2) := by
      filter_upwards [self_mem_nhdsWithin] with s hs
      have hs' : s ≠ 0 := ne_of_gt hs
      field_simp [hs']; ring
    have hlim : Tendsto
        (fun s : ℝ => 1 / a0 + s * ((Q s / (s * deriv Q s) - (1 + s / a0)) / s ^ 2))
        (𝓝[>] 0) (𝓝 (1 / a0 + 0 * (2 / a0 ^ 2 - (deriv (deriv (deriv Q)) 0) / 3))) := by
      have hmul := hid.mul hExp
      have := (tendsto_const_nhds (x := (1 / a0 : ℝ)) (f := 𝓝[>] (0 : ℝ))).add hmul
      simpa using this
    have hlim' : Tendsto
        (fun s : ℝ => 1 / a0 + s * ((Q s / (s * deriv Q s) - (1 + s / a0)) / s ^ 2))
        (𝓝[>] 0) (𝓝 (1 / a0)) := by simpa using hlim
    exact hlim'.congr' heq.symm
  have hpos : 0 < 1 / a0 := one_div_pos.mpr ha
  have hev := hg.eventually (eventually_gt_nhds hpos)
  filter_upwards [self_mem_nhdsWithin, hev] with s hs hgt
  have hs' : s ≠ 0 := ne_of_gt hs
  have h1 : 0 < (Q s / (s * deriv Q s) - 1) / s := hgt
  have hmul := mul_pos h1 hs
  have heq : ((Q s / (s * deriv Q s) - 1) / s) * s = Q s / (s * deriv Q s) - 1 := by
    field_simp [hs']
  rw [heq] at hmul
  linarith

/-- T1. -/
theorem t1_cone : T1_cone := by
  intro L s hs hQ'
  unfold cextra cQ LF LFF
  have hden : -deriv L s / (4 * s)
      - 4 * ((s * deriv (deriv L) s - deriv L s) / (16 * s ^ 3)) * s ^ 2
      = -deriv (deriv L) s / 4 := by
    field_simp [hs]; ring
  rw [hden]
  field_simp [hs, hQ']

/-- T2. -/
theorem t2_equal_coeffs : T2_equal_coeffs :=
  equal_coeffs_aux

/-- T3. -/
theorem t3_weak_expansion : T3_weak_expansion :=
  weak_field_expansion_aux

/-- T4. -/
theorem t4_superluminal : T4_superluminal :=
  superluminal_aux

/-- Derivative of HFA1's `Qlaw`. -/
lemma hasDerivAt_Qlaw (a0 s : ℝ) (has : a0 + s ≠ 0) :
    HasDerivAt (fun z => a0 * z / (a0 + z)) (a0 ^ 2 / (a0 + s) ^ 2) s := by
  have hd : HasDerivAt (fun z => a0 * z) a0 s := by
    simpa using ((hasDerivAt_id' s).const_mul a0)
  have hden : HasDerivAt (fun z => a0 + z) 1 s := by
    simpa using ((hasDerivAt_id' s).const_add a0)
  have h := hd.div hden has
  have hval : (a0 * (a0 + s) - a0 * s * 1) / (a0 + s) ^ 2 = a0 ^ 2 / (a0 + s) ^ 2 := by
    field_simp [has]; ring
  simpa [Pi.div_def] using h.congr_deriv hval

/-- T5. -/
theorem t5_Qlaw_cone : T5_Qlaw_cone := by
  intro a0 s ha hs
  have has : a0 + s ≠ 0 := by have := add_pos ha hs; exact this.ne'
  have hderiv := hasDerivAt_Qlaw a0 s has
  have hdval : deriv (Qlaw a0) s = a0 ^ 2 / (a0 + s) ^ 2 := hderiv.deriv
  rw [hdval]
  simp only [Qlaw]
  field_simp [has, hs.ne', ha.ne']

lemma eslope_deriv (a0 D η : ℝ) :
    HasDerivAt (fun y => eslope a0 D y) (d2enh a0 D η) η := by
  unfold eslope d2enh
  have h1 : HasDerivAt (fun y : ℝ => Real.exp y * D ^ 2 / 2) (Real.exp η * D ^ 2 / 2) η := by
    simpa using (((Real.hasDerivAt_exp η).mul_const (D ^ 2)).div_const 2)
  have h2 : HasDerivAt (fun y : ℝ => a0 ^ 2 * (Real.cosh y - 1))
      (a0 ^ 2 * Real.sinh η) η := by
    simpa using (((Real.hasDerivAt_cosh η).sub_const 1).const_mul (a0 ^ 2))
  exact h1.sub h2

lemma eslope_law_zero (a0 D : ℝ) (ha : 0 < a0) (hDa : D < a0) :
    eslope a0 D (Real.log (a0 / (a0 - D))) = 0 := by
  have hm : 0 < a0 - D := by linarith
  have hp : 0 < a0 / (a0 - D) := div_pos ha hm
  unfold eslope
  rw [Real.exp_log hp, Real.cosh_eq, Real.exp_neg, Real.exp_log hp]
  field_simp [hm.ne']
  ring

lemma eslope_mirror_zero (a0 D : ℝ) (ha : 0 < a0) (hD : 0 < D) :
    eslope a0 D (Real.log (a0 / (a0 + D))) = 0 := by
  have hp : 0 < a0 + D := by linarith
  have hq : 0 < a0 / (a0 + D) := div_pos ha hp
  unfold eslope
  rw [Real.exp_log hq, Real.cosh_eq, Real.exp_neg, Real.exp_log hq]
  field_simp [hp.ne']
  ring

lemma d2enh_law (a0 D : ℝ) (ha : 0 < a0) (hDa : D < a0) :
    d2enh a0 D (Real.log (a0 / (a0 - D))) = -a0 * D := by
  have hm : 0 < a0 - D := by linarith
  have hp : 0 < a0 / (a0 - D) := div_pos ha hm
  unfold d2enh
  rw [Real.exp_log hp, Real.sinh_eq, Real.exp_neg, Real.exp_log hp]
  field_simp [hm.ne']
  ring

lemma d2enh_mirror (a0 D : ℝ) (ha : 0 < a0) (hD : 0 < D) :
    d2enh a0 D (Real.log (a0 / (a0 + D))) = a0 * D := by
  have hp : 0 < a0 + D := by linarith
  have hq : 0 < a0 / (a0 + D) := div_pos ha hp
  unfold d2enh
  rw [Real.exp_log hq, Real.sinh_eq, Real.exp_neg, Real.exp_log hq]
  field_simp [hp.ne']
  ring

/-- T6. -/
theorem t6_curvature : T6_curvature := by
  intro a0 D ha hD hDa
  refine ⟨eslope_law_zero a0 D ha hDa, d2enh_law a0 D ha hDa, ?_⟩
  rw [d2enh_law a0 D ha hDa]
  nlinarith

/-- T7. -/
theorem t7_mirror_curvature : T7_mirror_curvature := by
  intro a0 D ha hD hDa
  refine ⟨eslope_mirror_zero a0 D ha hD, d2enh_mirror a0 D ha hD, ?_⟩
  rw [d2enh_mirror a0 D ha hD]
  positivity

/-- T8. -/
theorem t8_match : T8_match := by
  intro a0 k ha h
  have hid : Tendsto (fun s : ℝ => s) (𝓝[>] 0) (𝓝 0) := by
    exact (tendsto_id (x := 𝓝[>] (0 : ℝ))).mono_right nhdsWithin_le_nhds
  have hmul : Tendsto (fun s : ℝ => s * ((s - k * Qlaw a0 s) / s ^ 2))
      (𝓝[>] 0) (𝓝 0) := by
    have := hid.mul h
    simpa using this
  have hEq : (fun s : ℝ => s * ((s - k * Qlaw a0 s) / s ^ 2)) =ᶠ[𝓝[>] 0]
      fun s => 1 - k * a0 / (a0 + s) := by
    filter_upwards [self_mem_nhdsWithin] with s hs
    have hs0 : 0 < s := hs
    have hs' : s ≠ 0 := ne_of_gt hs0
    have haspos : 0 < a0 + s := add_pos ha hs0
    have has : a0 + s ≠ 0 := haspos.ne'
    simp only [Qlaw]
    field_simp [hs', has]
  have hlim : Tendsto (fun s : ℝ => 1 - k * a0 / (a0 + s)) (𝓝[>] 0) (𝓝 (1 - k)) := by
    have hcont : ContinuousAt (fun s : ℝ => 1 - k * a0 / (a0 + s)) 0 := by
      refine continuousAt_const.sub ?_
      refine ContinuousAt.div continuousAt_const ?_ ?_
      · exact continuousAt_const.add continuousAt_id
      · simpa using ha.ne'
    have h0 : (fun s : ℝ => 1 - k * a0 / (a0 + s)) 0 = 1 - k := by
      simp [ha.ne']
    rw [← h0]
    exact hcont.tendsto.mono_left nhdsWithin_le_nhds
  have huniq : (0 : ℝ) = 1 - k := tendsto_nhds_unique hmul (hlim.congr' hEq.symm)
  linarith

/-- T9. -/
theorem t9_Qlaw_equal : T9_Qlaw_equal := by
  intro a0 ha
  unfold Equal
  have hcont : ContinuousAt (fun s : ℝ => 1 / (a0 + s)) 0 := by
    refine ContinuousAt.div continuousAt_const ?_ ?_
    · exact continuousAt_const.add continuousAt_id
    · simpa using ha.ne'
  have h0 : (fun s : ℝ => 1 / (a0 + s)) 0 = 1 / a0 := by simp
  have hlim : Tendsto (fun s : ℝ => 1 / (a0 + s)) (𝓝[>] 0) (𝓝 (1 / a0)) := by
    rw [← h0]
    exact hcont.tendsto.mono_left nhdsWithin_le_nhds
  refine hlim.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with s hs
  have hs0 : 0 < s := hs
  have hs' : s ≠ 0 := ne_of_gt hs0
  have haspos : 0 < a0 + s := add_pos ha hs0
  have has : a0 + s ≠ 0 := haspos.ne'
  simp only [Qlaw]
  field_simp [hs', has]
  ring

/-- Everything at once, for the axioms capture. -/
theorem all :
    T1_cone ∧ T2_equal_coeffs ∧ T3_weak_expansion ∧ T4_superluminal ∧
    T5_Qlaw_cone ∧ T6_curvature ∧ T7_mirror_curvature ∧ T8_match ∧ T9_Qlaw_equal :=
  ⟨t1_cone, t2_equal_coeffs, t3_weak_expansion, t4_superluminal,
    t5_Qlaw_cone, t6_curvature, t7_mirror_curvature, t8_match, t9_Qlaw_equal⟩

end W2B

#print axioms W2B.t1_cone
#print axioms W2B.t2_equal_coeffs
#print axioms W2B.t3_weak_expansion
#print axioms W2B.t4_superluminal
#print axioms W2B.t5_Qlaw_cone
#print axioms W2B.t6_curvature
#print axioms W2B.t7_mirror_curvature
#print axioms W2B.t8_match
#print axioms W2B.t9_Qlaw_equal
#print axioms W2B.all
