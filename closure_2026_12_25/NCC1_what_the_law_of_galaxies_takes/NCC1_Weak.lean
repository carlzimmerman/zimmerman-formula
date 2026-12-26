import NCC1_Statement
/-! G4 and G6: what `Equal` is worth in everyday gravity, and what a smooth push needs for it. A4: not every smooth fluid has it. -/
open MeasureTheory Set Filter Topology
namespace NCC1

/-- `Equal` upside down: s^2/(s - Q s) tends to a0 -/
lemma equal_iff_inv {Q : ℝ → ℝ} {a0 : ℝ} (ha : 0 < a0) : Equal Q a0 ↔ Tendsto (fun s => s ^ 2 / (s - Q s)) (𝓝[>] 0) (𝓝 a0) := by
  unfold Equal
  constructor
  · intro h
    have := h.inv₀ (one_div_pos.2 ha).ne'
    simpa using this
  · intro h
    have := h.inv₀ ha.ne'
    simpa using this

theorem g4 : G4 := by
  intro G M a0 Q g hG hM ha hQ mono lim sol
  have hGM : 0 < G * M := mul_pos hG hM
  rw [equal_iff_inv ha]
  set f : ℝ → ℝ := fun s => s - Q s with hf
  -- f is positive: it climbs from 0
  have fpos : ∀ s, 0 < s → 0 < f s := fun s hs => by
    have h2 : f (s / 2) < f s := mono (show s / 2 ∈ Ioi 0 from half_pos hs) hs (half_lt_self hs)
    have h1 : 0 ≤ f (s / 2) := by
      refine le_of_tendsto lim ?_
      filter_upwards [Ioo_mem_nhdsGT (half_pos hs)] with t ht
      exact (mono ht.1 (half_pos hs) ht.2).le
    linarith
  have eqn : ∀ r, 0 < r → f (g r) = G * M / r ^ 2 := fun r hr => (sol r hr).2
  have speed : ∀ r, 0 < r → (r * g r) ^ 2 = G * M * (g r ^ 2 / f (g r)) := fun r hr => by
    rw [eqn r hr]; field_simp
  have fcont : ContinuousOn f (Ioi 0) := continuousOn_id.sub hQ.cont
  -- far out the pull goes to nothing
  have far : Tendsto g atTop (𝓝[>] 0) := by
    rw [tendsto_nhdsWithin_iff]
    refine ⟨?_, (eventually_gt_atTop 0).mono fun r hr => (sol r hr).1⟩
    rw [Metric.tendsto_atTop]
    intro e he
    have fe := fpos e he
    refine ⟨√(G * M / f e) + 1, fun r hr => ?_⟩
    have r0 : 0 < r := by have := Real.sqrt_nonneg (G * M / f e); linarith
    have r1 : √(G * M / f e) < r := by linarith
    have r2 : G * M / f e < r ^ 2 := (Real.sqrt_lt' r0).1 r1
    have k : f (g r) < f e := by
      rw [eqn r r0, div_lt_iff₀ (by positivity)]
      have := (div_lt_iff₀ fe).1 r2; linarith
    rw [Real.dist_eq, sub_zero, abs_of_pos (sol r r0).1]
    exact (mono.lt_iff_lt (sol r r0).1 he).1 k
  constructor
  · -- one flat curve gives equal strength
    intro flat
    -- the distance at which the pull is s
    let d : ℝ → ℝ := fun s => √(G * M / f s)
    have dpos : ∀ s, 0 < s → 0 < d s := fun s hs => Real.sqrt_pos.2 (div_pos hGM (fpos s hs))
    have gd : ∀ s, 0 < s → g (d s) = s := fun s hs => by
      have : f (g (d s)) = f s := by
        rw [eqn _ (dpos s hs), Real.sq_sqrt (div_pos hGM (fpos s hs)).le]; have := (fpos s hs).ne'; field_simp
      exact mono.injOn (sol _ (dpos s hs)).1 hs this
    have dinf : Tendsto d (𝓝[>] 0) atTop := by
      have l0 : Tendsto f (𝓝[>] 0) (𝓝[>] 0) := tendsto_nhdsWithin_iff.2 ⟨lim, eventually_mem_nhdsWithin.mono fun s hs => fpos s hs⟩
      have l1 : Tendsto (fun s => G * M / f s) (𝓝[>] 0) atTop := by
        exact ((tendsto_inv_nhdsGT_zero.comp l0).const_mul_atTop hGM).congr fun s => (div_eq_mul_inv _ _).symm
      exact Real.tendsto_sqrt_atTop.comp l1
    have t := (flat.comp dinf).const_mul (G * M)⁻¹
    have e : (G * M)⁻¹ * (G * M * a0) = a0 := by field_simp
    rw [e] at t
    refine t.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    simp only [Function.comp]
    rw [speed _ (dpos s hs), gd s hs]
    field_simp
    rfl
  · intro eq
    have t := (eq.comp far).const_mul (G * M)
    refine t.congr' ?_
    filter_upwards [eventually_gt_atTop 0] with r hr
    exact (speed r hr).symm

/-- a smooth push to second order -/
lemma second_order {Q Q1 : ℝ → ℝ} {k b : ℝ} (q0 : Q 0 = 0) (h1 : ∀ᶠ s in 𝓝 0, HasDerivAt Q (Q1 s) s) (hk : Q1 0 = k) (hb : HasDerivAt Q1 b 0) :
    Tendsto (fun s => (Q s - k * s) / s ^ 2) (𝓝[>] 0) (𝓝 (b / 2)) := by
  -- the quotient of the slopes, by l'Hopital
  have d : Tendsto (fun s => (Q1 s - k) / (2 * s)) (𝓝[>] 0) (𝓝 (b / 2)) := by
    have := hasDerivAt_iff_tendsto_slope.1 hb
    have t : Tendsto (slope Q1 0) (𝓝[>] 0) (𝓝 b) := this.mono_left (nhdsWithin_mono _ fun x hx => (ne_of_gt hx : x ≠ 0))
    refine (t.div_const 2).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have : (s : ℝ) ≠ 0 := ne_of_gt hs
    rw [slope_def_field, hk, sub_zero]; field_simp
  have cQ : ContinuousAt Q 0 := (h1.self_of_nhds).continuousAt
  refine HasDerivAt.lhopital_zero_nhdsGT (f := fun s => Q s - k * s) (g := fun s => s ^ 2) (f' := fun s => Q1 s - k) (g' := fun s => 2 * s) ?_ ?_ ?_ ?_ ?_ d
  · filter_upwards [h1.filter_mono nhdsWithin_le_nhds] with s hs
    simpa using hs.fun_sub ((hasDerivAt_id' s).const_mul k)
  · filter_upwards with s; simpa using (hasDerivAt_id' s).fun_pow 2
  · filter_upwards [self_mem_nhdsWithin] with s hs
    exact (mul_pos two_pos hs).ne'
  · have : Tendsto (fun s => Q s - k * s) (𝓝 0) (𝓝 (Q 0 - k * 0)) := cQ.tendsto.sub (tendsto_id.const_mul k)
    rw [q0, mul_zero, sub_zero] at this
    exact this.mono_left nhdsWithin_le_nhds
  · have : Tendsto (fun s : ℝ => s ^ 2) (𝓝 0) (𝓝 (0 ^ 2)) := (continuous_pow 2).tendsto 0
    rw [zero_pow two_ne_zero] at this
    exact this.mono_left nhdsWithin_le_nhds

theorem g6 : G6 := by
  intro Q Q1 k b q0 h1 hk hb
  have h0 : HasDerivAt Q k 0 := by have := h1.self_of_nhds; rwa [hk] at this
  -- Q s/s tends to k
  have sl : Tendsto (fun s => Q s / s) (𝓝[>] 0) (𝓝 k) := by
    have t : Tendsto (slope Q 0) (𝓝[>] 0) (𝓝 k) := (hasDerivAt_iff_tendsto_slope.1 h0).mono_left (nhdsWithin_mono _ fun x hx => (ne_of_gt hx : x ≠ 0))
    refine t.congr fun s => ?_
    rw [slope_def_field, q0, sub_zero, sub_zero]
  refine ⟨fun k1 _ => ?_, fun k1 G M g hG hM sol far => ?_, fun k1 => ?_⟩
  · have t := (second_order q0 h1 hk hb).neg
    have e : -(b / 2) = 1 / (-2 / b) := by
      by_cases hb0 : b = 0
      · simp [hb0]
      · field_simp
    rw [e] at t
    refine t.congr fun s => ?_
    rw [k1]; ring
  · have far' : Tendsto g atTop (𝓝[>] 0) := tendsto_nhdsWithin_iff.2 ⟨far, (eventually_gt_atTop 0).mono fun r hr => (sol r hr).1⟩
    have t : Tendsto (fun r => G * M / (1 - Q (g r) / g r)) atTop (𝓝 (G * M / (1 - k))) :=
      tendsto_const_nhds.div (tendsto_const_nhds.sub (sl.comp far')) (sub_pos.2 k1).ne'
    refine t.congr' ?_
    filter_upwards [eventually_gt_atTop 0] with r hr
    obtain ⟨g0, e⟩ := sol r hr
    have p : 0 < G * M / r ^ 2 := by positivity
    have q : g r - Q (g r) ≠ 0 := by rw [e]; exact p.ne'
    have e' : G * M = (g r - Q (g r)) * r ^ 2 := by rw [e]; field_simp
    have : 1 - Q (g r) / g r = (g r - Q (g r)) / g r := by field_simp
    rw [this, e']; field_simp
  · filter_upwards [sl.eventually (lt_mem_nhds k1), self_mem_nhdsWithin] with s hs s0
    have s0' : (0 : ℝ) < s := s0
    have := (lt_div_iff₀ s0').1 hs
    linarith

theorem not_a4 : ¬ A4 := fun h => by
  obtain ⟨a0, ha, eq⟩ := h (fun _ => 0) ⟨continuousOn_const, fun _ _ _ _ _ => le_refl _, fun _ _ => le_refl _⟩ contDiff_const rfl
  have t : Tendsto (fun s : ℝ => s * ((s - 0) / s ^ 2)) (𝓝[>] 0) (𝓝 (0 * (1 / a0))) := (tendsto_id.mono_left nhdsWithin_le_nhds).mul eq
  have t1 : Tendsto (fun s : ℝ => s * ((s - 0) / s ^ 2)) (𝓝[>] 0) (𝓝 1) := by
    refine tendsto_const_nhds.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have : s ≠ 0 := ne_of_gt hs
    rw [sub_zero]; field_simp
  have := tendsto_nhds_unique t t1
  norm_num at this
end NCC1
