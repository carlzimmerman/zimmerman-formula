import LCC9_Law
import LCC2_Metric
/-! Second order in a height r, evenly in everything else; limits of integrals over a bounded piece; the push's energy has two continuous slopes off the edge. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC10
open LCC1

section taylor
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- second order along v, evenly near ξ -/
lemma tay {g : E → ℝ} {ξ : E} (h : ContDiffAt ℝ 2 g ξ) (v : E) :
    Tendsto (fun q : E × ℝ => (g (q.1 + q.2 • v) - g q.1 - q.2 * fderiv ℝ g q.1 v) / q.2 ^ 2) (𝓝 ξ ×ˢ 𝓝[≠] 0) (𝓝 (fderiv ℝ (fderiv ℝ g) ξ v v / 2)) := by
  set L := fderiv ℝ (fderiv ℝ g) ξ
  have s : HasStrictFDerivAt (fderiv ℝ g) L ξ := (h.fderiv_right (m := 1) (by norm_num)).hasStrictFDerivAt (by simp)
  rw [Metric.tendsto_nhds]
  intro ε hε
  have k0 : 0 < ε / (2 * (‖v‖ ^ 2 + 1)) := by positivity
  have n1 := s.isLittleO.def k0
  have d1 : ∀ᶠ x in 𝓝 ξ, DifferentiableAt ℝ g x := (h.eventually (by simp)).mono fun x hx => hx.differentiableAt (by simp)
  obtain ⟨δ, δ0, hδ⟩ := Metric.eventually_nhds_iff_ball.1 n1
  obtain ⟨δ', δ0', hδ'⟩ := Metric.eventually_nhds_iff_ball.1 d1
  set ρ := min δ δ' / 2
  have ρ0 : 0 < ρ := half_pos (lt_min δ0 δ0')
  have r1 : ∀ᶠ r in 𝓝[≠] (0 : ℝ), |r| * ‖v‖ < ρ ∧ r ≠ 0 := by
    have : Continuous fun r : ℝ => |r| * ‖v‖ := by fun_prop
    exact ((this.continuousAt.eventually_lt continuousAt_const (by simpa using ρ0)).filter_mono nhdsWithin_le_nhds).and self_mem_nhdsWithin
  filter_upwards [(Filter.eventually_mem_set.2 (Metric.ball_mem_nhds ξ ρ0)).prod_mk r1] with ⟨x, r⟩ ⟨hx, hr, r0⟩
  simp only at hx hr r0 ⊢
  have inb : ∀ t, |t| ≤ |r| → x + t • v ∈ Metric.ball ξ (min δ δ') := fun t ht => by
    rw [mem_ball_iff_norm] at hx ⊢
    calc ‖x + t • v - ξ‖ ≤ ‖x - ξ‖ + ‖t • v‖ := by rw [show x + t • v - ξ = (x - ξ) + t • v by abel]; exact norm_add_le _ _
      _ < ρ + ρ := by rw [norm_smul, Real.norm_eq_abs]; exact add_lt_add hx ((mul_le_mul_of_nonneg_right ht (norm_nonneg v)).trans_lt hr)
      _ = _ := by ring
  have in0 : x ∈ Metric.ball ξ (min δ δ') := by simpa using inb 0 (by simp)
  let φ : ℝ → ℝ := fun t => g (x + t • v) - g x - t * fderiv ℝ g x v - t ^ 2 / 2 * L v v
  have dφ : ∀ t, |t| ≤ |r| → HasDerivAt φ (fderiv ℝ g (x + t • v) v - fderiv ℝ g x v - t * L v v) t := fun t ht => by
    have l : HasDerivAt (fun t : ℝ => x + t • v) v t := by simpa using ((hasDerivAt_id t).smul_const v).const_add x
    have a := (hδ' _ (Metric.ball_subset_ball (min_le_right _ _) (inb t ht))).hasFDerivAt.comp_hasDerivAt t l
    exact (((a.sub_const (g x)).fun_sub ((hasDerivAt_id t).mul_const (fderiv ℝ g x v))).fun_sub ((((hasDerivAt_id t).fun_pow 2).div_const 2).mul_const (L v v))).congr_deriv (by simp)
  have bd : ∀ t, |t| ≤ |r| → ‖fderiv ℝ g (x + t • v) v - fderiv ℝ g x v - t * L v v‖ ≤ ε / 2 * |r| := fun t ht => by
    have q := hδ (x + t • v, x) (by rw [Metric.mem_ball, Prod.dist_eq]; exact max_lt (Metric.ball_subset_ball (min_le_left _ _) (inb t ht)) (Metric.ball_subset_ball (min_le_left _ _) in0))
    simp only [add_sub_cancel_left] at q
    have e : fderiv ℝ g (x + t • v) v - fderiv ℝ g x v - t * L v v = (fderiv ℝ g (x + t • v) - fderiv ℝ g x - L (t • v)) v := by simp
    rw [e]
    calc _ ≤ ‖fderiv ℝ g (x + t • v) - fderiv ℝ g x - L (t • v)‖ * ‖v‖ := ContinuousLinearMap.le_opNorm _ _
      _ ≤ ε / (2 * (‖v‖ ^ 2 + 1)) * ‖t • v‖ * ‖v‖ := mul_le_mul_of_nonneg_right q (norm_nonneg v)
      _ = ε / 2 * |t| * (‖v‖ ^ 2 / (‖v‖ ^ 2 + 1)) := by rw [norm_smul, Real.norm_eq_abs]; field_simp
      _ ≤ ε / 2 * |r| * 1 := mul_le_mul (mul_le_mul_of_nonneg_left ht (by positivity)) ((div_le_one (by positivity)).2 (by linarith)) (by positivity) (by positivity)
      _ = _ := mul_one _
  have mv := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (f := φ) (C := ε / 2 * |r|) (s := Metric.closedBall 0 |r|) (x := 0) (y := r)
    (fun t ht => (dφ t (by simpa using ht)).hasDerivWithinAt) (fun t ht => bd t (by simpa using ht)) (convex_closedBall _ _) (Metric.mem_closedBall_self (abs_nonneg _)) (by simp)
  have p0 : φ 0 = 0 := by simp [φ]
  rw [p0, sub_zero, sub_zero, Real.norm_eq_abs, Real.norm_eq_abs] at mv
  have r2 : 0 < |r| := abs_pos.2 r0
  have e1 : (g (x + r • v) - g x - r * fderiv ℝ g x v) / r ^ 2 - L v v / 2 = φ r / r ^ 2 := by simp only [φ]; field_simp
  rw [Real.dist_eq, e1, abs_div, abs_of_pos (by positivity : 0 < r ^ 2), div_lt_iff₀ (by positivity), ← sq_abs r]
  nlinarith [pow_pos r2 2]

variable {Φ : E × ℝ → ℝ} {p : E}
/-- the first slope in the height, at height 0 -/
noncomputable def lin (Φ : E × ℝ → ℝ) (p : E) : ℝ := deriv (fun r => Φ (p, r)) 0
noncomputable def sec (Φ : E × ℝ → ℝ) (p : E) : ℝ := fderiv ℝ (fderiv ℝ Φ) (p, 0) (0, 1) (0, 1) / 2

lemma lin_at (h : DifferentiableAt ℝ Φ (p, 0)) : HasDerivAt (fun r => Φ (p, r)) (fderiv ℝ Φ (p, 0) (0, 1)) 0 := by
  have l : HasDerivAt (fun r : ℝ => (p, r)) ((0 : E), (1 : ℝ)) 0 := (hasDerivAt_const _ _).prodMk (hasDerivAt_id _)
  exact h.hasFDerivAt.comp_hasDerivAt (0 : ℝ) l
lemma lin_near (h : ContDiffAt ℝ 2 Φ (p, 0)) : ∀ᶠ x in 𝓝 p, lin Φ x = fderiv ℝ Φ (x, 0) (0, 1) := by
  have c : ContinuousAt (fun x : E => (x, (0 : ℝ))) p := by fun_prop
  exact (c.eventually (h.eventually (by simp))).mono fun x hx => (lin_at (hx.differentiableAt (by simp))).deriv
/-- second order in the height r, evenly in the rest -/
lemma tayp (h : ContDiffAt ℝ 2 Φ (p, 0)) :
    Tendsto (fun q : E × ℝ => (Φ q - Φ (q.1, 0) - q.2 * lin Φ q.1) / q.2 ^ 2) (𝓝 p ×ˢ 𝓝[≠] 0) (𝓝 (sec Φ p)) := by
  have c : Tendsto (fun q : E × ℝ => ((q.1, (0 : ℝ)), q.2)) (𝓝 p ×ˢ 𝓝[≠] 0) (𝓝 (p, 0) ×ˢ 𝓝[≠] 0) := by
    have c0 : ContinuousAt (fun x : E => (x, (0 : ℝ))) p := by fun_prop
    exact (c0.tendsto.comp tendsto_fst).prodMk tendsto_snd
  refine ((tay h (0, 1)).comp c).congr' ?_
  filter_upwards [(lin_near h).prod_inl (𝓝[≠] (0 : ℝ))] with q hq
  simp [hq]
/-- first order -/
lemma tay1 (h : ContDiffAt ℝ 2 Φ (p, 0)) :
    Tendsto (fun q : E × ℝ => (Φ q - Φ (q.1, 0)) / q.2) (𝓝 p ×ˢ 𝓝[≠] 0) (𝓝 (lin Φ p)) := by
  have l : Tendsto (fun q : E × ℝ => lin Φ q.1) (𝓝 p ×ˢ 𝓝[≠] 0) (𝓝 (lin Φ p)) := by
    have c0 : ContinuousAt (fun x : E => (x, (0 : ℝ))) p := by fun_prop
    have c1 : ContinuousAt (fun y => fderiv ℝ Φ y (0, 1)) (p, 0) := ((h.fderiv_right (m := 1) (by norm_num)).continuousAt.clm_apply continuousAt_const)
    have c2 : ContinuousAt (fun x : E => fderiv ℝ Φ (x, 0) (0, 1)) p := ContinuousAt.comp (g := fun y => fderiv ℝ Φ y (0, 1)) (f := fun x : E => (x, (0 : ℝ))) c1 c0
    have : ContinuousAt (lin Φ) p := c2.congr ((lin_near h).mono fun x hx => hx.symm)
    exact this.tendsto.comp tendsto_fst
  have r : Tendsto (fun q : E × ℝ => q.2) (𝓝 p ×ˢ 𝓝[≠] 0) (𝓝 0) := (tendsto_nhdsWithin_iff.1 tendsto_id).1.comp tendsto_snd
  have k := (r.mul (tayp h)).add l
  rw [zero_mul, zero_add] at k
  refine k.congr' ?_
  have : ∀ᶠ q : E × ℝ in 𝓝 p ×ˢ 𝓝[≠] 0, q.2 ≠ 0 := tendsto_snd.eventually self_mem_nhdsWithin
  filter_upwards [this] with q hq
  field_simp; ring
/-- what the second order is, found with the rest held -/
lemma sec_eq (h : ContDiffAt ℝ 2 Φ (p, 0)) {c d : ℝ} {f : ℝ → ℝ} (hf : ContinuousAt f 0) (hc : f 0 = c) (e : ∀ᶠ r in 𝓝[≠] (0 : ℝ), Φ (p, r) = Φ (p, 0) + r * d + r ^ 2 * f r) : sec Φ p = c ∧ lin Φ p = d := by
  have c0 : Tendsto (fun r : ℝ => (p, r)) (𝓝[≠] 0) (𝓝 p ×ˢ 𝓝[≠] 0) := tendsto_const_nhds.prodMk tendsto_id
  have fl : Tendsto f (𝓝[≠] 0) (𝓝 c) := hc ▸ hf.tendsto.mono_left nhdsWithin_le_nhds
  have r0 : Tendsto (fun r : ℝ => r) (𝓝[≠] 0) (𝓝 0) := nhdsWithin_le_nhds
  have l : lin Φ p = d := by
    refine tendsto_nhds_unique ((tay1 h).comp c0) ?_
    have k : Tendsto (fun r => d + r * f r) (𝓝[≠] 0) (𝓝 (d + 0 * c)) := tendsto_const_nhds.add (r0.mul fl)
    rw [zero_mul, add_zero] at k
    refine k.congr' ?_
    filter_upwards [e, self_mem_nhdsWithin] with r hr (n : r ≠ 0)
    simp only [Function.comp_apply, hr]; field_simp; ring
  refine ⟨tendsto_nhds_unique ((tayp h).comp c0) (fl.congr' ?_), l⟩
  filter_upwards [e, self_mem_nhdsWithin] with r hr (n : r ≠ 0)
  simp only [Function.comp_apply, hr, l]; field_simp; ring
end taylor

/-! ### integrals over a bounded piece -/
section integral
variable {X ι : Type*} [TopologicalSpace X] {K : Set X} {F : Filter ι} {R : ι → X → ℝ} {R0 : X → ℝ}
lemma evenly (hK : IsCompact K) (c : ContinuousOn R0 K) (h : ∀ x ∈ K, Tendsto (fun q : ι × X => R q.1 q.2) (F ×ˢ 𝓝[K] x) (𝓝 (R0 x))) : TendstoUniformlyOn R R0 F K := by
  rw [← tendstoLocallyUniformlyOn_iff_tendstoUniformlyOn_of_compact hK, tendstoLocallyUniformlyOn_iff_forall_tendsto]
  intro x hx
  have a : Tendsto (fun q : ι × X => R0 q.2) (F ×ˢ 𝓝[K] x) (𝓝 (R0 x)) := (c x hx).tendsto.comp tendsto_snd
  have := (a.prodMk_nhds (h x hx))
  exact this.mono_right (nhds_prod_eq (x := R0 x) (y := R0 x) ▸ nhds_prod_eq (x := R0 x) (y := R0 x) ▸ nhds_le_uniformity (R0 x))
lemma sums_come [MeasurableSpace X] [OpensMeasurableSpace X] [T2Space X] {μ : Measure X} [IsFiniteMeasureOnCompacts μ] (hK : IsCompact K) (c : ContinuousOn R0 K) (h : ∀ x ∈ K, Tendsto (fun q : ι × X => R q.1 q.2) (F ×ˢ 𝓝[K] x) (𝓝 (R0 x))) (i : ∀ᶠ n in F, IntegrableOn (R n) K μ) :
    Tendsto (fun n => ∫ x in K, R n x ∂μ) F (𝓝 (∫ x in K, R0 x ∂μ)) := by
  have u := evenly hK c h
  have i0 := c.integrableOn_compact (μ := μ) hK
  rw [Metric.tendsto_nhds]
  intro ε hε
  have k0 : 0 < ε / (μ.real K + 1) := by positivity
  filter_upwards [Metric.tendstoUniformlyOn_iff.1 u _ k0, i] with n hn ii
  rw [Real.dist_eq, ← integral_sub ii i0]
  have b := norm_setIntegral_le_of_norm_le_const (μ := μ) (s := K) (f := fun x => R n x - R0 x) hK.measure_lt_top fun x hx => by
    have := (hn x hx).le; rw [dist_comm, Real.dist_eq] at this; exact this
  rw [Real.norm_eq_abs] at b
  refine b.trans_lt ?_
  rw [div_mul_eq_mul_div, div_lt_iff₀ (by positivity)]
  nlinarith [measureReal_nonneg (μ := μ) (s := K)]
end integral

/-! ### the push's energy -/
lemma W_two (c : Par) (h1 : c.D0 < 1) {s : ℝ} (hs : 0 < s) (hne : s ≠ c.edge) : ContDiffAt ℝ 2 c.W (LCC9.carry c s) := by
  have sc : ContinuousAt c.slope (LCC9.carry c s) := c.slope_cont.continuousAt
  have s0 : c.slope (LCC9.carry c s) = s := LCC9.slope_carry c hs
  have pos : ∀ᶠ p in 𝓝 (LCC9.carry c s), 0 < c.slope p ∧ c.slope p ≠ c.edge ∧ (c.edge < c.slope p ↔ c.edge < s) := by
    have a : ∀ᶠ x in 𝓝 s, 0 < x ∧ x ≠ c.edge ∧ (c.edge < x ↔ c.edge < s) := by
      rcases lt_or_gt_of_ne hne with l | l
      · filter_upwards [Iio_mem_nhds l, Ioi_mem_nhds hs] with x hx h0; exact ⟨h0, ne_of_lt hx, ⟨fun k => absurd k (not_lt.2 (le_of_lt hx)), fun k => absurd k (not_lt.2 l.le)⟩⟩
      · filter_upwards [Ioi_mem_nhds l, Ioi_mem_nhds hs] with x hx h0; exact ⟨h0, ne_of_gt hx, ⟨fun _ => l, fun _ => hx⟩⟩
    rw [← s0] at a; simp only [s0] at a; exact sc.eventually (by rw [s0]; exact a)
  let g : ℝ → ℝ := fun p => 4 * Real.pi * c.G / ((if c.edge < s then (c.a0 / (c.a0 + c.slope p)) ^ 2 else 0) + c.eps)
  have d : ∀ᶠ p in 𝓝 (LCC9.carry c s), HasDerivAt c.slope (g p) p := pos.mono fun p hp => by
    have k := LCC9.slope_deriv c h1 hp.1 hp.2.1
    have e : LCC9.carry c (c.slope p) = p := by
      have := (c.spec p).2.2 (div_pos hp.1 c.ha)
      rw [← LCC9.k_carry] at this; exact (mul_left_cancel₀ c.k_pos.ne' this).symm
    rw [e] at k; refine k.congr_deriv ?_; simp only [g, LCC9.stiff, hp.2.2]
  have gc : Continuous g := by
    have a0 := c.ha; have e0 := c.he
    have k : Continuous fun p => (if c.edge < s then (c.a0 / (c.a0 + c.slope p)) ^ 2 else 0) + c.eps := by
      split_ifs
      · exact ((continuous_const.div (continuous_const.add c.slope_cont) fun p => (add_pos_of_pos_of_nonneg a0 (c.slope_nonneg p)).ne').pow 2).add continuous_const
      · exact continuous_const
    refine continuous_const.div k fun p => ?_
    split_ifs <;> positivity
  have S : ContDiffAt ℝ 1 c.slope (LCC9.carry c s) := by
    rw [contDiffAt_one_iff]
    obtain ⟨u, hu, hd⟩ := Filter.eventually_iff_exists_mem.1 d
    exact ⟨fun p => ContinuousLinearMap.toSpanSingleton ℝ (g p), u, hu, ((ContinuousLinearMap.toSpanSingletonCLE (𝕜 := ℝ) (E := ℝ)).continuous.comp gc).continuousOn, fun p hp => (hd p hp).hasFDerivAt⟩
  rw [show (2 : WithTop ℕ∞) = ((1 : ℕ) : WithTop ℕ∞) + 1 by norm_num, contDiffAt_succ_iff_hasFDerivAt]
  refine ⟨fun p => ContinuousLinearMap.toSpanSingleton ℝ (c.slope p), ⟨univ, univ_mem, fun p _ => (c.W_deriv p).hasFDerivAt⟩, ?_⟩
  exact (ContinuousLinearMap.toSpanSingletonCLE (𝕜 := ℝ) (E := ℝ)).contDiff.contDiffAt.comp _ S
end LCC10
