import LCC7_Near
/-! Changes that vanish outside a bounded piece: what sums to nothing, what has to be even, and rates under the sum. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC7

section
variable {J : Set ℝ}

/-! ### outside the piece -/

lemma at_out {f : ℝ → ℝ → ℝ} {p : ℝ × ℝ} (h : p ∉ tsupport (Function.uncurry f)) : f p.1 p.2 = 0 := image_eq_zero_of_notMem_tsupport (f := Function.uncurry f) h

lemma out_dt {f : ℝ → ℝ → ℝ} {K : Set (ℝ × ℝ)} (hK : IsClosed K) (h : ∀ p, p ∉ K → f p.1 p.2 = 0) : ∀ p, p ∉ K → dt f p.1 p.2 = 0 := fun p hp => by
  rw [near_dt (g := fun _ _ => 0) hK.isOpen_compl (fun q hq => h q hq) p hp]; simp [dt]

lemma out_dz {f : ℝ → ℝ → ℝ} {K : Set (ℝ × ℝ)} (hK : IsClosed K) (h : ∀ p, p ∉ K → f p.1 p.2 = 0) : ∀ p, p ∉ K → dz f p.1 p.2 = 0 := fun p hp => by
  rw [near_dz (g := fun _ _ => 0) hK.isOpen_compl (fun q hq => h q hq) p hp]; simp [dz]

/-- zero outside a closed piece of an open set, smooth on the open set: smooth everywhere -/
lemma glue {K U : Set (ℝ × ℝ)} (hK : IsClosed K) (hU : IsOpen U) (sub : K ⊆ U) {g : ℝ × ℝ → ℝ} {n : WithTop ℕ∞} (h0 : ∀ p, p ∉ K → g p = 0) (h : ContDiffOn ℝ n g U) : ContDiff ℝ n g :=
  contDiff_iff_contDiffAt.2 fun p => by
    by_cases hp : p ∈ U
    · exact h.contDiffAt (hU.mem_nhds hp)
    · have k : Kᶜ ∈ 𝓝 p := hK.isOpen_compl.mem_nhds fun k => hp (sub k)
      have e : g =ᶠ[𝓝 p] fun _ => 0 := by filter_upwards [k] with q hq using h0 q hq
      exact contDiffAt_const.congr_of_eventuallyEq e

lemma whole {K U : Set (ℝ × ℝ)} (hK : IsCompact K) (hU : IsOpen U) (sub : K ⊆ U) {g : ℝ × ℝ → ℝ} (h0 : ∀ p, p ∉ K → g p = 0) (h : ContinuousOn g U) :
    Continuous g ∧ HasCompactSupport g ∧ Integrable g := by
  have c : Continuous g := contDiff_zero.1 (glue hK.isClosed hU sub h0 (contDiffOn_zero.2 h))
  have s : HasCompactSupport g := HasCompactSupport.intro hK h0
  exact ⟨c, s, c.integrable_of_hasCompactSupport s⟩

lemma whole_int {K U : Set (ℝ × ℝ)} (hK : IsCompact K) (hU : IsOpen U) (sub : K ⊆ U) {g : ℝ × ℝ → ℝ} (h0 : ∀ p, p ∉ K → g p = 0) (h : ContinuousOn g U) : Integrable g :=
  (whole hK hU sub h0 h).2.2

/-! ### what sums to nothing -/

lemma flat_z {m d : ℝ → ℝ → ℝ} (cd : Continuous (Function.uncurry d)) (hd : HasCompactSupport (Function.uncurry d)) (hm : ∀ t, HasCompactSupport (m t)) (h : ∀ t z, HasDerivAt (m t) (d t z) z) :
    ∫ p : ℝ × ℝ, d p.1 p.2 = 0 := by
  have i : Integrable (Function.uncurry d) (volume.prod volume) := cd.integrable_of_hasCompactSupport hd
  have e : ∫ p : ℝ × ℝ, d p.1 p.2 = ∫ t, ∫ z, d t z := integral_prod (μ := volume) (ν := volume) (Function.uncurry d) i
  rw [e]
  refine integral_eq_zero_of_ae (ae_of_all _ fun t => ?_)
  have cm : Continuous (m t) := continuous_iff_continuousAt.2 fun z => (h t z).continuousAt
  have ct : Continuous (d t) := cd.comp (f := fun z => (t, z)) (by fun_prop)
  have e' : deriv (m t) = d t := funext fun z => (h t z).deriv
  exact integral_eq_zero_of_hasDerivAt_of_integrable (h t) (ct.integrable_of_hasCompactSupport (e' ▸ (hm t).deriv)) (cm.integrable_of_hasCompactSupport (hm t))

lemma slice_supp {u : ℝ → ℝ → ℝ} {K : Set (ℝ × ℝ)} (hK : IsCompact K) (h : ∀ p, p ∉ K → u p.1 p.2 = 0) (t : ℝ) : HasCompactSupport (u t) :=
  HasCompactSupport.intro (hK.image continuous_snd) fun z hz => h (t, z) fun k => hz ⟨(t, z), k, rfl⟩

lemma on_all {f : ℝ × ℝ → ℝ} (h : ContinuousOn f (univ ×ˢ univ)) : Continuous f := by rwa [univ_prod_univ, continuousOn_univ] at h

lemma dz_cont {u : ℝ → ℝ → ℝ} (hu : ContDiff ℝ 1 (Function.uncurry u)) : Continuous (Function.uncurry (dz u)) := on_all (dz_cd isOpen_univ hu.contDiffOn (m := 0) (by simp)).continuousOn
lemma dt_cont {u : ℝ → ℝ → ℝ} (hu : ContDiff ℝ 1 (Function.uncurry u)) : Continuous (Function.uncurry (dt u)) := on_all (dt_cd isOpen_univ hu.contDiffOn (m := 0) (by simp)).continuousOn

lemma total_z {u : ℝ → ℝ → ℝ} {K : Set (ℝ × ℝ)} (hu : ContDiff ℝ 1 (Function.uncurry u)) (hK : IsCompact K) (h : ∀ p, p ∉ K → u p.1 p.2 = 0) : ∫ p : ℝ × ℝ, dz u p.1 p.2 = 0 :=
  flat_z (m := u) (dz_cont hu) (HasCompactSupport.intro hK (out_dz hK.isClosed h)) (slice_supp hK h) fun _ _ => has_dz' (hu.contDiffAt.differentiableAt (by simp))

lemma total_t {u : ℝ → ℝ → ℝ} {K : Set (ℝ × ℝ)} (hu : ContDiff ℝ 1 (Function.uncurry u)) (hK : IsCompact K) (h : ∀ p, p ∉ K → u p.1 p.2 = 0) : ∫ p : ℝ × ℝ, dt u p.1 p.2 = 0 := by
  have hu' : ContDiff ℝ 1 (Function.uncurry fun z t => u t z) := hu.comp (contDiff_snd.prodMk contDiff_fst)
  have T := total_z (u := fun z t => u t z) hu' (hK.image continuous_swap) fun p hp => h (p.2, p.1) fun k => hp ⟨(p.2, p.1), k, rfl⟩
  exact (integral_prod_swap (μ := volume) (ν := volume) (fun q : ℝ × ℝ => dz (fun z t => u t z) q.1 q.2)).trans T

/-! ### rates under the sum -/

/-- a rest of second order does not enter the rate -/
lemma first {f : ℝ → ℝ} {a q : ℝ × ℝ → ℝ} {R : ℝ → ℝ × ℝ → ℝ} (ia : Integrable a) (iq : Integrable q) (iR : ∀ r, Integrable (R r)) (e : ∀ r, f r = ∫ p, R r p)
    (h : ∀ r p, |R r p - r * a p| ≤ q p * r ^ 2) : HasDerivAt f (∫ p, a p) 0 := by
  refine LCC1.start (B := ∫ p, q p) fun r => ?_
  rw [e, ← integral_const_mul, ← integral_sub (iR r) (ia.const_mul r), ← integral_mul_const]
  exact (abs_integral_le_integral_abs).trans (integral_mono ((iR r).sub (ia.const_mul r)).abs (iq.mul_const _) (h r))

lemma under {G G' : ℝ → ℝ × ℝ → ℝ} {C : Set (ℝ × ℝ)} {r : ℝ} (r0 : 0 < r) (hC : IsCompact C)
    (cG : ContinuousOn (Function.uncurry G) (Metric.closedBall 0 r ×ˢ C)) (cG' : ContinuousOn (Function.uncurry G') (Metric.closedBall 0 r ×ˢ C))
    (z : ∀ h ∈ Metric.closedBall (0 : ℝ) r, ∀ p, p ∉ C → G h p = 0 ∧ G' h p = 0) (d : ∀ h ∈ Metric.closedBall (0 : ℝ) r, ∀ p ∈ C, HasDerivAt (fun h => G h p) (G' h p) h) :
    HasDerivAt (fun h => ∫ p, G h p) (∫ p, G' 0 p) 0 := by
  obtain ⟨M, hM⟩ := ((isCompact_closedBall (0 : ℝ) r).prod hC).exists_bound_of_continuousOn cG'
  have slice : ∀ {H : ℝ → ℝ × ℝ → ℝ}, ContinuousOn (Function.uncurry H) (Metric.closedBall 0 r ×ˢ C) → (∀ h ∈ Metric.closedBall (0 : ℝ) r, ∀ p, p ∉ C → H h p = 0) → ∀ h ∈ Metric.closedBall (0 : ℝ) r, Integrable (H h) := fun {H} cH zH h hh => by
    have c1 : ContinuousOn (H h) C := cH.comp (f := fun p => (h, p)) (by fun_prop) fun p hp => ⟨hh, hp⟩
    rw [← indicator_eq_self.2 (fun p hp => by by_contra k; exact hp (zH h hh p k) : Function.support (H h) ⊆ C)]
    exact (integrable_indicator_iff hC.measurableSet).2 (c1.integrableOn_compact hC)
  have m0 : (0 : ℝ) ∈ Metric.closedBall (0 : ℝ) r := Metric.mem_closedBall_self r0.le
  refine (hasDerivAt_integral_of_dominated_loc_of_deriv_le (s := Metric.ball 0 r) (bound := C.indicator fun _ => M) (Metric.ball_mem_nhds 0 r0) ?_ (slice cG (fun h hh p hp => (z h hh p hp).1) 0 m0)
    (slice cG' (fun h hh p hp => (z h hh p hp).2) 0 m0).aestronglyMeasurable (ae_of_all _ fun p h hh => ?_) ((integrable_indicator_iff hC.measurableSet).2 (integrableOn_const hC.measure_lt_top.ne)) (ae_of_all _ fun p h hh => ?_)).2
  · filter_upwards [Metric.closedBall_mem_nhds (0 : ℝ) r0] with h hh using (slice cG (fun h hh p hp => (z h hh p hp).1) h hh).aestronglyMeasurable
  · have hh := Metric.ball_subset_closedBall hh
    by_cases hp : p ∈ C
    · rw [indicator_of_mem hp]; exact hM (h, p) ⟨hh, hp⟩
    · rw [indicator_of_notMem hp, (z h hh p hp).2, norm_zero]
  · by_cases hp : p ∈ C
    · exact d h (Metric.ball_subset_closedBall hh) p hp
    · rw [(z h (Metric.ball_subset_closedBall hh) p hp).2]
      refine (hasDerivAt_const h (0 : ℝ)).congr_of_eventuallyEq ?_
      filter_upwards [Metric.isOpen_ball.mem_nhds hh] with u hu using (z u (Metric.ball_subset_closedBall hu) p hp).1

/-! ### what has to be nothing, and what has to be even -/

lemma bump {U : Set ℝ} {x : ℝ} (h : U ∈ 𝓝 x) : ∃ f : ℝ → ℝ, tsupport f ⊆ U ∧ HasCompactSupport f ∧ ContDiff ℝ 2 f ∧ (∀ y, 0 ≤ f y) ∧ f x = 1 := by
  obtain ⟨f, a, b, c, d, e⟩ := exists_contDiff_tsupport_subset (n := 2) h
  exact ⟨f, a, b, by exact_mod_cast c, fun y => (d ⟨y, rfl⟩).1, e⟩

lemma prod_out {al be : ℝ → ℝ} : ∀ p : ℝ × ℝ, p ∉ tsupport al ×ˢ tsupport be → al p.1 * be p.2 = 0 := fun p hp => by
  by_cases h : p.1 ∈ tsupport al
  · rw [image_eq_zero_of_notMem_tsupport fun k => hp ⟨h, k⟩, mul_zero]
  · rw [image_eq_zero_of_notMem_tsupport h, zero_mul]

lemma test_of {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : ℝ → ℝ → E} {K : Set (ℝ × ℝ)} (hK : IsCompact K) (sub : ∀ p ∈ K, p.1 ∈ J) (cf : ContDiff ℝ 2 (Function.uncurry f))
    (h : ∀ p, p ∉ K → f p.1 p.2 = 0) : Test J f := by
  refine ⟨cf, HasCompactSupport.intro hK h, fun p hp => sub p ?_⟩
  exact closure_minimal (fun q hq => by by_contra k; exact hq (h q k)) hK.isClosed hp

lemma zero_of_prod {h : ℝ × ℝ → ℝ} (hJ : IsOpen J) (ch : ContinuousOn h (J ×ˢ univ))
    (H : ∀ al be : ℝ → ℝ, ContDiff ℝ 2 al → HasCompactSupport al → tsupport al ⊆ J → ContDiff ℝ 2 be → HasCompactSupport be → (∀ t, 0 ≤ al t) → (∀ z, 0 ≤ be z) → ∫ p : ℝ × ℝ, al p.1 * be p.2 * h p = 0) :
    ∀ t ∈ J, ∀ z, h (t, z) = 0 := by
  have pos : ∀ g : ℝ × ℝ → ℝ, ContinuousOn g (J ×ˢ univ) →
      (∀ al be : ℝ → ℝ, ContDiff ℝ 2 al → HasCompactSupport al → tsupport al ⊆ J → ContDiff ℝ 2 be → HasCompactSupport be → (∀ t, 0 ≤ al t) → (∀ z, 0 ≤ be z) → ∫ p : ℝ × ℝ, al p.1 * be p.2 * g p = 0) →
      ∀ t ∈ J, ∀ z, g (t, z) ≤ 0 := fun g cg Hg t ht z => by
    by_contra k
    have k := not_le.1 k
    have O := strip_open hJ
    have mem : (t, z) ∈ J ×ˢ (univ : Set ℝ) := ⟨ht, mem_univ z⟩
    have near : {p | 0 < g p} ∩ J ×ˢ univ ∈ 𝓝 (t, z) := inter_mem ((cg.continuousAt (O.mem_nhds mem)).eventually_const_lt k) (O.mem_nhds mem)
    obtain ⟨U, hU, V, hV, sub⟩ := mem_nhds_prod_iff.1 near
    obtain ⟨al, a1, a2, a3, a4, a5⟩ := bump hU
    obtain ⟨be, b1, b2, b3, b4, b5⟩ := bump hV
    have s' : tsupport al ×ˢ tsupport be ⊆ {p | 0 < g p} ∩ J ×ˢ univ := (prod_mono a1 b1).trans sub
    have aJ : tsupport al ⊆ J := fun u hu => (sub ⟨a1 hu, mem_of_mem_nhds hV⟩ : (u, z) ∈ _).2.1
    have out : ∀ p : ℝ × ℝ, p ∉ tsupport al ×ˢ tsupport be → al p.1 * be p.2 * g p = 0 := fun p hp => by rw [prod_out p hp, zero_mul]
    obtain ⟨c1, c2, -⟩ := whole (a2.isCompact.prod b2.isCompact) O (fun p hp => (s' hp).2) out (((a3.continuous.comp continuous_fst).mul (b3.continuous.comp continuous_snd)).continuousOn.mul cg)
    have := c1.integral_pos_of_hasCompactSupport_nonneg_nonzero (μ := volume) (x := (t, z)) c2 (fun p => by
      by_cases hp : p ∈ tsupport al ×ˢ tsupport be
      · exact mul_nonneg (mul_nonneg (a4 _) (b4 _)) (s' hp).1.le
      · exact (out p hp).ge) (by simp only [a5, b5, one_mul]; exact k.ne')
    rw [Hg al be a3 a2 aJ b3 b2 a4 b4] at this
    exact lt_irrefl _ this
  intro t ht z
  refine le_antisymm (pos h ch H t ht z) ?_
  have := pos (fun p => -h p) ch.neg (fun al be a1 a2 a3 b1 b2 a4 b4 => by simp only [mul_neg, integral_neg, H al be a1 a2 a3 b1 b2 a4 b4, neg_zero]) t ht z
  simpa using this

/-- what is not seen by any change's slope is even -/
lemma dubois {h : ℝ → ℝ → ℝ} (hJ : IsOpen J) (ch : ContinuousOn (Function.uncurry h) (J ×ˢ univ))
    (H : ∀ f : ℝ → ℝ → ℝ, Test J f → (∀ t z, 0 ≤ f t z) → ∫ p : ℝ × ℝ, dz f p.1 p.2 * h p.1 p.2 = 0) : ∀ t ∈ J, ∀ z z', h t z = h t z' := by
  have key : ∀ d : ℝ, 0 ≤ d → ∀ t ∈ J, ∀ z, h t z - h t (z + d) = 0 := fun d d0 => by
    have cs : ContinuousOn (fun p : ℝ × ℝ => h p.1 (p.2 + d)) (J ×ˢ univ) := ch.comp (f := fun p : ℝ × ℝ => (p.1, p.2 + d)) (by fun_prop) fun p hp => ⟨hp.1, mem_univ _⟩
    refine zero_of_prod (h := fun p : ℝ × ℝ => h p.1 p.2 - h p.1 (p.2 + d)) hJ (ch.sub cs) fun al be a1 a2 a3 b1 b2 a4 b4 => ?_
    have O := strip_open hJ
    set G : ℝ → ℝ := fun z => ∫ x in (0 : ℝ)..z, be x with hG
    have dG : ∀ z, HasDerivAt G (be z) z := fun z => (b1.continuous.integral_hasStrictDerivAt 0 z).hasDerivAt
    have cG : ContDiff ℝ 2 G := by
      have : ContDiff ℝ (1 + 1) G := contDiff_succ_iff_deriv.2 ⟨fun z => (dG z).differentiableAt, by simp, by rw [show deriv G = be from funext fun z => (dG z).deriv]; exact b1.of_le (by norm_num)⟩
      exact this.of_le one_add_one_eq_two.ge
    set B : ℝ → ℝ := fun z => G z - G (z - d) with hB
    have dB : ∀ z, HasDerivAt B (be z - be (z - d)) z := fun z => (dG z).sub ((dG (z - d)).comp_sub_const z d)
    have cB : ContDiff ℝ 2 B := cG.sub (cG.comp (contDiff_id.sub contDiff_const))
    have eB : ∀ z, B z = ∫ x in (z - d)..z, be x := fun z => intervalIntegral.integral_interval_sub_left (b1.continuous.intervalIntegrable _ _) (b1.continuous.intervalIntegrable _ _)
    have B0 : ∀ z, 0 ≤ B z := fun z => by rw [eB]; exact intervalIntegral.integral_nonneg (by linarith) fun x _ => b4 x
    obtain ⟨M, hM⟩ := b2.isCompact.isBounded.subset_closedBall 0
    have outB : ∀ z, z ∉ Metric.closedBall (0 : ℝ) (M + d) → B z = 0 := fun z hz => by
      rw [eB]
      have : ∀ x ∈ uIcc (z - d) z, be x = 0 := fun x hx => image_eq_zero_of_notMem_tsupport fun k => hz (by
        rw [uIcc_of_le (by linarith)] at hx
        have := hM k
        rw [Metric.mem_closedBall, Real.dist_eq, sub_zero, abs_le] at this ⊢
        constructor <;> linarith [hx.1, hx.2])
      rw [intervalIntegral.integral_congr (g := fun _ => 0) this]; simp
    have tf : Test J fun t z => al t * B z := by
      refine test_of (K := tsupport al ×ˢ Metric.closedBall 0 (M + d)) (a2.isCompact.prod (isCompact_closedBall _ _)) (fun p hp => a3 hp.1) ((a1.comp contDiff_fst).mul (cB.comp contDiff_snd)) fun p hp => ?_
      by_cases h : p.1 ∈ tsupport al
      · rw [outB _ fun k => hp ⟨h, k⟩, mul_zero]
      · rw [image_eq_zero_of_notMem_tsupport h, zero_mul]
    have Z := H _ tf fun t z => mul_nonneg (a4 t) (B0 z)
    have e1 : ∀ p : ℝ × ℝ, dz (fun t z => al t * B z) p.1 p.2 * h p.1 p.2 = al p.1 * be p.2 * h p.1 p.2 - al p.1 * be (p.2 - d) * h p.1 p.2 := fun p => by
      rw [show dz (fun t z => al t * B z) p.1 p.2 = al p.1 * (be p.2 - be (p.2 - d)) from ((dB p.2).const_mul _).deriv]; ring
    have cab : ContinuousOn (fun p : ℝ × ℝ => al p.1 * be p.2) (J ×ˢ univ) := ((a1.continuous.comp continuous_fst).mul (b1.continuous.comp continuous_snd)).continuousOn
    have sub : tsupport al ×ˢ tsupport be ⊆ J ×ˢ univ := prod_mono a3 (subset_univ _)
    have i1 : Integrable fun p : ℝ × ℝ => al p.1 * be p.2 * h p.1 p.2 := (whole_int (a2.isCompact.prod b2.isCompact) O sub (fun p hp => by rw [prod_out p hp, zero_mul]) (cab.mul ch))
    have i3 : Integrable fun p : ℝ × ℝ => al p.1 * be p.2 * h p.1 (p.2 + d) := (whole_int (a2.isCompact.prod b2.isCompact) O sub (fun p hp => by rw [prod_out p hp, zero_mul]) (cab.mul cs))
    have i2 : Integrable fun p : ℝ × ℝ => al p.1 * be (p.2 - d) * h p.1 p.2 := by
      have := i3.comp_sub_right ((0 : ℝ), d)
      simpa using this
    have sh : ∫ p : ℝ × ℝ, al p.1 * be (p.2 - d) * h p.1 p.2 = ∫ p : ℝ × ℝ, al p.1 * be p.2 * h p.1 (p.2 + d) := by
      rw [← integral_add_right_eq_self (fun p : ℝ × ℝ => al p.1 * be (p.2 - d) * h p.1 p.2) ((0 : ℝ), d)]; simp
    simp only [e1] at Z
    rw [integral_sub i1 i2, sh, ← integral_sub i1 i3] at Z
    rw [← Z]
    exact integral_congr_ae (ae_of_all _ fun p => by ring)
  intro t ht z z'
  rcases le_total z z' with k | k
  · have := key (z' - z) (sub_nonneg.2 k) t ht z
    rw [add_sub_cancel] at this; exact sub_eq_zero.1 this
  · have := key (z - z') (sub_nonneg.2 k) t ht z'
    rw [add_sub_cancel] at this; exact (sub_eq_zero.1 this).symm

/-- and what is even is not seen -/
lemma even_unseen {f h : ℝ → ℝ → ℝ} (hJ : IsOpen J) (hf : Test J f) (ch : ContinuousOn (Function.uncurry h) (J ×ˢ univ)) (e : ∀ t ∈ J, ∀ z z', h t z = h t z') :
    ∫ p : ℝ × ℝ, dz f p.1 p.2 * h p.1 p.2 = 0 := by
  have hK : IsCompact (tsupport (Function.uncurry f)) := hf.2.1
  have o := out_dz (f := f) hK.isClosed fun p hp => at_out hp
  have C1 : ContDiff ℝ 1 (Function.uncurry f) := hf.1.of_le (by norm_num)
  obtain ⟨c1, c2, -⟩ := whole hK (strip_open hJ) (fun p hp => ⟨hf.2.2 p hp, mem_univ _⟩) (g := fun p : ℝ × ℝ => dz f p.1 p.2 * h p.1 p.2) (fun p hp => by rw [o p hp, zero_mul]) ((dz_cont C1).continuousOn.mul ch)
  refine flat_z (m := fun t z => f t z * h t 0) (d := fun t z => dz f t z * h t z) c1 c2 (fun t => (slice_supp hK (fun p hp => at_out hp) t).mul_right) fun t z => ?_
  have d := (has_dz' (C1.contDiffAt.differentiableAt (by simp) : DifferentiableAt ℝ (Function.uncurry f) (t, z))).mul_const (h t 0)
  by_cases ht : t ∈ J
  · rw [e t ht z 0]; exact d
  · have : dz f t z = 0 := o (t, z) fun k => ht (hf.2.2 _ k)
    rw [this, zero_mul] at d ⊢; exact d

/-- a smooth change that is 1 on a bounded piece -/
lemma plateau (hJ : IsOpen J) {K : Set (ℝ × ℝ)} (hK : IsCompact K) (sub : ∀ p ∈ K, p.1 ∈ J) : ∃ x : ℝ → ℝ → ℝ, Test J x ∧ ∀ p ∈ K, x p.1 p.2 = 1 := by
  obtain ⟨C, hC, k1, k2⟩ := exists_compact_between hK (strip_open hJ) fun p hp => ⟨sub p hp, mem_univ _⟩
  obtain ⟨g, g1, -, g3, g4⟩ := exists_contMDiff_zero_iff_one_iff_of_isClosed (modelWithCornersSelf ℝ (ℝ × ℝ)) (n := 2) (s := (interior C)ᶜ) (t := K) isOpen_interior.isClosed_compl hK.isClosed (disjoint_compl_left_iff_subset.2 k1)
  refine ⟨fun t z => g (t, z), test_of hC (fun p hp => (k2 hp).1) (contMDiff_iff_contDiff.1 g1) fun p hp => (g3 p).1 fun k => hp (interior_subset k), fun p hp => (g4 p).1 hp⟩

end
end LCC7
