import LCC25_CornersExample
import LCC25_RoundLaws

/-! LCC25, part 18: "whatever its formula", said exactly. The push points along the flux and its strength
is any rising function of the strength of the flux; the function may jump, as at the threshold on record.
This is the class of `VN5_no_shared_push.md`, without its word "smooth". -/
namespace LCC25
open Finset MeasureTheory Set Filter Topology
open scoped NNReal

/-- **A curve:** how strong the push is for each strength of the flux. It rises; it may jump. The strengths
of the flux run over `I`, from nil upwards, without a last one. -/
structure Curve (E : ℝ → ℝ) (I : Set ℝ) : Prop where
  range : I.OrdConnected
  nil : (0 : ℝ) ∈ I
  pos : ∀ q ∈ I, 0 ≤ q
  more : ∀ q ∈ I, ∃ b ∈ I, q < b
  rises : MonotoneOn E I

/-- **The push `h` belongs to the flux `p`:** it points along `p`, and its strength `e` is on the curve. At a
jump every strength in between is allowed; at flux nil every direction is. -/
def Along (E : ℝ → ℝ) (I : Set ℝ) (p h : V) : Prop :=
  ∃ e : ℝ, len h ≤ e ∧ dot h p = e * len p ∧ (∀ q ∈ I, q < len p → E q ≤ e) ∧ ∀ q ∈ I, len p < q → e ≤ E q

/-- its energy: the sum of the strengths up to the strength of the flux -/
noncomputable def curveEnergy (E : ℝ → ℝ) (v : V) : ℝ := ∫ q in (0 : ℝ)..len v, E q

theorem len_nonneg (v : V) : 0 ≤ len v := Real.sqrt_nonneg _

theorem dot_le_len (v w : V) : dot v w ≤ len v * len w := Real.sum_mul_le_sqrt_mul_sqrt univ v w

theorem continuous_len : Continuous len := by unfold len; fun_prop

namespace Curve
variable {E : ℝ → ℝ} {I : Set ℝ}

theorem integrable (h : Curve E I) {a b : ℝ} (ha : a ∈ I) (hb : b ∈ I) : IntervalIntegrable E volume a b :=
  (h.rises.mono (h.range.uIcc_subset ha hb)).intervalIntegrable

/-- the sum of the strengths grows at least as fast as the strength it starts with -/
theorem tangent (h : Curve E I) {p q e : ℝ} (hp : p ∈ I) (hq : q ∈ I) (lo : ∀ r ∈ I, r < p → E r ≤ e)
    (hi : ∀ r ∈ I, p < r → e ≤ E r) : (∫ r in (0 : ℝ)..p, E r) + e * (q - p) ≤ ∫ r in (0 : ℝ)..q, E r := by
  have e1 := intervalIntegral.integral_interval_sub_left (h.integrable h.nil hq) (h.integrable h.nil hp)
  suffices e * (q - p) ≤ ∫ r in p..q, E r by linarith
  rcases le_total p q with hpq | hpq
  · have e2 : e * (q - p) = ∫ _ in p..q, e := by rw [intervalIntegral.integral_const, smul_eq_mul]; ring
    rw [e2]
    exact intervalIntegral.integral_mono_on_of_le_Ioo hpq intervalIntegrable_const (h.integrable hp hq)
      fun r hr => hi r (h.range.out hp hq ⟨hr.1.le, hr.2.le⟩) hr.1
  · have e2 : e * (q - p) = -∫ _ in q..p, e := by rw [intervalIntegral.integral_const, smul_eq_mul]; ring
    rw [e2, intervalIntegral.integral_symm q p]
    exact neg_le_neg (intervalIntegral.integral_mono_on_of_le_Ioo hpq (h.integrable hq hp) intervalIntegrable_const
      fun r hr => lo r (h.range.out hq hp ⟨hr.1.le, hr.2.le⟩) hr.2)

/-- **The energy of a rising curve lies above its planes,** jumps or not. -/
theorem above_planes (h : Curve E I) {p w : V} (hp : len p ∈ I) (hw : Along E I p w) (v : V) (hv : len v ∈ I) :
    curveEnergy E p + ∑ k, w k * (v k - p k) ≤ curveEnergy E v := by
  obtain ⟨e, e1, e2, lo, hi⟩ := hw
  have t := h.tangent hp hv lo hi
  have c1 : dot w v ≤ e * len v := (dot_le_len w v).trans (mul_le_mul_of_nonneg_right e1 (len_nonneg v))
  have c2 : ∑ k, w k * (v k - p k) = dot w v - dot w p := by
    unfold dot; rw [← sum_sub_distrib]; exact sum_congr rfl fun k _ => by ring
  rw [c2, e2]
  unfold curveEnergy
  linarith

theorem continuousOn (h : Curve E I) : ContinuousOn (fun p => ∫ q in (0 : ℝ)..p, E q) I := by
  intro p hp
  obtain ⟨b, hb, hpb⟩ := h.more p hp
  have h0 := h.pos p hp
  have hb0 := h.pos b hb
  have c := intervalIntegral.continuousOn_primitive_interval' (h.integrable h.nil hb) left_mem_uIcc
  rw [uIcc_of_le hb0] at c
  refine (c p ⟨h0, hpb.le⟩).mono_of_mem_nhdsWithin ?_
  filter_upwards [self_mem_nhdsWithin, mem_nhdsWithin_of_mem_nhds (isOpen_Iio.mem_nhds hpb)] with q h1 h2
  exact ⟨h.pos q h1, le_of_lt h2⟩

theorem measurable_energy (h : Curve E I) {P : V → V} (hP : Measurable P) (hI : ∀ x, len (P x) ∈ I) :
    Measurable fun x => curveEnergy E (P x) := by
  classical
  have h1 : Measurable (I.piecewise (fun p => ∫ q in (0 : ℝ)..p, E q) fun _ => 0) :=
    h.continuousOn.measurable_piecewise continuousOn_const h.range.measurableSet
  have h2 : (fun x => curveEnergy E (P x))
      = fun x => I.piecewise (fun p => ∫ q in (0 : ℝ)..p, E q) (fun _ => 0) (len (P x)) := by
    funext x; rw [piecewise_eq_of_mem _ _ _ (hI x)]; rfl
  rw [h2]
  exact h1.comp (continuous_len.measurable.comp hP)

end Curve

/-- **The fields of a shared push with this curve,** around a satellite in the host's flux `P0` and push
`h0`. All that is asked: the push is the slope of a potential `y` and bounded, flux bounded, the law at
almost every place, Gauss's law in the tested form, an integrable charge `ρ`, and finite energy of the
satellite's own field. -/
structure CurveFields (E : ℝ → ℝ) (I : Set ℝ) (y : V → ℝ) (P : V → V) (ρ : V → ℝ) (P0 h0 : V) : Prop where
  potential : ∃ C : ℝ≥0, LipschitzWith C y
  flux_measurable : Measurable P
  flux_bounded : ∃ B, ∀ x, ‖P x‖ ≤ B
  values : ∀ x, len (P x) ∈ I
  value0 : len P0 ∈ I
  law : ∀ᵐ x, Along E I (P x) fun k => D k y x
  host : Along E I P0 h0
  source : ∀ f : V → ℝ, (∃ C : ℝ≥0, LipschitzWith C f) → HasCompactSupport f →
    ∫ x, ∑ j, P x j * D j f x = -∫ x, ρ x * f x
  charge : Integrable ρ
  own_energy : Integrable fun x => ‖fun k => D k y x - h0 k‖ * ‖P x - P0‖

theorem CurveFields.toCornerFields {E : ℝ → ℝ} {I : Set ℝ} {y : V → ℝ} {P : V → V} {ρ : V → ℝ} {P0 h0 : V}
    (hE : Curve E I) (h : CurveFields E I y P ρ P0 h0) :
    CornerFields (curveEnergy E) {v | len v ∈ I} y P ρ P0 h0 where
  potential := h.potential
  flux_measurable := h.flux_measurable
  energy_measurable := hE.measurable_energy h.flux_measurable h.values
  flux_bounded := h.flux_bounded
  values := h.values
  value0 := h.value0
  law := h.law.mono fun x hx v hv => hE.above_planes (h.values x) hx v hv
  host v hv := hE.above_planes h.value0 h.host v hv
  source := h.source
  charge := h.charge

/-- **T4, whatever the formula of the push.** For EVERY rising curve `E`, with or without jumps: if the host
is at rest, its pull `g0` and the push on all of the satellite's cold part add up to nothing. Stars `m`
and cold part `q` fall alike exactly if the cold part pulls the stars with `|g0| q/(m+q)` per unit of mass
along `-g0`; with a weaker pull they part; and if they fall alike, they fall with `g0 m/(m+q)` only. -/
theorem no_shared_push_any_curve (g0 : V) :
    ∀ (E : ℝ → ℝ) (I : Set ℝ), Curve E I →
    ∀ (y : V → ℝ) (P : V → V) (ρ : V → ℝ) (P0 h0 : V), CurveFields E I y P ρ P0 h0 →
      0 < ∫ x, ρ x → (∀ i, g0 i + h0 i = 0) →
      (∀ i, ∫ x, ρ x * (g0 i + D i y x) = 0) ∧
      ∀ (m : ℝ) (F : V), 0 < m →
        let q := ∫ x, ρ x
        let stars : V := fun i => (m * g0 i + F i) / m
        let cold : V := fun i => ((∫ x, ρ x * (g0 i + D i y x)) - F i) / q
        (stars = cold ↔ ∀ i, F i / m = -(g0 i * (q / (m + q)))) ∧
        (len F / m < len g0 * (q / (m + q)) → stars ≠ cold) ∧
        (stars = cold → ∀ i, stars i = g0 i * (m / (m + q))) ∧
        ∀ i, m * stars i + q * cold i = m * g0 i :=
  fun _ _ hE y P ρ P0 h0 h hq rest =>
    no_shared_push_finite_energy g0 _ _ y P ρ P0 h0 (h.toCornerFields hE) h.own_energy hq rest

/-- the curve of the law at rest on record, in units of `a0`, with its threshold `D0`: no push below it,
`D/(1-D)` above it -/
noncomputable def recordCurve (D0 q : ℝ) : ℝ := if q < D0 then 0 else q / (1 - q)

theorem curve_record {D0 : ℝ} : Curve (recordCurve D0) (Ico 0 1) where
  range := ordConnected_Ico
  nil := ⟨le_rfl, one_pos⟩
  pos _ hq := hq.1
  more q hq := ⟨(q + 1) / 2, ⟨by linarith [hq.1], by linarith [hq.2]⟩, by linarith [hq.2]⟩
  rises := by
    intro a ha b hb hab
    have a1 : 0 < 1 - a := by linarith [ha.2]
    have b1 : 0 < 1 - b := by linarith [hb.2]
    unfold recordCurve
    split_ifs with h1 h2 h2
    · exact le_rfl
    · exact div_nonneg hb.1 b1.le
    · exact absurd (lt_of_le_of_lt hab h2) h1
    · rw [div_le_div_iff₀ a1 b1]; nlinarith [ha.1, hb.1]

/-- at the threshold itself the push on record may have any strength from nil to `D0/(1-D0)` -/
theorem record_at_threshold {D0 t : ℝ} (h0 : 0 < D0) (h1 : D0 < 1) {p : V} (hp : len p = D0) (t0 : 0 ≤ t)
    (t1 : t ≤ 1 / (1 - D0)) : Along (recordCurve D0) (Ico 0 1) p (t • p) := by
  have e : dot (t • p) p = t * D0 ^ 2 := by
    rw [← hp, len_sq]; unfold dot; rw [mul_sum]
    exact sum_congr rfl fun k _ => by simp only [Pi.smul_apply, smul_eq_mul]; ring
  refine ⟨t * D0, ?_, ?_, fun q _ hq => ?_, fun q hq hq2 => ?_⟩
  · refine le_of_sq_le_sq ?_ (by positivity)
    rw [len_sq, ← hp, mul_pow, len_sq]
    unfold dot; rw [mul_sum]
    exact le_of_eq (sum_congr rfl fun k _ => by simp only [Pi.smul_apply, smul_eq_mul]; ring)
  · rw [e, hp]; ring
  · rw [hp] at hq
    unfold recordCurve; rw [ite_eq_left hq]; positivity
  · rw [hp] at hq2
    unfold recordCurve; rw [ite_eq_right (not_lt.2 hq2.le)]
    have a1 : 0 < 1 - D0 := by linarith
    have b1 : 0 < 1 - q := by linarith [hq.2]
    calc t * D0 ≤ 1 / (1 - D0) * D0 := by gcongr
      _ = D0 / (1 - D0) := by ring
      _ ≤ q / (1 - q) := by rw [div_le_div_iff₀ a1 b1]; nlinarith

/-- off flux nil the push of a curve is along the flux, with the strength on the curve -/
theorem along_self {E : ℝ → ℝ} {I : Set ℝ} (hE : Curve E I) {p : V} (hp : len p ∈ I) (h0 : p ≠ 0)
    (hpos : 0 ≤ E (len p)) : Along E I p ((E (len p) / len p) • p) := by
  have l0 := len_pos h0
  have c0 : 0 ≤ E (len p) / len p := by positivity
  have e1 : dot ((E (len p) / len p) • p) p = E (len p) / len p * len p ^ 2 := by
    rw [len_sq]; unfold dot; rw [mul_sum]
    exact sum_congr rfl fun k _ => by simp only [Pi.smul_apply, smul_eq_mul]; ring
  have e2 : len ((E (len p) / len p) • p) = E (len p) := by
    have h1 : len ((E (len p) / len p) • p) ^ 2 = E (len p) ^ 2 := by
      have h2 : dot ((E (len p) / len p) • p) ((E (len p) / len p) • p) = (E (len p) / len p) ^ 2 * len p ^ 2 := by
        rw [len_sq]; unfold dot; rw [mul_sum]
        exact sum_congr rfl fun k _ => by simp only [Pi.smul_apply, smul_eq_mul]; ring
      rw [len_sq, h2]; field_simp
    exact (pow_left_inj₀ (len_nonneg _) hpos two_ne_zero).1 h1
  refine ⟨E (len p), e2.le, by rw [e1]; field_simp, fun q hq hqp => hE.rises hq hp hqp.le,
    fun q hq hpq => hE.rises hp hq hpq.le⟩

/-- **The curve on record is covered, and not in an empty way.** For every host's flux `P0` above the
threshold and below 1 (in units of `a0`) there is a satellite with charge positive everywhere that meets
every line of `CurveFields` for the curve on record, threshold included; the host's push is
`P0/(1-|P0|)`. -/
theorem record_fields_not_empty {D0 : ℝ} (h0 : 0 < D0) {P0 : V} (h1 : D0 < len P0) (h2 : len P0 < 1) :
    ∃ (y : V → ℝ) (P : V → V) (ρ : V → ℝ),
      CurveFields (recordCurve D0) (Ico 0 1) y P ρ P0 ((1 / (1 - len P0)) • P0) ∧
        (∀ x, 0 < ρ x) ∧ 0 < ∫ x, ρ x := by
  set Ψ : V → ℝ := fun v => recordEnergy (len v) with hΨ
  set U : Set V := {v | D0 < len v ∧ len v < 1} with hU
  have oU : IsOpen U := (isOpen_lt continuous_const continuous_len).inter (isOpen_lt continuous_len continuous_const)
  have ne {v : V} (hv : v ∈ U) : v ≠ 0 := by
    rintro rfl
    have : len (0 : V) = 0 := by simp [len]
    linarith [hv.1]
  have law {v : V} (hv : v ∈ U) : ContDiffAt ℝ 3 Ψ v ∧
      (∃ m : ℝ, 0 < m ∧ ∀ u, m * ‖u‖ ^ 2 ≤ fderiv ℝ (fderiv ℝ Ψ) v u u) ∧ grad Ψ v = (1 / (1 - len v)) • v := by
    obtain ⟨f1, f2, f3⟩ := recordEnergy_facts hv.2
    have q0 : 0 < 1 - len v := by linarith [hv.2]
    have l0 := len_pos (ne hv)
    obtain ⟨c, s, g⟩ := stiff_of_law (Ψ := Ψ) (ne hv) (Eventually.of_forall fun _ => rfl) f1
      (by rw [f2]; positivity) (by rw [f3]; positivity)
    refine ⟨c, s, ?_⟩
    funext i
    have := g i
    rw [f2] at this
    unfold grad; rw [this, Pi.smul_apply, smul_eq_mul]; field_simp
  have on {v : V} (hv : v ∈ U) : Along (recordCurve D0) (Ico 0 1) v ((1 / (1 - len v)) • v) := by
    have l0 := len_pos (ne hv)
    have q0 : 0 < 1 - len v := by linarith [hv.2]
    have e : recordCurve D0 (len v) = len v / (1 - len v) := by
      unfold recordCurve; rw [ite_eq_right (not_lt.2 hv.1.le)]
    have h := along_self (curve_record (D0 := D0)) ⟨l0.le, hv.2⟩ (ne hv) (by rw [e]; positivity)
    rw [e] at h
    have e2 : len v / (1 - len v) / len v = 1 / (1 - len v) := by field_simp
    rwa [e2] at h
  have hP0 : P0 ∈ U := ⟨h1, h2⟩
  obtain ⟨c, ⟨m, hm, stiff⟩, g0⟩ := law hP0
  obtain ⟨y, P, ρ, w, K, S⟩ := satellite_for_every_energy c hm stiff (oU.mem_nhds hP0)
  have hK : 0 ≤ K := (sq_nonneg _).trans (S.w_far 0)
  have w2 (x : V) : w x ^ 2 ≤ 1 := pow_le_one₀ (S.w_range x).1.le (S.w_range x).2
  have Dy (x : V) (k : Fin 3) : D k y x = grad Ψ (P x) k := by
    unfold D; rw [(S.potential x).fderiv, dotL_apply, dot_single]
  have Dy' (x : V) : (fun k => D k y x) = (1 / (1 - len (P x))) • P x := by
    funext k; rw [Dy, (law (S.values x)).2.2]
  have bp (x : V) (j : Fin 3) : |P x j| ≤ ‖P0‖ + K := by
    have a1 : |P x j - P0 j| ≤ ‖P x - P0‖ := norm_le_pi_norm (P x - P0) j
    have a2 : |P0 j| ≤ ‖P0‖ := norm_le_pi_norm P0 j
    have a3 := abs_add_le (P x j - P0 j) (P0 j)
    rw [sub_add_cancel] at a3
    nlinarith [S.near_flux x, w2 x]
  have by' (x : V) (k : Fin 3) : |D k y x| ≤ ‖grad Ψ P0‖ + K := by
    rw [Dy]
    have a1 : |grad Ψ (P x) k - grad Ψ P0 k| ≤ ‖grad Ψ (P x) - grad Ψ P0‖ :=
      norm_le_pi_norm (grad Ψ (P x) - grad Ψ P0) k
    have a2 : |grad Ψ P0 k| ≤ ‖grad Ψ P0‖ := norm_le_pi_norm (grad Ψ P0) k
    have a3 := abs_add_le (grad Ψ (P x) k - grad Ψ P0 k) (grad Ψ P0 k)
    rw [sub_add_cancel] at a3
    nlinarith [S.near_push x, w2 x]
  have cP : Continuous P := S.flux.continuous
  have lP (j : Fin 3) : LipschitzWith (3 * ⟨K, hK⟩) fun x => P x j :=
    lipschitz_of_slopes (fun x => differentiableAt_pi.1 (S.flux x) j) fun x k => S.slopes x j k
  refine ⟨y, P, ρ, ?_, S.positive, integral_pos_of_pos S.charge S.positive⟩
  exact
    { potential := ⟨_, lipschitz_of_slopes (B := ⟨‖grad Ψ P0‖ + K, by positivity⟩)
        (fun x => (S.potential x).differentiableAt) by'⟩
      flux_measurable := cP.measurable
      flux_bounded := ⟨‖P0‖ + K, fun x => (pi_norm_le_iff_of_nonneg (by positivity)).2 fun j => bp x j⟩
      values := fun x => ⟨len_nonneg _, (S.values x).2⟩
      value0 := ⟨len_nonneg _, h2⟩
      law := ae_of_all _ fun x => by rw [Dy']; exact on (S.values x)
      host := on hP0
      source := fun f ⟨E, hf⟩ hs => tested_source lP bp S.source hf hs
      charge := S.charge
      own_energy := by
        refine (S.w_four.const_mul (K * K)).mono' ?_ (ae_of_all _ fun x => ?_)
        · exact ((measurable_pi_lambda _ fun k => (measurable_D k y).sub_const _).norm.mul
            (cP.measurable.sub_const _).norm).aestronglyMeasurable
        · rw [Real.norm_of_nonneg (by positivity)]
          have e : (fun k => D k y x - ((1 / (1 - len P0)) • P0) k) = grad Ψ (P x) - grad Ψ P0 := by
            funext k; rw [Dy, ← g0]; rfl
          rw [e]
          have a1 := S.near_push x
          have a2 := S.near_flux x
          calc _ ≤ K * w x ^ 2 * (K * w x ^ 2) := mul_le_mul a1 a2 (norm_nonneg _) (by positivity)
            _ = K * K * w x ^ 4 := by ring }

/-- **So for the law on record:** for every host's flux above the threshold there are a pull of the host and
a satellite that meet all hypotheses of `no_shared_push_any_curve`. -/
theorem no_shared_push_on_record_not_empty {D0 : ℝ} (h0 : 0 < D0) {P0 : V} (h1 : D0 < len P0) (h2 : len P0 < 1) :
    ∃ (g0 : V) (y : V → ℝ) (P : V → V) (ρ : V → ℝ) (H0 : V), Curve (recordCurve D0) (Ico 0 1) ∧
      CurveFields (recordCurve D0) (Ico 0 1) y P ρ P0 H0 ∧ (0 < ∫ x, ρ x) ∧ (∀ i, g0 i + H0 i = 0) ∧
        len g0 = len P0 / (1 - len P0) := by
  obtain ⟨y, P, ρ, h, _, hq⟩ := record_fields_not_empty h0 h1 h2
  refine ⟨-((1 / (1 - len P0)) • P0), y, P, ρ, _, curve_record, h, hq, fun i => by simp, ?_⟩
  have q0 : 0 < 1 - len P0 := by linarith
  have e : len (-((1 / (1 - len P0)) • P0)) ^ 2 = (len P0 / (1 - len P0)) ^ 2 := by
    rw [len_sq, div_pow, len_sq]
    unfold dot; rw [sum_div]
    exact sum_congr rfl fun k _ => by simp only [Pi.neg_apply, Pi.smul_apply, smul_eq_mul]; field_simp
  exact (pow_left_inj₀ (len_nonneg _) (div_nonneg (len_nonneg _) q0.le) two_ne_zero).1 e

/-- **VN5's last step, for the curve on record with its threshold.** If the host's pull is at least
`D0/(1-D0)`, as inside its edge, and the satellite's cold part pulls its stars with at most `D0`, as a
body that rests on the threshold does, then stars and cold part part as soon as cold over stars exceeds
`(1-D0)/D0`. -/
theorem record_on_the_threshold {D0 : ℝ} (h0 : 0 < D0) (h1 : D0 < 1) {g0 : V} {y : V → ℝ} {P : V → V}
    {ρ : V → ℝ} {P0 H0 : V} (h : CurveFields (recordCurve D0) (Ico 0 1) y P ρ P0 H0) (hq : 0 < ∫ x, ρ x)
    (rest : ∀ i, g0 i + H0 i = 0) {m : ℝ} (hm : 0 < m) (host : D0 / (1 - D0) ≤ len g0) {F : V}
    (own : len F / m ≤ D0) (cold : (1 - D0) * m < D0 * ∫ x, ρ x) :
    (fun i => (m * g0 i + F i) / m) ≠ fun i => ((∫ x, ρ x * (g0 i + D i y x)) - F i) / ∫ x, ρ x :=
  ((no_shared_push_any_curve g0 _ _ curve_record y P ρ P0 H0 h hq rest).2 m F hm).2.1
    (own.trans_lt (threshold_limit h0 h1 hm hq host cold))

end LCC25
#print axioms LCC25.Curve.above_planes
#print axioms LCC25.Curve.measurable_energy
#print axioms LCC25.CurveFields.toCornerFields
#print axioms LCC25.no_shared_push_any_curve
#print axioms LCC25.curve_record
#print axioms LCC25.record_at_threshold
#print axioms LCC25.along_self
#print axioms LCC25.record_fields_not_empty
#print axioms LCC25.no_shared_push_on_record_not_empty
#print axioms LCC25.record_on_the_threshold
