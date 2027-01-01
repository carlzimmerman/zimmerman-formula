import LCC25_AnyCurve
import LCC25_Kinks

/-! LCC25, part 21: curves that do not jump need not rise. The push of every continuous curve that starts
at nil has an energy with one continuous slope, so part 20 applies; a push with a wall in it is one of
them. -/
namespace LCC25
open Finset MeasureTheory Set Filter Topology
open scoped NNReal

theorem len_le (v : V) : len v ≤ 2 * ‖v‖ := by
  refine le_of_sq_le_sq ?_ (by positivity)
  rw [len_sq]
  have h := abs_dot_le v v
  have h1 := le_abs_self (dot v v)
  nlinarith [sq_nonneg ‖v‖]

theorem norm_le_len (v : V) : ‖v‖ ≤ len v := by
  refine le_of_sq_le_sq ?_ (len_nonneg v)
  rw [len_sq]
  exact (norm_sq_le_sumsq v).trans (le_of_eq (sum_congr rfl fun k _ => by ring))

theorem len_zero : len (0 : V) = 0 := by simp [len]

theorem norm_dotL_le (v : V) : ‖dotL v‖ ≤ 3 * ‖v‖ := by
  refine (dotL v).opNorm_le_bound (by positivity) fun w => ?_
  rw [dotL_apply, Real.norm_eq_abs, mul_assoc]; exact abs_dot_le v w

/-- the push of the curve `E` at the flux `v`, as a linear map: strength `E(|v|)`, along `v`; nil at nil -/
noncomputable def curveSlope (E : ℝ → ℝ) (v : V) : V →L[ℝ] ℝ := (E (len v) / len v) • dotL v

theorem hasFDerivAt_curveEnergy {E : ℝ → ℝ} (hE : Continuous E) (h0 : E 0 = 0) (v : V) :
    HasFDerivAt (curveEnergy E) (curveSlope E v) v := by
  have hW (p : ℝ) : HasDerivAt (fun p => ∫ q in (0 : ℝ)..p, E q) (E p) p :=
    (hE.integral_hasStrictDerivAt 0 p).hasDerivAt
  by_cases hv : v = 0
  · subst hv
    have e : curveSlope E 0 = 0 := by unfold curveSlope; rw [len_zero]; simp
    rw [e]
    have h1 := (hW 0).isLittleO
    have t : Tendsto len (𝓝 (0 : V)) (𝓝 0) := by
      have := continuous_len.tendsto (0 : V); rwa [len_zero] at this
    have h2 := h1.comp_tendsto t
    have h3 : (fun v : V => len v - 0) =O[𝓝 0] fun v => v - 0 :=
      Asymptotics.IsBigO.of_bound 2 (Eventually.of_forall fun v => by
        simp only [sub_zero, Real.norm_of_nonneg (len_nonneg v)]; exact len_le v)
    refine HasFDerivAt.of_isLittleO ((h2.trans_isBigO h3).congr_left fun v => ?_)
    simp [curveEnergy, len_zero, h0]
  · have h1 := (hW (len v)).comp_hasFDerivAt v (hasFDerivAt_len hv)
    refine h1.congr_fderiv ?_
    unfold curveSlope; rw [smul_smul]; rfl

theorem continuous_curveSlope {E : ℝ → ℝ} (hE : Continuous E) (h0 : E 0 = 0) : Continuous (curveSlope E) := by
  have hd : Continuous fun v : V => dotL v := by
    have : (fun v : V => dotL v) = ⇑dotLL := by funext v; exact (dotLL_apply v).symm
    rw [this]; exact dotLL.continuous
  refine continuous_iff_continuousAt.2 fun v => ?_
  by_cases hv : v = 0
  · subst hv
    have e : curveSlope E 0 = 0 := by unfold curveSlope; rw [len_zero]; simp
    unfold ContinuousAt
    rw [e]
    have t : Tendsto (fun v : V => 3 * |E (len v)|) (𝓝 0) (𝓝 0) := by
      have := ((hE.comp continuous_len).abs.const_mul 3).tendsto (0 : V)
      simpa [len_zero, h0] using this
    refine squeeze_zero_norm (fun v => ?_) t
    unfold curveSlope
    rw [norm_smul, Real.norm_eq_abs, abs_div, abs_of_nonneg (len_nonneg v)]
    by_cases h : v = 0
    · subst h; simp [len_zero]
    · have l0 := len_pos h
      calc |E (len v)| / len v * ‖dotL v‖ ≤ |E (len v)| / len v * (3 * len v) := by
            gcongr; exact (norm_dotL_le v).trans (by gcongr; exact norm_le_len v)
        _ = 3 * |E (len v)| := by field_simp
  · have l0 := len_pos hv
    exact (((hE.comp continuous_len).continuousAt).div continuous_len.continuousAt l0.ne').smul hd.continuousAt

/-- the energy of a continuous curve has one continuous slope, and its push is `E(|v|)` along `v` -/
theorem contDiff_curveEnergy {E : ℝ → ℝ} (hE : Continuous E) (h0 : E 0 = 0) :
    ContDiff ℝ 1 (curveEnergy E) ∧ ∀ v i, D i (curveEnergy E) v = E (len v) * (v i / len v) := by
  have h (v : V) := hasFDerivAt_curveEnergy hE h0 v
  have e : fderiv ℝ (curveEnergy E) = curveSlope E := by funext v; exact (h v).fderiv
  refine ⟨contDiff_one_iff_fderiv.2 ⟨fun v => (h v).differentiableAt, by rw [e]; exact continuous_curveSlope hE h0⟩,
    fun v i => ?_⟩
  unfold D; rw [e]; unfold curveSlope
  rw [smul_apply, dotL_apply, dot_single, smul_eq_mul]; ring

/-- a push of the strength `E(|v|)` along the flux `v`; nil at nil flux -/
noncomputable def pushAlong (E : ℝ → ℝ) (v : V) : V := fun i => E (len v) * (v i / len v)

/-- **A calm satellite in a host's even field, with the push `pushAlong E`.** Flux and push are Lipschitz,
so they may have kinks; `div P = ρ` and `curl push = 0` at almost every place; far out the flux goes back
to the host's `P0` at least as fast as `1/|x|^2`. -/
structure PushFields (E : ℝ → ℝ) (P : V → V) (ρ : V → ℝ) (P0 : V) (K : ℝ) : Prop where
  flux : ∃ C : ℝ≥0, LipschitzWith C P
  pushes : ∃ C : ℝ≥0, LipschitzWith C fun x => pushAlong E (P x)
  source : ∀ᵐ x, ∑ j, D j (fun z => P z j) x = ρ x
  no_curl : ∀ᵐ x, ∀ i j, D j (fun z => pushAlong E (P z) i) x = D i (fun z => pushAlong E (P z) j) x
  far : ∀ x, 1 ≤ ‖x‖ → ‖P x - P0‖ ≤ K / ‖x‖ ^ 2
  charge : Integrable ρ

/-- the push along the flux is the slope of the curve's energy -/
theorem push_curveEnergy {E : ℝ → ℝ} (hE : Continuous E) (h0 : E 0 = 0) (P : V → V) :
    push (curveEnergy E) P = fun x => pushAlong E (P x) := by
  funext x i; exact (contDiff_curveEnergy hE h0).2 (P x) i

theorem PushFields.kink {E : ℝ → ℝ} (hE : Continuous E) (h0 : E 0 = 0) {P : V → V} {ρ : V → ℝ} {P0 : V} {K : ℝ}
    (h : PushFields E P ρ P0 K) : KinkSetting (curveEnergy E) P ρ P0 K where
  energy := (contDiff_curveEnergy hE h0).1
  flux := h.flux
  pushes := by rw [push_curveEnergy hE h0]; exact h.pushes
  source := h.source
  no_curl := by rw [push_curveEnergy hE h0]; exact h.no_curl
  far := h.far
  charge := h.charge

/-- **T4 for every continuous curve, rising or not.** The push has the strength `E(|P|)` along the flux,
`E` ANY continuous function with `E(0) = 0`; it may have kinks, fall, and change its sign. -/
theorem no_shared_push_continuous_curve (g0 : V) :
    ∀ E : ℝ → ℝ, Continuous E → E 0 = 0 → ∀ (P : V → V) (ρ : V → ℝ) (P0 : V) (K : ℝ),
      PushFields E P ρ P0 K → 0 < ∫ x, ρ x → (∀ i, g0 i + pushAlong E P0 i = 0) →
      (∀ i, ∫ x, ρ x * (g0 i + pushAlong E (P x) i) = 0) ∧
      ∀ (m : ℝ) (F : V), 0 < m →
        let q := ∫ x, ρ x
        let stars : V := fun i => (m * g0 i + F i) / m
        let cold : V := fun i => ((∫ x, ρ x * (g0 i + pushAlong E (P x) i)) - F i) / q
        (stars = cold ↔ ∀ i, F i / m = -(g0 i * (q / (m + q)))) ∧
        (len F / m < len g0 * (q / (m + q)) → stars ≠ cold) ∧
        (stars = cold → ∀ i, stars i = g0 i * (m / (m + q))) ∧
        ∀ i, m * stars i + q * cold i = m * g0 i := by
  intro E hE h0 P ρ P0 K h hq rest
  have key := no_shared_push_kinks g0 (curveEnergy E) P ρ P0 K (h.kink hE h0) hq
    (fun i => by rw [(contDiff_curveEnergy hE h0).2]; exact rest i)
  rw [push_curveEnergy hE h0] at key
  exact key

/-- **T5 for continuous curves.** At every host's flux `P0` near whose strength the curve has two
continuous slopes, is positive and rises, there is a satellite that meets every line of `PushFields`, with
charge everywhere. What the curve does elsewhere is free. -/
theorem push_fields_not_empty {E : ℝ → ℝ} (hE : Continuous E) (h0 : E 0 = 0) {P0 : V} (hP : P0 ≠ 0)
    (c : ContDiffAt ℝ 2 E (len P0)) (e1 : 0 < E (len P0)) (e2 : 0 < deriv E (len P0)) :
    ∃ (P : V → V) (ρ : V → ℝ) (K : ℝ), PushFields E P ρ P0 K ∧ (∀ x, 0 < ρ x) ∧ 0 < ∫ x, ρ x := by
  have hW (p : ℝ) : HasDerivAt (fun p => ∫ q in (0 : ℝ)..p, E q) (E p) p :=
    (hE.integral_hasStrictDerivAt 0 p).hasDerivAt
  have dW : deriv (fun p => ∫ q in (0 : ℝ)..p, E q) = E := funext fun p => (hW p).deriv
  have c3 : ContDiffAt ℝ 3 (fun p => ∫ q in (0 : ℝ)..p, E q) (len P0) := by
    have h1 : ContDiffAt ℝ ((2 : ℕ) + 1) (fun p => ∫ q in (0 : ℝ)..p, E q) (len P0) := by
      refine contDiffAt_succ_iff_hasFDerivAt.2 ⟨fun p => ContinuousLinearMap.toSpanSingleton ℝ (E p),
        ⟨Set.univ, univ_mem, fun p _ => (hW p).hasFDerivAt⟩, ?_⟩
      exact (ContinuousLinearMap.toSpanSingletonCLE (𝕜 := ℝ) (E := ℝ)).contDiff.contDiffAt.comp (len P0) c
    exact_mod_cast h1
  obtain ⟨cΨ, ⟨m, hm, stiff⟩, _⟩ := stiff_of_law (Ψ := curveEnergy E) hP (Eventually.of_forall fun _ => rfl) c3
    (by rw [dW]; exact e1) (by rw [dW]; exact e2)
  obtain ⟨y, P, ρ, w, K, S⟩ := satellite_for_every_energy cΨ hm stiff (U := Set.univ) univ_mem
  have hK : 0 ≤ K := (sq_nonneg _).trans (S.w_far 0)
  have s := S.setting isOpen_univ (mem_univ _) (contDiff_curveEnergy hE h0).1.contDiffOn
  have e (x : V) : grad (curveEnergy E) (P x) = pushAlong E (P x) := congrFun (push_curveEnergy hE h0 P) x
  have lip {F : V → V} (hd : Differentiable ℝ F) (hs : ∀ x i j, |D j (fun z => F z i) x| ≤ K) :
      ∃ C : ℝ≥0, LipschitzWith C F :=
    ⟨3 * ⟨K, hK⟩, LipschitzWith.of_dist_le_mul fun x z => (dist_pi_le_iff (by positivity)).2 fun i =>
      (lipschitz_of_slopes (B := ⟨K, hK⟩) (fun x => differentiableAt_pi.1 (hd x) i) fun x k => hs x i k).dist_le_mul x z⟩
  refine ⟨P, ρ, K * K, ?_, S.positive, integral_pos_of_pos S.charge S.positive⟩
  exact
    { flux := lip S.flux S.slopes
      pushes := by simp only [← e]; exact lip S.pushes S.push_slopes
      source := ae_of_all _ S.source
      no_curl := ae_of_all _ fun x i j => by simp only [← e]; exact S.no_curl x i j
      far := s.far
      charge := S.charge }

/-- **The curve of the rules page,** with its softening `eps` and its wall `b` (if it were shared by all
calm charge; the rules give it a label). Up to `D0` the push is nil but for the wall between `D0/2` and
`D0`; above, it is the smaller of `(D - D0)/eps` and the positive root of `D = E/(1+E) + eps E`. -/
noncomputable def rulesCurve (D0 eps b D : ℝ) : ℝ :=
  max 0 (min ((D - D0) / eps) ((D - 1 - eps + √((D - 1 - eps) ^ 2 + 4 * eps * D)) / (2 * eps)))
    - 12 * b * (max 0 (min 1 (2 * D / D0 - 1)) * (1 - max 0 (min 1 (2 * D / D0 - 1)))) / D0

/-- the second branch is the positive root it is said to be -/
theorem rules_root {eps D : ℝ} (he : 0 < eps) (hD : 0 < D) :
    let e := (D - 1 - eps + √((D - 1 - eps) ^ 2 + 4 * eps * D)) / (2 * eps)
    0 < e ∧ D = e / (1 + e) + eps * e := by
  intro e
  have h1 : 0 ≤ (D - 1 - eps) ^ 2 + 4 * eps * D := by positivity
  have h2 := Real.sq_sqrt h1
  have h3 : |D - 1 - eps| < √((D - 1 - eps) ^ 2 + 4 * eps * D) := by
    rw [← Real.sqrt_sq_eq_abs]; exact Real.sqrt_lt_sqrt (sq_nonneg _) (by nlinarith [mul_pos he hD])
  have h4 : 0 < D - 1 - eps + √((D - 1 - eps) ^ 2 + 4 * eps * D) := by linarith [neg_abs_le (D - 1 - eps)]
  have e0 : 0 < e := div_pos h4 (by positivity)
  refine ⟨e0, ?_⟩
  have h5 : 2 * eps * e = D - 1 - eps + √((D - 1 - eps) ^ 2 + 4 * eps * D) := by
    show 2 * eps * (_ / (2 * eps)) = _
    field_simp
  have h6 : (2 * eps * e - (D - 1 - eps)) ^ 2 = (D - 1 - eps) ^ 2 + 4 * eps * D := by
    rw [h5, add_sub_cancel_left]; exact h2
  have h7 : eps * (eps * e ^ 2 - (D - 1 - eps) * e - D) = 0 := by linear_combination h6 / 4
  have h8 := (mul_eq_zero.1 h7).resolve_left he.ne'
  have h9 : 1 + e ≠ 0 := by positivity
  field_simp
  linear_combination -h8

/-- it is a continuous curve that starts at nil, so `no_shared_push_continuous_curve` holds for it -/
theorem rulesCurve_continuous {D0 eps : ℝ} (h0 : 0 < D0) (he : 0 < eps) (b : ℝ) :
    Continuous (rulesCurve D0 eps b) ∧ rulesCurve D0 eps b 0 = 0 := by
  constructor
  · unfold rulesCurve; fun_prop
  · have h1 : (0 - D0) / eps ≤ 0 := div_nonpos_of_nonpos_of_nonneg (by linarith) he.le
    have h2 : max 0 (min 1 (2 * 0 / D0 - 1)) = 0 := max_eq_left ((min_le_right _ _).trans (by norm_num))
    unfold rulesCurve
    rw [max_eq_left ((min_le_left _ _).trans h1), h2]; simp

end LCC25
#print axioms LCC25.hasFDerivAt_curveEnergy
#print axioms LCC25.contDiff_curveEnergy
#print axioms LCC25.no_shared_push_continuous_curve
#print axioms LCC25.push_fields_not_empty
#print axioms LCC25.rules_root
#print axioms LCC25.rulesCurve_continuous
