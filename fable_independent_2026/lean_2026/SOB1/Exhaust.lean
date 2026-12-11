import SOB1.Renorm

/-!
# SOB1.Exhaust — A8: renormalised box exhaustion for S2b on R^3; the steps Lean can carry

Criteria FROZEN_CRITERIA_A8.md (committed alone first).

* `box_step` (X1): on every box, for every background g in L^2(Q; R^d) (take g = grad Phi_0) and source rho, the
  AQUAL functional has a minimiser satisfying the weak EL (SOB1 A1-A3; step 1 of the route).
* `shift_coco`, `shift_strict`, `shift_coercive` (X2): the renormalised flux b -> gB(a+b) - gB(a) is co-coercive,
  strictly monotone and has A7's modulus, at every background a.
* `absorb` (X3): M <= C + D sqrt M => M <= 2C + D^2.
* `gauge_invariance` (X4): a zero-monopole source does not see constants.
* `uniform_bound_radial` (X5): the l = 0 model of step 2, with a constant independent of the box radius T.
* `minty_trick` (X6): Minty's trick in a real inner-product space (step 3's identification of the limit flux).
-/

open MeasureTheory Real Set Filter Topology

namespace SOB1.EX

open SOB1.R3 (E3)

/-- X1: step 1 on a box -/
theorem box_step {n : ℕ} (B : SOB1.Box n) (K : SOB1.Coef) (g : B.Y) (ρ : B.L2Q) :
    ∃ a : SOB1.Box.V n, (∀ b, B.Saq K g ρ a ≤ B.Saq K g ρ b) ∧
      ∀ z : SOB1.Box.V n, ∫ x, inner ℝ (K.Df ((B.Grad a + g) x)) ((B.Grad z) x) ∂B.μ + inner ℝ ρ (B.U z) = 0 := by
  obtain ⟨a, ha⟩ := B.aqual_exists K g ρ
  exact ⟨a, ha, B.aqual_weak_EL K g ρ ha⟩

/-- the renormalised flux at background a -/
noncomputable def shiftF (a0 : ℝ) (a b : E3) : E3 := SOB1.gB a0 (a + b) - SOB1.gB a0 a

theorem shift_sub (a0 : ℝ) (a p q : E3) :
    shiftF a0 a p - shiftF a0 a q = SOB1.gB a0 (a + p) - SOB1.gB a0 (a + q) := by
  unfold shiftF; abel

/-- X2a -/
theorem shift_coco {a0 : ℝ} (ha : 0 < a0) (a p q : E3) :
    ‖shiftF a0 a p - shiftF a0 a q‖ ^ 2 ≤ inner ℝ (shiftF a0 a p - shiftF a0 a q) (p - q) := by
  have h := SOB1.formB_coco (E := E3) ha (a + p) (a + q)
  rw [show a + p - (a + q) = p - q by abel, one_mul] at h
  rw [shift_sub]; exact h

/-- X2b -/
theorem shift_strict {a0 : ℝ} (ha : 0 < a0) (a p q : E3)
    (h : inner ℝ (shiftF a0 a p - shiftF a0 a q) (p - q) = 0) : p = q := by
  have hc := shift_coco ha a p q
  rw [h] at hc
  have h0 : shiftF a0 a p - shiftF a0 a q = 0 := by
    have := le_antisymm hc (sq_nonneg _)
    exact norm_eq_zero.1 (pow_eq_zero_iff (n := 2) (by norm_num) |>.1 this)
  rw [shift_sub, sub_eq_zero] at h0
  have := SOB1.R3U.gB_inj ha h0
  exact add_left_cancel this

/-- X2c -/
theorem shift_coercive {a0 : ℝ} (ha : 0 < a0) (a b : E3) :
    1 / 2 * min ((‖a‖ + ‖b‖) / (8 * a0)) (1 / 2) * ‖b‖ ^ 2 ≤ inner ℝ (shiftF a0 a b) b :=
  SOB1.RN.formB_lower ha a b

/-- X3 -/
theorem absorb {M C D : ℝ} (hM : 0 ≤ M) (hD : 0 ≤ D) (h : M ≤ C + D * Real.sqrt M) : M ≤ 2 * C + D ^ 2 := by
  nlinarith [sq_nonneg (D - Real.sqrt M), Real.sq_sqrt hM, Real.sqrt_nonneg M]

/-- X4 -/
theorem gauge_invariance {α : Type*} [MeasurableSpace α] {μ : Measure α} {s u : α → ℝ}
    (hs : Integrable s μ) (hsu : Integrable (fun x => s x * u x) μ) (h0 : ∫ x, s x ∂μ = 0) (c : ℝ) :
    ∫ x, s x * (u x - c) ∂μ = ∫ x, s x * u x ∂μ := by
  have e : (fun x => s x * (u x - c)) = fun x => s x * u x - s x * c := by funext x; ring
  rw [e, integral_sub hsu (hs.mul_const c), integral_mul_const, h0, zero_mul, sub_zero]

/-- X5: the l = 0 model of the uniform bound; the constant does not depend on T -/
theorem uniform_bound_radial {v v' s : ℝ → ℝ} (hv : ∀ t, HasDerivAt v (v' t) t) (hc : Continuous v')
    (hsc : Continuous s) (h0 : v 0 = 0) {T κ : ℝ} (hT : 0 ≤ T) (hκ : 0 < κ)
    (henergy : κ * ∫ t in (0 : ℝ)..T, v' t ^ 2 ≤ ∫ t in (0 : ℝ)..T, s t * v t) :
    ∫ t in (0 : ℝ)..T, v' t ^ 2 ≤ 4 / κ ^ 2 * ∫ t in (0 : ℝ)..T, s t ^ 2 * (1 + t) ^ 2 := by
  have hvc : Continuous v := continuous_iff_continuousAt.2 fun t => (hv t).continuousAt
  have hpos : ∀ t ∈ Icc (0 : ℝ) T, 0 < 1 + t := fun t ht => by linarith [ht.1]
  have hden : ContinuousOn (fun t : ℝ => 1 + t) (Icc 0 T) := (continuous_const.add continuous_id).continuousOn
  have iG : IntervalIntegrable (fun t => v t ^ 2 / (1 + t) ^ 2) volume 0 T := by
    rw [intervalIntegrable_iff_integrableOn_Icc_of_le hT]
    exact ((hvc.pow 2).continuousOn.div (hden.pow 2) fun t ht => pow_ne_zero 2 (hpos t ht).ne').integrableOn_Icc
  have iS : IntervalIntegrable (fun t => s t ^ 2 * (1 + t) ^ 2) volume 0 T :=
    ((hsc.pow 2).mul ((continuous_const.add continuous_id).pow 2)).intervalIntegrable _ _
  have iSV : IntervalIntegrable (fun t => s t * v t) volume 0 T := (hsc.mul hvc).intervalIntegrable _ _
  have hH := SOB1.RN.hardy_1d hv hc h0 hT
  have hmono : ∫ t in (0 : ℝ)..T, s t * v t ≤
      ∫ t in (0 : ℝ)..T, (κ / 8 * (v t ^ 2 / (1 + t) ^ 2) + 2 / κ * (s t ^ 2 * (1 + t) ^ 2)) := by
    refine intervalIntegral.integral_mono_on hT iSV ((iG.const_mul _).add (iS.const_mul _)) fun t ht => ?_
    have hp := hpos t ht
    set w := v t / (1 + t)
    set z := s t * (1 + t)
    have e1 : s t * v t = z * w := by simp only [w, z]; field_simp
    have e2 : v t ^ 2 / (1 + t) ^ 2 = w ^ 2 := by simp only [w]; rw [div_pow]
    have e3 : s t ^ 2 * (1 + t) ^ 2 = z ^ 2 := by simp only [z]; ring
    rw [e1, e2, e3, show κ / 8 * w ^ 2 + 2 / κ * z ^ 2 = (κ ^ 2 * w ^ 2 + 16 * z ^ 2) / (8 * κ) by
      field_simp; ring, le_div_iff₀ (by positivity)]
    nlinarith [sq_nonneg (κ * w - 4 * z)]
  rw [intervalIntegral.integral_add (iG.const_mul _) (iS.const_mul _), intervalIntegral.integral_const_mul,
    intervalIntegral.integral_const_mul] at hmono
  set J := ∫ t in (0 : ℝ)..T, v' t ^ 2
  set S := ∫ t in (0 : ℝ)..T, s t ^ 2 * (1 + t) ^ 2
  have hk : κ * J ≤ 2 * (2 / κ * S) := by nlinarith
  rw [show 4 / κ ^ 2 * S = 2 * (2 / κ * S) / κ by field_simp; ring, le_div_iff₀ hκ]
  linarith

/-- X6: Minty's trick -/
theorem minty_trick {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H] {T : H → H}
    (hmono : ∀ u v, 0 ≤ inner ℝ (T u - T v) (u - v)) {a χ : H}
    (hline : ∀ w : H, ContinuousAt (fun t : ℝ => T (a - t • w)) 0) {an : ℕ → H}
    (hw : ∀ z, Tendsto (fun n => inner ℝ (an n) z) atTop (𝓝 (inner ℝ a z)))
    (hTw : ∀ z, Tendsto (fun n => inner ℝ (T (an n)) z) atTop (𝓝 (inner ℝ χ z)))
    (hlim : ∀ ε > 0, ∀ᶠ n in atTop, inner ℝ (T (an n)) (an n) ≤ inner ℝ χ a + ε) : T a = χ := by
  -- step A: <chi - T v, a - v> >= 0 for every v
  have hA : ∀ v, 0 ≤ inner ℝ (χ - T v) (a - v) := by
    intro v
    have key : ∀ ε > 0, 0 ≤ inner ℝ χ a + ε - inner ℝ χ v - inner ℝ (T v) a + inner ℝ (T v) v := by
      intro ε hε
      have ht : Tendsto (fun n => inner ℝ χ a + ε - inner ℝ (T (an n)) v - inner ℝ (an n) (T v) + inner ℝ (T v) v)
          atTop (𝓝 (inner ℝ χ a + ε - inner ℝ χ v - inner ℝ a (T v) + inner ℝ (T v) v)) :=
        (((tendsto_const_nhds.sub (hTw v)).sub (hw (T v))).add tendsto_const_nhds)
      rw [real_inner_comm (T v) a] at ht
      refine ge_of_tendsto ht ?_
      filter_upwards [hlim ε hε] with n hn
      have hm := hmono (an n) v
      simp only [inner_sub_left, inner_sub_right] at hm
      rw [real_inner_comm (T v) (an n)]
      linarith
    have : 0 ≤ inner ℝ χ a - inner ℝ χ v - inner ℝ (T v) a + inner ℝ (T v) v := by
      refine le_of_forall_pos_le_add fun ε hε => ?_
      have := key ε hε; linarith
    simp only [inner_sub_left, inner_sub_right]; linarith
  -- step B: <chi - T a, w> >= 0 for every w
  have hB : ∀ w, 0 ≤ inner ℝ (χ - T a) w := by
    intro w
    have hcont : Tendsto (fun t : ℝ => inner ℝ (χ - T (a - t • w)) w) (𝓝[>] 0) (𝓝 (inner ℝ (χ - T a) w)) := by
      have h1 := (hline w).tendsto
      simp only [zero_smul, sub_zero] at h1
      exact ((tendsto_const_nhds.sub h1).inner tendsto_const_nhds).mono_left nhdsWithin_le_nhds
    refine ge_of_tendsto hcont ?_
    filter_upwards [self_mem_nhdsWithin] with t (ht : 0 < t)
    have h := hA (a - t • w)
    rw [show a - (a - t • w) = t • w by abel, real_inner_smul_right] at h
    exact nonneg_of_mul_nonneg_right (by linarith) ht
  have h := hB (-(χ - T a))
  rw [inner_neg_right, real_inner_self_eq_norm_sq] at h
  have : ‖χ - T a‖ = 0 := by nlinarith [norm_nonneg (χ - T a)]
  exact (sub_eq_zero.1 (norm_eq_zero.1 this)).symm

end SOB1.EX
