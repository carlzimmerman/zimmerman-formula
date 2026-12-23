import FEX6_Statement
import FEX5_C

/-! FEX6, part H: a continuous field that settles to constants at the rate r^(25/8) is Hoelder continuous (`campanato`),
and the same estimate for the flux of every solution on a ball of any size (`fluxHolder`), by scaling at fixed law. -/

noncomputable section
open MeasureTheory Metric Filter Topology Set
open scoped ContDiff ENNReal Pointwise
open Astra63.Gap (Space)
open FEX1 (Test Potential Solves)
namespace FEX6.H
open FEX5.C (av avg_near ball_ae vol_ball pow_split av_step ρ_pos ρ_lt)

/-! ## the averages -/

/-- the volume of the unit ball -/
def v1 : ℝ := volume.real (ball (0 : Space) 1)
lemma v1_pos : 0 < v1 := ENNReal.toReal_pos (measure_ball_pos _ _ one_pos).ne' measure_ball_lt_top.ne

/-- the ratio of the steps -/
abbrev q : ℝ := FEX5.C.ρ

lemma memLp_ball {V : Space → Space} (hV : Continuous V) (x : Space) (s : ℝ) : MemLp V 2 (volume.restrict (closedBall x s)) :=
  (memLp_two_iff_integrable_sq_norm hV.aestronglyMeasurable).2 ((hV.norm.pow 2).continuousOn.integrableOn_compact (isCompact_closedBall x s))

lemma sq_int {V : Space → Space} (hV : Continuous V) (x : Space) (s : ℝ) : IntegrableOn (fun y => ‖V y‖ ^ 2) (ball x s) volume :=
  ((hV.norm.pow 2).continuousOn.integrableOn_compact (isCompact_closedBall x s)).mono_set ball_subset_closedBall

/-- the average over a ball inside a dyadic ball, not much smaller, is near the constant of the dyadic ball -/
lemma avg_sub {V : Space → Space} (hV : Continuous V) {N : ℝ} (hN : 0 ≤ N) {x y c : Space} {k : ℕ} {s : ℝ} (hs : 0 < s)
    (hc : (∫ w in ball x ((1 / 2 : ℝ) ^ k), ‖V w - c‖ ^ 2) ≤ N * ((1 / 2 : ℝ) ^ k) ^ (25 / 8 : ℝ))
    (hsub : closedBall y s ⊆ closedBall x ((1 / 2 : ℝ) ^ k)) (h8 : ((1 / 2 : ℝ) ^ k) ^ 3 ≤ 8 * s ^ 3) :
    ‖(⨍ w in closedBall y s, V w) - c‖ ≤ √(8 * N / v1) * q ^ k := by
  have hv := v1_pos
  have hp : 0 < volume.real (closedBall y s) := by rw [vol_ball y hs.le]; exact mul_pos (by positivity) hv
  have a1 := avg_near hp measure_closedBall_lt_top.ne (memLp_ball hV y s) c
  have a2 : ∫ w in closedBall y s, ‖V w - c‖ ^ 2 ≤ ∫ w in closedBall x ((1 / 2 : ℝ) ^ k), ‖V w - c‖ ^ 2 :=
    setIntegral_mono_set (((hV.sub continuous_const).norm.pow 2).continuousOn.integrableOn_compact (isCompact_closedBall _ _))
      (Eventually.of_forall fun y => by positivity) hsub.eventuallyLE
  rw [setIntegral_congr_set (ball_ae x ((1 / 2 : ℝ) ^ k))] at a2
  rw [pow_split] at hc
  rw [vol_ball y hs.le] at a1
  change _ * (s ^ 3 * v1) ≤ _ at a1
  set M := ‖(⨍ w in closedBall y s, V w) - c‖ with hM
  have hq0 : 0 ≤ q ^ k := pow_nonneg ρ_pos.le k
  have a3 : M ^ 2 * (s ^ 3 * v1) ≤ N * ((8 * s ^ 3) * (q ^ k) ^ 2) :=
    (a1.trans (a2.trans hc)).trans (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right h8 (sq_nonneg _)) hN)
  have a4 : M ^ 2 * v1 ≤ 8 * N * (q ^ k) ^ 2 := by
    have hs3 : 0 < s ^ 3 := by positivity
    refine le_of_mul_le_mul_left ?_ hs3
    linarith
  have a5 : M ^ 2 ≤ (√(8 * N / v1) * q ^ k) ^ 2 := by
    rw [mul_pow, Real.sq_sqrt (by positivity), div_mul_eq_mul_div, le_div_iff₀ hv]; exact a4
  exact (sq_le_sq₀ (norm_nonneg _) (by positivity)).1 a5

/-- a continuous field is the limit of its averages -/
lemma av_tendsto {V : Space → Space} (hV : Continuous V) (x : Space) : Tendsto (fun k => av V k x) atTop (𝓝 (V x)) := by
  rw [Metric.tendsto_atTop]
  intro ε hε
  obtain ⟨δ, hδ, h⟩ := Metric.continuous_iff.1 hV x (ε / 2) (by positivity)
  obtain ⟨n, hn⟩ := exists_pow_lt_of_lt_one hδ (by norm_num : (1 / 2 : ℝ) < 1)
  refine ⟨n, fun k hk => ?_⟩
  have hr : (0:ℝ) < (1 / 2 : ℝ) ^ k := by positivity
  have hrd : (1 / 2 : ℝ) ^ k < δ := (pow_le_pow_of_le_one (by norm_num) (by norm_num) hk).trans_lt hn
  have hv := v1_pos
  have hp : 0 < volume.real (closedBall x ((1 / 2 : ℝ) ^ k)) := by rw [vol_ball x hr.le]; exact mul_pos (by positivity) hv
  have a1 := avg_near hp measure_closedBall_lt_top.ne (memLp_ball hV x _) (V x)
  have a2 : ∫ w in closedBall x ((1 / 2 : ℝ) ^ k), ‖V w - V x‖ ^ 2 ≤ ∫ w in closedBall x ((1 / 2 : ℝ) ^ k), (ε / 2) ^ 2 := by
    refine setIntegral_mono_on (((hV.sub continuous_const).norm.pow 2).continuousOn.integrableOn_compact (isCompact_closedBall _ _))
      (integrableOn_const measure_closedBall_lt_top.ne) measurableSet_closedBall fun w hw => ?_
    have := h w ((mem_closedBall.1 hw).trans_lt hrd)
    rw [dist_eq_norm] at this
    exact pow_le_pow_left₀ (norm_nonneg _) this.le 2
  rw [setIntegral_const, smul_eq_mul, mul_comm] at a2
  have a3 := (sq_le_sq₀ (norm_nonneg _) (by positivity)).1 (le_of_mul_le_mul_right (a1.trans a2) hp)
  rw [dist_eq_norm]
  unfold av
  linarith

lemma av_far {V : Space → Space} (hV : Continuous V) {N : ℝ} (hN : 0 ≤ N) {x : Space}
    (h : ∀ r : ℝ, 0 < r → r ≤ 1 → ∃ c : Space, (∫ y in ball x r, ‖V y - c‖ ^ 2) ≤ N * r ^ (25 / 8 : ℝ)) (k : ℕ) :
    ‖av V k x - V x‖ ≤ 2 * √(8 * N / v1) * q ^ k / (1 - q) := by
  rw [← dist_eq_norm]
  exact dist_le_of_le_geometric_of_tendsto q _ ρ_lt (fun k => av_step hV.aestronglyMeasurable (fun R => sq_int hV 0 R) hN h k) (av_tendsto hV x) k

/-- the constant for near points -/
def A : ℝ := 128 / v1 * (1 + 2 / (1 - q)) ^ 2
lemma A_pos : 0 < A := by
  have h1 := v1_pos
  have h2 : 0 < 1 - q := sub_pos.2 ρ_lt
  unfold A; positivity

/-- two points at most 1/2 apart -/
lemma near {V : Space → Space} (hV : Continuous V) {N : ℝ} (hN : 0 ≤ N) {x y : Space}
    (hx : ∀ r : ℝ, 0 < r → r ≤ 1 → ∃ c : Space, (∫ w in ball x r, ‖V w - c‖ ^ 2) ≤ N * r ^ (25 / 8 : ℝ))
    (hy : ∀ r : ℝ, 0 < r → r ≤ 1 → ∃ c : Space, (∫ w in ball y r, ‖V w - c‖ ^ 2) ≤ N * r ^ (25 / 8 : ℝ)) (hd : ‖x - y‖ ≤ 1 / 2) :
    ‖V x - V y‖ ^ 2 ≤ A * N * ‖x - y‖ ^ (1 / 8 : ℝ) := by
  have hv := v1_pos
  have h1q : 0 < 1 - q := sub_pos.2 ρ_lt
  rcases eq_or_ne x y with rfl | hne
  · have : 0 ≤ A * N * ‖x - x‖ ^ (1 / 8 : ℝ) := mul_nonneg (mul_nonneg A_pos.le hN) (by positivity)
    rwa [sub_self (V x), norm_zero, zero_pow two_ne_zero]
  have hs : 0 < ‖x - y‖ := norm_pos_iff.2 (sub_ne_zero.2 hne)
  set s := ‖x - y‖ with hsd
  obtain ⟨k, hk1, hk2⟩ := exists_nat_pow_near_of_lt_one (show 0 < 2 * s by linarith) (show 2 * s ≤ 1 by linarith)
    (show (0:ℝ) < 1 / 2 by norm_num) (by norm_num)
  have hr : (0:ℝ) < (1 / 2 : ℝ) ^ k := by positivity
  have hr2 : (1 / 2 : ℝ) ^ (k + 1) = (1 / 2 : ℝ) ^ k / 2 := by rw [pow_succ]; ring
  obtain ⟨c, hc⟩ := hx _ hr (pow_le_one₀ (by norm_num) (by norm_num))
  have b1 := avg_sub hV hN hr hc subset_rfl (by nlinarith [pow_pos hr 3])
  have b2 := avg_sub hV hN (y := y) (s := (1 / 2 : ℝ) ^ (k + 1)) (by positivity) hc
    (closedBall_subset_closedBall' (by rw [dist_comm, dist_eq_norm, ← hsd, hr2]; linarith)) (by rw [hr2]; apply le_of_eq; ring)
  have b3 := av_far hV hN hx k
  have b4 := av_far hV hN hy (k + 1)
  change ‖av V k x - c‖ ≤ _ at b1
  change ‖av V (k + 1) y - c‖ ≤ _ at b2
  set E := √(8 * N / v1) with hE
  have hE0 : 0 ≤ E := Real.sqrt_nonneg _
  have hq0 : 0 < q ^ k := pow_pos ρ_pos k
  have b5 : 2 * E * q ^ (k + 1) / (1 - q) ≤ 2 * E * q ^ k / (1 - q) := by
    refine div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left ?_ (by positivity)) h1q.le
    exact pow_le_pow_of_le_one ρ_pos.le ρ_lt.le (Nat.le_succ k)
  have b6 : ‖V x - V y‖ ≤ 2 * E * q ^ k * (1 + 2 / (1 - q)) := by
    have t : V x - V y = -(av V k x - V x) + (av V k x - c) - (av V (k + 1) y - c) + (av V (k + 1) y - V y) := by abel
    have t1 := norm_add_le (-(av V k x - V x) + (av V k x - c) - (av V (k + 1) y - c)) (av V (k + 1) y - V y)
    have t2 := norm_sub_le (-(av V k x - V x) + (av V k x - c)) (av V (k + 1) y - c)
    have t3 := norm_add_le (-(av V k x - V x)) (av V k x - c)
    rw [norm_neg] at t3
    rw [← t] at t1
    have e : 2 * E * q ^ k * (1 + 2 / (1 - q)) = 2 * E * q ^ k + 2 * (2 * E * q ^ k / (1 - q)) := by ring
    rw [e]; linarith
  have b7 : (q ^ k) ^ 2 ≤ 4 * s ^ (1 / 8 : ℝ) := by
    have e : (q ^ k) ^ 2 = ((1 / 2 : ℝ) ^ k) ^ (1 / 8 : ℝ) := by
      show (FEX5.C.ρ ^ k) ^ 2 = _
      unfold FEX5.C.ρ
      rw [← pow_mul, ← Real.rpow_natCast, ← Real.rpow_mul (by norm_num), ← Real.rpow_natCast, ← Real.rpow_mul (by norm_num)]
      congr 1; push_cast; ring
    rw [e]
    have h4 : (1 / 2 : ℝ) ^ k ≤ 4 * s := by rw [hr2] at hk1; linarith
    refine (Real.rpow_le_rpow hr.le h4 (by norm_num)).trans ?_
    rw [Real.mul_rpow (by norm_num) hs.le]
    refine mul_le_mul_of_nonneg_right ?_ (by positivity)
    exact (Real.rpow_le_rpow_of_exponent_le (by norm_num) (by norm_num : (1 / 8 : ℝ) ≤ 1)).trans (by norm_num)
  refine (pow_le_pow_left₀ (norm_nonneg _) b6 2).trans ?_
  have e : (2 * E * q ^ k * (1 + 2 / (1 - q))) ^ 2 = 32 * N / v1 * (1 + 2 / (1 - q)) ^ 2 * (q ^ k) ^ 2 := by
    have : E ^ 2 = 8 * N / v1 := Real.sq_sqrt (by positivity)
    calc _ = 4 * E ^ 2 * (1 + 2 / (1 - q)) ^ 2 * (q ^ k) ^ 2 := by ring
      _ = _ := by rw [this]; ring
  rw [e]
  refine (mul_le_mul_of_nonneg_left b7 (by positivity)).trans (le_of_eq ?_)
  unfold A; ring

/-- from distance d to distance 2 d, through the middle point -/
lemma double {V : Space → Space} {z : Space} {B d : ℝ} (hB : 0 ≤ B)
    (h : ∀ x ∈ ball z 1, ∀ y ∈ ball z 1, ‖x - y‖ ≤ d → ‖V x - V y‖ ^ 2 ≤ B * ‖x - y‖ ^ (1 / 8 : ℝ)) :
    ∀ x ∈ ball z 1, ∀ y ∈ ball z 1, ‖x - y‖ ≤ 2 * d → ‖V x - V y‖ ^ 2 ≤ 4 * B * ‖x - y‖ ^ (1 / 8 : ℝ) := by
  intro x hx y hy hd
  set w := (1 / 2 : ℝ) • x + (1 / 2 : ℝ) • y with hw
  have hwz : w ∈ ball z 1 := convex_ball z 1 hx hy (by norm_num) (by norm_num) (by norm_num)
  have e1 : ‖x - w‖ = ‖x - y‖ / 2 := by
    rw [show x - w = (1 / 2 : ℝ) • (x - y) by rw [hw]; module, norm_smul]; norm_num; ring
  have e2 : ‖w - y‖ = ‖x - y‖ / 2 := by
    rw [show w - y = (1 / 2 : ℝ) • (x - y) by rw [hw]; module, norm_smul]; norm_num; ring
  have h1 := h x hx w hwz (by rw [e1]; linarith)
  have h2 := h w hwz y hy (by rw [e2]; linarith)
  have h3 : B * (‖x - y‖ / 2) ^ (1 / 8 : ℝ) ≤ B * ‖x - y‖ ^ (1 / 8 : ℝ) :=
    mul_le_mul_of_nonneg_left (Real.rpow_le_rpow (by positivity) (by linarith [norm_nonneg (x - y)]) (by norm_num)) hB
  rw [e1] at h1
  rw [e2] at h2
  have h4 : ‖V x - V y‖ ≤ ‖V x - V w‖ + ‖V w - V y‖ := norm_sub_le_norm_sub_add_norm_sub _ _ _
  have h5 := pow_le_pow_left₀ (norm_nonneg _) h4 2
  nlinarith [sq_nonneg (‖V x - V w‖ - ‖V w - V y‖)]

/-! ## scaling -/

lemma smul_ball' {s : ℝ} (hs : 0 < s) (z : Space) (r : ℝ) : s • ball (s⁻¹ • z) r = ball z (s * r) := by
  rw [_root_.smul_ball hs.ne', smul_inv_smul₀ hs.ne', Real.norm_eq_abs, abs_of_pos hs]

lemma mem_scale {s : ℝ} (hs : 0 < s) {z x : Space} {r : ℝ} (h : x ∈ ball (s⁻¹ • z) r) : s • x ∈ ball z (s * r) := by
  rw [← smul_ball' hs]; exact smul_mem_smul_set h

lemma mem_scale' {s : ℝ} (hs : 0 < s) {z x : Space} {r : ℝ} (h : x ∈ ball z (s * r)) : s⁻¹ • x ∈ ball (s⁻¹ • z) r := by
  rw [← smul_ball' hs] at h; exact (mem_smul_set_iff_inv_smul_mem₀ hs.ne' _ _).1 h

lemma int_scale {s : ℝ} (hs : 0 < s) (F : Space → ℝ) : (∫ x, F (s • x)) = (s ^ 3)⁻¹ * ∫ x, F x := by
  rw [Measure.integral_comp_smul_of_nonneg volume F s (hR := hs.le), finrank_euclideanSpace_fin, smul_eq_mul]

lemma int_scale_ball {s : ℝ} (hs : 0 < s) (F : Space → ℝ) (z : Space) (r : ℝ) :
    (∫ x in ball (s⁻¹ • z) r, F (s • x)) = (s ^ 3)⁻¹ * ∫ x in ball z (s * r), F x := by
  rw [Measure.setIntegral_comp_smul_of_pos volume F _ hs, finrank_euclideanSpace_fin, smul_eq_mul, smul_ball' hs]

lemma intOn_scale {s : ℝ} (hs : 0 < s) {F : Space → ℝ} (h : ∀ R : ℝ, IntegrableOn F (ball 0 R) volume) (R : ℝ) :
    IntegrableOn (fun x => F (s • x)) (ball 0 R) volume := by
  have h1 := (integrable_comp_smul_iff volume _ hs.ne').2 ((integrable_indicator_iff measurableSet_ball).2 (h (s * R)))
  refine (integrable_indicator_iff measurableSet_ball).1 (h1.congr (Eventually.of_forall fun x => ?_))
  have : s • x ∈ ball (0 : Space) (s * R) ↔ x ∈ ball (0 : Space) R := by
    rw [mem_ball_zero_iff, mem_ball_zero_iff, norm_smul, Real.norm_eq_abs, abs_of_pos hs, mul_lt_mul_iff_right₀ hs]
  by_cases hx : x ∈ ball (0 : Space) R
  · simp only [indicator_of_mem hx, indicator_of_mem (this.2 hx)]
  · simp only [indicator_of_notMem hx, indicator_of_notMem (mt this.1 hx)]

lemma qmp {s : ℝ} (hs : 0 < s) : Measure.QuasiMeasurePreserving (fun x : Space => s • x) volume volume :=
  ⟨measurable_const_smul s, by rw [Measure.map_addHaar_smul volume hs.ne']; exact Measure.smul_absolutelyContinuous⟩

lemma test_scale {s : ℝ} (hs : 0 < s) {φ : Space → ℝ} (h : Test φ) : Test fun x => φ (s⁻¹ • x) :=
  ⟨h.1.comp (contDiff_const_smul _), h.2.comp_smul (inv_ne_zero hs.ne')⟩

lemma grad_scale {s : ℝ} (hs : 0 < s) (φ : Space → ℝ) (x : Space) :
    gradient (𝕜 := ℝ) φ x = s • gradient (𝕜 := ℝ) (fun y => φ (s⁻¹ • y)) (s • x) := by
  unfold gradient
  rw [fderiv_comp_smul, inv_smul_smul₀ hs.ne', map_smul, smul_inv_smul₀ hs.ne']

lemma body_scale {s : ℝ} (hs : 0 < s) {f : Space → ℝ} (h : Body f) : Body fun x => s * f (s • x) := by
  obtain ⟨h1, h2, m, h3⟩ := h
  refine ⟨(h1.comp (measurable_const_smul s)).const_mul s, (h2.comp_smul hs.ne').mul_left, s * m, fun x => ?_⟩
  rw [abs_mul, abs_of_pos hs]
  exact mul_le_mul_of_nonneg_left (h3 _) hs.le

lemma potential_scale {s : ℝ} (hs : 0 < s) {u : Space → ℝ} {g : Space → Space} (h : Potential u g) :
    Potential (fun x => s⁻¹ * u (s • x)) fun x => g (s • x) where
  meas_u := (h.meas_u.comp_quasiMeasurePreserving (qmp hs)).const_mul _
  meas_g := h.meas_g.comp_quasiMeasurePreserving (qmp hs)
  sq_u R := by
    have := (intOn_scale hs h.sq_u R).const_mul (s⁻¹ ^ 2)
    exact this.congr (Eventually.of_forall fun x => (mul_pow _ _ _).symm)
  sq_g R := intOn_scale hs h.sq_g R
  weak ψ hψ v := by
    have h1 := h.weak _ (test_scale hs hψ) v
    have e1 : (∫ x, s⁻¹ * u (s • x) * inner ℝ (gradient ψ x) v) = (s ^ 3)⁻¹ * ∫ x, u x * inner ℝ (gradient (𝕜 := ℝ) (fun y => ψ (s⁻¹ • y)) x) v := by
      rw [← int_scale hs]
      refine integral_congr_ae (Eventually.of_forall fun x => ?_)
      simp only
      rw [grad_scale hs ψ x, real_inner_smul_left]; field_simp
    have e2 : (∫ x, ψ x * inner ℝ (g (s • x)) v) = (s ^ 3)⁻¹ * ∫ x, ψ (s⁻¹ • x) * inner ℝ (g x) v := by
      rw [← int_scale hs]
      refine integral_congr_ae (Eventually.of_forall fun x => ?_)
      simp only
      rw [inv_smul_smul₀ hs.ne']
    rw [e1, e2, h1]; ring

/-- the law has no length of its own: a solution stays one when it is shrunk and its matter is thinned -/
lemma solves_scale {s : ℝ} (hs : 0 < s) {K : SOB1.Coef} {f : Space → ℝ} {g : Space → Space} (h : Solves K f g) :
    Solves K (fun x => s * f (s • x)) fun x => g (s • x) := by
  intro φ hφ
  obtain ⟨h1, h2⟩ := h _ (test_scale hs hφ)
  have e0 : ∀ x, inner ℝ (K.Df (g (s • x))) (gradient (𝕜 := ℝ) φ x) =
      s * inner ℝ (K.Df (g (s • x))) (gradient (𝕜 := ℝ) (fun y => φ (s⁻¹ • y)) (s • x)) := fun x => by
    rw [grad_scale hs φ x, real_inner_smul_right]
  constructor
  · simp_rw [e0]
    exact ((integrable_comp_smul_iff volume _ hs.ne').2 h1).const_mul s
  · simp_rw [e0]
    rw [integral_const_mul, int_scale hs fun y => inner ℝ (K.Df (g y)) (gradient (𝕜 := ℝ) (fun y => φ (s⁻¹ • y)) y), h2]
    have e2 : (∫ x, s * f (s • x) * φ x) = s * ((s ^ 3)⁻¹ * ∫ x, f x * φ (s⁻¹ • x)) := by
      rw [← int_scale hs, ← integral_const_mul]
      refine integral_congr_ae (Eventually.of_forall fun x => ?_)
      simp only
      rw [inv_smul_smul₀ hs.ne']; ring
    rw [e2]; ring

/-- the constants of the second half collected -/
lemma collect {C1 C2 t T P e : ℝ} (h1 : 0 < C1) (h2 : 0 < C2) (ht : 0 ≤ t) (hT : 0 ≤ T) (hP : 0 ≤ P) (hTP : T ≤ 512 * P) (he : 0 ≤ e) (h8 : e ≤ 8) :
    C2 * (C1 * T) * (e * t) ≤ 4096 * (C2 * (C1 + 1)) * t * P := by
  have a1 : C2 * (C1 * T) * (e * t) ≤ C2 * (C1 * (512 * P)) * (8 * t) := by gcongr
  have a2 : 0 ≤ C2 * t * P := by positivity
  linarith

end FEX6.H

open FEX6.H in
/-- B2. a decay of the mean square like r^(3 + 1/8) makes a continuous field Hoelder continuous with exponent 1/16 -/
theorem FEX6.campanato : FEX6.Campanato := by
  have hv := v1_pos
  have h1q : 0 < 1 - q := sub_pos.2 FEX5.C.ρ_lt
  have hA := A_pos
  refine ⟨16 * A + 2 / v1 + 64 / v1 / (1 - q) ^ 2, by positivity, fun V z N hV hN h => ?_⟩
  set I := ∫ x in ball z 1, ‖V x‖ ^ 2 with hI
  have hI0 : 0 ≤ I := integral_nonneg fun x => by positivity
  constructor
  · have a1 := av_far hV hN (h z (mem_ball_self one_pos)) 0
    have hp : 0 < volume.real (closedBall z 1) := by rw [FEX5.C.vol_ball z zero_le_one]; exact mul_pos (by positivity) hv
    have a2 := FEX5.C.avg_near hp measure_closedBall_lt_top.ne (memLp_ball hV z 1) 0
    simp only [sub_zero] at a2
    rw [setIntegral_congr_set (FEX5.C.ball_ae z 1), ← hI, FEX5.C.vol_ball z zero_le_one, one_pow, one_mul] at a2
    change _ * v1 ≤ I at a2
    have e0 : FEX5.C.av V 0 z = ⨍ y in closedBall z 1, V y := by unfold FEX5.C.av; rw [pow_zero]
    rw [← e0] at a2
    rw [pow_zero, mul_one] at a1
    set E := √(8 * N / v1) with hE
    have hE0 : 0 ≤ E := Real.sqrt_nonneg _
    have hE2 : E ^ 2 = 8 * N / v1 := Real.sq_sqrt (by positivity)
    have a3 : ‖V z‖ ≤ ‖FEX5.C.av V 0 z‖ + 2 * E / (1 - q) := by
      have := norm_sub_le (FEX5.C.av V 0 z) (FEX5.C.av V 0 z - V z)
      rw [sub_sub_cancel] at this; linarith
    have a4 : ‖FEX5.C.av V 0 z‖ ^ 2 ≤ I / v1 := by rw [le_div_iff₀ hv]; exact a2
    have a5 : (2 * E / (1 - q)) ^ 2 = 32 * N / v1 / (1 - q) ^ 2 := by rw [div_pow, mul_pow, hE2]; ring
    have a6 := pow_le_pow_left₀ (norm_nonneg _) a3 2
    have a7 : ‖V z‖ ^ 2 ≤ 2 / v1 * I + 64 / v1 / (1 - q) ^ 2 * N := by
      have e : 2 / v1 * I + 64 / v1 / (1 - q) ^ 2 * N = 2 * (I / v1) + 2 * (32 * N / v1 / (1 - q) ^ 2) := by ring
      rw [e, ← a5]
      nlinarith [sq_nonneg (‖FEX5.C.av V 0 z‖ - 2 * E / (1 - q))]
    have p1 : 0 ≤ (16 * A + 2 / v1) * N := by positivity
    have p2 : 0 ≤ (16 * A + 64 / v1 / (1 - q) ^ 2) * I := by positivity
    linarith
  · have n1 : ∀ x ∈ ball z 1, ∀ y ∈ ball z 1, ‖x - y‖ ≤ 1 / 2 → ‖V x - V y‖ ^ 2 ≤ A * N * ‖x - y‖ ^ (1 / 8 : ℝ) :=
      fun x hx y hy hd => near hV hN (h x hx) (h y hy) hd
    have n2 := double (by positivity) (double (by positivity) n1)
    intro x hx y hy
    have hd : ‖x - y‖ ≤ 2 * (2 * (1 / 2)) := by
      rw [mem_ball] at hx hy
      rw [← dist_eq_norm]; linarith [dist_triangle_right x y z]
    refine (n2 x hx y hy hd).trans ?_
    have p1 : 0 ≤ (2 / v1 + 64 / v1 / (1 - q) ^ 2) * N * ‖x - y‖ ^ (1 / 8 : ℝ) := by positivity
    linarith

open FEX6.H in
/-- B3. the unit estimate at every size, by scaling -/
theorem FEX6.fluxHolder (hU : FEX6.UnitDecay) (hC : FEX6.Campanato) : FEX6.FluxHolder := by
  obtain ⟨C1, hC1, hU⟩ := hU
  obtain ⟨C2, hC2, hC⟩ := hC
  refine ⟨4096 * (C2 * (C1 + 1)), by positivity, fun K f u g m z ρ hf hu hg hsol hρ hm => ?_⟩
  set s := ρ / 8 with hsd
  have hs : 0 < s := by positivity
  have hs8 : s * 8 = ρ := by rw [hsd]; ring
  have hV : Continuous fun x => K.Df (g x) := K.Df_continuous.comp hg
  have hV' : Continuous fun x => K.Df (g (s • x)) := hV.comp (continuous_const_smul s)
  set I := ∫ x in ball z ρ, ‖K.Df (g x)‖ ^ 2 with hI
  have hI0 : 0 ≤ I := integral_nonneg fun x => by positivity
  have hI' : (∫ x in ball (s⁻¹ • z) 8, ‖K.Df (g (s • x))‖ ^ 2) = (s ^ 3)⁻¹ * I := by
    rw [int_scale_ball hs (fun y => ‖K.Df (g y)‖ ^ 2) z 8, hs8]
  set T := (s * m) ^ 2 + (s ^ 3)⁻¹ * I with hT
  have hT0 : 0 ≤ T := by positivity
  set P := ρ ^ 2 * m ^ 2 + (ρ ^ 3)⁻¹ * I with hP
  have hP0 : 0 ≤ P := by positivity
  have hTP : T ≤ 512 * P := by
    have e : T = ρ ^ 2 * m ^ 2 / 64 + 512 * ((ρ ^ 3)⁻¹ * I) := by rw [hT, hsd]; field_simp; ring
    have : 0 ≤ ρ ^ 2 * m ^ 2 := by positivity
    rw [e, hP]; linarith
  have key := hC (fun x => K.Df (g (s • x))) (s⁻¹ • z) (C1 * T) hV' (by positivity) (by
    intro y hy r hr hr1
    have hsub : ball y 4 ⊆ ball (s⁻¹ • z) 8 := ball_subset_ball' (by rw [mem_ball] at hy; linarith)
    obtain ⟨c, hc⟩ := hU K (fun x => s * f (s • x)) (fun x => s⁻¹ * u (s • x)) (fun x => g (s • x)) (s * m) y (body_scale hs hf)
      (potential_scale hs hu) (solves_scale hs hsol) (fun x hx => by
        have h1 := mem_scale hs (hsub hx)
        rw [hs8] at h1
        rw [abs_mul, abs_of_pos hs]
        exact mul_le_mul_of_nonneg_left (hm _ h1) hs.le) r hr hr1
    refine ⟨c, hc.trans ?_⟩
    have h2 : (∫ x in ball y 4, ‖K.Df (g (s • x))‖ ^ 2) ≤ (s ^ 3)⁻¹ * I := by
      rw [← hI']
      exact setIntegral_mono_set (sq_int hV' _ 8) (Eventually.of_forall fun x => by positivity) hsub.eventuallyLE
    calc _ ≤ C1 * r ^ (25 / 8 : ℝ) * T := mul_le_mul_of_nonneg_left (by rw [hT]; linarith) (by positivity)
      _ = _ := by ring)
  obtain ⟨k1, k2⟩ := key
  constructor
  · have h2 : (∫ x in ball (s⁻¹ • z) 1, ‖K.Df (g (s • x))‖ ^ 2) ≤ T := by
      refine (setIntegral_mono_set (sq_int hV' _ 8) (Eventually.of_forall fun x => by positivity)
        (ball_subset_ball (by norm_num : (1:ℝ) ≤ 8)).eventuallyLE).trans ?_
      rw [hI', hT]; linarith [sq_nonneg (s * m)]
    simp only [smul_inv_smul₀ hs.ne'] at k1
    have p1 : 0 ≤ C2 * (C1 + 1) * P := by positivity
    calc _ ≤ C2 * (C1 * T + T) := k1.trans (mul_le_mul_of_nonneg_left (by linarith) hC2.le)
      _ = C2 * (C1 + 1) * T := by ring
      _ ≤ C2 * (C1 + 1) * (512 * P) := mul_le_mul_of_nonneg_left hTP (by positivity)
      _ ≤ _ := by linarith
  · intro x hx y hy
    rw [← mul_one s] at hx hy
    have k3 := k2 _ (mem_scale' hs hx) _ (mem_scale' hs hy)
    simp only [smul_inv_smul₀ hs.ne'] at k3
    have e : ‖s⁻¹ • x - s⁻¹ • y‖ = 8 * (‖x - y‖ / ρ) := by
      rw [← smul_sub, norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.2 hs), hsd]; field_simp
    rw [e, Real.mul_rpow (by norm_num) (by positivity)] at k3
    have h8 : (8:ℝ) ^ (1 / 8 : ℝ) ≤ 8 := (Real.rpow_le_rpow_of_exponent_le (by norm_num) (by norm_num : (1 / 8 : ℝ) ≤ 1)).trans (by norm_num)
    have ht0 : 0 ≤ (‖x - y‖ / ρ) ^ (1 / 8 : ℝ) := Real.rpow_nonneg (div_nonneg (norm_nonneg _) hρ.le) _
    exact k3.trans (collect hC1 hC2 ht0 hT0 hP0 hTP (Real.rpow_nonneg (by norm_num) _) h8)

#print axioms FEX6.campanato
#print axioms FEX6.fluxHolder
