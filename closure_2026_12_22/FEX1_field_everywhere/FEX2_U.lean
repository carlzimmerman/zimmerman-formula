import FEX2_Statement
import Mathlib

/-! FEX2 part U: two solutions with finite energy against the same background agree.
Proved from the two other parts, P (ModularPoincare) and M (SmoothApprox), taken as hypotheses.
Notation: mu a t = t / (a + t), so N a t = mu a t * t^2. The weight at radius r is mu a (s r). -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
namespace FEX2.U
open Astra63.Gap (Space energy)
open FEX1 (Test Potential Solves)

/-! real inequalities -/

def mu (a t : ℝ) : ℝ := t / (a + t)

lemma mu_nn {a t : ℝ} (ha : 0 < a) (ht : 0 ≤ t) : 0 ≤ mu a t := by unfold mu; positivity

lemma mu_le_one {a t : ℝ} (ha : 0 < a) (ht : 0 ≤ t) : mu a t ≤ 1 := by
  unfold mu; rw [div_le_one (by positivity)]; linarith

lemma mu_mono {a s t : ℝ} (ha : 0 < a) (hs : 0 ≤ s) (h : s ≤ t) : mu a s ≤ mu a t := by
  have ht := hs.trans h
  unfold mu
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg ha.le (sub_nonneg.mpr h)]

lemma mu_add {a s t : ℝ} (ha : 0 < a) (hs : 0 ≤ s) (ht : 0 ≤ t) : mu a (s + t) ≤ mu a s + mu a t := by
  unfold mu
  rw [add_div]
  exact add_le_add (div_le_div_of_nonneg_left hs (by positivity) (by linarith)) (div_le_div_of_nonneg_left ht (by positivity) (by linarith))

lemma mu_four {a t : ℝ} (ha : 0 < a) (ht : 0 ≤ t) : mu a (4 * t) ≤ 4 * mu a t := by
  have h1 := mu_add ha ht ht
  have h2 := mu_add ha (add_nonneg ht ht) (add_nonneg ht ht)
  rw [show 4 * t = t + t + (t + t) by ring]; linarith

lemma N_eq (a t : ℝ) : N a t = mu a t * t ^ 2 := by unfold N mu; ring

lemma N_nn {a t : ℝ} (ha : 0 < a) (ht : 0 ≤ t) : 0 ≤ N a t := by unfold N; positivity

lemma N_le_sq {a t : ℝ} (ha : 0 < a) (ht : 0 ≤ t) : N a t ≤ t ^ 2 := by
  rw [N_eq]; exact mul_le_of_le_one_left (sq_nonneg t) (mu_le_one ha ht)

lemma N_mono {a s t : ℝ} (ha : 0 < a) (hs : 0 ≤ s) (h : s ≤ t) : N a s ≤ N a t := by
  rw [N_eq, N_eq]
  exact mul_le_mul (mu_mono ha hs h) (pow_le_pow_left₀ hs h 2) (sq_nonneg s) (mu_nn ha (hs.trans h))

lemma N_two {a t : ℝ} (ha : 0 < a) (ht : 0 ≤ t) : N a (2 * t) ≤ 8 * N a t := by
  have h := mu_add ha ht ht
  rw [N_eq, N_eq, two_mul]
  nlinarith [mul_le_mul_of_nonneg_right h (sq_nonneg t)]

lemma N_add {a s t : ℝ} (ha : 0 < a) (hs : 0 ≤ s) (ht : 0 ≤ t) : N a (s + t) ≤ 8 * (N a s + N a t) := by
  rcases le_total s t with h | h
  · have h1 := N_mono ha (add_nonneg hs ht) (show s + t ≤ 2 * t by linarith)
    linarith [N_two ha ht, N_nn ha hs]
  · have h1 := N_mono ha (add_nonneg hs ht) (show s + t ≤ 2 * s by linarith)
    linarith [N_two ha hs, N_nn ha ht]

/-- Young's inequality with a small factor for the energy's own growth -/
lemma young_N {a l q t : ℝ} (ha : 0 < a) (hl : 0 < l) (hl1 : l ≤ 1) (hq : 0 ≤ q) (ht : 0 ≤ t) :
    mu a q * q * t ≤ 1 / l * N a q + l * N a t := by
  have n1 := N_nn ha hq
  have n2 := N_nn ha ht
  rcases le_total (l * t) q with h | h
  · have h1 : t ≤ 1 / l * q := by rw [one_div, inv_mul_eq_div, le_div_iff₀ hl]; linarith
    have h2 := mul_le_mul_of_nonneg_left h1 (mul_nonneg (mu_nn ha hq) hq)
    have h3 : mu a q * q * (1 / l * q) = 1 / l * N a q := by rw [N_eq]; ring
    have h4 : 0 ≤ l * N a t := by positivity
    linarith
  · have hlt : l * t ≤ t := mul_le_of_le_one_left ht hl1
    have h1 : mu a q * q ≤ mu a t * (l * t) := mul_le_mul (mu_mono ha hq (h.trans hlt)) h hq (mu_nn ha ht)
    have h2 := mul_le_mul_of_nonneg_right h1 ht
    have h3 : mu a t * (l * t) * t = l * N a t := by rw [N_eq]; ring
    have h4 : 0 ≤ 1 / l * N a q := by positivity
    linarith

lemma young_sq {l q t : ℝ} (hl : 0 < l) : 2 * (q * t) ≤ 1 / l * q ^ 2 + l * t ^ 2 := by
  have h : 1 / l * q ^ 2 + l * t ^ 2 - 2 * (q * t) = 1 / l * (q - l * t) ^ 2 := by field_simp; ring
  have : 0 ≤ 1 / l * (q - l * t) ^ 2 := by positivity
  linarith

/-- the flux difference times a slope t, far out -/
lemma ring_pt {a l S P q t : ℝ} (ha : 0 < a) (hl : 0 < l) (hl1 : l ≤ 1) (hS : 0 ≤ S) (hP : 0 ≤ P) (hq : 0 ≤ q) (ht : 0 ≤ t)
    (h : S ≤ 2 * P + q) : mu a S * q * t ≤ 1 / l * (mu a P * q ^ 2 + N a q) + l * (N a t + mu a P * t ^ 2) := by
  have h1 : mu a S ≤ 2 * mu a P + mu a q := by
    have := mu_mono ha hS h
    have h2 := mu_add ha (show 0 ≤ 2 * P by linarith) hq
    have h3 := mu_add ha hP hP
    rw [← two_mul] at h3; linarith
  have h2 := mul_le_mul_of_nonneg_right h1 (mul_nonneg hq ht)
  have h3 := young_N ha hl hl1 hq ht
  have h4 := mul_le_mul_of_nonneg_left (young_sq (q := q) (t := t) hl) (mu_nn ha hP)
  nlinarith only [h2, h3, h4]

/-- the density of the two energies -/
def den (a P s t : ℝ) : ℝ := mu a (P + s) * s ^ 2 + mu a (P + t) * t ^ 2

lemma den_nn {a P s t : ℝ} (ha : 0 < a) (hP : 0 ≤ P) (hs : 0 ≤ s) (ht : 0 ≤ t) : 0 ≤ den a P s t := by
  have := mu_nn ha (add_nonneg hP hs)
  have := mu_nn ha (add_nonneg hP ht)
  unfold den; positivity

lemma den_pt {a P s t : ℝ} (ha : 0 < a) (hP : 0 ≤ P) (hs : 0 ≤ s) (ht : 0 ≤ t) :
    mu a P * (s + t) ^ 2 + N a (s + t) ≤ 10 * den a P s t := by
  have h0 := N_add ha hs ht
  rw [N_eq a s, N_eq a t] at h0
  have h1 := mul_le_mul_of_nonneg_right (mu_mono ha hP (show P ≤ P + s by linarith)) (sq_nonneg s)
  have h2 := mul_le_mul_of_nonneg_right (mu_mono ha hP (show P ≤ P + t by linarith)) (sq_nonneg t)
  have h3 := mul_le_mul_of_nonneg_right (mu_mono ha hs (show s ≤ P + s by linarith)) (sq_nonneg s)
  have h4 := mul_le_mul_of_nonneg_right (mu_mono ha ht (show t ≤ P + t by linarith)) (sq_nonneg t)
  have h5 : mu a P * (s + t) ^ 2 ≤ mu a P * (2 * (s ^ 2 + t ^ 2)) :=
    mul_le_mul_of_nonneg_left (by nlinarith [sq_nonneg (s - t)]) (mu_nn ha hP)
  unfold den
  nlinarith only [h0, h1, h2, h3, h4, h5]

/-! the flux -/

lemma Df_eq (K : SOB1.Coef) (y : Space) : K.Df y = (2 * K.c / K.a0 ^ 2 * mu K.a0 ‖y‖) • y := by
  have ha := K.a0_pos
  unfold SOB1.Coef.Df
  rw [K.norm_scale]
  congr 2
  unfold DRV1.muB mu
  have : 0 < K.a0 + ‖y‖ := by positivity
  field_simp

lemma flux_upper (K : SOB1.Coef) (x y : Space) :
    ‖K.Df x - K.Df y‖ ≤ 2 * (2 * K.c / K.a0 ^ 2) * mu K.a0 (‖x‖ + ‖y‖) * ‖x - y‖ := by
  have ha := K.a0_pos
  have hc := K.c_pos
  have hx := norm_nonneg x
  have hy := norm_nonneg y
  have hd : 0 ≤ 2 * K.c / K.a0 ^ 2 := by positivity
  have e : K.Df x - K.Df y = (2 * K.c / K.a0 ^ 2) • (mu K.a0 ‖x‖ • (x - y) + (mu K.a0 ‖x‖ - mu K.a0 ‖y‖) • y) := by
    rw [Df_eq, Df_eq]; module
  have h1 : |mu K.a0 ‖x‖ - mu K.a0 ‖y‖| * ‖y‖ ≤ mu K.a0 ‖y‖ * ‖x - y‖ := by
    have hn := abs_norm_sub_norm_le x y
    have e2 : mu K.a0 ‖x‖ - mu K.a0 ‖y‖ = K.a0 / (K.a0 + ‖x‖) * ((‖x‖ - ‖y‖) / (K.a0 + ‖y‖)) := by
      unfold mu
      have : 0 < K.a0 + ‖x‖ := by positivity
      have : 0 < K.a0 + ‖y‖ := by positivity
      field_simp; ring
    have h3 : K.a0 / (K.a0 + ‖x‖) ≤ 1 := by rw [div_le_one (by positivity)]; linarith
    rw [e2, abs_mul, abs_div (‖x‖ - ‖y‖), abs_of_nonneg (show 0 ≤ K.a0 / (K.a0 + ‖x‖) by positivity), abs_of_pos (show 0 < K.a0 + ‖y‖ by positivity)]
    calc K.a0 / (K.a0 + ‖x‖) * (|‖x‖ - ‖y‖| / (K.a0 + ‖y‖)) * ‖y‖
        ≤ 1 * (‖x - y‖ / (K.a0 + ‖y‖)) * ‖y‖ := by gcongr
      _ = _ := by unfold mu; ring
  have m1 := mu_mono ha hx (show ‖x‖ ≤ ‖x‖ + ‖y‖ by linarith)
  have m2 := mu_mono ha hy (show ‖y‖ ≤ ‖x‖ + ‖y‖ by linarith)
  have h2 : ‖mu K.a0 ‖x‖ • (x - y) + (mu K.a0 ‖x‖ - mu K.a0 ‖y‖) • y‖ ≤ 2 * mu K.a0 (‖x‖ + ‖y‖) * ‖x - y‖ := by
    apply (norm_add_le _ _).trans
    rw [norm_smul, norm_smul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg (mu_nn ha hx)]
    nlinarith [mul_le_mul_of_nonneg_right m1 (norm_nonneg (x - y)), mul_le_mul_of_nonneg_right m2 (norm_nonneg (x - y))]
  rw [e, norm_smul, Real.norm_eq_abs, abs_of_nonneg hd]
  nlinarith [mul_le_mul_of_nonneg_left h2 hd]

/-! calculus of test functions -/

lemma grad_cont {ψ : Space → ℝ} (h : Test ψ) : Continuous (gradient ψ) ∧ HasCompactSupport (gradient ψ) :=
  Astra63.Gap.grad_reg _ (Astra63.Gap.of_test h.1 h.2)

lemma grad_inner (φ : Space → ℝ) (x v : Space) : inner ℝ (gradient φ x) v = fderiv ℝ φ x v := by
  simp [gradient]

/-- one cutoff for every radius, with slope at most C0 / R -/
lemma cutoff : ∃ C0 : ℝ, 0 < C0 ∧ ∀ R : ℝ, 0 < R → ∃ η : Space → ℝ, Test η ∧ (∀ x, 0 ≤ η x) ∧ (∀ x, η x ≤ 1) ∧
    (∀ x ∈ ball (0 : Space) R, η x = 1) ∧ (∀ x ∈ ball (0 : Space) R, gradient η x = 0) ∧ (∀ x, ‖gradient η x‖ ≤ C0 / R) ∧
    (∀ x, x ∉ ball (0 : Space) (2 * R) → η x = 0 ∧ gradient η x = 0) := by
  let b : ContDiffBump (0 : Space) := ⟨1, 3 / 2, one_pos, by norm_num⟩
  have hb : Test (b : Space → ℝ) := ⟨b.contDiff, b.hasCompactSupport⟩
  obtain ⟨gc, gs⟩ := grad_cont hb
  obtain ⟨C, hC⟩ := gc.bounded_above_of_compact_support gs
  refine ⟨max C 1, by positivity, fun R hR => ?_⟩
  have hi : R⁻¹ ≠ 0 := inv_ne_zero hR.ne'
  have hd : ∀ x : Space, gradient (fun y => b (R⁻¹ • y)) x = R⁻¹ • gradient (b : Space → ℝ) (R⁻¹ • x) := by
    intro x
    refine ext_inner_right ℝ fun v => ?_
    rw [grad_inner, real_inner_smul_left, grad_inner, fderiv_comp_smul]
    simp
  have hn : ∀ x : Space, ‖R⁻¹ • x‖ = ‖x‖ / R := fun x => by
    rw [norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.2 hR), inv_mul_eq_div]
  have g1 : ∀ y ∈ ball (0 : Space) 1, gradient (b : Space → ℝ) y = 0 := by
    intro y hy
    have he : (b : Space → ℝ) =ᶠ[𝓝 y] fun _ => (1 : ℝ) := by
      filter_upwards [isOpen_ball.mem_nhds hy] with z hz using b.one_of_mem_closedBall (ball_subset_closedBall hz)
    have : fderiv ℝ (b : Space → ℝ) y = 0 := by rw [he.fderiv_eq]; simp
    simp [gradient, this]
  have g2 : ∀ y : Space, 2 ≤ ‖y‖ → gradient (b : Space → ℝ) y = 0 := by
    intro y hy
    have hm : y ∈ (closedBall (0 : Space) (3 / 2))ᶜ := by
      simp only [Set.mem_compl_iff, mem_closedBall_zero_iff, not_le]; linarith
    have he : (b : Space → ℝ) =ᶠ[𝓝 y] fun _ => (0 : ℝ) := by
      filter_upwards [isClosed_closedBall.isOpen_compl.mem_nhds hm] with z hz
      apply b.zero_of_le_dist
      simp only [Set.mem_compl_iff, mem_closedBall, not_le] at hz
      exact hz.le
    have : fderiv ℝ (b : Space → ℝ) y = 0 := by rw [he.fderiv_eq]; simp
    simp [gradient, this]
  have inB : ∀ x ∈ ball (0 : Space) R, R⁻¹ • x ∈ ball (0 : Space) 1 := by
    intro x hx
    rw [mem_ball_zero_iff] at hx ⊢
    rw [hn, div_lt_one hR]; exact hx
  refine ⟨fun y => b (R⁻¹ • y), ⟨b.contDiff.comp (contDiff_const_smul _), hb.2.comp_smul hi⟩, fun x => b.nonneg, fun x => b.le_one,
    fun x hx => b.one_of_mem_closedBall (ball_subset_closedBall (inB x hx)), fun x hx => by rw [hd, g1 _ (inB x hx), smul_zero], fun x => ?_, fun x hx => ?_⟩
  · rw [hd, norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.2 hR), inv_mul_eq_div]
    exact div_le_div_of_nonneg_right ((hC _).trans (le_max_left _ _)) hR.le
  · rw [mem_ball_zero_iff, not_lt] at hx
    have h2 : 2 ≤ ‖R⁻¹ • x‖ := by rw [hn, le_div_iff₀ hR]; exact hx
    refine ⟨b.zero_of_le_dist ?_, by rw [hd, g2 _ h2, smul_zero]⟩
    rw [dist_zero_right]
    change (3 / 2 : ℝ) ≤ _
    linarith

lemma prod_test {η φ : Space → ℝ} (h1 : Test η) (h2 : Test φ) (m : ℝ) : Test (fun x => η x * (φ x - m)) ∧
    ∀ x, gradient (fun x => η x * (φ x - m)) x = η x • gradient φ x + (φ x - m) • gradient η x := by
  refine ⟨⟨h1.1.mul (h2.1.sub contDiff_const), h1.2.mul_right⟩, fun x => ?_⟩
  refine ext_inner_right ℝ fun v => ?_
  have d1 : DifferentiableAt ℝ η x := h1.1.differentiable (by simp) x
  have d2 : DifferentiableAt ℝ φ x := h2.1.differentiable (by simp) x
  rw [grad_inner, inner_add_left, real_inner_smul_left, real_inner_smul_left, grad_inner, grad_inner,
    fderiv_fun_mul d1 (d2.sub_const m), fderiv_sub_const]
  simp

/-- a continuous function is integrable on a ball -/
lemma cont_ball {h : Space → ℝ} (hc : Continuous h) (R : ℝ) : IntegrableOn h (ball 0 R) volume :=
  (hc.continuousOn.integrableOn_compact (isCompact_closedBall (0 : Space) R)).mono_set ball_subset_closedBall

/-- differences stay square integrable -/
lemma sq_sub {V : Type*} [NormedAddCommGroup V] {p q : Space → V} (hp : AEStronglyMeasurable p volume) (hq : AEStronglyMeasurable q volume)
    {S : Set Space} (h : IntegrableOn (fun x => ‖p x‖ ^ 2) S volume) (k : IntegrableOn (fun x => ‖q x‖ ^ 2) S volume) :
    IntegrableOn (fun x => ‖p x - q x‖ ^ 2) S volume := by
  apply ((h.const_mul 2).add (k.const_mul 2)).mono' (((hp.sub hq).norm.pow 2).restrict)
  refine Eventually.of_forall fun x => ?_
  change |‖p x - q x‖ ^ 2| ≤ 2 * ‖p x‖ ^ 2 + 2 * ‖q x‖ ^ 2
  rw [abs_of_nonneg (by positivity)]
  nlinarith [norm_sub_le (p x) (q x), sq_nonneg (‖p x‖ - ‖q x‖), norm_nonneg (p x - q x), norm_nonneg (p x), norm_nonneg (q x)]

/-- a function square integrable on balls times a continuous one of compact support is integrable -/
lemma mul_int {w ζ : Space → ℝ} (hw : AEStronglyMeasurable w volume) (hs : ∀ R : ℝ, IntegrableOn (fun x => w x ^ 2) (ball 0 R) volume)
    (hζ : Continuous ζ) (hc : HasCompactSupport ζ) : Integrable (fun x => w x * ζ x) volume := by
  obtain ⟨R, hR⟩ := (hc.isCompact.isBounded).subset_ball (0 : Space)
  have h2 : Integrable (fun x => ζ x ^ 2) volume := (hζ.pow 2).integrable_of_hasCompactSupport (by simpa only [pow_two] using hc.mul_left)
  have hI : Integrable ((ball (0 : Space) R).indicator fun x => w x ^ 2) volume := (integrable_indicator_iff measurableSet_ball).2 (hs R)
  apply (hI.add h2).mono' (hw.mul hζ.aestronglyMeasurable)
  refine Eventually.of_forall fun x => ?_
  change |w x * ζ x| ≤ (ball (0 : Space) R).indicator (fun x => w x ^ 2) x + ζ x ^ 2
  rw [abs_mul]
  by_cases hx : x ∈ ball (0 : Space) R
  · rw [Set.indicator_of_mem hx]
    nlinarith [sq_nonneg (|w x| - |ζ x|), sq_abs (w x), sq_abs (ζ x), abs_nonneg (w x), abs_nonneg (ζ x)]
  · have h0 : ζ x = 0 := by
      by_contra h
      exact hx (hR (subset_tsupport _ h))
    rw [Set.indicator_of_notMem hx, h0]; simp

/-- potentials subtract -/
lemma pot_sub {u v : Space → ℝ} {p q : Space → Space} (h : Potential u p) (k : Potential v q) :
    Potential (fun x => u x - v x) (fun x => p x - q x) where
  meas_u := h.meas_u.sub k.meas_u
  meas_g := h.meas_g.sub k.meas_g
  sq_u R := by
    have := sq_sub (S := ball 0 R) h.meas_u k.meas_u (by simpa using h.sq_u R) (by simpa using k.sq_u R)
    simpa using this
  sq_g R := sq_sub h.meas_g k.meas_g (h.sq_g R) (k.sq_g R)
  weak ψ hψ v' := by
    obtain ⟨gc, gs⟩ := grad_cont hψ
    have c1 : Continuous fun x => inner ℝ (gradient ψ x) v' := gc.inner continuous_const
    have s1 : HasCompactSupport fun x => inner ℝ (gradient ψ x) v' := gs.comp_left (g := fun y : Space => inner ℝ y v') (inner_zero_left _)
    have s2 : HasCompactSupport fun x => ψ x * ‖v'‖ := hψ.2.mul_right
    have i1 := mul_int h.meas_u h.sq_u c1 s1
    have i2 := mul_int k.meas_u k.sq_u c1 s1
    have ip : ∀ {r : Space → Space}, AEStronglyMeasurable r volume → (∀ R : ℝ, IntegrableOn (fun x => ‖r x‖ ^ 2) (ball 0 R) volume) →
        Integrable (fun x => ψ x * inner ℝ (r x) v') volume := by
      intro r hr hs
      have := mul_int hr.norm hs (hψ.1.continuous.mul continuous_const : Continuous fun x => ψ x * ‖v'‖) s2
      apply this.mono (hψ.1.continuous.aestronglyMeasurable.mul (hr.inner aestronglyMeasurable_const))
      refine Eventually.of_forall fun x => ?_
      change ‖ψ x * inner ℝ (r x) v'‖ ≤ ‖‖r x‖ * (ψ x * ‖v'‖)‖
      rw [norm_mul, norm_mul, norm_mul, norm_norm, norm_norm]
      nlinarith [mul_le_mul_of_nonneg_left (norm_inner_le_norm (𝕜 := ℝ) (r x) v') (norm_nonneg (ψ x))]
    have j1 := ip h.meas_g h.sq_g
    have j2 := ip k.meas_g k.sq_g
    simp only [sub_mul, inner_sub_left, mul_sub]
    rw [integral_sub i1 i2, integral_sub j1 j2, h.weak ψ hψ v', k.weak ψ hψ v']
    ring

/-! the estimate at one radius -/

/-- what is known of the difference w of the two fields and of the difference A of their fluxes; e is the density of the two energies -/
structure Data (a d R1 : ℝ) (σ : ℝ → ℝ) (w A : Space → Space) (e : Space → ℝ) : Prop where
  ha : 0 < a
  hd : 0 < d
  hR1 : 0 < R1
  mw : AEStronglyMeasurable w volume
  mA : AEStronglyMeasurable A volume
  ie : Integrable e volume
  e0 : ∀ x, 0 ≤ e x
  sq : ∀ R : ℝ, IntegrableOn (fun x => ‖w x‖ ^ 2) (ball 0 R) volume
  s0 : ∀ r, 0 ≤ σ r
  s1 : ∀ r, σ r ≤ 1
  up : ∀ x, ‖A x‖ ≤ 2 * d * ‖w x‖
  pos : ∀ x, 0 ≤ inner ℝ (A x) (w x)
  far : ∀ R x l t, R1 ≤ R → R ≤ ‖x‖ → 0 < l → l ≤ 1 → 0 ≤ t → ‖A x‖ * t ≤ 2 * d * (10 / l * e x + l * (N a t + σ R * t ^ 2))
  near : ∀ R x, R1 ≤ R → ‖x‖ < 2 * R → N a ‖w x‖ + σ R * ‖w x‖ ^ 2 ≤ 40 * e x + (ball (0 : Space) R1).indicator (fun x => ‖w x‖ ^ 2) x
  test : ∀ ψ, Test ψ → Integrable (fun x => inner ℝ (A x) (gradient ψ x)) volume ∧ (∫ x, inner ℝ (A x) (gradient ψ x)) = 0
  approx : ∀ R ε : ℝ, 0 < ε → ∃ φ, Test φ ∧ (∫ x in ball (0 : Space) R, ‖gradient φ x - w x‖ ^ 2) < ε

lemma N_cont {a : ℝ} (ha : 0 < a) {h : Space → ℝ} (hc : Continuous h) (h0 : ∀ x, 0 ≤ h x) : Continuous fun x => N a (h x) := by
  unfold N
  exact (hc.pow 3).div (continuous_const.add hc) fun x => by have := h0 x; positivity

lemma step {a d R1 : ℝ} {σ : ℝ → ℝ} {w A : Space → Space} {e : Space → ℝ} (D : Data a d R1 σ w A e) (hP : ModularPoincare) :
    ∃ B : ℝ, 0 ≤ B ∧ ∀ R l : ℝ, R1 ≤ R → 0 < l → l ≤ 1 →
      (∫ x in ball (0 : Space) R, inner ℝ (A x) (w x)) ≤ B * (1 / l * (∫ x in (ball (0 : Space) R)ᶜ, e x) + l) := by
  obtain ⟨C, hC, hP⟩ := hP
  obtain ⟨C0, hC0, hcut⟩ := cutoff
  have ha := D.ha
  have hd := D.hd
  set E := ∫ x, e x with hE
  set W := ∫ x in ball (0 : Space) R1, ‖w x‖ ^ 2 with hW
  have E0 : 0 ≤ E := integral_nonneg D.e0
  have W0 : 0 ≤ W := integral_nonneg fun x => sq_nonneg _
  refine ⟨40 * d * C0 + 4 * d * C0 * (C * (320 * E + 8 * W + 10)), by positivity, fun R l hR hl hl1 => ?_⟩
  have hR0 : 0 < R := D.hR1.trans_le hR
  have h2R : 0 < 2 * R := by linarith
  obtain ⟨η, tη, η0, η1, ηin, gin, gle, gout⟩ := hcut R hR0
  set W2 := ∫ x in ball (0 : Space) (2 * R), ‖w x‖ ^ 2 with hW2
  have W20 : 0 ≤ W2 := integral_nonneg fun x => sq_nonneg _
  set T := ∫ x in (ball (0 : Space) R)ᶜ, e x with hT
  have T0 : 0 ≤ T := integral_nonneg D.e0
  -- the inequality with an error δ
  have key : ∀ δ : ℝ, 0 < δ → δ ≤ 1 → (∫ x in ball (0 : Space) R, inner ℝ (A x) (w x)) ≤
      40 * d * C0 * (1 / l * T) + 4 * d * C0 * l * (C * (320 * E + 8 * W + 10)) + 2 * d * (W2 + 1) * δ := by
    intro δ hδ hδ1
    obtain ⟨φ, tφ, hφ⟩ := D.approx (2 * R) (δ ^ 2) (by positivity)
    obtain ⟨m, hm⟩ := hP a (σ R) (2 * R) ha (D.s0 R) h2R φ (tφ.1.of_le (by simp))
    obtain ⟨tψ, gψ⟩ := prod_test tη tφ m
    obtain ⟨iψ, zψ⟩ := D.test _ tψ
    have gc := (grad_cont tφ).1
    have ct : Continuous fun x => |φ x - m| / (2 * R) := ((tφ.1.continuous.sub continuous_const).abs).div_const _
    have t0 : ∀ x, 0 ≤ |φ x - m| / (2 * R) := fun x => by positivity
    have i1 : IntegrableOn (fun x => N a (|φ x - m| / (2 * R)) + σ R * (|φ x - m| / (2 * R)) ^ 2) (ball 0 (2 * R)) volume :=
      cont_ball ((N_cont ha ct t0).add (continuous_const.mul (ct.pow 2))) _
    have i2 : IntegrableOn (fun x => N a ‖gradient φ x‖ + σ R * ‖gradient φ x‖ ^ 2) (ball 0 (2 * R)) volume :=
      cont_ball ((N_cont ha gc.norm fun x => norm_nonneg _).add (continuous_const.mul (gc.norm.pow 2))) _
    have i3 : IntegrableOn (fun x => ‖gradient φ x - w x‖ ^ 2) (ball 0 (2 * R)) volume :=
      sq_sub gc.aestronglyMeasurable D.mw (cont_ball (gc.norm.pow 2) _) (D.sq _)
    have iw : Integrable ((ball (0 : Space) R1).indicator fun x => ‖w x‖ ^ 2) volume := (integrable_indicator_iff measurableSet_ball).2 (D.sq _)
    have i4 : Integrable (fun x => 40 * e x + (ball (0 : Space) R1).indicator (fun x => ‖w x‖ ^ 2) x) volume := (D.ie.const_mul 40).add iw
    -- the right side of Poincare's inequality is bounded
    have b1 : (∫ x in ball (0 : Space) (2 * R), (N a ‖gradient φ x‖ + σ R * ‖gradient φ x‖ ^ 2)) ≤ 320 * E + 8 * W + 10 := by
      have i5 : IntegrableOn (fun x => 8 * (40 * e x + (ball (0 : Space) R1).indicator (fun x => ‖w x‖ ^ 2) x) + 10 * ‖gradient φ x - w x‖ ^ 2)
        (ball 0 (2 * R)) volume := (i4.integrableOn.const_mul 8).add (i3.const_mul 10)
      have h1 := setIntegral_mono_on i2 i5 measurableSet_ball fun x hx => by
        have hx' : ‖x‖ < 2 * R := by simpa using hx
        have n1 := D.near R x hR hx'
        have h0 : ‖gradient φ x‖ ≤ ‖w x‖ + ‖gradient φ x - w x‖ := by
          have := norm_add_le (w x) (gradient φ x - w x)
          rwa [add_sub_cancel] at this
        have p0 := norm_nonneg (gradient φ x)
        have p1 := norm_nonneg (w x)
        have p2 := norm_nonneg (gradient φ x - w x)
        have n2 := (N_mono ha p0 h0).trans (N_add ha p1 p2)
        have n3 := N_le_sq ha p2
        have n4 : ‖gradient φ x‖ ^ 2 ≤ 2 * ‖w x‖ ^ 2 + 2 * ‖gradient φ x - w x‖ ^ 2 := by
          nlinarith [pow_le_pow_left₀ p0 h0 2, sq_nonneg (‖w x‖ - ‖gradient φ x - w x‖)]
        have n5 := mul_le_mul_of_nonneg_left n4 (D.s0 R)
        have n6 := mul_le_mul_of_nonneg_right (D.s1 R) (sq_nonneg ‖gradient φ x - w x‖)
        have n7 := mul_nonneg (D.s0 R) (sq_nonneg ‖w x‖)
        linarith only [n1, n2, n3, n5, n6, n7]
      rw [integral_add (i4.integrableOn.const_mul 8) (i3.const_mul 10), integral_const_mul, integral_const_mul] at h1
      have h2 : (∫ x in ball (0 : Space) (2 * R), (40 * e x + (ball (0 : Space) R1).indicator (fun x => ‖w x‖ ^ 2) x)) ≤ 40 * E + W := by
        have h3 := setIntegral_le_integral (s := ball (0 : Space) (2 * R)) i4 (Eventually.of_forall fun x => by
          have := D.e0 x
          have : 0 ≤ (ball (0 : Space) R1).indicator (fun x => ‖w x‖ ^ 2) x := Set.indicator_nonneg (fun _ _ => sq_nonneg _) x
          change 0 ≤ 40 * e x + (ball (0 : Space) R1).indicator (fun x => ‖w x‖ ^ 2) x
          positivity)
        rwa [integral_add (D.ie.const_mul 40) iw, integral_const_mul, integral_indicator measurableSet_ball] at h3
      nlinarith
    -- one pointwise inequality on the whole space
    let G := fun x => 40 * d * C0 / l * (ball (0 : Space) R)ᶜ.indicator e x
    let F := (ball (0 : Space) (2 * R)).indicator fun x => 4 * d * C0 * l * (N a (|φ x - m| / (2 * R)) + σ R * (|φ x - m| / (2 * R)) ^ 2)
    let H := (ball (0 : Space) (2 * R)).indicator fun x => 2 * d * δ * ‖w x‖ ^ 2 + 2 * d / δ * ‖gradient φ x - w x‖ ^ 2
    have iG : Integrable G volume := (D.ie.indicator measurableSet_ball.compl).const_mul _
    have iF : Integrable F volume := (integrable_indicator_iff measurableSet_ball).2 (i1.const_mul _)
    have iH : Integrable H volume := (integrable_indicator_iff measurableSet_ball).2 (((D.sq _).const_mul _).add (i3.const_mul _))
    have iL : Integrable ((ball (0 : Space) R).indicator fun x => inner ℝ (A x) (w x)) volume := by
      apply (integrable_indicator_iff measurableSet_ball).2
      apply ((D.sq R).const_mul (2 * d)).mono' (D.mA.inner D.mw).restrict
      refine Eventually.of_forall fun x => ?_
      apply (norm_inner_le_norm (𝕜 := ℝ) (A x) (w x)).trans
      nlinarith [mul_le_mul_of_nonneg_right (D.up x) (norm_nonneg (w x))]
    have pt : ∀ x, (ball (0 : Space) R).indicator (fun x => inner ℝ (A x) (w x)) x ≤
        inner ℝ (A x) (gradient (fun x => η x * (φ x - m)) x) + (G x + (F x + H x)) := by
      intro x
      have l1 : (ball (0 : Space) R).indicator (fun x => inner ℝ (A x) (w x)) x ≤ η x * inner ℝ (A x) (w x) := by
        by_cases hx : x ∈ ball (0 : Space) R
        · rw [Set.indicator_of_mem hx, ηin x hx, one_mul]
        · rw [Set.indicator_of_notMem hx]; exact mul_nonneg (η0 x) (D.pos x)
      have l2 : η x * inner ℝ (A x) (w x) = inner ℝ (A x) (gradient (fun x => η x * (φ x - m)) x) +
          (-((φ x - m) * inner ℝ (A x) (gradient η x)) + -(η x * inner ℝ (A x) (gradient φ x - w x))) := by
        rw [gψ, inner_add_right, real_inner_smul_right, real_inner_smul_right, inner_sub_right]; ring
      have Gn : 0 ≤ G x := mul_nonneg (by positivity) (Set.indicator_nonneg (fun _ _ => D.e0 _) x)
      have Fn : 0 ≤ F x := by
        apply Set.indicator_nonneg
        intro y _
        have := N_nn ha (t0 y)
        have := D.s0 R
        positivity
      have l3 : -((φ x - m) * inner ℝ (A x) (gradient η x)) ≤ G x + F x := by
        by_cases hx : x ∈ ball (0 : Space) R
        · rw [gin x hx, inner_zero_right, mul_zero, neg_zero]; exact add_nonneg Gn Fn
        by_cases hy : x ∈ ball (0 : Space) (2 * R)
        · have hx' : R ≤ ‖x‖ := by simpa using hx
          have f1 := D.far R x l (|φ x - m| / (2 * R)) hR hx' hl hl1 (t0 x)
          have eG : G x = 40 * d * C0 / l * e x := by
            change _ * (ball (0 : Space) R)ᶜ.indicator e x = _
            rw [Set.indicator_of_mem (show x ∈ (ball (0 : Space) R)ᶜ from hx)]
          have eF : F x = 4 * d * C0 * l * (N a (|φ x - m| / (2 * R)) + σ R * (|φ x - m| / (2 * R)) ^ 2) := Set.indicator_of_mem hy _
          rw [eG, eF]
          calc -((φ x - m) * inner ℝ (A x) (gradient η x)) ≤ |φ x - m| * (‖A x‖ * ‖gradient η x‖) := by
                apply (neg_le_abs _).trans
                rw [abs_mul]
                exact mul_le_mul_of_nonneg_left (abs_real_inner_le_norm _ _) (abs_nonneg _)
            _ ≤ |φ x - m| * (‖A x‖ * (C0 / R)) := by gcongr; exact gle x
            _ = 2 * C0 * (‖A x‖ * (|φ x - m| / (2 * R))) := by field_simp
            _ ≤ 2 * C0 * _ := mul_le_mul_of_nonneg_left f1 (by positivity)
            _ = _ := by ring
        · rw [(gout x hy).2, inner_zero_right, mul_zero, neg_zero]; exact add_nonneg Gn Fn
      have l4 : -(η x * inner ℝ (A x) (gradient φ x - w x)) ≤ H x := by
        by_cases hy : x ∈ ball (0 : Space) (2 * R)
        · have eH : H x = 2 * d * δ * ‖w x‖ ^ 2 + 2 * d / δ * ‖gradient φ x - w x‖ ^ 2 := Set.indicator_of_mem hy _
          rw [eH]
          have y1 := young_sq (q := ‖gradient φ x - w x‖) (t := ‖w x‖) hδ
          have y2 : 0 ≤ ‖gradient φ x - w x‖ * ‖w x‖ := by positivity
          calc -(η x * inner ℝ (A x) (gradient φ x - w x)) ≤ 1 * (‖A x‖ * ‖gradient φ x - w x‖) := by
                apply (neg_le_abs _).trans
                rw [abs_mul, abs_of_nonneg (η0 x)]
                exact mul_le_mul (η1 x) (abs_real_inner_le_norm _ _) (abs_nonneg _) zero_le_one
            _ ≤ 1 * (2 * d * ‖w x‖ * ‖gradient φ x - w x‖) := by gcongr; exact D.up x
            _ = 2 * d * (‖gradient φ x - w x‖ * ‖w x‖) := by ring
            _ ≤ 2 * d * (1 / δ * ‖gradient φ x - w x‖ ^ 2 + δ * ‖w x‖ ^ 2) := mul_le_mul_of_nonneg_left (by linarith) (by positivity)
            _ = _ := by ring
        · have eH : H x = 0 := Set.indicator_of_notMem hy _
          rw [(gout x hy).1, eH, zero_mul, neg_zero]
      rw [l2] at l1
      linarith
    have I := integral_mono iL (iψ.add (iG.add (iF.add iH))) pt
    simp only [Pi.add_apply] at I
    have iFH : Integrable (fun x => F x + H x) volume := iF.add iH
    have iGFH : Integrable (fun x => G x + (F x + H x)) volume := iG.add iFH
    rw [integral_add iψ iGFH, integral_add iG iFH, integral_add iF iH, zψ, integral_indicator measurableSet_ball] at I
    have vG : (∫ x, G x) = 40 * d * C0 / l * T := by
      change (∫ x, 40 * d * C0 / l * (ball (0 : Space) R)ᶜ.indicator e x) = _
      rw [integral_const_mul, integral_indicator measurableSet_ball.compl]
    have vF : (∫ x, F x) ≤ 4 * d * C0 * l * (C * (320 * E + 8 * W + 10)) := by
      change (∫ x, (ball (0 : Space) (2 * R)).indicator _ x) ≤ _
      rw [integral_indicator measurableSet_ball, integral_const_mul]
      exact mul_le_mul_of_nonneg_left (hm.trans (mul_le_mul_of_nonneg_left b1 hC.le)) (by positivity)
    have vH : (∫ x, H x) ≤ 2 * d * (W2 + 1) * δ := by
      change (∫ x, (ball (0 : Space) (2 * R)).indicator _ x) ≤ _
      rw [integral_indicator measurableSet_ball, integral_add ((D.sq _).const_mul _) (i3.const_mul _), integral_const_mul, integral_const_mul]
      have h1 := mul_le_mul_of_nonneg_left hφ.le (show 0 ≤ 2 * d / δ by positivity)
      have h2 : 2 * d / δ * δ ^ 2 = 2 * d * δ := by field_simp
      rw [h2] at h1
      linarith
    have h3 : 40 * d * C0 / l * T = 40 * d * C0 * (1 / l * T) := by ring
    linarith
  -- δ to zero
  have lim : (∫ x in ball (0 : Space) R, inner ℝ (A x) (w x)) ≤
      40 * d * C0 * (1 / l * T) + 4 * d * C0 * l * (C * (320 * E + 8 * W + 10)) := by
    have ht : Tendsto (fun δ : ℝ => 40 * d * C0 * (1 / l * T) + 4 * d * C0 * l * (C * (320 * E + 8 * W + 10)) + 2 * d * (W2 + 1) * δ) (𝓝[>] 0)
        (𝓝 (40 * d * C0 * (1 / l * T) + 4 * d * C0 * l * (C * (320 * E + 8 * W + 10)) + 2 * d * (W2 + 1) * 0)) :=
      ((tendsto_id.const_mul _).const_add _).mono_left nhdsWithin_le_nhds
    rw [mul_zero, add_zero] at ht
    apply ge_of_tendsto ht
    filter_upwards [Ioc_mem_nhdsGT (zero_lt_one' ℝ)] with δ hδ using key δ hδ.1 hδ.2
  have u1 : 0 ≤ 40 * d * C0 * l := by positivity
  have u2 : 0 ≤ 4 * d * C0 * (C * (320 * E + 8 * W + 10)) * (1 / l * T) := by positivity
  nlinarith only [lim, u1, u2]

/-- the product of the two differences integrates to zero on every ball -/
lemma zero {a d R1 : ℝ} {σ : ℝ → ℝ} {w A : Space → Space} {e : Space → ℝ} (D : Data a d R1 σ w A e) (hP : ModularPoincare) (n : ℕ) :
    (∫ x in ball (0 : Space) n, inner ℝ (A x) (w x)) ≤ 0 := by
  obtain ⟨B, hB, h⟩ := step D hP
  have iL : ∀ R : ℝ, IntegrableOn (fun x => inner ℝ (A x) (w x)) (ball (0 : Space) R) volume := by
    intro R
    apply ((D.sq R).const_mul (2 * d)).mono' (D.mA.inner D.mw).restrict
    refine Eventually.of_forall fun x => ?_
    apply (norm_inner_le_norm (𝕜 := ℝ) (A x) (w x)).trans
    nlinarith [mul_le_mul_of_nonneg_right (D.up x) (norm_nonneg (w x))]
  have tail : Tendsto (fun k : ℕ => ∫ x in (ball (0 : Space) k)ᶜ, e x) atTop (𝓝 0) := by
    have hI : (⋂ k : ℕ, (ball (0 : Space) k)ᶜ) = ∅ := by
      ext x
      simp only [Set.mem_iInter, Set.mem_compl_iff, mem_ball_zero_iff, Set.mem_empty_iff_false, iff_false, not_forall, not_not]
      exact exists_nat_gt ‖x‖
    have := tendsto_setIntegral_of_antitone (μ := volume) (f := e) (s := fun k : ℕ => (ball (0 : Space) k)ᶜ)
      (fun k => measurableSet_ball.compl) (fun i j hij => Set.compl_subset_compl.2 (ball_subset_ball (by exact_mod_cast hij)))
      ⟨0, D.ie.integrableOn⟩
    rwa [hI, setIntegral_empty] at this
  have hl : ∀ l : ℝ, 0 < l → l ≤ 1 → (∫ x in ball (0 : Space) n, inner ℝ (A x) (w x)) ≤ B * l := by
    intro l h0 h1
    have ht := ((tail.const_mul (1 / l)).add_const l).const_mul B
    rw [mul_zero, zero_add] at ht
    apply ge_of_tendsto ht
    obtain ⟨k0, hk0⟩ := exists_nat_ge R1
    filter_upwards [eventually_ge_atTop (max k0 n)] with k hk
    have a1 : (k0 : ℝ) ≤ k := by exact_mod_cast (le_max_left _ _).trans hk
    have a2 : (n : ℝ) ≤ k := by exact_mod_cast (le_max_right _ _).trans hk
    exact (setIntegral_mono_set (iL k) (Eventually.of_forall D.pos) (Eventually.of_forall (ball_subset_ball a2))).trans (h k l (hk0.trans a1) h0 h1)
  have ht : Tendsto (fun l : ℝ => B * l) (𝓝[>] 0) (𝓝 (B * 0)) := (tendsto_id.const_mul B).mono_left nhdsWithin_le_nhds
  rw [mul_zero] at ht
  apply ge_of_tendsto ht
  filter_upwards [Ioc_mem_nhdsGT (zero_lt_one' ℝ)] with l hl' using hl l hl'.1 hl'.2

/-- U from P and M -/
theorem uniqueCore (hP : FEX2.ModularPoincare) (hM : FEX2.SmoothApprox) (K : SOB1.Coef) : FEX2.UniqueCore K := by
  intro f g1 g2 p s R1 hp hR1 s0 sa sd ps ⟨u1, P1⟩ ⟨u2, P2⟩ S1 S2 E1 E2
  have ha := K.a0_pos
  have hc := K.c_pos
  have hpm : AEStronglyMeasurable p volume := hp.aestronglyMeasurable
  have q1m := P1.meas_g.sub hpm
  have q2m := P2.meas_g.sub hpm
  have e1 := (Spine4.S2b.formB_bregman_integrable_iff volume K hpm q1m).1 E1
  have e2 := (Spine4.S2b.formB_bregman_integrable_iff volume K hpm q2m).1 E2
  have Pw := pot_sub P1 P2
  let e := fun x => den K.a0 ‖p x‖ ‖g1 x - p x‖ ‖g2 x - p x‖
  have wQ : ∀ x, ‖g1 x - g2 x‖ ≤ ‖g1 x - p x‖ + ‖g2 x - p x‖ := fun x => by
    have := norm_sub_le (g1 x - p x) (g2 x - p x)
    rwa [sub_sub_sub_cancel_right] at this
  have dp : ∀ x, mu K.a0 ‖p x‖ * (‖g1 x - p x‖ + ‖g2 x - p x‖) ^ 2 + N K.a0 (‖g1 x - p x‖ + ‖g2 x - p x‖) ≤ 10 * e x := fun x =>
    den_pt ha (norm_nonneg _) (norm_nonneg _) (norm_nonneg _)
  have low : ∀ x, K.c / K.a0 ^ 2 * N K.a0 ‖g1 x - g2 x‖ ≤ inner ℝ (K.Df (g1 x) - K.Df (g2 x)) (g1 x - g2 x) := fun x =>
    Spine4.S2b.formB_flux_lower K (g1 x) (g2 x)
  have D : Data K.a0 (2 * K.c / K.a0 ^ 2) R1 (fun r => mu K.a0 (s r)) (fun x => g1 x - g2 x) (fun x => K.Df (g1 x) - K.Df (g2 x)) e :=
    { ha := ha
      hd := by positivity
      hR1 := hR1
      mw := Pw.meas_g
      mA := (K.Df_continuous.comp_aestronglyMeasurable P1.meas_g).sub (K.Df_continuous.comp_aestronglyMeasurable P2.meas_g)
      ie := e1.add e2
      e0 := fun x => den_nn ha (norm_nonneg _) (norm_nonneg _) (norm_nonneg _)
      sq := Pw.sq_g
      s0 := fun r => mu_nn ha (s0 r)
      s1 := fun r => mu_le_one ha (s0 r)
      up := fun x => by
        have h1 := mu_le_one ha (add_nonneg (norm_nonneg (g1 x)) (norm_nonneg (g2 x)))
        have h2 : 0 ≤ 2 * (2 * K.c / K.a0 ^ 2) := by positivity
        exact (flux_upper K _ _).trans (mul_le_mul_of_nonneg_right (mul_le_of_le_one_right h2 h1) (norm_nonneg _))
      pos := fun x => (mul_nonneg (by positivity) (N_nn ha (norm_nonneg _))).trans (low x)
      far := by
        intro R x l t hR hx hl hl1 ht
        have hn := norm_nonneg (p x)
        have hS : ‖g1 x‖ + ‖g2 x‖ ≤ 2 * ‖p x‖ + (‖g1 x - p x‖ + ‖g2 x - p x‖) := by
          have h1 := norm_add_le (p x) (g1 x - p x)
          have h2 := norm_add_le (p x) (g2 x - p x)
          rw [add_sub_cancel] at h1 h2
          linarith
        have r1 := ring_pt ha hl hl1 (add_nonneg (norm_nonneg (g1 x)) (norm_nonneg (g2 x))) hn
          (add_nonneg (norm_nonneg (g1 x - p x)) (norm_nonneg (g2 x - p x))) ht hS
        have m0 := mu_nn ha (add_nonneg (norm_nonneg (g1 x)) (norm_nonneg (g2 x)))
        have hm : mu K.a0 ‖p x‖ ≤ mu K.a0 (s R) := by
          rw [ps x (hR.trans hx)]
          exact mu_mono ha (s0 _) (sa hR (hR.trans hx) hx)
        have r2 := mul_le_mul_of_nonneg_left (dp x) (show 0 ≤ 1 / l by positivity)
        have r3 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hm (sq_nonneg t)) hl.le
        have r4 : mu K.a0 (‖g1 x‖ + ‖g2 x‖) * ‖g1 x - g2 x‖ * t ≤ 10 / l * e x + l * (N K.a0 t + mu K.a0 (s R) * t ^ 2) := by
          have r5 : mu K.a0 (‖g1 x‖ + ‖g2 x‖) * ‖g1 x - g2 x‖ * t ≤ mu K.a0 (‖g1 x‖ + ‖g2 x‖) * (‖g1 x - p x‖ + ‖g2 x - p x‖) * t := by
            gcongr; exact wQ x
          have r6 : 10 / l * e x = 1 / l * (10 * e x) := by ring
          rw [r6]; linarith
        have r7 := mul_le_mul_of_nonneg_right (flux_upper K (g1 x) (g2 x)) ht
        have r8 := mul_le_mul_of_nonneg_left r4 (show 0 ≤ 2 * (2 * K.c / K.a0 ^ 2) by positivity)
        apply r7.trans
        apply le_trans (le_of_eq _) r8
        ring
      near := by
        intro R x hR hx
        have hw0 := norm_nonneg (g1 x - g2 x)
        have n1 := N_mono ha hw0 (wQ x)
        have n2 := pow_le_pow_left₀ hw0 (wQ x) 2
        have n0 := N_nn ha (add_nonneg (norm_nonneg (g1 x - p x)) (norm_nonneg (g2 x - p x)))
        have he := dp x
        have m0 := mu_nn ha (norm_nonneg (p x))
        have q0 := mul_nonneg m0 (sq_nonneg (‖g1 x - p x‖ + ‖g2 x - p x‖))
        have R0 : 0 < R := hR1.trans_le hR
        by_cases hx1 : x ∈ ball (0 : Space) R1
        · rw [Set.indicator_of_mem hx1]
          have := mul_le_mul_of_nonneg_right (mu_le_one ha (s0 R)) (sq_nonneg ‖g1 x - g2 x‖)
          linarith
        · have hx' : R1 ≤ ‖x‖ := by simpa using hx1
          rw [Set.indicator_of_notMem hx1]
          have hm : mu K.a0 (s R) ≤ 4 * mu K.a0 ‖p x‖ := by
            rw [ps x hx']
            refine (mu_mono ha (s0 R) ?_).trans (mu_four ha (s0 _))
            have h2 := sa hx' (show R1 ≤ 2 * R by linarith) hx.le
            linarith [sd R hR]
          have m1 := mul_le_mul hm n2 (sq_nonneg _) (by positivity)
          linarith
      test := by
        intro ψ hψ
        obtain ⟨a1, b1⟩ := S1 ψ hψ
        obtain ⟨a2, b2⟩ := S2 ψ hψ
        simp only [inner_sub_left]
        exact ⟨a1.sub a2, by rw [integral_sub a1 a2, b1, b2, sub_self]⟩
      approx := by
        intro R ε hε
        obtain ⟨φ, h1, -, h3⟩ := hM _ _ Pw R ε hε
        exact ⟨φ, h1, h3⟩ }
  have ball0 : ∀ n : ℕ, ∀ᵐ x ∂(volume.restrict (ball (0 : Space) n)), g1 x = g2 x := by
    intro n
    have z := zero D hP n
    have iL : IntegrableOn (fun x => inner ℝ (K.Df (g1 x) - K.Df (g2 x)) (g1 x - g2 x)) (ball (0 : Space) n) volume := by
      apply ((D.sq n).const_mul (2 * (2 * K.c / K.a0 ^ 2))).mono' (D.mA.inner D.mw).restrict
      refine Eventually.of_forall fun x => ?_
      apply (norm_inner_le_norm (𝕜 := ℝ) (K.Df (g1 x) - K.Df (g2 x)) (g1 x - g2 x)).trans
      nlinarith [mul_le_mul_of_nonneg_right (D.up x) (norm_nonneg (g1 x - g2 x))]
    have z' := le_antisymm z (integral_nonneg D.pos)
    have h0 := (integral_eq_zero_iff_of_nonneg D.pos iL).1 z'
    filter_upwards [h0] with x hx
    have l := low x
    rw [show inner ℝ (K.Df (g1 x) - K.Df (g2 x)) (g1 x - g2 x) = 0 from hx] at l
    by_contra hne
    have hpos : 0 < ‖g1 x - g2 x‖ := norm_pos_iff.2 (sub_ne_zero.2 hne)
    have : 0 < K.c / K.a0 ^ 2 * N K.a0 ‖g1 x - g2 x‖ := by unfold N; positivity
    linarith
  have hU : (⋃ n : ℕ, ball (0 : Space) n) = Set.univ := by
    ext x
    simp only [Set.mem_iUnion, mem_ball_zero_iff, Set.mem_univ, iff_true]
    exact exists_nat_gt ‖x‖
  have := (ae_restrict_iUnion_iff (μ := volume) (fun n : ℕ => ball (0 : Space) n) fun x => g1 x = g2 x).2 ball0
  rwa [hU, Measure.restrict_univ] at this
end FEX2.U

#print axioms FEX2.U.uniqueCore
