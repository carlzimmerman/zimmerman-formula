import LES1_Place
import LES1_Gravity
/-! LES1: the altered statements F1 to F4 are false. -/
open MeasureTheory Set
open scoped ContDiff RealInnerProductSpace
namespace LES1
open LCC1 LCC1.Par

/-- a unit vector and one across it -/
noncomputable def e1 : Space := EuclideanSpace.single 0 1
noncomputable def e2 : Space := EuclideanSpace.single 1 1
lemma n1 : ‖e1‖ = 1 := by simp [e1]
lemma n2 : ‖e2‖ = 1 := by simp [e2]
lemma o12 : ⟪e1, e2⟫ = 0 := by simp [e1, e2, EuclideanSpace.inner_single_left]

/-- at the edge itself, a small change across the flux costs no more than m allows -/
lemma across (c : Par) (h1 : c.D0 < 1) : ∃ p : ℝ, 0 < p ∧ c.slope p = c.edge ∧
    ∀ t : ℝ, gap c (p • e1) (t • e2) ≤ 2 * Real.pi * c.G * stiff c * t ^ 2 + c.K / (4 * p ^ 2) * t ^ 4 := by
  have q : 0 < 1 - c.D0 := by linarith
  have ha := c.ha
  set E := c.D0 / (1 - c.D0) with hE
  have E0 : 0 < E := div_pos c.h0 q
  have ed : c.edge = c.a0 * E := by rw [hE]; unfold Par.edge; ring
  set D := flux c.D0 c.eps E with hD
  have D1 : D = c.D0 + c.eps * E := by rw [hD, flux_above c h1 le_rfl, hE, share_edge h1]
  have Dm : stiff c * D = E := by
    rw [D1, stiff, hE]; have := den_pos c h1; field_simp
  have Dp : 0 < D := by rw [D1]; have := c.h0; have := c.he; positivity
  set p := D / c.k with hp
  have kp := c.k_pos
  have p0 : 0 < p := div_pos Dp kp
  have kpD : c.k * p = D := by rw [hp]; field_simp
  have s : c.slope p = c.edge := by
    have : c.slope p / c.a0 = E := push_unique c.he (c.spec p) ⟨E0.le, fun z => absurd z E0.ne', fun _ => kpD⟩
    rw [ed, ← this]; field_simp
  refine ⟨p, p0, s, fun t => ?_⟩
  have o : ⟪p • e1, t • e2⟫ = 0 := by rw [real_inner_smul_left, real_inner_smul_right, o12]; ring
  have np : ‖p • e1‖ = p := by rw [norm_smul, n1, mul_one, Real.norm_of_nonneg p0.le]
  have nt : ‖t • e2‖ ^ 2 = t ^ 2 := by rw [norm_smul, n2, mul_one, Real.norm_eq_abs, sq_abs]
  set r := ‖p • e1 + t • e2‖ with hr
  have r2 : r ^ 2 = p ^ 2 + t ^ 2 := by rw [hr, norm_add_sq_real, o, np, nt]; ring
  have r0 : 0 ≤ r := norm_nonneg _
  have rp : p ≤ r := by nlinarith [sq_nonneg t]
  have rd : r - p ≤ t ^ 2 / (2 * p) := by rw [le_div_iff₀ (by positivity)]; nlinarith
  have wz : ⟪c.w (p • e1), t • e2⟫ = 0 := by
    have := c.inner_w (p • e1) (t • e2); rw [o, mul_zero, np] at this; exact (mul_eq_zero.1 this).resolve_left p0.ne'
  have tg : c.W r - c.W p ≤ c.slope r * (r - p) := by have := c.W_tangent (r := r) (s := p); linarith
  have sr := (c.slope_step rp).2
  have K0 := c.K_pos
  unfold gap; rw [wz, np, sub_zero, ← hr]
  have kE : c.slope p = 4 * Real.pi * c.G * stiff c * p := by
    rw [s, ed, ← Dm, ← kpD]; unfold Par.k; field_simp
  have d0 : 0 ≤ r - p := by linarith
  calc c.W r - c.W p ≤ c.slope r * (r - p) := tg
    _ ≤ (c.slope p + c.K * (r - p)) * (r - p) := mul_le_mul_of_nonneg_right (by linarith) d0
    _ ≤ (c.slope p + c.K * (t ^ 2 / (2 * p))) * (t ^ 2 / (2 * p)) := by
        have := c.slope_nonneg p; have : 0 ≤ t ^ 2 / (2 * p) := by positivity
        gcongr
    _ = _ := by rw [kE]; field_simp; ring

theorem not_f2 : ¬ F2 := by
  rintro ⟨c, d, h1, hd, h⟩
  obtain ⟨p, p0, hs, g⟩ := across c h1
  have G0 := c.hG; have K0 := c.K_pos; have pi0 := Real.pi_pos
  set M := c.K / (4 * p ^ 2) with hM
  have M0 : 0 < M := by positivity
  set A := 2 * Real.pi * c.G * d with hA
  have A0 : 0 < A := by positivity
  set t := Real.sqrt (A / (2 * M)) with ht
  have t2 : t ^ 2 = A / (2 * M) := Real.sq_sqrt (by positivity)
  have np : ‖p • e1‖ = p := by rw [norm_smul, n1, mul_one, Real.norm_of_nonneg p0.le]
  have nt : ‖t • e2‖ ^ 2 = t ^ 2 := by rw [norm_smul, n2, mul_one, Real.norm_eq_abs, sq_abs]
  have a := h (p • e1) (t • e2) (by rw [c.norm_w, np, hs])
  rw [nt] at a
  have b := a.trans (g t)
  have e4 : t ^ 4 = t ^ 2 * t ^ 2 := by ring
  have tp : 0 < t ^ 2 := by rw [t2]; positivity
  have : A * t ^ 2 ≤ M * t ^ 2 * t ^ 2 := by rw [hA]; rw [e4] at b; nlinarith
  have : A ≤ M * t ^ 2 := le_of_mul_le_mul_right (by linarith) tp
  rw [t2] at this
  have : M * (A / (2 * M)) = A / 2 := by field_simp
  linarith

theorem not_f3 : ¬ F3 := by
  intro h
  let c : Par := ⟨1, 1, 1 / 2, 1, one_pos, one_pos, by norm_num, one_pos⟩
  have h1 : c.D0 < 1 := by norm_num [c]
  have m : stiff c = 2 / 3 := by norm_num [stiff, c]
  refine not_f2 ⟨c, 1 / 3, h1, by norm_num, fun P Q hP => ?_⟩
  have := h c h1 P Q hP
  rw [m]; norm_num at this ⊢; exact this

/-- below the threshold the push has no energy -/
lemma W_low (c : Par) {p : ℝ} (h0 : 0 ≤ p) (h : c.k * p ≤ c.D0) : c.W p = 0 := by
  rw [Par.W, intervalIntegral.integral_congr (g := fun _ => 0)]
  · simp
  · intro s hs; rw [uIcc_of_le h0] at hs
    exact c.slope_low ((mul_le_mul_of_nonneg_left hs.2 c.k_pos.le).trans h)

theorem not_f1 : ¬ F1 := by
  intro h
  let c : Par := ⟨1, 1, 1 / 2, 1, one_pos, one_pos, by norm_num, one_pos⟩
  have h1 : c.D0 < 1 := by norm_num [c]
  set t := c.D0 / c.k with ht
  have t0 : 0 < t := div_pos c.h0 c.k_pos
  have kt : c.k * t = c.D0 := by rw [ht]; have := c.k_pos; field_simp
  have a := h c h1 0 (t • e1)
  have nt : ‖t • e1‖ = t := by rw [norm_smul, n1, mul_one, Real.norm_of_nonneg t0.le]
  rw [gap, zero_add, norm_zero, c.w_zero, inner_zero_left, nt, W_low c t0.le kt.le, c.W_zero] at a
  have := stiff_pos c h1; have := c.hG
  have : 0 < 2 * Real.pi * c.G * stiff c * t ^ 2 := by positivity
  linarith

/-- some test function is not flat -/
lemma bump : ∃ f : Space → ℝ, Test f ∧ 0 < ∫ x, ‖gradient f x‖ ^ 2 := by
  let b : ContDiffBump (0 : Space) := ⟨1, 2, one_pos, one_lt_two⟩
  have hb : Test (b : Space → ℝ) := ⟨b.contDiff, b.hasCompactSupport⟩
  refine ⟨b, hb, (integral_nonneg fun x => sq_nonneg _).lt_of_ne' fun z => ?_⟩
  have i : Integrable fun x => ‖gradient (b : Space → ℝ) x‖ ^ 2 := (grad_mem hb).integrable_norm_pow (by norm_num)
  have ae := (integral_eq_zero_iff_of_nonneg (fun x => sq_nonneg ‖gradient (b : Space → ℝ) x‖) i).1 z
  have g : (gradient (b : Space → ℝ)) = 0 := by
    refine Continuous.ae_eq_iff_eq volume hb.grad_cont continuous_const |>.1 ?_
    filter_upwards [ae] with x hx; simpa using hx
  have fd : ∀ x, fderiv ℝ (b : Space → ℝ) x = 0 := fun x => by
    have := congrFun g x; have n := grad_norm (b : Space → ℝ) x; rw [this] at n; simpa using n.symm
  have := is_const_of_fderiv_eq_zero hb.diff fd 0 (3 • e1)
  have u : b (0 : Space) = 1 := b.one_of_mem_closedBall (by simp [b])
  have v : b (3 • e1) = 0 := b.zero_of_le_dist (by rw [dist_zero_right, ← Nat.cast_smul_eq_nsmul ℝ, norm_smul, n1]; norm_num [b])
  rw [u, v] at this; exact one_ne_zero this

theorem not_f4 : ¬ F4 := by
  intro h
  let c : Par := ⟨1, 1, 1 / 2, 1 / 4, one_pos, one_pos, by norm_num, by norm_num⟩
  obtain ⟨f, hf, pos⟩ := bump
  obtain ⟨B, hB⟩ := hf.grad_supp.exists_bound_of_continuous hf.grad_cont
  have B0 : 0 ≤ B := (norm_nonneg _).trans (hB 0)
  have kp := c.k_pos
  set t := c.D0 / (c.k * (B + 1)) with ht
  have t0 : 0 < t := div_pos c.h0 (by positivity)
  set k := 4 * Real.pi * c.G with hk
  have k0 : 0 < k := four_pi c
  have h0 : Test (0 : Space → ℝ) := ⟨contDiff_const, HasCompactSupport.zero⟩
  have scale : ∀ s : ℝ, ∃ g : Space → ℝ, Test g ∧ gradient g = fun x => s • gradient f x := fun s => by
    refine ⟨fun x => (0 : Space → ℝ) x + s * f x, ⟨h0.1.add (contDiff_const.mul hf.1), h0.2.add hf.2.mul_left⟩, funext fun x => ?_⟩
    have : gradient (0 : Space → ℝ) x = 0 := gradient_const x (0:ℝ)
    rw [grad_add s (h0.diff x) (hf.diff x), this, zero_add]
  have sm : ∀ s : ℝ, MemLp (fun x => s • gradient f x) 2 := fun s => (grad_mem hf).const_smul s
  have an : Answer c (fun x => t • gradient f x) (fun x => (-(k * t)) • gradient f x) := by
    refine ⟨sm _, fun d hd => ?_, fun g hg => ?_⟩
    · obtain ⟨g, hg, e⟩ := scale (-(k * t))
      exact ⟨g, hg, by rw [e]; simpa using hd⟩
    · simp only [real_inner_smul_left, integral_const_mul]; ring
  have low : ∀ x, c.W ‖(0 : Space) + t • gradient f x‖ = 0 := fun x => by
    refine W_low c (norm_nonneg _) ?_
    rw [zero_add, norm_smul, Real.norm_of_nonneg t0.le]
    have : c.k * (t * ‖gradient f x‖) ≤ c.k * (t * (B + 1)) := by have := hB x; gcongr; linarith
    refine this.trans (le_of_eq ?_); rw [ht]; field_simp
  simp only [zero_add] at low
  have g0 : ∀ x : Space, gradient (fun _ : Space => (0:ℝ)) x = 0 := fun x => gradient_const x (0:ℝ)
  have a := h c (fun _ => 0) (fun _ => 0) (fun x => t • gradient f x) (fun x => (-(k * t)) • gradient f x) (by norm_num [c]) (by norm_num [c]) ⟨0, LipschitzWith.const _⟩
    measurable_const ⟨0, fun x => by simp⟩ (sm _) (hf.grad_supp.comp_left (g := fun v => t • v) (smul_zero _)) an (by simp [g0, c.w_zero])
  have s : ∀ x, ⟪t • gradient f x, (-(k * t)) • gradient f x⟫ = -(k * t * t) * ‖gradient f x‖ ^ 2 := fun x => by
    rw [real_inner_smul_left, real_inner_smul_right, real_inner_self_eq_norm_sq]; ring
  simp only [gain, low, norm_zero, c.W_zero, sub_zero, integral_zero, g0, inner_zero_right, zero_add, s, integral_const_mul] at a
  have : 0 < k * t * t * ∫ x, ‖gradient f x‖ ^ 2 := by positivity
  linarith

end LES1
