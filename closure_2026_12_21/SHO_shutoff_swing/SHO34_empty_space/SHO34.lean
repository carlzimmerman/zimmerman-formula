import Mathlib

/-!
# SHO34: what a global constraint, or a logarithm, can say about the weight of empty space

Premises are explicit hypotheses.  Lean certifies that conclusions follow from premises.  It does not certify the premises.
V = vacuum constant in units of a0, kappa^2 = 8 pi / V.  S = set of states (points of spacetime); A = normalised average over S.
-/

open Filter Topology

noncomputable section
namespace SHO34

/-! ## A. Global constraints -/

/-- A normalised average: linear, monotone, average of 1 is 1. The weight (volume, field energy, cold component) is inside A. -/
structure Avg (S : Type*) where
  A : (S → ℝ) →ₗ[ℝ] ℝ
  one : A (fun _ => 1) = 1
  mono : ∀ f g : S → ℝ, (∀ s, f s ≤ g s) → A f ≤ A g

variable {S : Type*}

theorem Avg.const (m : Avg S) (k : ℝ) : m.A (fun _ => k) = k := by
  have h : (fun _ : S => k) = k • (fun _ : S => (1:ℝ)) := by ext; simp
  rw [h, map_smul, m.one]; simp

theorem Avg.affine (m : Avg S) (k : ℝ) (f : S → ℝ) : m.A (fun s => k + f s) = k + m.A f := by
  have h : (fun s => k + f s) = (fun _ => k) + f := rfl
  rw [h, map_add, m.const]

/-- Constraint <alpha V + C + f> = 0, alpha not zero: V is fixed by the average of f and by the pure number C. -/
theorem constraint_fixes_V (m : Avg S) {al C V : ℝ} (f : S → ℝ) (h : al ≠ 0) :
    m.A (fun s => al * V + C + f s) = 0 ↔ V = -(C + m.A f) / al := by
  rw [m.affine, eq_div_iff h]; constructor <;> intro h1 <;> linarith

/-- alpha = 0: the constraint does not see V. -/
theorem constraint_blind (m : Avg S) {C : ℝ} (f : S → ℝ) (V W : ℝ) :
    m.A (fun s => 0 * V + C + f s) = 0 ↔ m.A (fun s => 0 * W + C + f s) = 0 := by simp

/-- The pure number C is worth every kappa: same average, same law, any kappa > 0. -/
theorem constant_every_kappa (m : Avg S) {al : ℝ} (f : S → ℝ) {k : ℝ} (_hk : 0 < k) :
    ∃ C : ℝ, m.A (fun s => al * (8 * Real.pi / k ^ 2) + C + f s) = 0 := by
  refine ⟨-(al * (8 * Real.pi / k ^ 2)) - m.A f, ?_⟩
  rw [m.affine]; ring

/-- C = 0 and a source |f| <= eps everywhere: V is at most eps/|alpha|, so kappa^2 >= 8 pi |alpha| / eps. -/
theorem weak_field_bound (m : Avg S) {al V k eps : ℝ} (f : S → ℝ) (hal : al ≠ 0) (hk : 0 < k) (he : 0 < eps)
    (hf : ∀ s, |f s| ≤ eps) (hV : V = 8 * Real.pi / k ^ 2) (hc : m.A (fun s => al * V + 0 + f s) = 0) :
    8 * Real.pi * |al| / eps ≤ k ^ 2 := by
  have h1 : m.A f ≤ eps := by
    have := m.mono f (fun _ => eps) (fun s => (abs_le.mp (hf s)).2); rwa [m.const] at this
  have h2 : -eps ≤ m.A f := by
    have := m.mono (fun _ => -eps) f (fun s => (abs_le.mp (hf s)).1); rwa [m.const] at this
  rw [m.affine] at hc
  have h3 : |al * V| ≤ eps := by rw [abs_le]; constructor <;> linarith
  have hVp : 0 < V := by rw [hV]; positivity
  rw [abs_mul, abs_of_pos hVp, hV] at h3
  have hk2 : 0 < k ^ 2 := by positivity
  rw [div_le_iff₀ he]
  have h4 : |al| * (8 * Real.pi / k ^ 2) * k ^ 2 ≤ eps * k ^ 2 := mul_le_mul_of_nonneg_right h3 hk2.le
  have h5 : |al| * (8 * Real.pi / k ^ 2) * k ^ 2 = 8 * Real.pi * |al| := by field_simp
  linarith

/-- Sequestering (coefficient 1/4 of the averaged trace): trace = -rho + g with the law's part g averaging to less than the matter: negative energy. -/
theorem dust_average_negative (m : Avg S) (rho g : S → ℝ) (h : m.A g < m.A rho) :
    m.A (fun s => -rho s + g s) / 4 < 0 := by
  have e : (fun s => -rho s + g s) = -rho + g := rfl
  rw [e, map_add, map_neg]; linarith

/-- Matter thins out: its integral over the history grows at most like T (fixed mass times time), the four-volume at least like T^2
(true for expansion with matter alone, a^3 ~ T^2, and for exponential expansion).  Then the average goes to zero. -/
theorem matter_dilutes {I vol : ℝ → ℝ} {B q : ℝ} (hB : 0 ≤ B) (hq : 0 < q) (hI : ∀ T, 1 ≤ T → |I T| ≤ B * T)
    (hvol : ∀ T, 1 ≤ T → q * T ^ 2 ≤ vol T) : Tendsto (fun T => I T / vol T) atTop (𝓝 0) := by
  have hb : Tendsto (fun T : ℝ => (B / q) / T) atTop (𝓝 0) := tendsto_id.const_div_atTop (B / q)
  refine squeeze_zero_norm' ?_ hb
  filter_upwards [eventually_ge_atTop (1:ℝ)] with T hT
  have hT0 : 0 < T := by linarith
  have hv : 0 < q * T ^ 2 := by positivity
  rw [Real.norm_eq_abs, abs_div, abs_of_pos (hv.trans_le (hvol T hT))]
  calc |I T| / vol T ≤ (B * T) / (q * T ^ 2) := div_le_div₀ (by positivity) (hI T hT) hv (hvol T hT)
    _ = B / q / T := by field_simp

/-- **Main theorem A.**  Premises: V T solves <alpha V + C + f> = 0 on histories that end at T, alpha not zero; h0: the average of f over the history
goes to zero as T grows (see `matter_dilutes`).  Then (i) V tends to -C/alpha, the number the constraint assigns to empty space;
(ii) with C = 0 it tends to zero; (iii) every kappa > 0 is the limit for some C. -/
theorem global_constraint_dichotomy {al : ℝ} (hal : al ≠ 0) {I vol : ℝ → ℝ}
    (h0 : Tendsto (fun T => I T / vol T) atTop (𝓝 0)) :
    (∀ (C : ℝ) (V : ℝ → ℝ), (∀ T, al * V T + C + I T / vol T = 0) → Tendsto V atTop (𝓝 (-C / al))) ∧
    (∀ V : ℝ → ℝ, (∀ T, al * V T + 0 + I T / vol T = 0) → Tendsto V atTop (𝓝 0)) ∧
    (∀ k : ℝ, 0 < k → ∃ C : ℝ, ∀ V : ℝ → ℝ, (∀ T, al * V T + C + I T / vol T = 0) →
      Tendsto V atTop (𝓝 (8 * Real.pi / k ^ 2))) := by
  have main : ∀ (C : ℝ) (V : ℝ → ℝ), (∀ T, al * V T + C + I T / vol T = 0) → Tendsto V atTop (𝓝 (-C / al)) := by
    intro C V hV
    have e : V = fun T => (-C - I T / vol T) / al := by
      ext T; rw [eq_div_iff hal]; linarith [hV T]
    rw [e]
    have := (tendsto_const_nhds (x := -C)).sub h0
    simpa using this.div_const al
  refine ⟨main, ?_, ?_⟩
  · intro V hV; simpa using main 0 V hV
  · intro k _
    refine ⟨-(al * (8 * Real.pi / k ^ 2)), fun V hV => ?_⟩
    have := main _ V hV
    have e : - -(al * (8 * Real.pi / k ^ 2)) / al = 8 * Real.pi / k ^ 2 := by field_simp
    rwa [e] at this

/-- Any constraint O(V, state), linear or not.  If one V serves every history, the empty one (the average that sits at the empty state e) included,
then O(V, e) = 0: V is what the constraint assigns to empty space, and no cosmic datum enters. -/
theorem universal_is_empty_value (O : ℝ → S → ℝ) (e : S) (V : ℝ) (hist : Set (Avg S)) (m0 : Avg S) (hm0 : m0 ∈ hist)
    (hdelta : ∀ f : S → ℝ, m0.A f = f e) (h : ∀ m ∈ hist, m.A (O V) = 0) : O V e = 0 := by
  rw [← hdelta (O V)]; exact h m0 hm0

/-- Horizon volume.  With P <= L x the static-patch average gives V <= 4 L sqrt(V/3); then V <= 16 L^2/3 and kappa^2 >= 3 pi/(2 L^2). -/
theorem horizon_volume_bound {V L k : ℝ} (hV : 0 < V) (hL : 0 < L) (hk : 0 < k) (h : V ≤ 4 * L * Real.sqrt (V / 3))
    (hkV : k ^ 2 * V = 8 * Real.pi) : V ≤ 16 * L ^ 2 / 3 ∧ 3 * Real.pi / (2 * L ^ 2) ≤ k ^ 2 := by
  have hs : Real.sqrt (V / 3) ^ 2 = V / 3 := Real.sq_sqrt (by positivity)
  have hs0 : 0 ≤ Real.sqrt (V / 3) := Real.sqrt_nonneg _
  have h1 : V ^ 2 ≤ (4 * L * Real.sqrt (V / 3)) ^ 2 := pow_le_pow_left₀ hV.le h 2
  have h2 : (4 * L * Real.sqrt (V / 3)) ^ 2 = 16 * L ^ 2 / 3 * V := by rw [mul_pow, hs]; ring
  have h3 : V ≤ 16 * L ^ 2 / 3 := by
    rw [h2, pow_two] at h1; exact le_of_mul_le_mul_right h1 hV
  refine ⟨h3, ?_⟩
  rw [div_le_iff₀ (by positivity)]
  have h4 : k ^ 2 * V ≤ k ^ 2 * (16 * L ^ 2 / 3) := mul_le_mul_of_nonneg_left h3 (by positivity)
  nlinarith

/-! ## B. Logarithms -/

/-- **Main theorem B.**  A hidden sector in its ground state, coupled to X = (pull)^2 linearly: every trial state s has energy a s + b s X, and the
state chosen at X has the least.  Then mu = b falls or stays as X grows. -/
theorem ground_state_mu_falls {St : Type*} (a b : St → ℝ) {X1 X2 : ℝ} (hX : X1 < X2) (s1 s2 : St)
    (h1 : ∀ s, a s1 + b s1 * X1 ≤ a s + b s * X1) (h2 : ∀ s, a s2 + b s2 * X2 ≤ a s + b s * X2) : b s2 ≤ b s1 := by
  have e1 := h1 s2
  have e2 := h2 s1
  by_contra hc
  push Not at hc
  nlinarith [mul_pos (sub_pos.mpr hc) (sub_pos.mpr hX)]

/-- Scale-invariant potential with one log.  -/
def U (u0 B x : ℝ) : ℝ := x ^ 4 * (u0 + B * Real.log x)

theorem U_deriv (u0 B : ℝ) {x : ℝ} (hx : 0 < x) : HasDerivAt (U u0 B) (x ^ 3 * (4 * (u0 + B * Real.log x) + B)) x := by
  have h := (hasDerivAt_pow 4 x).mul (((Real.hasDerivAt_log hx.ne').const_mul B).const_add u0)
  refine h.congr_deriv ?_
  field_simp; ring

theorem U_deriv2 (u0 B : ℝ) {x : ℝ} (hx : 0 < x) :
    HasDerivAt (fun y => y ^ 3 * (4 * (u0 + B * Real.log y) + B)) (x ^ 2 * (12 * (u0 + B * Real.log x) + 7 * B)) x := by
  have h := (hasDerivAt_pow 3 x).mul ((((Real.hasDerivAt_log hx.ne').const_mul B).const_add u0).const_mul 4 |>.add_const B)
  refine h.congr_deriv ?_
  field_simp; ring

/-- Stationary point with positive curvature: the energy there is negative.  Scale symmetry does weigh empty space, with the wrong sign. -/
theorem log_vacuum_wrong_sign {u0 B x : ℝ} (hx : 0 < x) (hs : x ^ 3 * (4 * (u0 + B * Real.log x) + B) = 0)
    (hc : 0 < x ^ 2 * (12 * (u0 + B * Real.log x) + 7 * B)) : U u0 B x < 0 := by
  have h1 : 4 * (u0 + B * Real.log x) + B = 0 := (mul_eq_zero.mp hs).resolve_left (by positivity)
  have h2 : 0 < 12 * (u0 + B * Real.log x) + 7 * B := (mul_pos_iff_of_pos_left (by positivity)).mp hc
  have h3 : u0 + B * Real.log x < 0 := by linarith
  exact mul_neg_of_pos_of_neg (by positivity) h3

/-- One scale Lam for both: a0 = ca Lam^2/M, rho = cr Lam^4, G = 1/(8 pi M^2), c = 1.  kappa^2 = a0^2/(G rho) = 8 pi ca^2/cr: Lam and its log drop out. -/
theorem one_scale_log_drops {Lam M ca cr : ℝ} (hL : 0 < Lam) (hM : 0 < M) (hc : 0 < cr) :
    (ca * Lam ^ 2 / M) ^ 2 / (1 / (8 * Real.pi * M ^ 2) * (cr * Lam ^ 4)) = 8 * Real.pi * ca ^ 2 / cr := by
  have := Real.pi_pos
  field_simp

/-- With ca = alpha^3 (coupling of the medium to matter), every kappa > 0 occurs for some alpha > 0. -/
theorem one_scale_every_kappa {cr k : ℝ} (hc : 0 < cr) (hk : 0 < k) :
    ∃ al : ℝ, 0 < al ∧ 8 * Real.pi * (al ^ 3) ^ 2 / cr = k ^ 2 := by
  have hp := Real.pi_pos
  have hq : 0 < k ^ 2 * cr / (8 * Real.pi) := by positivity
  refine ⟨(k ^ 2 * cr / (8 * Real.pi)) ^ ((1:ℝ) / 6), Real.rpow_pos_of_pos hq _, ?_⟩
  have h6 : (((k ^ 2 * cr / (8 * Real.pi)) ^ ((1:ℝ) / 6)) ^ 3) ^ 2 = k ^ 2 * cr / (8 * Real.pi) := by
    rw [← pow_mul, ← Real.rpow_natCast, ← Real.rpow_mul hq.le]; norm_num
  rw [h6]; field_simp

/-- V = b L with L the log of the Planck acceleration over a0: every kappa occurs for some b > 0. -/
theorem log_every_kappa {L k : ℝ} (hL : 0 < L) (hk : 0 < k) : ∃ b : ℝ, 0 < b ∧ 8 * Real.pi / (b * L) = k ^ 2 := by
  have hp := Real.pi_pos
  exact ⟨8 * Real.pi / (k ^ 2 * L), by positivity, by field_simp⟩

/-- Sequestering and a hidden scale together: the hidden vacuum energy K drops out of trace minus average. -/
theorem sequester_removes_hidden (m : Avg S) (t : S → ℝ) (K : ℝ) (s : S) :
    (K + t s) - m.A (fun r => K + t r) = t s - m.A t := by rw [m.affine]; ring

end SHO34

#print axioms SHO34.Avg.const
#print axioms SHO34.Avg.affine
#print axioms SHO34.constraint_fixes_V
#print axioms SHO34.constraint_blind
#print axioms SHO34.constant_every_kappa
#print axioms SHO34.weak_field_bound
#print axioms SHO34.dust_average_negative
#print axioms SHO34.matter_dilutes
#print axioms SHO34.global_constraint_dichotomy
#print axioms SHO34.universal_is_empty_value
#print axioms SHO34.horizon_volume_bound
#print axioms SHO34.ground_state_mu_falls
#print axioms SHO34.U_deriv
#print axioms SHO34.U_deriv2
#print axioms SHO34.log_vacuum_wrong_sign
#print axioms SHO34.one_scale_log_drops
#print axioms SHO34.one_scale_every_kappa
#print axioms SHO34.log_every_kappa
#print axioms SHO34.sequester_removes_hidden
