/-
FBC1: form B in one Lean file (2026-11-20). Folder closure_2026_11_20/FBC1_form_b_whole_theory_certificate.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Untracked (commit freeze until Gaia DR4).

WHAT THIS FILE IS. The algebra and calculus of the record's adopted form (form B) for a point mass or a round
system, with the clock's dust term off inside the halo (mu_K = 0) and no screening (gamma_L = 0), checked by
Lean 4 with Mathlib. Sources: rules 1 to 5 of closure_2026_11_13/CJ1_candidate_completion/COMPLETED_FORM.md,
the equations of fable52_push/EQ1_cold_dark_energy_equations/EQUATIONS.md, and the walls of
closure_2026_11_20/SLR1_second_law_requirements/REQUIREMENTS.md. Every statement below is proved; there is no
`sorry` and no added axiom.

WHAT IT CERTIFIES. Algebra, real analysis (limits, derivatives, monotonicity, uniqueness) and arithmetic.
WHAT IT DOES NOT CERTIFY. Physics. No data row, no label, no scorecard word. Not that nature obeys the rules.
  * kappa and X (the share, 5.41) are FITTED. They enter as arguments or as literals inside arithmetic;
    no theorem here derives either. K3 holds for every rho: the Friedmann match is an identity, not a test.
  * THE OPEN ITEM is not proved, and its mechanism is not even stated here. `StandingEndState` (section 9) is
    the OUTCOME a conversion would have to produce, written as a hypothesis. Z1 and Z3 say what follows IF a
    region's charge ends that way; Z2 says such a profile exists as a static shape; Z4 says what the action's
    own polarization law then asks of the clock outside it (the branch LFS1 ran as MU3; LFS1's verdict stands).
    The conversion itself (a flow of the action, a transition of finite width, the conserved current's
    interface condition, an equation for the clock behind a fold) is not formalised. On the record the flow
    does not reach the end state (COL1, CSD1, GCR1).
  * NOT IN THE FILE: the covariant field equations (E1) to (E6) of action (A) (Mathlib has no general
    relativity; sections 4 and 5 certify their weak-field static and expanding-background reductions), rule 1's
    field content, discs, external fields, the screening term gamma_L, and the missing sixth rule.
  * Section 8 is the arithmetic of the candidate sixth rule, which is NOT ADOPTED.
  * Wall W3 of SLR1 is a bound for any flow and any surface. Only its pointwise part (A2b) and the case of the
    law's halo around a point mass (P4d, P10a) are proved here; the Gauss step is not formalised.
  * Decimals certify only the arithmetic done on the quoted inputs, not that an input is right.

CONTENTS (86 theorems, and four private helper lemmas: sq_le_imp, sq_lt_imp, bracket_of_pi, cold_threshold_w0)
  1 The law (rule 4)                    L1 to L10   g^2 = g_N (a0 + g): existence, uniqueness, bounds, both limits
  2 The scale a0                        K1 to K8    a0 = kappa c sqrt(G rho_DE); Lambda and horizon forms; footings
  3 The halo of a round system (rule 5) P1 to P10   X(x), the amount at 60 r_M, the junction, the point-mass cap
  4 The law sector of action (A)        A1 to A7    Legendre pair, J, the stress identity
  5 The falling clock (rule 3)          C1 to C6    w(a), sound speed, the cold-by-z-3400 line, static-well dust
  6 Wall W1 as logic                    W1a to W1d
  7 Amount and the hot branch           B1, B2, R1
  8 The candidate sixth rule            J1 to J3    NOT ADOPTED
  9 The end state as a hypothesis       Z1 to Z4
-/
import Mathlib

open Real Filter Topology

namespace FBC1

/-! ## 0. Two order facts -/

private theorem sq_le_imp {s t : ℝ} (ht : 0 ≤ t) (h : s ^ 2 ≤ t ^ 2) : s ≤ t := by
  by_contra hlt
  have hlt' : t < s := not_le.mp hlt
  nlinarith [mul_pos (sub_pos.mpr hlt') (by linarith : (0:ℝ) < s + t)]

private theorem sq_lt_imp {s t : ℝ} (ht : 0 ≤ t) (h : s ^ 2 < t ^ 2) : s < t := by
  by_contra hlt
  have hlt' : t ≤ s := not_lt.mp hlt
  nlinarith [mul_nonneg (sub_nonneg.mpr hlt') (by linarith : (0:ℝ) ≤ s + t)]

/-! ## 1. The law (rule 4): g^2 / (a0 + g) = g_N -/

/-- Rule 4. The law's root: g = [g_N + sqrt(g_N^2 + 4 g_N a0)] / 2. -/
noncomputable def law (a0 gN : ℝ) : ℝ := (gN + sqrt (gN ^ 2 + 4 * gN * a0)) / 2

/-- The cold component's pull, g_c = g - g_N (EQ1 section 6). -/
noncomputable def pull (a0 gN : ℝ) : ℝ := law a0 gN - gN

/-- L1. The root solves the law. -/
theorem L1_law_solves (a0 gN : ℝ) (ha : 0 ≤ a0) (hg : 0 ≤ gN) :
    law a0 gN ^ 2 = gN * (a0 + law a0 gN) := by
  have hs : sqrt (gN ^ 2 + 4 * gN * a0) ^ 2 = gN ^ 2 + 4 * gN * a0 := sq_sqrt (by positivity)
  unfold law
  linear_combination (1 / 4) * hs

/-- L2. It is the only nonnegative solution. -/
theorem L2_law_unique (a0 gN g : ℝ) (ha : 0 < a0) (hgN : 0 < gN) (hg : 0 ≤ g)
    (h : g ^ 2 = gN * (a0 + g)) : g = law a0 gN := by
  have hD : 0 ≤ gN ^ 2 + 4 * gN * a0 := by positivity
  have hs : sqrt (gN ^ 2 + 4 * gN * a0) ^ 2 = gN ^ 2 + 4 * gN * a0 := sq_sqrt hD
  have hs0 : 0 ≤ sqrt (gN ^ 2 + 4 * gN * a0) := sqrt_nonneg _
  have hsg : gN < sqrt (gN ^ 2 + 4 * gN * a0) := by
    apply sq_lt_imp hs0
    rw [hs]
    nlinarith [mul_pos hgN ha]
  have hprod : (2 * g - gN - sqrt (gN ^ 2 + 4 * gN * a0))
      * (2 * g - gN + sqrt (gN ^ 2 + 4 * gN * a0)) = 0 := by
    linear_combination 4 * h - hs
  have hpos : 0 < 2 * g - gN + sqrt (gN ^ 2 + 4 * gN * a0) := by linarith
  have h0 := (mul_eq_zero.mp hprod).resolve_right hpos.ne'
  unfold law
  linarith

/-- L3a. No baryons, no field. -/
theorem L3_law_zero (a0 : ℝ) : law a0 0 = 0 := by
  unfold law
  simp

/-- L3b. -/
theorem L3_law_nonneg (a0 gN : ℝ) (hg : 0 ≤ gN) : 0 ≤ law a0 gN := by
  unfold law
  have := sqrt_nonneg (gN ^ 2 + 4 * gN * a0)
  linarith

/-- L3c. -/
theorem L3_law_pos (a0 gN : ℝ) (hg : 0 < gN) : 0 < law a0 gN := by
  unfold law
  have := sqrt_nonneg (gN ^ 2 + 4 * gN * a0)
  linarith

/-- L4a. The law never gives less than Newton. -/
theorem L4_newton_le_law (a0 gN : ℝ) (ha : 0 ≤ a0) (hg : 0 ≤ gN) : gN ≤ law a0 gN := by
  have hs : sqrt (gN ^ 2 + 4 * gN * a0) ^ 2 = gN ^ 2 + 4 * gN * a0 := sq_sqrt (by positivity)
  have h1 : gN ≤ sqrt (gN ^ 2 + 4 * gN * a0) := by
    apply sq_le_imp (sqrt_nonneg _)
    rw [hs]
    nlinarith [mul_nonneg hg ha]
  unfold law
  linarith

/-- L4b. And never as much as Newton plus a0. -/
theorem L4_law_lt_newton_add (a0 gN : ℝ) (ha : 0 < a0) (hg : 0 ≤ gN) : law a0 gN < gN + a0 := by
  have hs : sqrt (gN ^ 2 + 4 * gN * a0) ^ 2 = gN ^ 2 + 4 * gN * a0 := sq_sqrt (by positivity)
  have h1 : sqrt (gN ^ 2 + 4 * gN * a0) < gN + 2 * a0 := by
    apply sq_lt_imp (by positivity)
    rw [hs]
    nlinarith [mul_pos ha ha]
  unfold law
  linarith

/-- L5. More baryonic pull, more total pull: strictly increasing in g_N. -/
theorem L5_law_strictMono (a0 : ℝ) (ha : 0 ≤ a0) : StrictMonoOn (law a0) (Set.Ici 0) := by
  intro x hx y _ hxy
  have hx0 : (0:ℝ) ≤ x := hx
  have h1 : sqrt (x ^ 2 + 4 * x * a0) ≤ sqrt (y ^ 2 + 4 * y * a0) := by
    apply sqrt_le_sqrt
    nlinarith [mul_le_mul_of_nonneg_right hxy.le ha,
      mul_pos (sub_pos.mpr hxy) (by linarith : (0:ℝ) < x + y)]
  show law a0 x < law a0 y
  unfold law
  linarith

/-- L6. A larger a0 gives a larger field. -/
theorem L6_law_mono_a0 (a0 a0' gN : ℝ) (hg : 0 ≤ gN) (h : a0 ≤ a0') : law a0 gN ≤ law a0' gN := by
  have h1 : sqrt (gN ^ 2 + 4 * gN * a0) ≤ sqrt (gN ^ 2 + 4 * gN * a0') := by
    apply sqrt_le_sqrt
    nlinarith [mul_le_mul_of_nonneg_left h hg]
  unfold law
  linarith

/-- L7a. g_c g = a0 g_N (EQ1 section 6). -/
theorem L7_pull_times_g (a0 gN : ℝ) (ha : 0 ≤ a0) (hg : 0 ≤ gN) :
    pull a0 gN * law a0 gN = a0 * gN := by
  have h := L1_law_solves a0 gN ha hg
  unfold pull
  linear_combination h

/-- L7b. The law's cold pull never reaches a0. (The pointwise cap on the polarization itself is A2b.) -/
theorem L7_pull_bounds (a0 gN : ℝ) (ha : 0 < a0) (hg : 0 ≤ gN) :
    0 ≤ pull a0 gN ∧ pull a0 gN < a0 := by
  unfold pull
  constructor
  · linarith [L4_newton_le_law a0 gN ha.le hg]
  · linarith [L4_law_lt_newton_add a0 gN ha hg]

/-- L7c. g_c = a0 g / (a0 + g). -/
theorem L7_pull_closed (a0 gN : ℝ) (ha : 0 < a0) (hg : 0 ≤ gN) :
    pull a0 gN = a0 * law a0 gN / (a0 + law a0 gN) := by
  have h := L1_law_solves a0 gN ha.le hg
  have hl := L3_law_nonneg a0 gN hg
  have hne : a0 + law a0 gN ≠ 0 := (by linarith : (0:ℝ) < a0 + law a0 gN).ne'
  rw [eq_div_iff hne]
  unfold pull
  linear_combination h

/-- L8a. The mu form: mu(g / a0) g = g_N with mu(u) = u / (1 + u). -/
theorem L8_mu_form (a0 gN : ℝ) (ha : 0 < a0) (hg : 0 ≤ gN) :
    law a0 gN * ((law a0 gN / a0) / (1 + law a0 gN / a0)) = gN := by
  have h := L1_law_solves a0 gN ha.le hg
  have hl := L3_law_nonneg a0 gN hg
  have hne : a0 + law a0 gN ≠ 0 := (by linarith : (0:ℝ) < a0 + law a0 gN).ne'
  have e : (law a0 gN / a0) / (1 + law a0 gN / a0) = law a0 gN / (a0 + law a0 gN) := by
    field_simp
  rw [e, ← mul_div_assoc, div_eq_iff hne]
  linear_combination h

/-- L8b. The nu form: g = g_N [1/2 + sqrt(1/4 + a0 / g_N)]. -/
theorem L8_nu_form (a0 gN : ℝ) (ha : 0 < a0) (hg : 0 < gN) :
    law a0 gN = gN * (1 / 2 + sqrt (1 / 4 + a0 / gN)) := by
  symm
  have hs : sqrt (1 / 4 + a0 / gN) ^ 2 = 1 / 4 + a0 / gN := sq_sqrt (by positivity)
  have e : gN ^ 2 * (a0 / gN) = gN * a0 := by field_simp
  apply L2_law_unique a0 gN _ ha hg (by positivity)
  linear_combination gN ^ 2 * hs + e

/-- L9a. -/
theorem L9_continuous (a0 : ℝ) : Continuous (law a0) := by
  show Continuous (fun gN : ℝ => (gN + sqrt (gN ^ 2 + 4 * gN * a0)) / 2)
  fun_prop

/-- L9b. The Newtonian limit: g / g_N tends to 1 at high acceleration. -/
theorem L9_newtonian_ratio (a0 : ℝ) (ha : 0 < a0) :
    Tendsto (fun gN => law a0 gN / gN) atTop (𝓝 1) := by
  have hup : Tendsto (fun gN : ℝ => 1 + a0 / gN) atTop (𝓝 1) := by
    have h0 : Tendsto (fun gN : ℝ => a0 / gN) atTop (𝓝 0) :=
      tendsto_const_nhds.div_atTop tendsto_id
    simpa using (tendsto_const_nhds (x := (1:ℝ))).add h0
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hup ?_ ?_
  · filter_upwards [eventually_gt_atTop (0:ℝ)] with gN hgN
    rw [le_div_iff₀ hgN]
    linarith [L4_newton_le_law a0 gN ha.le hgN.le]
  · filter_upwards [eventually_gt_atTop (0:ℝ)] with gN hgN
    rw [div_le_iff₀ hgN]
    have e : (1 + a0 / gN) * gN = gN + a0 := by field_simp
    linarith [L4_law_lt_newton_add a0 gN ha hgN.le]

/-- L9c. At high acceleration the cold component's pull tends to a0: it saturates. -/
theorem L9_newtonian_pull (a0 : ℝ) (ha : 0 < a0) :
    Tendsto (fun gN => law a0 gN - gN) atTop (𝓝 a0) := by
  have hlo : Tendsto (fun gN : ℝ => a0 - a0 ^ 2 / gN) atTop (𝓝 a0) := by
    have h0 : Tendsto (fun gN : ℝ => a0 ^ 2 / gN) atTop (𝓝 0) :=
      tendsto_const_nhds.div_atTop tendsto_id
    simpa using (tendsto_const_nhds (x := a0)).sub h0
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' hlo tendsto_const_nhds ?_ ?_
  · filter_upwards [eventually_gt_atTop (0:ℝ)] with gN hgN
    have hb := L7_pull_bounds a0 gN ha hgN.le
    have hm := L7_pull_times_g a0 gN ha.le hgN.le
    unfold pull at hb hm
    have key : (a0 - (law a0 gN - gN)) * gN ≤ a0 ^ 2 := by
      nlinarith [hm, mul_nonneg (sub_nonneg.mpr hb.2.le)
        (by linarith [hb.1] : (0:ℝ) ≤ a0 + (law a0 gN - gN))]
    have h2 : a0 - (law a0 gN - gN) ≤ a0 ^ 2 / gN := by
      rw [le_div_iff₀ hgN]
      exact key
    linarith
  · filter_upwards [eventually_gt_atTop (0:ℝ)] with gN hgN
    linarith [L4_law_lt_newton_add a0 gN ha hgN.le]

/-- L9d. Exact: g^2 / (a0 g_N) = 1 + g / a0. -/
theorem L9_deep_identity (a0 gN : ℝ) (ha : 0 < a0) (hg : 0 < gN) :
    law a0 gN ^ 2 / (a0 * gN) = 1 + law a0 gN / a0 := by
  have h := L1_law_solves a0 gN ha.le hg.le
  rw [div_eq_iff (mul_pos ha hg).ne', h]
  field_simp

/-- L9e. The deep limit: g^2 / (a0 g_N) tends to 1 at low acceleration. -/
theorem L9_deep_limit (a0 : ℝ) (ha : 0 < a0) :
    Tendsto (fun gN => law a0 gN ^ 2 / (a0 * gN)) (𝓝[>] 0) (𝓝 1) := by
  have hc : Tendsto (fun gN => 1 + law a0 gN / a0) (𝓝 0) (𝓝 1) := by
    have h1 : Continuous (fun gN => 1 + law a0 gN / a0) :=
      continuous_const.add ((L9_continuous a0).div_const a0)
    have h2 := h1.tendsto 0
    simpa [L3_law_zero] using h2
  refine (hc.mono_left nhdsWithin_le_nhds).congr' ?_
  filter_upwards [self_mem_nhdsWithin] with gN hgN
  exact (L9_deep_identity a0 gN ha hgN).symm

/-- L10a. Around a point mass, with v^2 = g r: v^4 = G M (a0 + g), exactly, at every radius. -/
theorem L10_flat_speed_exact (a0 G M r : ℝ) (ha : 0 ≤ a0) (hG : 0 ≤ G) (hM : 0 ≤ M) (hr : 0 < r) :
    (law a0 (G * M / r ^ 2) * r) ^ 2 = G * M * (a0 + law a0 (G * M / r ^ 2)) := by
  have hgN : 0 ≤ G * M / r ^ 2 := by positivity
  have h := L1_law_solves a0 (G * M / r ^ 2) ha hgN
  have e : G * M / r ^ 2 * r ^ 2 = G * M := by field_simp
  calc (law a0 (G * M / r ^ 2) * r) ^ 2 = law a0 (G * M / r ^ 2) ^ 2 * r ^ 2 := by ring
    _ = G * M / r ^ 2 * (a0 + law a0 (G * M / r ^ 2)) * r ^ 2 := by rw [h]
    _ = (G * M / r ^ 2 * r ^ 2) * (a0 + law a0 (G * M / r ^ 2)) := by ring
    _ = G * M * (a0 + law a0 (G * M / r ^ 2)) := by rw [e]

/-- L10b. The flat speed (baryonic Tully-Fisher): v^4 tends to G M a0 far out. -/
theorem L10_btfr_limit (a0 G M : ℝ) (ha : 0 ≤ a0) (hG : 0 ≤ G) (hM : 0 ≤ M) :
    Tendsto (fun r => (law a0 (G * M / r ^ 2) * r) ^ 2) atTop (𝓝 (G * M * a0)) := by
  have h0 : Tendsto (fun r : ℝ => G * M / r ^ 2) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop (tendsto_pow_atTop two_ne_zero)
  have h1 : Tendsto (fun r : ℝ => law a0 (G * M / r ^ 2)) atTop (𝓝 0) := by
    have h := ((L9_continuous a0).tendsto 0).comp h0
    simpa [L3_law_zero, Function.comp_def] using h
  have h2 : Tendsto (fun r : ℝ => G * M * (a0 + law a0 (G * M / r ^ 2))) atTop (𝓝 (G * M * a0)) := by
    have h := ((tendsto_const_nhds (x := a0)).add h1).const_mul (G * M)
    simpa using h
  refine h2.congr' ?_
  filter_upwards [eventually_gt_atTop (0:ℝ)] with r hr
  exact (L10_flat_speed_exact a0 G M r ha hG hM hr).symm

/-! ## 2. The scale a0 = kappa c sqrt(G rho_DE). kappa is an ARGUMENT: fitted, never derived here. -/

/-- Rule 4's scale. -/
noncomputable def a0of (kappa c G rho : ℝ) : ℝ := kappa * c * sqrt (G * rho)

/-- The density of a flat universe's component with share Om: rho = 3 Om H0^2 / (8 pi G). -/
noncomputable def rhoOf (G H0 Om : ℝ) : ℝ := 3 * Om * H0 ^ 2 / (8 * π * G)

/-- H0 = 67.4 km/s/Mpc in 1/s (1 Mpc = 3.0856775814913673e22 m). -/
noncomputable def H0_SI : ℝ := 67400 / 3.0856775814913673e22

/-- K1a. -/
theorem K1_a0_sq (kappa c G rho : ℝ) (hG : 0 ≤ G) (hrho : 0 ≤ rho) :
    a0of kappa c G rho ^ 2 = kappa ^ 2 * c ^ 2 * (G * rho) := by
  have hs : sqrt (G * rho) ^ 2 = G * rho := sq_sqrt (mul_nonneg hG hrho)
  unfold a0of
  linear_combination kappa ^ 2 * c ^ 2 * hs

/-- K1b. -/
theorem K1_a0_pos (kappa c G rho : ℝ) (hk : 0 < kappa) (hc : 0 < c) (hG : 0 < G) (hrho : 0 < rho) :
    0 < a0of kappa c G rho := by
  unfold a0of
  have : 0 < sqrt (G * rho) := sqrt_pos.mpr (mul_pos hG hrho)
  positivity

/-- K2a. With rho_DE = Lambda c^2 / (8 pi G): a0^2 = kappa^2 c^4 Lambda / (8 pi). -/
theorem K2_lambda_form (kappa c G Lam : ℝ) (hG : 0 < G) (hL : 0 ≤ Lam) :
    a0of kappa c G (Lam * c ^ 2 / (8 * π * G)) ^ 2 = kappa ^ 2 * c ^ 4 * Lam / (8 * π) := by
  have hrho : 0 ≤ Lam * c ^ 2 / (8 * π * G) := by positivity
  rw [K1_a0_sq kappa c G _ hG.le hrho]
  field_simp

/-- K2b. At kappa = 1/2: Lambda = 32 pi a0^2 / c^4. -/
theorem K2_lambda_at_half (c G Lam : ℝ) (hc : 0 < c) (hG : 0 < G) (hL : 0 ≤ Lam) :
    Lam = 32 * π * a0of (1 / 2) c G (Lam * c ^ 2 / (8 * π * G)) ^ 2 / c ^ 4 := by
  rw [K2_lambda_form (1 / 2) c G Lam hG hL]
  field_simp
  ring

/-- K3. The horizon form. With H^2 = 8 pi G rho / 3: (c H / a0)^2 = 8 pi / (3 kappa^2), FOR EVERY rho.
The density cancels: matching a0 to c H is an identity once kappa is chosen, never a confirmation. -/
theorem K3_horizon_ratio (kappa c G rho H : ℝ) (hk : 0 < kappa) (hc : 0 < c) (hG : 0 < G)
    (hrho : 0 < rho) (hH : H ^ 2 = 8 * π * G * rho / 3) :
    (c * H / a0of kappa c G rho) ^ 2 = 8 * π / (3 * kappa ^ 2) := by
  have ha := K1_a0_sq kappa c G rho hG.le hrho.le
  rw [div_pow, mul_pow, ha, hH]
  field_simp

/-- K4. kappa = 1/2 is the same statement as Z^2 = 32 pi / 3, Z = c H / a0. One number, not two. -/
theorem K4_kappa_iff_Z (kappa c G rho H : ℝ) (hk : 0 < kappa) (hc : 0 < c) (hG : 0 < G)
    (hrho : 0 < rho) (hH : H ^ 2 = 8 * π * G * rho / 3) :
    kappa = 1 / 2 ↔ (c * H / a0of kappa c G rho) ^ 2 = 32 * π / 3 := by
  rw [K3_horizon_ratio kappa c G rho H hk hc hG hrho hH]
  constructor
  · intro h
    rw [h]
    field_simp
    ring
  · intro h
    have h3 : (3 * kappa ^ 2) ≠ 0 := by positivity
    rw [div_eq_div_iff h3 (by norm_num : (3:ℝ) ≠ 0)] at h
    have h4 : π * (96 * kappa ^ 2) = π * 24 := by linarith
    have h5 : 96 * kappa ^ 2 = 24 := mul_left_cancel₀ pi_pos.ne' h4
    have h6 : (kappa - 1 / 2) * (kappa + 1 / 2) = 0 := by linear_combination h5 / 96
    rcases mul_eq_zero.mp h6 with h7 | h7
    · linarith
    · linarith

/-- K5. The two footings: a0(rho) / a0(Om rho) = 1 / sqrt(Om). -/
theorem K5_footing_ratio (kappa c G rho Om : ℝ) (hk : 0 < kappa) (hc : 0 < c) (hG : 0 < G)
    (hrho : 0 < rho) (hOm : 0 < Om) :
    a0of kappa c G rho / a0of kappa c G (Om * rho) = 1 / sqrt Om := by
  have h1 : sqrt (G * (Om * rho)) = sqrt Om * sqrt (G * rho) := by
    rw [show G * (Om * rho) = Om * (G * rho) by ring, sqrt_mul hOm.le]
  have hs : 0 < sqrt (G * rho) := sqrt_pos.mpr (mul_pos hG hrho)
  have hso : 0 < sqrt Om := sqrt_pos.mpr hOm
  unfold a0of
  rw [h1]
  field_simp

/-- K6a. The law's pressure scale at kappa = 1/2: a0^2 / (8 pi G) = rho_DE c^2 / (32 pi). -/
theorem K6_pressure_scale (c G rho : ℝ) (hG : 0 < G) (hrho : 0 ≤ rho) :
    a0of (1 / 2) c G rho ^ 2 / (8 * π * G) = rho * c ^ 2 / (32 * π) := by
  rw [K1_a0_sq _ c G rho hG.le hrho]
  field_simp
  ring

/-- K6b. The law's column density at kappa = 1/2: a0 / (2 pi G) = c sqrt(rho_DE / G) / (4 pi). -/
theorem K6_column_density (c G rho : ℝ) (hG : 0 < G) :
    a0of (1 / 2) c G rho / (2 * π * G) = c * sqrt (rho / G) / (4 * π) := by
  have h1 : sqrt (G * rho) = G * sqrt (rho / G) := by
    rw [show G * rho = G ^ 2 * (rho / G) by field_simp, sqrt_mul (sq_nonneg G), sqrt_sq hG.le]
  unfold a0of
  rw [h1]
  field_simp
  ring

/-- K7. a0 tracks the dark-energy density: a0(rho1) / a0(rho2) = sqrt(rho1 / rho2). Constant rho, flat a0. -/
theorem K7_a0_tracks_dark_energy (kappa c G rho1 rho2 : ℝ) (hk : 0 < kappa) (hc : 0 < c) (hG : 0 < G)
    (h1 : 0 ≤ rho1) (h2 : 0 < rho2) :
    a0of kappa c G rho1 / a0of kappa c G rho2 = sqrt (rho1 / rho2) := by
  have e : sqrt (G * rho1) = sqrt (rho1 / rho2) * sqrt (G * rho2) := by
    rw [← sqrt_mul (div_nonneg h1 h2.le)]
    congr 1
    field_simp
  have hs : 0 < sqrt (G * rho2) := sqrt_pos.mpr (mul_pos hG h2)
  unfold a0of
  rw [e]
  field_simp

/-- K8a. At kappa = 1/2 and rho = 3 Om H0^2 / (8 pi G): a0^2 = 3 Om c^2 H0^2 / (32 pi). G cancels. -/
theorem K8_a0_from_H0 (c G H0 Om : ℝ) (hG : 0 < G) (hOm : 0 ≤ Om) :
    a0of (1 / 2) c G (rhoOf G H0 Om) ^ 2 = 3 * Om * c ^ 2 * H0 ^ 2 / (32 * π) := by
  have hrho : 0 ≤ rhoOf G H0 Om := by
    unfold rhoOf
    positivity
  rw [K1_a0_sq _ c G _ hG.le hrho]
  unfold rhoOf
  field_simp
  ring

private theorem bracket_of_pi (N lo hi : ℝ)
    (h1 : lo ^ 2 * (32 * 3.141593) < N) (h2 : N < hi ^ 2 * (32 * 3.141592)) :
    lo ^ 2 < N / (32 * π) ∧ N / (32 * π) < hi ^ 2 := by
  have hpi1 := pi_gt_d6
  have hpi2 := pi_lt_d6
  have hpos : (0:ℝ) < 32 * π := by positivity
  constructor
  · rw [lt_div_iff₀ hpos]
    have h3 : lo ^ 2 * (32 * π) ≤ lo ^ 2 * (32 * 3.141593) :=
      mul_le_mul_of_nonneg_left (by linarith) (by positivity)
    linarith
  · rw [div_lt_iff₀ hpos]
    have h3 : hi ^ 2 * (32 * 3.141592) ≤ hi ^ 2 * (32 * π) :=
      mul_le_mul_of_nonneg_left (by linarith) (by positivity)
    linarith

/-- K8b. The canonical footing's arithmetic: kappa = 1/2, c exact, H0 = 67.4 km/s/Mpc, Omega_Lambda = 0.6847
give 9.3603e-11 < a0 < 9.3604e-11 m/s^2, for every G. (Arithmetic on quoted inputs; kappa is still fitted.) -/
theorem K8_canonical_footing (G : ℝ) (hG : 0 < G) :
    (9.3603e-11 : ℝ) < a0of (1 / 2) 299792458 G (rhoOf G H0_SI 0.6847) ∧
      a0of (1 / 2) 299792458 G (rhoOf G H0_SI 0.6847) < 9.3604e-11 := by
  have hsq := K8_a0_from_H0 299792458 G H0_SI 0.6847 hG (by norm_num)
  have hpos : 0 ≤ a0of (1 / 2) 299792458 G (rhoOf G H0_SI 0.6847) := by
    unfold a0of
    positivity
  obtain ⟨h1, h2⟩ := bracket_of_pi (3 * 0.6847 * (299792458:ℝ) ^ 2 * H0_SI ^ 2) 9.3603e-11 9.3604e-11
    (by unfold H0_SI; norm_num) (by unfold H0_SI; norm_num)
  rw [← hsq] at h1 h2
  exact ⟨sq_lt_imp hpos h1, sq_lt_imp (by norm_num) h2⟩

/-- K8c. The alt footing's arithmetic: the same with the total density (Om = 1):
1.1312e-10 < a0 < 1.1313e-10 m/s^2. -/
theorem K8_alt_footing (G : ℝ) (hG : 0 < G) :
    (1.1312e-10 : ℝ) < a0of (1 / 2) 299792458 G (rhoOf G H0_SI 1) ∧
      a0of (1 / 2) 299792458 G (rhoOf G H0_SI 1) < 1.1313e-10 := by
  have hsq := K8_a0_from_H0 299792458 G H0_SI 1 hG (by norm_num)
  have hpos : 0 ≤ a0of (1 / 2) 299792458 G (rhoOf G H0_SI 1) := by
    unfold a0of
    positivity
  obtain ⟨h1, h2⟩ := bracket_of_pi (3 * 1 * (299792458:ℝ) ^ 2 * H0_SI ^ 2) 1.1312e-10 1.1313e-10
    (by unfold H0_SI; norm_num) (by unfold H0_SI; norm_num)
  rw [← hsq] at h1 h2
  exact ⟨sq_lt_imp hpos h1, sq_lt_imp (by norm_num) h2⟩

/-! ## 3. The halo of a round system (rules 4 and 5). x = r / r_M, r_M = sqrt(G M_b / a0), g_N = a0 / x^2. -/

/-- EQ1 section 6: X(x) = [sqrt(1 + 4 x^2) - 1] / 2, the enclosed cold mass in units of M_b. -/
noncomputable def halo (x : ℝ) : ℝ := (sqrt (1 + 4 * x ^ 2) - 1) / 2

/-- Rule 5 (counted once): the halo follows the law until the region's share Xs is used up. -/
noncomputable def haloCapped (Xs x : ℝ) : ℝ := min (halo x) Xs

/-- The junction radius in units of r_M: x_t^2 = Xs (1 + Xs). -/
noncomputable def xJunction (Xs : ℝ) : ℝ := sqrt (Xs * (1 + Xs))

/-- P1. The law around a point mass: g = a0 [1 + sqrt(1 + 4 x^2)] / (2 x^2). -/
theorem P1_law_point_mass (a0 x : ℝ) (ha : 0 < a0) (hx : 0 < x) :
    law a0 (a0 / x ^ 2) = a0 * (1 + sqrt (1 + 4 * x ^ 2)) / (2 * x ^ 2) := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  have hs0 := sqrt_nonneg (1 + 4 * x ^ 2)
  have hx2 : (0:ℝ) < x ^ 2 := by positivity
  obtain ⟨u, hu⟩ : ∃ u : ℝ, u = a0 / (2 * x ^ 2) := ⟨_, rfl⟩
  have hupos : 0 < u := by rw [hu]; positivity
  have h1 : a0 / x ^ 2 = 2 * u := by rw [hu]; field_simp
  have h2 : a0 * (1 + sqrt (1 + 4 * x ^ 2)) / (2 * x ^ 2) = u * (1 + sqrt (1 + 4 * x ^ 2)) := by
    rw [hu]; ring
  have h3 : a0 = 2 * u * x ^ 2 := by rw [hu]; field_simp
  rw [h1, h2]
  symm
  apply L2_law_unique a0 (2 * u) _ ha (by positivity) (by positivity)
  linear_combination u ^ 2 * hs - 2 * u * h3

/-- P2. The enclosed cold mass: M_c(<r) / M_b = x^2 (g - g_N) / a0 = X(x). -/
theorem P2_enclosed_cold_mass (a0 x : ℝ) (ha : 0 < a0) (hx : 0 < x) :
    x ^ 2 * (law a0 (a0 / x ^ 2) - a0 / x ^ 2) / a0 = halo x := by
  rw [P1_law_point_mass a0 x ha hx]
  unfold halo
  field_simp
  ring

/-- P3. M_c(<r) g = M_b a0: X(x) g = a0. -/
theorem P3_cold_mass_times_g (a0 x : ℝ) (ha : 0 < a0) (hx : 0 < x) :
    halo x * law a0 (a0 / x ^ 2) = a0 := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  rw [P1_law_point_mass a0 x ha hx]
  unfold halo
  rw [← mul_div_assoc, div_eq_iff (by positivity)]
  linear_combination (a0 / 2) * hs

/-- P4a. -/
theorem P4_halo_zero : halo 0 = 0 := by
  unfold halo
  simp

/-- P4b. -/
theorem P4_halo_nonneg (x : ℝ) : 0 ≤ halo x := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  have h1 : (1:ℝ) ≤ sqrt (1 + 4 * x ^ 2) := by
    apply sq_le_imp (sqrt_nonneg _)
    rw [hs]
    nlinarith [sq_nonneg x]
  unfold halo
  linarith

/-- P4c. The weak-field (isothermal) form: x - 1/2 < X(x) < x. So M_c grows as r, and rho_c as 1 / r^2. -/
theorem P4_halo_weak_field (x : ℝ) (hx : 0 < x) : x - 1 / 2 < halo x ∧ halo x < x := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  have hs0 := sqrt_nonneg (1 + 4 * x ^ 2)
  have h1 : 2 * x < sqrt (1 + 4 * x ^ 2) := by
    apply sq_lt_imp hs0
    rw [hs]
    nlinarith
  have h2 : sqrt (1 + 4 * x ^ 2) < 1 + 2 * x := by
    apply sq_lt_imp (by positivity)
    rw [hs]
    nlinarith
  unfold halo
  constructor <;> linarith

/-- P4d. The cap for the law's halo around a point mass: X(x) < x^2, i.e. M_c(<r) < a0 r^2 / G.
Wall W3 is this bound for any flow and any surface; that general form is not proved here. -/
theorem P4_halo_lt_sq (x : ℝ) (hx : x ≠ 0) : halo x < x ^ 2 := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  have hx2 : 0 < x ^ 2 := by positivity
  have h2 : sqrt (1 + 4 * x ^ 2) < 1 + 2 * x ^ 2 := by
    apply sq_lt_imp (by positivity)
    rw [hs]
    nlinarith [mul_pos hx2 hx2]
  unfold halo
  linarith

/-- P4e. The enclosed cold mass strictly increases outward: the halo's density is positive. -/
theorem P4_halo_strictMono : StrictMonoOn halo (Set.Ici 0) := by
  intro x hx y _ hxy
  have hx0 : (0:ℝ) ≤ x := hx
  have h1 : sqrt (1 + 4 * x ^ 2) < sqrt (1 + 4 * y ^ 2) := by
    apply sqrt_lt_sqrt (by positivity)
    nlinarith [mul_pos (sub_pos.mpr hxy) (by linarith : (0:ℝ) < x + y)]
  show halo x < halo y
  unfold halo
  linarith

/-- P5. The inverse: X(x) = R iff x^2 = R (1 + R). -/
theorem P5_halo_inverse (x R : ℝ) (hR : 0 ≤ R) : halo x = R ↔ x ^ 2 = R * (1 + R) := by
  unfold halo
  constructor
  · intro h
    have hs : sqrt (1 + 4 * x ^ 2) = 2 * R + 1 := by linarith
    have h2 : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
    rw [hs] at h2
    nlinarith [h2]
  · intro h
    have e : 1 + 4 * x ^ 2 = (2 * R + 1) ^ 2 := by rw [h]; ring
    rw [e, sqrt_sq (by linarith)]
    ring

/-- P6. The amount (wall W2's first number): X(60) lies between 59.502 and 59.5025. -/
theorem P6_amount_at_60 : (59.502 : ℝ) < halo 60 ∧ halo 60 < 59.5025 := by
  have hs : sqrt (1 + 4 * (60:ℝ) ^ 2) ^ 2 = 1 + 4 * (60:ℝ) ^ 2 := sq_sqrt (by norm_num)
  have hs0 := sqrt_nonneg (1 + 4 * (60:ℝ) ^ 2)
  have h1 : (120.004 : ℝ) < sqrt (1 + 4 * (60:ℝ) ^ 2) := by
    apply sq_lt_imp hs0
    rw [hs]
    norm_num
  have h2 : sqrt (1 + 4 * (60:ℝ) ^ 2) < 120.005 := by
    apply sq_lt_imp (by norm_num)
    rw [hs]
    norm_num
  unfold halo
  constructor <;> linarith

/-- P7a. dX/dx = 2 x / sqrt(1 + 4 x^2); the density is rho_c = M_b / (4 pi r_M^3) * (dX/dx) / x^2. -/
theorem P7_halo_deriv (x : ℝ) : HasDerivAt halo (2 * x / sqrt (1 + 4 * x ^ 2)) x := by
  have hpos : (0:ℝ) < 1 + 4 * x ^ 2 := by positivity
  have h1 : HasDerivAt (fun y : ℝ => 1 + 4 * y ^ 2) (8 * x) x := by
    have h := ((hasDerivAt_pow 2 x).const_mul 4).const_add 1
    refine h.congr_deriv ?_
    rw [show (2 - 1 : ℕ) = 1 from rfl]
    push_cast
    ring
  have h2 := h1.sqrt hpos.ne'
  have h3 : HasDerivAt (fun y : ℝ => (sqrt (1 + 4 * y ^ 2) - 1) / 2)
      ((8 * x / (2 * sqrt (1 + 4 * x ^ 2)) - 0) / 2) x :=
    (h2.fun_sub (hasDerivAt_const x (1:ℝ))).div_const 2
  have hsne : sqrt (1 + 4 * x ^ 2) ≠ 0 := (sqrt_pos.mpr hpos).ne'
  have e : (8 * x / (2 * sqrt (1 + 4 * x ^ 2)) - 0) / 2 = 2 * x / sqrt (1 + 4 * x ^ 2) := by
    field_simp
    ring
  rw [← e]
  exact h3

/-- P7b. For x > 0 the density is positive (the sign SCS1's stability turns on) and dX/dx < 1 (isothermal limit). -/
theorem P7_density_positive (x : ℝ) (hx : 0 < x) :
    0 < 2 * x / sqrt (1 + 4 * x ^ 2) ∧ 2 * x / sqrt (1 + 4 * x ^ 2) < 1 := by
  have hpos : (0:ℝ) < 1 + 4 * x ^ 2 := by positivity
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt hpos.le
  have hsp : 0 < sqrt (1 + 4 * x ^ 2) := sqrt_pos.mpr hpos
  have h1 : 2 * x < sqrt (1 + 4 * x ^ 2) := by
    apply sq_lt_imp hsp.le
    rw [hs]
    nlinarith
  constructor
  · positivity
  · rw [div_lt_one hsp]
    exact h1

/-- P8. The strong-field form: x^2 - x^4 <= X(x) <= x^2. So M_c tends to a0 r^2 / G and
rho_c to a0 / (2 pi G r): one column density a0 / (2 pi G) for every galaxy. -/
theorem P8_strong_field (x : ℝ) : x ^ 2 - x ^ 4 ≤ halo x ∧ halo x ≤ x ^ 2 := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  have hs0 := sqrt_nonneg (1 + 4 * x ^ 2)
  have hy : 0 ≤ x ^ 2 := sq_nonneg x
  have hup : sqrt (1 + 4 * x ^ 2) ≤ 1 + 2 * x ^ 2 := by
    apply sq_le_imp (by positivity)
    rw [hs]
    nlinarith [mul_nonneg hy hy]
  have hlo : 1 + 2 * x ^ 2 - 2 * x ^ 4 ≤ sqrt (1 + 4 * x ^ 2) := by
    by_cases ht : 1 + 2 * x ^ 2 - 2 * x ^ 4 ≤ 0
    · linarith
    · have ht' : 0 < 1 + 2 * x ^ 2 - 2 * x ^ 4 := not_le.mp ht
      have hy2 : x ^ 2 ≤ 2 := by
        by_contra hc
        have hc' : 2 < x ^ 2 := not_le.mp hc
        nlinarith [mul_pos (sub_pos.mpr hc') (by linarith : (0:ℝ) < x ^ 2)]
      apply sq_le_imp hs0
      rw [hs]
      nlinarith [mul_nonneg (mul_nonneg (mul_nonneg hy hy) hy) (sub_nonneg.mpr hy2)]
  unfold halo
  constructor <;> linarith

/-- P9a. At the junction the law's halo holds exactly the share. -/
theorem P9_junction_value (Xs : ℝ) (hX : 0 ≤ Xs) : halo (xJunction Xs) = Xs := by
  rw [P5_halo_inverse _ Xs hX]
  unfold xJunction
  exact sq_sqrt (by positivity)

/-- P9b. Inside the junction the capped halo is the law's. -/
theorem P9_inside (Xs x : ℝ) (hX : 0 ≤ Xs) (hx : 0 ≤ x) (hxt : x ≤ xJunction Xs) :
    haloCapped Xs x = halo x := by
  unfold haloCapped
  apply min_eq_left
  have h := P4_halo_strictMono.monotoneOn (show x ∈ Set.Ici (0:ℝ) from hx)
    (show xJunction Xs ∈ Set.Ici (0:ℝ) from le_trans hx hxt) hxt
  rw [P9_junction_value Xs hX] at h
  exact h

/-- P9c. Outside it the enclosed cold mass is the share: Newton for M_b (1 + Xs). -/
theorem P9_outside (Xs x : ℝ) (hX : 0 ≤ Xs) (hxt : xJunction Xs ≤ x) :
    haloCapped Xs x = Xs := by
  unfold haloCapped
  apply min_eq_right
  have h0 : (0:ℝ) ≤ xJunction Xs := by
    unfold xJunction
    exact sqrt_nonneg _
  have h := P4_halo_strictMono.monotoneOn (show xJunction Xs ∈ Set.Ici (0:ℝ) from h0)
    (show x ∈ Set.Ici (0:ℝ) from le_trans h0 hxt) hxt
  rw [P9_junction_value Xs hX] at h
  exact h

/-- P9d. The field is continuous at the junction: the law's value there equals Newton's for M_b (1 + Xs),
and both equal a0 / Xs. -/
theorem P9_field_at_junction (a0 Xs : ℝ) (ha : 0 < a0) (hX : 0 < Xs) :
    law a0 (a0 / xJunction Xs ^ 2) = a0 * (1 + Xs) / xJunction Xs ^ 2 ∧
      law a0 (a0 / xJunction Xs ^ 2) = a0 / Xs := by
  have hxt : 0 < xJunction Xs := by
    unfold xJunction
    exact sqrt_pos.mpr (by positivity)
  have h3 := P3_cold_mass_times_g a0 (xJunction Xs) ha hxt
  rw [P9_junction_value Xs hX.le] at h3
  have hsq : xJunction Xs ^ 2 = Xs * (1 + Xs) := by
    unfold xJunction
    exact sq_sqrt (by positivity)
  have hg : law a0 (a0 / xJunction Xs ^ 2) = a0 / Xs := by
    rw [eq_div_iff hX.ne']
    linarith
  refine ⟨?_, hg⟩
  rw [hg, hsq]
  field_simp

/-- P9e. Rule 5's last clause: a body that brought no charge has no halo. -/
theorem P9_no_charge_no_halo (x : ℝ) : haloCapped 0 x = 0 := by
  unfold haloCapped
  exact min_eq_right (P4_halo_nonneg x)

/-- P10a. The same cap in SI, for the law's halo around a point mass: the cold mass inside r is below
a0 r^2 / G (= a0 x area / (4 pi G)). -/
theorem P10_cap_in_SI (a0 G Mb r : ℝ) (ha : 0 < a0) (hG : 0 < G) (hM : 0 < Mb) (hr : 0 < r) :
    Mb * halo (r / sqrt (G * Mb / a0)) < a0 * r ^ 2 / G := by
  have hrM : 0 < sqrt (G * Mb / a0) := sqrt_pos.mpr (by positivity)
  have hx : r / sqrt (G * Mb / a0) ≠ 0 := by positivity
  have h := P4_halo_lt_sq _ hx
  have hsq : sqrt (G * Mb / a0) ^ 2 = G * Mb / a0 := sq_sqrt (by positivity)
  have e : Mb * (r / sqrt (G * Mb / a0)) ^ 2 = a0 * r ^ 2 / G := by
    rw [div_pow, hsq]
    field_simp
  calc Mb * halo (r / sqrt (G * Mb / a0)) < Mb * (r / sqrt (G * Mb / a0)) ^ 2 :=
        mul_lt_mul_of_pos_left h hM
    _ = a0 * r ^ 2 / G := e

/-- P10b. A capped charge fits inside its own Schwarzschild radius only above c^4 / (4 G a0). -/
theorem P10_no_horizon (a0 G c M r : ℝ) (ha : 0 < a0) (hG : 0 < G) (hc : 0 < c) (hr : 0 < r)
    (hcap : M < a0 * r ^ 2 / G) (hS : r ≤ 2 * G * M / c ^ 2) : c ^ 4 / (4 * G * a0) < M := by
  have hc2 : (0:ℝ) < c ^ 2 := by positivity
  have h1 : r * c ^ 2 ≤ 2 * G * M := by rwa [le_div_iff₀ hc2] at hS
  have hM : 0 < M := by
    by_contra hneg
    have hM0 : M ≤ 0 := not_lt.mp hneg
    nlinarith [mul_pos hr hc2, mul_nonneg hG.le (neg_nonneg.mpr hM0)]
  have h2 : M * G < a0 * r ^ 2 := by rwa [lt_div_iff₀ hG] at hcap
  rw [div_lt_iff₀ (by positivity)]
  have h3 : (r * c ^ 2) ^ 2 ≤ (2 * G * M) ^ 2 := pow_le_pow_left₀ (by positivity) h1 2
  have h4 : M * G * c ^ 4 < a0 * r ^ 2 * c ^ 4 :=
    mul_lt_mul_of_pos_right h2 (by positivity)
  have h5 : a0 * ((r * c ^ 2) ^ 2) ≤ a0 * ((2 * G * M) ^ 2) := mul_le_mul_of_nonneg_left h3 ha.le
  have h6 : M * G * c ^ 4 < M * G * (M * (4 * G * a0)) := by nlinarith [h4, h5]
  exact lt_of_mul_lt_mul_left h6 (mul_pos hM hG).le

/-! ## 4. The law sector of action (A) (EQ1 sections 2 and 5; K stands for 4 pi G) -/

/-- The polarization's potential W(p) = (a0^2 / K) [ -p/a0 - ln(1 - p/a0) ]. -/
noncomputable def Wpot (a0 K p : ℝ) : ℝ := a0 ^ 2 / K * (-(p / a0) - log (1 - p / a0))

/-- The law's Lagrangian J(A) = (a0^2 / K) [ u - ln(1 + u) ], u = A / a0 (QX17 K0). -/
noncomputable def Jlag (a0 K A : ℝ) : ℝ := a0 ^ 2 / K * (A / a0 - log (1 + A / a0))

/-- A1. dW/dp = (1 / K) p / (1 - p / a0), for p below a0. -/
theorem A1_W_deriv (a0 K p : ℝ) (ha : 0 < a0) (hK : K ≠ 0) (hp : p < a0) :
    HasDerivAt (Wpot a0 K) (1 / K * (p / (1 - p / a0))) p := by
  have hpa : p / a0 < 1 := by
    rw [div_lt_one ha]
    exact hp
  have hne : 1 - p / a0 ≠ 0 := (by linarith : (0:ℝ) < 1 - p / a0).ne'
  have hne' : a0 - p ≠ 0 := (sub_pos.mpr hp).ne'
  have h1 : HasDerivAt (fun q : ℝ => q / a0) (1 / a0) p := (hasDerivAt_id' p).div_const a0
  have h2 : HasDerivAt (fun q : ℝ => 1 - q / a0) (0 - 1 / a0) p :=
    (hasDerivAt_const p (1:ℝ)).fun_sub h1
  have h3 := h2.log hne
  have h4 : HasDerivAt (fun q : ℝ => -(q / a0) - log (1 - q / a0))
      (-(1 / a0) - (0 - 1 / a0) / (1 - p / a0)) p := h1.fun_neg.fun_sub h3
  have h5 := h4.const_mul (a0 ^ 2 / K)
  refine h5.congr_deriv ?_
  field_simp
  ring

/-- A2a. Equation (E2) at gamma_L = 0. The stationarity condition A = K W'(p) is the law's polarization:
p = a0 u / (1 + u), u = A / a0. -/
theorem A2_legendre_stationary (a0 A p : ℝ) (ha : 0 < a0) (hA : 0 ≤ A) (hp : p < a0) :
    A = p / (1 - p / a0) ↔ p = a0 * (A / a0) / (1 + A / a0) := by
  have hpa : p / a0 < 1 := by
    rw [div_lt_one ha]
    exact hp
  have h1 : (0:ℝ) < 1 - p / a0 := by linarith
  have h2 : (0:ℝ) < 1 + A / a0 := by positivity
  rw [eq_div_iff h1.ne', eq_div_iff h2.ne']
  have e1 : A * (1 - p / a0) = A - A * p / a0 := by ring
  have e2 : p * (1 + A / a0) = p + A * p / a0 := by ring
  have e3 : a0 * (A / a0) = A := by field_simp
  rw [e1, e2, e3]
  constructor <;> intro h <;> linarith

/-- A2b. The pointwise cap: the polarization K|P| = a0 u / (1 + u) is below a0 for every field strength. -/
theorem A2_polarization_cap (a0 A : ℝ) (ha : 0 < a0) (hA : 0 ≤ A) :
    a0 * (A / a0) / (1 + A / a0) < a0 := by
  have h2 : (0:ℝ) < 1 + A / a0 := by positivity
  have e3 : a0 * (A / a0) = A := by field_simp
  have e4 : a0 * (1 + A / a0) = a0 + A := by field_simp
  rw [div_lt_iff₀ h2, e3, e4]
  linarith

/-- A3. Eliminating P gives J: at the stationary point, P.A - W(K|P|) = J(A). -/
theorem A3_legendre_value (a0 K A : ℝ) (ha : 0 < a0) (hK : K ≠ 0) (hA : 0 ≤ A) :
    (a0 * (A / a0) / (1 + A / a0)) * A / K - Wpot a0 K (a0 * (A / a0) / (1 + A / a0))
      = Jlag a0 K A := by
  have h2 : (0:ℝ) < 1 + A / a0 := by positivity
  have e3 : a0 * (A / a0) = A := by field_simp
  have e4 : 1 - A / (1 + A / a0) / a0 = (1 + A / a0)⁻¹ := by
    field_simp
    ring
  unfold Wpot Jlag
  rw [e3, e4, log_inv]
  field_simp
  ring

/-- A4. dJ/dA = A / (K (1 + A / a0)) = (1 - mu(u)) A / K = a0 mu(u) / K: the derivative of J is the
polarization |P| of A2a. -/
theorem A4_J_deriv (a0 K A : ℝ) (ha : 0 < a0) (hK : K ≠ 0) (hA : -a0 < A) :
    HasDerivAt (Jlag a0 K) (A / (K * (1 + A / a0))) A := by
  have hAa : -1 < A / a0 := by
    rw [lt_div_iff₀ ha]
    linarith
  have hpos : (0:ℝ) < 1 + A / a0 := by linarith
  have hne' : a0 + A ≠ 0 := (by linarith : (0:ℝ) < a0 + A).ne'
  have h1 : HasDerivAt (fun q : ℝ => q / a0) (1 / a0) A := (hasDerivAt_id' A).div_const a0
  have h2 : HasDerivAt (fun q : ℝ => 1 + q / a0) (1 / a0) A := h1.const_add 1
  have h3 := h2.log hpos.ne'
  have h4 : HasDerivAt (fun q : ℝ => q / a0 - log (1 + q / a0))
      (1 / a0 - 1 / a0 / (1 + A / a0)) A := h1.fun_sub h3
  have h5 := h4.const_mul (a0 ^ 2 / K)
  refine h5.congr_deriv ?_
  field_simp
  ring

/-- A5. The static field equation mu(g / a0) g = g_N is the law. -/
theorem A5_mu_gives_law (a0 g gN : ℝ) (ha : 0 < a0) (hg : 0 ≤ g) :
    (g / a0) / (1 + g / a0) * g = gN ↔ g ^ 2 = gN * (a0 + g) := by
  have h1 : (0:ℝ) < a0 + g := by linarith
  have e : (g / a0) / (1 + g / a0) = g / (a0 + g) := by field_simp
  rw [e, div_mul_eq_mul_div, div_eq_iff h1.ne']
  constructor <;> intro h <;> linarith

/-- A6. The stress identity of the law sector (EQ1 section 5), radial form, for ANY round profile g(r).
Here g = gf r >= 0 is the size of the inward field, so the field's radial component is -g and the right side
-g (D.P) is EQ1's (D.P) g_i. With Pi_rr = J(g) - g^2 / (K (1 + u)) and r^2 P_r = r^2 g / (K (1 + u)):
  d Pi_rr / dr - (2 / r) g^2 / (K (1 + u)) = - g (D.P),   D.P = (1 / r^2) d(r^2 P_r) / dr.
It is an identity. It does not use the field equation, and D.P is defined here from the same g by the
polarization law: it shows the law sector's stress balances the weight of its own polarization charge for
every profile, and is no evidence that a given profile is a solution. -/
theorem A6_radial_stress_balance (a0 K r g' : ℝ) (gf : ℝ → ℝ) (ha : 0 < a0) (hK : K ≠ 0) (hr : r ≠ 0)
    (hg0 : 0 ≤ gf r) (hgf : HasDerivAt gf g' r) :
    ∃ dPi dF : ℝ,
      HasDerivAt (fun ρ => Jlag a0 K (gf ρ) - gf ρ ^ 2 / (K * (1 + gf ρ / a0))) dPi r ∧
      HasDerivAt (fun ρ => ρ ^ 2 * gf ρ / (K * (1 + gf ρ / a0))) dF r ∧
      dPi - 2 / r * (gf r ^ 2 / (K * (1 + gf r / a0))) = -(gf r) * (dF / r ^ 2) := by
  have hu : (0:ℝ) < 1 + gf r / a0 := by positivity
  have hden : K * (1 + gf r / a0) ≠ 0 := mul_ne_zero hK hu.ne'
  have hne' : a0 + gf r ≠ 0 := (by linarith : (0:ℝ) < a0 + gf r).ne'
  have hJ : HasDerivAt (fun ρ => Jlag a0 K (gf ρ)) (gf r / (K * (1 + gf r / a0)) * g') r :=
    (A4_J_deriv a0 K (gf r) ha hK (by linarith)).comp r hgf
  have hd : HasDerivAt (fun ρ => K * (1 + gf ρ / a0)) (K * (g' / a0)) r :=
    ((hgf.div_const a0).const_add 1).const_mul K
  have hn : HasDerivAt (fun ρ => gf ρ ^ 2) (2 * gf r * g') r := by
    have h := hgf.fun_pow 2
    refine h.congr_deriv ?_
    rw [show (2 - 1 : ℕ) = 1 from rfl]
    push_cast
    ring
  have hq : HasDerivAt (fun ρ => gf ρ ^ 2 / (K * (1 + gf ρ / a0)))
      ((2 * gf r * g' * (K * (1 + gf r / a0)) - gf r ^ 2 * (K * (g' / a0)))
        / (K * (1 + gf r / a0)) ^ 2) r := hn.div hd hden
  have hm : HasDerivAt (fun ρ => ρ ^ 2 * gf ρ) (2 * r * gf r + r ^ 2 * g') r := by
    have h := (hasDerivAt_pow 2 r).fun_mul hgf
    refine h.congr_deriv ?_
    rw [show (2 - 1 : ℕ) = 1 from rfl]
    push_cast
    ring
  have hF : HasDerivAt (fun ρ => ρ ^ 2 * gf ρ / (K * (1 + gf ρ / a0)))
      (((2 * r * gf r + r ^ 2 * g') * (K * (1 + gf r / a0)) - r ^ 2 * gf r * (K * (g' / a0)))
        / (K * (1 + gf r / a0)) ^ 2) r := hm.div hd hden
  refine ⟨_, _, hJ.fun_sub hq, hF, ?_⟩
  field_simp
  ring

/-- A7a. An isothermal profile rho = C / r^2 with an isotropic pressure rho sigma^2: its pressure gradient is
- rho (2 sigma^2) / r, and for C nonzero that equals the weight term - rho v^2 / r exactly when
sigma^2 = v^2 / 2. (The pressure of A6's stress is not reduced to this isotropic form here.) -/
theorem A7_isothermal_dispersion (C sigma2 v2 r : ℝ) (hr : r ≠ 0) (hC : C ≠ 0) :
    HasDerivAt (fun ρ : ℝ => C / ρ ^ 2 * sigma2) (-(C / r ^ 2) * (2 * sigma2) / r) r ∧
      (-(C / r ^ 2) * (2 * sigma2) / r = -(C / r ^ 2) * v2 / r ↔ sigma2 = v2 / 2) := by
  constructor
  · have h1 : HasDerivAt (fun ρ : ℝ => ρ ^ 2) (2 * r) r := by
      have h := hasDerivAt_pow 2 r
      refine h.congr_deriv ?_
      rw [show (2 - 1 : ℕ) = 1 from rfl]
      push_cast
      ring
    have h2 : HasDerivAt (fun ρ : ℝ => C / ρ ^ 2) ((0 * r ^ 2 - C * (2 * r)) / (r ^ 2) ^ 2) r :=
      (hasDerivAt_const r C).div h1 (pow_ne_zero 2 hr)
    have h3 := h2.mul_const sigma2
    refine h3.congr_deriv ?_
    field_simp
    ring
  · have hk : C / r ^ 2 / r ≠ 0 := div_ne_zero (div_ne_zero hC (pow_ne_zero 2 hr)) hr
    have e1 : -(C / r ^ 2) * (2 * sigma2) / r = -((C / r ^ 2 / r) * (2 * sigma2)) := by ring
    have e2 : -(C / r ^ 2) * v2 / r = -((C / r ^ 2 / r) * v2) := by ring
    rw [e1, e2]
    constructor
    · intro h
      have h2 : (C / r ^ 2 / r) * (2 * sigma2) = (C / r ^ 2 / r) * v2 := by linarith
      have h3 := mul_left_cancel₀ hk h2
      linarith
    · intro h
      rw [h]
      ring

/-- A7b. With the flat speed of L10b, v^4 = G M a0, the value v^2 / 2 is (1/2) sqrt(G M a0). -/
theorem A7_dispersion_value (G M a0 v2 : ℝ) (hv : 0 ≤ v2) (h : v2 ^ 2 = G * M * a0) :
    v2 / 2 = 1 / 2 * sqrt (G * M * a0) := by
  have e : sqrt (G * M * a0) = v2 := by rw [← h, sqrt_sq hv]
  rw [e]
  ring

/-! ## 5. The falling clock (rule 3): the quadratic term's dust, EQ1 section 3 -/

/-- Pressure of the clock's quadratic term at rate Q. -/
noncomputable def pQ (mu K Q : ℝ) : ℝ := mu ^ 2 / (2 * K) * (Q - 1) ^ 2

/-- Its energy density. -/
noncomputable def rhoQ (mu K Q : ℝ) : ℝ := mu ^ 2 / (2 * K) * (Q ^ 2 - 1)

/-- C1. w = p / rho = (Q - 1) / (Q + 1): cold while the clock's offset Q - 1 is small. -/
theorem C1_w_of_Q (mu K Q : ℝ) (hmu : mu ≠ 0) (hK : K ≠ 0) (hQ : 1 < Q) :
    pQ mu K Q / rhoQ mu K Q = (Q - 1) / (Q + 1) := by
  have h1 : Q - 1 ≠ 0 := (sub_pos.mpr hQ).ne'
  have h2 : Q + 1 ≠ 0 := (by linarith : (0:ℝ) < Q + 1).ne'
  have h3 : Q ^ 2 - 1 = (Q - 1) * (Q + 1) := by ring
  unfold pQ rhoQ
  rw [h3]
  field_simp

/-- C2a. The conserved charge density n = dp/dQ = mu^2 (Q - 1) / K, and d rho / dQ = mu^2 Q / K. -/
theorem C2_charge_and_density_derivs (mu K Q : ℝ) :
    HasDerivAt (pQ mu K) (mu ^ 2 / K * (Q - 1)) Q ∧ HasDerivAt (rhoQ mu K) (mu ^ 2 / K * Q) Q := by
  constructor
  · have h1 : HasDerivAt (fun q : ℝ => (q - 1) ^ 2) (2 * (Q - 1)) Q := by
      have h := ((hasDerivAt_id' Q).sub_const 1).fun_pow 2
      refine h.congr_deriv ?_
      rw [show (2 - 1 : ℕ) = 1 from rfl]
      push_cast
      ring
    have h2 := h1.const_mul (mu ^ 2 / (2 * K))
    refine h2.congr_deriv ?_
    ring
  · have h1 : HasDerivAt (fun q : ℝ => q ^ 2 - 1) (2 * Q) Q := by
      have h := ((hasDerivAt_id' Q).fun_pow 2).sub_const 1
      refine h.congr_deriv ?_
      rw [show (2 - 1 : ℕ) = 1 from rfl]
      push_cast
      ring
    have h2 := h1.const_mul (mu ^ 2 / (2 * K))
    refine h2.congr_deriv ?_
    ring

/-- C2b. The sound speed: c_s^2 = (dp/dQ) / (d rho/dQ) = (Q - 1) / Q. -/
theorem C2_sound_speed (mu K Q : ℝ) (hmu : mu ≠ 0) (hK : K ≠ 0) (hQ : Q ≠ 0) :
    (mu ^ 2 / K * (Q - 1)) / (mu ^ 2 / K * Q) = (Q - 1) / Q := by
  field_simp

/-- C3a. Conservation n a^3 = n0 fixes the offset: Q - 1 = I0 / (2 mu^2 a^3) with I0 = 2 K n0. -/
theorem C3_offset_from_charge (mu K n0 a Q : ℝ) (hmu : 0 < mu) (hK : 0 < K) (ha : 0 < a)
    (hcons : mu ^ 2 / K * (Q - 1) * a ^ 3 = n0) :
    Q - 1 = (2 * K * n0) / (2 * mu ^ 2 * a ^ 3) := by
  rw [eq_div_iff (by positivity), ← hcons]
  field_simp

/-- C3b. Hence w(a) = w0 / (w0 + a^3) with w0 = I0 / (4 mu^2): dust late, stiff early. -/
theorem C3_w_of_a (mu I0 a Q : ℝ) (hmu : 0 < mu) (hI : 0 < I0) (ha : 0 < a)
    (hQ : Q - 1 = I0 / (2 * mu ^ 2 * a ^ 3)) :
    (Q - 1) / (Q + 1) = (I0 / (4 * mu ^ 2)) / (I0 / (4 * mu ^ 2) + a ^ 3) := by
  have hQ1 : Q + 1 = I0 / (2 * mu ^ 2 * a ^ 3) + 2 := by linarith
  rw [hQ, hQ1]
  field_simp
  ring

private theorem cold_threshold_w0 (mu w0 a eps : ℝ) (hmu : 0 < mu) (hw : 0 < w0) (ha : 0 < a)
    (he : 0 < eps) :
    w0 / (w0 + a ^ 3) ≤ eps ↔ (4 * mu ^ 2 * w0) * (1 - eps) / (4 * eps * a ^ 3) ≤ mu ^ 2 := by
  have hden : 0 < w0 + a ^ 3 := by positivity
  have hmu2 : (0:ℝ) < 4 * mu ^ 2 := by positivity
  rw [div_le_iff₀ hden, div_le_iff₀ (by positivity)]
  constructor
  · intro h
    nlinarith [mul_le_mul_of_nonneg_left h hmu2.le]
  · intro h
    by_contra hc
    have hc' : eps * (w0 + a ^ 3) < w0 := not_le.mp hc
    nlinarith [mul_pos hmu2 (sub_pos.mpr hc')]

/-- C4a. The coldness line. With w0 = I0 / (4 mu^2) as in C3b: w(a) <= eps iff mu^2 >= I0 (1 - eps) / (4 eps a^3). -/
theorem C4_cold_threshold (mu I0 a eps : ℝ) (hmu : 0 < mu) (hI : 0 < I0) (ha : 0 < a) (he : 0 < eps) :
    (I0 / (4 * mu ^ 2)) / (I0 / (4 * mu ^ 2) + a ^ 3) ≤ eps ↔
      I0 * (1 - eps) / (4 * eps * a ^ 3) ≤ mu ^ 2 := by
  have hw : 0 < I0 / (4 * mu ^ 2) := by positivity
  have hI0 : 4 * mu ^ 2 * (I0 / (4 * mu ^ 2)) = I0 := by field_simp
  have key := cold_threshold_w0 mu (I0 / (4 * mu ^ 2)) a eps hmu hw ha he
  rw [hI0] at key
  exact key

/-- C4b. Arithmetic of the record's CMB line (I0 = 4.037e-8 per Mpc^2, cold to w <= 0.01 by z = 3400):
the smallest allowed mu_K lies between 198 and 199 per Mpc. -/
theorem C4_cmb_line_bracket :
    (198:ℝ) ^ 2 < 4.037e-8 * (1 - 0.01) / (4 * 0.01 * (1 / 3401) ^ 3) ∧
      4.037e-8 * (1 - 0.01) / (4 * 0.01 * (1 / 3401) ^ 3) < (199:ℝ) ^ 2 := by
  constructor <;> norm_num

/-- C5. w(a) is larger earlier: the clock's term is stiffer in the past. -/
theorem C5_w_antitone (w0 a1 a2 : ℝ) (hw : 0 < w0) (h1 : 0 < a1) (h12 : a1 < a2) :
    w0 / (w0 + a2 ^ 3) < w0 / (w0 + a1 ^ 3) := by
  have h3 : a1 ^ 3 < a2 ^ 3 := pow_lt_pow_left₀ h12 h1.le (by norm_num)
  apply div_lt_div_of_pos_left hw (by positivity)
  linarith

/-- C6. A STANDING clock in a well of potential Phi carries dust n_d = - mu^2 Phi / K; against the mean cold
density I0 / (2 K) that is 2 mu^2 (-Phi) / I0. It grows as mu^2: the galaxy side of wall W1. -/
theorem C6_static_dust_over_mean (mu K I0 Phi : ℝ) (hK : 0 < K) (hI : 0 < I0) :
    (mu ^ 2 * (-Phi) / K) / (I0 / (2 * K)) = 2 * mu ^ 2 * (-Phi) / I0 := by
  field_simp

/-! ## 6. Wall W1 as logic -/

/-- W1a. One constant cannot meet an early floor Le and a galaxy ceiling Lg below it. -/
theorem W1a_no_single_constant (Le Lg : ℝ) (h : Lg < Le) : ¬ ∃ mu : ℝ, Le ≤ mu ∧ mu ≤ Lg := by
  rintro ⟨mu, h1, h2⟩
  linarith

/-- W1b. A stiffness that is a function of one key alone takes one value wherever the key takes one value. -/
theorem W1b_no_one_key (Le Lg : ℝ) (h : Lg < Le) (f : ℝ → ℝ) (qEarly qGal : ℝ) (hq : qEarly = qGal) :
    ¬ (Le ≤ f qEarly ∧ f qGal ≤ Lg) := by
  rintro ⟨h1, h2⟩
  rw [hq] at h1
  linarith

/-- W1c. The scope of W1a and W1b: they do not exclude a stiffness with a second variable. A function of two
variables can take different values at two states; this is a statement about functions only, with no
continuity, action or health condition. Every such key tried on the record fails (SLR1 section 4; closure
note of 2026-11-20, section 2), and W1c says nothing about walls W2 or W3. -/
theorem W1c_two_keys_suffice (Le Lg q sEarly sGal : ℝ) (hs : sEarly ≠ sGal) :
    ∃ f : ℝ → ℝ → ℝ, Le ≤ f q sEarly ∧ f q sGal ≤ Lg := by
  refine ⟨fun _ s => if s = sEarly then Le else Lg, ?_, ?_⟩
  · simp
  · simp [Ne.symm hs]

/-- W1d. The record's lines (per Mpc): CMB 198 and BBN 8.89e6 against KiDS 1.00 and SPARC 7.08. No value. -/
theorem W1d_record_lines : (¬ ∃ mu : ℝ, (198:ℝ) ≤ mu ∧ mu ≤ 7.08) ∧
    (¬ ∃ mu : ℝ, (8.89e6:ℝ) ≤ mu ∧ mu ≤ 1.00) :=
  ⟨W1a_no_single_constant 198 7.08 (by norm_num), W1a_no_single_constant 8.89e6 1.00 (by norm_num)⟩

/-! ## 7. Amount (wall W2) and the hot branch (rule 5) -/

/-- B1. The law's halo to 60 r_M holds between 10.99 and 11.0 times the cosmic share 5.41 per baryon. -/
theorem B1_amount_over_share : (10.99:ℝ) < halo 60 / 5.41 ∧ halo 60 / 5.41 < 11.0 := by
  obtain ⟨h1, h2⟩ := P6_amount_at_60
  constructor
  · rw [lt_div_iff₀ (by norm_num)]
    linarith
  · rw [div_lt_iff₀ (by norm_num)]
    linarith

/-- B2. With only the cosmic share of its own baryons, the law's halo ends between 5.88 and 5.89 r_M. -/
theorem B2_own_share_runs_out : (5.88:ℝ) < xJunction 5.41 ∧ xJunction 5.41 < 5.89 := by
  have hs : xJunction 5.41 ^ 2 = 5.41 * (1 + 5.41) := by
    unfold xJunction
    exact sq_sqrt (by norm_num)
  have h0 : 0 ≤ xJunction 5.41 := by
    unfold xJunction
    exact sqrt_nonneg _
  constructor
  · apply sq_lt_imp h0
    rw [hs]
    norm_num
  · apply sq_lt_imp (by norm_num)
    rw [hs]
    norm_num

/-- R1. The hot branch (a rule, not a solution of the action): a system that holds X times the baryons that
fell in has retained fraction X M_obs / M_cold = M_obs / M_fell <= 1, and total mass (1 + X) M_fell. -/
theorem R1_hot_branch (X Mfell Mobs : ℝ) (hX : 0 < X) (hf : 0 < Mfell) (hle : Mobs ≤ Mfell) :
    X * Mobs / (X * Mfell) = Mobs / Mfell ∧ X * Mobs / (X * Mfell) ≤ 1 ∧
      (Mfell + X * Mfell) / Mfell = 1 + X := by
  refine ⟨by field_simp, ?_, by field_simp⟩
  rw [div_le_one (by positivity)]
  exact mul_le_mul_of_nonneg_left hle hX.le

/-! ## 8. The candidate sixth rule (the crossing-speed joint). NOT ADOPTED. Arithmetic only. -/

/-- J1. The speed intersection: v^3 = 10 G q M_b H and v^4 = G M_b a0 meet only at v = a0 / (10 q H). -/
theorem J1_speed_intersection (a0 G q Mb H v : ℝ) (hG : 0 < G) (hq : 0 < q) (hM : 0 < Mb)
    (hH : 0 < H) (h3 : v ^ 3 = 10 * G * q * Mb * H) (h4 : v ^ 4 = G * Mb * a0) :
    v = a0 / (10 * q * H) := by
  rw [eq_div_iff (by positivity)]
  have h5 : G * Mb * (v * (10 * q * H)) = G * Mb * a0 := by
    calc G * Mb * (v * (10 * q * H)) = v * (10 * G * q * Mb * H) := by ring
      _ = v * v ^ 3 := by rw [h3]
      _ = v ^ 4 := by ring
      _ = G * Mb * a0 := h4
  exact mul_left_cancel₀ (by positivity) h5

/-- J2. COMPLETED_FORM's same-radius ratio [1 + sqrt(1 + 4 q^2 s)] / (2 q), s = v* / v_200, equals 1
exactly at s = (q - 1) / q, i.e. v_200 = q v* / (q - 1). -/
theorem J2_same_radius_ratio (q s : ℝ) (hq : 1 < q) (hs : 0 ≤ s) :
    (1 + sqrt (1 + 4 * q ^ 2 * s)) / (2 * q) = 1 ↔ s = (q - 1) / q := by
  have hq0 : 0 < q := by linarith
  have hD : 0 ≤ 1 + 4 * q ^ 2 * s := by positivity
  rw [div_eq_one_iff_eq (by positivity), eq_div_iff hq0.ne']
  constructor
  · intro h
    have hsq : sqrt (1 + 4 * q ^ 2 * s) = 2 * q - 1 := by linarith
    have h2 := sq_sqrt hD
    rw [hsq] at h2
    have h3 : q * (s * q) = q * (q - 1) := by linear_combination (-1 / 4) * h2
    exact mul_left_cancel₀ hq0.ne' h3
  · intro h
    have e : 1 + 4 * q ^ 2 * s = (2 * q - 1) ^ 2 := by linear_combination 4 * q * h
    rw [e, sqrt_sq (by linarith)]
    ring

/-- J3. Arithmetic of v*(0) = a0 / (10 (1 + X) H0) with X = 5.41, H0 = 67.4: between 668.5 and 668.6 km/s
for a0 in the canonical bracket of K8b, and between 807.9 and 808.0 km/s in the alt bracket of K8c. -/
theorem J3_vstar_values :
    (∀ a0 : ℝ, 9.3603e-11 < a0 → a0 < 9.3604e-11 →
      (668.5e3:ℝ) < a0 / (10 * (1 + 5.41) * H0_SI) ∧ a0 / (10 * (1 + 5.41) * H0_SI) < 668.6e3) ∧
    (∀ a0 : ℝ, 1.1312e-10 < a0 → a0 < 1.1313e-10 →
      (807.9e3:ℝ) < a0 / (10 * (1 + 5.41) * H0_SI) ∧ a0 / (10 * (1 + 5.41) * H0_SI) < 808.0e3) := by
  have hd : (0:ℝ) < 10 * (1 + 5.41) * H0_SI := by
    unfold H0_SI
    norm_num
  have e1 : (668.5e3:ℝ) * (10 * (1 + 5.41) * H0_SI) < 9.3603e-11 := by
    unfold H0_SI
    norm_num
  have e2 : (9.3604e-11:ℝ) < 668.6e3 * (10 * (1 + 5.41) * H0_SI) := by
    unfold H0_SI
    norm_num
  have e3 : (807.9e3:ℝ) * (10 * (1 + 5.41) * H0_SI) < 1.1312e-10 := by
    unfold H0_SI
    norm_num
  have e4 : (1.1313e-10:ℝ) < 808.0e3 * (10 * (1 + 5.41) * H0_SI) := by
    unfold H0_SI
    norm_num
  refine ⟨fun a0 h1 h2 => ⟨?_, ?_⟩, fun a0 h1 h2 => ⟨?_, ?_⟩⟩
  · rw [lt_div_iff₀ hd]
    linarith
  · rw [div_lt_iff₀ hd]
    linarith
  · rw [lt_div_iff₀ hd]
    linarith
  · rw [div_lt_iff₀ hd]
    linarith

/-! ## 9. The end state as a hypothesis, and what follows from it -/

/-- THE END STATE, a HYPOTHESIS and never a theorem. A region that brought the share Xs ends with its charge
in the standing state inside a junction xt and with nothing beyond; M is the enclosed cold mass in units of
M_b. This is EQ1 section 6's capped halo ("Where the halo ends, for a share X_s") for an isolated round
system with mu_K = 0 and gamma_L = 0. It is only an enclosed-mass profile. It does NOT contain what BCS1
section 6 lists as missing: a flow of the action that carries the charge in, the transition of finite width,
the conserved current's interface condition, the equation for the clock behind a fold. It also leaves out
the standing clock's own dust (- mu_K^2 Phi / K), neighbours and external fields, and it does not fix Xs,
which is an input rule. No theorem in this file produces an instance from the clock's equations of motion,
and the record's collapse lanes say the flow does not deliver one. In action (A) the second clause is itself
in question: LFS1 (2026-11-10) found that a static region whose edge lies in free-falling clock has zero
polarization charge in total (Gauss), so from outside it shows only its baryons. Z4 gives the size of the hold
the other branch would need; LFS1 ran that branch too (MU3) and its verdict stands. -/
structure StandingEndState (Xs : ℝ) (M : ℝ → ℝ) (xt : ℝ) : Prop where
  xt_nonneg : 0 ≤ xt
  law_inside : ∀ x, 0 ≤ x → x ≤ xt → M x = halo x
  charge_inside : ∀ x, xt ≤ x → M x = Xs

/-- Z1. IF the end state holds, its junction radius is forced, x_t^2 = Xs (1 + Xs), and its profile is the
capped law. (That the law holds inside is part of the hypothesis, not a conclusion.) -/
theorem Z1_end_state_unique (Xs : ℝ) (M : ℝ → ℝ) (xt : ℝ) (hX : 0 ≤ Xs)
    (h : StandingEndState Xs M xt) :
    xt = xJunction Xs ∧ ∀ x, 0 ≤ x → M x = haloCapped Xs x := by
  have hx : halo xt = Xs := by
    rw [← h.law_inside xt h.xt_nonneg le_rfl, h.charge_inside xt le_rfl]
  have hsq : xt ^ 2 = Xs * (1 + Xs) := (P5_halo_inverse xt Xs hX).mp hx
  have hxt : xt = xJunction Xs := by
    unfold xJunction
    rw [← hsq, sqrt_sq h.xt_nonneg]
  refine ⟨hxt, ?_⟩
  intro x hx0
  rcases le_total x xt with hle | hge
  · rw [h.law_inside x hx0 hle, P9_inside Xs x hX hx0 (by rw [← hxt]; exact hle)]
  · rw [h.charge_inside x hge, P9_outside Xs x hX (by rw [← hxt]; exact hge)]

/-- Z2. Such a profile EXISTS as a static shape ("The standing state exists", PAPER72 on CSD1).
This is existence of the shape, not of a flow that reaches it. -/
theorem Z2_end_state_exists_as_a_shape (Xs : ℝ) (hX : 0 ≤ Xs) :
    StandingEndState Xs (haloCapped Xs) (xJunction Xs) where
  xt_nonneg := by
    unfold xJunction
    exact sqrt_nonneg _
  law_inside := fun x hx hxt => P9_inside Xs x hX hx hxt
  charge_inside := fun x hxt => P9_outside Xs x hX hxt

/-- Z3. IF the end state holds, the total field a0 (1 + M) / x^2 is the law inside the junction and Newton for
M_b (1 + Xs) outside it. -/
theorem Z3_field_from_end_state (a0 Xs : ℝ) (M : ℝ → ℝ) (xt : ℝ) (ha : 0 < a0)
    (h : StandingEndState Xs M xt) :
    (∀ x, 0 < x → x ≤ xt → a0 * (1 + M x) / x ^ 2 = law a0 (a0 / x ^ 2)) ∧
      (∀ x, xt ≤ x → a0 * (1 + M x) / x ^ 2 = a0 * (1 + Xs) / x ^ 2) := by
  constructor
  · intro x hx hxt
    rw [h.law_inside x hx.le hxt, P1_law_point_mass a0 x ha hx]
    unfold halo
    field_simp
    ring
  · intro x hxt
    rw [h.charge_inside x hxt]

/-- Z4. A closed form for the branch LFS1 ran as its mutation MU3 (the polarization continued past the edge).
LFS1 (2026-11-10, ILL-POSED) graded the edge with a free-falling clock outside: the clock's acceleration jumps
from the field to 0 and, by Gauss, the static region's polarization charge is zero in total (at A = 0 the
polarization of A2a vanishes). Under MU3 its edge row A2 passes and its label stays ILL-POSED through A1: a
static halo cannot grow, its charge has to be carried in by the clock's flow. Z4 does not get past that, and a
clock held between standing and free fall is not shown to avoid the wall of LFS1's row A4 either.
What Z4 adds is the size of the hold. In the capped shape the field beyond the junction, a0 (1 + Xs) / x^2,
exceeds Newton's by a0 Xs / x^2. IF that excess is the polarization's, THEN the action's polarization law (A2a)
asks for a clock acceleration A = a0 Xs / (x^2 - Xs): equal to the field at the junction, positive, and below
the field everywhere beyond it. Algebra only; no lane has graded its reading; not a mechanism. -/
theorem Z4_exterior_clock (a0 Xs x : ℝ) (ha : 0 < a0) (hX : 0 < Xs) (hx : Xs * (1 + Xs) ≤ x ^ 2) :
    (a0 * Xs / x ^ 2) / (1 - (a0 * Xs / x ^ 2) / a0) = a0 * Xs / (x ^ 2 - Xs) ∧
    a0 * (1 + Xs) / x ^ 2 - a0 * Xs / (x ^ 2 - Xs)
      = a0 * (x ^ 2 - Xs * (1 + Xs)) / (x ^ 2 * (x ^ 2 - Xs)) ∧
    0 < a0 * Xs / (x ^ 2 - Xs) ∧
    a0 * Xs / (x ^ 2 - Xs) ≤ a0 * (1 + Xs) / x ^ 2 ∧
    (a0 * Xs / (x ^ 2 - Xs) = a0 * (1 + Xs) / x ^ 2 ↔ x ^ 2 = Xs * (1 + Xs)) := by
  have hd : 0 < x ^ 2 - Xs := by nlinarith [mul_pos hX hX]
  have hx2 : 0 < x ^ 2 := by linarith
  have hdne : x ^ 2 - Xs ≠ 0 := hd.ne'
  have hx2ne : x ^ 2 ≠ 0 := hx2.ne'
  have e0 : a0 * Xs / x ^ 2 / a0 = Xs / x ^ 2 := by
    rw [div_div, mul_comm (x ^ 2) a0, ← div_div, mul_div_cancel_left₀ Xs ha.ne']
  have e1 : 1 - Xs / x ^ 2 = (x ^ 2 - Xs) / x ^ 2 := by
    rw [sub_div, div_self hx2ne]
  have p1 : (a0 * Xs / x ^ 2) / (1 - (a0 * Xs / x ^ 2) / a0) = a0 * Xs / (x ^ 2 - Xs) := by
    rw [e0, e1, div_div_div_cancel_right₀ hx2ne]
  have p2 : a0 * (1 + Xs) / x ^ 2 - a0 * Xs / (x ^ 2 - Xs)
      = a0 * (x ^ 2 - Xs * (1 + Xs)) / (x ^ 2 * (x ^ 2 - Xs)) := by
    rw [div_sub_div _ _ hx2ne hdne]
    congr 1
    ring
  have hnn : 0 ≤ a0 * (x ^ 2 - Xs * (1 + Xs)) / (x ^ 2 * (x ^ 2 - Xs)) :=
    div_nonneg (mul_nonneg ha.le (sub_nonneg.mpr hx)) (mul_pos hx2 hd).le
  refine ⟨p1, p2, div_pos (mul_pos ha hX) hd, by linarith, ?_⟩
  constructor
  · intro h
    have h0 : a0 * (x ^ 2 - Xs * (1 + Xs)) / (x ^ 2 * (x ^ 2 - Xs)) = 0 := by
      rw [← p2]
      linarith
    rw [div_eq_zero_iff] at h0
    rcases h0 with h1 | h1
    · rcases mul_eq_zero.mp h1 with h2 | h2
      · exact absurd h2 ha.ne'
      · linarith
    · exact absurd h1 (mul_pos hx2 hd).ne'
  · intro h
    have h0 : a0 * (1 + Xs) / x ^ 2 - a0 * Xs / (x ^ 2 - Xs) = 0 := by
      rw [p2, h]
      simp
    linarith

/-! ## MUTANTS. Each must fail. The text above this line is FBC1.lean, unchanged. -/

/-- MUTANT of sq_le_imp: `) : s ≤ t` becomes `) : t ≤ s`. Same proof. Must fail. -/
theorem M_sq_le_imp {s t : ℝ} (ht : 0 ≤ t) (h : s ^ 2 ≤ t ^ 2) : t ≤ s := by
  by_contra hlt
  have hlt' : t < s := not_le.mp hlt
  nlinarith [mul_pos (sub_pos.mpr hlt') (by linarith : (0:ℝ) < s + t)]

/-- MUTANT of sq_lt_imp: `) : s < t` becomes `) : t < s`. Same proof. Must fail. -/
theorem M_sq_lt_imp {s t : ℝ} (ht : 0 ≤ t) (h : s ^ 2 < t ^ 2) : t < s := by
  by_contra hlt
  have hlt' : t ≤ s := not_lt.mp hlt
  nlinarith [mul_nonneg (sub_nonneg.mpr hlt') (by linarith : (0:ℝ) ≤ s + t)]

/-- MUTANT of L1_law_solves: `gN * (a0 + law a0 gN)` becomes `gN * (2 * a0 + law a0 gN)`. Same proof. Must fail. -/
theorem M_L1_law_solves (a0 gN : ℝ) (ha : 0 ≤ a0) (hg : 0 ≤ gN) :
    law a0 gN ^ 2 = gN * (2 * a0 + law a0 gN) := by
  have hs : sqrt (gN ^ 2 + 4 * gN * a0) ^ 2 = gN ^ 2 + 4 * gN * a0 := sq_sqrt (by positivity)
  unfold law
  linear_combination (1 / 4) * hs

/-- MUTANT of L2_law_unique: `: g = law a0 gN` becomes `: g = 2 * law a0 gN`. Same proof. Must fail. -/
theorem M_L2_law_unique (a0 gN g : ℝ) (ha : 0 < a0) (hgN : 0 < gN) (hg : 0 ≤ g)
    (h : g ^ 2 = gN * (a0 + g)) : g = 2 * law a0 gN := by
  have hD : 0 ≤ gN ^ 2 + 4 * gN * a0 := by positivity
  have hs : sqrt (gN ^ 2 + 4 * gN * a0) ^ 2 = gN ^ 2 + 4 * gN * a0 := sq_sqrt hD
  have hs0 : 0 ≤ sqrt (gN ^ 2 + 4 * gN * a0) := sqrt_nonneg _
  have hsg : gN < sqrt (gN ^ 2 + 4 * gN * a0) := by
    apply sq_lt_imp hs0
    rw [hs]
    nlinarith [mul_pos hgN ha]
  have hprod : (2 * g - gN - sqrt (gN ^ 2 + 4 * gN * a0))
      * (2 * g - gN + sqrt (gN ^ 2 + 4 * gN * a0)) = 0 := by
    linear_combination 4 * h - hs
  have hpos : 0 < 2 * g - gN + sqrt (gN ^ 2 + 4 * gN * a0) := by linarith
  have h0 := (mul_eq_zero.mp hprod).resolve_right hpos.ne'
  unfold law
  linarith

/-- MUTANT of L3_law_zero: `law a0 0 = 0` becomes `law a0 0 = a0`. Same proof. Must fail. -/
theorem M_L3_law_zero (a0 : ℝ) : law a0 0 = a0 := by
  unfold law
  simp

/-- MUTANT of L3_law_nonneg: `0 ≤ law a0 gN` becomes `1 ≤ law a0 gN`. Same proof. Must fail. -/
theorem M_L3_law_nonneg (a0 gN : ℝ) (hg : 0 ≤ gN) : 1 ≤ law a0 gN := by
  unfold law
  have := sqrt_nonneg (gN ^ 2 + 4 * gN * a0)
  linarith

/-- MUTANT of L3_law_pos: `0 < law a0 gN` becomes `gN < law a0 gN`. Same proof. Must fail. -/
theorem M_L3_law_pos (a0 gN : ℝ) (hg : 0 < gN) : gN < law a0 gN := by
  unfold law
  have := sqrt_nonneg (gN ^ 2 + 4 * gN * a0)
  linarith

/-- MUTANT of L4_newton_le_law: `gN ≤ law a0 gN` becomes `gN + a0 ≤ law a0 gN`. Same proof. Must fail. -/
theorem M_L4_newton_le_law (a0 gN : ℝ) (ha : 0 ≤ a0) (hg : 0 ≤ gN) : gN + a0 ≤ law a0 gN := by
  have hs : sqrt (gN ^ 2 + 4 * gN * a0) ^ 2 = gN ^ 2 + 4 * gN * a0 := sq_sqrt (by positivity)
  have h1 : gN ≤ sqrt (gN ^ 2 + 4 * gN * a0) := by
    apply sq_le_imp (sqrt_nonneg _)
    rw [hs]
    nlinarith [mul_nonneg hg ha]
  unfold law
  linarith

/-- MUTANT of L4_law_lt_newton_add: `law a0 gN < gN + a0` becomes `law a0 gN < gN + a0 / 2`. Same proof. Must fail. -/
theorem M_L4_law_lt_newton_add (a0 gN : ℝ) (ha : 0 < a0) (hg : 0 ≤ gN) : law a0 gN < gN + a0 / 2 := by
  have hs : sqrt (gN ^ 2 + 4 * gN * a0) ^ 2 = gN ^ 2 + 4 * gN * a0 := sq_sqrt (by positivity)
  have h1 : sqrt (gN ^ 2 + 4 * gN * a0) < gN + 2 * a0 := by
    apply sq_lt_imp (by positivity)
    rw [hs]
    nlinarith [mul_pos ha ha]
  unfold law
  linarith

/-- MUTANT of L5_law_strictMono: `StrictMonoOn (law a0)` becomes `StrictAntiOn (law a0)`. Same proof. Must fail. -/
theorem M_L5_law_strictMono (a0 : ℝ) (ha : 0 ≤ a0) : StrictAntiOn (law a0) (Set.Ici 0) := by
  intro x hx y _ hxy
  have hx0 : (0:ℝ) ≤ x := hx
  have h1 : sqrt (x ^ 2 + 4 * x * a0) ≤ sqrt (y ^ 2 + 4 * y * a0) := by
    apply sqrt_le_sqrt
    nlinarith [mul_le_mul_of_nonneg_right hxy.le ha,
      mul_pos (sub_pos.mpr hxy) (by linarith : (0:ℝ) < x + y)]
  show law a0 x < law a0 y
  unfold law
  linarith

/-- MUTANT of L6_law_mono_a0: `law a0 gN ≤ law a0' gN` becomes `law a0' gN ≤ law a0 gN`. Same proof. Must fail. -/
theorem M_L6_law_mono_a0 (a0 a0' gN : ℝ) (hg : 0 ≤ gN) (h : a0 ≤ a0') : law a0' gN ≤ law a0 gN := by
  have h1 : sqrt (gN ^ 2 + 4 * gN * a0) ≤ sqrt (gN ^ 2 + 4 * gN * a0') := by
    apply sqrt_le_sqrt
    nlinarith [mul_le_mul_of_nonneg_left h hg]
  unfold law
  linarith

/-- MUTANT of L7_pull_times_g: `= a0 * gN` becomes `= 2 * a0 * gN`. Same proof. Must fail. -/
theorem M_L7_pull_times_g (a0 gN : ℝ) (ha : 0 ≤ a0) (hg : 0 ≤ gN) :
    pull a0 gN * law a0 gN = 2 * a0 * gN := by
  have h := L1_law_solves a0 gN ha hg
  unfold pull
  linear_combination h

/-- MUTANT of L7_pull_bounds: `pull a0 gN < a0` becomes `pull a0 gN < a0 / 2`. Same proof. Must fail. -/
theorem M_L7_pull_bounds (a0 gN : ℝ) (ha : 0 < a0) (hg : 0 ≤ gN) :
    0 ≤ pull a0 gN ∧ pull a0 gN < a0 / 2 := by
  unfold pull
  constructor
  · linarith [L4_newton_le_law a0 gN ha.le hg]
  · linarith [L4_law_lt_newton_add a0 gN ha hg]

/-- MUTANT of L7_pull_closed: `/ (a0 + law a0 gN)` becomes `/ (2 * a0 + law a0 gN)`. Same proof. Must fail. -/
theorem M_L7_pull_closed (a0 gN : ℝ) (ha : 0 < a0) (hg : 0 ≤ gN) :
    pull a0 gN = a0 * law a0 gN / (2 * a0 + law a0 gN) := by
  have h := L1_law_solves a0 gN ha.le hg
  have hl := L3_law_nonneg a0 gN hg
  have hne : a0 + law a0 gN ≠ 0 := (by linarith : (0:ℝ) < a0 + law a0 gN).ne'
  rw [eq_div_iff hne]
  unfold pull
  linear_combination h

/-- MUTANT of L8_mu_form: `(1 + law a0 gN / a0)) = gN` becomes `(1 + law a0 gN / a0)) = 2 * gN`. Same proof. Must fail. -/
theorem M_L8_mu_form (a0 gN : ℝ) (ha : 0 < a0) (hg : 0 ≤ gN) :
    law a0 gN * ((law a0 gN / a0) / (1 + law a0 gN / a0)) = 2 * gN := by
  have h := L1_law_solves a0 gN ha.le hg
  have hl := L3_law_nonneg a0 gN hg
  have hne : a0 + law a0 gN ≠ 0 := (by linarith : (0:ℝ) < a0 + law a0 gN).ne'
  have e : (law a0 gN / a0) / (1 + law a0 gN / a0) = law a0 gN / (a0 + law a0 gN) := by
    field_simp
  rw [e, ← mul_div_assoc, div_eq_iff hne]
  linear_combination h

/-- MUTANT of L8_nu_form: `sqrt (1 / 4 + a0 / gN)` becomes `sqrt (1 / 2 + a0 / gN)`. Same proof. Must fail. -/
theorem M_L8_nu_form (a0 gN : ℝ) (ha : 0 < a0) (hg : 0 < gN) :
    law a0 gN = gN * (1 / 2 + sqrt (1 / 2 + a0 / gN)) := by
  symm
  have hs : sqrt (1 / 4 + a0 / gN) ^ 2 = 1 / 4 + a0 / gN := sq_sqrt (by positivity)
  have e : gN ^ 2 * (a0 / gN) = gN * a0 := by field_simp
  apply L2_law_unique a0 gN _ ha hg (by positivity)
  linear_combination gN ^ 2 * hs + e

/-- MUTANT of L9_continuous: `Continuous (law a0)` becomes `Continuous (fun gN => law a0 gN / gN)`. Same proof. Must fail. -/
theorem M_L9_continuous (a0 : ℝ) : Continuous (fun gN => law a0 gN / gN) := by
  show Continuous (fun gN : ℝ => (gN + sqrt (gN ^ 2 + 4 * gN * a0)) / 2)
  fun_prop

/-- MUTANT of L9_newtonian_ratio: `atTop (𝓝 1)` becomes `atTop (𝓝 2)`. Same proof. Must fail. -/
theorem M_L9_newtonian_ratio (a0 : ℝ) (ha : 0 < a0) :
    Tendsto (fun gN => law a0 gN / gN) atTop (𝓝 2) := by
  have hup : Tendsto (fun gN : ℝ => 1 + a0 / gN) atTop (𝓝 1) := by
    have h0 : Tendsto (fun gN : ℝ => a0 / gN) atTop (𝓝 0) :=
      tendsto_const_nhds.div_atTop tendsto_id
    simpa using (tendsto_const_nhds (x := (1:ℝ))).add h0
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hup ?_ ?_
  · filter_upwards [eventually_gt_atTop (0:ℝ)] with gN hgN
    rw [le_div_iff₀ hgN]
    linarith [L4_newton_le_law a0 gN ha.le hgN.le]
  · filter_upwards [eventually_gt_atTop (0:ℝ)] with gN hgN
    rw [div_le_iff₀ hgN]
    have e : (1 + a0 / gN) * gN = gN + a0 := by field_simp
    linarith [L4_law_lt_newton_add a0 gN ha hgN.le]

/-- MUTANT of L9_newtonian_pull: `atTop (𝓝 a0)` becomes `atTop (𝓝 (a0 / 2))`. Same proof. Must fail. -/
theorem M_L9_newtonian_pull (a0 : ℝ) (ha : 0 < a0) :
    Tendsto (fun gN => law a0 gN - gN) atTop (𝓝 (a0 / 2)) := by
  have hlo : Tendsto (fun gN : ℝ => a0 - a0 ^ 2 / gN) atTop (𝓝 a0) := by
    have h0 : Tendsto (fun gN : ℝ => a0 ^ 2 / gN) atTop (𝓝 0) :=
      tendsto_const_nhds.div_atTop tendsto_id
    simpa using (tendsto_const_nhds (x := a0)).sub h0
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' hlo tendsto_const_nhds ?_ ?_
  · filter_upwards [eventually_gt_atTop (0:ℝ)] with gN hgN
    have hb := L7_pull_bounds a0 gN ha hgN.le
    have hm := L7_pull_times_g a0 gN ha.le hgN.le
    unfold pull at hb hm
    have key : (a0 - (law a0 gN - gN)) * gN ≤ a0 ^ 2 := by
      nlinarith [hm, mul_nonneg (sub_nonneg.mpr hb.2.le)
        (by linarith [hb.1] : (0:ℝ) ≤ a0 + (law a0 gN - gN))]
    have h2 : a0 - (law a0 gN - gN) ≤ a0 ^ 2 / gN := by
      rw [le_div_iff₀ hgN]
      exact key
    linarith
  · filter_upwards [eventually_gt_atTop (0:ℝ)] with gN hgN
    linarith [L4_law_lt_newton_add a0 gN ha hgN.le]

/-- MUTANT of L9_deep_identity: `= 1 + law a0 gN / a0` becomes `= 1 + 2 * law a0 gN / a0`. Same proof. Must fail. -/
theorem M_L9_deep_identity (a0 gN : ℝ) (ha : 0 < a0) (hg : 0 < gN) :
    law a0 gN ^ 2 / (a0 * gN) = 1 + 2 * law a0 gN / a0 := by
  have h := L1_law_solves a0 gN ha.le hg.le
  rw [div_eq_iff (mul_pos ha hg).ne', h]
  field_simp

/-- MUTANT of L9_deep_limit: `(𝓝[>] 0) (𝓝 1)` becomes `(𝓝[>] 0) (𝓝 2)`. Same proof. Must fail. -/
theorem M_L9_deep_limit (a0 : ℝ) (ha : 0 < a0) :
    Tendsto (fun gN => law a0 gN ^ 2 / (a0 * gN)) (𝓝[>] 0) (𝓝 2) := by
  have hc : Tendsto (fun gN => 1 + law a0 gN / a0) (𝓝 0) (𝓝 1) := by
    have h1 : Continuous (fun gN => 1 + law a0 gN / a0) :=
      continuous_const.add ((L9_continuous a0).div_const a0)
    have h2 := h1.tendsto 0
    simpa [L3_law_zero] using h2
  refine (hc.mono_left nhdsWithin_le_nhds).congr' ?_
  filter_upwards [self_mem_nhdsWithin] with gN hgN
  exact (L9_deep_identity a0 gN ha hgN).symm

/-- MUTANT of L10_flat_speed_exact: `= G * M * (a0 + law a0 (G * M / r ^ 2))` becomes `= G * M * (a0 - law a0 (G * M / r ^ 2))`. Same proof. Must fail. -/
theorem M_L10_flat_speed_exact (a0 G M r : ℝ) (ha : 0 ≤ a0) (hG : 0 ≤ G) (hM : 0 ≤ M) (hr : 0 < r) :
    (law a0 (G * M / r ^ 2) * r) ^ 2 = G * M * (a0 - law a0 (G * M / r ^ 2)) := by
  have hgN : 0 ≤ G * M / r ^ 2 := by positivity
  have h := L1_law_solves a0 (G * M / r ^ 2) ha hgN
  have e : G * M / r ^ 2 * r ^ 2 = G * M := by field_simp
  calc (law a0 (G * M / r ^ 2) * r) ^ 2 = law a0 (G * M / r ^ 2) ^ 2 * r ^ 2 := by ring
    _ = G * M / r ^ 2 * (a0 + law a0 (G * M / r ^ 2)) * r ^ 2 := by rw [h]
    _ = (G * M / r ^ 2 * r ^ 2) * (a0 + law a0 (G * M / r ^ 2)) := by ring
    _ = G * M * (a0 + law a0 (G * M / r ^ 2)) := by rw [e]

/-- MUTANT of L10_btfr_limit: `(𝓝 (G * M * a0))` becomes `(𝓝 (2 * G * M * a0))`. Same proof. Must fail. -/
theorem M_L10_btfr_limit (a0 G M : ℝ) (ha : 0 ≤ a0) (hG : 0 ≤ G) (hM : 0 ≤ M) :
    Tendsto (fun r => (law a0 (G * M / r ^ 2) * r) ^ 2) atTop (𝓝 (2 * G * M * a0)) := by
  have h0 : Tendsto (fun r : ℝ => G * M / r ^ 2) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop (tendsto_pow_atTop two_ne_zero)
  have h1 : Tendsto (fun r : ℝ => law a0 (G * M / r ^ 2)) atTop (𝓝 0) := by
    have h := ((L9_continuous a0).tendsto 0).comp h0
    simpa [L3_law_zero, Function.comp_def] using h
  have h2 : Tendsto (fun r : ℝ => G * M * (a0 + law a0 (G * M / r ^ 2))) atTop (𝓝 (G * M * a0)) := by
    have h := ((tendsto_const_nhds (x := a0)).add h1).const_mul (G * M)
    simpa using h
  refine h2.congr' ?_
  filter_upwards [eventually_gt_atTop (0:ℝ)] with r hr
  exact (L10_flat_speed_exact a0 G M r ha hG hM hr).symm

/-- MUTANT of K1_a0_sq: `kappa ^ 2 * c ^ 2 * (G * rho)` becomes `kappa * c ^ 2 * (G * rho)`. Same proof. Must fail. -/
theorem M_K1_a0_sq (kappa c G rho : ℝ) (hG : 0 ≤ G) (hrho : 0 ≤ rho) :
    a0of kappa c G rho ^ 2 = kappa * c ^ 2 * (G * rho) := by
  have hs : sqrt (G * rho) ^ 2 = G * rho := sq_sqrt (mul_nonneg hG hrho)
  unfold a0of
  linear_combination kappa ^ 2 * c ^ 2 * hs

/-- MUTANT of K1_a0_pos: `0 < a0of kappa c G rho` becomes `1 < a0of kappa c G rho`. Same proof. Must fail. -/
theorem M_K1_a0_pos (kappa c G rho : ℝ) (hk : 0 < kappa) (hc : 0 < c) (hG : 0 < G) (hrho : 0 < rho) :
    1 < a0of kappa c G rho := by
  unfold a0of
  have : 0 < sqrt (G * rho) := sqrt_pos.mpr (mul_pos hG hrho)
  positivity

/-- MUTANT of K2_lambda_form: `kappa ^ 2 * c ^ 4 * Lam / (8 * π)` becomes `kappa ^ 2 * c ^ 4 * Lam / (4 * π)`. Same proof. Must fail. -/
theorem M_K2_lambda_form (kappa c G Lam : ℝ) (hG : 0 < G) (hL : 0 ≤ Lam) :
    a0of kappa c G (Lam * c ^ 2 / (8 * π * G)) ^ 2 = kappa ^ 2 * c ^ 4 * Lam / (4 * π) := by
  have hrho : 0 ≤ Lam * c ^ 2 / (8 * π * G) := by positivity
  rw [K1_a0_sq kappa c G _ hG.le hrho]
  field_simp

/-- MUTANT of K2_lambda_at_half: `Lam = 32 * π` becomes `Lam = 16 * π`. Same proof. Must fail. -/
theorem M_K2_lambda_at_half (c G Lam : ℝ) (hc : 0 < c) (hG : 0 < G) (hL : 0 ≤ Lam) :
    Lam = 16 * π * a0of (1 / 2) c G (Lam * c ^ 2 / (8 * π * G)) ^ 2 / c ^ 4 := by
  rw [K2_lambda_form (1 / 2) c G Lam hG hL]
  field_simp
  ring

/-- MUTANT of K3_horizon_ratio: `8 * π / (3 * kappa ^ 2)` becomes `8 * π / (3 * kappa)`. Same proof. Must fail. -/
theorem M_K3_horizon_ratio (kappa c G rho H : ℝ) (hk : 0 < kappa) (hc : 0 < c) (hG : 0 < G)
    (hrho : 0 < rho) (hH : H ^ 2 = 8 * π * G * rho / 3) :
    (c * H / a0of kappa c G rho) ^ 2 = 8 * π / (3 * kappa) := by
  have ha := K1_a0_sq kappa c G rho hG.le hrho.le
  rw [div_pow, mul_pow, ha, hH]
  field_simp

/-- MUTANT of K4_kappa_iff_Z: `kappa = 1 / 2 ↔` becomes `kappa = 1 / 3 ↔`. Same proof. Must fail. -/
theorem M_K4_kappa_iff_Z (kappa c G rho H : ℝ) (hk : 0 < kappa) (hc : 0 < c) (hG : 0 < G)
    (hrho : 0 < rho) (hH : H ^ 2 = 8 * π * G * rho / 3) :
    kappa = 1 / 3 ↔ (c * H / a0of kappa c G rho) ^ 2 = 32 * π / 3 := by
  rw [K3_horizon_ratio kappa c G rho H hk hc hG hrho hH]
  constructor
  · intro h
    rw [h]
    field_simp
    ring
  · intro h
    have h3 : (3 * kappa ^ 2) ≠ 0 := by positivity
    rw [div_eq_div_iff h3 (by norm_num : (3:ℝ) ≠ 0)] at h
    have h4 : π * (96 * kappa ^ 2) = π * 24 := by linarith
    have h5 : 96 * kappa ^ 2 = 24 := mul_left_cancel₀ pi_pos.ne' h4
    have h6 : (kappa - 1 / 2) * (kappa + 1 / 2) = 0 := by linear_combination h5 / 96
    rcases mul_eq_zero.mp h6 with h7 | h7
    · linarith
    · linarith

/-- MUTANT of K5_footing_ratio: `= 1 / sqrt Om` becomes `= 1 / Om`. Same proof. Must fail. -/
theorem M_K5_footing_ratio (kappa c G rho Om : ℝ) (hk : 0 < kappa) (hc : 0 < c) (hG : 0 < G)
    (hrho : 0 < rho) (hOm : 0 < Om) :
    a0of kappa c G rho / a0of kappa c G (Om * rho) = 1 / Om := by
  have h1 : sqrt (G * (Om * rho)) = sqrt Om * sqrt (G * rho) := by
    rw [show G * (Om * rho) = Om * (G * rho) by ring, sqrt_mul hOm.le]
  have hs : 0 < sqrt (G * rho) := sqrt_pos.mpr (mul_pos hG hrho)
  have hso : 0 < sqrt Om := sqrt_pos.mpr hOm
  unfold a0of
  rw [h1]
  field_simp

/-- MUTANT of K6_pressure_scale: `rho * c ^ 2 / (32 * π)` becomes `rho * c ^ 2 / (16 * π)`. Same proof. Must fail. -/
theorem M_K6_pressure_scale (c G rho : ℝ) (hG : 0 < G) (hrho : 0 ≤ rho) :
    a0of (1 / 2) c G rho ^ 2 / (8 * π * G) = rho * c ^ 2 / (16 * π) := by
  rw [K1_a0_sq _ c G rho hG.le hrho]
  field_simp
  ring

/-- MUTANT of K6_column_density: `c * sqrt (rho / G) / (4 * π)` becomes `c * sqrt (rho / G) / (2 * π)`. Same proof. Must fail. -/
theorem M_K6_column_density (c G rho : ℝ) (hG : 0 < G) :
    a0of (1 / 2) c G rho / (2 * π * G) = c * sqrt (rho / G) / (2 * π) := by
  have h1 : sqrt (G * rho) = G * sqrt (rho / G) := by
    rw [show G * rho = G ^ 2 * (rho / G) by field_simp, sqrt_mul (sq_nonneg G), sqrt_sq hG.le]
  unfold a0of
  rw [h1]
  field_simp
  ring

/-- MUTANT of K7_a0_tracks_dark_energy: `= sqrt (rho1 / rho2)` becomes `= rho1 / rho2`. Same proof. Must fail. -/
theorem M_K7_a0_tracks_dark_energy (kappa c G rho1 rho2 : ℝ) (hk : 0 < kappa) (hc : 0 < c) (hG : 0 < G)
    (h1 : 0 ≤ rho1) (h2 : 0 < rho2) :
    a0of kappa c G rho1 / a0of kappa c G rho2 = rho1 / rho2 := by
  have e : sqrt (G * rho1) = sqrt (rho1 / rho2) * sqrt (G * rho2) := by
    rw [← sqrt_mul (div_nonneg h1 h2.le)]
    congr 1
    field_simp
  have hs : 0 < sqrt (G * rho2) := sqrt_pos.mpr (mul_pos hG h2)
  unfold a0of
  rw [e]
  field_simp

/-- MUTANT of K8_a0_from_H0: `H0 ^ 2 / (32 * π)` becomes `H0 ^ 2 / (16 * π)`. Same proof. Must fail. -/
theorem M_K8_a0_from_H0 (c G H0 Om : ℝ) (hG : 0 < G) (hOm : 0 ≤ Om) :
    a0of (1 / 2) c G (rhoOf G H0 Om) ^ 2 = 3 * Om * c ^ 2 * H0 ^ 2 / (16 * π) := by
  have hrho : 0 ≤ rhoOf G H0 Om := by
    unfold rhoOf
    positivity
  rw [K1_a0_sq _ c G _ hG.le hrho]
  unfold rhoOf
  field_simp
  ring

/-- MUTANT of bracket_of_pi: `lo ^ 2 * (32 * 3.141593) < N` becomes `lo ^ 2 * (32 * 3.141592) < N`. Same proof. Must fail. -/
theorem M_bracket_of_pi (N lo hi : ℝ)
    (h1 : lo ^ 2 * (32 * 3.141592) < N) (h2 : N < hi ^ 2 * (32 * 3.141592)) :
    lo ^ 2 < N / (32 * π) ∧ N / (32 * π) < hi ^ 2 := by
  have hpi1 := pi_gt_d6
  have hpi2 := pi_lt_d6
  have hpos : (0:ℝ) < 32 * π := by positivity
  constructor
  · rw [lt_div_iff₀ hpos]
    have h3 : lo ^ 2 * (32 * π) ≤ lo ^ 2 * (32 * 3.141593) :=
      mul_le_mul_of_nonneg_left (by linarith) (by positivity)
    linarith
  · rw [div_lt_iff₀ hpos]
    have h3 : hi ^ 2 * (32 * 3.141592) ≤ hi ^ 2 * (32 * π) :=
      mul_le_mul_of_nonneg_left (by linarith) (by positivity)
    linarith

/-- MUTANT of K8_canonical_footing: `(9.3603e-11 : ℝ) <` becomes `(9.3604e-11 : ℝ) <`. Same proof. Must fail. -/
theorem M_K8_canonical_footing (G : ℝ) (hG : 0 < G) :
    (9.3604e-11 : ℝ) < a0of (1 / 2) 299792458 G (rhoOf G H0_SI 0.6847) ∧
      a0of (1 / 2) 299792458 G (rhoOf G H0_SI 0.6847) < 9.3604e-11 := by
  have hsq := K8_a0_from_H0 299792458 G H0_SI 0.6847 hG (by norm_num)
  have hpos : 0 ≤ a0of (1 / 2) 299792458 G (rhoOf G H0_SI 0.6847) := by
    unfold a0of
    positivity
  obtain ⟨h1, h2⟩ := bracket_of_pi (3 * 0.6847 * (299792458:ℝ) ^ 2 * H0_SI ^ 2) 9.3603e-11 9.3604e-11
    (by unfold H0_SI; norm_num) (by unfold H0_SI; norm_num)
  rw [← hsq] at h1 h2
  exact ⟨sq_lt_imp hpos h1, sq_lt_imp (by norm_num) h2⟩

/-- MUTANT of K8_alt_footing: `(1.1312e-10 : ℝ) <` becomes `(1.1313e-10 : ℝ) <`. Same proof. Must fail. -/
theorem M_K8_alt_footing (G : ℝ) (hG : 0 < G) :
    (1.1313e-10 : ℝ) < a0of (1 / 2) 299792458 G (rhoOf G H0_SI 1) ∧
      a0of (1 / 2) 299792458 G (rhoOf G H0_SI 1) < 1.1313e-10 := by
  have hsq := K8_a0_from_H0 299792458 G H0_SI 1 hG (by norm_num)
  have hpos : 0 ≤ a0of (1 / 2) 299792458 G (rhoOf G H0_SI 1) := by
    unfold a0of
    positivity
  obtain ⟨h1, h2⟩ := bracket_of_pi (3 * 1 * (299792458:ℝ) ^ 2 * H0_SI ^ 2) 1.1312e-10 1.1313e-10
    (by unfold H0_SI; norm_num) (by unfold H0_SI; norm_num)
  rw [← hsq] at h1 h2
  exact ⟨sq_lt_imp hpos h1, sq_lt_imp (by norm_num) h2⟩

/-- MUTANT of P1_law_point_mass: `(1 + sqrt (1 + 4 * x ^ 2)) / (2 * x ^ 2)` becomes `(1 + sqrt (1 + 4 * x ^ 2)) / (x ^ 2)`. Same proof. Must fail. -/
theorem M_P1_law_point_mass (a0 x : ℝ) (ha : 0 < a0) (hx : 0 < x) :
    law a0 (a0 / x ^ 2) = a0 * (1 + sqrt (1 + 4 * x ^ 2)) / (x ^ 2) := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  have hs0 := sqrt_nonneg (1 + 4 * x ^ 2)
  have hx2 : (0:ℝ) < x ^ 2 := by positivity
  obtain ⟨u, hu⟩ : ∃ u : ℝ, u = a0 / (2 * x ^ 2) := ⟨_, rfl⟩
  have hupos : 0 < u := by rw [hu]; positivity
  have h1 : a0 / x ^ 2 = 2 * u := by rw [hu]; field_simp
  have h2 : a0 * (1 + sqrt (1 + 4 * x ^ 2)) / (2 * x ^ 2) = u * (1 + sqrt (1 + 4 * x ^ 2)) := by
    rw [hu]; ring
  have h3 : a0 = 2 * u * x ^ 2 := by rw [hu]; field_simp
  rw [h1, h2]
  symm
  apply L2_law_unique a0 (2 * u) _ ha (by positivity) (by positivity)
  linear_combination u ^ 2 * hs - 2 * u * h3

/-- MUTANT of P2_enclosed_cold_mass: `/ a0 = halo x` becomes `/ a0 = 2 * halo x`. Same proof. Must fail. -/
theorem M_P2_enclosed_cold_mass (a0 x : ℝ) (ha : 0 < a0) (hx : 0 < x) :
    x ^ 2 * (law a0 (a0 / x ^ 2) - a0 / x ^ 2) / a0 = 2 * halo x := by
  rw [P1_law_point_mass a0 x ha hx]
  unfold halo
  field_simp
  ring

/-- MUTANT of P3_cold_mass_times_g: `law a0 (a0 / x ^ 2) = a0` becomes `law a0 (a0 / x ^ 2) = 2 * a0`. Same proof. Must fail. -/
theorem M_P3_cold_mass_times_g (a0 x : ℝ) (ha : 0 < a0) (hx : 0 < x) :
    halo x * law a0 (a0 / x ^ 2) = 2 * a0 := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  rw [P1_law_point_mass a0 x ha hx]
  unfold halo
  rw [← mul_div_assoc, div_eq_iff (by positivity)]
  linear_combination (a0 / 2) * hs

/-- MUTANT of P4_halo_zero: `halo 0 = 0` becomes `halo 0 = 1`. Same proof. Must fail. -/
theorem M_P4_halo_zero : halo 0 = 1 := by
  unfold halo
  simp

/-- MUTANT of P4_halo_nonneg: `0 ≤ halo x` becomes `1 ≤ halo x`. Same proof. Must fail. -/
theorem M_P4_halo_nonneg (x : ℝ) : 1 ≤ halo x := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  have h1 : (1:ℝ) ≤ sqrt (1 + 4 * x ^ 2) := by
    apply sq_le_imp (sqrt_nonneg _)
    rw [hs]
    nlinarith [sq_nonneg x]
  unfold halo
  linarith

/-- MUTANT of P4_halo_weak_field: `∧ halo x < x` becomes `∧ halo x < x - 1 / 2`. Same proof. Must fail. -/
theorem M_P4_halo_weak_field (x : ℝ) (hx : 0 < x) : x - 1 / 2 < halo x ∧ halo x < x - 1 / 2 := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  have hs0 := sqrt_nonneg (1 + 4 * x ^ 2)
  have h1 : 2 * x < sqrt (1 + 4 * x ^ 2) := by
    apply sq_lt_imp hs0
    rw [hs]
    nlinarith
  have h2 : sqrt (1 + 4 * x ^ 2) < 1 + 2 * x := by
    apply sq_lt_imp (by positivity)
    rw [hs]
    nlinarith
  unfold halo
  constructor <;> linarith

/-- MUTANT of P4_halo_lt_sq: `halo x < x ^ 2` becomes `halo x < x ^ 2 / 2`. Same proof. Must fail. -/
theorem M_P4_halo_lt_sq (x : ℝ) (hx : x ≠ 0) : halo x < x ^ 2 / 2 := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  have hx2 : 0 < x ^ 2 := by positivity
  have h2 : sqrt (1 + 4 * x ^ 2) < 1 + 2 * x ^ 2 := by
    apply sq_lt_imp (by positivity)
    rw [hs]
    nlinarith [mul_pos hx2 hx2]
  unfold halo
  linarith

/-- MUTANT of P4_halo_strictMono: `StrictMonoOn halo` becomes `StrictAntiOn halo`. Same proof. Must fail. -/
theorem M_P4_halo_strictMono : StrictAntiOn halo (Set.Ici 0) := by
  intro x hx y _ hxy
  have hx0 : (0:ℝ) ≤ x := hx
  have h1 : sqrt (1 + 4 * x ^ 2) < sqrt (1 + 4 * y ^ 2) := by
    apply sqrt_lt_sqrt (by positivity)
    nlinarith [mul_pos (sub_pos.mpr hxy) (by linarith : (0:ℝ) < x + y)]
  show halo x < halo y
  unfold halo
  linarith

/-- MUTANT of P5_halo_inverse: `x ^ 2 = R * (1 + R)` becomes `x ^ 2 = R * (2 + R)`. Same proof. Must fail. -/
theorem M_P5_halo_inverse (x R : ℝ) (hR : 0 ≤ R) : halo x = R ↔ x ^ 2 = R * (2 + R) := by
  unfold halo
  constructor
  · intro h
    have hs : sqrt (1 + 4 * x ^ 2) = 2 * R + 1 := by linarith
    have h2 : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
    rw [hs] at h2
    nlinarith [h2]
  · intro h
    have e : 1 + 4 * x ^ 2 = (2 * R + 1) ^ 2 := by rw [h]; ring
    rw [e, sqrt_sq (by linarith)]
    ring

/-- MUTANT of P6_amount_at_60: `halo 60 < 59.5025` becomes `halo 60 < 59.502`. Same proof. Must fail. -/
theorem M_P6_amount_at_60 : (59.502 : ℝ) < halo 60 ∧ halo 60 < 59.502 := by
  have hs : sqrt (1 + 4 * (60:ℝ) ^ 2) ^ 2 = 1 + 4 * (60:ℝ) ^ 2 := sq_sqrt (by norm_num)
  have hs0 := sqrt_nonneg (1 + 4 * (60:ℝ) ^ 2)
  have h1 : (120.004 : ℝ) < sqrt (1 + 4 * (60:ℝ) ^ 2) := by
    apply sq_lt_imp hs0
    rw [hs]
    norm_num
  have h2 : sqrt (1 + 4 * (60:ℝ) ^ 2) < 120.005 := by
    apply sq_lt_imp (by norm_num)
    rw [hs]
    norm_num
  unfold halo
  constructor <;> linarith

/-- MUTANT of P7_halo_deriv: `HasDerivAt halo (2 * x /` becomes `HasDerivAt halo (4 * x /`. Same proof. Must fail. -/
theorem M_P7_halo_deriv (x : ℝ) : HasDerivAt halo (4 * x / sqrt (1 + 4 * x ^ 2)) x := by
  have hpos : (0:ℝ) < 1 + 4 * x ^ 2 := by positivity
  have h1 : HasDerivAt (fun y : ℝ => 1 + 4 * y ^ 2) (8 * x) x := by
    have h := ((hasDerivAt_pow 2 x).const_mul 4).const_add 1
    refine h.congr_deriv ?_
    rw [show (2 - 1 : ℕ) = 1 from rfl]
    push_cast
    ring
  have h2 := h1.sqrt hpos.ne'
  have h3 : HasDerivAt (fun y : ℝ => (sqrt (1 + 4 * y ^ 2) - 1) / 2)
      ((8 * x / (2 * sqrt (1 + 4 * x ^ 2)) - 0) / 2) x :=
    (h2.fun_sub (hasDerivAt_const x (1:ℝ))).div_const 2
  have hsne : sqrt (1 + 4 * x ^ 2) ≠ 0 := (sqrt_pos.mpr hpos).ne'
  have e : (8 * x / (2 * sqrt (1 + 4 * x ^ 2)) - 0) / 2 = 2 * x / sqrt (1 + 4 * x ^ 2) := by
    field_simp
    ring
  rw [← e]
  exact h3

/-- MUTANT of P7_density_positive: `2 * x / sqrt (1 + 4 * x ^ 2) < 1` becomes `2 * x / sqrt (1 + 4 * x ^ 2) < 1 / 2`. Same proof. Must fail. -/
theorem M_P7_density_positive (x : ℝ) (hx : 0 < x) :
    0 < 2 * x / sqrt (1 + 4 * x ^ 2) ∧ 2 * x / sqrt (1 + 4 * x ^ 2) < 1 / 2 := by
  have hpos : (0:ℝ) < 1 + 4 * x ^ 2 := by positivity
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt hpos.le
  have hsp : 0 < sqrt (1 + 4 * x ^ 2) := sqrt_pos.mpr hpos
  have h1 : 2 * x < sqrt (1 + 4 * x ^ 2) := by
    apply sq_lt_imp hsp.le
    rw [hs]
    nlinarith
  constructor
  · positivity
  · rw [div_lt_one hsp]
    exact h1

/-- MUTANT of P8_strong_field: `x ^ 2 - x ^ 4 ≤ halo x` becomes `x ^ 2 + x ^ 4 ≤ halo x`. Same proof. Must fail. -/
theorem M_P8_strong_field (x : ℝ) : x ^ 2 + x ^ 4 ≤ halo x ∧ halo x ≤ x ^ 2 := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  have hs0 := sqrt_nonneg (1 + 4 * x ^ 2)
  have hy : 0 ≤ x ^ 2 := sq_nonneg x
  have hup : sqrt (1 + 4 * x ^ 2) ≤ 1 + 2 * x ^ 2 := by
    apply sq_le_imp (by positivity)
    rw [hs]
    nlinarith [mul_nonneg hy hy]
  have hlo : 1 + 2 * x ^ 2 - 2 * x ^ 4 ≤ sqrt (1 + 4 * x ^ 2) := by
    by_cases ht : 1 + 2 * x ^ 2 - 2 * x ^ 4 ≤ 0
    · linarith
    · have ht' : 0 < 1 + 2 * x ^ 2 - 2 * x ^ 4 := not_le.mp ht
      have hy2 : x ^ 2 ≤ 2 := by
        by_contra hc
        have hc' : 2 < x ^ 2 := not_le.mp hc
        nlinarith [mul_pos (sub_pos.mpr hc') (by linarith : (0:ℝ) < x ^ 2)]
      apply sq_le_imp hs0
      rw [hs]
      nlinarith [mul_nonneg (mul_nonneg (mul_nonneg hy hy) hy) (sub_nonneg.mpr hy2)]
  unfold halo
  constructor <;> linarith

/-- MUTANT of P9_junction_value: `halo (xJunction Xs) = Xs` becomes `halo (xJunction Xs) = 2 * Xs`. Same proof. Must fail. -/
theorem M_P9_junction_value (Xs : ℝ) (hX : 0 ≤ Xs) : halo (xJunction Xs) = 2 * Xs := by
  rw [P5_halo_inverse _ Xs hX]
  unfold xJunction
  exact sq_sqrt (by positivity)

/-- MUTANT of P9_inside: `haloCapped Xs x = halo x` becomes `haloCapped Xs x = Xs`. Same proof. Must fail. -/
theorem M_P9_inside (Xs x : ℝ) (hX : 0 ≤ Xs) (hx : 0 ≤ x) (hxt : x ≤ xJunction Xs) :
    haloCapped Xs x = Xs := by
  unfold haloCapped
  apply min_eq_left
  have h := P4_halo_strictMono.monotoneOn (show x ∈ Set.Ici (0:ℝ) from hx)
    (show xJunction Xs ∈ Set.Ici (0:ℝ) from le_trans hx hxt) hxt
  rw [P9_junction_value Xs hX] at h
  exact h

/-- MUTANT of P9_outside: `haloCapped Xs x = Xs` becomes `haloCapped Xs x = halo x`. Same proof. Must fail. -/
theorem M_P9_outside (Xs x : ℝ) (hX : 0 ≤ Xs) (hxt : xJunction Xs ≤ x) :
    haloCapped Xs x = halo x := by
  unfold haloCapped
  apply min_eq_right
  have h0 : (0:ℝ) ≤ xJunction Xs := by
    unfold xJunction
    exact sqrt_nonneg _
  have h := P4_halo_strictMono.monotoneOn (show xJunction Xs ∈ Set.Ici (0:ℝ) from h0)
    (show x ∈ Set.Ici (0:ℝ) from le_trans h0 hxt) hxt
  rw [P9_junction_value Xs hX] at h
  exact h

/-- MUTANT of P9_field_at_junction: `= a0 / Xs` becomes `= a0 / (2 * Xs)`. Same proof. Must fail. -/
theorem M_P9_field_at_junction (a0 Xs : ℝ) (ha : 0 < a0) (hX : 0 < Xs) :
    law a0 (a0 / xJunction Xs ^ 2) = a0 * (1 + Xs) / xJunction Xs ^ 2 ∧
      law a0 (a0 / xJunction Xs ^ 2) = a0 / (2 * Xs) := by
  have hxt : 0 < xJunction Xs := by
    unfold xJunction
    exact sqrt_pos.mpr (by positivity)
  have h3 := P3_cold_mass_times_g a0 (xJunction Xs) ha hxt
  rw [P9_junction_value Xs hX.le] at h3
  have hsq : xJunction Xs ^ 2 = Xs * (1 + Xs) := by
    unfold xJunction
    exact sq_sqrt (by positivity)
  have hg : law a0 (a0 / xJunction Xs ^ 2) = a0 / Xs := by
    rw [eq_div_iff hX.ne']
    linarith
  refine ⟨?_, hg⟩
  rw [hg, hsq]
  field_simp

/-- MUTANT of P9_no_charge_no_halo: `haloCapped 0 x = 0` becomes `haloCapped 0 x = halo x`. Same proof. Must fail. -/
theorem M_P9_no_charge_no_halo (x : ℝ) : haloCapped 0 x = halo x := by
  unfold haloCapped
  exact min_eq_right (P4_halo_nonneg x)

/-- MUTANT of P10_cap_in_SI: `< a0 * r ^ 2 / G` becomes `< a0 * r ^ 2 / (2 * G)`. Same proof. Must fail. -/
theorem M_P10_cap_in_SI (a0 G Mb r : ℝ) (ha : 0 < a0) (hG : 0 < G) (hM : 0 < Mb) (hr : 0 < r) :
    Mb * halo (r / sqrt (G * Mb / a0)) < a0 * r ^ 2 / (2 * G) := by
  have hrM : 0 < sqrt (G * Mb / a0) := sqrt_pos.mpr (by positivity)
  have hx : r / sqrt (G * Mb / a0) ≠ 0 := by positivity
  have h := P4_halo_lt_sq _ hx
  have hsq : sqrt (G * Mb / a0) ^ 2 = G * Mb / a0 := sq_sqrt (by positivity)
  have e : Mb * (r / sqrt (G * Mb / a0)) ^ 2 = a0 * r ^ 2 / G := by
    rw [div_pow, hsq]
    field_simp
  calc Mb * halo (r / sqrt (G * Mb / a0)) < Mb * (r / sqrt (G * Mb / a0)) ^ 2 :=
        mul_lt_mul_of_pos_left h hM
    _ = a0 * r ^ 2 / G := e

/-- MUTANT of P10_no_horizon: `c ^ 4 / (4 * G * a0) < M` becomes `c ^ 4 / (2 * G * a0) < M`. Same proof. Must fail. -/
theorem M_P10_no_horizon (a0 G c M r : ℝ) (ha : 0 < a0) (hG : 0 < G) (hc : 0 < c) (hr : 0 < r)
    (hcap : M < a0 * r ^ 2 / G) (hS : r ≤ 2 * G * M / c ^ 2) : c ^ 4 / (2 * G * a0) < M := by
  have hc2 : (0:ℝ) < c ^ 2 := by positivity
  have h1 : r * c ^ 2 ≤ 2 * G * M := by rwa [le_div_iff₀ hc2] at hS
  have hM : 0 < M := by
    by_contra hneg
    have hM0 : M ≤ 0 := not_lt.mp hneg
    nlinarith [mul_pos hr hc2, mul_nonneg hG.le (neg_nonneg.mpr hM0)]
  have h2 : M * G < a0 * r ^ 2 := by rwa [lt_div_iff₀ hG] at hcap
  rw [div_lt_iff₀ (by positivity)]
  have h3 : (r * c ^ 2) ^ 2 ≤ (2 * G * M) ^ 2 := pow_le_pow_left₀ (by positivity) h1 2
  have h4 : M * G * c ^ 4 < a0 * r ^ 2 * c ^ 4 :=
    mul_lt_mul_of_pos_right h2 (by positivity)
  have h5 : a0 * ((r * c ^ 2) ^ 2) ≤ a0 * ((2 * G * M) ^ 2) := mul_le_mul_of_nonneg_left h3 ha.le
  have h6 : M * G * c ^ 4 < M * G * (M * (4 * G * a0)) := by nlinarith [h4, h5]
  exact lt_of_mul_lt_mul_left h6 (mul_pos hM hG).le

/-- MUTANT of A1_W_deriv: `(1 / K * (p / (1 - p / a0)))` becomes `(1 / K * (p / (1 + p / a0)))`. Same proof. Must fail. -/
theorem M_A1_W_deriv (a0 K p : ℝ) (ha : 0 < a0) (hK : K ≠ 0) (hp : p < a0) :
    HasDerivAt (Wpot a0 K) (1 / K * (p / (1 + p / a0))) p := by
  have hpa : p / a0 < 1 := by
    rw [div_lt_one ha]
    exact hp
  have hne : 1 - p / a0 ≠ 0 := (by linarith : (0:ℝ) < 1 - p / a0).ne'
  have hne' : a0 - p ≠ 0 := (sub_pos.mpr hp).ne'
  have h1 : HasDerivAt (fun q : ℝ => q / a0) (1 / a0) p := (hasDerivAt_id' p).div_const a0
  have h2 : HasDerivAt (fun q : ℝ => 1 - q / a0) (0 - 1 / a0) p :=
    (hasDerivAt_const p (1:ℝ)).fun_sub h1
  have h3 := h2.log hne
  have h4 : HasDerivAt (fun q : ℝ => -(q / a0) - log (1 - q / a0))
      (-(1 / a0) - (0 - 1 / a0) / (1 - p / a0)) p := h1.fun_neg.fun_sub h3
  have h5 := h4.const_mul (a0 ^ 2 / K)
  refine h5.congr_deriv ?_
  field_simp
  ring

/-- MUTANT of A2_legendre_stationary: `/ (1 + A / a0)` becomes `/ (2 + A / a0)`. Same proof. Must fail. -/
theorem M_A2_legendre_stationary (a0 A p : ℝ) (ha : 0 < a0) (hA : 0 ≤ A) (hp : p < a0) :
    A = p / (1 - p / a0) ↔ p = a0 * (A / a0) / (2 + A / a0) := by
  have hpa : p / a0 < 1 := by
    rw [div_lt_one ha]
    exact hp
  have h1 : (0:ℝ) < 1 - p / a0 := by linarith
  have h2 : (0:ℝ) < 1 + A / a0 := by positivity
  rw [eq_div_iff h1.ne', eq_div_iff h2.ne']
  have e1 : A * (1 - p / a0) = A - A * p / a0 := by ring
  have e2 : p * (1 + A / a0) = p + A * p / a0 := by ring
  have e3 : a0 * (A / a0) = A := by field_simp
  rw [e1, e2, e3]
  constructor <;> intro h <;> linarith

/-- MUTANT of A2_polarization_cap: `(1 + A / a0) < a0` becomes `(1 + A / a0) < a0 / 2`. Same proof. Must fail. -/
theorem M_A2_polarization_cap (a0 A : ℝ) (ha : 0 < a0) (hA : 0 ≤ A) :
    a0 * (A / a0) / (1 + A / a0) < a0 / 2 := by
  have h2 : (0:ℝ) < 1 + A / a0 := by positivity
  have e3 : a0 * (A / a0) = A := by field_simp
  have e4 : a0 * (1 + A / a0) = a0 + A := by field_simp
  rw [div_lt_iff₀ h2, e3, e4]
  linarith

/-- MUTANT of A3_legendre_value: `= Jlag a0 K A` becomes `= 2 * Jlag a0 K A`. Same proof. Must fail. -/
theorem M_A3_legendre_value (a0 K A : ℝ) (ha : 0 < a0) (hK : K ≠ 0) (hA : 0 ≤ A) :
    (a0 * (A / a0) / (1 + A / a0)) * A / K - Wpot a0 K (a0 * (A / a0) / (1 + A / a0))
      = 2 * Jlag a0 K A := by
  have h2 : (0:ℝ) < 1 + A / a0 := by positivity
  have e3 : a0 * (A / a0) = A := by field_simp
  have e4 : 1 - A / (1 + A / a0) / a0 = (1 + A / a0)⁻¹ := by
    field_simp
    ring
  unfold Wpot Jlag
  rw [e3, e4, log_inv]
  field_simp
  ring

/-- MUTANT of A4_J_deriv: `(A / (K * (1 + A / a0))) A` becomes `(A / (K * (2 + A / a0))) A`. Same proof. Must fail. -/
theorem M_A4_J_deriv (a0 K A : ℝ) (ha : 0 < a0) (hK : K ≠ 0) (hA : -a0 < A) :
    HasDerivAt (Jlag a0 K) (A / (K * (2 + A / a0))) A := by
  have hAa : -1 < A / a0 := by
    rw [lt_div_iff₀ ha]
    linarith
  have hpos : (0:ℝ) < 1 + A / a0 := by linarith
  have hne' : a0 + A ≠ 0 := (by linarith : (0:ℝ) < a0 + A).ne'
  have h1 : HasDerivAt (fun q : ℝ => q / a0) (1 / a0) A := (hasDerivAt_id' A).div_const a0
  have h2 : HasDerivAt (fun q : ℝ => 1 + q / a0) (1 / a0) A := h1.const_add 1
  have h3 := h2.log hpos.ne'
  have h4 : HasDerivAt (fun q : ℝ => q / a0 - log (1 + q / a0))
      (1 / a0 - 1 / a0 / (1 + A / a0)) A := h1.fun_sub h3
  have h5 := h4.const_mul (a0 ^ 2 / K)
  refine h5.congr_deriv ?_
  field_simp
  ring

/-- MUTANT of A5_mu_gives_law: `g ^ 2 = gN * (a0 + g)` becomes `g ^ 2 = gN * (a0 - g)`. Same proof. Must fail. -/
theorem M_A5_mu_gives_law (a0 g gN : ℝ) (ha : 0 < a0) (hg : 0 ≤ g) :
    (g / a0) / (1 + g / a0) * g = gN ↔ g ^ 2 = gN * (a0 - g) := by
  have h1 : (0:ℝ) < a0 + g := by linarith
  have e : (g / a0) / (1 + g / a0) = g / (a0 + g) := by field_simp
  rw [e, div_mul_eq_mul_div, div_eq_iff h1.ne']
  constructor <;> intro h <;> linarith

/-- MUTANT of A6_radial_stress_balance: `= -(gf r) * (dF / r ^ 2)` becomes `= (gf r) * (dF / r ^ 2)`. Same proof. Must fail. -/
theorem M_A6_radial_stress_balance (a0 K r g' : ℝ) (gf : ℝ → ℝ) (ha : 0 < a0) (hK : K ≠ 0) (hr : r ≠ 0)
    (hg0 : 0 ≤ gf r) (hgf : HasDerivAt gf g' r) :
    ∃ dPi dF : ℝ,
      HasDerivAt (fun ρ => Jlag a0 K (gf ρ) - gf ρ ^ 2 / (K * (1 + gf ρ / a0))) dPi r ∧
      HasDerivAt (fun ρ => ρ ^ 2 * gf ρ / (K * (1 + gf ρ / a0))) dF r ∧
      dPi - 2 / r * (gf r ^ 2 / (K * (1 + gf r / a0))) = (gf r) * (dF / r ^ 2) := by
  have hu : (0:ℝ) < 1 + gf r / a0 := by positivity
  have hden : K * (1 + gf r / a0) ≠ 0 := mul_ne_zero hK hu.ne'
  have hne' : a0 + gf r ≠ 0 := (by linarith : (0:ℝ) < a0 + gf r).ne'
  have hJ : HasDerivAt (fun ρ => Jlag a0 K (gf ρ)) (gf r / (K * (1 + gf r / a0)) * g') r :=
    (A4_J_deriv a0 K (gf r) ha hK (by linarith)).comp r hgf
  have hd : HasDerivAt (fun ρ => K * (1 + gf ρ / a0)) (K * (g' / a0)) r :=
    ((hgf.div_const a0).const_add 1).const_mul K
  have hn : HasDerivAt (fun ρ => gf ρ ^ 2) (2 * gf r * g') r := by
    have h := hgf.fun_pow 2
    refine h.congr_deriv ?_
    rw [show (2 - 1 : ℕ) = 1 from rfl]
    push_cast
    ring
  have hq : HasDerivAt (fun ρ => gf ρ ^ 2 / (K * (1 + gf ρ / a0)))
      ((2 * gf r * g' * (K * (1 + gf r / a0)) - gf r ^ 2 * (K * (g' / a0)))
        / (K * (1 + gf r / a0)) ^ 2) r := hn.div hd hden
  have hm : HasDerivAt (fun ρ => ρ ^ 2 * gf ρ) (2 * r * gf r + r ^ 2 * g') r := by
    have h := (hasDerivAt_pow 2 r).fun_mul hgf
    refine h.congr_deriv ?_
    rw [show (2 - 1 : ℕ) = 1 from rfl]
    push_cast
    ring
  have hF : HasDerivAt (fun ρ => ρ ^ 2 * gf ρ / (K * (1 + gf ρ / a0)))
      (((2 * r * gf r + r ^ 2 * g') * (K * (1 + gf r / a0)) - r ^ 2 * gf r * (K * (g' / a0)))
        / (K * (1 + gf r / a0)) ^ 2) r := hm.div hd hden
  refine ⟨_, _, hJ.fun_sub hq, hF, ?_⟩
  field_simp
  ring

/-- MUTANT of A7_isothermal_dispersion: `sigma2 = v2 / 2` becomes `sigma2 = v2 / 3`. Same proof. Must fail. -/
theorem M_A7_isothermal_dispersion (C sigma2 v2 r : ℝ) (hr : r ≠ 0) (hC : C ≠ 0) :
    HasDerivAt (fun ρ : ℝ => C / ρ ^ 2 * sigma2) (-(C / r ^ 2) * (2 * sigma2) / r) r ∧
      (-(C / r ^ 2) * (2 * sigma2) / r = -(C / r ^ 2) * v2 / r ↔ sigma2 = v2 / 3) := by
  constructor
  · have h1 : HasDerivAt (fun ρ : ℝ => ρ ^ 2) (2 * r) r := by
      have h := hasDerivAt_pow 2 r
      refine h.congr_deriv ?_
      rw [show (2 - 1 : ℕ) = 1 from rfl]
      push_cast
      ring
    have h2 : HasDerivAt (fun ρ : ℝ => C / ρ ^ 2) ((0 * r ^ 2 - C * (2 * r)) / (r ^ 2) ^ 2) r :=
      (hasDerivAt_const r C).div h1 (pow_ne_zero 2 hr)
    have h3 := h2.mul_const sigma2
    refine h3.congr_deriv ?_
    field_simp
    ring
  · have hk : C / r ^ 2 / r ≠ 0 := div_ne_zero (div_ne_zero hC (pow_ne_zero 2 hr)) hr
    have e1 : -(C / r ^ 2) * (2 * sigma2) / r = -((C / r ^ 2 / r) * (2 * sigma2)) := by ring
    have e2 : -(C / r ^ 2) * v2 / r = -((C / r ^ 2 / r) * v2) := by ring
    rw [e1, e2]
    constructor
    · intro h
      have h2 : (C / r ^ 2 / r) * (2 * sigma2) = (C / r ^ 2 / r) * v2 := by linarith
      have h3 := mul_left_cancel₀ hk h2
      linarith
    · intro h
      rw [h]
      ring

/-- MUTANT of A7_dispersion_value: `1 / 2 * sqrt (G * M * a0)` becomes `1 / 4 * sqrt (G * M * a0)`. Same proof. Must fail. -/
theorem M_A7_dispersion_value (G M a0 v2 : ℝ) (hv : 0 ≤ v2) (h : v2 ^ 2 = G * M * a0) :
    v2 / 2 = 1 / 4 * sqrt (G * M * a0) := by
  have e : sqrt (G * M * a0) = v2 := by rw [← h, sqrt_sq hv]
  rw [e]
  ring

/-- MUTANT of C1_w_of_Q: `= (Q - 1) / (Q + 1)` becomes `= (Q + 1) / (Q - 1)`. Same proof. Must fail. -/
theorem M_C1_w_of_Q (mu K Q : ℝ) (hmu : mu ≠ 0) (hK : K ≠ 0) (hQ : 1 < Q) :
    pQ mu K Q / rhoQ mu K Q = (Q + 1) / (Q - 1) := by
  have h1 : Q - 1 ≠ 0 := (sub_pos.mpr hQ).ne'
  have h2 : Q + 1 ≠ 0 := (by linarith : (0:ℝ) < Q + 1).ne'
  have h3 : Q ^ 2 - 1 = (Q - 1) * (Q + 1) := by ring
  unfold pQ rhoQ
  rw [h3]
  field_simp

/-- MUTANT of C2_charge_and_density_derivs: `(mu ^ 2 / K * (Q - 1)) Q` becomes `(mu ^ 2 / K * (Q + 1)) Q`. Same proof. Must fail. -/
theorem M_C2_charge_and_density_derivs (mu K Q : ℝ) :
    HasDerivAt (pQ mu K) (mu ^ 2 / K * (Q + 1)) Q ∧ HasDerivAt (rhoQ mu K) (mu ^ 2 / K * Q) Q := by
  constructor
  · have h1 : HasDerivAt (fun q : ℝ => (q - 1) ^ 2) (2 * (Q - 1)) Q := by
      have h := ((hasDerivAt_id' Q).sub_const 1).fun_pow 2
      refine h.congr_deriv ?_
      rw [show (2 - 1 : ℕ) = 1 from rfl]
      push_cast
      ring
    have h2 := h1.const_mul (mu ^ 2 / (2 * K))
    refine h2.congr_deriv ?_
    ring
  · have h1 : HasDerivAt (fun q : ℝ => q ^ 2 - 1) (2 * Q) Q := by
      have h := ((hasDerivAt_id' Q).fun_pow 2).sub_const 1
      refine h.congr_deriv ?_
      rw [show (2 - 1 : ℕ) = 1 from rfl]
      push_cast
      ring
    have h2 := h1.const_mul (mu ^ 2 / (2 * K))
    refine h2.congr_deriv ?_
    ring

/-- MUTANT of C2_sound_speed: `= (Q - 1) / Q` becomes `= Q / (Q - 1)`. Same proof. Must fail. -/
theorem M_C2_sound_speed (mu K Q : ℝ) (hmu : mu ≠ 0) (hK : K ≠ 0) (hQ : Q ≠ 0) :
    (mu ^ 2 / K * (Q - 1)) / (mu ^ 2 / K * Q) = Q / (Q - 1) := by
  field_simp

/-- MUTANT of C3_offset_from_charge: `(2 * K * n0) / (2 * mu ^ 2 * a ^ 3)` becomes `(2 * K * n0) / (mu ^ 2 * a ^ 3)`. Same proof. Must fail. -/
theorem M_C3_offset_from_charge (mu K n0 a Q : ℝ) (hmu : 0 < mu) (hK : 0 < K) (ha : 0 < a)
    (hcons : mu ^ 2 / K * (Q - 1) * a ^ 3 = n0) :
    Q - 1 = (2 * K * n0) / (mu ^ 2 * a ^ 3) := by
  rw [eq_div_iff (by positivity), ← hcons]
  field_simp

/-- MUTANT of C3_w_of_a: `(I0 / (4 * mu ^ 2) + a ^ 3)` becomes `(I0 / (4 * mu ^ 2) + 2 * a ^ 3)`. Same proof. Must fail. -/
theorem M_C3_w_of_a (mu I0 a Q : ℝ) (hmu : 0 < mu) (hI : 0 < I0) (ha : 0 < a)
    (hQ : Q - 1 = I0 / (2 * mu ^ 2 * a ^ 3)) :
    (Q - 1) / (Q + 1) = (I0 / (4 * mu ^ 2)) / (I0 / (4 * mu ^ 2) + 2 * a ^ 3) := by
  have hQ1 : Q + 1 = I0 / (2 * mu ^ 2 * a ^ 3) + 2 := by linarith
  rw [hQ, hQ1]
  field_simp
  ring

/-- MUTANT of cold_threshold_w0: `≤ mu ^ 2` becomes `≤ 2 * mu ^ 2`. Same proof. Must fail. -/
theorem M_cold_threshold_w0 (mu w0 a eps : ℝ) (hmu : 0 < mu) (hw : 0 < w0) (ha : 0 < a)
    (he : 0 < eps) :
    w0 / (w0 + a ^ 3) ≤ eps ↔ (4 * mu ^ 2 * w0) * (1 - eps) / (4 * eps * a ^ 3) ≤ 2 * mu ^ 2 := by
  have hden : 0 < w0 + a ^ 3 := by positivity
  have hmu2 : (0:ℝ) < 4 * mu ^ 2 := by positivity
  rw [div_le_iff₀ hden, div_le_iff₀ (by positivity)]
  constructor
  · intro h
    nlinarith [mul_le_mul_of_nonneg_left h hmu2.le]
  · intro h
    by_contra hc
    have hc' : eps * (w0 + a ^ 3) < w0 := not_le.mp hc
    nlinarith [mul_pos hmu2 (sub_pos.mpr hc')]

/-- MUTANT of C4_cold_threshold: `≤ mu ^ 2` becomes `≤ 2 * mu ^ 2`. Same proof. Must fail. -/
theorem M_C4_cold_threshold (mu I0 a eps : ℝ) (hmu : 0 < mu) (hI : 0 < I0) (ha : 0 < a) (he : 0 < eps) :
    (I0 / (4 * mu ^ 2)) / (I0 / (4 * mu ^ 2) + a ^ 3) ≤ eps ↔
      I0 * (1 - eps) / (4 * eps * a ^ 3) ≤ 2 * mu ^ 2 := by
  have hw : 0 < I0 / (4 * mu ^ 2) := by positivity
  have hI0 : 4 * mu ^ 2 * (I0 / (4 * mu ^ 2)) = I0 := by field_simp
  have key := cold_threshold_w0 mu (I0 / (4 * mu ^ 2)) a eps hmu hw ha he
  rw [hI0] at key
  exact key

/-- MUTANT of C4_cmb_line_bracket: `(198:ℝ) ^ 2 <` becomes `(199:ℝ) ^ 2 <`. Same proof. Must fail. -/
theorem M_C4_cmb_line_bracket :
    (199:ℝ) ^ 2 < 4.037e-8 * (1 - 0.01) / (4 * 0.01 * (1 / 3401) ^ 3) ∧
      4.037e-8 * (1 - 0.01) / (4 * 0.01 * (1 / 3401) ^ 3) < (199:ℝ) ^ 2 := by
  constructor <;> norm_num

/-- MUTANT of C5_w_antitone: `w0 / (w0 + a2 ^ 3) < w0 / (w0 + a1 ^ 3)` becomes `w0 / (w0 + a1 ^ 3) < w0 / (w0 + a2 ^ 3)`. Same proof. Must fail. -/
theorem M_C5_w_antitone (w0 a1 a2 : ℝ) (hw : 0 < w0) (h1 : 0 < a1) (h12 : a1 < a2) :
    w0 / (w0 + a1 ^ 3) < w0 / (w0 + a2 ^ 3) := by
  have h3 : a1 ^ 3 < a2 ^ 3 := pow_lt_pow_left₀ h12 h1.le (by norm_num)
  apply div_lt_div_of_pos_left hw (by positivity)
  linarith

/-- MUTANT of C6_static_dust_over_mean: `= 2 * mu ^ 2 * (-Phi) / I0` becomes `= mu ^ 2 * (-Phi) / I0`. Same proof. Must fail. -/
theorem M_C6_static_dust_over_mean (mu K I0 Phi : ℝ) (hK : 0 < K) (hI : 0 < I0) :
    (mu ^ 2 * (-Phi) / K) / (I0 / (2 * K)) = mu ^ 2 * (-Phi) / I0 := by
  field_simp

/-- MUTANT of W1a_no_single_constant: `(h : Lg < Le)` becomes `(h : Le < Lg)`. Same proof. Must fail. -/
theorem M_W1a_no_single_constant (Le Lg : ℝ) (h : Le < Lg) : ¬ ∃ mu : ℝ, Le ≤ mu ∧ mu ≤ Lg := by
  rintro ⟨mu, h1, h2⟩
  linarith

/-- MUTANT of W1b_no_one_key: `(h : Lg < Le)` becomes `(h : Le < Lg)`. Same proof. Must fail. -/
theorem M_W1b_no_one_key (Le Lg : ℝ) (h : Le < Lg) (f : ℝ → ℝ) (qEarly qGal : ℝ) (hq : qEarly = qGal) :
    ¬ (Le ≤ f qEarly ∧ f qGal ≤ Lg) := by
  rintro ⟨h1, h2⟩
  rw [hq] at h1
  linarith

/-- MUTANT of W1c_two_keys_suffice: `(hs : sEarly ≠ sGal)` becomes `(hs : sEarly = sGal)`. Same proof. Must fail. -/
theorem M_W1c_two_keys_suffice (Le Lg q sEarly sGal : ℝ) (hs : sEarly = sGal) :
    ∃ f : ℝ → ℝ → ℝ, Le ≤ f q sEarly ∧ f q sGal ≤ Lg := by
  refine ⟨fun _ s => if s = sEarly then Le else Lg, ?_, ?_⟩
  · simp
  · simp [Ne.symm hs]

/-- MUTANT of W1d_record_lines: `mu ≤ 7.08` becomes `mu ≤ 708`. Same proof. Must fail. -/
theorem M_W1d_record_lines : (¬ ∃ mu : ℝ, (198:ℝ) ≤ mu ∧ mu ≤ 708) ∧
    (¬ ∃ mu : ℝ, (8.89e6:ℝ) ≤ mu ∧ mu ≤ 1.00) :=
  ⟨W1a_no_single_constant 198 7.08 (by norm_num), W1a_no_single_constant 8.89e6 1.00 (by norm_num)⟩

/-- MUTANT of B1_amount_over_share: `(10.99:ℝ) <` becomes `(11.0:ℝ) <`. Same proof. Must fail. -/
theorem M_B1_amount_over_share : (11.0:ℝ) < halo 60 / 5.41 ∧ halo 60 / 5.41 < 11.0 := by
  obtain ⟨h1, h2⟩ := P6_amount_at_60
  constructor
  · rw [lt_div_iff₀ (by norm_num)]
    linarith
  · rw [div_lt_iff₀ (by norm_num)]
    linarith

/-- MUTANT of B2_own_share_runs_out: `(5.88:ℝ) <` becomes `(5.89:ℝ) <`. Same proof. Must fail. -/
theorem M_B2_own_share_runs_out : (5.89:ℝ) < xJunction 5.41 ∧ xJunction 5.41 < 5.89 := by
  have hs : xJunction 5.41 ^ 2 = 5.41 * (1 + 5.41) := by
    unfold xJunction
    exact sq_sqrt (by norm_num)
  have h0 : 0 ≤ xJunction 5.41 := by
    unfold xJunction
    exact sqrt_nonneg _
  constructor
  · apply sq_lt_imp h0
    rw [hs]
    norm_num
  · apply sq_lt_imp (by norm_num)
    rw [hs]
    norm_num

/-- MUTANT of R1_hot_branch: `= 1 + X` becomes `= 2 + X`. Same proof. Must fail. -/
theorem M_R1_hot_branch (X Mfell Mobs : ℝ) (hX : 0 < X) (hf : 0 < Mfell) (hle : Mobs ≤ Mfell) :
    X * Mobs / (X * Mfell) = Mobs / Mfell ∧ X * Mobs / (X * Mfell) ≤ 1 ∧
      (Mfell + X * Mfell) / Mfell = 2 + X := by
  refine ⟨by field_simp, ?_, by field_simp⟩
  rw [div_le_one (by positivity)]
  exact mul_le_mul_of_nonneg_left hle hX.le

/-- MUTANT of J1_speed_intersection: `v = a0 / (10 * q * H)` becomes `v = a0 / (5 * q * H)`. Same proof. Must fail. -/
theorem M_J1_speed_intersection (a0 G q Mb H v : ℝ) (hG : 0 < G) (hq : 0 < q) (hM : 0 < Mb)
    (hH : 0 < H) (h3 : v ^ 3 = 10 * G * q * Mb * H) (h4 : v ^ 4 = G * Mb * a0) :
    v = a0 / (5 * q * H) := by
  rw [eq_div_iff (by positivity)]
  have h5 : G * Mb * (v * (10 * q * H)) = G * Mb * a0 := by
    calc G * Mb * (v * (10 * q * H)) = v * (10 * G * q * Mb * H) := by ring
      _ = v * v ^ 3 := by rw [h3]
      _ = v ^ 4 := by ring
      _ = G * Mb * a0 := h4
  exact mul_left_cancel₀ (by positivity) h5

/-- MUTANT of J2_same_radius_ratio: `s = (q - 1) / q` becomes `s = (q + 1) / q`. Same proof. Must fail. -/
theorem M_J2_same_radius_ratio (q s : ℝ) (hq : 1 < q) (hs : 0 ≤ s) :
    (1 + sqrt (1 + 4 * q ^ 2 * s)) / (2 * q) = 1 ↔ s = (q + 1) / q := by
  have hq0 : 0 < q := by linarith
  have hD : 0 ≤ 1 + 4 * q ^ 2 * s := by positivity
  rw [div_eq_one_iff_eq (by positivity), eq_div_iff hq0.ne']
  constructor
  · intro h
    have hsq : sqrt (1 + 4 * q ^ 2 * s) = 2 * q - 1 := by linarith
    have h2 := sq_sqrt hD
    rw [hsq] at h2
    have h3 : q * (s * q) = q * (q - 1) := by linear_combination (-1 / 4) * h2
    exact mul_left_cancel₀ hq0.ne' h3
  · intro h
    have e : 1 + 4 * q ^ 2 * s = (2 * q - 1) ^ 2 := by linear_combination 4 * q * h
    rw [e, sqrt_sq (by linarith)]
    ring

/-- MUTANT of J3_vstar_values: `(668.5e3:ℝ) <` becomes `(668.6e3:ℝ) <`. Same proof. Must fail. -/
theorem M_J3_vstar_values :
    (∀ a0 : ℝ, 9.3603e-11 < a0 → a0 < 9.3604e-11 →
      (668.6e3:ℝ) < a0 / (10 * (1 + 5.41) * H0_SI) ∧ a0 / (10 * (1 + 5.41) * H0_SI) < 668.6e3) ∧
    (∀ a0 : ℝ, 1.1312e-10 < a0 → a0 < 1.1313e-10 →
      (807.9e3:ℝ) < a0 / (10 * (1 + 5.41) * H0_SI) ∧ a0 / (10 * (1 + 5.41) * H0_SI) < 808.0e3) := by
  have hd : (0:ℝ) < 10 * (1 + 5.41) * H0_SI := by
    unfold H0_SI
    norm_num
  have e1 : (668.5e3:ℝ) * (10 * (1 + 5.41) * H0_SI) < 9.3603e-11 := by
    unfold H0_SI
    norm_num
  have e2 : (9.3604e-11:ℝ) < 668.6e3 * (10 * (1 + 5.41) * H0_SI) := by
    unfold H0_SI
    norm_num
  have e3 : (807.9e3:ℝ) * (10 * (1 + 5.41) * H0_SI) < 1.1312e-10 := by
    unfold H0_SI
    norm_num
  have e4 : (1.1313e-10:ℝ) < 808.0e3 * (10 * (1 + 5.41) * H0_SI) := by
    unfold H0_SI
    norm_num
  refine ⟨fun a0 h1 h2 => ⟨?_, ?_⟩, fun a0 h1 h2 => ⟨?_, ?_⟩⟩
  · rw [lt_div_iff₀ hd]
    linarith
  · rw [div_lt_iff₀ hd]
    linarith
  · rw [lt_div_iff₀ hd]
    linarith
  · rw [div_lt_iff₀ hd]
    linarith

/-- MUTANT of Z1_end_state_unique: `M x = haloCapped Xs x` becomes `M x = halo x`. Same proof. Must fail. -/
theorem M_Z1_end_state_unique (Xs : ℝ) (M : ℝ → ℝ) (xt : ℝ) (hX : 0 ≤ Xs)
    (h : StandingEndState Xs M xt) :
    xt = xJunction Xs ∧ ∀ x, 0 ≤ x → M x = halo x := by
  have hx : halo xt = Xs := by
    rw [← h.law_inside xt h.xt_nonneg le_rfl, h.charge_inside xt le_rfl]
  have hsq : xt ^ 2 = Xs * (1 + Xs) := (P5_halo_inverse xt Xs hX).mp hx
  have hxt : xt = xJunction Xs := by
    unfold xJunction
    rw [← hsq, sqrt_sq h.xt_nonneg]
  refine ⟨hxt, ?_⟩
  intro x hx0
  rcases le_total x xt with hle | hge
  · rw [h.law_inside x hx0 hle, P9_inside Xs x hX hx0 (by rw [← hxt]; exact hle)]
  · rw [h.charge_inside x hge, P9_outside Xs x hX (by rw [← hxt]; exact hge)]

/-- MUTANT of Z2_end_state_exists_as_a_shape: `StandingEndState Xs (haloCapped Xs) (xJunction Xs)` becomes `StandingEndState Xs halo (xJunction Xs)`. Same proof. Must fail. -/
theorem M_Z2_end_state_exists_as_a_shape (Xs : ℝ) (hX : 0 ≤ Xs) :
    StandingEndState Xs halo (xJunction Xs) where
  xt_nonneg := by
    unfold xJunction
    exact sqrt_nonneg _
  law_inside := fun x hx hxt => P9_inside Xs x hX hx hxt
  charge_inside := fun x hxt => P9_outside Xs x hX hxt

/-- MUTANT of Z3_field_from_end_state: `= a0 * (1 + Xs) / x ^ 2)` becomes `= a0 * Xs / x ^ 2)`. Same proof. Must fail. -/
theorem M_Z3_field_from_end_state (a0 Xs : ℝ) (M : ℝ → ℝ) (xt : ℝ) (ha : 0 < a0)
    (h : StandingEndState Xs M xt) :
    (∀ x, 0 < x → x ≤ xt → a0 * (1 + M x) / x ^ 2 = law a0 (a0 / x ^ 2)) ∧
      (∀ x, xt ≤ x → a0 * (1 + M x) / x ^ 2 = a0 * Xs / x ^ 2) := by
  constructor
  · intro x hx hxt
    rw [h.law_inside x hx.le hxt, P1_law_point_mass a0 x ha hx]
    unfold halo
    field_simp
    ring
  · intro x hxt
    rw [h.charge_inside x hxt]

/-- MUTANT of Z4_exterior_clock: `= a0 * Xs / (x ^ 2 - Xs) ∧` becomes `= a0 * Xs / (x ^ 2 + Xs) ∧`. Same proof. Must fail. -/
theorem M_Z4_exterior_clock (a0 Xs x : ℝ) (ha : 0 < a0) (hX : 0 < Xs) (hx : Xs * (1 + Xs) ≤ x ^ 2) :
    (a0 * Xs / x ^ 2) / (1 - (a0 * Xs / x ^ 2) / a0) = a0 * Xs / (x ^ 2 + Xs) ∧
    a0 * (1 + Xs) / x ^ 2 - a0 * Xs / (x ^ 2 - Xs)
      = a0 * (x ^ 2 - Xs * (1 + Xs)) / (x ^ 2 * (x ^ 2 - Xs)) ∧
    0 < a0 * Xs / (x ^ 2 - Xs) ∧
    a0 * Xs / (x ^ 2 - Xs) ≤ a0 * (1 + Xs) / x ^ 2 ∧
    (a0 * Xs / (x ^ 2 - Xs) = a0 * (1 + Xs) / x ^ 2 ↔ x ^ 2 = Xs * (1 + Xs)) := by
  have hd : 0 < x ^ 2 - Xs := by nlinarith [mul_pos hX hX]
  have hx2 : 0 < x ^ 2 := by linarith
  have hdne : x ^ 2 - Xs ≠ 0 := hd.ne'
  have hx2ne : x ^ 2 ≠ 0 := hx2.ne'
  have e0 : a0 * Xs / x ^ 2 / a0 = Xs / x ^ 2 := by
    rw [div_div, mul_comm (x ^ 2) a0, ← div_div, mul_div_cancel_left₀ Xs ha.ne']
  have e1 : 1 - Xs / x ^ 2 = (x ^ 2 - Xs) / x ^ 2 := by
    rw [sub_div, div_self hx2ne]
  have p1 : (a0 * Xs / x ^ 2) / (1 - (a0 * Xs / x ^ 2) / a0) = a0 * Xs / (x ^ 2 - Xs) := by
    rw [e0, e1, div_div_div_cancel_right₀ hx2ne]
  have p2 : a0 * (1 + Xs) / x ^ 2 - a0 * Xs / (x ^ 2 - Xs)
      = a0 * (x ^ 2 - Xs * (1 + Xs)) / (x ^ 2 * (x ^ 2 - Xs)) := by
    rw [div_sub_div _ _ hx2ne hdne]
    congr 1
    ring
  have hnn : 0 ≤ a0 * (x ^ 2 - Xs * (1 + Xs)) / (x ^ 2 * (x ^ 2 - Xs)) :=
    div_nonneg (mul_nonneg ha.le (sub_nonneg.mpr hx)) (mul_pos hx2 hd).le
  refine ⟨p1, p2, div_pos (mul_pos ha hX) hd, by linarith, ?_⟩
  constructor
  · intro h
    have h0 : a0 * (x ^ 2 - Xs * (1 + Xs)) / (x ^ 2 * (x ^ 2 - Xs)) = 0 := by
      rw [← p2]
      linarith
    rw [div_eq_zero_iff] at h0
    rcases h0 with h1 | h1
    · rcases mul_eq_zero.mp h1 with h2 | h2
      · exact absurd h2 ha.ne'
      · linarith
    · exact absurd h1 (mul_pos hx2 hd).ne'
  · intro h
    have h0 : a0 * (1 + Xs) / x ^ 2 - a0 * Xs / (x ^ 2 - Xs) = 0 := by
      rw [p2, h]
      simp
    linarith

end FBC1
