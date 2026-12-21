import Mathlib

/-!
# SHO28: ensembles with pressure = minus energy density, and whether a count fixes the energy

Premises are explicit hypotheses.  Lean certifies that conclusions follow from premises.  It does not certify the premises.
lam = dilution factor: contents (entropy, conserved numbers) scale as lam = V0/V under expansion; lam = 0 is the empty state.
-/

open Set intervalIntegral

noncomputable section
namespace SHO28

/-! ## 1. Conserved contents -/

/-- True pressure of a medium whose contents are conserved: p = -d(rho V)/dV with V ~ 1/lam. -/
def pressure (rho : ℝ → ℝ) (lam : ℝ) : ℝ := lam * deriv rho lam - rho lam

/-- p = -rho during the whole expansion from lam = 1 on: the energy density is that of the EMPTY state.  Contents and their count drop out. -/
theorem conserved_content_is_empty_value {rho : ℝ → ℝ} (hc : ContinuousOn rho (Icc 0 1))
    (hd : ∀ l ∈ Ioo (0:ℝ) 1, DifferentiableAt ℝ rho l) (hw : ∀ l ∈ Ioo (0:ℝ) 1, pressure rho l = -rho l) :
    rho 1 = rho 0 := by
  obtain ⟨c, hcm, hce⟩ := exists_deriv_eq_slope rho (by norm_num : (0:ℝ) < 1) hc
    (fun l hl => (hd l hl).differentiableWithinAt)
  have h := hw c hcm
  unfold pressure at h
  have h0 : c * deriv rho c = 0 := by linarith
  have h1 : deriv rho c = 0 := by
    rcases mul_eq_zero.mp h0 with h2 | h2
    · exact absurd h2 (ne_of_gt hcm.1)
    · exact h2
  rw [h1] at hce
  have : rho 1 - rho 0 = 0 := by simpa using hce.symm
  linarith

/-- The empty value is free: adding a constant keeps p = -rho, and any positive ratio c_E = E0/rho is reached (E0 = T m0^3 fixed by the law). -/
theorem any_count_ratio {rho : ℝ → ℝ} {l : ℝ} (hw : pressure rho l = -rho l) {E0 cE : ℝ} (hE : 0 < E0) (hcE : 0 < cE) :
    ∃ K : ℝ, pressure (fun t => rho t + K) l = -(rho l + K) ∧ E0 / (rho l + K) = cE := by
  refine ⟨E0 / cE - rho l, ?_, ?_⟩
  · unfold pressure at *; rw [deriv_add_const]; linarith
  · rw [add_sub_cancel]; field_simp

/-! ## 2. Equilibrium with entropy and numbers -/

/-- rho + p = T s + mu n (Gibbs-Duhem for an extensive medium).  With mu n >= 0, w = -1 at T > 0 needs zero entropy density. -/
theorem no_entropy {rho p T s mun : ℝ} (hG : rho + p = T * s + mun) (hw : p = -rho) (hT : 0 < T) (hs : 0 ≤ s) (hm : 0 ≤ mun) :
    s = 0 ∧ mun = 0 := by
  have h : T * s + mun = 0 := by linarith
  have h1 : 0 ≤ T * s := by positivity
  have h2 : T * s = 0 := by linarith
  exact ⟨by rcases mul_eq_zero.mp h2 with h3 | h3 <;> linarith, by linarith⟩

/-- Fixed positive energy per cell (KT6's count): rho = e n has rho + p = e n, never zero. -/
theorem linear_count {e n p : ℝ} (he : 0 < e) (hn : 0 < n) (hG : e * n + p = e * n) : p ≠ -(e * n) := by
  have : 0 < e * n := by positivity
  intro h; linarith

/-- Cells that come and go freely (d rho/dn = 0), convex energy, empty space at zero energy: the energy density is not positive. -/
theorem free_cells_wrong_sign {rho : ℝ → ℝ} {n : ℝ} (hn : 0 < n) (hconv : ConvexOn ℝ (Ici 0) rho) (h0 : rho 0 = 0)
    (hmu : HasDerivAt rho 0 n) : rho n ≤ 0 := by
  have h := hconv.slope_le_of_hasDerivAt (x := 0) (y := n) (by simp) (by simpa using hn.le) hn hmu
  rw [slope_def_field, h0, div_le_iff₀ (by linarith)] at h
  linarith

/-- Not convex: a positive value at a stationary, locally stable state exists (a false vacuum). -/
theorem false_vacuum_exists : ∃ n : ℝ, 0 < n ∧ HasDerivAt (fun t : ℝ => 21/20 * t - 11/10 * t^2 + t^3/3) 0 n ∧
    0 < 21/20 * n - 11/10 * n^2 + n^3/3 ∧ 0 < -(11/5) + 2 * n := by
  refine ⟨3/2, by norm_num, ?_, by norm_num, by norm_num⟩
  have h := (((hasDerivAt_id (3/2:ℝ)).const_mul (21/20)).sub ((hasDerivAt_pow 2 (3/2:ℝ)).const_mul (11/10))).add
    ((hasDerivAt_pow 3 (3/2:ℝ)).div_const 3)
  have e : (0:ℝ) = 21/20 * 1 - 11/10 * (((2:ℕ):ℝ) * (3/2) ^ (2-1)) + ((3:ℕ):ℝ) * (3/2) ^ (3-1) / 3 := by norm_num
  rw [e]; exact h

/-! ## 3. The law needs a subtraction -/

/-- Field equation P' g^2/(8 pi G) = V' with V' = (1/2) <psi^2> d(m^2)/dchi.  The mass vanishes at chi = 1, so d(m^2)/dchi <= 0 below it.
For EVERY state with a mean square >= 0 (Gaussian or not, any number of fields summed, driven or not) there is no solution with a field. -/
theorem no_law_without_subtraction {P' g G A dm2 : ℝ} (hP : 0 < P') (hg : g ≠ 0) (hG : 0 < G) (hA : 0 ≤ A) (hm : dm2 ≤ 0) :
    P' * g^2 / (8 * Real.pi * G) ≠ A * dm2 / 2 := by
  have h1 : 0 < P' * g^2 / (8 * Real.pi * G) := by have := Real.pi_pos; positivity
  have h2 : A * dm2 ≤ 0 := mul_nonpos_of_nonneg_of_nonpos hA hm
  intro h; linarith

/-! ## 4. kappa from the cubic term -/

/-- Law: sig Y^2 = 8 pi (C/rho) d^2 (field equation near zero field), mu = sig d, and mu = Y/kappa (definition of kappa, Y = g/(c sqrt(G rho))). -/
theorem kappa_from_cubic {sig C rho d Y k : ℝ} (hs : 0 < sig) (hr : 0 < rho) (hd : 0 < d) (hk : 0 < k)
    (hlaw : sig * Y^2 = 8 * Real.pi * (C / rho) * d^2) (hmu : sig * d = Y / k) : k^2 = 8 * Real.pi * C / (sig^3 * rho) := by
  have hY : Y = sig * d * k := by field_simp at hmu; linarith
  rw [hY] at hlaw
  have hd2 : d^2 ≠ 0 := by positivity
  have h : sig^3 * k^2 = 8 * Real.pi * (C / rho) := by
    apply mul_right_cancel₀ hd2; linarith [hlaw]
  field_simp at h ⊢
  linarith

/-- Zero of energy on the Newtonian side: V = -A d^3 gives C = 3A and rho = A.  Amplitude, number of fields, T and hbar drop out. -/
theorem amplitude_drops_out {sig A k : ℝ} (hs : 0 < sig) (hA : 0 < A) (h : k^2 = 8 * Real.pi * (3 * A) / (sig^3 * A)) :
    k^2 = 24 * Real.pi / sig^3 := by
  rw [h]; field_simp; ring

/-- Every kappa has its shape number sigma: nothing is selected. -/
theorem every_kappa {k : ℝ} (hk : 0 < k) : ∃ sig : ℝ, 0 < sig ∧ k^2 = 24 * Real.pi / sig^3 := by
  have hp := Real.pi_pos
  have hb : 0 < 24 * Real.pi / k^2 := by positivity
  refine ⟨(24 * Real.pi / k^2) ^ ((1:ℝ)/3), by positivity, ?_⟩
  have : ((24 * Real.pi / k^2) ^ ((1:ℝ)/3))^3 = 24 * Real.pi / k^2 := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul hb.le]; norm_num
  rw [this]; field_simp

/-- Missing area of the law from P = chi^n, after parts: Int n^2 (1-chi)^2 chi^(1-n) n chi^(n-1) = Int n^3 (1-chi)^2 = n^3/3, equal to 8 pi/kappa^2. -/
theorem missing_area (n : ℝ) : ∫ c in (0:ℝ)..1, n^3 * (1 - c)^2 = n^3 / 3 := by
  have h : ∀ c ∈ uIcc (0:ℝ) 1, HasDerivAt (fun t : ℝ => -(n^3 * (1 - t)^3 / 3)) (n^3 * (1 - c)^2) c := by
    intro c _
    have h1 := ((((hasDerivAt_id c).const_sub 1).pow 3).const_mul (n^3)).div_const 3 |>.neg
    have e : n^3 * (1 - c)^2 = -(n^3 * (((3:ℕ):ℝ) * (1 - c) ^ (3-1) * (-1)) / 3) := by
      norm_num; ring
    rw [e]; exact h1
  rw [integral_eq_sub_of_hasDerivAt h (by apply Continuous.intervalIntegrable; fun_prop)]
  ring

/-! ## 5. Several fields -/

/-- Fields that do not feel the law enter rho and not C: with S3 > 0 fixed, every whole number M of them gives another c_E = S3/(S0 + M). -/
theorem spectators_change_count {S0 S3 M M' : ℝ} (h0 : 0 < S0) (h3 : 0 < S3) (hM : 0 ≤ M) (hMM : M < M') :
    S3 / (S0 + M') < S3 / (S0 + M) := by
  apply div_lt_div_of_pos_left h3 <;> linarith

/-- One kind of boson and one kind of fermion with the d^2 terms cancelled and more bosons than fermions (rho > 0): the cubic term has the wrong sign. -/
theorem one_pair_wrong_sign {NB NF cB cF : ℝ} (hF : 0 < NF) (hBF : NF < NB) (hB : 0 < cB) (hcF : 0 < cF) (h2 : NB * cB^2 = NF * cF^2) :
    NB * cB^3 - NF * cF^3 < 0 := by
  have hlt : cB < cF := by
    by_contra hge
    rw [not_lt] at hge
    have h4 : cF^2 ≤ cB^2 := by gcongr
    have h5 : NF * cF^2 ≤ NF * cB^2 := by gcongr
    have h6 : NF * cB^2 < NB * cB^2 := by gcongr
    linarith
  have e : NB * cB^3 - NF * cF^3 = NF * cF^2 * (cB - cF) := by linear_combination cB * h2
  rw [e]; exact mul_neg_of_pos_of_neg (by positivity) (by linarith)

/-- With two boson slopes t, u (t^2 + u^2 = 2) against two fermions of slope 1 the d^2 terms cancel for a whole circle of contents, and the cubic sum differs. -/
theorem content_free : ((7/5:ℝ)^2 + (1/5)^2 - 1 - 1 = 0) ∧ ((1:ℝ)^2 + 1^2 - 1 - 1 = 0) ∧
    ((7/5:ℝ)^3 + (1/5)^3 - 1 - 1 ≠ (1:ℝ)^3 + 1^3 - 1 - 1) := by norm_num

/-! ## 6. Driven state -/

/-- Creation by a viscous stress, a rho = 3 z H with H^2 = 8 pi G rho/3 (a = 1 + w > 0): every rho > 0 has its own viscosity z. -/
theorem driven_every_rho {a G rho : ℝ} (ha : 0 < a) (hG : 0 < G) (hr : 0 < rho) :
    ∃ z : ℝ, 0 < z ∧ a * rho = 3 * z * Real.sqrt (8 * Real.pi * G * rho / 3) := by
  have hH : 0 < Real.sqrt (8 * Real.pi * G * rho / 3) := Real.sqrt_pos.mpr (by have := Real.pi_pos; positivity)
  exact ⟨a * rho / (3 * Real.sqrt (8 * Real.pi * G * rho / 3)), by positivity, by field_simp⟩

/-! ## Wrong twins: each must fail on its own -/

theorem conserved_content_is_empty_value_WRONG {rho : ℝ → ℝ} (hc : ContinuousOn rho (Icc 0 1))
    (hd : ∀ l ∈ Ioo (0:ℝ) 1, DifferentiableAt ℝ rho l) (hw : ∀ l ∈ Ioo (0:ℝ) 1, pressure rho l = -rho l) :
    rho 1 = rho 0 + 1 := by
  obtain ⟨c, hcm, hce⟩ := exists_deriv_eq_slope rho (by norm_num : (0:ℝ) < 1) hc
    (fun l hl => (hd l hl).differentiableWithinAt)
  have h := hw c hcm
  unfold pressure at h
  have h0 : c * deriv rho c = 0 := by linarith
  have h1 : deriv rho c = 0 := by
    rcases mul_eq_zero.mp h0 with h2 | h2
    · exact absurd h2 (ne_of_gt hcm.1)
    · exact h2
  rw [h1] at hce
  have : rho 1 - rho 0 = 0 := by simpa using hce.symm
  linarith

theorem any_count_ratio_WRONG {rho : ℝ → ℝ} {l : ℝ} (hw : pressure rho l = -rho l) {E0 cE : ℝ} (hE : 0 < E0) (hcE : 0 < cE) :
    ∃ K : ℝ, pressure (fun t => rho t + K) l = -(rho l + K) + 1 ∧ E0 / (rho l + K) = cE := by
  refine ⟨E0 / cE - rho l, ?_, ?_⟩
  · unfold pressure at *; rw [deriv_add_const]; linarith
  · rw [add_sub_cancel]; field_simp

theorem no_entropy_WRONG {rho p T s mun : ℝ} (hG : rho + p = T * s + mun) (hw : p = -rho) (hT : 0 < T) (hs : 0 ≤ s) (hm : 0 ≤ mun) :
    s = 1 ∧ mun = 0 := by
  have h : T * s + mun = 0 := by linarith
  have h1 : 0 ≤ T * s := by positivity
  have h2 : T * s = 0 := by linarith
  exact ⟨by rcases mul_eq_zero.mp h2 with h3 | h3 <;> linarith, by linarith⟩

theorem linear_count_WRONG {e n p : ℝ} (he : 0 < e) (hn : 0 < n) (hG : e * n + p = e * n) : p = -(e * n) := by
  have : 0 < e * n := by positivity
  intro h; linarith

theorem free_cells_wrong_sign_WRONG {rho : ℝ → ℝ} {n : ℝ} (hn : 0 < n) (hconv : ConvexOn ℝ (Ici 0) rho) (h0 : rho 0 = 0)
    (hmu : HasDerivAt rho 0 n) : 0 < rho n := by
  have h := hconv.slope_le_of_hasDerivAt (x := 0) (y := n) (by simp) (by simpa using hn.le) hn hmu
  rw [slope_def_field, h0, div_le_iff₀ (by linarith)] at h
  linarith

theorem false_vacuum_exists_WRONG : ∃ n : ℝ, 0 < n ∧ HasDerivAt (fun t : ℝ => 21/20 * t - 11/10 * t^2 + t^3/3) 0 n ∧
    21/20 * n - 11/10 * n^2 + n^3/3 < 0 ∧ 0 < -(11/5) + 2 * n := by
  refine ⟨3/2, by norm_num, ?_, by norm_num, by norm_num⟩
  have h := (((hasDerivAt_id (3/2:ℝ)).const_mul (21/20)).sub ((hasDerivAt_pow 2 (3/2:ℝ)).const_mul (11/10))).add
    ((hasDerivAt_pow 3 (3/2:ℝ)).div_const 3)
  have e : (0:ℝ) = 21/20 * 1 - 11/10 * (((2:ℕ):ℝ) * (3/2) ^ (2-1)) + ((3:ℕ):ℝ) * (3/2) ^ (3-1) / 3 := by norm_num
  rw [e]; exact h

theorem no_law_without_subtraction_WRONG {P' g G A dm2 : ℝ} (hP : 0 < P') (hg : g ≠ 0) (hG : 0 < G) (hA : 0 ≤ A) (hm : 0 ≤ dm2) :
    P' * g^2 / (8 * Real.pi * G) ≠ A * dm2 / 2 := by
  have h1 : 0 < P' * g^2 / (8 * Real.pi * G) := by have := Real.pi_pos; positivity
  have h2 : A * dm2 ≤ 0 := mul_nonpos_of_nonneg_of_nonpos hA hm
  intro h; linarith

theorem kappa_from_cubic_WRONG {sig C rho d Y k : ℝ} (hs : 0 < sig) (hr : 0 < rho) (hd : 0 < d) (hk : 0 < k)
    (hlaw : sig * Y^2 = 8 * Real.pi * (C / rho) * d^2) (hmu : sig * d = Y / k) : k^2 = 8 * Real.pi * C / (sig^2 * rho) := by
  have hY : Y = sig * d * k := by field_simp at hmu; linarith
  rw [hY] at hlaw
  have hd2 : d^2 ≠ 0 := by positivity
  have h : sig^3 * k^2 = 8 * Real.pi * (C / rho) := by
    apply mul_right_cancel₀ hd2; linarith [hlaw]
  field_simp at h ⊢
  linarith

theorem amplitude_drops_out_WRONG {sig A k : ℝ} (hs : 0 < sig) (hA : 0 < A) (h : k^2 = 8 * Real.pi * (3 * A) / (sig^3 * A)) :
    k^2 = 8 * Real.pi / sig^3 := by
  rw [h]; field_simp; ring

theorem every_kappa_WRONG {k : ℝ} (hk : 0 < k) : ∃ sig : ℝ, sig < 0 ∧ k^2 = 24 * Real.pi / sig^3 := by
  have hp := Real.pi_pos
  have hb : 0 < 24 * Real.pi / k^2 := by positivity
  refine ⟨(24 * Real.pi / k^2) ^ ((1:ℝ)/3), by positivity, ?_⟩
  have : ((24 * Real.pi / k^2) ^ ((1:ℝ)/3))^3 = 24 * Real.pi / k^2 := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul hb.le]; norm_num
  rw [this]; field_simp

theorem missing_area_WRONG (n : ℝ) : ∫ c in (0:ℝ)..1, n^3 * (1 - c)^2 = n^3 / 2 := by
  have h : ∀ c ∈ uIcc (0:ℝ) 1, HasDerivAt (fun t : ℝ => -(n^3 * (1 - t)^3 / 3)) (n^3 * (1 - c)^2) c := by
    intro c _
    have h1 := ((((hasDerivAt_id c).const_sub 1).pow 3).const_mul (n^3)).div_const 3 |>.neg
    have e : n^3 * (1 - c)^2 = -(n^3 * (((3:ℕ):ℝ) * (1 - c) ^ (3-1) * (-1)) / 3) := by
      norm_num; ring
    rw [e]; exact h1
  rw [integral_eq_sub_of_hasDerivAt h (by apply Continuous.intervalIntegrable; fun_prop)]
  ring

theorem spectators_change_count_WRONG {S0 S3 M M' : ℝ} (h0 : 0 < S0) (h3 : 0 < S3) (hM : 0 ≤ M) (hMM : M < M') :
    S3 / (S0 + M) < S3 / (S0 + M') := by
  apply div_lt_div_of_pos_left h3 <;> linarith

theorem one_pair_wrong_sign_WRONG {NB NF cB cF : ℝ} (hF : 0 < NF) (hBF : NF < NB) (hB : 0 < cB) (hcF : 0 < cF) (h2 : NB * cB^2 = NF * cF^2) :
    0 < NB * cB^3 - NF * cF^3 := by
  have hlt : cB < cF := by
    by_contra hge
    rw [not_lt] at hge
    have h4 : cF^2 ≤ cB^2 := by gcongr
    have h5 : NF * cF^2 ≤ NF * cB^2 := by gcongr
    have h6 : NF * cB^2 < NB * cB^2 := by gcongr
    linarith
  have e : NB * cB^3 - NF * cF^3 = NF * cF^2 * (cB - cF) := by linear_combination cB * h2
  rw [e]; exact mul_neg_of_pos_of_neg (by positivity) (by linarith)

theorem content_free_WRONG : ((7/5:ℝ)^2 + (1/5)^2 - 1 - 1 = 0) ∧ ((1:ℝ)^2 + 1^2 - 1 - 1 = 0) ∧
    ((7/5:ℝ)^3 + (1/5)^3 - 1 - 1 = (1:ℝ)^3 + 1^3 - 1 - 1) := by norm_num

theorem driven_every_rho_WRONG {a G rho : ℝ} (ha : 0 < a) (hG : 0 < G) (hr : 0 < rho) :
    ∃ z : ℝ, z < 0 ∧ a * rho = 3 * z * Real.sqrt (8 * Real.pi * G * rho / 3) := by
  have hH : 0 < Real.sqrt (8 * Real.pi * G * rho / 3) := Real.sqrt_pos.mpr (by have := Real.pi_pos; positivity)
  exact ⟨a * rho / (3 * Real.sqrt (8 * Real.pi * G * rho / 3)), by positivity, by field_simp⟩

end SHO28
