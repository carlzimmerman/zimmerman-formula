import DRV1.ChainClosureMuK
import DRV1.Variational
import DRV1.Scalar
import PNX1.Extract
import PNX1.Stress
import SKY1

/-!
# NVA1 part B: non-vacuity witnesses (post-Newtonian, cosmology, perturbation, health, lattice, chain closure)

Lane NVA1 (non-vacuity audit of the Lean record behind the derivation spine), part B.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

For each listed theorem with hypotheses: a named theorem here applies it to explicit arguments that meet every
hypothesis at once (PARAMETERS ONLY: numbers; WITNESSED: functions, fields or structures, not the zero element).
The analysis witnesses (Solve2, Assemble) are in `NVA1_B2.lean`.

Findings proved here:
* `degenerate_coeff2_zero`: the hypothesis of `DRV1.coeff2_zero` (the series vanishes at every small e != 0)
  forces all three coefficients C2 = C3 = C4 = 0; `degenerate_coeff2_zero_on_ansatz`: on KM3's ansatz at
  `beta_one`'s solution (b = 0, d = (alpha - 2)/8, gamma = 1, m != 0, alpha != 2) the e^3 coefficient of the
  n-bracket is m^3 (alpha - 2)^2 / (2 r^3) != 0, so that hypothesis is never met there.
* `empty_background_with_matter_and_nonneg_lambda`: a `DRV1.Background` with G > 0, X > -1 and rho_L >= 0 has
  n(0) <= 0: the structure (a > 0 at EVERY real time) has no member with positive baryon density with rho_L >= 0 (the
  past singularity). `bgStatic` is a member with n = 1 (rho_L = -(1 + X), static), so the class is not trivial.
-/

open Filter Topology Real

namespace NVA1.B

open DRV1

/-! ## Cosmo -/

/-- `Cosmo.conserved_comoving`: a = e^t, n = e^(-3t) (non-constant), n' = -3 n, a' = a. -/
theorem w_conserved_comoving (t : ℝ) :
    Real.exp (-3 * t) * Real.exp t ^ 3 = Real.exp (-3 * 0) * Real.exp 0 ^ 3 := by
  refine conserved_comoving (n := fun s => Real.exp (-3 * s)) (a := Real.exp)
    (n' := fun s => -3 * Real.exp (-3 * s)) (a' := Real.exp) (fun s => Real.exp_pos s) ?_ ?_ ?_ t
  · intro s
    have h := ((hasDerivAt_id s).const_mul (-3 : ℝ)).exp
    exact h.congr_deriv (by show Real.exp (-3 * s) * (-3 * 1) = -3 * Real.exp (-3 * s); ring)
  · intro s; exact Real.hasDerivAt_exp s
  · intro s
    rw [div_self (Real.exp_pos s).ne']; ring

theorem w_frw_dust_QX17B : True := by
  have := frw_dust_QX17B 1 1 1 1 one_pos one_pos one_pos; trivial

theorem w_friedmann_share : True := by
  have := friedmann_share (G := 1) (H0 := 1) (a := 1) (ρb0 := 1) (ρL := 0) (X := 0)
    (H := Real.sqrt (8 * Real.pi * 1 / 3 * (1 / 1 ^ 3 + 0 * (1 / 1 ^ 3) + 0))) one_pos one_pos one_pos
    (Real.sq_sqrt (by positivity))
  trivial

theorem w_counted_once : True := by
  have := counted_once (Mb := 1) (X := 541 / 100) one_pos (by norm_num); trivial

theorem w_vstar_scaling : True := by
  have := vstar_scaling (v0 := 1) (H0 := 1) (H1 := 1) (H2 := 2) one_pos one_pos one_pos (by norm_num); trivial

/-! ## Health -/

theorem w_critA_outside_cone : True := by
  have := critA_outside_cone 1 1 one_ne_zero; trivial

theorem w_g8b_one_cell : True := by
  have := g8b_one_cell 1 1 1 2 1 1 1 1 one_pos one_pos one_ne_zero (by norm_num) one_pos le_rfl; trivial

theorem w_kin_entries : True := by
  have := kin_entries 1 1 1 1 1 0 1 one_pos one_pos one_pos one_ne_zero rfl; trivial

theorem w_sigma_eliminated : True := by
  have := sigma_eliminated 1 1 1 1 1 1 1 one_pos one_pos one_pos one_ne_zero one_ne_zero zero_le_one; trivial

theorem w_tau_advances : True := by
  have := tau_advances (u0 := 2) (u1 := 1) (u2 := 0) (u3 := 0) (k0 := 1) (k1 := 1) (k2 := 0) (k3 := 0)
    (by norm_num) one_pos (by norm_num) (by norm_num)
  trivial

theorem w_tensor_minkowski : True := by
  have := tensor_minkowski 1 1 one_pos; trivial

/-- `Health.no_closed_chain`: two legs, d = (1, 2). -/
theorem w_no_closed_chain : ∑ i ∈ (Finset.univ : Finset (Fin 2)), (((i : ℕ) : ℝ) + 1) ≠ 0 :=
  no_closed_chain Finset.univ (fun i : Fin 2 => ((i : ℕ) : ℝ) + 1) (fun i _ => by positivity)
    ⟨0, Finset.mem_univ _, by norm_num⟩

/-! ## PPN -/

theorem w_static_linear : True := by
  have := static_linear 1 1 0 1 0 0 one_ne_zero (by norm_num); trivial

theorem w_newton_constant : True := by
  have := newton_constant 1 1 0 1 one_ne_zero (by norm_num); trivial

theorem w_beta_one : (0 : ℝ) = 0 ∧ (-1 / 4 : ℝ) = (0 - 2) / 8 :=
  beta_one 0 0 (-1 / 4) (by norm_num) (by unfold eqN gammaExt; norm_num) (by unfold eqZ gammaExt; norm_num)

theorem w_beta_value : (1 : ℝ) + 0 = 1 :=
  beta_value 0 0 (-1 / 4) (by norm_num) (by unfold eqN gammaExt; norm_num) (by unfold eqZ gammaExt; norm_num)

theorem w_beta_control : (1 : ℝ) + 1 / 2 = 3 / 2 :=
  beta_control 0 (1 / 2) (-1) (by norm_num) (by unfold eqN; norm_num) (by unfold eqZ; norm_num)

theorem w_alpha2_bps_vs_fj : True := by
  have := alpha2_bps_vs_fj 1 1 one_ne_zero (by norm_num); trivial

theorem w_nordtvedt : True := by
  have := nordtvedt 1 1 one_ne_zero; trivial

theorem w_screen_ppn : True := by
  have := screen_ppn (Lstar := 1) (a0 := 1) (r := 2) (gN := 1) one_pos one_pos; trivial

/-! ## PNX1 -/

theorem w_khronon_alpha2_eq_closed : True := by
  have := PNX1.khronon_alpha2_eq_closed 1 1 one_ne_zero (by norm_num); trivial

theorem w_khronon_vs_km3 : True := by
  have := PNX1.khronon_vs_km3 1 1 one_ne_zero (by norm_num); trivial

theorem w_rhoQ_formula : True := by
  have := PNX1.rhoQ_formula 1 1 2 one_ne_zero; trivial

theorem w_zetas_zero : (0 : ℝ) = 0 ∧ (0 : ℝ) = 0 ∧ (0 : ℝ) = 0 :=
  PNX1.zetas_zero 1 1 0 4 2 6 0 0 0 ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ (by norm_num) (by norm_num) (by norm_num)

/-! ## Perturb -/

theorem w_pressure_bound : True := by
  have := pressure_bound (1 / 10 ^ 10) 1 1 (by norm_num) (by norm_num); trivial

theorem w_poisson_source : True := by
  have := poisson_source 1 2 2 1 1 (by norm_num); trivial

theorem w_omega_share : True := by
  have := omega_share 1 2 2 1 1 one_pos one_pos; trivial

theorem w_eds_growing : True := by
  have := eds_growing 1 one_pos; trivial

theorem w_eds_decaying : True := by
  have := eds_decaying 1 one_pos; trivial

/-! ## Scalar -/

/-- `Scalar.quad_EL`: M = KM1's own matrix (symmetric by `km1_symmetric`), v = (1, 2, 3). -/
theorem w_quad_EL : True := by
  have := quad_EL (km1M 1 1 1 1) (fun i j => km1_symmetric 1 1 1 1 i j) ![1, 2, 3] 0; trivial

theorem w_reduced_scalar : True := by
  have := reduced_scalar 1 1 1 1 one_ne_zero one_ne_zero one_ne_zero; trivial

theorem w_scalar_healthy : True := by
  have := scalar_healthy 1 1 one_pos one_pos (by norm_num); trivial

theorem w_dispersion_is_det : True := by
  have := dispersion_is_det 1 1 1 1 one_ne_zero one_ne_zero; trivial

theorem w_ghost_if_eps_neg : (8 + 12 * (-1 / 3 : ℝ)) / (-1 / 3) < 0 :=
  ghost_if_eps_neg (-1 / 3) (by norm_num) (by norm_num)

/-! ## SKY1 -/

theorem w_lam_par : True := by
  have := SKY1.lam_par 1 one_pos; trivial

/-! ## PNDerive -/

theorem w_extrinsic_static : True := by
  have := extrinsic_static 1 0 0 0 0 one_ne_zero rfl rfl rfl; trivial

/-- symmetric Hessian H_ab = a + b (not zero, not constant) -/
def Hs (a b : Fin 3) : ℝ := ((a : ℕ) : ℝ) + ((b : ℕ) : ℝ)

theorem Hs_symm : ∀ a b, Hs a b = Hs b a := fun a b => by unfold Hs; ring

theorem w_ricci_trace : True := by
  have := ricci_trace ![1, 2, 3] Hs Hs_symm; trivial

theorem w_R3_conformal : True := by
  have := R3_conformal 1 ![1, 2, 3] Hs Hs_symm; trivial

theorem w_radial_jets : True := by
  have := radial_jets ![1, 0, 0] 1 2 3 one_ne_zero (by simp); trivial

/-- KM3's ansatz at e = m = b = c1 = d = r = 1 gives the derivative hypotheses of `ibp_radial`, `EL_n_formula`,
`EL_z_formula` (non-constant n, zeta). -/
theorem w_ibp_radial : True := by
  obtain ⟨h1, _h2, h3, h4⟩ := ansatz_derivs 1 1 1 1 1 1 one_ne_zero
  have := ibp_radial 0 1 _ _ (fun s => aZ1 1 1 s 1 1) _ _ _ one_ne_zero h1 h3 h4 rfl; trivial

theorem w_EL_n_formula : True := by
  obtain ⟨h1, h2, h3, h4⟩ := ansatz_derivs 1 1 1 1 1 1 one_ne_zero
  have := EL_n_formula 0 1 _ _ (fun s => aN1 1 1 s 1) (fun s => aZ1 1 1 s 1 1) _ _ _ _ h1 h3 h2 h4 rfl rfl
  trivial

theorem w_EL_z_formula : True := by
  obtain ⟨h1, h2, h3, h4⟩ := ansatz_derivs 1 1 1 1 1 1 one_ne_zero
  have := EL_z_formula 0 1 _ _ (fun s => aN1 1 1 s 1) (fun s => aZ1 1 1 s 1 1) _ _ _ _ h1 h3 h2 h4 rfl rfl
  trivial

theorem w_ansatz_derivs : True := by
  have := ansatz_derivs 1 1 1 1 1 1 one_ne_zero; trivial

theorem w_series_n : True := by
  have := series_n 1 1 1 1 1 1 1 one_ne_zero; trivial

theorem w_series_z : True := by
  have := series_z 1 1 1 1 1 1 1 one_ne_zero; trivial

/-- `PNDerive.coeff2_limit`: u = id (continuous, u 0 = 0, not constant), C = (1, 2, 3). -/
theorem w_coeff2_limit :
    Tendsto (fun e => Real.exp (id e) * (e ^ 2 * 1 + e ^ 3 * 2 + e ^ 4 * 3) / e ^ 2) (𝓝[≠] 0) (𝓝 1) :=
  coeff2_limit 1 2 3 id continuous_id rfl

/-- `PNDerive.coeff2_zero`: its hypotheses can be met (u = id, C2 = C3 = C4 = 0), and only so: see
`degenerate_coeff2_zero`. -/
theorem w_coeff2_zero : (0 : ℝ) = 0 :=
  coeff2_zero 0 0 0 id continuous_id rfl (Eventually.of_forall fun e => by simp)

/-- DEGENERATE: the hypothesis of `coeff2_zero` forces all three coefficients to vanish. -/
theorem degenerate_coeff2_zero (C2 C3 C4 : ℝ) (u : ℝ → ℝ)
    (hE : ∀ᶠ e in 𝓝[≠] (0 : ℝ), Real.exp (u e) * (e ^ 2 * C2 + e ^ 3 * C3 + e ^ 4 * C4) = 0) :
    C2 = 0 ∧ C3 = 0 ∧ C4 = 0 := by
  have h1 : ∀ᶠ e in 𝓝[≠] (0 : ℝ), C2 + e * C3 + e ^ 2 * C4 = 0 := by
    filter_upwards [hE, self_mem_nhdsWithin] with e he hne
    have hne' : e ≠ 0 := hne
    have hp := (mul_eq_zero.mp he).resolve_left (Real.exp_pos _).ne'
    have : e ^ 2 * (C2 + e * C3 + e ^ 2 * C4) = 0 := by linear_combination hp
    exact (mul_eq_zero.mp this).resolve_left (pow_ne_zero 2 hne')
  have lim : ∀ (P : ℝ → ℝ) (c : ℝ), Continuous P → P 0 = c → (∀ᶠ e in 𝓝[≠] (0 : ℝ), P e = 0) → c = 0 := by
    intro P c hP hc hev
    have t1 : Tendsto P (𝓝[≠] 0) (𝓝 c) := by rw [← hc]; exact (hP.tendsto 0).mono_left nhdsWithin_le_nhds
    have t2 : Tendsto P (𝓝[≠] 0) (𝓝 0) := tendsto_const_nhds.congr' (hev.mono fun e he => he.symm)
    exact tendsto_nhds_unique t1 t2
  have hC2 : C2 = 0 := lim (fun e => C2 + e * C3 + e ^ 2 * C4) C2 (by fun_prop) (by simp) h1
  have h2 : ∀ᶠ e in 𝓝[≠] (0 : ℝ), C3 + e * C4 = 0 := by
    filter_upwards [h1, self_mem_nhdsWithin] with e he hne
    have hne' : e ≠ 0 := hne
    have : e * (C3 + e * C4) = 0 := by rw [hC2] at he; linear_combination he
    exact (mul_eq_zero.mp this).resolve_left hne'
  have hC3 : C3 = 0 := lim (fun e => C3 + e * C4) C3 (by fun_prop) (by simp) h2
  have h3 : ∀ᶠ e in 𝓝[≠] (0 : ℝ), C4 = 0 := by
    filter_upwards [h2, self_mem_nhdsWithin] with e he hne
    have hne' : e ≠ 0 := hne
    have : e * C4 = 0 := by rw [hC3] at he; linear_combination he
    exact (mul_eq_zero.mp this).resolve_left hne'
  exact ⟨hC2, hC3, lim (fun _ => C4) C4 continuous_const rfl h3⟩

/-- On KM3's ansatz at `beta_one`'s solution the e^3 coefficient of `series_n` is m^3 (alpha - 2)^2/(2 r^3) != 0:
`coeff2_zero`'s hypothesis is never met there (by `degenerate_coeff2_zero`). -/
theorem degenerate_coeff2_zero_on_ansatz (alpha m r : ℝ) (ha : alpha ≠ 2) (hm : m ≠ 0) (hr : r ≠ 0) :
    -4 * m ^ 3 * (alpha * 0 * gammaExt - alpha * 0 - alpha * ((alpha - 2) / 8) + 2 * gammaExt * ((alpha - 2) / 8))
        / r ^ 3 = m ^ 3 * (alpha - 2) ^ 2 / (2 * r ^ 3) ∧
    m ^ 3 * (alpha - 2) ^ 2 / (2 * r ^ 3) ≠ 0 := by
  refine ⟨by unfold gammaExt; field_simp; ring, ?_⟩
  have : alpha - 2 ≠ 0 := sub_ne_zero.mpr ha
  positivity

theorem w_beta_from_action : (0 : ℝ) = 0 ∧ (-1 / 4 : ℝ) = (0 - 2) / 8 :=
  beta_from_action 0 0 (-1 / 4) 1 1 (by norm_num) one_ne_zero one_ne_zero
    (by unfold eqN gammaExt; norm_num) (by unfold eqZ gammaExt; norm_num)

/-! ## Lattice (A8) and Variational (A10) -/

open DRV1.LAT in
/-- one face, one unknown: G = id (no nonzero null vector), w = 1, g = c = e_0 (not zero) -/
noncomputable def GmW : Fin 1 → Vn 1 →L[ℝ] Vn 1 := fun _ => ContinuousLinearMap.id ℝ (Vn 1)

open DRV1.LAT in
theorem GmW_poinc : Poinc GmW := fun u hu => by simpa [GmW] using hu 0

noncomputable def e0 : DRV1.LAT.Vn 1 := EuclideanSpace.single 0 1

theorem e0_ne : e0 ≠ 0 := by
  intro h
  have := congrArg (fun v : DRV1.LAT.Vn 1 => v 0) h
  simp [e0] at this

open DRV1.LAT in
theorem w_formB_lattice_existsUnique :
    ∃! u, ∀ z, latE fB (fun _ => 1) GmW (fun _ => e0) e0 u ≤ latE fB (fun _ => 1) GmW (fun _ => e0) e0 z :=
  formB_lattice_existsUnique (fun _ => one_pos) GmW_poinc _ _

open DRV1.LAT in
theorem w_formB_lattice_EL : ∃ u : Vn 1, ∀ z,
    ∑ k, 2 * (fun _ => (1 : ℝ)) k * muB ‖GmW k u + (fun _ => e0) k‖ * inner ℝ (GmW k u + (fun _ => e0) k) (GmW k z)
      + inner ℝ e0 z = 0 := by
  obtain ⟨u, hu, -⟩ := w_formB_lattice_existsUnique
  exact ⟨u, formB_lattice_EL hu⟩

open DRV1.LAT in
theorem w_variational_lattice_existsUnique :
    ∃! u, ∀ z, latE fB (fun _ => 1) GmW (fun _ => e0) e0 u ≤ latE fB (fun _ => 1) GmW (fun _ => e0) e0 z :=
  DRV1.VAR.variational_lattice_existsUnique (fun _ => one_pos) (ContinuousLinearMap.id ℝ (Vn 1))
    (fun u hu => by simpa [GmW] using hu 0) _ _

/-! ## G8b chain (H2N5) -/

open Matrix in
theorem w_C1_chain : True := by
  have hD : Function.Injective (1 : Matrix (Fin 2) (Fin 2) ℝ).mulVec := by
    intro u v h; simpa using h
  have hAiF : (((1 : ℝ)⁻¹ • (1 : Matrix (Fin 2) (Fin 2) ℝ)) - 1).PosSemidef := by
    simp only [inv_one, one_smul, sub_self]; exact PosSemidef.zero
  have := DRV1.G8b.H2N5.C1_chain 1 one_pos (1 : Matrix (Fin 2) (Fin 2) ℝ) hD 1 1 PosDef.one PosDef.one hAiF
    1 (fun _ => 1) 1 one_pos (fun _ => le_rfl)
  trivial

open Matrix in
theorem w_C2_chain_from_Y : True := by
  have hD : Function.Injective (1 : Matrix (Fin 2) (Fin 2) ℝ).mulVec := by
    intro u v h; simpa using h
  have := DRV1.G8b.H2N5.C2_chain_from_Y 1 one_pos (1 : Matrix (Fin 2) (Fin 2) ℝ) hD (fun _ => 1) (fun _ => 1 / 2)
    (fun _ => true) (fun _ => one_pos) (fun _ => by norm_num) 1 (fun _ => 1) 1 one_pos (fun _ => le_rfl)
  trivial

/-- `G8b.H2N5.Cont_chain` on E = W = C: K = c0 = 1, J = id (not zero), T = 1, G = 1. -/
theorem w_Cont_chain : True := by
  have hT0 : (0 : ℂ →L[ℂ] ℂ) ≤ ((1 : (ℂ →L[ℂ] ℂ)ˣ) : ℂ →L[ℂ] ℂ) := by
    rw [Units.val_one]; simpa using star_mul_self_nonneg (1 : ℂ →L[ℂ] ℂ)
  have hTK : ((1 : (ℂ →L[ℂ] ℂ)ˣ) : ℂ →L[ℂ] ℂ) ≤ (((1 : ℝ) : ℂ)⁻¹ : ℂ) • (1 : ℂ →L[ℂ] ℂ) := by simp
  have hG : (((1 : ℝ) : ℂ)) • (1 : ℂ →L[ℂ] ℂ) ≤ 1 := by simp
  have := DRV1.G8b.H2N5.Cont_chain 1 1 one_pos (ContinuousLinearMap.id ℂ ℂ) 1 hT0 hTK 1 hG
  trivial

/-! ## Postulate structures: non-trivial members -/

/-- a FormB with the fitted values (G = c = H0 = 1 are placeholders, not data) -/
noncomputable def PW : FormB :=
  { G := 1, c := 1, hG := one_pos, hc := one_pos, H0 := 1, hH0 := one_pos, ΩΛ := 7 / 10, hΩΛ := by norm_num,
    κ := 1 / 2, κ_fitted := rfl, X := 541 / 100, X_fitted := rfl, Lstar := 1, Lstar_pos := one_pos }

/-- a static sphere with a uniform-density core: M(r) = m + r^3, rho = 3/(4 pi) (not zero), g = the law -/
noncomputable def ballSphere {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) (m : ℝ) (hm : 0 < m) : StaticSphere G a0 where
  g := fun r => nuB (G * (m + r ^ 3) / r ^ 2 / a0) * (G * (m + r ^ 3) / r ^ 2)
  gN := fun r => G * (m + r ^ 3) / r ^ 2
  M := fun r => m + r ^ 3
  ρ := fun _ => 3 / (4 * π)
  EL := by
    intro r hr
    have hev : (fun s => s ^ 2 * (muB (nuB (G * (m + s ^ 3) / s ^ 2 / a0) * (G * (m + s ^ 3) / s ^ 2) / a0) *
        (nuB (G * (m + s ^ 3) / s ^ 2 / a0) * (G * (m + s ^ 3) / s ^ 2)))) =ᶠ[𝓝 r]
        fun s => G * (m + s ^ 3) := by
      filter_upwards [lt_mem_nhds hr] with s hs
      have hgN : 0 < G * (m + s ^ 3) / s ^ 2 := by positivity
      have hg : 0 < nuB (G * (m + s ^ 3) / s ^ 2 / a0) * (G * (m + s ^ 3) / s ^ 2) :=
        mul_pos (by unfold nuB; positivity) hgN
      have h1 := (law_iff_nu ha hg hgN).mpr rfl
      have h2 := (gauss_iff_law ha hg).mpr h1
      rw [h2]; field_simp
    have hd : HasDerivAt (fun s => G * (m + s ^ 3)) (G * (4 * π * r ^ 2 * (3 / (4 * π)))) r := by
      have := ((hasDerivAt_pow 3 r).const_add m).const_mul G
      refine this.congr_deriv ?_
      have := Real.pi_pos
      field_simp; ring
    exact hd.congr_of_eventuallyEq hev
  newton := fun _ _ => rfl
  mass := fun r _ => by
    have := (hasDerivAt_pow 3 r).const_add m
    refine this.congr_deriv ?_
    have := Real.pi_pos
    field_simp; ring
  reg := by
    refine tendsto_const_nhds.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have hs' : 0 < s := hs
    have hgN : 0 < G * (m + s ^ 3) / s ^ 2 := by positivity
    have hg : 0 < nuB (G * (m + s ^ 3) / s ^ 2 / a0) * (G * (m + s ^ 3) / s ^ 2) :=
      mul_pos (by unfold nuB; positivity) hgN
    have h1 := (law_iff_nu ha hg hgN).mpr rfl
    have h2 := (gauss_iff_law ha hg).mpr h1
    rw [h2]; ring
  g_pos := fun r hr => mul_pos (by unfold nuB; positivity) (by positivity)
  M_pos := fun r hr => by positivity
  ρ_nonneg := fun _ _ => by positivity

/-- a Background with n = 1 (not zero): static, H = 0, rho_L = -(1 + X) -/
noncomputable def bgStatic (G H0 X : ℝ) : Background G H0 X where
  a := fun _ => 1
  a' := fun _ => 0
  H := fun _ => 0
  n := fun _ => 1
  n' := fun _ => 0
  ρL := -(1 + X)
  a_pos := fun _ => one_pos
  da := fun t => hasDerivAt_const t 1
  dn := fun t => hasDerivAt_const t 1
  conserved := fun _ => by simp
  friedmann := fun _ => by ring
  hubble := fun _ => by simp
  a_zero := rfl

theorem bgStatic_n (G H0 X : ℝ) : (bgStatic G H0 X).n 0 = 1 := rfl

/-- the screen P14 with L* = 1 -/
def scrW : P14Screen := ⟨1, one_pos⟩

/-- the joint P16 with R_3 = 1/2 and S = clamp(r, 0, 1) -/
noncomputable def jointW : P16Joint where
  vstar0 := 1
  H0 := 1
  Hz := fun _ => 1
  R3 := 1 / 2
  R3_pos := by norm_num
  S := fun r => max 0 (min r 1)
  S_mono := fun _ _ h => max_le_max le_rfl (min_le_min h le_rfl)
  S_cont := by fun_prop
  S_zero := by simp
  S_lt := by norm_num
  S_lim := by
    refine tendsto_const_nhds.congr' ?_
    filter_upwards [eventually_ge_atTop (1 : ℝ)] with r hr
    rw [min_eq_right hr]; norm_num

/-- `DRV1.StaticSphere.newton_limit` on the uniform-core sphere (G = a0 = m = r = 1). -/
theorem w_newton_limit :
    0 ≤ (ballSphere (G := 1) (a0 := 1) one_pos one_pos 1 one_pos).g 1
        - (ballSphere (G := 1) (a0 := 1) one_pos one_pos 1 one_pos).gN 1 ∧
      (ballSphere (G := 1) (a0 := 1) one_pos one_pos 1 one_pos).g 1
        - (ballSphere (G := 1) (a0 := 1) one_pos one_pos 1 one_pos).gN 1 ≤ 1 :=
  StaticSphere.newton_limit _ one_pos one_pos one_pos

/-- `DRV1.CC.chain_closure`: every hypothesis met at once, with the non-zero members above (rho_Lambda constant
by design, P8). -/
theorem w_chain_closure : True := by
  have := DRV1.CC.chain_closure PW Footing.alt (ballSphere PW.hG (PW.a0_pos .alt) 1 one_pos)
    (bgStatic PW.G PW.H0 PW.X) (fun _ => 1) (fun t => hasDerivAt_const t 1) scrW jointW
  trivial

theorem w_chain_closure_muK : True := by
  have := DRV1.CC.chain_closure_muK PW Footing.canonical (ballSphere PW.hG (PW.a0_pos .canonical) 1 one_pos)
    (bgStatic PW.G PW.H0 PW.X) (fun _ => 1) (fun t => hasDerivAt_const t 1) scrW jointW
  trivial

/-- the members are not the zero elements -/
theorem nontrivial_B : (bgStatic 1 1 (541 / 100)).n 0 = 1 ∧
    (ballSphere (G := 1) (a0 := 1) one_pos one_pos 1 one_pos).ρ 1 ≠ 0 ∧
    jointW.S 1 = 1 ∧ scrW.Lstar = 1 := by
  refine ⟨rfl, ?_, ?_, rfl⟩
  · show (3 : ℝ) / (4 * π) ≠ 0
    have := Real.pi_pos; positivity
  · show max 0 (min (1 : ℝ) 1) = 1
    norm_num

/-! ## Background: no positive matter with rho_L >= 0 -/

/-- A `DRV1.Background` with G > 0, X > -1 and rho_L >= 0 has n(0) <= 0. The structure asks a(t) > 0 at every real t;
with matter (n(0) > 0) z = a^(3/2) has |z'| >= sqrt(D) > 0 everywhere, so z reaches 0 at a finite time. -/
theorem empty_background_with_matter_and_nonneg_lambda {G H0 X : ℝ} (B : Background G H0 X) (hG : 0 < G)
    (hX : -1 < X) (hL : 0 ≤ B.ρL) : B.n 0 ≤ 0 := by
  by_contra hn
  push Not at hn
  set k := 8 * π * G / 3 with hk_def
  have hk : 0 < k := by have := Real.pi_pos; positivity
  set D := 9 / 4 * k * ((1 + X) * B.n 0) with hD_def
  have h1X : 0 < 1 + X := by linarith
  have hD : 0 < D := by positivity
  set z : ℝ → ℝ := fun s => B.a s * Real.sqrt (B.a s) with hz_def
  set z' : ℝ → ℝ := fun s => B.a' s * Real.sqrt (B.a s) + B.a s * (B.a' s / (2 * Real.sqrt (B.a s)))
    with hz'_def
  have hzd : ∀ t, HasDerivAt z (z' t) t := fun t =>
    (B.da t).mul ((B.da t).sqrt (B.a_pos t).ne')
  have hzc : Continuous z := continuous_iff_continuousAt.2 fun t => (hzd t).continuousAt
  have hzpos : ∀ t, 0 < z t := fun t => mul_pos (B.a_pos t) (Real.sqrt_pos.2 (B.a_pos t))
  have hbound : ∀ t, D ≤ z' t ^ 2 := by
    intro t
    have ha := B.a_pos t
    set s := Real.sqrt (B.a t) with hs_def
    have hs : 0 < s := Real.sqrt_pos.2 ha
    have hss : s * s = B.a t := Real.mul_self_sqrt ha.le
    have hH : B.a' t = B.H t * B.a t := by
      have := B.hubble t; rw [this]; field_simp
    have hF := B.friedmann t
    have hd := B.dust t
    have e1 : z' t = 3 / 2 * B.a' t * s := by
      simp only [hz'_def]
      field_simp
      linear_combination (-(B.a' t)) * hss
    have e2 : z' t ^ 2 = 9 / 4 * k * ((1 + X) * B.n 0 + B.ρL * B.a t ^ 3) := by
      rw [e1, hH]
      have h3 : B.a t ^ 3 ≠ 0 := by positivity
      have hF' : B.H t ^ 2 = k * ((1 + X) * (B.n 0 / B.a t ^ 3) + B.ρL) := by rw [hF, hd]; ring
      have : (3 / 2 * (B.H t * B.a t) * s) ^ 2 = 9 / 4 * B.H t ^ 2 * B.a t ^ 2 * (s * s) := by ring
      rw [this, hss, hF']
      field_simp
    rw [e2]
    have : 0 ≤ B.ρL * B.a t ^ 3 := mul_nonneg hL (by positivity)
    have : 0 ≤ 9 / 4 * k * (B.ρL * B.a t ^ 3) := by positivity
    simp only [hD_def]; nlinarith
  have hmvt : ∀ s t, s < t → D * (t - s) ^ 2 ≤ (z t - z s) ^ 2 := by
    intro s t hst
    obtain ⟨ξ, -, hξ⟩ := exists_hasDerivAt_eq_slope z z' hst hzc.continuousOn (fun x _ => hzd x)
    have ht : t - s ≠ 0 := by linarith
    have : z t - z s = z' ξ * (t - s) := by rw [hξ]; field_simp
    rw [this, mul_pow]
    exact mul_le_mul_of_nonneg_right (hbound ξ) (sq_nonneg _)
  set o := z 0
  have ho : 0 < o := hzpos 0
  set T := 4 * o ^ 2 / D + 1
  have hT1' : 0 ≤ 4 * o ^ 2 / D := by positivity
  have hT1 : 1 ≤ T := by linarith
  have hT0 : 0 < T := by linarith
  have hDT : 4 * o ^ 2 < D * T ^ 2 := by
    have h1 : D * T ≤ D * T ^ 2 := mul_le_mul_of_nonneg_left (by nlinarith) hD.le
    have h2 : D * T = 4 * o ^ 2 + D := by simp only [T]; field_simp
    linarith
  have hp : o < z T := by
    have h := hmvt 0 T hT0
    rw [sub_zero] at h
    by_contra hle; push Not at hle
    have hz := hzpos T
    have : (z T - o) ^ 2 ≤ o ^ 2 := by nlinarith
    nlinarith [sq_nonneg o]
  have hm : o < z (-T) := by
    have h := hmvt (-T) 0 (by linarith)
    rw [zero_sub, neg_neg] at h
    by_contra hle; push Not at hle
    have hz := hzpos (-T)
    have : (o - z (-T)) ^ 2 ≤ o ^ 2 := by nlinarith
    nlinarith [sq_nonneg o]
  rcases le_or_gt (z T) (z (-T)) with hpm | hpm
  · obtain ⟨s, hs, hzs⟩ := intermediate_value_Icc' (show -T ≤ 0 by linarith) hzc.continuousOn
      (show z T ∈ Set.Icc (z 0) (z (-T)) from ⟨hp.le, hpm⟩)
    have h := hmvt s T (by linarith [hs.2])
    rw [hzs, sub_self] at h
    have hTs : 0 < T - s := by linarith [hs.2]
    have : 0 < D * (T - s) ^ 2 := by positivity
    norm_num at h; linarith
  · obtain ⟨s, hs, hzs⟩ := intermediate_value_Icc (show (0 : ℝ) ≤ T by linarith) hzc.continuousOn
      (show z (-T) ∈ Set.Icc (z 0) (z T) from ⟨hm.le, hpm.le⟩)
    have h := hmvt (-T) s (by linarith [hs.1])
    rw [hzs, sub_self] at h
    have hTs : 0 < s - -T := by linarith [hs.1]
    have : 0 < D * (s - -T) ^ 2 := by positivity
    norm_num at h; linarith

end NVA1.B
