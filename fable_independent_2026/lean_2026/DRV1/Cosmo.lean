import DRV1.Solar

/-!
# DRV1.Cosmo — the background with the charge share (steps S13, S15, S16)

Lane DRV1.
* `conserved_comoving` (rules 2, 3; P-charge): if the charge density obeys n' = -3 (a'/a) n (a conserved current on FRW),
  then n a^3 is constant: the falling clock's charge dilutes as cold dust. The same ODE with p = 0 gives rho a^3 constant.
* `frw_dust_QX17B` (re-proof of QX17B `frw_dust`): the K(Q) clock's FRW energy is I0 (1 + w0 / a^3) / (2 K a^3), cold dust
  plus a stiff a^-6 remainder; `ac2q_frw_stress_zero` (QX17B): the stiffness stress vanishes on FRW; `Y_gating`
  (L297): at a homogeneous background the scalar couples only at second order.
* `friedmann_share` (P-Friedmann + X): with rho_c = X rho_b and both diluting as a^-3, H^2 / H0^2 = (1 + X) Omega_b a^-3
  + Omega_L, and Omega_m = (1 + X) Omega_b.
* `counted_once` (rule 5): a hot system holds X times its baryons, M_tot = (1 + X) M_b, baryon fraction 1 / (1 + X);
  at X = 5.41 that is 100/641.
* `vstar_scaling` (rule 6's v*(z) = v*(0) H0 / H(z)): algebra only. R_3 and the joint are NOT FORMALIZED (a lane's
  construction from FLD1's shells; not a solution of the action).
-/

namespace DRV1

/-- conserved current on FRW: n' = -3 (a'/a) n with a > 0 implies n a^3 is constant -/
theorem conserved_comoving {n a n' a' : ℝ → ℝ} (ha : ∀ t, 0 < a t)
    (hn : ∀ t, HasDerivAt n (n' t) t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (hcons : ∀ t, n' t = -3 * (a' t / a t) * n t) (t : ℝ) :
    n t * a t ^ 3 = n 0 * a 0 ^ 3 := by
  have hd : ∀ s, HasDerivAt (fun s => n s * a s ^ 3) 0 s := by
    intro s
    have h := (hn s).mul ((hda s).pow 3)
    refine h.congr_deriv ?_
    rw [hcons s]
    have := (ha s).ne'
    simp only [Pi.pow_apply]
    field_simp
    norm_num
  have hdiff : Differentiable ℝ (fun s => n s * a s ^ 3) := fun s => (hd s).differentiableAt
  exact is_const_of_deriv_eq_zero hdiff (fun s => (hd s).deriv) t 0

/-- QX17B `frw_dust`, re-proved -/
theorem frw_dust_QX17B (μ K I0 a : ℝ) (hμ : 0 < μ) (hK : 0 < K) (ha : 0 < a) :
    μ ^ 2 / (2 * K) * ((1 + I0 / (2 * μ ^ 2 * a ^ 3)) ^ 2 - 1)
      = I0 * (1 + I0 / (4 * μ ^ 2) / a ^ 3) / (2 * K * a ^ 3) := by
  field_simp
  ring

/-- QX17B `ac2q_frw_stress_zero`, re-proved -/
theorem ac2q_frw_stress_zero (Q : ℝ) :
    -(Q ^ 2) ^ 2 / 2 + Q ^ 4 / 2 = 0 ∧ -2 * Q ^ 2 * Q ^ 2 + 2 * Q ^ 4 = 0 := by
  constructor <;> ring

/-- L297 `Y_gating_homogeneous`, re-proved -/
theorem Y_gating (h ε : ℝ) : (0 + ε * h) ^ 2 - 0 = ε ^ 2 * h ^ 2 := by ring

/-- the background with the share: Friedmann H^2 = (8 pi G/3)(rho_b + rho_c + rho_L), rho_b = rho_b0 / a^3,
    rho_c = X rho_b, rho_L constant; with rho_crit0 = 3 H0^2/(8 pi G) the expansion rate is
    H^2/H0^2 = (1 + X) Omega_b / a^3 + Omega_L -/
theorem friedmann_share {G H H0 a ρb0 ρL X : ℝ} (hG : 0 < G) (hH0 : 0 < H0) (ha : 0 < a)
    (hF : H ^ 2 = 8 * Real.pi * G / 3 * (ρb0 / a ^ 3 + X * (ρb0 / a ^ 3) + ρL)) :
    H ^ 2 / H0 ^ 2 = (1 + X) * (ρb0 / rhoCrit G H0) / a ^ 3 + ρL / rhoCrit G H0 := by
  unfold rhoCrit
  have hpi := Real.pi_pos
  rw [hF]
  field_simp

/-- Omega_m = (1 + X) Omega_b -/
theorem omega_m_share {Ωb X : ℝ} : Ωb + X * Ωb = (1 + X) * Ωb := by ring

/-- rule 5, counted once: a hot system holding X times its baryons has M_tot = (1 + X) M_b and baryon fraction 1/(1+X) -/
theorem counted_once {Mb X : ℝ} (hMb : 0 < Mb) (hX : 0 ≤ X) :
    Mb + X * Mb = (1 + X) * Mb ∧ Mb / (Mb + X * Mb) = 1 / (1 + X) := by
  refine ⟨by ring, ?_⟩
  have : 0 < 1 + X := by linarith
  field_simp

theorem counted_once_value : (1 : ℚ) / (1 + 541 / 100) = 100 / 641 := by norm_num

/-- rule 6's speed: v*(z) = v*(0) H0 / H(z) falls as H grows -/
theorem vstar_scaling {v0 H0 H1 H2 : ℝ} (hv : 0 < v0) (hH0 : 0 < H0) (h1 : 0 < H1) (h12 : H1 ≤ H2) :
    v0 * H0 / H2 ≤ v0 * H0 / H1 :=
  div_le_div_of_nonneg_left (by positivity) h1 h12

end DRV1
