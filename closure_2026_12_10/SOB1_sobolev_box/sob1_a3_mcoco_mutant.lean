import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1

namespace Box

variable {n : ℕ} {B : Box n}

namespace Cut

variable (C : Cut B)

theorem nirenberg_flux_twin {A : Vec n → Vec n} {L : ℝ} (hL : 0 < L) (hco : FluxMon A univ 0) (a : V n) (ρ : B.L2Q)
    (r : V n) (hr : (B.U r : Pt n → ℝ) =ᵐ[B.μ] ρ)
    (hweak : ∀ b : V n, ∫ x, inner ℝ (A ((B.Grad a : Pt n → Vec n) x)) ((B.Grad b : Pt n → Vec n) x) ∂B.μ
      + inner ℝ ρ (B.U b) = 0) :
    ∫ x, C.fA A a x ^ 2 ≤ (2 * L * C.N * ‖B.Grad a‖) ^ 2 + 2 * L * ‖B.Grad r‖ * ‖B.Grad a‖ := by
  have hlip := coco_lip hL.le hco
  have hf := C.fA_memLp hlip a
  have hg := C.Dt_memLp a
  have hN := C.N_nonneg
  have hfg : Integrable fun x => C.fA A a x * |C.Dt a x| := int_mul hf hg
  have hf2 := hf.integrable_sq
  set Z := sqrt (∫ x, C.fA A a x ^ 2)
  set Y := sqrt (∫ x, |C.Dt a x| ^ 2) with hYd
  set g := ‖B.Grad a‖
  set gr := ‖B.Grad r‖
  have hZ0 : 0 ≤ Z := sqrt_nonneg _
  have hY0 : 0 ≤ Y := sqrt_nonneg _
  have hZ2 : Z ^ 2 = ∫ x, C.fA A a x ^ 2 := Real.sq_sqrt (integral_nonneg fun x => sq_nonneg _)
  -- lower bound
  have hlow : Z ^ 2 - 2 * L * C.N * (Z * Y) ≤ L * ∫ x, inner ℝ (C.DAe A a x) (C.Vv a x) := by
    have h1 : ∫ x, (C.fA A a x ^ 2 - 2 * L * C.N * (C.fA A a x * |C.Dt a x|))
        ≤ ∫ x, L * inner ℝ (C.DAe A a x) (C.Vv a x) :=
      integral_mono (hf2.sub (hfg.const_mul _)) ((int_inner (C.DAe_memLp hlip a) (C.Vv_memLp a)).const_mul _)
        fun x => C.lower_pt_coco hL.le hco a x
    have i2 : Integrable fun x => 2 * L * C.N * (C.fA A a x * |C.Dt a x|) := by exact hfg.const_mul _
    rw [integral_sub hf2 i2, integral_const_mul, integral_const_mul] at h1
    have hcs := cs_sqrt (C.fA_nonneg A a) (fun x => abs_nonneg _) hf hg
    have hk : 0 ≤ 2 * L * C.N := by positivity
    rw [hZ2]
    nlinarith [mul_le_mul_of_nonneg_left hcs hk]
  -- the rho term
  have hrho : ∫ x, B.ze ρ x * C.w a x ≤ gr * Y := by
    rw [C.rho_parts a ρ]
    set D1 : Pt n → ℝ := (tsupport C.η).indicator (C.Drho ρ)
    have hDm : MemLp (C.Drho ρ) 2 volume :=
      (((memLp_shift (B.ze_memLp ρ) C.e).sub (B.ze_memLp ρ)).const_mul C.h⁻¹).ae_eq
        (Eventually.of_forall fun x => by simp [Drho, div_eq_inv_mul])
    have hD1 : MemLp D1 2 volume := hDm.indicator C.T_meas
    have hv := C.v_memLp a
    have h1 : -∫ x, C.Drho ρ x * C.v a x ≤ ∫ x, |D1 x| * |C.Dt a x| := by
      refine (neg_le_abs _).trans ((abs_integral_le_integral_abs).trans (integral_mono
        (int_mul hDm hv).abs (int_mul hD1.abs hg) fun x => ?_))
      by_cases hx : x ∈ tsupport C.η
      · simp only [D1, indicator_of_mem hx, abs_mul]
        exact mul_le_mul_of_nonneg_left (C.v_abs_le a x) (abs_nonneg _)
      · simp [D1, indicator_of_notMem hx, C.v_zero hx]
    have h2 := cs_sqrt (fun x => abs_nonneg (D1 x)) (fun x => abs_nonneg (C.Dt a x)) hD1.abs hg
    have h3 : sqrt (∫ x, |D1 x| ^ 2) ≤ gr := by
      have e : ∫ x, |D1 x| ^ 2 = ∫ x in tsupport C.η, C.Drho ρ x ^ 2 := by
        rw [← integral_indicator C.T_meas]
        refine integral_congr_ae (Eventually.of_forall fun x => ?_)
        by_cases hx : x ∈ tsupport C.η <;> simp [D1, hx]
      rw [e]
      calc sqrt _ ≤ sqrt (gr ^ 2) := Real.sqrt_le_sqrt (C.Drho_bound ρ r hr)
        _ = gr := Real.sqrt_sq (norm_nonneg _)
    nlinarith [mul_le_mul_of_nonneg_right h3 hY0]
  have hY : Y ≤ g := by
    calc Y ≤ sqrt (g ^ 2) := by rw [hYd, C.Dt_sq]; exact Real.sqrt_le_sqrt (C.Y_bound a)
      _ = g := Real.sqrt_sq (norm_nonneg _)
  have hE := C.energy_id hlip a ρ hweak
  have hgr0 : 0 ≤ gr := norm_nonneg _
  have k1 : Z ^ 2 ≤ (2 * L * C.N * g) * Z + L * gr * g := by
    have a1 : 0 ≤ 2 * L * C.N * Z * (g - Y) := by
      have : 0 ≤ g - Y := by linarith
      positivity
    have a2 : 0 ≤ L * gr * (g - Y) := by
      have : 0 ≤ g - Y := by linarith
      positivity
    have : L * ∫ x, inner ℝ (C.DAe A a x) (C.Vv a x) ≤ L * (gr * Y) := by
      rw [hE]; exact mul_le_mul_of_nonneg_left hrho hL.le
    nlinarith
  rw [← hZ2]
  nlinarith [sq_nonneg (Z - 2 * L * C.N * g)]

end Cut

end Box

end SOB1
