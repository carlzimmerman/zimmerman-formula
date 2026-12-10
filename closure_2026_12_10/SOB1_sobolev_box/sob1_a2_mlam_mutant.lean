import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1

namespace Box

variable {n : ℕ} {B : Box n}

namespace Cut

variable (C : Cut B)

theorem nirenberg_bound_twin {A : Vec n → Vec n} {Λ lam : ℝ} {S : Set (Vec n)} (hlip : FluxLip A Λ)
    (hmon : FluxMon A S lam) (hlam : 0 ≤ lam) (a : V n) (ρ : B.L2Q)
    (hweak : ∀ b : V n, ∫ x, inner ℝ (A ((B.Grad a : Pt n → Vec n) x)) ((B.Grad b : Pt n → Vec n) x) ∂B.μ
      + inner ℝ ρ (B.U b) = 0)
    (hS : ∀ᵐ x ∂B.μ, x ∈ C.W → (B.Grad a : Pt n → Vec n) x ∈ S) :
    ∫ x, C.η x ^ 2 * ‖C.DG a x‖ ^ 2
      ≤ ((2 * Λ * C.N * ‖B.Grad a‖ + ‖ρ‖) / lam) ^ 2 + 4 * C.N * ‖ρ‖ * ‖B.Grad a‖ / lam := by
  have hf := C.fX_memLp a
  have hg := C.Dt_memLp a
  have hN := C.N_nonneg
  have hΛ := Lam_nonneg hlip
  have hfg : Integrable fun x => C.fX a x * |C.Dt a x| := int_mul hf hg
  have hf2 := hf.integrable_sq
  set X := sqrt (∫ x, C.fX a x ^ 2) with hXd
  set Y := sqrt (∫ x, |C.Dt a x| ^ 2) with hYd
  set Z := sqrt (∫ x, C.w a x ^ 2) with hZd
  set g := ‖B.Grad a‖
  have hX0 : 0 ≤ X := sqrt_nonneg _
  have hY0 : 0 ≤ Y := sqrt_nonneg _
  have hX2 : X ^ 2 = ∫ x, C.fX a x ^ 2 := Real.sq_sqrt (integral_nonneg fun x => sq_nonneg _)
  -- lower bound
  have hlow : lam * X ^ 2 - 2 * Λ * C.N * (X * Y) ≤ ∫ x, inner ℝ (C.DAe A a x) (C.Vv a x) := by
    have h1 : ∫ x, (lam * C.fX a x ^ 2 - 2 * Λ * C.N * (C.fX a x * |C.Dt a x|))
        ≤ ∫ x, inner ℝ (C.DAe A a x) (C.Vv a x) := by
      refine integral_mono_ae ((hf2.const_mul _).sub (hfg.const_mul _))
        (int_inner (C.DAe_memLp hlip a) (C.Vv_memLp a)) ?_
      filter_upwards [C.ae_S a hS] with x hx
      exact C.lower_pt hlip hmon a x hx.1 hx.2
    have i1 : Integrable fun x => lam * C.fX a x ^ 2 := by exact hf2.const_mul _
    have i2 : Integrable fun x => 2 * Λ * C.N * (C.fX a x * |C.Dt a x|) := by exact hfg.const_mul _
    rw [integral_sub i1 i2, integral_const_mul, integral_const_mul] at h1
    have hcs := cs_sqrt (C.fX_nonneg a) (fun x => abs_nonneg _) hf hg
    have hk : 0 ≤ 2 * Λ * C.N := by positivity
    rw [hX2]
    nlinarith [mul_le_mul_of_nonneg_left hcs hk]
  -- upper bound
  have hup : ∫ x, B.ze ρ x * C.w a x ≤ ‖ρ‖ * Z := by
    have hr := B.ze_memLp ρ
    have hw := C.w_memLp a
    have h1 : ∫ x, B.ze ρ x * C.w a x ≤ ∫ x, |B.ze ρ x| * |C.w a x| :=
      integral_mono (int_mul hr hw) (int_mul hr.abs hw.abs) fun x => by
        rw [← abs_mul]; exact le_abs_self _
    have h2 := cs_sqrt (fun x => abs_nonneg (B.ze ρ x)) (fun x => abs_nonneg (C.w a x)) hr.abs hw.abs
    simp only [sq_abs, B.integral_ze_sq, Real.sqrt_sq (norm_nonneg _)] at h2
    linarith
  -- Z <= X + 2 N Y
  have hZ : Z ≤ X + 2 * C.N * Y := by
    have h1 := C.w_sq_bound a
    have h2 := C.Vv_sq_le a
    calc Z ≤ sqrt ((X + 2 * C.N * Y) ^ 2) := Real.sqrt_le_sqrt (h1.trans h2)
      _ = X + 2 * C.N * Y := Real.sqrt_sq (by positivity)
  -- Y <= ||Grad a||
  have hY : Y ≤ g := by
    calc Y ≤ sqrt (g ^ 2) := by rw [hYd, C.Dt_sq]; exact Real.sqrt_le_sqrt (C.Y_bound a)
      _ = g := Real.sqrt_sq (norm_nonneg _)
  have hE := C.energy_id hlip a ρ hweak
  have hr0 := norm_nonneg ρ
  have k1 : lam * X ^ 2 ≤ (2 * Λ * C.N * g + ‖ρ‖) * X + 2 * C.N * ‖ρ‖ * g := by
    have a1 : 0 ≤ 2 * Λ * C.N * X * (g - Y) := by
      have : 0 ≤ g - Y := by linarith
      positivity
    have a2 : 0 ≤ ‖ρ‖ * (X + 2 * C.N * Y - Z) := mul_nonneg hr0 (by linarith)
    have a3 : 0 ≤ 2 * C.N * ‖ρ‖ * (g - Y) := by
      have : 0 ≤ g - Y := by linarith
      positivity
    nlinarith
  have k2 : X ^ 2 ≤ ((2 * Λ * C.N * g + ‖ρ‖) * X + 2 * C.N * ‖ρ‖ * g) / lam := by
    rw [le_div_iff₀ hlam]; linarith
  have e1 : ∫ x, C.η x ^ 2 * ‖C.DG a x‖ ^ 2 = X ^ 2 := by
    rw [hX2]; exact integral_congr_ae (Eventually.of_forall fun x => by simp [fX, mul_pow])
  rw [e1]
  set P := (2 * Λ * C.N * g + ‖ρ‖) / lam
  have k3 : X ^ 2 ≤ P * X + 2 * C.N * ‖ρ‖ * g / lam := by
    calc X ^ 2 ≤ _ := k2
      _ = P * X + 2 * C.N * ‖ρ‖ * g / lam := by simp only [P]; ring
  have e2 : 4 * C.N * ‖ρ‖ * g / lam = 2 * (2 * C.N * ‖ρ‖ * g / lam) := by ring
  rw [e2]
  nlinarith [sq_nonneg (X - P)]

end Cut

end Box

end SOB1
