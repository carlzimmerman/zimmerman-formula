import SOB1.Coco

/-!
# SOB1.NirFlux — A3 N1-T3/T4: the flux is H^1_loc and div A = rho a.e., nulls included

For a co-coercive flux (L) and data rho = U r in H^1_0(Q):

  int eta^2 |D_h A(Grad a)|^2 <= (2 L N ||Grad a||)^2 + 2 L ||Grad r|| ||Grad a||   (`nirenberg_flux`)

with no set S and no lower bound on |Grad a|. The rho term is summed by parts onto rho and bounded by DQ_C1 on r.
-/

open MeasureTheory Real Set Filter Topology

namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n)

theorem coco_lip {A : Vec n → Vec n} {L : ℝ} (hL : 0 ≤ L) (h : FluxCoco A L) : FluxLip A L := by
  intro p q
  have h1 := h p q
  have h2 := real_inner_le_norm (A p - A q) (p - q)
  have h3 : ‖A p - A q‖ ^ 2 ≤ L * (‖A p - A q‖ * ‖p - q‖) := h1.trans (mul_le_mul_of_nonneg_left h2 hL)
  rcases eq_or_lt_of_le (norm_nonneg (A p - A q)) with h0 | h0
  · rw [← h0]; positivity
  · nlinarith

namespace Cut

variable {B} (C : Cut B)

/-- eta |D_h A(Grad a)| -/
noncomputable def fA (A : Vec n → Vec n) (a : V n) (x : Pt n) : ℝ := C.η x * ‖C.DAe A a x‖

theorem fA_memLp {A : Vec n → Vec n} {Λ : ℝ} (hlip : FluxLip A Λ) (a : V n) : MemLp (C.fA A a) 2 volume := by
  have := memLp_mul_bdd (c := C.η) (C.DAe_memLp hlip a).norm C.smooth.continuous 1 C.η_abs_le
  simp only [smul_eq_mul] at this
  exact this

theorem fA_nonneg (A : Vec n → Vec n) (a : V n) (x : Pt n) : 0 ≤ C.fA A a x :=
  mul_nonneg (C.nonneg x) (norm_nonneg _)

/-- the pointwise lower bound from co-coercivity -/
theorem lower_pt_coco {A : Vec n → Vec n} {L : ℝ} (hL : 0 ≤ L) (hco : FluxCoco A L) (a : V n) (x : Pt n) :
    C.fA A a x ^ 2 - 2 * L * C.N * (C.fA A a x * |C.Dt a x|) ≤ L * inner ℝ (C.DAe A a x) (C.Vv a x) := by
  by_cases hx : x ∈ tsupport C.η
  · have hW0 : x ∈ C.W := C.T_sub_W hx
    have hW1 : x + C.e ∈ C.W := by simpa [e] using C.margin x hx C.h (by linarith [abs_nonneg C.h])
    set p := B.zeV (B.Grad a) (x + C.e)
    set q := B.zeV (B.Grad a) x
    have hAp : B.Ae A a (x + C.e) = A p := by
      simp [Ae, p, zeV, indicator_of_mem (C.W_sub hW1)]
    have hAq : B.Ae A a x = A q := by
      simp [Ae, q, zeV, indicator_of_mem (C.W_sub hW0)]
    have hD : C.DAe A a x = C.h⁻¹ • (A p - A q) := by simp [DAe, hAp, hAq]
    have hG : C.DG a x = C.h⁻¹ • (p - q) := rfl
    have hm := hco p q
    rw [Vv_eq, inner_add_right, inner_smul_right, inner_smul_right, hD, hG, inner_smul_left, inner_smul_right]
    simp only [fA, Dt, indicator_of_mem hx, hD, norm_smul, Real.norm_eq_abs, conj_trivial]
    have h0 := C.nonneg x
    have hN := C.N_nonneg
    have hgr := C.grad_le x
    have hc : -(2 * L * C.N * (C.η x * (|C.h⁻¹| * ‖A p - A q‖) * |C.Du a x|))
        ≤ L * (2 * C.η x * C.Du a x * inner ℝ (C.h⁻¹ • (A p - A q)) (gradVec C.η x)) := by
      have hi := abs_real_inner_le_norm (C.h⁻¹ • (A p - A q)) (gradVec C.η x)
      rw [norm_smul, Real.norm_eq_abs] at hi
      have hb : |2 * C.η x * C.Du a x * inner ℝ (C.h⁻¹ • (A p - A q)) (gradVec C.η x)|
          ≤ 2 * C.N * (C.η x * (|C.h⁻¹| * ‖A p - A q‖) * |C.Du a x|) := by
        rw [abs_mul, abs_mul, abs_mul, abs_two, abs_of_nonneg h0]
        have hh := abs_nonneg C.h⁻¹
        have hd := abs_nonneg (C.Du a x)
        calc 2 * C.η x * |C.Du a x| * |inner ℝ (C.h⁻¹ • (A p - A q)) (gradVec C.η x)|
            ≤ 2 * C.η x * |C.Du a x| * (|C.h⁻¹| * ‖A p - A q‖ * C.N) := by
              gcongr
              exact hi.trans (mul_le_mul_of_nonneg_left hgr (by positivity))
          _ = 2 * C.N * (C.η x * (|C.h⁻¹| * ‖A p - A q‖) * |C.Du a x|) := by ring
      have := neg_le_of_abs_le hb
      nlinarith
    have hmt : (C.η x * (|C.h⁻¹| * ‖A p - A q‖)) ^ 2
        ≤ L * (C.η x ^ 2 * (C.h⁻¹ * (C.h⁻¹ * inner ℝ (A p - A q) (p - q)))) := by
      have : (C.η x * (|C.h⁻¹| * ‖A p - A q‖)) ^ 2 = C.η x ^ 2 * (C.h⁻¹ * C.h⁻¹) * ‖A p - A q‖ ^ 2 := by
        rw [mul_pow, mul_pow, sq_abs]; ring
      rw [this]
      have hk : 0 ≤ C.η x ^ 2 * (C.h⁻¹ * C.h⁻¹) := mul_nonneg (sq_nonneg _) (mul_self_nonneg _)
      nlinarith [mul_le_mul_of_nonneg_left hm hk]
    nlinarith [hc, hmt]
  · have hd : C.Dt a x = 0 := by simp [Dt, indicator_of_notMem hx]
    simp [fA, C.η_eq_zero hx, C.Vv_zero hx, hd]

/-- D_h of the zero-extended density -/
noncomputable def Drho (ρ : B.L2Q) (x : Pt n) : ℝ := (B.ze ρ (x + C.e) - B.ze ρ x) / C.h

/-- the rho term summed by parts -/
theorem rho_parts (a : V n) (ρ : B.L2Q) : ∫ x, B.ze ρ x * C.w a x = -∫ x, C.Drho ρ x * C.v a x := by
  have hr := B.ze_memLp ρ
  have hv := C.v_memLp a
  have i1 : Integrable fun x => B.ze ρ x * C.v a (x - C.e) :=
    int_mul hr (hv.comp_measurePreserving (measurePreserving_sub_right volume C.e))
  have i2 : Integrable fun x => B.ze ρ x * C.v a x := int_mul hr hv
  have i3 : Integrable fun x => B.ze ρ (x + C.e) * C.v a x := int_mul (memLp_shift hr C.e) hv
  have hs : ∫ x, B.ze ρ x * C.v a (x - C.e) = ∫ x, B.ze ρ (x + C.e) * C.v a x := by
    rw [← integral_add_right_eq_self (fun x => B.ze ρ x * C.v a (x - C.e)) C.e]
    simp only [add_sub_cancel_right]
  have l1 : ∫ x, B.ze ρ x * C.w a x
      = (-C.h)⁻¹ * ((∫ x, B.ze ρ x * C.v a (x - C.e)) - ∫ x, B.ze ρ x * C.v a x) := by
    rw [← integral_sub i1 i2, ← integral_const_mul]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    simp only [w, div_eq_inv_mul]; ring
  have l2 : ∫ x, C.Drho ρ x * C.v a x
      = C.h⁻¹ * ((∫ x, B.ze ρ (x + C.e) * C.v a x) - ∫ x, B.ze ρ x * C.v a x) := by
    rw [← integral_sub i3 i2, ← integral_const_mul]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    simp only [Drho, div_eq_inv_mul]; ring
  rw [l1, l2, hs, inv_neg]; ring

/-- the data bound: rho = U r gives int_supp eta (D_h rho)^2 <= ||Grad r||^2 -/
theorem Drho_bound (ρ : B.L2Q) (r : V n) (hr : (B.U r : Pt n → ℝ) =ᵐ[B.μ] ρ) :
    ∫ x in tsupport C.η, C.Drho ρ x ^ 2 ≤ ‖B.Grad r‖ ^ 2 := by
  have h := B.dq_bound r C.l C.h C.T_meas fun x hx t ht => C.margin_t hx ht C.h le_rfl
  have hz : B.ze (B.U r) =ᵐ[volume] B.ze ρ := B.indicator_ae hr
  have hzs : (fun x => B.ze (B.U r) (x + C.h • eu C.l)) =ᵐ[volume] fun x => B.ze ρ (x + C.e) :=
    (measurePreserving_add_right volume (C.h • eu C.l)).quasiMeasurePreserving.ae_eq_comp hz
  have hh : 0 < C.h ^ 2 := by have := C.h_ne; positivity
  have e : ∫ x in tsupport C.η, C.Drho ρ x ^ 2
      = (∫ x in tsupport C.η, (B.ze (B.U r) (x + C.h • eu C.l) - B.ze (B.U r) x) ^ 2) / C.h ^ 2 := by
    rw [← integral_div]
    refine integral_congr_ae ?_
    filter_upwards [ae_restrict_of_ae hz, ae_restrict_of_ae hzs] with x h1 h2
    rw [h1, h2]; simp only [Drho, div_pow]
  rw [e, div_le_iff₀ hh]
  linarith

theorem v_abs_le (a : V n) (x : Pt n) : |C.v a x| ≤ |C.Dt a x| := by
  by_cases hx : x ∈ tsupport C.η
  · simp only [v, Dt, indicator_of_mem hx, abs_mul, abs_pow]
    have h1 : |C.η x| ^ 2 ≤ 1 := pow_le_one₀ (abs_nonneg _) (C.η_abs_le x)
    exact mul_le_of_le_one_left (abs_nonneg _) h1
  · simp [C.v_zero hx, Dt, indicator_of_notMem hx]

/-- N1-T3 (`nirenberg_flux`) -/
theorem nirenberg_flux {A : Vec n → Vec n} {L : ℝ} (hL : 0 < L) (hco : FluxCoco A L) (a : V n) (ρ : B.L2Q)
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

/-- the tested bound, for a general weight phi = eta |D| -/
theorem dq_test_bound' {g φ : Pt n → ℝ} (hg : MemLp g 2 volume) (hφ : MemLp φ 2 volume) (hφ0 : ∀ x, 0 ≤ φ x)
    (hpt : ∀ x, 1 / 2 ≤ C.η x → |g x| ≤ 2 * φ x) {ψ : Pt n → ℝ}
    (hψ : ψ ∈ TestSp {x | 1 / 2 ≤ C.η x}) :
    |∫ x, g x * ψ x| ≤ 2 * sqrt (∫ x, φ x ^ 2) * sqrt (∫ x, ψ x ^ 2) := by
  have hψL := test_memLp hψ.1 hψ.2.1
  have h1 : |∫ x, g x * ψ x| ≤ ∫ x, |g x| * |ψ x| := by
    refine (abs_integral_le_integral_abs).trans (le_of_eq ?_)
    congr 1; funext x; rw [abs_mul]
  have h2 : ∫ x, |g x| * |ψ x| ≤ ∫ x, 2 * (φ x * |ψ x|) := by
    refine integral_mono (int_mul hg.abs hψL.abs) ((int_mul hφ hψL.abs).const_mul _) fun x => ?_
    by_cases h0 : ψ x = 0
    · simp only [h0, abs_zero, mul_zero]; rfl
    · have hx : 1 / 2 ≤ C.η x := hψ.2.2 (subset_tsupport _ h0)
      have := hpt x hx
      calc |g x| * |ψ x| ≤ (2 * φ x) * |ψ x| := mul_le_mul_of_nonneg_right this (abs_nonneg _)
        _ = 2 * (φ x * |ψ x|) := by ring
  rw [integral_const_mul] at h2
  have h3 := cs_sqrt hφ0 (fun x => abs_nonneg (ψ x)) hφ hψL.abs
  simp only [sq_abs] at h3
  nlinarith

end Cut

/-- N1-T4 part 1: the flux's components are H^1 on {eta >= 1/2}, nulls included -/
theorem flux_H1_loc_coco (F : CutFam B) {A : Vec n → Vec n} {L : ℝ} (hL : 0 < L) (hco : FluxCoco A L) (a : V n)
    (ρ : B.L2Q) (r : V n) (hr : (B.U r : Pt n → ℝ) =ᵐ[B.μ] ρ)
    (hweak : ∀ b : V n, ∫ x, inner ℝ (A ((B.Grad a : Pt n → Vec n) x)) ((B.Grad b : Pt n → Vec n) x) ∂B.μ
      + inner ℝ ρ (B.U b) = 0) (i l : Fin (n + 1)) :
    ∃ H : Pt n → ℝ, MemLp H 2 volume ∧
      (∀ ψ ∈ TestSp {x | 1 / 2 ≤ F.η x}, ∫ x, B.Ae A a x i * ELV1.D3.pdi ψ l x = -∫ x, H x * ψ x) ∧
      ∫ x, H x ^ 2 ≤ 4 * ((2 * L * F.N * ‖B.Grad a‖) ^ 2 + 2 * L * ‖B.Grad r‖ * ‖B.Grad a‖) := by
  set Mb := (2 * L * F.N * ‖B.Grad a‖) ^ 2 + 2 * L * ‖B.Grad r‖ * ‖B.Grad a‖
  have hlip := coco_lip hL.le hco
  have hMb : 0 ≤ Mb := by have := F.N_nonneg; positivity
  have hf : MemLp (fun x => B.Ae A a x i) 2 volume :=
    (EuclideanSpace.proj i : Vec n →L[ℝ] ℝ).comp_memLp' (B.Ae_memLp hlip a)
  have hc : 0 ≤ 2 * sqrt Mb := by positivity
  obtain ⟨H, hH, hrel, hsq⟩ := riesz_weak hf {x | 1 / 2 ≤ F.η x} l hc fun ψ hψ => by
    refine dq_limit hf hψ.1 hψ.2.1 l F.hs (fun k => (F.hs_pos k).ne') F.hs_lim fun k => ?_
    set C := F.cut l k
    have e : (fun x => (B.Ae A a (x + F.hs k • eu l) i - B.Ae A a x i) / F.hs k * ψ x)
        = fun x => C.DAe A a x i * ψ x := by
      funext x; rw [DAe_apply]; rfl
    rw [e]
    have hDm : MemLp (fun x => C.DAe A a x i) 2 volume :=
      (EuclideanSpace.proj i : Vec n →L[ℝ] ℝ).comp_memLp' (C.DAe_memLp hlip a)
    have hb := C.dq_test_bound' hDm (C.fA_memLp hlip a) (C.fA_nonneg A a) (fun x hx => by
      have h1 := Cut.abs_apply_le (C.DAe A a x) i
      have h2 : ‖C.DAe A a x‖ ≤ 2 * C.fA A a x := by
        simp only [Cut.fA]; nlinarith [norm_nonneg (C.DAe A a x)]
      linarith) hψ
    have hX := C.nirenberg_flux hL hco a ρ r hr hweak
    have hs0 := sqrt_nonneg (∫ x, ψ x ^ 2)
    calc _ ≤ _ := hb
      _ ≤ 2 * sqrt Mb * sqrt (∫ x, ψ x ^ 2) := by gcongr; exact hX
  refine ⟨H, hH, hrel, hsq.trans ?_⟩
  rw [mul_pow, Real.sq_sqrt hMb]; norm_num

/-- the divergence identity from the flux's weak derivatives (generic) -/
theorem div_ae (F : CutFam B) {A : Vec n → Vec n} {Λ : ℝ} (hlip : FluxLip A Λ) (a : V n) (ρ : B.L2Q)
    (hweak : ∀ b : V n, ∫ x, inner ℝ (A ((B.Grad a : Pt n → Vec n) x)) ((B.Grad b : Pt n → Vec n) x) ∂B.μ
      + inner ℝ ρ (B.U b) = 0)
    (H : Fin (n + 1) → Pt n → ℝ) (hH : ∀ l, MemLp (H l) 2 volume)
    (hrel : ∀ l, ∀ ψ ∈ TestSp {x | 1 / 2 ≤ F.η x}, ∫ x, B.Ae A a x l * ELV1.D3.pdi ψ l x = -∫ x, H l x * ψ x) :
    ∀ᵐ x ∂volume, 1 / 2 < F.η x → ∑ l, H l x = B.ze ρ x := by
  set U := {x | 1 / 2 < F.η x}
  have hU : IsOpen U := isOpen_lt continuous_const F.smooth.continuous
  have hsum : MemLp (fun x => ∑ l, H l x) 2 volume := memLp_finset_sum _ fun l _ => hH l
  have hd : MemLp (fun x => ∑ l, H l x - B.ze ρ x) 2 volume := hsum.sub (B.ze_memLp ρ)
  have hloc : LocallyIntegrableOn (fun x => ∑ l, H l x - B.ze ρ x) U volume :=
    (hd.locallyIntegrable (by norm_num)).locallyIntegrableOn U
  have key := hU.ae_eq_zero_of_integral_contDiff_smul_eq_zero hloc fun g hg hgc hgU => by
    have hg1 : ContDiff ℝ 1 g := hg.of_le (by exact_mod_cast le_top)
    have hgP : g ∈ TestSp {x | 1 / 2 ≤ F.η x} :=
      ⟨hg1, hgc, hgU.trans fun x (hx : 1 / 2 < F.η x) => show 1 / 2 ≤ F.η x from le_of_lt hx⟩
    have hgQ : ELV1.D3.IsTestU B.Q g :=
      ⟨hg1, hgc, hgU.trans fun x (hx : 1 / 2 < F.η x) => F.half_sub_Q (le_of_lt hx)⟩
    obtain ⟨b, hUb, hGb⟩ := B.test_mem_H10 g hgQ
    have hw := hweak b
    have hgL := test_memLp hg1 hgc
    have e1 : ∫ x, inner ℝ (A ((B.Grad a : Pt n → Vec n) x)) ((B.Grad b : Pt n → Vec n) x) ∂B.μ
        = ∑ l, ∫ x, B.Ae A a x l * ELV1.D3.pdi g l x := by
      have hAe := B.Ae_memLp hlip a
      have hi : ∀ l ∈ Finset.univ, Integrable fun x => B.Ae A a x l * ELV1.D3.pdi g l x := fun l _ =>
        int_mul ((EuclideanSpace.proj l : Vec n →L[ℝ] ℝ).comp_memLp' hAe) (pdi_memLp hg1 hgc l)
      rw [← integral_finset_sum _ hi]
      rw [← B.integral_mu_eq (f := fun x => ∑ l, B.Ae A a x l * ELV1.D3.pdi g l x) fun x hx => by
        simp [Ae, indicator_of_notMem hx]]
      refine integral_congr_ae ?_
      filter_upwards [hGb, B.ae_Q] with x hx hq
      rw [hx]
      simp [Ae, indicator_of_mem hq, PiLp.inner_apply, gradVec, inner_real, mul_comm]
    have e2 : inner ℝ ρ (B.U b) = ∫ x, B.ze ρ x * g x := by
      rw [L2.inner_def, ← B.integral_mu_eq (f := fun x => B.ze ρ x * g x) fun x hx => by
        simp [ze, indicator_of_notMem hx]]
      refine integral_congr_ae ?_
      filter_upwards [hUb, B.ae_Q] with x hx hq
      simp [ze, indicator_of_mem hq, hx, inner_real, mul_comm]
    rw [e1, e2] at hw
    have e3 : ∀ l, ∫ x, B.Ae A a x l * ELV1.D3.pdi g l x = -∫ x, H l x * g x := fun l => hrel l g hgP
    simp only [e3, Finset.sum_neg_distrib] at hw
    have hiH : ∀ l ∈ Finset.univ, Integrable fun x => g x * H l x := fun l _ => int_mul hgL (hH l)
    have hiρ : Integrable fun x => g x * B.ze ρ x := int_mul hgL (B.ze_memLp ρ)
    have e4 : ∫ x, g x • (∑ l, H l x - B.ze ρ x) = (∑ l, ∫ x, g x * H l x) - ∫ x, g x * B.ze ρ x := by
      rw [← integral_finset_sum _ hiH, ← integral_sub (integrable_finset_sum _ hiH) hiρ]
      refine integral_congr_ae (Eventually.of_forall fun x => ?_)
      simp only [smul_eq_mul, Finset.mul_sum, mul_sub]
    rw [e4]
    have e5 : ∀ l, ∫ x, g x * H l x = ∫ x, H l x * g x := fun l => by simp_rw [mul_comm]
    have e6 : ∫ x, g x * B.ze ρ x = ∫ x, B.ze ρ x * g x := by simp_rw [mul_comm]
    simp only [e5, e6]
    linarith
  filter_upwards [key] with x hx hxU
  exact sub_eq_zero.1 (hx hxU)

/-- N1-T4 (`strong_EL_ae_coco`): co-coercive flux, rho in H^1_0(Q): div A(Grad a) = rho a.e. on {eta > 1/2},
with no lower bound on |Grad a| -/
theorem strong_EL_ae_coco (F : CutFam B) {A : Vec n → Vec n} {L : ℝ} (hL : 0 < L) (hco : FluxCoco A L) (a : V n)
    (ρ : B.L2Q) (r : V n) (hr : (B.U r : Pt n → ℝ) =ᵐ[B.μ] ρ)
    (hweak : ∀ b : V n, ∫ x, inner ℝ (A ((B.Grad a : Pt n → Vec n) x)) ((B.Grad b : Pt n → Vec n) x) ∂B.μ
      + inner ℝ ρ (B.U b) = 0) :
    ∃ H : Fin (n + 1) → Pt n → ℝ, (∀ l, MemLp (H l) 2 volume ∧
      ∀ ψ ∈ TestSp {x | 1 / 2 ≤ F.η x}, ∫ x, B.Ae A a x l * ELV1.D3.pdi ψ l x = -∫ x, H l x * ψ x) ∧
      ∀ᵐ x ∂volume, 1 / 2 < F.η x → ∑ l, H l x = B.ze ρ x := by
  choose H hH hrel _ using fun l => B.flux_H1_loc_coco F hL hco a ρ r hr hweak l l
  exact ⟨H, fun l => ⟨hH l, hrel l⟩, B.div_ae F (coco_lip hL.le hco) a ρ hweak H hH hrel⟩

/-- N1-T4 for form B: div(mu(|grad u|/a0) grad u)/(4 pi G) = rho a.e. on {eta > 1/2} for SOB1's box minimiser with
rho = U r in H^1_0(Q); no lower bound on |grad u| (nulls included) -/
theorem formB_strong_EL_ae_data {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) (F : CutFam B) (ρ : B.L2Q) (r : V n)
    (hr : (B.U r : Pt n → ℝ) =ᵐ[B.μ] ρ)
    {a : V n} (hmin : ∀ b, B.Saq (formBCoef hG ha) 0 ρ a ≤ B.Saq (formBCoef hG ha) 0 ρ b) :
    ∃ H : Fin (n + 1) → Pt n → ℝ, (∀ l, MemLp (H l) 2 volume ∧
      ∀ ψ ∈ TestSp {x | 1 / 2 ≤ F.η x},
        ∫ x, B.Ae (formBCoef hG ha).Df a x l * ELV1.D3.pdi ψ l x = -∫ x, H l x * ψ x) ∧
      ∀ᵐ x ∂volume, 1 / 2 < F.η x → ∑ l, H l x = B.ze ρ x := by
  have hL : 0 < 1 / (4 * π * G) := by have := Real.pi_pos; positivity
  exact B.strong_EL_ae_coco F hL (formB_Df_coco (E := Vec n) hG ha) a ρ r hr (B.formB_weak hG ha ρ hmin)

end Box

end SOB1
