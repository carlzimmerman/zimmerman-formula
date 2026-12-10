import SOB1.Nirenberg

/-!
# SOB1.NirBound — A2 stage R2-T1: Nirenberg's bound

For a flux A with (Lip) Lambda and (Mon_S) lambda > 0, a weak solution a (with rho) whose gradient lies in S a.e. on W,
and the cut-off data C:

  int eta^2 |D_h Grad a|^2 <= ((2 Lambda N ||Grad a|| + ||rho||)/lambda)^2 + 4 N ||rho|| ||Grad a|| / lambda.

Route: test the weak equation with b2 = D_{-h}(eta^2 D_h u) (in V by R2-T0); move D_{-h} onto the flux by translation;
monotonicity on supp eta; Cauchy-Schwarz; the difference-quotient bound (DQ_C1) for u and for v = eta^2 D_h u.
-/

open MeasureTheory Real Set Filter Topology

namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n)

theorem flux_cont {A : Vec n → Vec n} {Λ : ℝ} (hlip : FluxLip A Λ) : Continuous A := by
  have : LipschitzWith (Real.toNNReal Λ) A := LipschitzWith.of_dist_le_mul fun p q => by
    rw [dist_eq_norm, dist_eq_norm]
    exact (hlip p q).trans (mul_le_mul_of_nonneg_right (Real.le_coe_toNNReal Λ) (norm_nonneg _))
  exact this.continuous

theorem Lam_nonneg {A : Vec n → Vec n} {Λ : ℝ} (hlip : FluxLip A Λ) : 0 ≤ Λ := by
  have h := hlip (EuclideanSpace.single 0 1) 0
  have hn : ‖(EuclideanSpace.single 0 1 : Vec n) - 0‖ = 1 := by simp
  rw [hn] at h; linarith [norm_nonneg (A (EuclideanSpace.single 0 1) - A 0)]

/-- the zero-extended flux A(Grad a) -/
noncomputable def Ae (A : Vec n → Vec n) (a : V n) (x : Pt n) : Vec n :=
  B.Q.indicator (fun y => A ((B.Grad a : Pt n → Vec n) y)) x

theorem Ae_memLp {A : Vec n → Vec n} {Λ : ℝ} (hlip : FluxLip A Λ) (a : V n) : MemLp (B.Ae A a) 2 volume := by
  refine (memLp_indicator_iff_restrict B.Q_meas).2 (show MemLp _ 2 B.μ from ?_)
  have hg : MemLp (fun y => ‖A 0‖ + Λ * ‖(B.Grad a : Pt n → Vec n) y‖) 2 B.μ :=
    (memLp_const (‖A 0‖ : ℝ)).add ((Lp.memLp (B.Grad a)).norm.const_mul Λ)
  have hm : AEStronglyMeasurable (fun y => A ((B.Grad a : Pt n → Vec n) y)) B.μ :=
    (flux_cont hlip).comp_aestronglyMeasurable (Lp.aestronglyMeasurable _)
  refine hg.of_le hm (Eventually.of_forall fun y => ?_)
  have h1 := hlip ((B.Grad a : Pt n → Vec n) y) 0
  have h2 := norm_sub_norm_le (A ((B.Grad a : Pt n → Vec n) y)) (A 0)
  have hΛ := Lam_nonneg hlip
  have hp : 0 ≤ ‖A 0‖ + Λ * ‖(B.Grad a : Pt n → Vec n) y‖ := by positivity
  show ‖A ((B.Grad a : Pt n → Vec n) y)‖ ≤ ‖‖A 0‖ + Λ * ‖(B.Grad a : Pt n → Vec n) y‖‖
  rw [Real.norm_eq_abs, abs_of_nonneg hp]
  simp only [sub_zero] at h1
  linarith

theorem int_inner {f g : Pt n → Vec n} (hf : MemLp f 2 volume) (hg : MemLp g 2 volume) :
    Integrable (fun x => inner ℝ (f x) (g x)) :=
  ((hf.norm).integrable_mul hg.norm).mono (hf.1.inner hg.1) (Eventually.of_forall fun x => by
    have hp : 0 ≤ ‖f x‖ * ‖g x‖ := by positivity
    show ‖inner ℝ (f x) (g x)‖ ≤ ‖‖f x‖ * ‖g x‖‖
    rw [Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg hp]
    exact abs_real_inner_le_norm _ _)

theorem ae_Q : ∀ᵐ x ∂B.μ, x ∈ B.Q := ae_restrict_mem B.Q_meas

namespace Cut

variable {B} (C : Cut B)

/-- D_h of the zero-extended flux -/
noncomputable def DAe (A : Vec n → Vec n) (a : V n) (x : Pt n) : Vec n :=
  C.h⁻¹ • (B.Ae A a (x + C.e) - B.Ae A a x)

theorem DAe_memLp {A : Vec n → Vec n} {Λ : ℝ} (hlip : FluxLip A Λ) (a : V n) : MemLp (C.DAe A a) 2 volume :=
  ((memLp_shift (B.Ae_memLp hlip a) C.e).sub (B.Ae_memLp hlip a)).const_smul C.h⁻¹

/-- L1: the energy identity from the weak equation tested with b2 = D_{-h} v -/
theorem energy_id {A : Vec n → Vec n} {Λ : ℝ} (hlip : FluxLip A Λ) (a : V n) (ρ : B.L2Q)
    (hweak : ∀ b : V n, ∫ x, inner ℝ (A ((B.Grad a : Pt n → Vec n) x)) ((B.Grad b : Pt n → Vec n) x) ∂B.μ
      + inner ℝ ρ (B.U b) = 0) :
    ∫ x, inner ℝ (C.DAe A a x) (C.Vv a x) = ∫ x, B.ze ρ x * C.w a x := by
  obtain ⟨b2, hU, hG⟩ := C.w_mem a
  have h := hweak b2
  have e1 : ∫ x, inner ℝ (A ((B.Grad a : Pt n → Vec n) x)) ((B.Grad b2 : Pt n → Vec n) x) ∂B.μ
      = ∫ x, inner ℝ (B.Ae A a x) (C.Ww a x) := by
    rw [← B.integral_mu_eq (f := fun x => inner ℝ (B.Ae A a x) (C.Ww a x)) (fun x hx => by
      simp [Ae, indicator_of_notMem hx])]
    refine integral_congr_ae ?_
    filter_upwards [hG, B.ae_Q] with x hx hq
    simp [Ae, indicator_of_mem hq, hx]
  have e2 : inner ℝ ρ (B.U b2) = ∫ x, B.ze ρ x * C.w a x := by
    rw [L2.inner_def, ← B.integral_mu_eq (f := fun x => B.ze ρ x * C.w a x) (fun x hx => by
      simp [ze, indicator_of_notMem hx])]
    refine integral_congr_ae ?_
    filter_upwards [hU, B.ae_Q] with x hx hq
    simp [ze, indicator_of_mem hq, hx, inner_real]; ring
  have hAe := B.Ae_memLp hlip a
  have hVv := C.Vv_memLp a
  have e3 : ∫ x, inner ℝ (B.Ae A a x) (C.Ww a x) = -∫ x, inner ℝ (C.DAe A a x) (C.Vv a x) := by
    have hs : ∫ x, inner ℝ (B.Ae A a x) (C.Vv a (x - C.e)) = ∫ x, inner ℝ (B.Ae A a (x + C.e)) (C.Vv a x) := by
      rw [← integral_add_right_eq_self (fun x => inner ℝ (B.Ae A a x) (C.Vv a (x - C.e))) C.e]
      simp only [add_sub_cancel_right]
    have hi1 : Integrable fun x => inner ℝ (B.Ae A a x) (C.Vv a (x - C.e)) :=
      int_inner hAe (hVv.comp_measurePreserving (measurePreserving_sub_right volume C.e))
    have hi2 : Integrable fun x => inner ℝ (B.Ae A a x) (C.Vv a x) := int_inner hAe hVv
    have hi3 : Integrable fun x => inner ℝ (B.Ae A a (x + C.e)) (C.Vv a x) := int_inner (memLp_shift hAe C.e) hVv
    have l1 : ∫ x, inner ℝ (B.Ae A a x) (C.Ww a x)
        = (-C.h)⁻¹ * ((∫ x, inner ℝ (B.Ae A a x) (C.Vv a (x - C.e))) - ∫ x, inner ℝ (B.Ae A a x) (C.Vv a x)) := by
      rw [← integral_sub hi1 hi2, ← integral_const_mul]
      refine integral_congr_ae (Eventually.of_forall fun x => ?_)
      simp [Ww, inner_smul_right, inner_sub_right]
    have l2 : ∫ x, inner ℝ (C.DAe A a x) (C.Vv a x)
        = C.h⁻¹ * ((∫ x, inner ℝ (B.Ae A a (x + C.e)) (C.Vv a x)) - ∫ x, inner ℝ (B.Ae A a x) (C.Vv a x)) := by
      rw [← integral_sub hi3 hi2, ← integral_const_mul]
      refine integral_congr_ae (Eventually.of_forall fun x => ?_)
      simp [DAe, inner_smul_left, inner_sub_left]
    rw [l1, l2, hs, inv_neg]
    ring
  rw [e1, e3, e2] at h
  linarith

/-! ## The bounds -/

theorem norm_sq_Y (y : B.Y) : ‖y‖ ^ 2 = ∫ x, ‖(y : Pt n → Vec n) x‖ ^ 2 ∂B.μ := by
  rw [← real_inner_self_eq_norm_sq, L2.inner_def]
  exact integral_congr_ae (Eventually.of_forall fun x => real_inner_self_eq_norm_sq _)

theorem N_nonneg : 0 ≤ C.N := (norm_nonneg _).trans (C.grad_le 0)

theorem T_meas : MeasurableSet (tsupport C.η) := (isClosed_tsupport _).measurableSet

theorem margin_t {y : Pt n} (hy : y ∈ tsupport C.η) {t : ℝ} (ht : t ∈ Icc (0:ℝ) 1) (c : ℝ) (hc : |c| ≤ |C.h|) :
    y + (t * c) • eu C.l ∈ B.Q := by
  refine C.W_sub (C.margin y hy _ ?_)
  rw [abs_mul, abs_of_nonneg ht.1]
  have := abs_nonneg C.h
  nlinarith [ht.2, abs_nonneg c]

/-- Y: the difference quotient of u on supp eta -/
theorem Y_bound (a : V n) : ∫ x in tsupport C.η, C.Du a x ^ 2 ≤ ‖B.Grad a‖ ^ 2 := by
  have h := B.dq_bound a C.l C.h C.T_meas fun x hx t ht => C.margin_t hx ht C.h le_rfl
  have hh : 0 < C.h ^ 2 := by have := C.h_ne; positivity
  have e : ∫ x in tsupport C.η, C.Du a x ^ 2
      = (∫ x in tsupport C.η, (B.ze (B.U a) (x + C.h • eu C.l) - B.ze (B.U a) x) ^ 2) / C.h ^ 2 := by
    rw [← integral_div]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    simp only [Du, e, div_pow]
  rw [e, div_le_iff₀ hh]
  linarith

theorem Kw_meas : MeasurableSet C.Kw := C.Kw_compact.isClosed.measurableSet

/-- Z: the L^2 norm of w = D_{-h} v is at most that of Grad v -/
theorem w_sq_bound (a : V n) : ∫ x, C.w a x ^ 2 ≤ ∫ x, ‖C.Vv a x‖ ^ 2 := by
  obtain ⟨b1, hU, hG⟩ := C.v_mem a
  have hseg : ∀ x ∈ C.Kw, ∀ t ∈ Icc (0:ℝ) 1, x + (t * (-C.h)) • eu C.l ∈ B.Q := by
    intro x hx t ht
    rcases hx with hx | ⟨y, hy, rfl⟩
    · exact C.margin_t hx ht (-C.h) (by rw [abs_neg])
    · have h1 : (1 - t) ∈ Icc (0:ℝ) 1 := ⟨by linarith [ht.2], by linarith [ht.1]⟩
      have := C.margin_t hy h1 C.h le_rfl
      convert this using 1
      simp only [e]
      rw [add_assoc, ← add_smul]
      congr 2; ring
  have hd := B.dq_bound b1 C.l (-C.h) C.Kw_meas hseg
  -- ze (U b1) = v a.e.
  have hz : B.ze (B.U b1) =ᵐ[volume] C.v a := by
    have h1 := B.indicator_ae hU
    refine h1.trans (Eventually.of_forall fun x => ?_)
    by_cases hq : x ∈ B.Q
    · simp [indicator_of_mem hq]
    · simp [indicator_of_notMem hq, C.v_zero fun h => hq (C.T_sub_Q h)]
  have hzs : (fun x => B.ze (B.U b1) (x + (-C.h) • eu C.l)) =ᵐ[volume] fun x => C.v a (x - C.e) := by
    have := (measurePreserving_add_right volume ((-C.h) • eu C.l)).quasiMeasurePreserving.ae_eq_comp hz
    refine this.trans (Eventually.of_forall fun x => ?_)
    simp [e, neg_smul, sub_eq_add_neg]
  have hh : 0 < C.h ^ 2 := by have := C.h_ne; positivity
  have e1 : ∫ x, C.w a x ^ 2 = ∫ x in C.Kw, C.w a x ^ 2 :=
    (setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => by simp [C.w_zero hx]).symm
  have e2 : ∫ x in C.Kw, C.w a x ^ 2
      = (∫ x in C.Kw, (B.ze (B.U b1) (x + (-C.h) • eu C.l) - B.ze (B.U b1) x) ^ 2) / C.h ^ 2 := by
    rw [← integral_div]
    refine integral_congr_ae ?_
    filter_upwards [ae_restrict_of_ae hz, ae_restrict_of_ae hzs] with x h1 h2
    rw [h1, h2]; simp only [w, div_pow, neg_sq]
  have e3 : ‖B.Grad b1‖ ^ 2 = ∫ x, ‖C.Vv a x‖ ^ 2 := by
    rw [norm_sq_Y, ← B.integral_mu_eq (f := fun x => ‖C.Vv a x‖ ^ 2) fun x hx => by
      simp [C.Vv_zero fun h => hx (C.T_sub_Q h)]]
    exact integral_congr_ae (hG.mono fun x hx => by simp only [hx])
  rw [e1, e2, div_le_iff₀ hh, ← e3]
  have : (-C.h) ^ 2 = C.h ^ 2 := neg_sq _
  rw [this] at hd
  linarith

/-- Du restricted to supp eta -/
noncomputable def Dt (a : V n) : Pt n → ℝ := (tsupport C.η).indicator (C.Du a)

/-- eta |D_h Grad a| -/
noncomputable def fX (a : V n) (x : Pt n) : ℝ := C.η x * ‖C.DG a x‖

theorem Dt_memLp (a : V n) : MemLp (fun x => |C.Dt a x|) 2 volume :=
  ((C.Du_memLp a).indicator C.T_meas).abs

theorem fX_memLp (a : V n) : MemLp (C.fX a) 2 volume := by
  have := memLp_mul_bdd (c := C.η) (C.DG_memLp a).norm C.smooth.continuous 1 C.η_abs_le
  simp only [smul_eq_mul] at this
  exact this

theorem fX_nonneg (a : V n) (x : Pt n) : 0 ≤ C.fX a x := mul_nonneg (C.nonneg x) (norm_nonneg _)

theorem Dt_sq (a : V n) : ∫ x, |C.Dt a x| ^ 2 = ∫ x in tsupport C.η, C.Du a x ^ 2 := by
  rw [← integral_indicator C.T_meas]
  refine integral_congr_ae (Eventually.of_forall fun x => ?_)
  by_cases hx : x ∈ tsupport C.η <;> simp [Dt, hx]

/-- pointwise bound on |Grad v| -/
theorem Vv_norm_le (a : V n) (x : Pt n) : ‖C.Vv a x‖ ≤ C.fX a x + 2 * C.N * |C.Dt a x| := by
  by_cases hx : x ∈ tsupport C.η
  · rw [Vv_eq]
    refine (norm_add_le _ _).trans ?_
    rw [norm_smul, norm_smul, Real.norm_eq_abs, Real.norm_eq_abs, Dt, indicator_of_mem hx, fX]
    have h0 := C.nonneg x; have h1 := C.le_one x
    have hg := C.grad_le x
    have a1 : |C.η x ^ 2| * ‖C.DG a x‖ ≤ C.η x * ‖C.DG a x‖ := by
      rw [abs_of_nonneg (by positivity)]
      exact mul_le_mul_of_nonneg_right (by nlinarith) (norm_nonneg _)
    have a2 : |2 * C.η x * C.Du a x| * ‖gradVec C.η x‖ ≤ 2 * C.N * |C.Du a x| := by
      rw [abs_mul, abs_mul, abs_two, abs_of_nonneg h0]
      have := abs_nonneg (C.Du a x)
      have hN := C.N_nonneg
      calc 2 * C.η x * |C.Du a x| * ‖gradVec C.η x‖ ≤ 2 * 1 * |C.Du a x| * C.N := by gcongr
        _ = 2 * C.N * |C.Du a x| := by ring
    linarith
  · rw [C.Vv_zero hx, norm_zero]
    have := C.fX_nonneg a x
    have := C.N_nonneg
    positivity

/-- Minkowski for the two pieces -/
theorem Vv_sq_le (a : V n) :
    ∫ x, ‖C.Vv a x‖ ^ 2 ≤ (sqrt (∫ x, C.fX a x ^ 2) + 2 * C.N * sqrt (∫ x, |C.Dt a x| ^ 2)) ^ 2 := by
  have hf := C.fX_memLp a
  have hg := C.Dt_memLp a
  have hN := C.N_nonneg
  have hfg : Integrable fun x => C.fX a x * |C.Dt a x| := int_mul hf hg
  have hf2 := hf.integrable_sq
  have hg2 := hg.integrable_sq
  have hV2 : Integrable fun x => ‖C.Vv a x‖ ^ 2 := (C.Vv_memLp a).norm.integrable_sq
  have h1 : ∫ x, ‖C.Vv a x‖ ^ 2
      ≤ ∫ x, (C.fX a x ^ 2 + 2 * (2 * C.N) * (C.fX a x * |C.Dt a x|) + (2 * C.N) ^ 2 * |C.Dt a x| ^ 2) := by
    refine integral_mono hV2 ((hf2.add (hfg.const_mul _)).add (hg2.const_mul _)) fun x => ?_
    have hle := C.Vv_norm_le a x
    have e : C.fX a x ^ 2 + 2 * (2 * C.N) * (C.fX a x * |C.Dt a x|) + (2 * C.N) ^ 2 * |C.Dt a x| ^ 2
      = (C.fX a x + 2 * C.N * |C.Dt a x|) ^ 2 := by ring
    simp only
    rw [e]
    exact pow_le_pow_left₀ (norm_nonneg _) hle 2
  have e2 : ∫ x, (C.fX a x ^ 2 + 2 * (2 * C.N) * (C.fX a x * |C.Dt a x|) + (2 * C.N) ^ 2 * |C.Dt a x| ^ 2)
      = (∫ x, C.fX a x ^ 2) + 2 * (2 * C.N) * (∫ x, C.fX a x * |C.Dt a x|) + (2 * C.N) ^ 2 * ∫ x, |C.Dt a x| ^ 2 := by
    have i1 : Integrable fun x => C.fX a x ^ 2 + 2 * (2 * C.N) * (C.fX a x * |C.Dt a x|) := by
      exact hf2.add (hfg.const_mul _)
    have i2 : Integrable fun x => (2 * C.N) ^ 2 * |C.Dt a x| ^ 2 := by exact hg2.const_mul _
    have i3 : Integrable fun x => 2 * (2 * C.N) * (C.fX a x * |C.Dt a x|) := by exact hfg.const_mul _
    rw [integral_add i1 i2, integral_add hf2 i3, integral_const_mul, integral_const_mul]
  rw [e2] at h1
  have hcs := cs_sqrt (C.fX_nonneg a) (fun x => abs_nonneg _) hf hg
  have i1 : 0 ≤ ∫ x, C.fX a x ^ 2 := integral_nonneg fun x => sq_nonneg _
  have i2 : 0 ≤ ∫ x, |C.Dt a x| ^ 2 := integral_nonneg fun x => sq_nonneg _
  have s1 := Real.sq_sqrt i1
  have s2 := Real.sq_sqrt i2
  have : 0 ≤ 2 * (2 * C.N) := by positivity
  nlinarith [mul_le_mul_of_nonneg_left hcs this]

/-- the a.e. data: both ends of a step from supp eta carry the gradient in S -/
theorem ae_S {S : Set (Vec n)} (a : V n) (hS : ∀ᵐ x ∂B.μ, x ∈ C.W → (B.Grad a : Pt n → Vec n) x ∈ S) :
    ∀ᵐ x ∂volume, (x ∈ C.W → B.zeV (B.Grad a) x ∈ S) ∧ (x + C.e ∈ C.W → B.zeV (B.Grad a) (x + C.e) ∈ S) := by
  have h1 : ∀ᵐ x ∂volume, x ∈ C.W → B.zeV (B.Grad a) x ∈ S := by
    have := (ae_restrict_iff' B.Q_meas).1 hS
    filter_upwards [this] with x hx hW
    have hq := C.W_sub hW
    simpa [zeV, indicator_of_mem hq] using hx hq hW
  have h2 := (measurePreserving_add_right volume C.e).quasiMeasurePreserving.ae h1
  filter_upwards [h1, h2] with x hx1 hx2
  exact ⟨hx1, hx2⟩

/-- the pointwise lower bound -/
theorem lower_pt {A : Vec n → Vec n} {Λ lam : ℝ} {S : Set (Vec n)} (hlip : FluxLip A Λ) (hmon : FluxMon A S lam)
    (a : V n) (x : Pt n) (hx1 : x ∈ C.W → B.zeV (B.Grad a) x ∈ S)
    (hx2 : x + C.e ∈ C.W → B.zeV (B.Grad a) (x + C.e) ∈ S) :
    lam * C.fX a x ^ 2 - 2 * Λ * C.N * (C.fX a x * |C.Dt a x|) ≤ inner ℝ (C.DAe A a x) (C.Vv a x) := by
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
    have hm := hmon p (hx2 hW1) q (hx1 hW0)
    have hl := hlip p q
    rw [Vv_eq, inner_add_right, inner_smul_right, inner_smul_right, hD, hG, inner_smul_left, inner_smul_right]
    simp only [fX, Dt, indicator_of_mem hx, hG, norm_smul, Real.norm_eq_abs, conj_trivial]
    have h0 := C.nonneg x
    have hN := C.N_nonneg
    have hgr := C.grad_le x
    have hΛ := Lam_nonneg hlip
    -- the cross term
    have hc : -(2 * Λ * C.N * (C.η x * (|C.h⁻¹| * ‖p - q‖) * |C.Du a x|))
        ≤ 2 * C.η x * C.Du a x * inner ℝ (C.h⁻¹ • (A p - A q)) (gradVec C.η x) := by
      have hi := abs_real_inner_le_norm (C.h⁻¹ • (A p - A q)) (gradVec C.η x)
      rw [norm_smul, Real.norm_eq_abs] at hi
      have hb : |2 * C.η x * C.Du a x * inner ℝ (C.h⁻¹ • (A p - A q)) (gradVec C.η x)|
          ≤ 2 * Λ * C.N * (C.η x * (|C.h⁻¹| * ‖p - q‖) * |C.Du a x|) := by
        rw [abs_mul, abs_mul, abs_mul, abs_two, abs_of_nonneg h0]
        have hh := abs_nonneg C.h⁻¹
        have hd := abs_nonneg (C.Du a x)
        calc 2 * C.η x * |C.Du a x| * |inner ℝ (C.h⁻¹ • (A p - A q)) (gradVec C.η x)|
            ≤ 2 * C.η x * |C.Du a x| * (|C.h⁻¹| * (Λ * ‖p - q‖) * C.N) := by
              gcongr
              exact hi.trans (by gcongr)
          _ = 2 * Λ * C.N * (C.η x * (|C.h⁻¹| * ‖p - q‖) * |C.Du a x|) := by ring
      exact neg_le_of_abs_le hb
    -- the monotone term
    have hmt : lam * (C.η x * (|C.h⁻¹| * ‖p - q‖)) ^ 2
        ≤ C.η x ^ 2 * (C.h⁻¹ * (C.h⁻¹ * inner ℝ (A p - A q) (p - q))) := by
      have : (C.η x * (|C.h⁻¹| * ‖p - q‖)) ^ 2 = C.η x ^ 2 * (C.h⁻¹ * C.h⁻¹) * ‖p - q‖ ^ 2 := by
        rw [mul_pow, mul_pow, sq_abs]; ring
      rw [this]
      have hk : 0 ≤ C.η x ^ 2 * (C.h⁻¹ * C.h⁻¹) := mul_nonneg (sq_nonneg _) (mul_self_nonneg _)
      nlinarith [mul_le_mul_of_nonneg_left hm hk]
    have e1 : C.η x * (|C.h⁻¹| * ‖p - q‖) * |C.Du a x| = C.η x * (|C.h⁻¹| * ‖p - q‖) * |C.Du a x| := rfl
    linarith [hc, hmt]
  · have hd : C.Dt a x = 0 := by simp [Dt, indicator_of_notMem hx]
    simp [fX, C.η_eq_zero hx, C.Vv_zero hx, hd]

/-- R2-T1 (Nirenberg's bound) -/
theorem nirenberg_bound {A : Vec n → Vec n} {Λ lam : ℝ} {S : Set (Vec n)} (hlip : FluxLip A Λ)
    (hmon : FluxMon A S lam) (hlam : 0 < lam) (a : V n) (ρ : B.L2Q)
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
