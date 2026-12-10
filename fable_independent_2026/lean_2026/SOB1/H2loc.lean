import SOB1.NirBound
import SOB1.Functional

/-!
# SOB1.H2loc — A2 stages R2-T2, R3-T2, R4-T1: weak second derivatives and the a.e. strong form

* `riesz_weak` (duality): if |int f d_l psi| <= c ||psi||_2 on a linear space of C^1 compactly supported tests, then f has
  a weak derivative d_l f = H in L^2 against those tests, with ||H||_2 <= c (Hahn-Banach + Riesz in L^2(R^d)).
* `dq_limit`: a bound on the difference quotients of f, tested against psi, passes to int f d_l psi (dominated
  convergence along h_k -> 0).
* `H2_loc` (R2-T2): under R2's hypotheses, every component of Grad a has every weak derivative in L^2 on {eta >= 1/2},
  with the R2-T1 constant; `flux_H1_loc` + `strong_EL_ae` (R4-T1): the flux A(Grad a) likewise, and its weak divergence
  equals rho a.e. on {eta > 1/2}.
* `formB_H2_loc_off_nulls` (R3-T2) and `formB_strong_EL_ae`: SOB1's box minimiser (g = 0) where |Grad a| >= delta a.e.
-/

open MeasureTheory Real Set Filter Topology
open scoped Pointwise

namespace SOB1

namespace Box

variable {n : ℕ}

/-! ## Duality -/

theorem tsupport_add_sub (f g : Pt n → ℝ) : tsupport (f + g) ⊆ tsupport f ∪ tsupport g :=
  closure_minimal ((Function.support_add f g).trans (union_subset_union (subset_tsupport f) (subset_tsupport g)))
    ((isClosed_tsupport f).union (isClosed_tsupport g))

/-- the tests carried by a closed set Kt -/
def TestSp (Kt : Set (Pt n)) : Submodule ℝ (Pt n → ℝ) where
  carrier := {ψ | ContDiff ℝ 1 ψ ∧ HasCompactSupport ψ ∧ tsupport ψ ⊆ Kt}
  zero_mem' := ⟨contDiff_const, HasCompactSupport.zero, by simp⟩
  add_mem' := fun {ψ φ} hψ hφ => ⟨hψ.1.add hφ.1, hψ.2.1.add hφ.2.1,
    (tsupport_add_sub ψ φ).trans (union_subset hψ.2.2 hφ.2.2)⟩
  smul_mem' := by
    intro c ψ hψ
    obtain ⟨h1, h2, h3⟩ := hψ
    refine ⟨h1.const_smul c, h2.smul_left, ?_⟩
    have : tsupport (c • ψ) ⊆ tsupport ψ := by
      refine closure_mono fun x hx => ?_
      simp only [Function.mem_support, Pi.smul_apply, smul_eq_mul] at hx ⊢
      intro h0; exact hx (by rw [h0, mul_zero])
    exact this.trans h3

theorem test_memLp {ψ : Pt n → ℝ} (h1 : ContDiff ℝ 1 ψ) (h2 : HasCompactSupport ψ) : MemLp ψ 2 volume :=
  h1.continuous.memLp_of_hasCompactSupport h2

theorem pdi_memLp {ψ : Pt n → ℝ} (h1 : ContDiff ℝ 1 ψ) (h2 : HasCompactSupport ψ) (l : Fin (n + 1)) :
    MemLp (ELV1.D3.pdi ψ l) 2 volume :=
  (pdi_continuous h1 l).memLp_of_hasCompactSupport (h2.mono' ((subset_tsupport _).trans (tsupport_pdi_subset _ l)))

theorem Lp_norm_eq (ψ : Pt n → ℝ) (hψ : MemLp ψ 2 volume) : ‖hψ.toLp ψ‖ = sqrt (∫ x, ψ x ^ 2) := by
  rw [← Real.sqrt_sq (norm_nonneg _), ← real_inner_self_eq_norm_sq, L2.inner_def]
  congr 1
  refine integral_congr_ae ?_
  filter_upwards [hψ.coeFn_toLp] with x hx
  rw [hx, inner_real, sq]

theorem Lp_inner_eq (H : Lp ℝ 2 (volume : Measure (Pt n))) (ψ : Pt n → ℝ) (hψ : MemLp ψ 2 volume) :
    inner ℝ H (hψ.toLp ψ) = ∫ x, (H : Pt n → ℝ) x * ψ x := by
  rw [L2.inner_def]
  refine integral_congr_ae ?_
  filter_upwards [hψ.coeFn_toLp] with x hx
  rw [hx, inner_real]

/-- duality: a bounded weak derivative is an L^2 function -/
theorem riesz_weak {f : Pt n → ℝ} (hf : MemLp f 2 volume) (Kt : Set (Pt n)) (l : Fin (n + 1)) {c : ℝ} (hc : 0 ≤ c)
    (hb : ∀ ψ ∈ TestSp Kt, |∫ x, f x * ELV1.D3.pdi ψ l x| ≤ c * sqrt (∫ x, ψ x ^ 2)) :
    ∃ H : Pt n → ℝ, MemLp H 2 volume ∧ (∀ ψ ∈ TestSp Kt, ∫ x, f x * ELV1.D3.pdi ψ l x = -∫ x, H x * ψ x) ∧
      ∫ x, H x ^ 2 ≤ c ^ 2 := by
  set P := TestSp Kt
  have hm : ∀ ψ : P, MemLp (ψ : Pt n → ℝ) 2 volume := fun ψ => test_memLp ψ.2.1 ψ.2.2.1
  let j : P →ₗ[ℝ] Lp ℝ 2 (volume : Measure (Pt n)) :=
    { toFun := fun ψ => (hm ψ).toLp ψ
      map_add' := fun ψ φ => by
        simp only [Submodule.coe_add]
        exact MemLp.toLp_add (hm ψ) (hm φ)
      map_smul' := fun c ψ => by
        simp only [Submodule.coe_smul, RingHom.id_apply]
        exact MemLp.toLp_const_smul c (hm ψ) }
  have hj : Function.Injective j := by
    intro ψ φ h
    have h1 : (ψ : Pt n → ℝ) =ᵐ[volume] φ := (MemLp.toLp_eq_toLp_iff (hm ψ) (hm φ)).1 h
    exact Subtype.ext ((ψ.2.1.continuous.ae_eq_iff_eq volume φ.2.1.continuous).1 h1)
  have hdiff : ∀ ψ : P, Differentiable ℝ (ψ : Pt n → ℝ) := fun ψ => ψ.2.1.differentiable (by norm_num)
  let φ : P →ₗ[ℝ] ℝ :=
    { toFun := fun ψ => ∫ x, f x * ELV1.D3.pdi ψ l x
      map_add' := fun ψ χ => by
        show ∫ x, f x * ELV1.D3.pdi (fun y => (ψ : Pt n → ℝ) y + (χ : Pt n → ℝ) y) l x = _
        have e : ∀ x, ELV1.D3.pdi (fun y => (ψ : Pt n → ℝ) y + (χ : Pt n → ℝ) y) l x
            = ELV1.D3.pdi ψ l x + ELV1.D3.pdi χ l x :=
          fun x => pdi_add (hdiff ψ) (hdiff χ) l x
        simp_rw [e, mul_add]
        exact integral_add (hf.integrable_mul (pdi_memLp ψ.2.1 ψ.2.2.1 l))
          (hf.integrable_mul (pdi_memLp χ.2.1 χ.2.2.1 l))
      map_smul' := fun c ψ => by
        show ∫ x, f x * ELV1.D3.pdi (fun y => c * (ψ : Pt n → ℝ) y) l x = c • _
        have e : ∀ x, ELV1.D3.pdi (fun y => c * (ψ : Pt n → ℝ) y) l x = c * ELV1.D3.pdi ψ l x :=
          fun x => pdi_const_mul (hdiff ψ x) c l
        simp_rw [e, smul_eq_mul]
        rw [← integral_const_mul]; congr 1; funext x; ring }
  let e := LinearEquiv.ofInjective j hj
  let F0 : LinearMap.range j →ₗ[ℝ] ℝ := φ ∘ₗ e.symm.toLinearMap
  have hF0 : ∀ g, ‖F0 g‖ ≤ c * ‖g‖ := by
    intro g
    obtain ⟨ψ, rfl⟩ : ∃ ψ, e ψ = g := e.surjective g
    have h1 : F0 (e ψ) = φ ψ := by simp [F0]
    have h2 : ‖(e ψ : LinearMap.range j)‖ = ‖j ψ‖ := by
      rw [Submodule.coe_norm, LinearEquiv.ofInjective_apply]
    rw [h1, h2, Real.norm_eq_abs]
    have hjn : ‖j ψ‖ = sqrt (∫ x, (ψ : Pt n → ℝ) x ^ 2) := Lp_norm_eq _ (hm ψ)
    rw [hjn]
    exact hb ψ ψ.2
  let Fc := F0.mkContinuous c hF0
  obtain ⟨G, hG, hGn⟩ := exists_extension_norm_eq (LinearMap.range j) Fc
  set Hv := (InnerProductSpace.toDual ℝ (Lp ℝ 2 (volume : Measure (Pt n)))).symm G
  refine ⟨fun x => -(Hv : Pt n → ℝ) x, (Lp.memLp Hv).neg, fun ψ hψ => ?_, ?_⟩
  · have h1 : ∫ x, f x * ELV1.D3.pdi ψ l x = G (j ⟨ψ, hψ⟩) := by
      have : (j ⟨ψ, hψ⟩ : Lp ℝ 2 volume) = (e ⟨ψ, hψ⟩ : LinearMap.range j) := by
        rw [LinearEquiv.ofInjective_apply]
      rw [this, hG]
      simp [Fc, F0, φ]
    rw [h1, ← InnerProductSpace.toDual_symm_apply]
    simp only [j, LinearMap.coe_mk, AddHom.coe_mk]
    rw [Lp_inner_eq]
    rw [← integral_neg]; simp only [neg_mul, neg_neg]; rfl
  · have h1 : ∫ x, (-(Hv : Pt n → ℝ) x) ^ 2 = ‖Hv‖ ^ 2 := by
      rw [← real_inner_self_eq_norm_sq, L2.inner_def]
      exact integral_congr_ae (Eventually.of_forall fun x => by simp [inner_real, sq])
    rw [h1]
    have h2 : ‖Hv‖ = ‖G‖ := LinearIsometryEquiv.norm_map _ _
    have h3 : ‖Fc‖ ≤ c := LinearMap.mkContinuous_norm_le _ hc _
    rw [h2, hGn]
    rw [sq, sq]; exact mul_le_mul h3 h3 (ContinuousLinearMap.opNorm_nonneg _) hc

/-! ## Difference quotients to derivatives -/

theorem norm_eu (l : Fin (n + 1)) : ‖(eu l : Pt n)‖ = 1 := by
  simp [eu, Pi.norm_single]

theorem dq_limit {f : Pt n → ℝ} (hf : MemLp f 2 volume) {ψ : Pt n → ℝ} (h1 : ContDiff ℝ 1 ψ)
    (h2 : HasCompactSupport ψ) (l : Fin (n + 1)) (hs : ℕ → ℝ) (hs0 : ∀ k, hs k ≠ 0) (hlim : Tendsto hs atTop (𝓝 0))
    {c' : ℝ} (hb : ∀ k, |∫ x, (f (x + hs k • eu l) - f x) / hs k * ψ x| ≤ c') :
    |∫ x, f x * ELV1.D3.pdi ψ l x| ≤ c' := by
  have hψL := test_memLp h1 h2
  set F : ℕ → Pt n → ℝ := fun k x => f x * ((ψ (x - hs k • eu l) - ψ x) / hs k)
  -- step 1: translation
  have s1 : ∀ k, ∫ x, (f (x + hs k • eu l) - f x) / hs k * ψ x = ∫ x, F k x := by
    intro k
    set c := hs k • eu l
    have hψs : MemLp (fun x => ψ (x - c)) 2 volume := by
      have := memLp_shift hψL (-c)
      simpa [sub_eq_add_neg] using this
    have i1 : Integrable fun x => f (x + c) * ψ x := int_mul (memLp_shift hf c) hψL
    have i2 : Integrable fun x => f x * ψ x := int_mul hf hψL
    have i3 : Integrable fun x => f x * ψ (x - c) := int_mul hf hψs
    have e1 : ∫ x, (f (x + c) - f x) / hs k * ψ x
        = (hs k)⁻¹ * ((∫ x, f (x + c) * ψ x) - ∫ x, f x * ψ x) := by
      rw [← integral_sub i1 i2, ← integral_const_mul]
      refine integral_congr_ae (Eventually.of_forall fun x => ?_)
      simp only; field_simp
    have e2 : ∫ x, F k x = (hs k)⁻¹ * ((∫ x, f x * ψ (x - c)) - ∫ x, f x * ψ x) := by
      rw [← integral_sub i3 i2, ← integral_const_mul]
      refine integral_congr_ae (Eventually.of_forall fun x => ?_)
      simp only [F, c]; field_simp
    rw [e1, e2, integral_shift_mul]
  -- step 2: dominated convergence
  obtain ⟨C, hC⟩ := ContDiff.lipschitzWith_of_hasCompactSupport h2 h1 (by norm_num)
  set K' := tsupport ψ + Metric.closedBall (0 : Pt n) 1
  have hK' : IsCompact K' := h2.isCompact.add (isCompact_closedBall 0 1)
  haveI : IsFiniteMeasure (volume.restrict K') := isFiniteMeasure_restrict.2 hK'.measure_lt_top.ne
  have hfK : IntegrableOn f K' := (hf.restrict K').integrable (by norm_num)
  set bound : Pt n → ℝ := fun x => (C : ℝ) * K'.indicator (fun x => |f x|) x
  have hbi : Integrable bound :=
    ((integrable_indicator_iff hK'.isClosed.measurableSet).2 hfK.abs).const_mul _
  have hev : ∀ᶠ k in atTop, |hs k| ≤ 1 := by
    have := hlim.eventually (Metric.closedBall_mem_nhds (0:ℝ) one_pos)
    filter_upwards [this] with k hk
    simpa [Metric.mem_closedBall, Real.dist_eq] using hk
  have hcont : ∀ k, Continuous fun x => (ψ (x - hs k • eu l) - ψ x) / hs k := fun k =>
    ((h1.continuous.comp (continuous_id.sub continuous_const)).sub h1.continuous).div_const _
  have hlimF : Tendsto (fun k => ∫ x, F k x) atTop (𝓝 (∫ x, f x * -ELV1.D3.pdi ψ l x)) := by
    refine tendsto_integral_filter_of_dominated_convergence bound
      (Eventually.of_forall fun k => hf.1.mul (hcont k).aestronglyMeasurable) ?_ hbi ?_
    · filter_upwards [hev] with k hk
      refine Eventually.of_forall fun x => ?_
      have hh := hs0 k
      by_cases hx : x ∈ K'
      · simp only [F, bound, indicator_of_mem hx, Real.norm_eq_abs, abs_mul, abs_div]
        have hl : |ψ (x - hs k • eu l) - ψ x| ≤ C * |hs k| := by
          have := hC.dist_le_mul (x - hs k • eu l) x
          rw [Real.dist_eq, dist_eq_norm, sub_sub_cancel_left, norm_neg, norm_smul, norm_eu,
            Real.norm_eq_abs, mul_one] at this
          exact this
        have hpos : 0 < |hs k| := abs_pos.2 hh
        rw [mul_comm (C : ℝ)]
        refine mul_le_mul_of_nonneg_left ?_ (abs_nonneg _)
        rw [div_le_iff₀ hpos]; exact hl
      · have hx1 : x ∉ tsupport ψ := fun h => hx (Set.mem_add.2 ⟨x, h, 0, by simp, by simp⟩)
        have hx2 : x - hs k • eu l ∉ tsupport ψ := fun h => hx (Set.mem_add.2 ⟨_, h, hs k • eu l,
          by rw [Metric.mem_closedBall, dist_zero_right, norm_smul, norm_eu, Real.norm_eq_abs, mul_one]; exact hk,
          by simp⟩)
        simp [F, bound, indicator_of_notMem hx, image_eq_zero_of_notMem_tsupport hx1,
          image_eq_zero_of_notMem_tsupport hx2]
    · refine Eventually.of_forall fun x => ?_
      have hd : HasDerivAt (fun t : ℝ => ψ (x + t • eu l)) (ELV1.D3.pdi ψ l x) 0 := by
        have := line_hasDeriv h1 x 1 l 0
        simpa using this
      have hsl := hasDerivAt_iff_tendsto_slope_zero.1 hd
      have htk : Tendsto (fun k => -hs k) atTop (𝓝[≠] 0) :=
        tendsto_nhdsWithin_iff.2 ⟨by simpa using hlim.neg, Eventually.of_forall fun k => by simpa using hs0 k⟩
      have := ((hsl.comp htk).neg).const_mul (f x)
      refine this.congr fun k => ?_
      have hh := hs0 k
      simp only [Function.comp, zero_add, zero_smul, add_zero, smul_eq_mul, F, neg_smul, ← sub_eq_add_neg,
        inv_neg]
      field_simp
      rw [zero_sub, neg_smul, ← sub_eq_add_neg]
  -- step 3
  have hL := (continuous_abs.tendsto _).comp hlimF
  have hle : |∫ x, f x * -ELV1.D3.pdi ψ l x| ≤ c' :=
    le_of_tendsto hL (Eventually.of_forall fun k => by simp only [Function.comp]; rw [← s1]; exact hb k)
  simpa [integral_neg] using hle

/-! ## The cut-off family h_k = h0/(k+2) -/

variable (B : Box n)

/-- a cut-off with a margin 2 h0 in every coordinate direction -/
structure CutFam (B : Box n) where
  η : Pt n → ℝ
  smooth : ContDiff ℝ 1 η
  nonneg : ∀ x, 0 ≤ η x
  le_one : ∀ x, η x ≤ 1
  cpt : HasCompactSupport η
  N : ℝ
  grad_le : ∀ x, ‖gradVec η x‖ ≤ N
  W : Set (Pt n)
  W_sub : W ⊆ B.Q
  h0 : ℝ
  h0_pos : 0 < h0
  margin : ∀ l, ∀ y ∈ tsupport η, ∀ s : ℝ, |s| ≤ 2 * h0 → y + s • eu l ∈ W

namespace CutFam

variable {B} (F : CutFam B)

noncomputable def hs (k : ℕ) : ℝ := F.h0 / ((k + 2 : ℕ) : ℝ)

theorem hs_pos (k : ℕ) : 0 < F.hs k := div_pos F.h0_pos (by positivity)

theorem hs_le (k : ℕ) : |F.hs k| ≤ F.h0 := by
  rw [abs_of_pos (F.hs_pos k), hs, div_le_iff₀ (by positivity)]
  have : (1:ℝ) ≤ ((k + 2 : ℕ) : ℝ) := by push_cast; linarith [(Nat.cast_nonneg k : (0:ℝ) ≤ k)]
  nlinarith [F.h0_pos]

theorem hs_lim : Tendsto F.hs atTop (𝓝 0) :=
  (tendsto_const_div_atTop_nhds_zero_nat F.h0).comp (tendsto_add_atTop_nat 2)

/-- the k-th cut-off of the family, in direction l -/
noncomputable def cut (l : Fin (n + 1)) (k : ℕ) : Cut B where
  η := F.η
  smooth := F.smooth
  nonneg := F.nonneg
  le_one := F.le_one
  cpt := F.cpt
  N := F.N
  grad_le := F.grad_le
  W := F.W
  W_sub := F.W_sub
  l := l
  h := F.hs k
  h_ne := (F.hs_pos k).ne'
  margin := fun y hy s hsl => F.margin l y hy s (hsl.trans (by linarith [F.hs_le k]))

theorem N_nonneg : 0 ≤ F.N := (norm_nonneg _).trans (F.grad_le 0)

theorem half_sub_T {x : Pt n} (hx : 1 / 2 ≤ F.η x) : x ∈ tsupport F.η :=
  subset_tsupport _ (by simp only [Function.mem_support]; intro h; rw [h] at hx; norm_num at hx)

theorem half_sub_Q {x : Pt n} (hx : 1 / 2 ≤ F.η x) : x ∈ B.Q := by
  have := F.margin 0 x (F.half_sub_T hx) 0 (by simp [F.h0_pos.le])
  simp at this
  exact F.W_sub this

end CutFam

namespace Cut

variable {B} (C : Cut B)

theorem abs_apply_le (v : Vec n) (i : Fin (n + 1)) : |v i| ≤ ‖v‖ := by
  simpa [Real.norm_eq_abs] using PiLp.norm_apply_le v i

/-- the tested difference-quotient bound on {eta >= 1/2} -/
theorem dq_test_bound (a : V n) {g : Pt n → ℝ} (hg : MemLp g 2 volume) {K0 : ℝ} (hK0 : 0 ≤ K0)
    (hpt : ∀ x, 1 / 2 ≤ C.η x → |g x| ≤ K0 * ‖C.DG a x‖) {ψ : Pt n → ℝ}
    (hψ : ψ ∈ TestSp {x | 1 / 2 ≤ C.η x}) :
    |∫ x, g x * ψ x| ≤ 2 * K0 * sqrt (∫ x, C.fX a x ^ 2) * sqrt (∫ x, ψ x ^ 2) := by
  have hψL := test_memLp hψ.1 hψ.2.1
  have h1 : |∫ x, g x * ψ x| ≤ ∫ x, |g x| * |ψ x| := by
    refine (abs_integral_le_integral_abs).trans (le_of_eq ?_)
    congr 1; funext x; rw [abs_mul]
  have h2 : ∫ x, |g x| * |ψ x| ≤ ∫ x, (2 * K0) * (C.fX a x * |ψ x|) := by
    refine integral_mono (int_mul hg.abs hψL.abs) ((int_mul (C.fX_memLp a) hψL.abs).const_mul _) fun x => ?_
    by_cases h0 : ψ x = 0
    · simp only [h0, abs_zero, mul_zero]; rfl
    · have hx : 1 / 2 ≤ C.η x := hψ.2.2 (subset_tsupport _ h0)
      have := hpt x hx
      have hn := norm_nonneg (C.DG a x)
      have ha := abs_nonneg (ψ x)
      have : |g x| ≤ 2 * K0 * C.fX a x := by
        simp only [fX]
        have hp : 0 ≤ K0 * ‖C.DG a x‖ * (2 * C.η x - 1) := mul_nonneg (mul_nonneg hK0 hn) (by linarith)
        nlinarith
      calc |g x| * |ψ x| ≤ (2 * K0 * C.fX a x) * |ψ x| := mul_le_mul_of_nonneg_right this ha
        _ = (2 * K0) * (C.fX a x * |ψ x|) := by ring
  rw [integral_const_mul] at h2
  have h3 := cs_sqrt (C.fX_nonneg a) (fun x => abs_nonneg (ψ x)) (C.fX_memLp a) hψL.abs
  simp only [sq_abs] at h3
  have hk : 0 ≤ 2 * K0 := by positivity
  nlinarith [mul_le_mul_of_nonneg_left h3 hk]

theorem fX_sq_le {A : Vec n → Vec n} {Λ lam : ℝ} {S : Set (Vec n)} (hlip : FluxLip A Λ)
    (hmon : FluxMon A S lam) (hlam : 0 < lam) (a : V n) (ρ : B.L2Q)
    (hweak : ∀ b : V n, ∫ x, inner ℝ (A ((B.Grad a : Pt n → Vec n) x)) ((B.Grad b : Pt n → Vec n) x) ∂B.μ
      + inner ℝ ρ (B.U b) = 0)
    (hS : ∀ᵐ x ∂B.μ, x ∈ C.W → (B.Grad a : Pt n → Vec n) x ∈ S) :
    ∫ x, C.fX a x ^ 2
      ≤ ((2 * Λ * C.N * ‖B.Grad a‖ + ‖ρ‖) / lam) ^ 2 + 4 * C.N * ‖ρ‖ * ‖B.Grad a‖ / lam := by
  have := C.nirenberg_bound hlip hmon hlam a ρ hweak hS
  have e : ∫ x, C.fX a x ^ 2 = ∫ x, C.η x ^ 2 * ‖C.DG a x‖ ^ 2 :=
    integral_congr_ae (Eventually.of_forall fun x => by simp [fX, mul_pow])
  rw [e]; exact this

theorem DAe_le {A : Vec n → Vec n} {Λ : ℝ} (hlip : FluxLip A Λ) (a : V n) {x : Pt n}
    (hx : x ∈ tsupport C.η) : ‖C.DAe A a x‖ ≤ Λ * ‖C.DG a x‖ := by
  have hW0 : x ∈ C.W := C.T_sub_W hx
  have hW1 : x + C.e ∈ C.W := by simpa [e] using C.margin x hx C.h (by linarith [abs_nonneg C.h])
  have hAp : B.Ae A a (x + C.e) = A (B.zeV (B.Grad a) (x + C.e)) := by
    simp [Ae, zeV, indicator_of_mem (C.W_sub hW1)]
  have hAq : B.Ae A a x = A (B.zeV (B.Grad a) x) := by
    simp [Ae, zeV, indicator_of_mem (C.W_sub hW0)]
  rw [DAe, DG, hAp, hAq, norm_smul, norm_smul]
  have := hlip (B.zeV (B.Grad a) (x + C.e)) (B.zeV (B.Grad a) x)
  have := norm_nonneg C.h⁻¹
  nlinarith

end Cut

/-! ## R2-T2 and the flux -/

theorem Mb_nonneg {Λ lam N g r : ℝ} (hΛ : 0 ≤ Λ) (hlam : 0 < lam) (hN : 0 ≤ N) (hg : 0 ≤ g) (hr : 0 ≤ r) :
    0 ≤ ((2 * Λ * N * g + r) / lam) ^ 2 + 4 * N * r * g / lam := by positivity

/-- R2-T2 (`H2_loc`): every component of Grad a has, in every direction, a weak derivative in L^2 on {eta >= 1/2},
with ||.||^2 <= 4 x (the R2-T1 constant) -/
theorem H2_loc (F : CutFam B) {A : Vec n → Vec n} {Λ lam : ℝ} {S : Set (Vec n)} (hlip : FluxLip A Λ)
    (hmon : FluxMon A S lam) (hlam : 0 < lam) (a : V n) (ρ : B.L2Q)
    (hweak : ∀ b : V n, ∫ x, inner ℝ (A ((B.Grad a : Pt n → Vec n) x)) ((B.Grad b : Pt n → Vec n) x) ∂B.μ
      + inner ℝ ρ (B.U b) = 0)
    (hS : ∀ᵐ x ∂B.μ, x ∈ F.W → (B.Grad a : Pt n → Vec n) x ∈ S) (i l : Fin (n + 1)) :
    ∃ H : Pt n → ℝ, MemLp H 2 volume ∧
      (∀ ψ ∈ TestSp {x | 1 / 2 ≤ F.η x},
        ∫ x, B.zeV (B.Grad a) x i * ELV1.D3.pdi ψ l x = -∫ x, H x * ψ x) ∧
      ∫ x, H x ^ 2 ≤ 4 * (((2 * Λ * F.N * ‖B.Grad a‖ + ‖ρ‖) / lam) ^ 2 + 4 * F.N * ‖ρ‖ * ‖B.Grad a‖ / lam) := by
  set Mb := ((2 * Λ * F.N * ‖B.Grad a‖ + ‖ρ‖) / lam) ^ 2 + 4 * F.N * ‖ρ‖ * ‖B.Grad a‖ / lam
  have hMb : 0 ≤ Mb := Mb_nonneg (Lam_nonneg hlip) hlam F.N_nonneg (norm_nonneg _) (norm_nonneg _)
  have hf : MemLp (fun x => B.zeV (B.Grad a) x i) 2 volume := B.zeVi_memLp _ i
  have hc : 0 ≤ 2 * sqrt Mb := by positivity
  obtain ⟨H, hH, hrel, hsq⟩ := riesz_weak hf {x | 1 / 2 ≤ F.η x} l hc fun ψ hψ => by
    refine dq_limit hf hψ.1 hψ.2.1 l F.hs (fun k => (F.hs_pos k).ne') F.hs_lim fun k => ?_
    set C := F.cut l k
    have e : (fun x => (B.zeV (B.Grad a) (x + F.hs k • eu l) i - B.zeV (B.Grad a) x i) / F.hs k * ψ x)
        = fun x => C.DGi a i x * ψ x := rfl
    rw [e]
    have hb := C.dq_test_bound a (C.DGi_memLp a i) zero_le_one
      (fun x _ => by rw [one_mul, ← Cut.DG_apply]; exact Cut.abs_apply_le _ _) hψ
    have hX := C.fX_sq_le hlip hmon hlam a ρ hweak hS
    have hs0 := sqrt_nonneg (∫ x, ψ x ^ 2)
    calc _ ≤ _ := hb
      _ ≤ 2 * 1 * sqrt Mb * sqrt (∫ x, ψ x ^ 2) := by gcongr; exact hX
      _ = _ := by ring
  refine ⟨H, hH, hrel, hsq.trans ?_⟩
  rw [mul_pow, Real.sq_sqrt hMb]; norm_num

theorem DAe_apply {A : Vec n → Vec n} (C : Cut B) (a : V n) (x : Pt n) (i : Fin (n + 1)) :
    C.DAe A a x i = (B.Ae A a (x + C.e) i - B.Ae A a x i) / C.h := by
  simp [Cut.DAe, div_eq_inv_mul]

/-- R4-T1 part 1 (`flux_H1_loc`): every component of the flux A(Grad a) has, in every direction, a weak derivative in
L^2 on {eta >= 1/2} -/
theorem flux_H1_loc (F : CutFam B) {A : Vec n → Vec n} {Λ lam : ℝ} {S : Set (Vec n)} (hlip : FluxLip A Λ)
    (hmon : FluxMon A S lam) (hlam : 0 < lam) (a : V n) (ρ : B.L2Q)
    (hweak : ∀ b : V n, ∫ x, inner ℝ (A ((B.Grad a : Pt n → Vec n) x)) ((B.Grad b : Pt n → Vec n) x) ∂B.μ
      + inner ℝ ρ (B.U b) = 0)
    (hS : ∀ᵐ x ∂B.μ, x ∈ F.W → (B.Grad a : Pt n → Vec n) x ∈ S) (i l : Fin (n + 1)) :
    ∃ H : Pt n → ℝ, MemLp H 2 volume ∧
      (∀ ψ ∈ TestSp {x | 1 / 2 ≤ F.η x}, ∫ x, B.Ae A a x i * ELV1.D3.pdi ψ l x = -∫ x, H x * ψ x) ∧
      ∫ x, H x ^ 2 ≤ 4 * Λ ^ 2 *
        (((2 * Λ * F.N * ‖B.Grad a‖ + ‖ρ‖) / lam) ^ 2 + 4 * F.N * ‖ρ‖ * ‖B.Grad a‖ / lam) := by
  set Mb := ((2 * Λ * F.N * ‖B.Grad a‖ + ‖ρ‖) / lam) ^ 2 + 4 * F.N * ‖ρ‖ * ‖B.Grad a‖ / lam
  have hΛ := Lam_nonneg hlip
  have hMb : 0 ≤ Mb := Mb_nonneg hΛ hlam F.N_nonneg (norm_nonneg _) (norm_nonneg _)
  have hf : MemLp (fun x => B.Ae A a x i) 2 volume :=
    (EuclideanSpace.proj i : Vec n →L[ℝ] ℝ).comp_memLp' (B.Ae_memLp hlip a)
  have hc : 0 ≤ 2 * Λ * sqrt Mb := by positivity
  obtain ⟨H, hH, hrel, hsq⟩ := riesz_weak hf {x | 1 / 2 ≤ F.η x} l hc fun ψ hψ => by
    refine dq_limit hf hψ.1 hψ.2.1 l F.hs (fun k => (F.hs_pos k).ne') F.hs_lim fun k => ?_
    set C := F.cut l k
    have e : (fun x => (B.Ae A a (x + F.hs k • eu l) i - B.Ae A a x i) / F.hs k * ψ x)
        = fun x => C.DAe A a x i * ψ x := by
      funext x; rw [DAe_apply]; rfl
    rw [e]
    have hDm : MemLp (fun x => C.DAe A a x i) 2 volume :=
      (EuclideanSpace.proj i : Vec n →L[ℝ] ℝ).comp_memLp' (C.DAe_memLp hlip a)
    have hb := C.dq_test_bound a hDm hΛ
      (fun x hx => (Cut.abs_apply_le _ _).trans (C.DAe_le hlip a (F.half_sub_T hx))) hψ
    have hX := C.fX_sq_le hlip hmon hlam a ρ hweak hS
    have hs0 := sqrt_nonneg (∫ x, ψ x ^ 2)
    calc _ ≤ _ := hb
      _ ≤ 2 * Λ * sqrt Mb * sqrt (∫ x, ψ x ^ 2) := by gcongr; exact hX
  refine ⟨H, hH, hrel, hsq.trans ?_⟩
  rw [mul_pow, mul_pow, Real.sq_sqrt hMb]; norm_num

/-- R4-T1 (`strong_EL_ae`): the flux's components have weak derivatives in L^2 on {eta >= 1/2}, and the weak divergence
sum_l d_l A_l(Grad a) equals rho a.e. on the open set {eta > 1/2} -/
theorem strong_EL_ae (F : CutFam B) {A : Vec n → Vec n} {Λ lam : ℝ} {S : Set (Vec n)} (hlip : FluxLip A Λ)
    (hmon : FluxMon A S lam) (hlam : 0 < lam) (a : V n) (ρ : B.L2Q)
    (hweak : ∀ b : V n, ∫ x, inner ℝ (A ((B.Grad a : Pt n → Vec n) x)) ((B.Grad b : Pt n → Vec n) x) ∂B.μ
      + inner ℝ ρ (B.U b) = 0)
    (hS : ∀ᵐ x ∂B.μ, x ∈ F.W → (B.Grad a : Pt n → Vec n) x ∈ S) :
    ∃ H : Fin (n + 1) → Pt n → ℝ, (∀ l, MemLp (H l) 2 volume ∧
      ∀ ψ ∈ TestSp {x | 1 / 2 ≤ F.η x}, ∫ x, B.Ae A a x l * ELV1.D3.pdi ψ l x = -∫ x, H l x * ψ x) ∧
      ∀ᵐ x ∂volume, 1 / 2 < F.η x → ∑ l, H l x = B.ze ρ x := by
  choose H hH hrel _ using fun l => B.flux_H1_loc F hlip hmon hlam a ρ hweak hS l l
  refine ⟨H, fun l => ⟨hH l, hrel l⟩, ?_⟩
  set U := {x | 1 / 2 < F.η x}
  have hU : IsOpen U := isOpen_lt continuous_const F.smooth.continuous
  have hsum : MemLp (fun x => ∑ l, H l x) 2 volume := memLp_finset_sum _ fun l _ => hH l
  have hd : MemLp (fun x => ∑ l, H l x - B.ze ρ x) 2 volume := hsum.sub (B.ze_memLp ρ)
  have hloc : LocallyIntegrableOn (fun x => ∑ l, H l x - B.ze ρ x) U volume :=
    (hd.locallyIntegrable (by norm_num)).locallyIntegrableOn U
  have key := hU.ae_eq_zero_of_integral_contDiff_smul_eq_zero hloc fun g hg hgc hgU => by
    have hg1 : ContDiff ℝ 1 g := hg.of_le (by exact_mod_cast le_top)
    have hgP : g ∈ TestSp {x | 1 / 2 ≤ F.η x} := ⟨hg1, hgc, hgU.trans fun x (hx : 1 / 2 < F.η x) => show 1 / 2 ≤ F.η x from le_of_lt hx⟩
    have hgQ : ELV1.D3.IsTestU B.Q g := ⟨hg1, hgc, hgU.trans fun x (hx : 1 / 2 < F.η x) => F.half_sub_Q (le_of_lt hx)⟩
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

/-! ## R3-T2: form B off its nulls -/

theorem muB_pos {x : ℝ} (hx : 0 < x) : 0 < DRV1.muB x := by unfold DRV1.muB; positivity

/-- the weak equation of SOB1's box minimiser (g = 0) in R2's form -/
theorem formB_weak {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) (ρ : B.L2Q) {a : V n}
    (hmin : ∀ b, B.Saq (formBCoef hG ha) 0 ρ a ≤ B.Saq (formBCoef hG ha) 0 ρ b) (z : V n) :
    ∫ x, inner ℝ ((formBCoef hG ha).Df ((B.Grad a : Pt n → Vec n) x)) ((B.Grad z : Pt n → Vec n) x) ∂B.μ
      + inner ℝ ρ (B.U z) = 0 := by
  have h := B.aqual_weak_EL (formBCoef hG ha) 0 ρ hmin z
  simpa only [add_zero] using h

/-- R3-T2 (`formB_H2_loc_off_nulls`): SOB1's box minimiser (g = 0, rho in L^2(Q)) has every second weak derivative
in L^2 on {eta >= 1/2} wherever |Grad a| >= delta a.e. on W, with the R2-T1 constant at lambda = mu(delta/a0)/(4 pi G),
Lambda = 2/(4 pi G) -/
theorem formB_H2_loc_off_nulls {G a0 δ : ℝ} (hG : 0 < G) (ha : 0 < a0) (hδ : 0 < δ) (F : CutFam B) (ρ : B.L2Q)
    {a : V n} (hmin : ∀ b, B.Saq (formBCoef hG ha) 0 ρ a ≤ B.Saq (formBCoef hG ha) 0 ρ b)
    (hS : ∀ᵐ x ∂B.μ, x ∈ F.W → δ ≤ ‖(B.Grad a : Pt n → Vec n) x‖) (i l : Fin (n + 1)) :
    ∃ H : Pt n → ℝ, MemLp H 2 volume ∧
      (∀ ψ ∈ TestSp {x | 1 / 2 ≤ F.η x},
        ∫ x, B.zeV (B.Grad a) x i * ELV1.D3.pdi ψ l x = -∫ x, H x * ψ x) ∧
      ∫ x, H x ^ 2 ≤ 4 * (((2 * (1 / (4 * π * G) * 2) * F.N * ‖B.Grad a‖ + ‖ρ‖)
        / (1 / (4 * π * G) * DRV1.muB (δ / a0))) ^ 2
        + 4 * F.N * ‖ρ‖ * ‖B.Grad a‖ / (1 / (4 * π * G) * DRV1.muB (δ / a0))) := by
  obtain ⟨hlip, hmon⟩ := formB_Df (E := Vec n) hG ha hδ
  have hlam : 0 < 1 / (4 * π * G) * DRV1.muB (δ / a0) := by
    have := muB_pos (div_pos hδ ha); have := Real.pi_pos; positivity
  exact B.H2_loc F hlip hmon hlam a ρ (B.formB_weak hG ha ρ hmin) hS i l

/-- R4-T1 for form B off nulls: div(mu(|grad u|/a0) grad u)/(4 pi G) = rho a.e. on {eta > 1/2}, the flux's
components in H^1 there -/
theorem formB_strong_EL_ae {G a0 δ : ℝ} (hG : 0 < G) (ha : 0 < a0) (hδ : 0 < δ) (F : CutFam B) (ρ : B.L2Q)
    {a : V n} (hmin : ∀ b, B.Saq (formBCoef hG ha) 0 ρ a ≤ B.Saq (formBCoef hG ha) 0 ρ b)
    (hS : ∀ᵐ x ∂B.μ, x ∈ F.W → δ ≤ ‖(B.Grad a : Pt n → Vec n) x‖) :
    ∃ H : Fin (n + 1) → Pt n → ℝ, (∀ l, MemLp (H l) 2 volume ∧
      ∀ ψ ∈ TestSp {x | 1 / 2 ≤ F.η x},
        ∫ x, B.Ae (formBCoef hG ha).Df a x l * ELV1.D3.pdi ψ l x = -∫ x, H l x * ψ x) ∧
      ∀ᵐ x ∂volume, 1 / 2 < F.η x → ∑ l, H l x = B.ze ρ x := by
  obtain ⟨hlip, hmon⟩ := formB_Df (E := Vec n) hG ha hδ
  have hlam : 0 < 1 / (4 * π * G) * DRV1.muB (δ / a0) := by
    have := muB_pos (div_pos hδ ha); have := Real.pi_pos; positivity
  exact B.strong_EL_ae F hlip hmon hlam a ρ (B.formB_weak hG ha ρ hmin) hS

end Box

end SOB1
