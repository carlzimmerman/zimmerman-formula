import SOB1.Space
import Mathlib.Topology.ContinuousMap.StoneWeierstrass
import Mathlib.Analysis.Distribution.AEEqOfIntegralContDiff

/-!
# SOB1.Complete — A1-T1: completeness of the raw trigonometric systems on the box

For a type sigma : Fin d -> Bool (true = sine, false = cosine in that coordinate), the raw modes are
`rawMode sigma k x = prod_j T (sigma j) (k_j * pi * x_j / L_j)`, k in N^d (all indices; k_j = 0 included, so the
constant is a cosine mode). `sigma_complete`: if f in L^2(Q) is orthogonal to every raw sigma-mode, f = 0.

Route (FROZEN_CRITERIA_A1, R1-R3): Stone-Weierstrass on the closed box for the subalgebra M of continuous
functions that multiply the span S_sigma of the modes into itself (M contains cos(pi x_i / L_i) by product-to-sum,
and these separate points); the weight w_sigma (sin on the sine coordinates, 1 elsewhere) lies in S_sigma, so
int f w_sigma a = 0 for every continuous a; then the smooth-test lemma gives f w_sigma = 0 a.e. on Q, and
w_sigma > 0 on Q.
-/

open MeasureTheory Real Set

namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n)

/-- the 1-D factor: sine if s, cosine otherwise -/
noncomputable def T (s : Bool) (t : ℝ) : ℝ := if s then sin t else cos t

theorem T_continuous (s : Bool) : Continuous (T s) := by
  unfold T; cases s <;> simp only [Bool.false_eq_true, ite_false, ite_true] <;> fun_prop

theorem T_abs_le (s : Bool) (t : ℝ) : |T s t| ≤ 1 := by
  unfold T; cases s <;> simp [abs_sin_le_one, abs_cos_le_one]

/-- product-to-sum against the generator: cos a * T(k a) = (T((k+1) a) + T((k-1) a)) / 2 -/
theorem cos_mul_T (s : Bool) (k : ℤ) (a : ℝ) :
    cos a * T s ((k : ℝ) * a) = (1 / 2) * T s (((k + 1 : ℤ) : ℝ) * a) + (1 / 2) * T s (((k - 1 : ℤ) : ℝ) * a) := by
  unfold T
  push_cast
  have e1 : ((k : ℝ) + 1) * a = k * a + a := by ring
  have e2 : ((k : ℝ) - 1) * a = k * a - a := by ring
  cases s <;> simp only [Bool.false_eq_true, ite_false, ite_true, e1, e2, cos_add, cos_sub, sin_add, sin_sub] <;> ring

/-- an integer index reduces to its absolute value up to a sign -/
theorem T_int (s : Bool) (k : ℤ) (t : ℝ) : ∃ ε : ℝ, T s ((k : ℝ) * t) = ε * T s ((k.natAbs : ℝ) * t) := by
  obtain ⟨m, rfl | rfl⟩ := Int.eq_nat_or_neg k
  · exact ⟨1, by simp⟩
  · refine ⟨if s then -1 else 1, ?_⟩
    rw [Int.natAbs_neg, Int.natAbs_natCast]
    unfold T
    push_cast
    cases s <;> simp [neg_mul, sin_neg, cos_neg]

/-- theta_j(x) = pi x_j / L_j -/
noncomputable def th (x : Pt n) (j : Fin (n + 1)) : ℝ := π * x j / B.L j

/-- the raw sigma-mode with natural indices -/
noncomputable def rawMode (σ : Fin (n + 1) → Bool) (k : Mode n) (x : Pt n) : ℝ :=
  ∏ j, T (σ j) ((k j : ℝ) * B.th x j)

/-- the raw sigma-mode with integer indices -/
noncomputable def modeZ (σ : Fin (n + 1) → Bool) (k : Fin (n + 1) → ℤ) (x : Pt n) : ℝ :=
  ∏ j, T (σ j) ((k j : ℝ) * B.th x j)

theorem th_continuous (j : Fin (n + 1)) : Continuous fun x : Pt n => B.th x j := by
  unfold th; fun_prop

theorem modeZ_continuous (σ : Fin (n + 1) → Bool) (k : Fin (n + 1) → ℤ) : Continuous (B.modeZ σ k) :=
  continuous_finsetProd _ fun j _ => (T_continuous _).comp (continuous_const.mul (B.th_continuous j))

theorem rawMode_continuous (σ : Fin (n + 1) → Bool) (k : Mode n) : Continuous (B.rawMode σ k) :=
  continuous_finsetProd _ fun j _ => (T_continuous _).comp (continuous_const.mul (B.th_continuous j))

theorem modeZ_eq (σ : Fin (n + 1) → Bool) (k : Fin (n + 1) → ℤ) :
    ∃ c : ℝ, ∀ x, B.modeZ σ k x = c * B.rawMode σ (fun j => (k j).natAbs) x := by
  have h : ∀ j, ∃ ε : ℝ, ∀ t, T (σ j) ((k j : ℝ) * t) = ε * T (σ j) (((k j).natAbs : ℝ) * t) := by
    intro j
    obtain ⟨m, hm | hm⟩ := Int.eq_nat_or_neg (k j)
    · exact ⟨1, fun t => by rw [hm]; simp⟩
    · refine ⟨if σ j then -1 else 1, fun t => ?_⟩
      rw [hm, Int.natAbs_neg, Int.natAbs_natCast]
      unfold T
      push_cast
      cases σ j <;> simp [neg_mul, sin_neg, cos_neg]
  choose ε hε using h
  refine ⟨∏ j, ε j, fun x => ?_⟩
  unfold modeZ rawMode
  rw [← Finset.prod_mul_distrib]
  exact Finset.prod_congr rfl fun j _ => hε j _

theorem Q_open_aux : IsOpen B.Q := isOpen_set_pi finite_univ fun _ _ => isOpen_Ioo

/-! ## The closed box as a compact space and the clamp -/

/-- the closed box as a type -/
abbrev X := ↥B.Qc

instance : CompactSpace B.X := isCompact_iff_compactSpace.1 B.Qc_compact

/-- clamp R^d onto the closed box -/
noncomputable def proj (x : Pt n) : B.X :=
  ⟨fun i => max 0 (min (B.L i) (x i)), by
    simp only [Qc, Set.mem_pi, Set.mem_univ, Set.mem_Icc, forall_const]
    intro i; exact ⟨le_max_left _ _, max_le (B.L_pos i).le (min_le_left _ _)⟩⟩

theorem proj_continuous : Continuous B.proj := by
  unfold proj; fun_prop

theorem proj_of_mem {x : Pt n} (hx : x ∈ B.Q) : (B.proj x : Pt n) = x := by
  funext i
  have h := hx i (Set.mem_univ i)
  simp only [proj]
  rw [min_eq_right h.2.le, max_eq_right h.1.le]

theorem ae_proj : ∀ᵐ x ∂B.μ, (B.proj x : Pt n) = x :=
  (ae_restrict_iff' B.Q_meas).2 (Filter.Eventually.of_forall fun _ hx => B.proj_of_mem hx)

/-- the integer modes as continuous functions on the closed box -/
noncomputable def modeC (σ : Fin (n + 1) → Bool) (k : Fin (n + 1) → ℤ) : C(B.X, ℝ) :=
  ⟨fun y => B.modeZ σ k y, (B.modeZ_continuous σ k).comp continuous_subtype_val⟩

/-- the generators cos(pi x_i / L_i) -/
noncomputable def gen (i : Fin (n + 1)) : C(B.X, ℝ) :=
  ⟨fun y => cos (B.th y i), (continuous_cos.comp (B.th_continuous i)).comp continuous_subtype_val⟩

/-- S_sigma: the span of the integer modes -/
noncomputable def S (σ : Fin (n + 1) → Bool) : Submodule ℝ C(B.X, ℝ) := Submodule.span ℝ (Set.range (B.modeC σ))

/-- R2: the generator times a mode is a combination of two modes -/
theorem gen_mul_mode (σ : Fin (n + 1) → Bool) (i : Fin (n + 1)) (k : Fin (n + 1) → ℤ) :
    B.gen i * B.modeC σ k = (1 / 2 : ℝ) • B.modeC σ (Function.update k i (k i + 1))
      + (1 / 2 : ℝ) • B.modeC σ (Function.update k i (k i - 1)) := by
  classical
  ext y
  simp only [ContinuousMap.mul_apply, ContinuousMap.add_apply, ContinuousMap.smul_apply, smul_eq_mul]
  show cos (B.th y i) * B.modeZ σ k y = 1 / 2 * B.modeZ σ (Function.update k i (k i + 1)) y
    + 1 / 2 * B.modeZ σ (Function.update k i (k i - 1)) y
  have hu : ∀ m : ℤ, B.modeZ σ (Function.update k i m) y
      = T (σ i) ((m : ℝ) * B.th y i) * ∏ j ∈ Finset.univ \ {i}, T (σ j) ((k j : ℝ) * B.th y j) := by
    intro m
    unfold modeZ
    have e : (fun j => T (σ j) (((Function.update k i m j : ℤ) : ℝ) * B.th y j))
        = Function.update (fun j => T (σ j) ((k j : ℝ) * B.th y j)) i (T (σ i) ((m : ℝ) * B.th y i)) := by
      funext j
      by_cases h : j = i
      · subst h; simp
      · simp [Function.update_of_ne h]
    rw [e, Finset.prod_update_of_mem (Finset.mem_univ i)]
  have h0 : B.modeZ σ k y
      = T (σ i) ((k i : ℝ) * B.th y i) * ∏ j ∈ Finset.univ \ {i}, T (σ j) ((k j : ℝ) * B.th y j) := by
    have := hu (k i); rwa [Function.update_eq_self] at this
  rw [h0, hu, hu, ← mul_assoc, cos_mul_T]
  ring

/-- M: the continuous functions that multiply S_sigma into itself; a subalgebra -/
noncomputable def M (σ : Fin (n + 1) → Bool) : Subalgebra ℝ C(B.X, ℝ) where
  carrier := {a | ∀ s ∈ B.S σ, a * s ∈ B.S σ}
  mul_mem' := by
    intro a b ha hb s hs
    rw [mul_assoc]; exact ha _ (hb s hs)
  add_mem' := by
    intro a b ha hb s hs
    rw [add_mul]; exact add_mem (ha s hs) (hb s hs)
  algebraMap_mem' := by
    intro r s hs
    rw [← Algebra.smul_def]; exact Submodule.smul_mem _ r hs

theorem mem_M_of_modes (σ : Fin (n + 1) → Bool) (a : C(B.X, ℝ)) (h : ∀ k, a * B.modeC σ k ∈ B.S σ) :
    a ∈ B.M σ := by
  intro s hs
  have hle : B.S σ ≤ (B.S σ).comap (LinearMap.mulLeft ℝ a) := by
    unfold S
    rw [Submodule.span_le]
    rintro _ ⟨k, rfl⟩
    exact h k
  exact hle hs

theorem gen_mem_M (σ : Fin (n + 1) → Bool) (i : Fin (n + 1)) : B.gen i ∈ B.M σ := by
  refine B.mem_M_of_modes σ _ fun k => ?_
  rw [gen_mul_mode]
  exact add_mem (Submodule.smul_mem _ _ (Submodule.subset_span ⟨_, rfl⟩))
    (Submodule.smul_mem _ _ (Submodule.subset_span ⟨_, rfl⟩))

/-- R1: the generators separate the points of the closed box -/
theorem M_separates (σ : Fin (n + 1) → Bool) : (B.M σ).SeparatesPoints := by
  intro x y hxy
  have : ∃ i, (x : Pt n) i ≠ (y : Pt n) i := by
    by_contra h; push Not at h; exact hxy (Subtype.ext (funext h))
  obtain ⟨i, hi⟩ := this
  refine ⟨B.gen i, ⟨B.gen i, B.gen_mem_M σ i, rfl⟩, ?_⟩
  intro heq
  have hL := B.L_pos i
  have mem : ∀ z : B.X, B.th z i ∈ Icc 0 π := by
    intro z
    have hz := z.2 i (Set.mem_univ i)
    unfold th
    constructor
    · exact div_nonneg (mul_nonneg Real.pi_pos.le hz.1) hL.le
    · rw [div_le_iff₀ hL]; nlinarith [Real.pi_pos, hz.2]
  have := Real.injOn_cos (mem x) (mem y) heq
  apply hi
  unfold th at this
  have hp := Real.pi_pos
  field_simp at this
  nlinarith [this]

theorem M_dense (σ : Fin (n + 1) → Bool) : (B.M σ).topologicalClosure = ⊤ :=
  ContinuousMap.subalgebra_topologicalClosure_eq_top_of_separatesPoints _ (B.M_separates σ)

/-! ## The functional and the transfer -/

theorem integrable_L2 (f : B.L2Q) : Integrable (f : Pt n → ℝ) B.μ :=
  (Lp.memLp f).integrable one_le_two

theorem integrable_cmul (f : B.L2Q) (a : C(B.X, ℝ)) :
    Integrable (fun x => a (B.proj x) * f x) B.μ :=
  (B.integrable_L2 f).bdd_mul (a.continuous.comp B.proj_continuous).aestronglyMeasurable
    (Filter.Eventually.of_forall fun x => a.norm_coe_le_norm (B.proj x))

/-- ell_f(a) = int a(proj x) f(x) over Q -/
noncomputable def ellL (f : B.L2Q) : C(B.X, ℝ) →ₗ[ℝ] ℝ where
  toFun a := ∫ x, a (B.proj x) * f x ∂B.μ
  map_add' a b := by
    simp only [ContinuousMap.add_apply, add_mul]
    exact integral_add (B.integrable_cmul f a) (B.integrable_cmul f b)
  map_smul' r a := by
    simp only [ContinuousMap.smul_apply, smul_eq_mul, mul_assoc, RingHom.id_apply]
    exact integral_const_mul r _

theorem ellL_bound (f : B.L2Q) (a : C(B.X, ℝ)) :
    ‖B.ellL f a‖ ≤ (∫ x, ‖f x‖ ∂B.μ) * ‖a‖ := by
  show ‖∫ x, a (B.proj x) * f x ∂B.μ‖ ≤ _
  calc ‖∫ x, a (B.proj x) * f x ∂B.μ‖ ≤ ∫ x, ‖a‖ * ‖f x‖ ∂B.μ := by
        refine norm_integral_le_of_norm_le ((B.integrable_L2 f).norm.const_mul _)
          (Filter.Eventually.of_forall fun x => ?_)
        rw [norm_mul]
        exact mul_le_mul_of_nonneg_right (a.norm_coe_le_norm _) (norm_nonneg _)
    _ = (∫ x, ‖f x‖ ∂B.μ) * ‖a‖ := by rw [integral_const_mul, mul_comm]

theorem ellL_continuous (f : B.L2Q) : Continuous (B.ellL f) :=
  ((B.ellL f).mkContinuous _ (B.ellL_bound f)).continuous

/-- the integer-mode hypothesis from the natural-mode one -/
theorem modeZ_orth (σ : Fin (n + 1) → Bool) (f : B.L2Q)
    (h : ∀ k : Mode n, ∫ x, B.rawMode σ k x * f x ∂B.μ = 0) (k : Fin (n + 1) → ℤ) :
    ∫ x, B.modeZ σ k x * f x ∂B.μ = 0 := by
  obtain ⟨c, hc⟩ := B.modeZ_eq σ k
  simp_rw [hc, mul_assoc]
  rw [integral_const_mul, h, mul_zero]

theorem ellL_S (σ : Fin (n + 1) → Bool) (f : B.L2Q)
    (h : ∀ k : Mode n, ∫ x, B.rawMode σ k x * f x ∂B.μ = 0) : ∀ s ∈ B.S σ, B.ellL f s = 0 := by
  have hle : B.S σ ≤ LinearMap.ker (B.ellL f) := by
    unfold S
    rw [Submodule.span_le]
    rintro _ ⟨k, rfl⟩
    show ∫ x, B.modeZ σ k (B.proj x) * f x ∂B.μ = 0
    rw [← B.modeZ_orth σ f h k]
    refine integral_congr_ae ?_
    filter_upwards [B.ae_proj] with x hx
    rw [hx]
  exact fun s hs => hle hs

/-- the sine weight index: 1 on sine coordinates, 0 on cosine coordinates -/
def k0 (σ : Fin (n + 1) → Bool) : Fin (n + 1) → ℤ := fun j => if σ j then 1 else 0

/-- the sine weight w_sigma -/
noncomputable def wgt (σ : Fin (n + 1) → Bool) (x : Pt n) : ℝ := B.modeZ σ (k0 σ) x

theorem wgt_pos (σ : Fin (n + 1) → Bool) {x : Pt n} (hx : x ∈ B.Q) : 0 < B.wgt σ x := by
  unfold wgt modeZ
  refine Finset.prod_pos fun j _ => ?_
  have h := hx j (Set.mem_univ j)
  have hL := B.L_pos j
  unfold k0 T th
  cases hs : σ j
  · simp
  · simp only [ite_true, Int.cast_one, one_mul]
    apply Real.sin_pos_of_pos_of_lt_pi
    · exact div_pos (mul_pos Real.pi_pos h.1) hL
    · rw [div_lt_iff₀ hL]; nlinarith [Real.pi_pos, h.2]

theorem wgt_abs_le (σ : Fin (n + 1) → Bool) (x : Pt n) : |B.wgt σ x| ≤ 1 := by
  unfold wgt modeZ
  rw [Finset.abs_prod]
  exact Finset.prod_le_one (fun j _ => abs_nonneg _) fun j _ => T_abs_le _ _

theorem wgt_continuous (σ : Fin (n + 1) → Bool) : Continuous (B.wgt σ) := B.modeZ_continuous σ _

/-- R3 (density step): int a(proj x) w_sigma(x) f(x) = 0 for every continuous a on the closed box -/
theorem ell_weight_zero (σ : Fin (n + 1) → Bool) (f : B.L2Q)
    (h : ∀ k : Mode n, ∫ x, B.rawMode σ k x * f x ∂B.μ = 0) (a : C(B.X, ℝ)) :
    B.ellL f (a * B.modeC σ (k0 σ)) = 0 := by
  have hZ : IsClosed {a : C(B.X, ℝ) | B.ellL f (a * B.modeC σ (k0 σ)) = 0} :=
    isClosed_eq ((B.ellL_continuous f).comp (continuous_mul_const _)) continuous_const
  have hM : ((B.M σ : Set C(B.X, ℝ))) ⊆ {a | B.ellL f (a * B.modeC σ (k0 σ)) = 0} := by
    intro b hb
    exact B.ellL_S σ f h _ (hb _ (Submodule.subset_span ⟨_, rfl⟩))
  have hcl : closure ((B.M σ : Set C(B.X, ℝ))) = Set.univ := by
    rw [← Subalgebra.topologicalClosure_coe, B.M_dense σ]; rfl
  have : a ∈ closure ((B.M σ : Set C(B.X, ℝ))) := by rw [hcl]; trivial
  exact hZ.closure_subset_iff.2 hM this

/-- A1-T1 `sigma_complete`: a function in L^2(Q) orthogonal to every raw sigma-mode is zero -/
theorem sigma_complete (σ : Fin (n + 1) → Bool) (f : B.L2Q)
    (h : ∀ k : Mode n, ∫ x, B.rawMode σ k x * f x ∂B.μ = 0) : f = 0 := by
  set h1 : Pt n → ℝ := fun x => B.wgt σ x * f x
  have hint : Integrable h1 B.μ :=
    (B.integrable_L2 f).bdd_mul (B.wgt_continuous σ).aestronglyMeasurable
      (Filter.Eventually.of_forall fun x => by rw [Real.norm_eq_abs]; exact B.wgt_abs_le σ x)
  have hloc : LocallyIntegrableOn h1 B.Q volume := IntegrableOn.locallyIntegrableOn (show IntegrableOn h1 B.Q volume from hint)
  have hzero := B.Q_open_aux.ae_eq_zero_of_integral_contDiff_smul_eq_zero hloc ?_
  · rw [Lp.eq_zero_iff_ae_eq_zero]
    have h2 : ∀ᵐ x ∂B.μ, h1 x = 0 := (ae_restrict_iff' B.Q_meas).2 hzero
    have h3 : ∀ᵐ x ∂B.μ, x ∈ B.Q := ae_restrict_mem B.Q_meas
    filter_upwards [h2, h3] with x hx hxQ
    have := B.wgt_pos σ hxQ
    simp only [h1] at hx
    rcases mul_eq_zero.1 hx with h | h
    · exact absurd h this.ne'
    · simpa using h
  · intro g hg _ hsupp
    have hgc : Continuous g := hg.continuous
    set a : C(B.X, ℝ) := ⟨fun y => g y, hgc.comp continuous_subtype_val⟩
    have hE := B.ell_weight_zero σ f h a
    have hoff : ∀ x, x ∉ B.Q → g x • h1 x = 0 := by
      intro x hx
      have : g x = 0 := image_eq_zero_of_notMem_tsupport fun h' => hx (hsupp h')
      rw [this, zero_smul]
    rw [← setIntegral_eq_integral_of_forall_compl_eq_zero hoff]
    change ∫ x, g x • h1 x ∂B.μ = 0
    rw [← hE]
    show _ = ∫ x, (a * B.modeC σ (k0 σ)) (B.proj x) * f x ∂B.μ
    refine integral_congr_ae ?_
    filter_upwards [B.ae_proj] with x hx
    simp only [ContinuousMap.mul_apply, smul_eq_mul, h1, a, modeC, ContinuousMap.coe_mk, hx, wgt]
    ring

end Box

end SOB1
