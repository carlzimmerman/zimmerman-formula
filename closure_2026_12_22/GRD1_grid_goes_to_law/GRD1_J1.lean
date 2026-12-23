import GRD1_Basic2
import Mathlib.Analysis.Normed.Module.WeakDual
import Mathlib.Analysis.InnerProductSpace.Dual
import Mathlib.Analysis.LocallyConvex.Separation
import Mathlib.MeasureTheory.Function.L2Space

/-! GRD1, the join, file 1. Weak limits in Hilbert spaces, classes of square integrable functions, the class X0 of pairs (test function, gradient), and `Potential` in terms of X0. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PJ

/-! ## Hilbert spaces -/
section Hilbert
variable {H H₁ H₂ : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H] [CompleteSpace H]
  [NormedAddCommGroup H₁] [InnerProductSpace ℝ H₁] [CompleteSpace H₁] [NormedAddCommGroup H₂] [InnerProductSpace ℝ H₂] [CompleteSpace H₂]

/-- a bounded family has a weak limit along every ultrafilter -/
theorem weak_limit {ι : Type*} (𝒰 : Ultrafilter ι) {f : ι → H} {C : ℝ} (h : ∀ᶠ n in (𝒰 : Filter ι), ‖f n‖ ≤ C) :
    ∃ y, ∀ z, Tendsto (fun n => inner ℝ z (f n)) 𝒰 (𝓝 (inner ℝ z y)) := by
  have hK := WeakDual.isCompact_closedBall (𝕜 := ℝ) (E := H) 0 C
  let q : ι → WeakDual ℝ H := fun n => StrongDual.toWeakDual (InnerProductSpace.toDual ℝ H (f n))
  obtain ⟨φ, -, hφ⟩ := hK.ultrafilter_le_nhds (𝒰.map q) (by
    rw [le_principal_iff, Ultrafilter.coe_map, mem_map]
    filter_upwards [h] with n hn
    show InnerProductSpace.toDual ℝ H (f n) ∈ Metric.closedBall 0 C
    rw [mem_closedBall_zero_iff, LinearIsometryEquiv.norm_map]; exact hn)
  have hq : Tendsto q 𝒰 (𝓝 φ) := hφ
  refine ⟨(InnerProductSpace.toDual ℝ H).symm (WeakDual.toStrongDual φ), fun z => ?_⟩
  have h1 := ((WeakDual.eval_continuous z).tendsto φ).comp hq
  rw [real_inner_comm, InnerProductSpace.toDual_symm_apply]
  refine h1.congr fun n => ?_
  show inner ℝ (f n) z = _
  exact real_inner_comm _ _

/-- a closed subspace of a product holds the weak limits of its members -/
theorem weak_mem {ι : Type*} {l : Filter ι} [l.NeBot] {X0 : Submodule ℝ (H₁ × H₂)} (hX : IsClosed (X0 : Set (H₁ × H₂))) {p : ι → H₁ × H₂}
    (hp : ∀ᶠ n in l, p n ∈ X0) {a : H₁} {b : H₂} (h1 : ∀ z, Tendsto (fun n => inner ℝ z (p n).1) l (𝓝 (inner ℝ z a)))
    (h2 : ∀ z, Tendsto (fun n => inner ℝ z (p n).2) l (𝓝 (inner ℝ z b))) : (a, b) ∈ X0 := by
  by_contra h
  obtain ⟨f, u, hu, hf⟩ := geometric_hahn_banach_point_closed X0.convex hX h
  have key : ∀ x : H₁ × H₂, f x = inner ℝ ((InnerProductSpace.toDual ℝ H₁).symm (f.comp (ContinuousLinearMap.inl ℝ H₁ H₂))) x.1
      + inner ℝ ((InnerProductSpace.toDual ℝ H₂).symm (f.comp (ContinuousLinearMap.inr ℝ H₁ H₂))) x.2 := by
    intro x
    rw [InnerProductSpace.toDual_symm_apply, InnerProductSpace.toDual_symm_apply]
    simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.inl_apply, ContinuousLinearMap.inr_apply]
    rw [← map_add]; simp
  have h3 : Tendsto (fun n => f (p n)) l (𝓝 (f (a, b))) := by
    rw [key (a, b)]; simp_rw [key (p _)]
    exact (h1 _).add (h2 _)
  exact absurd (ge_of_tendsto h3 (hp.mono fun n hn => (hf _ hn).le)) (not_le.2 hu)

omit [CompleteSpace H] in
/-- two families that look the same through the window y have weak limits that look the same through y -/
theorem window_eq {ι : Type*} {l : Filter ι} [l.NeBot] {f f' : ι → H} {a a' y : H} (h : Tendsto (fun n => inner ℝ y (f n)) l (𝓝 (inner ℝ y a)))
    (h' : Tendsto (fun n => inner ℝ y (f' n)) l (𝓝 (inner ℝ y a'))) (h0 : Tendsto (fun n => inner ℝ y (f n - f' n)) l (𝓝 0)) :
    inner ℝ y (a - a') = 0 := by
  rw [inner_sub_right]
  refine tendsto_nhds_unique (h.sub h') (h0.congr fun n => ?_)
  rw [inner_sub_right]
end Hilbert

/-! ## Classes of square integrable functions -/
section Classes
variable {Ω : Type} [MeasurableSpace Ω] {ν : Measure Ω} {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

omit [InnerProductSpace ℝ E] in
theorem eL_iff {f : Ω → E} {x : Lp E 2 ν} (h : f =ᵐ[ν] x) {ε : ℝ} (hε : 0 ≤ ε) : eLpNorm f 2 ν ≤ ENNReal.ofReal ε ↔ ‖x‖ ≤ ε := by
  rw [eLpNorm_congr_ae h, ← ENNReal.ofReal_toReal (Lp.eLpNorm_ne_top x), ENNReal.ofReal_le_ofReal_iff hε, ← Lp.norm_def]
theorem norm_sq_ae {f : Ω → E} {x : Lp E 2 ν} (h : x =ᵐ[ν] f) : ‖x‖ ^ 2 = ∫ t, ‖f t‖ ^ 2 ∂ν := by
  rw [← real_inner_self_eq_norm_sq, L2.inner_def]
  refine integral_congr_ae ?_
  filter_upwards [h] with t ht
  rw [ht, real_inner_self_eq_norm_sq]
theorem norm_le_ae {f : Ω → E} {x : Lp E 2 ν} (h : x =ᵐ[ν] f) {ε : ℝ} (hε : 0 ≤ ε) (hi : ∫ t, ‖f t‖ ^ 2 ∂ν ≤ ε ^ 2) : ‖x‖ ≤ ε := by
  rw [← norm_sq_ae h] at hi
  exact (pow_le_pow_iff_left₀ (norm_nonneg _) hε two_ne_zero).1 hi
theorem inner_ae {f k : Ω → E} {x y : Lp E 2 ν} (h : x =ᵐ[ν] f) (h' : y =ᵐ[ν] k) : inner ℝ x y = ∫ t, inner ℝ (f t) (k t) ∂ν := by
  rw [L2.inner_def]
  refine integral_congr_ae ?_
  filter_upwards [h, h'] with t h1 h2
  rw [h1, h2]
omit [InnerProductSpace ℝ E] in
theorem sub_ae {f k : Ω → E} {x y : Lp E 2 ν} (h : x =ᵐ[ν] f) (h' : y =ᵐ[ν] k) : (x - y : Lp E 2 ν) =ᵐ[ν] fun t => f t - k t := by
  filter_upwards [h, h', Lp.coeFn_sub x y] with t h1 h2 h3
  rw [h3, Pi.sub_apply, h1, h2]
omit [InnerProductSpace ℝ E] in
theorem add_ae {f k : Ω → E} {x y : Lp E 2 ν} (h : x =ᵐ[ν] f) (h' : y =ᵐ[ν] k) : (x + y : Lp E 2 ν) =ᵐ[ν] fun t => f t + k t := by
  filter_upwards [h, h', Lp.coeFn_add x y] with t h1 h2 h3
  rw [h3, Pi.add_apply, h1, h2]
omit [InnerProductSpace ℝ E] in
theorem ext_ae {f k : Ω → E} {x y : Lp E 2 ν} (h : x =ᵐ[ν] f) (h' : y =ᵐ[ν] k) (e : ∀ t, f t = k t) : x = y :=
  by
  refine Lp.ext ?_
  filter_upwards [h, h'] with t h1 h2
  rw [h1, h2, e]
/-- convergence from mean squares -/
theorem tendsto_sq {G : Type*} [NormedAddCommGroup G] {ι : Type*} {l : Filter ι} {x : ι → G} {a : G}
    (h : ∀ ε > 0, ∀ᶠ n in l, ‖x n - a‖ ^ 2 ≤ ε) : Tendsto x l (𝓝 a) := by
  rw [Metric.tendsto_nhds]
  intro ε hε
  filter_upwards [h ((ε / 2) ^ 2) (by positivity)] with n hn
  rw [dist_eq_norm]
  have := (pow_le_pow_iff_left₀ (norm_nonneg _) (by positivity) two_ne_zero).1 hn
  linarith
end Classes

/-! ## Test functions and the class X0 -/
variable {X Z : ℝ}

theorem test_comb {φ ψ : ℝ × ℝ → ℝ} (h : Test X Z φ) (h' : Test X Z ψ) (s t : ℝ) : Test X Z fun q => s * φ q + t * ψ q := by
  obtain ⟨h1, δ, hδ, h2⟩ := h
  obtain ⟨h1', δ', hδ', h2'⟩ := h'
  refine ⟨(contDiff_const.mul h1).add (contDiff_const.mul h1'), min δ δ', lt_min hδ hδ', fun p hp => ?_⟩
  have e1 := min_le_left δ δ'
  have e2 := min_le_right δ δ'
  show s * φ p + t * ψ p = 0
  rw [h2 p (hp.imp (fun h => by linarith) fun h => by linarith), h2' p (hp.imp (fun h => by linarith) fun h => by linarith)]; ring
theorem test_zero : Test X Z fun _ => 0 := ⟨contDiff_const, 1, one_pos, fun _ _ => rfl⟩
theorem grad_zero (p : ℝ × ℝ) : grad (fun _ => (0 : ℝ)) p = 0 := by
  have := grad_comb (φ := fun _ => (0 : ℝ)) (ψ := fun _ => 0) contDiff_const contDiff_const 0 0 p
  simpa using this

/-- the class of a continuous function -/
def cl {E : Type} [NormedAddCommGroup E] (X Z : ℝ) {f : ℝ × ℝ → E} (hf : Continuous f) : Lp E 2 (mu X Z) := (memLp_mu hf 2).toLp f
theorem cl_ae {E : Type} [NormedAddCommGroup E] {f : ℝ × ℝ → E} (hf : Continuous f) : cl X Z hf =ᵐ[mu X Z] f := MemLp.coeFn_toLp _

/-- pairs (test function, its gradient) -/
def T0 (X Z : ℝ) : Submodule ℝ (Lp ℝ 2 (mu X Z) × Lp (Ve 2) 2 (mu X Z)) where
  carrier := {x | ∃ φ, Test X Z φ ∧ x.1 =ᵐ[mu X Z] φ ∧ x.2 =ᵐ[mu X Z] grad φ}
  zero_mem' := ⟨fun _ => 0, test_zero, Lp.coeFn_zero _ _ _, by
    filter_upwards [Lp.coeFn_zero (Ve 2) 2 (mu X Z)] with p hp
    exact hp.trans (grad_zero p).symm⟩
  add_mem' := by
    rintro x y ⟨φ, h, h1, h2⟩ ⟨ψ, h', h1', h2'⟩
    refine ⟨_, test_comb h h' 1 1, ?_, ?_⟩
    · filter_upwards [add_ae h1 h1'] with p hp
      rw [Prod.fst_add, hp]; ring
    · filter_upwards [add_ae h2 h2'] with p hp
      rw [Prod.snd_add, hp, grad_comb h.1 h'.1]; simp
  smul_mem' := by
    rintro c x ⟨φ, h, h1, h2⟩
    refine ⟨_, test_comb h h c 0, ?_, ?_⟩
    · filter_upwards [h1, Lp.coeFn_smul c x.1] with p hp hq
      rw [Prod.smul_fst, hq, Pi.smul_apply, hp, smul_eq_mul]; ring
    · filter_upwards [h2, Lp.coeFn_smul c x.2] with p hp hq
      rw [Prod.smul_snd, hq, Pi.smul_apply, hp, grad_comb h.1 h.1]; simp
/-- its closure in mean square -/
def X0 (X Z : ℝ) : Submodule ℝ (Lp ℝ 2 (mu X Z) × Lp (Ve 2) 2 (mu X Z)) := (T0 X Z).topologicalClosure
theorem X0_closed : IsClosed (X0 X Z : Set (Lp ℝ 2 (mu X Z) × Lp (Ve 2) 2 (mu X Z))) := Submodule.isClosed_topologicalClosure _
theorem T0_le : T0 X Z ≤ X0 X Z := Submodule.le_topologicalClosure _
theorem test_mem {φ : ℝ × ℝ → ℝ} (h : Test X Z φ) : (cl X Z h.1.continuous, cl X Z (grad_continuous h.1)) ∈ T0 X Z :=
  ⟨φ, h, cl_ae h.1.continuous, cl_ae (grad_continuous h.1)⟩
theorem mem_X0 {x : Lp ℝ 2 (mu X Z) × Lp (Ve 2) 2 (mu X Z)} :
    x ∈ X0 X Z ↔ ∀ ε > 0, ∃ φ, ∃ h : Test X Z φ, ‖x.1 - cl X Z h.1.continuous‖ ≤ ε ∧ ‖x.2 - cl X Z (grad_continuous h.1)‖ ≤ ε := by
  show x ∈ closure (T0 X Z : Set (Lp ℝ 2 (mu X Z) × Lp (Ve 2) 2 (mu X Z))) ↔ _
  rw [Metric.mem_closure_iff]
  constructor
  · intro H ε hε
    obtain ⟨y, ⟨φ, h, h1, h2⟩, hd⟩ := H ε hε
    rw [Prod.dist_eq, max_lt_iff, dist_eq_norm, dist_eq_norm] at hd
    refine ⟨φ, h, ?_, ?_⟩
    · rw [← ext_ae h1 (cl_ae h.1.continuous) fun _ => rfl]; exact hd.1.le
    · rw [← ext_ae h2 (cl_ae (grad_continuous h.1)) fun _ => rfl]; exact hd.2.le
  · intro H ε hε
    obtain ⟨φ, h, h1, h2⟩ := H (ε / 2) (by positivity)
    refine ⟨_, test_mem h, ?_⟩
    rw [Prod.dist_eq, max_lt_iff, dist_eq_norm, dist_eq_norm]
    exact ⟨h1.trans_lt (by linarith), h2.trans_lt (by linarith)⟩

/-- `Potential` is membership in the class, shifted by the wall values -/
theorem potential_iff {b : ℝ × ℝ → ℝ} (hb : ContDiff ℝ 1 b) {w : ℝ × ℝ → ℝ} {G : ℝ × ℝ → Ve 2} :
    Potential X Z b w G ↔ ∃ x ∈ X0 X Z, w =ᵐ[mu X Z] (cl X Z hb.continuous + x.1 : Lp ℝ 2 (mu X Z)) ∧
      G =ᵐ[mu X Z] (cl X Z (grad_continuous hb) + x.2 : Lp (Ve 2) 2 (mu X Z)) := by
  -- the distance of (w, G) from b + test function is the distance of the classes
  have key : ∀ x : Lp ℝ 2 (mu X Z) × Lp (Ve 2) 2 (mu X Z), w =ᵐ[mu X Z] (cl X Z hb.continuous + x.1 : Lp ℝ 2 (mu X Z)) →
      G =ᵐ[mu X Z] (cl X Z (grad_continuous hb) + x.2 : Lp (Ve 2) 2 (mu X Z)) → ∀ φ, ∀ h : Test X Z φ, ∀ ε : ℝ, 0 ≤ ε →
      ((eLpNorm (fun p => w p - (b p + φ p)) 2 (mu X Z) ≤ ENNReal.ofReal ε ∧
        eLpNorm (fun p => G p - (grad b p + grad φ p)) 2 (mu X Z) ≤ ENNReal.ofReal ε) ↔
       (‖x.1 - cl X Z h.1.continuous‖ ≤ ε ∧ ‖x.2 - cl X Z (grad_continuous h.1)‖ ≤ ε)) := by
    intro x h1 h2 φ h ε hε
    refine and_congr (eL_iff ?_ hε) (eL_iff ?_ hε)
    · filter_upwards [h1, Lp.coeFn_add (cl X Z hb.continuous) x.1, Lp.coeFn_sub x.1 (cl X Z h.1.continuous), cl_ae (X := X) (Z := Z) hb.continuous,
        cl_ae (X := X) (Z := Z) h.1.continuous] with p e1 e2 e3 e4 e5
      rw [e1, e2, e3, Pi.add_apply, Pi.sub_apply, e4, e5]; ring
    · filter_upwards [h2, Lp.coeFn_add (cl X Z (grad_continuous hb)) x.2, Lp.coeFn_sub x.2 (cl X Z (grad_continuous h.1)),
        cl_ae (X := X) (Z := Z) (grad_continuous hb), cl_ae (X := X) (Z := Z) (grad_continuous h.1)] with p e1 e2 e3 e4 e5
      rw [e1, e2, e3, Pi.add_apply, Pi.sub_apply, e4, e5]; abel
  constructor
  · rintro ⟨hw, hG, H⟩
    have h1 : w =ᵐ[mu X Z] (cl X Z hb.continuous + (hw.toLp w - cl X Z hb.continuous) : Lp ℝ 2 (mu X Z)) := by
      rw [add_sub_cancel]; exact hw.coeFn_toLp.symm
    have h2 : G =ᵐ[mu X Z] (cl X Z (grad_continuous hb) + (hG.toLp G - cl X Z (grad_continuous hb)) : Lp (Ve 2) 2 (mu X Z)) := by
      rw [add_sub_cancel]; exact hG.coeFn_toLp.symm
    refine ⟨(hw.toLp w - cl X Z hb.continuous, hG.toLp G - cl X Z (grad_continuous hb)), mem_X0.2 fun ε hε => ?_, h1, h2⟩
    obtain ⟨φ, h, h3⟩ := H ε hε
    exact ⟨φ, h, (key (_, _) h1 h2 φ h ε hε.le).1 h3⟩
  · rintro ⟨x, hx, h1, h2⟩
    refine ⟨(memLp_congr_ae h1).2 (Lp.memLp _), (memLp_congr_ae h2).2 (Lp.memLp _), fun ε hε => ?_⟩
    obtain ⟨φ, h, h3⟩ := mem_X0.1 hx ε hε
    exact ⟨φ, h, (key x h1 h2 φ h ε hε.le).2 h3⟩

/-! ## Grids as fine as one likes -/
/-- n + 2 equal cells -/
def evenRow {L : ℝ} (hL : 0 < L) (n : ℕ) : Row L where
  N := n + 2
  f i := i * (L / (n + 2))
  two := by omega
  zero := by simp
  up i _ := by
    have : 0 < L / ((n : ℝ) + 2) := by positivity
    push_cast; nlinarith
  last := by push_cast; field_simp
theorem evenRow_fine {L : ℝ} (hL : 0 < L) (n : ℕ) {e : ℝ} (he : L / (n + 2) ≤ e) : (evenRow hL n).Fine e := by
  have h0 : 0 < L / ((n : ℝ) + 2) := by positivity
  have hd : ∀ i, (evenRow hL n).d i = L / (n + 2) := by intro i; simp only [Row.d, evenRow]; push_cast; ring
  refine ⟨fun i _ => (hd i).le.trans he, fun i _ => ?_⟩
  rw [hd, hd, sub_self, abs_zero]; exact mul_nonneg (h0.le.trans he) h0.le
theorem exists_grids (hX : 0 < X) (hZ : 0 < Z) : ∃ (g : ℕ → Grid X Z) (e : ℕ → ℝ), Tendsto e atTop (𝓝 0) ∧ ∀ n, (g n).Fine (e n) := by
  refine ⟨fun n => ⟨evenRow hX n, evenRow hZ n⟩, fun n => (X + Z) / (n + 2), ?_, fun n => ⟨evenRow_fine hX n ?_, evenRow_fine hZ n ?_⟩⟩
  · exact tendsto_const_nhds.div_atTop (tendsto_atTop_add_const_right _ _ tendsto_natCast_atTop_atTop)
  · show X / ((n : ℝ) + 2) ≤ (X + Z) / ((n : ℝ) + 2)
    exact div_le_div_of_nonneg_right (by linarith) (by positivity)
  · show Z / ((n : ℝ) + 2) ≤ (X + Z) / ((n : ℝ) + 2)
    exact div_le_div_of_nonneg_right (by linarith) (by positivity)
end GRD1.PJ
