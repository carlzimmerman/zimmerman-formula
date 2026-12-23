import OPR3_Exists

/-!
# OPR3, part B: the form domain of a merely measurable medium on R^3

A `Medium` is a mass weight K with 0 < k0 <= K <= k1 and a symmetric, nonnegative, locally bounded, measurable
matrix G. H = L^2(K dx), V = closure of {(f, sqrt(G) grad f) : f smooth with compact support} in H x L^2(R^3; C^3).
Test functions need not vanish at the centre or where G degenerates.
-/

open Set Filter Topology MeasureTheory
open scoped InnerProduct ContDiff ComplexOrder MatrixOrder Matrix.Norms.L2Operator ENNReal ComplexConjugate

noncomputable section

namespace OPR3

abbrev X3 := Fin 3 → ℝ
abbrev C3 := EuclideanSpace ℂ (Fin 3)

structure Medium where
  K : X3 → ℝ
  G : Fin 3 → Fin 3 → X3 → ℝ
  k0 : ℝ
  k1 : ℝ
  k0_pos : 0 < k0
  K_meas : Measurable K
  K_lower : ∀ x, k0 ≤ K x
  K_upper : ∀ x, K x ≤ k1
  G_meas : ∀ i j, Measurable (G i j)
  G_symm : ∀ i j x, G i j x = G j i x
  G_nonneg : ∀ x (v : Fin 3 → ℝ), 0 ≤ ∑ i, ∑ j, G i j x * v i * v j
  G_bdd : ∀ R : ℝ, ∃ C : ℝ, ∀ x, ‖x‖ ≤ R → ∀ i j, |G i j x| ≤ C

namespace Medium

variable (m : Medium)

theorem K_pos (x : X3) : 0 < m.K x := m.k0_pos.trans_le (m.K_lower x)

/-- G as a complex matrix -/
def mat (x : X3) : Matrix (Fin 3) (Fin 3) ℂ := Matrix.of fun i j => (m.G i j x : ℂ)

theorem mat_quad (x : X3) (v : Fin 3 → ℂ) :
    star v ⬝ᵥ (m.mat x).mulVec v = ((∑ i, ∑ j, m.G i j x * (v i).re * (v j).re +
      ∑ i, ∑ j, m.G i j x * (v i).im * (v j).im : ℝ) : ℂ) := by
  apply Complex.ext
  · simp [dotProduct, Matrix.mulVec, mat, Fin.sum_univ_three]; ring
  · simp [dotProduct, Matrix.mulVec, mat, Fin.sum_univ_three]
    rw [m.G_symm 1 0, m.G_symm 2 0, m.G_symm 2 1]; ring

theorem mat_nonneg (x : X3) : 0 ≤ m.mat x := by
  rw [Matrix.nonneg_iff_posSemidef]
  refine Matrix.PosSemidef.of_dotProduct_mulVec_nonneg ?_ fun v => ?_
  · ext i j; simp [mat, m.G_symm j i x]
  · rw [m.mat_quad]
    exact_mod_cast add_nonneg (m.G_nonneg x fun i => (v i).re) (m.G_nonneg x fun i => (v i).im)

/-- sqrt(G) -/
def root (x : X3) : Matrix (Fin 3) (Fin 3) ℂ := CFC.sqrt (m.mat x)

theorem root_mul (x : X3) : m.root x * m.root x = m.mat x := CFC.sqrt_mul_sqrt_self _ (m.mat_nonneg x)

theorem root_herm (x : X3) (i j : Fin 3) : conj (m.root x i j) = m.root x j i := by
  have h : (m.root x).PosSemidef := Matrix.nonneg_iff_posSemidef.1 (CFC.sqrt_nonneg _)
  exact h.isHermitian.apply j i

theorem root_sum (x : X3) (i j : Fin 3) : ∑ l, conj (m.root x l i) * m.root x l j = (m.G i j x : ℂ) := by
  have := congrFun (congrFun (m.root_mul x) i) j
  rw [Matrix.mul_apply] at this
  simp only [root_herm]
  exact this

theorem measurable_mat : Measurable m.mat :=
  measurable_pi_iff.2 fun i => measurable_pi_iff.2 fun j => Complex.measurable_ofReal.comp (m.G_meas i j)

theorem measurable_root (i j : Fin 3) : Measurable fun x => m.root x i j := by
  have hc : Continuous fun a : {a : Matrix (Fin 3) (Fin 3) ℂ | 0 ≤ a} => CFC.sqrt (a : Matrix (Fin 3) (Fin 3) ℂ) :=
    continuousOn_iff_continuous_domRestrict.1 CFC.continuousOn_sqrt
  have he : Continuous fun a : {a : Matrix (Fin 3) (Fin 3) ℂ | 0 ≤ a} =>
      CFC.sqrt (a : Matrix (Fin 3) (Fin 3) ℂ) i j := hc.matrix_elem i j
  have : BorelSpace (Matrix (Fin 3) (Fin 3) ℂ) := inferInstanceAs (BorelSpace (Fin 3 → Fin 3 → ℂ))
  exact he.measurable.comp (m.measurable_mat.subtype_mk (h := m.mat_nonneg))

theorem root_bound {C : ℝ} {x : X3} (h : ∀ i j, |m.G i j x| ≤ C) (l j : Fin 3) : ‖m.root x l j‖ ≤ Real.sqrt C := by
  refine Real.le_sqrt_of_sq_le ?_
  have h1 : ((∑ l, ‖m.root x l j‖ ^ 2 : ℝ) : ℂ) = (m.G j j x : ℂ) := by
    rw [← m.root_sum x j j]
    push_cast
    exact Finset.sum_congr rfl fun l _ => by rw [← Complex.conj_mul']
  have h2 : ∑ l, ‖m.root x l j‖ ^ 2 = m.G j j x := by exact_mod_cast h1
  calc ‖m.root x l j‖ ^ 2 ≤ ∑ l, ‖m.root x l j‖ ^ 2 :=
        Finset.single_le_sum (f := fun l => ‖m.root x l j‖ ^ 2) (fun _ _ => sq_nonneg _) (Finset.mem_univ l)
    _ ≤ C := by rw [h2]; exact (le_abs_self _).trans (h j j)

/-! ## the spaces -/

/-- K dx -/
def vol : Measure X3 := volume.withDensity fun x => ENNReal.ofReal (m.K x)

theorem meas_dens : Measurable fun x => ENNReal.ofReal (m.K x) := m.K_meas.ennreal_ofReal

instance : IsLocallyFiniteMeasure m.vol := by
  have h : m.vol ≤ ENNReal.ofReal m.k1 • volume := by
    rw [← withDensity_const]
    exact withDensity_mono (.of_forall fun x => ENNReal.ofReal_le_ofReal (m.K_upper x))
  have : IsLocallyFiniteMeasure (ENNReal.ofReal m.k1 • (volume : Measure X3)) :=
    ⟨fun x => ⟨Metric.ball x 1, Metric.ball_mem_nhds x one_pos, by
      rw [Measure.smul_apply, smul_eq_mul]
      exact ENNReal.mul_lt_top ENNReal.ofReal_lt_top measure_ball_lt_top⟩⟩
  exact Measure.isLocallyFiniteMeasure_of_le h

theorem ac1 : (volume : Measure X3) ≪ m.vol :=
  withDensity_absolutelyContinuous' m.meas_dens.aemeasurable
    (.of_forall fun x => by simpa using m.K_pos x)

theorem integral_vol {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (g : X3 → E) :
    ∫ x, g x ∂m.vol = ∫ x, m.K x • g x := by
  rw [vol, integral_withDensity_eq_integral_toReal_smul m.meas_dens (.of_forall fun _ => ENNReal.ofReal_lt_top)]
  exact integral_congr_ae (.of_forall fun x => by simp [ENNReal.toReal_ofReal (m.K_pos x).le])

abbrev HK := Lp ℂ 2 m.vol
abbrev F3 := Lp C3 2 (volume : Measure X3)

end Medium

/-- smooth functions with compact support on R^3 (no condition at the centre) -/
def Core : Submodule ℂ (X3 → ℂ) where
  carrier := {f | ContDiff ℝ ∞ f ∧ HasCompactSupport f}
  add_mem' := fun h h' => ⟨h.1.add h'.1, h.2.add h'.2⟩
  zero_mem' := ⟨contDiff_const, HasCompactSupport.zero⟩
  smul_mem' := fun _ _ h => ⟨contDiff_const.smul h.1, h.2.smul_left⟩

/-- d_i f -/
def par (f : X3 → ℂ) (i : Fin 3) (x : X3) : ℂ := fderiv ℝ f x (Pi.single i 1)

theorem par_cont {f : X3 → ℂ} (hf : f ∈ Core) (i : Fin 3) : Continuous (par f i) :=
  (hf.1.continuous_fderiv (by simp)).clm_apply continuous_const

theorem par_supp {f : X3 → ℂ} (hf : f ∈ Core) (i : Fin 3) : HasCompactSupport (par f i) :=
  (hf.2.fderiv (𝕜 := ℝ)).comp_left (g := fun L : X3 →L[ℝ] ℂ => L (Pi.single i 1)) rfl

theorem par_add {f g : X3 → ℂ} (hf : f ∈ Core) (hg : g ∈ Core) (i : Fin 3) (x : X3) :
    par (f + g) i x = par f i x + par g i x := by
  unfold par
  rw [fderiv_add ((hf.1.differentiable (by simp)) x) ((hg.1.differentiable (by simp)) x)]; rfl

theorem par_smul {f : X3 → ℂ} (hf : f ∈ Core) (c : ℂ) (i : Fin 3) (x : X3) :
    par (c • f) i x = c * par f i x := by
  unfold par
  rw [fderiv_const_smul ((hf.1.differentiable (by simp)) x)]; rfl

namespace Medium

variable (m : Medium)

/-- sqrt(G) grad f -/
def flux (f : X3 → ℂ) (x : X3) : C3 := WithLp.toLp 2 fun l => ∑ j, m.root x l j * par f j x

theorem flux_meas {f : X3 → ℂ} (hf : f ∈ Core) : Measurable (m.flux f) := by
  refine (WithLp.measurable_toLp 2 _).comp (measurable_pi_iff.2 fun l => ?_)
  exact Finset.measurable_sum _ fun j _ => (m.measurable_root l j).mul (par_cont hf j).measurable

/-- |sqrt(G) xi|: the pointwise identity <sqrt(G) xi, sqrt(G) eta> = sum G_ij conj(xi_i) eta_j -/
theorem flux_inner (f g : X3 → ℂ) (x : X3) :
    inner ℂ (m.flux f x) (m.flux g x) = ∑ i, ∑ j, (m.G i j x : ℂ) * conj (par f i x) * par g j x := by
  simp only [← m.root_sum x]
  simp only [flux, PiLp.inner_apply, RCLike.inner_apply, Fin.sum_univ_three, map_add, map_mul]
  ring

theorem bounded_memLp {E : Type*} [NormedAddCommGroup E] [MeasurableSpace E] [BorelSpace E]
    [SecondCountableTopology E] {μ : Measure X3} [IsLocallyFiniteMeasure μ] {g : X3 → E} (hg : Measurable g)
    {R C : ℝ} (h0 : ∀ x, R < ‖x‖ → g x = 0) (hC : ∀ x, ‖x‖ ≤ R → ‖g x‖ ≤ C) : MemLp g 2 μ := by
  have h1 : MemLp ((Metric.closedBall (0 : X3) R).indicator fun _ => C) 2 μ :=
    memLp_indicator_const 2 measurableSet_closedBall C (.inr (isCompact_closedBall _ _).measure_lt_top.ne)
  refine h1.mono hg.aestronglyMeasurable (.of_forall fun x => ?_)
  by_cases hx : ‖x‖ ≤ R
  · rw [indicator_of_mem (by simpa using hx)]
    exact (hC x hx).trans (le_abs_self C)
  · rw [h0 x (not_le.1 hx)]; simp

theorem flux_memLp {f : X3 → ℂ} (hf : f ∈ Core) : MemLp (m.flux f) 2 (volume : Measure X3) := by
  obtain ⟨R, hR⟩ := hf.2.isCompact.isBounded.subset_closedBall (0 : X3)
  obtain ⟨C, hC⟩ := m.G_bdd R
  choose D hD using fun j => (par_supp hf j).exists_bound_of_continuous (par_cont hf j)
  have hz : ∀ x, R < ‖x‖ → ∀ j, par f j x = 0 := fun x hx j => by
    have : x ∉ tsupport f := fun h => by have := hR h; simp at this; linarith
    unfold par
    rw [fderiv_of_notMem_tsupport ℝ this]; rfl
  refine bounded_memLp (m.flux_meas hf) (R := R) (C := ∑ l : Fin 3, ∑ j, Real.sqrt C * D j) (fun x hx => ?_)
    fun x hx => ?_
  · ext l; simp [flux, hz x hx]
  · have h1 : ‖m.flux f x‖ ≤ ∑ l, ‖m.flux f x l‖ := by
      rw [EuclideanSpace.norm_eq]
      refine Real.sqrt_le_iff.2 ⟨by positivity, ?_⟩
      exact Finset.sum_sq_le_sq_sum_of_nonneg fun _ _ => norm_nonneg _
    refine h1.trans (Finset.sum_le_sum fun l _ => ?_)
    change ‖∑ j, m.root x l j * par f j x‖ ≤ _
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun j _ => ?_)
    rw [norm_mul]
    exact mul_le_mul (m.root_bound (hC x hx) l j) (hD j x) (norm_nonneg _) (Real.sqrt_nonneg _)

theorem core_memLp {μ : Measure X3} [IsLocallyFiniteMeasure μ] {f : X3 → ℂ} (hf : f ∈ Core) : MemLp f 2 μ :=
  hf.1.continuous.memLp_of_hasCompactSupport hf.2

/-- f |-> (f, sqrt(G) grad f) -/
def pair : Core →ₗ[ℂ] WithLp 2 (m.HK × F3) where
  toFun f := WithLp.toLp 2 ((core_memLp f.2).toLp f.1, (m.flux_memLp f.2).toLp (m.flux f.1))
  map_add' f g := by
    have h : m.flux (f + g : Core).1 = m.flux f.1 + m.flux g.1 := by
      funext x; ext l
      simp [flux, par_add f.2 g.2, mul_add, Finset.sum_add_distrib]
    simp only [h]
    rfl
  map_smul' c f := by
    have h : m.flux (c • f : Core).1 = c • m.flux f.1 := by
      funext x; ext l
      simp [flux, par_smul f.2, Finset.mul_sum, mul_left_comm]
    simp only [h]
    rfl

/-- THE FORM DOMAIN: the closure of the smooth compactly supported functions in the energy norm -/
def FormDom : Submodule ℂ (WithLp 2 (m.HK × F3)) := (LinearMap.range m.pair).topologicalClosure

instance : CompleteSpace m.FormDom := (Submodule.isClosed_topologicalClosure _).completeSpace_coe

/-- the inclusion of the form domain in L^2(K dx) -/
def J : m.FormDom →L[ℂ] m.HK := (WithLp.fstL 2 ℂ m.HK F3) ∘L m.FormDom.subtypeL

/-- u |-> sqrt(G) grad u -/
def grad : m.FormDom →L[ℂ] F3 := (WithLp.sndL 2 ℂ m.HK F3) ∘L m.FormDom.subtypeL

/-- a core function as an element of the form domain -/
def cl (f : Core) : m.FormDom := ⟨m.pair f, Submodule.le_topologicalClosure _ ⟨f, rfl⟩⟩

theorem inner_split (u v : m.FormDom) : inner ℂ u v = inner ℂ (m.J u) (m.J v) + inner ℂ (m.grad u) (m.grad v) :=
  WithLp.prod_inner_apply _ _

theorem norm_split (u : m.FormDom) : ‖u‖ ^ 2 = ‖m.J u‖ ^ 2 + ‖m.grad u‖ ^ 2 := WithLp.prod_norm_sq_eq_of_L2 _

theorem J_le (u : m.FormDom) : ‖m.J u‖ ≤ ‖u‖ :=
  le_of_sq_le_sq (by rw [m.norm_split]; linarith [sq_nonneg ‖m.grad u‖]) (norm_nonneg _)

theorem J_cl (f : Core) : m.J (m.cl f) = (core_memLp f.2).toLp f.1 := rfl
theorem grad_cl (f : Core) : m.grad (m.cl f) = (m.flux_memLp f.2).toLp (m.flux f.1) := rfl

theorem cl_dense : DenseRange m.cl := by
  intro u
  have hu : (u : WithLp 2 (m.HK × F3)) ∈ closure (range m.pair) := u.2
  rw [mem_closure_iff_seq_limit] at hu ⊢
  obtain ⟨x, hx, hl⟩ := hu
  choose f hf using hx
  refine ⟨fun n => m.cl (f n), fun n => ⟨f n, rfl⟩, ?_⟩
  rw [tendsto_subtype_rng]
  exact hl.congr fun n => (hf n).symm

theorem J_dense : DenseRange m.J := by
  have h := MeasureTheory.Lp.dense_hasCompactSupport_contDiff (F := ℂ) (μ := m.vol) (p := 2) (by simp)
  refine h.mono ?_
  rintro f ⟨g, hfg, hg1, hg2⟩
  refine ⟨m.cl ⟨g, hg2, hg1⟩, ?_⟩
  rw [J_cl]
  exact Lp.ext ((MemLp.coeFn_toLp _).trans hfg.symm)

/-- B1: the inner product of the form domain on core functions, in classical integrals -/
theorem inner_core (f g : Core) : inner ℂ (m.cl f) (m.cl g) =
    (∫ x, (m.K x : ℂ) * (conj (f.1 x) * g.1 x)) +
      (∫ x, ∑ i, ∑ j, (m.G i j x : ℂ) * conj (par f.1 i x) * par g.1 j x) := by
  rw [inner_split, L2.inner_def, L2.inner_def, J_cl, J_cl, grad_cl, grad_cl]
  congr 1
  · rw [m.integral_vol]
    refine integral_congr_ae ?_
    filter_upwards [m.ac1.ae_le (core_memLp (μ := m.vol) f.2).coeFn_toLp,
      m.ac1.ae_le (core_memLp (μ := m.vol) g.2).coeFn_toLp] with x h1 h2
    rw [h1, h2, RCLike.inner_apply, Complex.real_smul]; ring
  · refine integral_congr_ae ?_
    filter_upwards [(m.flux_memLp f.2).coeFn_toLp, (m.flux_memLp g.2).coeFn_toLp] with x h1 h2
    rw [h1, h2, m.flux_inner]

/-! ## B2: the weak equation tested only with smooth compactly supported functions -/

/-- K u_tt = div(G grad u), weakly: for every smooth compactly supported f,
(d/dt) int K conj(f) u_t = - int <sqrt(G) grad f, sqrt(G) grad u> -/
structure WeakPDE (u : ℝ → m.FormDom) (w : ℝ → m.HK) : Prop where
  cont_u : Continuous u
  cont_w : Continuous w
  vel : ∀ t, HasDerivAt (fun s => m.J (u s)) (w t) t
  weak : ∀ f : Core, ∀ t, HasDerivAt (fun s => ∫ x, (m.K x : ℂ) * (conj (f.1 x) * w s x))
    (-∫ x, inner ℂ (m.flux f.1 x) (m.grad (u t) x)) t

theorem pair_J (f : Core) (h : m.HK) : inner ℂ (m.J (m.cl f)) h = ∫ x, (m.K x : ℂ) * (conj (f.1 x) * h x) := by
  rw [L2.inner_def, J_cl, m.integral_vol]
  refine integral_congr_ae ?_
  filter_upwards [m.ac1.ae_le (core_memLp (μ := m.vol) f.2).coeFn_toLp] with x h1
  rw [h1, RCLike.inner_apply, Complex.real_smul]; ring

theorem pair_grad (f : Core) (p : F3) : inner ℂ (m.grad (m.cl f)) p = ∫ x, inner ℂ (m.flux f.1 x) (p x) := by
  rw [L2.inner_def, grad_cl]
  refine integral_congr_ae ?_
  filter_upwards [(m.flux_memLp f.2).coeFn_toLp] with x h1
  rw [h1]

theorem tlu_inner {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] {a : ℕ → E} {b : E} {g : ℝ → E}
    (ha : Tendsto a atTop (𝓝 b)) (hg : Continuous g) :
    TendstoLocallyUniformlyOn (fun n s => inner ℂ (a n) (g s)) (fun s => inner ℂ b (g s)) atTop univ := by
  rw [Metric.tendstoLocallyUniformlyOn_iff]
  intro ε hε x _
  refine ⟨{s | ‖g s‖ < ‖g x‖ + 1}, ?_, ?_⟩
  · rw [nhdsWithin_univ]
    exact hg.norm.continuousAt.eventually (gt_mem_nhds (by linarith))
  have h2 : Tendsto (fun n => ‖a n - b‖ * (‖g x‖ + 1)) atTop (𝓝 0) := by
    simpa using ((ha.sub_const b).norm).mul_const (‖g x‖ + 1)
  filter_upwards [h2.eventually (gt_mem_nhds hε)] with n hn y hy
  rw [dist_comm, dist_eq_norm, ← inner_sub_left]
  refine (norm_inner_le_norm _ _).trans_lt (lt_of_le_of_lt ?_ hn)
  exact mul_le_mul_of_nonneg_left (le_of_lt hy) (norm_nonneg _)

/-- B2: testing with smooth functions is the same as testing with the whole form domain -/
theorem weakPDE_iff (u : ℝ → m.FormDom) (w : ℝ → m.HK) : m.WeakPDE u w ↔ Wave m.J u w := by
  have key : ∀ φ t, inner ℂ φ (u t) - inner ℂ (m.J φ) (m.J (u t)) = inner ℂ (m.grad φ) (m.grad (u t)) := fun φ t => by
    rw [m.inner_split]; ring
  constructor
  · intro h
    refine ⟨h.cont_u, h.cont_w, h.vel, fun φ t => ?_⟩
    rw [key]
    obtain ⟨x, hx, hl⟩ := mem_closure_iff_seq_limit.1 (m.cl_dense φ)
    choose f hf using hx
    have l1 := (m.J.continuous.tendsto φ).comp hl
    have l2 := (m.grad.continuous.tendsto φ).comp hl
    refine hasDerivAt_of_tendstoLocallyUniformlyOn (f := fun n s => inner ℂ (m.J (x n)) (w s))
      (f' := fun n s => -inner ℂ (m.grad (x n)) (m.grad (u s))) (g := fun s => inner ℂ (m.J φ) (w s))
      (g' := fun s => -inner ℂ (m.grad φ) (m.grad (u s))) isOpen_univ
      (tlu_inner l2 (m.grad.continuous.comp h.cont_u)).neg (.of_forall fun n s _ => ?_)
      (fun s _ => l1.inner tendsto_const_nhds) (mem_univ t)
    have := h.weak (f n) s
    simp only [← pair_J, ← pair_grad, hf] at this
    exact this
  · intro h
    refine ⟨h.cont_u, h.cont_w, h.vel, fun f t => ?_⟩
    have := h.weak (m.cl f) t
    rw [key] at this
    simp only [pair_J, pair_grad] at this
    exact this

/-- E(t) = (1/2)(int K |u_t|^2 + int |sqrt(G) grad u|^2) -/
theorem energy_eq (u : ℝ → m.FormDom) (w : ℝ → m.HK) (t : ℝ) :
    energy m.J u w t = (1 / 2) * (‖w t‖ ^ 2 + ‖m.grad (u t)‖ ^ 2) := by
  unfold energy; rw [m.norm_split]; ring

/-- B3: HEALTH OF EVERY MEDIUM WITH G >= 0, MEASURABLE AND LOCALLY BOUNDED. Energy nonnegative and conserved, growth at
most linear, no exponential growth, and the data fix the wave -/
theorem health {u : ℝ → m.FormDom} {w : ℝ → m.HK} (h : m.WeakPDE u w) :
    (∀ t, 0 ≤ energy m.J u w t) ∧ (∀ s t, energy m.J u w s = energy m.J u w t) ∧
    (∀ t, ‖m.J (u t)‖ ≤ ‖m.J (u 0)‖ + Real.sqrt (2 * energy m.J u w 0) * |t|) ∧
    (∀ c lam : ℝ, 0 < c → 0 < lam → ¬ ∀ t : ℝ, 0 ≤ t → c * Real.exp (lam * t) ≤ ‖m.J (u t)‖) ∧
    (∀ u' w', m.WeakPDE u' w' → u 0 = u' 0 → w 0 = w' 0 → u = u' ∧ w = w') := by
  have h' := (m.weakPDE_iff u w).1 h
  exact ⟨energy_nonneg m.J_le u w, energy_conserved h', growth_linear m.J_le h',
    fun c lam hc hl => no_exponential_growth m.J_le h' hc hl,
    fun u' w' k => wave_unique m.J_le h' ((m.weakPDE_iff u' w').1 k)⟩

end Medium

end OPR3

#print axioms OPR3.Medium.inner_core
#print axioms OPR3.Medium.weakPDE_iff
#print axioms OPR3.Medium.J_dense
#print axioms OPR3.Medium.health
