import SOB1.Diag
import SOB1.Trig
import Mathlib.MeasureTheory.Function.L2Space
import Mathlib.MeasureTheory.Integral.Pi
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-!
# SOB1.Box — the box Q = prod_i (0, L_i), its Dirichlet sine modes, and the two orthonormal families

* T1 `phi_orthonormal`: phi_k(x) = prod_i sqrt(2/L_i) sin(k_i pi x_i / L_i) (k_i >= 1) is orthonormal in L^2(Q).
* T2 `grad_orthonormal`: e_k = grad(phi_k)/sqrt(lambda_k) is orthonormal in L^2(Q; R^d),
  lambda_k = pi^2 sum_i (k_i / L_i)^2.
* T3 `phi_face_zero`, `phi_partial`: phi_k vanishes on every face, and its i-th partial derivative is the i-th
  component used in T2 (the classical gradient).
* `lam_ge_lmin`, `lam_sublevel_finite`: lambda_k >= lambda_min = pi^2 sum_i L_i^-2 > 0 and lambda_k -> infinity.
Integrals over Q are reduced to 1-D integrals by Mathlib's `Measure.restrict_pi_pi` and
`integral_fintype_prod_eq_prod` (Fubini for product integrands).
-/

open MeasureTheory Real Set

namespace SOB1

variable {n : ℕ}

/-- points of R^d, d = n + 1 -/
abbrev Pt (n : ℕ) := Fin (n + 1) → ℝ
/-- vectors (field values) -/
abbrev Vec (n : ℕ) := EuclideanSpace ℝ (Fin (n + 1))
/-- mode labels: k_i = m_i + 1 -/
abbrev Mode (n : ℕ) := Fin (n + 1) → ℕ

structure Box (n : ℕ) where
  L : Fin (n + 1) → ℝ
  L_pos : ∀ i, 0 < L i

namespace Box

variable (B : Box n)

/-- the open box -/
def Q : Set (Pt n) := Set.univ.pi fun i => Ioo 0 (B.L i)

/-- the closed box -/
def Qc : Set (Pt n) := Set.univ.pi fun i => Icc 0 (B.L i)

theorem Q_meas : MeasurableSet B.Q := MeasurableSet.univ_pi fun _ => measurableSet_Ioo

theorem Q_sub : B.Q ⊆ B.Qc := Set.pi_mono fun _ _ => Ioo_subset_Icc_self

theorem Qc_compact : IsCompact B.Qc := isCompact_univ_pi fun _ => isCompact_Icc

/-- Lebesgue measure on Q -/
noncomputable def μ : Measure (Pt n) := volume.restrict B.Q

instance : IsFiniteMeasure B.μ :=
  isFiniteMeasure_restrict.2 (ne_of_lt ((measure_mono B.Q_sub).trans_lt B.Qc_compact.measure_lt_top))

theorem μ_eq_pi : B.μ = Measure.pi fun i => (volume : Measure ℝ).restrict (Ioo 0 (B.L i)) := by
  unfold μ Q
  rw [volume_pi, Measure.restrict_pi_pi]

/-- Fubini for product integrands on Q -/
theorem integral_prod (f : Fin (n + 1) → ℝ → ℝ) :
    ∫ x, ∏ i, f i (x i) ∂B.μ = ∏ i, ∫ t in Ioo 0 (B.L i), f i t := by
  rw [μ_eq_pi]; exact integral_fintype_prod_eq_prod f

/-- every continuous function is in L^p(Q) -/
theorem memLp_of_continuous {E : Type*} [NormedAddCommGroup E] {f : Pt n → E} (hf : Continuous f)
    (p : ENNReal) : MemLp f p B.μ := by
  obtain ⟨C, hC⟩ := B.Qc_compact.exists_bound_of_continuousOn hf.continuousOn
  refine MemLp.of_bound hf.aestronglyMeasurable C ?_
  exact (ae_restrict_iff' B.Q_meas).2 (Filter.Eventually.of_forall fun x hx => hC x (B.Q_sub hx))

theorem integrable_of_continuous {f : Pt n → ℝ} (hf : Continuous f) : Integrable f B.μ :=
  memLp_one_iff_integrable.1 (B.memLp_of_continuous hf 1)

/-- the inner product of the L^2 classes of two continuous fields -/
theorem inner_toLp {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {f g : Pt n → E}
    (hf : Continuous f) (hg : Continuous g) :
    inner ℝ ((B.memLp_of_continuous hf 2).toLp f) ((B.memLp_of_continuous hg 2).toLp g)
      = ∫ x, inner ℝ (f x) (g x) ∂B.μ := by
  rw [L2.inner_def]
  refine integral_congr_ae ?_
  filter_upwards [(B.memLp_of_continuous hf 2).coeFn_toLp, (B.memLp_of_continuous hg 2).coeFn_toLp]
    with x h1 h2
  rw [h1, h2]

theorem inner_real (a b : ℝ) : inner ℝ a b = a * b := by
  rw [RCLike.inner_apply, conj_trivial, mul_comm]

/-! ## Modes -/

/-- k_i = m_i + 1 -/
def kk (k : Mode n) (i : Fin (n + 1)) : ℕ := k i + 1

theorem kk_ge (k : Mode n) (i : Fin (n + 1)) : 1 ≤ kk k i := Nat.le_add_left 1 _

theorem kk_inj {k m : Mode n} : (∀ i, kk k i = kk m i) ↔ k = m := by
  constructor
  · intro h; funext i; have := h i; unfold kk at this; omega
  · rintro rfl i; rfl

/-- lambda_k = pi^2 sum_i (k_i / L_i)^2 -/
noncomputable def lam (k : Mode n) : ℝ := π ^ 2 * ∑ i, ((kk k i : ℝ) / B.L i) ^ 2

/-- lambda_min = pi^2 sum_i L_i^-2 -/
noncomputable def lmin : ℝ := π ^ 2 * ∑ i, (1 / B.L i) ^ 2

theorem lmin_pos : 0 < B.lmin := by
  unfold lmin
  have : 0 < ∑ i, (1 / B.L i) ^ 2 :=
    Finset.sum_pos (fun i _ => by have := B.L_pos i; positivity) Finset.univ_nonempty
  have := Real.pi_pos
  positivity

theorem lam_ge_lmin (k : Mode n) : B.lmin ≤ B.lam k := by
  unfold lam lmin
  refine mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun i _ => ?_) (sq_nonneg _)
  have hL := B.L_pos i
  have h1 : (1 : ℝ) ≤ kk k i := by exact_mod_cast kk_ge k i
  apply pow_le_pow_left₀ (by positivity)
  exact div_le_div_of_nonneg_right h1 hL.le

theorem lam_pos (k : Mode n) : 0 < B.lam k := B.lmin_pos.trans_le (B.lam_ge_lmin k)

/-- lambda_k -> infinity: every sublevel set is finite -/
theorem lam_sublevel_finite (M : ℝ) : {k : Mode n | B.lam k ≤ M}.Finite := by
  classical
  set N : ℕ := ⌈M * (∑ i, B.L i ^ 2) / π ^ 2⌉₊
  refine (Set.Finite.pi (t := fun _ : Fin (n + 1) => Set.Iic N) fun _ => Set.finite_Iic N).subset
    fun k hk => ?_
  simp only [Set.mem_ofPred_eq] at hk
  simp only [Set.mem_pi, Set.mem_univ, Set.mem_Iic, forall_const]
  intro i
  have hL := B.L_pos i
  have hpi := Real.pi_pos
  have hi : π ^ 2 * ((kk k i : ℝ) / B.L i) ^ 2 ≤ M := by
    refine le_trans ?_ hk
    unfold lam
    refine mul_le_mul_of_nonneg_left ?_ (sq_nonneg _)
    exact Finset.single_le_sum (f := fun j => ((kk k j : ℝ) / B.L j) ^ 2) (fun j _ => sq_nonneg _)
      (Finset.mem_univ i)
  have hLs : B.L i ^ 2 ≤ ∑ j, B.L j ^ 2 :=
    Finset.single_le_sum (f := fun j => B.L j ^ 2) (fun j _ => sq_nonneg _) (Finset.mem_univ i)
  have hk1 : (k i : ℝ) ≤ (kk k i : ℝ) := by unfold kk; push_cast; linarith
  have hkk : (kk k i : ℝ) ≤ (kk k i : ℝ) ^ 2 := by
    have : (1:ℝ) ≤ kk k i := by exact_mod_cast kk_ge k i
    nlinarith
  have h' : π ^ 2 * (kk k i : ℝ) ^ 2 ≤ M * B.L i ^ 2 := by
    have := hi; rw [div_pow, ← mul_div_assoc, div_le_iff₀ (by positivity)] at this; exact this
  have hsq : (kk k i : ℝ) ^ 2 ≤ M * B.L i ^ 2 / π ^ 2 := by
    rw [le_div_iff₀ (by positivity)]; linarith
  have hM : 0 ≤ M := le_trans (by positivity) hi
  have h2 : M * B.L i ^ 2 / π ^ 2 ≤ M * (∑ j, B.L j ^ 2) / π ^ 2 := by
    apply div_le_div_of_nonneg_right _ (by positivity)
    exact mul_le_mul_of_nonneg_left hLs hM
  have h3 : (k i : ℝ) ≤ N := le_trans (by linarith) (Nat.le_ceil _)
  exact_mod_cast h3

/-- the weights of SOB1.Diag -/
noncomputable def W : Weights (Mode n) where
  lam := B.lam
  lmin := B.lmin
  lmin_pos := B.lmin_pos
  lam_ge := B.lam_ge_lmin

/-! ## 1-D factors and the modes -/

/-- sqrt(2/L) sin(j pi t / L) -/
noncomputable def sf (L : ℝ) (j : ℕ) (t : ℝ) : ℝ := sqrt (2 / L) * sin (j * π * t / L)
/-- sqrt(2/L) cos(j pi t / L) -/
noncomputable def cf (L : ℝ) (j : ℕ) (t : ℝ) : ℝ := sqrt (2 / L) * cos (j * π * t / L)

theorem setInt_eq_interval {L : ℝ} (hL : 0 < L) (f : ℝ → ℝ) :
    ∫ t in Ioo 0 L, f t = ∫ t in (0:ℝ)..L, f t := by
  rw [intervalIntegral.integral_of_le hL.le, integral_Ioc_eq_integral_Ioo]

theorem sf_sf {L : ℝ} (hL : 0 < L) (j l : ℕ) (hj : 1 ≤ j) (hl : 1 ≤ l) :
    ∫ t in Ioo 0 L, sf L j t * sf L l t = if j = l then 1 else 0 := by
  rw [setInt_eq_interval hL]
  have e : (fun t => sf L j t * sf L l t) = fun t => (2 / L) * (sin (j * π * t / L) * sin (l * π * t / L)) := by
    funext t; unfold sf
    rw [show sqrt (2 / L) * sin (j * π * t / L) * (sqrt (2 / L) * sin (l * π * t / L))
      = (sqrt (2 / L) * sqrt (2 / L)) * (sin (j * π * t / L) * sin (l * π * t / L)) by ring,
      Real.mul_self_sqrt (by positivity)]
  rw [e, intervalIntegral.integral_const_mul, integral_sin_sin hL j l hj hl]
  split_ifs
  · field_simp
  · simp

theorem cf_cf {L : ℝ} (hL : 0 < L) (j l : ℕ) (hj : 1 ≤ j) (hl : 1 ≤ l) :
    ∫ t in Ioo 0 L, cf L j t * cf L l t = if j = l then 1 else 0 := by
  rw [setInt_eq_interval hL]
  have e : (fun t => cf L j t * cf L l t) = fun t => (2 / L) * (cos (j * π * t / L) * cos (l * π * t / L)) := by
    funext t; unfold cf
    rw [show sqrt (2 / L) * cos (j * π * t / L) * (sqrt (2 / L) * cos (l * π * t / L))
      = (sqrt (2 / L) * sqrt (2 / L)) * (cos (j * π * t / L) * cos (l * π * t / L)) by ring,
      Real.mul_self_sqrt (by positivity)]
  rw [e, intervalIntegral.integral_const_mul, integral_cos_cos hL j l hj hl]
  split_ifs
  · field_simp
  · simp

theorem prod_ite_eq (k m : Mode n) :
    (∏ i, if kk k i = kk m i then (1 : ℝ) else 0) = if k = m then 1 else 0 := by
  split_ifs with h
  · subst h; simp
  · have : ∃ i, kk k i ≠ kk m i := by
      by_contra hc; push Not at hc; exact h (kk_inj.1 hc)
    obtain ⟨i, hi⟩ := this
    exact Finset.prod_eq_zero (Finset.mem_univ i) (ite_eq_right_iff.mpr fun h => absurd h hi)

/-- the Dirichlet sine mode phi_k -/
noncomputable def phi (k : Mode n) (x : Pt n) : ℝ := ∏ i, sf (B.L i) (kk k i) (x i)

theorem phi_continuous (k : Mode n) : Continuous (B.phi k) := by
  unfold phi sf; fun_prop

/-- T1: THE SINE MODES ARE ORTHONORMAL IN L^2(Q) (as integrals) -/
theorem phi_inner (k m : Mode n) : ∫ x, B.phi k x * B.phi m x ∂B.μ = if k = m then 1 else 0 := by
  have e : (fun x => B.phi k x * B.phi m x)
      = fun x => ∏ i, (fun i t => sf (B.L i) (kk k i) t * sf (B.L i) (kk m i) t) i (x i) := by
    funext x; unfold phi; rw [← Finset.prod_mul_distrib]
  rw [e]
  refine (B.integral_prod (fun i t => sf (B.L i) (kk k i) t * sf (B.L i) (kk m i) t)).trans ?_
  rw [← prod_ite_eq]
  exact Finset.prod_congr rfl fun i _ => sf_sf (B.L_pos i) _ _ (kk_ge k i) (kk_ge m i)

/-- the L^2 class of phi_k -/
noncomputable def phiL (k : Mode n) : Lp ℝ 2 B.μ := (B.memLp_of_continuous (B.phi_continuous k) 2).toLp _

/-- T1 `phi_orthonormal` -/
theorem phi_orthonormal : Orthonormal ℝ B.phiL := by
  rw [orthonormal_iff_ite]
  intro k m
  unfold phiL
  rw [B.inner_toLp (B.phi_continuous k) (B.phi_continuous m)]
  simp only [inner_real]
  exact B.phi_inner k m

/-! ## The gradient family (T2) -/

/-- the j-th 1-D factor of the i-th gradient component of phi_k -/
noncomputable def fac (k : Mode n) (i j : Fin (n + 1)) (t : ℝ) : ℝ :=
  if j = i then cf (B.L j) (kk k j) t else sf (B.L j) (kk k j) t

/-- k_i pi / L_i -/
noncomputable def ck (k : Mode n) (i : Fin (n + 1)) : ℝ := (kk k i : ℝ) * π / B.L i

/-- the i-th partial derivative of phi_k -/
noncomputable def dphi (k : Mode n) (i : Fin (n + 1)) (x : Pt n) : ℝ := B.ck k i * ∏ j, B.fac k i j (x j)

theorem fac_continuous (k : Mode n) (i j : Fin (n + 1)) : Continuous (B.fac k i j) := by
  unfold fac; split_ifs
  · unfold cf; fun_prop
  · unfold sf; fun_prop

theorem dphi_continuous (k : Mode n) (i : Fin (n + 1)) : Continuous (B.dphi k i) :=
  continuous_const.mul (continuous_finsetProd _ fun j _ => (B.fac_continuous k i j).comp (continuous_apply j))

/-- e_k = grad(phi_k)/sqrt(lambda_k), as a field Q -> R^d -/
noncomputable def evec (k : Mode n) (x : Pt n) : Vec n :=
  WithLp.toLp 2 (fun i => B.dphi k i x / sqrt (B.lam k))

theorem evec_continuous (k : Mode n) : Continuous (B.evec k) := by
  unfold evec
  refine (PiLp.continuous_toLp 2 _).comp (continuous_pi fun i => ?_)
  exact (B.dphi_continuous k i).div_const _

theorem fac_int (k m : Mode n) (i j : Fin (n + 1)) :
    ∫ t in Ioo 0 (B.L j), B.fac k i j t * B.fac m i j t = if kk k j = kk m j then 1 else 0 := by
  unfold fac
  by_cases h : j = i
  · simp only [if_pos h]; exact cf_cf (B.L_pos j) _ _ (kk_ge k j) (kk_ge m j)
  · simp only [if_neg h]; exact sf_sf (B.L_pos j) _ _ (kk_ge k j) (kk_ge m j)

theorem fac_prod_int (k m : Mode n) (i : Fin (n + 1)) :
    ∫ x, ∏ j, (B.fac k i j (x j) * B.fac m i j (x j)) ∂B.μ = if k = m then 1 else 0 := by
  refine (B.integral_prod (fun j t => B.fac k i j t * B.fac m i j t)).trans ?_
  rw [← prod_ite_eq]
  exact Finset.prod_congr rfl fun j _ => B.fac_int k m i j

theorem evec_inner_pt (k m : Mode n) (x : Pt n) :
    inner ℝ (B.evec k x) (B.evec m x) = ∑ i, (B.ck k i * B.ck m i / (sqrt (B.lam k) * sqrt (B.lam m))) *
      ∏ j, (B.fac k i j (x j) * B.fac m i j (x j)) := by
  unfold evec
  rw [PiLp.inner_apply]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp only [inner_real, dphi, Finset.prod_mul_distrib]
  field_simp

theorem sum_ck_sq (k : Mode n) : ∑ i, B.ck k i * B.ck k i = B.lam k := by
  unfold ck lam
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  have := B.L_pos i
  field_simp

/-- T2: THE GRADIENT FAMILY IS ORTHONORMAL (as integrals) -/
theorem grad_inner (k m : Mode n) :
    ∫ x, inner ℝ (B.evec k x) (B.evec m x) ∂B.μ = if k = m then 1 else 0 := by
  simp_rw [B.evec_inner_pt k m]
  have hint : ∀ i ∈ Finset.univ, Integrable (fun x : Pt n => B.ck k i * B.ck m i / (sqrt (B.lam k) *
      sqrt (B.lam m)) * ∏ j, (B.fac k i j (x j) * B.fac m i j (x j))) B.μ := fun i _ =>
    B.integrable_of_continuous (continuous_const.mul
      (continuous_finsetProd _ fun j _ => ((B.fac_continuous k i j).comp (continuous_apply j)).mul
        ((B.fac_continuous m i j).comp (continuous_apply j))))
  rw [integral_finsetSum _ hint]
  simp_rw [integral_const_mul, B.fac_prod_int k m]
  split_ifs with h
  · subst h
    simp only [mul_one]
    rw [← Finset.sum_div, B.sum_ck_sq, Real.mul_self_sqrt (B.lam_pos k).le, div_self (B.lam_pos k).ne']
  · simp

/-- the L^2 class of e_k -/
noncomputable def gradL (k : Mode n) : Lp (Vec n) 2 B.μ :=
  (B.memLp_of_continuous (B.evec_continuous k) 2).toLp _

/-- T2 `grad_orthonormal` -/
theorem grad_orthonormal : Orthonormal ℝ B.gradL := by
  rw [orthonormal_iff_ite]
  intro k m
  unfold gradL
  rw [B.inner_toLp (B.evec_continuous k) (B.evec_continuous m)]
  exact B.grad_inner k m

/-! ## The classical link (T3) -/

theorem sf_zero (L : ℝ) (j : ℕ) : sf L j 0 = 0 := by simp [sf]

theorem sf_L {L : ℝ} (hL : 0 < L) (j : ℕ) : sf L j L = 0 := by
  unfold sf
  rw [show (j : ℝ) * π * L / L = j * π by field_simp, Real.sin_nat_mul_pi, mul_zero]

/-- T3a: phi_k vanishes on every face of the box -/
theorem phi_face_zero (k : Mode n) (x : Pt n) (i : Fin (n + 1)) (hx : x i = 0 ∨ x i = B.L i) :
    B.phi k x = 0 := by
  unfold phi
  refine Finset.prod_eq_zero (Finset.mem_univ i) ?_
  rcases hx with h | h
  · rw [h, sf_zero]
  · rw [h, sf_L (B.L_pos i)]

theorem sf_hasDeriv (L : ℝ) (j : ℕ) (t : ℝ) :
    HasDerivAt (sf L j) ((j : ℝ) * π / L * cf L j t) t := by
  unfold sf cf
  have h1 : HasDerivAt (fun s : ℝ => (j : ℝ) * π * s / L) ((j : ℝ) * π * 1 / L) t :=
    ((hasDerivAt_id t).const_mul ((j : ℝ) * π)).div_const L
  have h2 := (h1.sin).const_mul (sqrt (2 / L))
  refine h2.congr_deriv ?_
  ring

/-- T3b: the i-th partial derivative of phi_k is the i-th gradient component used in T2 -/
theorem phi_partial (k : Mode n) (x : Pt n) (i : Fin (n + 1)) :
    HasDerivAt (fun t => B.phi k (Function.update x i t)) (B.dphi k i x) (x i) := by
  classical
  set C : ℝ := ∏ j ∈ Finset.univ.erase i, sf (B.L j) (kk k j) (x j)
  have e : (fun t => B.phi k (Function.update x i t)) = fun t => sf (B.L i) (kk k i) t * C := by
    funext t
    unfold phi
    rw [← Finset.mul_prod_erase Finset.univ _ (Finset.mem_univ i), Function.update_self]
    congr 1
    refine Finset.prod_congr rfl fun j hj => ?_
    rw [Function.update_of_ne (Finset.ne_of_mem_erase hj)]
  rw [e]
  have hd := (sf_hasDeriv (B.L i) (kk k i) (x i)).mul_const C
  refine hd.congr_deriv ?_
  unfold dphi ck
  rw [← Finset.mul_prod_erase Finset.univ _ (Finset.mem_univ i)]
  have hfi : B.fac k i i (x i) = cf (B.L i) (kk k i) (x i) := by unfold fac; rw [if_pos rfl]
  have hfj : ∏ j ∈ Finset.univ.erase i, B.fac k i j (x j) = C := by
    refine Finset.prod_congr rfl fun j hj => ?_
    unfold fac; rw [if_neg (Finset.ne_of_mem_erase hj)]
  rw [hfi, hfj]; ring

end Box

end SOB1
