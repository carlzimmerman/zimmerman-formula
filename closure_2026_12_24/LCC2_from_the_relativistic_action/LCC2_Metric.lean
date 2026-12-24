import LCC2_Statement
/-! Slopes of the inverse and of the volume of a metric, and what the slopes of Christoffel's symbols add up to. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC2
open LCC1

lemma inv_entry (A : Tab) (a b : Fin 4) : A⁻¹ a b = A.det⁻¹ * (A.updateRow b (Pi.single a 1)).det := by
  rw [Matrix.inv_def, Matrix.smul_apply, Ring.inverse_eq_inv', Matrix.adjugate_apply, smul_eq_mul]

section smooth
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {g : E → Tab} {x : E}

lemma cd_det {n : WithTop ℕ∞} (h : ∀ a b, ContDiffAt ℝ n (fun z => g z a b) x) : ContDiffAt ℝ n (fun z => (g z).det) x := by
  simp only [Matrix.det_apply']
  exact ContDiffAt.sum fun s _ => contDiffAt_const.mul (contDiffAt_prod fun i _ => h _ _)

lemma cd_inv {n : WithTop ℕ∞} (h : ∀ a b, ContDiffAt ℝ n (fun z => g z a b) x) (d : (g x).det ≠ 0) (a b : Fin 4) :
    ContDiffAt ℝ n (fun z => (g z)⁻¹ a b) x := by
  simp only [inv_entry]
  refine ((cd_det h).inv d).mul (cd_det fun i j => ?_)
  by_cases e : i = b
  · subst e; simp only [Matrix.updateRow_self]; exact contDiffAt_const
  · simp only [Matrix.updateRow_ne e]; exact h i j

omit [NormedSpace ℝ E] in
lemma near_det (h : ∀ a b, ContinuousAt (fun z => g z a b) x) (d : (g x).det ≠ 0) : ∀ᶠ z in 𝓝 x, (g z).det ≠ 0 := by
  have : ContinuousAt (fun z => (g z).det) x := by
    simp only [Matrix.det_apply']
    exact tendsto_finsetSum _ fun s _ => tendsto_const_nhds.mul (tendsto_finsetProd _ fun i _ => h _ _)
  exact this.eventually_ne d

lemma d_inv (h : ∀ a b, ContDiffAt ℝ 1 (fun z => g z a b) x) (d : (g x).det ≠ 0) (v : E) (a b : Fin 4) :
    fderiv ℝ (fun z => (g z)⁻¹ a b) x v = -∑ i, ∑ j, (g x)⁻¹ a i * fderiv ℝ (fun z => g z i j) x v * (g x)⁻¹ j b := by
  let K : Tab := fun i j => fderiv ℝ (fun z => g z i j) x v
  let J : Tab := fun i j => fderiv ℝ (fun z => (g z)⁻¹ i j) x v
  have hg : ∀ i j, DifferentiableAt ℝ (fun z => g z i j) x := fun i j => (h i j).differentiableAt (by simp)
  have hI : ∀ i j, DifferentiableAt ℝ (fun z => (g z)⁻¹ i j) x := fun i j => (cd_inv h d i j).differentiableAt (by simp)
  have key : K * (g x)⁻¹ + g x * J = 0 := by
    ext i j
    have e : (fun z => ∑ l, g z i l * (g z)⁻¹ l j) =ᶠ[𝓝 x] fun _ => (1 : Tab) i j := by
      filter_upwards [near_det (fun a b => (h a b).continuousAt) d] with z hz
      rw [← Matrix.mul_apply, Matrix.mul_nonsing_inv _ (isUnit_iff_ne_zero.2 hz)]
    have e' : fderiv ℝ (fun z => ∑ l, g z i l * (g z)⁻¹ l j) x v = 0 := by rw [e.fderiv_eq]; simp
    have s : HasFDerivAt (fun z => ∑ l, g z i l * (g z)⁻¹ l j)
        (∑ l, (g x i l • fderiv ℝ (fun z => (g z)⁻¹ l j) x + (g x)⁻¹ l j • fderiv ℝ (fun z => g z i l) x)) x :=
      HasFDerivAt.fun_sum fun l _ => (hg i l).hasFDerivAt.mul (hI l j).hasFDerivAt
    rw [s.fderiv] at e'
    simp only [Matrix.add_apply, Matrix.mul_apply, Matrix.zero_apply, ← Finset.sum_add_distrib]
    rw [← e', _root_.sum_apply]
    refine Finset.sum_congr rfl fun l _ => ?_
    simp only [add_apply, smul_apply, smul_eq_mul, K, J]; ring
  have u : IsUnit (g x).det := isUnit_iff_ne_zero.2 d
  have : J = -((g x)⁻¹ * K * (g x)⁻¹) := by
    have := congrArg ((g x)⁻¹ * ·) (eq_neg_of_add_eq_zero_right key)
    simp only [← Matrix.mul_assoc, Matrix.nonsing_inv_mul _ u, Matrix.one_mul, Matrix.mul_neg] at this
    exact this
  have := congrFun (congrFun this a) b
  change J a b = _
  have m : ((g x)⁻¹ * K * (g x)⁻¹) a b = ∑ j, ∑ i, (g x)⁻¹ a i * K i j * (g x)⁻¹ j b := by
    simp only [Matrix.mul_apply, Finset.sum_mul]
  rw [this, Matrix.neg_apply, m, Finset.sum_comm]

/-- the determinant along a line -/
lemma det_line (A K : Tab) (d : A.det ≠ 0) : HasDerivAt (fun t : ℝ => (A + t • K).det) (A.det * ∑ a, ∑ b, A⁻¹ a b * K b a) 0 := by
  have u : IsUnit A.det := isUnit_iff_ne_zero.2 d
  let p := (Matrix.det (1 + (Polynomial.X : Polynomial ℝ) • (A⁻¹ * K).map Polynomial.C)).divX.divX
  have e : (fun t : ℝ => (A + t • K).det) = fun t => A.det * (1 + (A⁻¹ * K).trace * t + p.eval t * t ^ 2) := by
    funext t
    rw [← Matrix.det_one_add_smul, ← Matrix.det_mul, Matrix.mul_add, Matrix.mul_one, Matrix.mul_smul, ← Matrix.mul_assoc, Matrix.mul_nonsing_inv _ u, Matrix.one_mul]
  have t : (A⁻¹ * K).trace = ∑ a, ∑ b, A⁻¹ a b * K b a := by simp [Matrix.trace, Matrix.mul_apply]
  rw [e, ← t]
  have h1 : HasDerivAt (fun t : ℝ => 1 + (A⁻¹ * K).trace * t + p.eval t * t ^ 2) ((A⁻¹ * K).trace * 1 + (p.derivative.eval 0 * 0 ^ 2 + p.eval 0 * ((2 : ℕ) * 0 ^ (2 - 1) * 1))) 0 := by
    have := ((hasDerivAt_id (0 : ℝ)).const_mul (A⁻¹ * K).trace).const_add 1
    exact this.add ((p.hasDerivAt 0).mul ((hasDerivAt_id (0 : ℝ)).fun_pow 2))
  simpa using h1.const_mul A.det

lemma det_diff : Differentiable ℝ fun A : Fin 4 → Fin 4 → ℝ => Matrix.det (Matrix.of A) := by
  have : ContDiff ℝ 1 fun A : Fin 4 → Fin 4 → ℝ => Matrix.det (Matrix.of A) := contDiff_iff_contDiffAt.2 fun A =>
    cd_det (g := fun A : Fin 4 → Fin 4 → ℝ => Matrix.of A) fun a b => (contDiff_apply_apply ℝ ℝ a b).contDiffAt
  exact this.differentiable (by simp)

lemma diff_det (h : ∀ a b, DifferentiableAt ℝ (fun z => g z a b) x) : DifferentiableAt ℝ (fun z => (g z).det) x := by
  have hk : DifferentiableAt ℝ (fun z => (fun a b => g z a b : Fin 4 → Fin 4 → ℝ)) x :=
    differentiableAt_pi.2 fun a => differentiableAt_pi.2 fun b => h a b
  exact (det_diff _).comp x hk

lemma d_det (h : ∀ a b, DifferentiableAt ℝ (fun z => g z a b) x) (d : (g x).det ≠ 0) (v : E) :
    fderiv ℝ (fun z => (g z).det) x v = (g x).det * ∑ a, ∑ b, (g x)⁻¹ a b * fderiv ℝ (fun z => g z b a) x v := by
  let F : (Fin 4 → Fin 4 → ℝ) → ℝ := fun A => Matrix.det (Matrix.of A)
  have hF : Differentiable ℝ F := det_diff
  let k : E → Fin 4 → Fin 4 → ℝ := fun z a b => g z a b
  have hk : HasFDerivAt k (ContinuousLinearMap.pi fun a => ContinuousLinearMap.pi fun b => fderiv ℝ (fun z => g z a b) x) x :=
    hasFDerivAt_pi.2 fun a => hasFDerivAt_pi.2 fun b => (h a b).hasFDerivAt
  have c1 := ((hF (k x)).hasFDerivAt.comp x hk).fderiv
  let K : Fin 4 → Fin 4 → ℝ := fun a b => fderiv ℝ (fun z => g z a b) x v
  have c2 : fderiv ℝ (fun z => (g z).det) x v = fderiv ℝ F (k x) K := by
    change fderiv ℝ (F ∘ k) x v = _
    rw [c1]; rfl
  have c3 : HasDerivAt (fun t : ℝ => F (k x + t • K)) (fderiv ℝ F (k x) K) 0 := by
    have l : HasDerivAt (fun t : ℝ => k x + t • K) K 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const K).const_add (k x)
    have z : k x + (0 : ℝ) • K = k x := by simp
    have := (hF (k x)).hasFDerivAt
    rw [← z] at this
    have := this.comp_hasDerivAt (0 : ℝ) l
    rwa [z] at this
  rw [c2]; exact c3.unique (det_line (g x) (Matrix.of K) d)

lemma d_vol (h : ∀ a b, DifferentiableAt ℝ (fun z => g z a b) x) (d : (g x).det < 0) (v : E) :
    HasFDerivAt (fun z => vol (g z)) (fderiv ℝ (fun z => vol (g z)) x) x ∧
    fderiv ℝ (fun z => vol (g z)) x v = vol (g x) * (1 / 2 * ∑ a, ∑ b, (g x)⁻¹ a b * fderiv ℝ (fun z => g z b a) x v) := by
  have dd := diff_det h
  have h1 := dd.hasFDerivAt.neg.sqrt (by simpa using d.ne)
  refine ⟨h1.differentiableAt.hasFDerivAt, ?_⟩
  have : fderiv ℝ (fun z => vol (g z)) x = _ := h1.fderiv
  rw [this]
  have p : 0 < -(g x).det := by linarith
  have s := Real.mul_self_sqrt p.le
  have q := Real.sqrt_pos.2 p
  simp only [smul_apply, neg_apply, smul_eq_mul, d_det h d.ne v, vol]
  generalize ∑ a, ∑ b, (g x)⁻¹ a b * fderiv ℝ (fun z => g z b a) x v = T
  have : (g x).det = -(√(-(g x).det) * √(-(g x).det)) := by rw [s]; ring
  generalize √(-(g x).det) = r at *
  rw [this]; field_simp
end smooth

/-! ### index work -/
section index
variable {I : Tab} {k : Slopes}

lemma inv_symm {g : Tab} (h : g.IsSymm) (a b : Fin 4) : g⁻¹ a b = g⁻¹ b a := by
  have : (g⁻¹).IsSymm := by unfold Matrix.IsSymm; rw [Matrix.transpose_nonsing_inv, h.eq]
  exact this.apply b a

lemma gam_symm {g : Tab} (h : ∀ c a b, k c a b = k c b a) (c a b : Fin 4) : Gam g k c a b = Gam g k c b a := by
  unfold Gam; congr 1; refine Finset.sum_congr rfl fun d _ => ?_
  rw [h d a b]; ring

lemma gam_trace {g : Tab} (hg : g.IsSymm) (h : ∀ c a b, k c a b = k c b a) (c : Fin 4) :
    ∑ b, Gam g k b b c = 1 / 2 * ∑ a, ∑ b, g⁻¹ a b * k c b a := by
  have : ∑ b, ∑ d, g⁻¹ b d * (k b d c - k d b c) = 0 := by
    have e : ∑ b, ∑ d, g⁻¹ b d * (k b d c - k d b c) = -∑ b, ∑ d, g⁻¹ b d * (k b d c - k d b c) := by
      conv_lhs => rw [Finset.sum_comm]
      simp only [← Finset.sum_neg_distrib]
      refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
      rw [inv_symm hg b a]; ring
    linarith
  unfold Gam
  rw [← Finset.mul_sum]; congr 1
  rw [← add_zero (∑ a, ∑ b, g⁻¹ a b * k c b a), ← this, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun b _ => by ring

lemma gam_dinv {g : Tab} (hg : g.IsSymm) (h : ∀ c a b, k c a b = k c b a) (c a b : Fin 4) :
    dinv g k c a b = -∑ f, (g⁻¹ b f * Gam g k a c f + g⁻¹ a f * Gam g k b c f) := by
  unfold dinv; congr 1
  have e1 : ∑ f, g⁻¹ b f * Gam g k a c f = ∑ d, ∑ f, 1 / 2 * (g⁻¹ a d * g⁻¹ b f * (k c d f + k f d c - k d c f)) := by
    rw [Finset.sum_comm]; refine Finset.sum_congr rfl fun f _ => ?_
    unfold Gam; rw [Finset.mul_sum, Finset.mul_sum]; exact Finset.sum_congr rfl fun d _ => by ring
  have e2 : ∑ f, g⁻¹ a f * Gam g k b c f = ∑ d, ∑ f, 1 / 2 * (g⁻¹ a d * g⁻¹ b f * (k c f d + k d f c - k f c d)) := by
    refine Finset.sum_congr rfl fun f _ => ?_
    unfold Gam; rw [Finset.mul_sum, Finset.mul_sum]; exact Finset.sum_congr rfl fun d _ => by ring
  rw [Finset.sum_add_distrib, e1, e2, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun d _ => ?_
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun f _ => ?_
  rw [h c f d, h d f c, h f d c, inv_symm hg b f]; ring

end index
end LCC2
