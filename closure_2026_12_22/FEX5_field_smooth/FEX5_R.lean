import FEX5_Statement
import Mathlib

/-! FEX5, part R: the flux through spheres (F4) and its version for weak derivatives (F5).
Route: integration by parts with the compactly supported functions Psi(|x|^2) V_i - Theta_i, where Theta_i is radial with slope 2 Psi'(|x|^2) c_i(|x|) x,
gives the identity with V replaced by V - c(|x|) at once. Cauchy-Schwarz and the sphere gap finish the smooth case.
The weak case is a limit: every term is quadratic in the derivatives with continuous coefficients on a compact ball. -/
noncomputable section
open MeasureTheory Metric Filter Topology Set
open scoped ContDiff ENNReal
namespace FEX5.R
open Astra63.Gap (Space)

lemma pd_cont {φ : Space → ℝ} (h : ContDiff ℝ 1 φ) (v : Space) : Continuous fun x => fderiv ℝ φ x v :=
  (h.continuous_fderiv one_ne_zero).clm_apply continuous_const

/-- partial derivatives may be exchanged under the integral -/
lemma swap {φ h : Space → ℝ} (hφ : ContDiff ℝ ∞ φ) (hh : ContDiff ℝ 1 h) (hc : HasCompactSupport h) (a b : Space) :
    (∫ x, fderiv ℝ h x a * fderiv ℝ φ x b) = ∫ x, fderiv ℝ h x b * fderiv ℝ φ x a := by
  have h1 : ∀ v : Space, ContDiff ℝ 1 fun x => fderiv ℝ φ x v := fun v =>
    (hφ.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const
  have hc' : ∀ v : Space, HasCompactSupport fun x => fderiv ℝ h x v := fun v => hc.fderiv_apply (𝕜 := ℝ) v
  have key : ∀ v w : Space, (∫ x, fderiv ℝ h x v * fderiv ℝ φ x w) = - ∫ x, h x * fderiv ℝ (fun y => fderiv ℝ φ y w) x v := by
    intro v w
    rw [integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (f := h) (g := fun y => fderiv ℝ φ y w) (v := v), neg_neg]
    · exact ((pd_cont hh v).mul (h1 w).continuous).integrable_of_hasCompactSupport (hc' v).mul_right
    · exact (hh.continuous.mul (pd_cont (h1 w) v)).integrable_of_hasCompactSupport hc.mul_right
    · exact (hh.continuous.mul (h1 w).continuous).integrable_of_hasCompactSupport hc.mul_right
    · exact fun x _ => hh.differentiable one_ne_zero x
    · exact fun x _ => (h1 w).differentiable one_ne_zero x
  rw [key, key]
  congr 1
  refine integral_congr_ae (Eventually.of_forall fun x => ?_)
  have hd : DifferentiableAt ℝ (fderiv ℝ φ) x := (hφ.fderiv_right (m := 1) (by norm_num)).differentiable one_ne_zero x
  have e1 : ∀ v w : Space, fderiv ℝ (fun y => fderiv ℝ φ y w) x v = fderiv ℝ (fderiv ℝ φ) x v w := by
    intro v w
    rw [fderiv_clm_apply hd (differentiableAt_const _)]
    simp
  have hs : IsSymmSndFDerivAt ℝ φ x := (hφ.contDiffAt (x := x)).isSymmSndFDerivAt (by simp)
  simp only [e1]
  rw [hs.eq a b]

lemma ncont (g : ℝ → ℝ) (hg : Continuous g) : Continuous fun x : Space => g (‖x‖ ^ 2) := by fun_prop

lemma cs {g : ℝ → ℝ} {R : ℝ} (h0 : ∀ t, R ≤ t → g t = 0) {F : Space → ℝ} (hF : ∀ x, g (‖x‖ ^ 2) = 0 → F x = 0) : HasCompactSupport F := by
  refine HasCompactSupport.of_support_subset_isCompact (isCompact_closedBall (0:Space) (|R| + 1)) fun x hx => ?_
  by_contra hn
  apply hx
  apply hF; apply h0
  simp only [mem_closedBall, dist_zero_right, not_le] at hn
  have := le_abs_self R; have := abs_nonneg R
  nlinarith

/-- a radial function with a prescribed radial slope -/
lemma radial {g : ℝ → ℝ} {R : ℝ} (hg : Continuous g) (h0 : ∀ t, R ≤ t → g t = 0) :
    ∃ Θ : Space → ℝ, ContDiff ℝ 1 Θ ∧ HasCompactSupport Θ ∧ ∀ x v, fderiv ℝ Θ x v = g (‖x‖ ^ 2) * (2 * inner ℝ x v) := by
  let H : ℝ → ℝ := fun u => ∫ t in R..u, g t
  have hd : ∀ u, HasDerivAt H (g u) u := fun u => (hg.integral_hasStrictDerivAt R u).hasDerivAt
  have hH : ContDiff ℝ 1 H := by
    rw [contDiff_one_iff_deriv]
    refine ⟨fun u => (hd u).differentiableAt, ?_⟩
    have : deriv H = g := funext fun u => (hd u).deriv
    rw [this]; exact hg
  have hz : ∀ t, R ≤ t → H t = 0 := by
    intro t ht
    have : ∫ s in R..t, g s = ∫ s in R..t, (0:ℝ) := intervalIntegral.integral_congr fun s hs => by
      rw [uIcc_of_le ht] at hs; exact h0 s hs.1
    simp [H, this]
  refine ⟨fun x => H (‖x‖ ^ 2), hH.comp (contDiff_norm_sq ℝ), cs hz fun x h => h, fun x v => ?_⟩
  have := (hd (‖x‖ ^ 2)).comp_hasFDerivAt x (hasStrictFDerivAt_norm_sq x).hasFDerivAt
  have e2 : fderiv ℝ (fun x : Space => H (‖x‖ ^ 2)) x = _ := this.fderiv
  rw [e2]; simp

lemma jac_apply {V : Space → Space} (hV : ContDiff ℝ ∞ V) (x : Space) (i j : Fin 3) :
    jac V x i j = fderiv ℝ (fun y => V y j) x (e i) := by
  have h := ((EuclideanSpace.proj (𝕜 := ℝ) j).hasFDerivAt.comp x ((hV.differentiable (by simp)) x).hasFDerivAt).fderiv
  have h2 : fderiv ℝ (fun y => V y j) x = _ := h
  rw [h2]; rfl

lemma comp_smooth {V : Space → Space} (hV : ContDiff ℝ ∞ V) (j : Fin 3) : ContDiff ℝ ∞ fun y => V y j :=
  (EuclideanSpace.proj (𝕜 := ℝ) j).contDiff.comp hV

lemma inner_e (x : Space) (i : Fin 3) : inner ℝ x (e i) = x i := by simp [e, EuclideanSpace.inner_single_right]

lemma normal_apply (p : Mat) (y : Space) (k : Fin 3) : normal p y k = ∑ j, p k j * y j := by
  simp [normal, e, PiLp.inner_apply, Fin.sum_univ_three]
  fin_cases k <;> simp <;> ring

lemma along_apply (p : Mat) (y : Space) (k : Fin 3) : along p y k = ∑ i, y i * p i k := by
  simp [along]

lemma nsq (y : Space) : ‖y‖ ^ 2 = ∑ i, y i ^ 2 := by
  simp [EuclideanSpace.norm_sq_eq]

/-- the integral identity, with the free radial constants c -/
lemma ident {V : Space → Space} (hV : ContDiff ℝ ∞ V) {Ψ : ℝ → ℝ} {R : ℝ} (hΨ : ContDiff ℝ ∞ Ψ) (h0 : ∀ t, R ≤ t → Ψ t = 0)
    (h1 : ∀ t, R ≤ t → deriv Ψ t = 0) {c : Fin 3 → ℝ → ℝ} (hc : ∀ i, Continuous (c i)) :
    (∫ x : Space, (Ψ (‖x‖ ^ 2) * (tr2 (jac V x) - dv (jac V x) ^ 2) +
      2 * deriv Ψ (‖x‖ ^ 2) * ∑ i, (V x i - c i ‖x‖) * (normal (jac V x) x - dv (jac V x) • x) i)) = 0 := by
  have hdc : Continuous (deriv Ψ) := hΨ.continuous_deriv (by simp)
  have hr : ∀ i, ∃ Θ : Space → ℝ, ContDiff ℝ 1 Θ ∧ HasCompactSupport Θ ∧
      ∀ x v, fderiv ℝ Θ x v = (deriv Ψ (‖x‖ ^ 2) * c i (√(‖x‖ ^ 2))) * (2 * inner ℝ x v) := fun i =>
    radial (g := fun t => deriv Ψ t * c i (√t)) (R := R) (hdc.mul ((hc i).comp Real.continuous_sqrt)) fun t ht => by simp [h1 t ht]
  choose Θ hΘ hΘc hΘd using hr
  have hχ : ContDiff ℝ 1 fun x : Space => Ψ (‖x‖ ^ 2) := (hΨ.of_le (by simp)).comp (contDiff_norm_sq ℝ)
  have hχc : HasCompactSupport fun x : Space => Ψ (‖x‖ ^ 2) := cs h0 fun x h => h
  have hχd : ∀ x v : Space, fderiv ℝ (fun x : Space => Ψ (‖x‖ ^ 2)) x v = deriv Ψ (‖x‖ ^ 2) * (2 * inner ℝ x v) := by
    intro x v
    have := ((hΨ.differentiable (by simp)) (‖x‖ ^ 2)).hasDerivAt.comp_hasFDerivAt x (hasStrictFDerivAt_norm_sq x).hasFDerivAt
    have e2 : fderiv ℝ (fun x : Space => Ψ (‖x‖ ^ 2)) x = _ := this.fderiv
    rw [e2]; simp
  have hV1 : ∀ i, ContDiff ℝ 1 fun x => V x i := fun i => (comp_smooth hV i).of_le (by simp)
  let h : Fin 3 → Space → ℝ := fun i x => Ψ (‖x‖ ^ 2) * V x i - Θ i x
  have hh : ∀ i, ContDiff ℝ 1 (h i) := fun i => (hχ.mul (hV1 i)).sub (hΘ i)
  have hhc : ∀ i, HasCompactSupport (h i) := fun i => hχc.mul_right.sub (hΘc i)
  have hhd : ∀ i x v, fderiv ℝ (h i) x v = Ψ (‖x‖ ^ 2) * fderiv ℝ (fun y => V y i) x v
      + (V x i - c i ‖x‖) * (deriv Ψ (‖x‖ ^ 2) * (2 * inner ℝ x v)) := by
    intro i x v
    have a1 := (hχ.differentiable one_ne_zero) x
    have a2 := (hV1 i).differentiable one_ne_zero x
    have a3 := (hΘ i).differentiable one_ne_zero x
    have : fderiv ℝ (h i) x = _ := ((a1.hasFDerivAt.mul a2.hasFDerivAt).sub a3.hasFDerivAt).fderiv
    rw [this]
    simp only [sub_apply, add_apply, smul_apply, smul_eq_mul, hχd, hΘd,
      Real.sqrt_sq (norm_nonneg x)]
    ring
  have hi : ∀ i j a b, Integrable (fun x => fderiv ℝ (h i) x (e a) * fderiv ℝ (fun y => V y j) x (e b)) := fun i j a b =>
    ((pd_cont (hh i) _).mul (pd_cont (hV1 j) _)).integrable_of_hasCompactSupport ((hhc i).fderiv_apply (𝕜 := ℝ) (e a)).mul_right
  have hs : ∀ i j, (∫ x, (fderiv ℝ (h i) x (e j) * fderiv ℝ (fun y => V y j) x (e i)
      - fderiv ℝ (h i) x (e i) * fderiv ℝ (fun y => V y j) x (e j))) = 0 := by
    intro i j
    rw [integral_sub (hi _ _ _ _) (hi _ _ _ _), swap (comp_smooth hV j) (hh i) (hhc i), sub_self]
  have ht : (∫ x, ∑ i, ∑ j, (fderiv ℝ (h i) x (e j) * fderiv ℝ (fun y => V y j) x (e i)
      - fderiv ℝ (h i) x (e i) * fderiv ℝ (fun y => V y j) x (e j))) = 0 := by
    have hi2 : ∀ i j, Integrable (fun x => fderiv ℝ (h i) x (e j) * fderiv ℝ (fun y => V y j) x (e i)
      - fderiv ℝ (h i) x (e i) * fderiv ℝ (fun y => V y j) x (e j)) := fun i j => (hi _ _ _ _).sub (hi _ _ _ _)
    rw [integral_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => hi2 i j]
    refine Finset.sum_eq_zero fun i _ => ?_
    rw [integral_finsetSum _ fun j _ => hi2 i j]
    exact Finset.sum_eq_zero fun j _ => hs i j
  rw [← ht]
  refine integral_congr_ae (Eventually.of_forall fun x => ?_)
  simp only [hhd, ← jac_apply hV, inner_e, tr2, dv, PiLp.sub_apply, PiLp.smul_apply, smul_eq_mul, normal_apply, Fin.sum_univ_three]
  ring

/-! ### the smooth case -/

lemma deriv_zero {Ψ : ℝ → ℝ} {R : ℝ} (h0 : ∀ t, R ≤ t → Ψ t = 0) {t : ℝ} (ht : R < t) : deriv Ψ t = 0 := by
  have : Ψ =ᶠ[𝓝 t] fun _ => 0 := by
    filter_upwards [Ioi_mem_nhds ht] with s hs using h0 s (le_of_lt hs)
  rw [this.deriv_eq]; simp

lemma grad_apply (f : Space → ℝ) (x : Space) (i : Fin 3) : gradient f x i = fderiv ℝ f x (e i) := by
  rw [← inner_e, gradient, InnerProductSpace.toDual_symm_apply]

lemma jac_cont {V : Space → Space} (hV : ContDiff ℝ ∞ V) (i : Fin 3) : Continuous fun x => jac V x i :=
  (hV.continuous_fderiv (by simp)).clm_apply continuous_const

/-- the smooth inequality around the origin -/
lemma atZero (hS : SphereGap) {V : Space → Space} (hV : ContDiff ℝ ∞ V) {Ψ : ℝ → ℝ} {R : ℝ} (hΨ : ContDiff ℝ ∞ Ψ) (h0 : ∀ t, R ≤ t → Ψ t = 0) :
    (∫ x : Space, Ψ (‖x‖ ^ 2) * (tr2 (jac V x) - dv (jac V x) ^ 2)) ≤ 17 / 20 * ∫ x : Space, |deriv Ψ (‖x‖ ^ 2)| *
      (‖x‖ ^ 2 * hs (jac V x) - ‖along (jac V x) x‖ ^ 2 + ‖normal (jac V x) x - dv (jac V x) • x‖ ^ 2) := by
  have h1 : ∀ t, R + 1 ≤ t → deriv Ψ t = 0 := fun t ht => deriv_zero h0 (by linarith)
  have h0' : ∀ t, R + 1 ≤ t → Ψ t = 0 := fun t ht => h0 t (by linarith)
  have hdc : Continuous (deriv Ψ) := hΨ.continuous_deriv (by simp)
  choose c hc hgap using fun i => hS (fun x => V x i) (comp_smooth hV i)
  have hid := ident hV hΨ h0' h1 hc
  have hj := jac_cont hV
  have hje : ∀ i j, Continuous fun x => jac V x i j := fun i j => (EuclideanSpace.proj (𝕜 := ℝ) j).continuous.comp (hj i)
  have hVc : ∀ i, Continuous fun x => V x i := fun i => (comp_smooth hV i).continuous
  have hxc : ∀ i, Continuous fun x : Space => x i := fun i => (EuclideanSpace.proj (𝕜 := ℝ) i).continuous
  have hΨc := hΨ.continuous
  let q : ℝ → ℝ := fun t => |deriv Ψ t|
  have hq : Continuous q := hdc.abs
  have hq0 : ∀ t, R + 1 ≤ t → q t = 0 := fun t ht => by simp [q, h1 t ht]
  have cT : Continuous fun x => tr2 (jac V x) - dv (jac V x) ^ 2 := by unfold tr2 dv; fun_prop
  have cN : Continuous fun x => normal (jac V x) x - dv (jac V x) • x := by unfold normal dv; fun_prop
  have cNi : ∀ i, Continuous fun x => (normal (jac V x) x - dv (jac V x) • x) i := fun i => (EuclideanSpace.proj (𝕜 := ℝ) i).continuous.comp cN
  have cL : Continuous fun x : Space => ∑ i, (V x i - c i ‖x‖) * (normal (jac V x) x - dv (jac V x) • x) i :=
    continuous_finsetSum _ fun i _ => ((hVc i).sub ((hc i).comp continuous_norm)).mul (cNi i)
  have cG : ∀ i, Continuous fun x : Space => gradient (fun y => V y i) x := by
    intro i
    exact (InnerProductSpace.toDual ℝ Space).symm.continuous.comp ((comp_smooth hV i).continuous_fderiv (by simp))
  have iq : ∀ {F : Space → ℝ}, Continuous F → Integrable fun x => q (‖x‖ ^ 2) * F x := fun hF =>
    ((ncont q hq).mul hF).integrable_of_hasCompactSupport (cs hq0 fun x h => by simp [h])
  have iF : Integrable fun x : Space => Ψ (‖x‖ ^ 2) * (tr2 (jac V x) - dv (jac V x) ^ 2) :=
    ((ncont Ψ hΨc).mul cT).integrable_of_hasCompactSupport (cs h0' fun x h => by simp [h])
  have iB : Integrable fun x : Space => 2 * deriv Ψ (‖x‖ ^ 2) * ∑ i, (V x i - c i ‖x‖) * (normal (jac V x) x - dv (jac V x) • x) i :=
    ((continuous_const.mul (ncont _ hdc)).mul cL).integrable_of_hasCompactSupport (cs h1 fun x h => by simp [h])
  have i1 : ∀ i, Integrable fun x : Space => q (‖x‖ ^ 2) * (V x i - c i ‖x‖) ^ 2 := fun i =>
    iq (((hVc i).sub ((hc i).comp continuous_norm)).pow 2)
  have i2 : Integrable fun x : Space => q (‖x‖ ^ 2) * ‖normal (jac V x) x - dv (jac V x) • x‖ ^ 2 := iq (cN.norm.pow 2)
  have i3 : ∀ i, Integrable fun x : Space => q (‖x‖ ^ 2) * (‖x‖ ^ 2 * ‖gradient (fun y => V y i) x‖ ^ 2 - inner ℝ x (gradient (fun y => V y i) x) ^ 2) :=
    fun i => iq (((continuous_norm.pow 2).mul ((cG i).norm.pow 2)).sub ((continuous_id.inner (cG i)).pow 2))
  have s1 : (∫ x : Space, Ψ (‖x‖ ^ 2) * (tr2 (jac V x) - dv (jac V x) ^ 2)) ≤
      ∫ x : Space, ((Ψ (‖x‖ ^ 2) * (tr2 (jac V x) - dv (jac V x) ^ 2) +
        2 * deriv Ψ (‖x‖ ^ 2) * ∑ i, (V x i - c i ‖x‖) * (normal (jac V x) x - dv (jac V x) • x) i) +
        (20 / 17 * (∑ i, q (‖x‖ ^ 2) * (V x i - c i ‖x‖) ^ 2) + 17 / 20 * (q (‖x‖ ^ 2) * ‖normal (jac V x) x - dv (jac V x) • x‖ ^ 2))) := by
    refine integral_mono iF ((iF.add iB).add (((integrable_finsetSum _ fun i _ => i1 i).const_mul _).add (i2.const_mul _))) fun x => ?_
    dsimp only
    rw [nsq (normal (jac V x) x - dv (jac V x) • x), add_assoc]
    refine le_add_of_nonneg_right ?_
    generalize normal (jac V x) x - dv (jac V x) • x = N
    have key : ∀ d a b : ℝ, 0 ≤ 2 * d * (a * b) + (20 / 17 * (|d| * a ^ 2) + 17 / 20 * (|d| * b ^ 2)) := by
      intro d a b
      rcases abs_cases d with ⟨h, h'⟩ | ⟨h, h'⟩ <;> rw [h]
      · nlinarith [mul_nonneg h' (sq_nonneg (20 * a + 17 * b))]
      · nlinarith [mul_nonneg (neg_nonneg.2 h'.le) (sq_nonneg (20 * a - 17 * b))]
    have k0 := key (deriv Ψ (‖x‖ ^ 2)) (V x 0 - c 0 ‖x‖) (N 0)
    have k1 := key (deriv Ψ (‖x‖ ^ 2)) (V x 1 - c 1 ‖x‖) (N 1)
    have k2 := key (deriv Ψ (‖x‖ ^ 2)) (V x 2 - c 2 ‖x‖) (N 2)
    simp only [Fin.sum_univ_three, q]
    linarith
  have s2 : (∫ x : Space, ((Ψ (‖x‖ ^ 2) * (tr2 (jac V x) - dv (jac V x) ^ 2) +
        2 * deriv Ψ (‖x‖ ^ 2) * ∑ i, (V x i - c i ‖x‖) * (normal (jac V x) x - dv (jac V x) • x) i) +
        (20 / 17 * (∑ i, q (‖x‖ ^ 2) * (V x i - c i ‖x‖) ^ 2) + 17 / 20 * (q (‖x‖ ^ 2) * ‖normal (jac V x) x - dv (jac V x) • x‖ ^ 2)))) =
      20 / 17 * (∑ i, ∫ x : Space, q (‖x‖ ^ 2) * (V x i - c i ‖x‖) ^ 2) + 17 / 20 * ∫ x : Space, q (‖x‖ ^ 2) * ‖normal (jac V x) x - dv (jac V x) • x‖ ^ 2 := by
    have j1 : Integrable fun x : Space => Ψ (‖x‖ ^ 2) * (tr2 (jac V x) - dv (jac V x) ^ 2) +
        2 * deriv Ψ (‖x‖ ^ 2) * ∑ i, (V x i - c i ‖x‖) * (normal (jac V x) x - dv (jac V x) • x) i := iF.add iB
    have j2 : Integrable fun x : Space => 20 / 17 * (∑ i, q (‖x‖ ^ 2) * (V x i - c i ‖x‖) ^ 2) :=
      (integrable_finsetSum _ fun i _ => i1 i).const_mul _
    have j3 : Integrable fun x : Space => 17 / 20 * (q (‖x‖ ^ 2) * ‖normal (jac V x) x - dv (jac V x) • x‖ ^ 2) := i2.const_mul _
    have j4 : Integrable fun x : Space => 20 / 17 * (∑ i, q (‖x‖ ^ 2) * (V x i - c i ‖x‖) ^ 2) +
        17 / 20 * (q (‖x‖ ^ 2) * ‖normal (jac V x) x - dv (jac V x) • x‖ ^ 2) := j2.add j3
    rw [integral_add j1 j4, hid, zero_add, integral_add j2 j3, integral_const_mul, integral_const_mul,
      integral_finsetSum _ fun i _ => i1 i]
  have s3 : (∫ x : Space, |deriv Ψ (‖x‖ ^ 2)| *
      (‖x‖ ^ 2 * hs (jac V x) - ‖along (jac V x) x‖ ^ 2 + ‖normal (jac V x) x - dv (jac V x) • x‖ ^ 2)) =
      (∑ i, ∫ x : Space, q (‖x‖ ^ 2) * (‖x‖ ^ 2 * ‖gradient (fun y => V y i) x‖ ^ 2 - inner ℝ x (gradient (fun y => V y i) x) ^ 2)) +
      ∫ x : Space, q (‖x‖ ^ 2) * ‖normal (jac V x) x - dv (jac V x) • x‖ ^ 2 := by
    rw [← integral_finsetSum _ fun i _ => i3 i, ← integral_add (integrable_finsetSum _ fun i _ => i3 i) i2]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    have e1 : ∀ i, ‖gradient (fun y => V y i) x‖ ^ 2 = ∑ j, jac V x j i ^ 2 := by
      intro i; rw [nsq]; simp only [grad_apply, ← jac_apply hV]
    have e2 : ∀ i, inner ℝ x (gradient (fun y => V y i) x) = ∑ j, x j * jac V x j i := by
      intro i; rw [real_inner_comm, PiLp.inner_apply]
      simp only [grad_apply, ← jac_apply hV, Fin.sum_univ_three]; simp
    simp only [e1, e2, hs]
    simp only [nsq (along _ _), nsq (jac V x _), along_apply, Fin.sum_univ_three, q]
    ring
  rw [s3]
  refine s1.trans (s2.le.trans ?_)
  have hg : ∀ i, _ := fun i => hgap i q hq (fun t => abs_nonneg _) ⟨R + 1, hq0⟩
  have := Finset.sum_le_sum fun i (_ : i ∈ Finset.univ) => hg i
  rw [← Finset.mul_sum] at this
  linarith

theorem _root_.FEX5.radialFluxSmooth (hS : FEX5.SphereGap) : FEX5.RadialFluxSmooth := by
  intro V hV z ρ Ψ hΨ h0
  have hW : ContDiff ℝ ∞ fun x => V (x + z) := hV.comp (contDiff_id.add contDiff_const)
  have h := atZero hS hW hΨ h0
  have hj : ∀ x, jac (fun x => V (x + z)) x = jac V (x + z) := by
    intro x; ext1 i; simp only [jac]; rw [fderiv_comp_add_right]
  simp only [hj] at h
  rw [← integral_add_right_eq_self _ z, ← integral_add_right_eq_self (fun x => |deriv Ψ (‖x - z‖ ^ 2)| * _) z]
  simpa only [add_sub_cancel_right] using h

/-! ### the weak case -/

/-- products converge when both factors converge in mean square -/
lemma pair2 {μ : Measure Space} {u v : ℕ → Space → ℝ} {w h : Space → ℝ} (hu : ∀ n, MemLp (u n) 2 μ) (hv : ∀ n, MemLp (v n) 2 μ)
    (hw : MemLp w 2 μ) (hh : MemLp h 2 μ) (h1 : Tendsto (fun n => eLpNorm (u n - w) 2 μ) atTop (𝓝 0))
    (h2 : Tendsto (fun n => eLpNorm (v n - h) 2 μ) atTop (𝓝 0)) :
    Tendsto (fun n => ∫ x, u n x * v n x ∂μ) atTop (𝓝 (∫ x, w x * h x ∂μ)) := by
  have t1 := (Lp.tendsto_Lp_iff_tendsto_eLpNorm'' u hu w hw).2 h1
  have t2 := (Lp.tendsto_Lp_iff_tendsto_eLpNorm'' v hv h hh).2 h2
  have key : ∀ {a b : Space → ℝ} (ha : MemLp a 2 μ) (hb : MemLp b 2 μ), inner ℝ (ha.toLp a) (hb.toLp b) = ∫ x, a x * b x ∂μ := by
    intro a b ha hb
    rw [L2.inner_def]
    refine integral_congr_ae ?_
    filter_upwards [ha.coeFn_toLp, hb.coeFn_toLp] with x h1 h2
    rw [h1, h2]; simp [mul_comm]
  have := t1.inner (𝕜 := ℝ) t2
  simpa only [key] using this

def Conv (μ : Measure Space) (Pn : ℕ → Space → Mat) (P : Space → Mat) : Prop :=
  ∀ i, Tendsto (fun n => eLpNorm (fun x => Pn n x i - P x i) 2 μ) atTop (𝓝 0)
def Mem (μ : Measure Space) (P : Space → Mat) : Prop := ∀ i, MemLp (fun x => P x i) 2 μ

/-- quadratic expressions whose integrals over A pass to the limit, with any continuous weight -/
def Nice (A : Set Space) (Q : Space → Mat → ℝ) : Prop := ∀ k : Space → ℝ, Continuous k →
  (∀ P, Mem (volume.restrict A) P → Integrable (fun x => k x * Q x (P x)) (volume.restrict A)) ∧
  ∀ Pn P, (∀ n, Mem (volume.restrict A) (Pn n)) → Mem (volume.restrict A) P → Conv (volume.restrict A) Pn P →
    Tendsto (fun n => ∫ x in A, k x * Q x (Pn n x)) atTop (𝓝 (∫ x in A, k x * Q x (P x)))

lemma mem_c {μ : Measure Space} {P : Space → Mat} (h : Mem μ P) (i j : Fin 3) : MemLp (fun x => P x i j) 2 μ :=
  (EuclideanSpace.proj (𝕜 := ℝ) j).comp_memLp' (h i)

lemma nice_base {A : Set Space} (hA : IsCompact A) (i j a b : Fin 3) : Nice A fun _ p => p i j * p a b := by
  intro k hk
  obtain ⟨M, hM⟩ := hA.exists_bound_of_continuousOn hk.continuousOn
  have hM0 : ∀ᵐ x ∂volume.restrict A, ‖k x‖ ≤ M := (ae_restrict_iff' hA.measurableSet).2 (Eventually.of_forall hM)
  have mk : ∀ {w : Space → ℝ}, MemLp w 2 (volume.restrict A) → MemLp (fun x => k x * w x) 2 (volume.restrict A) := by
    intro w hw
    refine hw.of_le_mul (c := M) (hk.aestronglyMeasurable.mul hw.1) ?_
    filter_upwards [hM0] with x hx
    rw [norm_mul]; exact mul_le_mul_of_nonneg_right hx (norm_nonneg _)
  refine ⟨fun P hP => ?_, fun Pn P hn hP hc => ?_⟩
  · have h := (mk (mem_c hP i j)).integrable_mul (mem_c hP a b)
    exact h.congr (Eventually.of_forall fun x => mul_assoc _ _ _)
  · have h2 : ∀ i j : Fin 3, Tendsto (fun n => eLpNorm ((fun x => Pn n x i j) - fun x => P x i j) 2 (volume.restrict A)) atTop (𝓝 0) := by
      intro i j
      refine tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds (hc i) (fun _ => zero_le) fun n => ?_
      exact eLpNorm_mono fun x => PiLp.norm_apply_le (Pn n x i - P x i) j
    have h1 : Tendsto (fun n => eLpNorm ((fun x => k x * Pn n x i j) - fun x => k x * P x i j) 2 (volume.restrict A)) atTop (𝓝 0) := by
      have hb := ENNReal.Tendsto.const_mul (a := ENNReal.ofReal M) (h2 i j) (Or.inr ENNReal.ofReal_ne_top)
      rw [mul_zero] at hb
      refine tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds hb (fun _ => zero_le) fun n => ?_
      refine eLpNorm_le_mul_eLpNorm_of_ae_le_mul ?_ 2
      filter_upwards [hM0] with x hx
      simp only [Pi.sub_apply, ← mul_sub]
      rw [norm_mul]; exact mul_le_mul_of_nonneg_right hx (norm_nonneg _)
    simpa only [mul_assoc] using pair2 (fun n => mk (mem_c (hn n) i j)) (fun n => mem_c (hn n) a b) (mk (mem_c hP i j)) (mem_c hP a b) h1 (h2 a b)

lemma nice_mul {A : Set Space} {Q : Space → Mat → ℝ} (h : Nice A Q) {m : Space → ℝ} (hm : Continuous m) : Nice A fun x p => m x * Q x p := by
  intro k hk
  simpa only [mul_assoc] using h (fun x => k x * m x) (hk.mul hm)

lemma nice_sum {A : Set Space} {Q : Fin 3 → Space → Mat → ℝ} (h : ∀ i, Nice A (Q i)) : Nice A fun x p => ∑ i, Q i x p := by
  intro k hk
  simp only [Finset.mul_sum]
  refine ⟨fun P hP => integrable_finsetSum _ fun i _ => (h i k hk).1 P hP, fun Pn P hn hP hc => ?_⟩
  rw [integral_finsetSum _ fun i _ => (h i k hk).1 P hP]
  have : ∀ n, (∫ x in A, ∑ i, k x * Q i x (Pn n x)) = ∑ i, ∫ x in A, k x * Q i x (Pn n x) := fun n =>
    integral_finsetSum _ fun i _ => (h i k hk).1 _ (hn n)
  simp only [this]
  exact tendsto_finsetSum _ fun i _ => (h i k hk).2 Pn P hn hP hc

lemma nice_add {A : Set Space} {Q S : Space → Mat → ℝ} (h : Nice A Q) (h' : Nice A S) : Nice A fun x p => Q x p + S x p := by
  intro k hk
  simp only [mul_add]
  refine ⟨fun P hP => ((h k hk).1 P hP).add ((h' k hk).1 P hP), fun Pn P hn hP hc => ?_⟩
  rw [integral_add ((h k hk).1 P hP) ((h' k hk).1 P hP)]
  have : ∀ n, (∫ x in A, (k x * Q x (Pn n x) + k x * S x (Pn n x))) = (∫ x in A, k x * Q x (Pn n x)) + ∫ x in A, k x * S x (Pn n x) := fun n =>
    integral_add ((h k hk).1 _ (hn n)) ((h' k hk).1 _ (hn n))
  simp only [this]
  exact ((h k hk).2 Pn P hn hP hc).add ((h' k hk).2 Pn P hn hP hc)

lemma nice_left {A : Set Space} (hA : IsCompact A) : Nice A fun _ p => tr2 p - dv p ^ 2 := by
  have h : Nice A fun x p => ∑ i, ∑ j, (p i j * p j i + (-1 : ℝ) * (p i i * p j j)) :=
    nice_sum fun i => nice_sum fun j => nice_add (nice_base hA i j j i) (nice_mul (nice_base hA i i j j) continuous_const)
  convert h using 3 with x p
  simp only [tr2, dv, Fin.sum_univ_three]; ring

lemma nice_right {A : Set Space} (hA : IsCompact A) (z : Space) : Nice A fun x p =>
    ‖x - z‖ ^ 2 * hs p - ‖along p (x - z)‖ ^ 2 + ‖normal p (x - z) - dv p • (x - z)‖ ^ 2 := by
  have hy : ∀ i, Continuous fun x : Space => (x - z) i := fun i => (EuclideanSpace.proj (𝕜 := ℝ) i).continuous.comp (continuous_id.sub continuous_const)
  have h : Nice A fun x p => ∑ k, ∑ i, ∑ j, ((((x - z) i ^ 2 * (p j k * p j k) + (-((x - z) i * (x - z) j)) * (p i k * p j k))
      + ((x - z) i * (x - z) j) * (p k i * p k j)) + ((-2 * ((x - z) i * (x - z) k)) * (p k i * p j j) + ((x - z) k ^ 2) * (p i i * p j j))) :=
    nice_sum fun k => nice_sum fun i => nice_sum fun j =>
      nice_add (nice_add (nice_add (nice_mul (nice_base hA j k j k) ((hy i).pow 2)) (nice_mul (nice_base hA i k j k) ((hy i).mul (hy j)).neg))
        (nice_mul (nice_base hA k i k j) ((hy i).mul (hy j))))
        (nice_add (nice_mul (nice_base hA k i j j) (continuous_const.mul ((hy i).mul (hy k)))) (nice_mul (nice_base hA i i j j) ((hy k).pow 2)))
  convert h using 3 with x p
  generalize x - z = y
  simp only [hs, nsq, along_apply, PiLp.sub_apply, PiLp.smul_apply, smul_eq_mul, normal_apply, dv, Fin.sum_univ_three]; ring

lemma small {μ : Measure Space} {f : ℕ → Space → Space} (hf : ∀ n, MemLp (f n) 2 μ) (h : ∀ n : ℕ, (∫ x, ‖f n x‖ ^ 2 ∂μ) < 1 / ((n:ℝ) + 1)) :
    Tendsto (fun n => eLpNorm (f n) 2 μ) atTop (𝓝 0) := by
  have h1 : Tendsto (fun n => ∫ x, ‖f n x‖ ^ 2 ∂μ) atTop (𝓝 0) :=
    squeeze_zero (fun n => integral_nonneg fun x => sq_nonneg _) (fun n => (h n).le) tendsto_one_div_add_atTop_nhds_zero_nat
  have h2 : ∀ n, eLpNorm (f n) 2 μ = ENNReal.ofReal (√(∫ x, ‖f n x‖ ^ 2 ∂μ)) := by
    intro n
    rw [(hf n).eLpNorm_eq_integral_rpow_norm (by norm_num) (by norm_num), Real.sqrt_eq_rpow]
    simp
  simp only [h2]
  have := ENNReal.tendsto_ofReal ((Real.continuous_sqrt.tendsto 0).comp h1)
  simpa using this

theorem _root_.FEX5.radialFlux (hR : FEX5.RadialFluxSmooth) (hP : FEX5.SmoothPair) : FEX5.RadialFlux := by
  intro U V P hU hS z ρ Ψ hρ hzU hΨ h0
  have hA : IsCompact (closedBall z ρ) := isCompact_closedBall z ρ
  have hmem : Mem (volume.restrict (closedBall z ρ)) P := fun i => (hS.memP i).mono_measure (Measure.restrict_mono hzU le_rfl)
  choose W hW _ hW2 using fun n : ℕ => hP U V P hU hS (closedBall z ρ) hA hzU (1 / ((n:ℝ) + 1)) Nat.one_div_pos_of_nat
  have hWm : ∀ n, Mem (volume.restrict (closedBall z ρ)) (jac (W n)) := by
    intro n i
    obtain ⟨M, hM⟩ := hA.exists_bound_of_continuousOn (jac_cont (hW n) i).continuousOn
    have : IsFiniteMeasure (volume.restrict (closedBall z ρ)) := ⟨by simpa using hA.measure_lt_top (μ := (volume : Measure Space))⟩
    exact MemLp.of_bound (jac_cont (hW n) i).aestronglyMeasurable M ((ae_restrict_iff' hA.measurableSet).2 (Eventually.of_forall hM))
  have hconv : Conv (volume.restrict (closedBall z ρ)) (fun n => jac (W n)) P := fun i =>
    small (fun n => (hWm n i).sub (hmem i)) fun n => hW2 n i
  have out : ∀ x, x ∉ closedBall z ρ → ρ ^ 2 < ‖x - z‖ ^ 2 := by
    intro x hx
    rw [mem_closedBall, dist_eq_norm, not_le] at hx
    nlinarith
  have hy : Continuous fun x : Space => ‖x - z‖ ^ 2 := by fun_prop
  have eL : ∀ T : Space → Mat, (∫ x, Ψ (‖x - z‖ ^ 2) * (tr2 (T x) - dv (T x) ^ 2)) =
      ∫ x in closedBall z ρ, Ψ (‖x - z‖ ^ 2) * (tr2 (T x) - dv (T x) ^ 2) := fun T =>
    (setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => by rw [h0 _ (out x hx).le, zero_mul]).symm
  have eR : ∀ T : Space → Mat, (∫ x, |deriv Ψ (‖x - z‖ ^ 2)| *
      (‖x - z‖ ^ 2 * hs (T x) - ‖along (T x) (x - z)‖ ^ 2 + ‖normal (T x) (x - z) - dv (T x) • (x - z)‖ ^ 2)) =
      ∫ x in closedBall z ρ, |deriv Ψ (‖x - z‖ ^ 2)| *
      (‖x - z‖ ^ 2 * hs (T x) - ‖along (T x) (x - z)‖ ^ 2 + ‖normal (T x) (x - z) - dv (T x) • (x - z)‖ ^ 2) := fun T =>
    (setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => by rw [deriv_zero h0 (out x hx), abs_zero, zero_mul]).symm
  have tL := (nice_left hA (fun x => Ψ (‖x - z‖ ^ 2)) (hΨ.continuous.comp hy)).2 _ P hWm hmem hconv
  have tR := (nice_right hA z (fun x => |deriv Ψ (‖x - z‖ ^ 2)|) ((hΨ.continuous_deriv (by simp)).comp hy).abs).2 _ P hWm hmem hconv
  rw [eL, eR]
  refine le_of_tendsto_of_tendsto' tL (tR.const_mul (17 / 20)) fun n => ?_
  have := hR (W n) (hW n) z ρ Ψ hΨ h0
  rwa [eL (jac (W n)), eR (jac (W n))] at this

end FEX5.R

#print axioms FEX5.radialFluxSmooth
#print axioms FEX5.radialFlux
