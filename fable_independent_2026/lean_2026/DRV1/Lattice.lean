import ELV1.FormB3
import Mathlib.Analysis.InnerProductSpace.Convex
import Mathlib.Analysis.Normed.Module.FiniteDimension

/-!
# DRV1 addendum A8: discrete AQUAL (the direct method on a lattice)

Lane DRV1, addendum A8 (criteria FROZEN_CRITERIA_A8.md, origin 2d47089dd5). Form B's action is AQUAL (A7). The
lattice functional, with u in R^N (interior unknowns; Dirichlet data in the offsets g_k):
  E(u) = sum_k w_k f(|G_k u + g_k|) + <c, u>,   f(t) = F(t^2) = t^2 - 2 t + 2 log(1 + t),
G_k : R^N -> R^d linear (cell or face gradients divided by a0), w_k > 0 (volume times a0^2/(8 pi G)), c the cell
masses. `Poinc`: no nonzero u has all lattice gradients zero (the discrete Dirichlet Poincare condition).
* L1 `fB_strictConvexOn`, `fB_strictMonoOn` (f' = 2 t^2/(1 + t)), `fB_linear` (superlinear growth), `fB_eq_Fabs`.
* L2 `mid_le`, `mid_lt`: v -> h(|v|) is midpoint convex, strictly at v != w (Euclidean norm strictly convex).
* L3 `poinc_bound`, `latE_coercive` (E(u) >= |u| - D), `latE_exists`: a global minimiser exists (compactness of a
  closed ball in R^N).
* L4 `latE_unique`: at most one minimiser (strict convexity + strict monotonicity of the profile + Poinc);
  `formB_lattice_existsUnique`: exactly one, for form B's f.
* L5 `formB_lattice_EL`: the minimiser satisfies sum_k 2 w_k mu(|v_k|) <v_k, G_k z> + <c, z> = 0 for every z
  (ELV1's Fabs / FdB carry the derivative through nulls).
NOT CLOSED BY THIS (the continuum residual): H^1 (Sobolev) spaces with trace / Dirichlet data, the Poincare
inequality, weak lower semicontinuity of the convex integrand, Rellich compactness, and lattice-to-continuum
convergence of the minimisers (a mesh-uniform Poincare constant). None is in Mathlib.
-/

open Set Filter Topology

namespace DRV1.LAT

open DRV1

/-- form B's radial profile f(t) = F(t^2) = t^2 - 2 t + 2 log(1 + t) -/
noncomputable def fB (t : ℝ) : ℝ := t ^ 2 - 2 * t + 2 * Real.log (1 + t)

theorem fB_hasDeriv {t : ℝ} (ht : -1 < t) : HasDerivAt fB (2 * t - 2 + 2 / (1 + t)) t := by
  have h1 : (1 + t) ≠ 0 := by linarith
  have hl : HasDerivAt (fun s => Real.log (1 + s)) (1 / (1 + t)) t := by
    have := ((hasDerivAt_id t).const_add 1).log h1
    simpa using this
  have h2 : HasDerivAt (fun s : ℝ => s ^ 2) (2 * t) t := by simpa using hasDerivAt_pow 2 t
  have h3 : HasDerivAt (fun s : ℝ => 2 * s) 2 t := by simpa using (hasDerivAt_id t).const_mul (2 : ℝ)
  show HasDerivAt (fun s => s ^ 2 - 2 * s + 2 * Real.log (1 + s)) _ t
  exact ((h2.sub h3).add (hl.const_mul 2)).congr_deriv (by ring)

theorem fB_continuousOn : ContinuousOn fB (Ici 0) := fun t ht =>
  (fB_hasDeriv (by simp at ht; linarith)).continuousAt.continuousWithinAt

theorem fB_deriv_pos {t : ℝ} (ht : 0 < t) : 0 < 2 * t - 2 + 2 / (1 + t) := by
  have h : 2 * t - 2 + 2 / (1 + t) = 2 * t ^ 2 / (1 + t) := by field_simp; ring
  rw [h]; positivity

theorem fB_strictMonoOn : StrictMonoOn fB (Ici 0) := by
  refine strictMonoOn_of_deriv_pos (convex_Ici 0) fB_continuousOn (fun t ht => ?_)
  rw [interior_Ici] at ht
  rw [(fB_hasDeriv (by simp at ht; linarith)).deriv]
  exact fB_deriv_pos ht

theorem fB_strictConvexOn : StrictConvexOn ℝ (Ici 0) fB := by
  refine StrictMonoOn.strictConvexOn_of_deriv (convex_Ici 0) fB_continuousOn ?_
  rw [interior_Ici]
  intro a ha b hb hab
  simp only [mem_Ioi] at ha hb
  rw [(fB_hasDeriv (by linarith)).deriv, (fB_hasDeriv (by linarith)).deriv]
  have h1 : 0 < 1 + a := by linarith
  have h2 : 0 < 1 + b := by linarith
  have : 2 / (1 + a) - 2 / (1 + b) = 2 * (b - a) / ((1 + a) * (1 + b)) := by field_simp; ring
  have h3 : 2 * (b - a) / ((1 + a) * (1 + b)) < 2 * (b - a) := by
    rw [div_lt_iff₀ (by positivity)]
    nlinarith [mul_pos (sub_pos.2 hab) (by positivity : (0:ℝ) < a + b + a * b)]
  linarith

theorem fB_zero : fB 0 = 0 := by simp [fB]

theorem fB_nonneg {t : ℝ} (ht : 0 ≤ t) : 0 ≤ fB t := by
  rw [← fB_zero]; exact fB_strictMonoOn.monotoneOn (mem_Ici.2 le_rfl) ht ht

/-- superlinear growth: f(t) >= M t - (M + 2)^2/4 -/
theorem fB_linear (M : ℝ) {t : ℝ} (ht : 0 ≤ t) : M * t - (M + 2) ^ 2 / 4 ≤ fB t := by
  have hl : 0 ≤ Real.log (1 + t) := Real.log_nonneg (by linarith)
  unfold fB
  nlinarith [sq_nonneg (t - (M + 2) / 2)]

/-- f(|v|) is ELV1's Fabs(|v|^2) -/
theorem fB_eq_Fabs {E : Type*} [NormedAddCommGroup E] (v : E) : fB ‖v‖ = ELV1.D3.Fabs (‖v‖ ^ 2) := by
  unfold ELV1.D3.Fabs F fB
  rw [abs_of_nonneg (by positivity), Real.sqrt_sq (norm_nonneg v)]


/-! ## L2: the midpoint inequality for v -> h(|v|) -/

section Mid
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {h : ℝ → ℝ}

theorem norm_mid_le (x y : E) : ‖(1 / 2 : ℝ) • (x + y)‖ ≤ (‖x‖ + ‖y‖) / 2 := by
  rw [norm_smul]; have := norm_add_le x y
  rw [Real.norm_of_nonneg (by norm_num)]; linarith

theorem mid_le (hc : ConvexOn ℝ (Ici 0) h) (hm : MonotoneOn h (Ici 0)) (x y : E) :
    h ‖(1 / 2 : ℝ) • (x + y)‖ ≤ (h ‖x‖ + h ‖y‖) / 2 := by
  have h1 : h ‖(1 / 2 : ℝ) • (x + y)‖ ≤ h ((‖x‖ + ‖y‖) / 2) :=
    hm (mem_Ici.2 (norm_nonneg _)) (mem_Ici.2 (by positivity)) (norm_mid_le x y)
  have h2 := hc.2 (mem_Ici.2 (norm_nonneg x)) (mem_Ici.2 (norm_nonneg y)) (by norm_num : (0:ℝ) ≤ 1 / 2)
    (by norm_num : (0:ℝ) ≤ 1 / 2) (by norm_num)
  simp only [smul_eq_mul] at h2
  have e : (1 / 2 : ℝ) * ‖x‖ + 1 / 2 * ‖y‖ = (‖x‖ + ‖y‖) / 2 := by ring
  rw [e] at h2; linarith

theorem mid_lt (hc : StrictConvexOn ℝ (Ici 0) h) (hm : StrictMonoOn h (Ici 0)) {x y : E} (hxy : x ≠ y) :
    h ‖(1 / 2 : ℝ) • (x + y)‖ < (h ‖x‖ + h ‖y‖) / 2 := by
  by_cases hn : ‖x‖ = ‖y‖
  · have hlt : ‖(1 / 2 : ℝ) • (x + y)‖ < ‖x‖ := by
      rw [smul_add]
      exact norm_combo_lt_of_ne le_rfl hn.symm.le hxy (by norm_num) (by norm_num) (by norm_num)
    have := hm (mem_Ici.2 (norm_nonneg _)) (mem_Ici.2 (norm_nonneg x)) hlt
    rw [← hn]; linarith
  · have h1 : h ‖(1 / 2 : ℝ) • (x + y)‖ ≤ h ((‖x‖ + ‖y‖) / 2) :=
      hm.monotoneOn (mem_Ici.2 (norm_nonneg _)) (mem_Ici.2 (by positivity)) (norm_mid_le x y)
    have h2 := hc.2 (mem_Ici.2 (norm_nonneg x)) (mem_Ici.2 (norm_nonneg y)) hn (by norm_num : (0:ℝ) < 1 / 2)
      (by norm_num : (0:ℝ) < 1 / 2) (by norm_num)
    simp only [smul_eq_mul] at h2
    have e : (1 / 2 : ℝ) * ‖x‖ + 1 / 2 * ‖y‖ = (‖x‖ + ‖y‖) / 2 := by ring
    rw [e] at h2; linarith

end Mid

/-! ## The lattice functional -/

/-- R^n with the Euclidean norm -/
abbrev Vn (n : ℕ) := EuclideanSpace ℝ (Fin n)

variable {N K d : ℕ}

/-- E(u) = sum_k w_k h(|G_k u + g_k|) + <c, u> -/
noncomputable def latE (h : ℝ → ℝ) (w : Fin K → ℝ) (Gm : Fin K → Vn N →L[ℝ] Vn d) (g : Fin K → Vn d)
    (c : Vn N) (u : Vn N) : ℝ :=
  ∑ k, w k * h ‖Gm k u + g k‖ + inner ℝ c u

/-- the discrete Dirichlet Poincare condition: no nonzero u has all lattice gradients zero -/
def Poinc (Gm : Fin K → Vn N →L[ℝ] Vn d) : Prop := ∀ u, (∀ k, Gm k u = 0) → u = 0

/-! ## L4: uniqueness -/

theorem latE_unique {h : ℝ → ℝ} (hc : StrictConvexOn ℝ (Ici 0) h) (hm : StrictMonoOn h (Ici 0))
    {w : Fin K → ℝ} (hw : ∀ k, 0 < w k) {Gm : Fin K → Vn N →L[ℝ] Vn d} (hP : Poinc Gm)
    {g : Fin K → Vn d} {c u v : Vn N}
    (hu : ∀ z, latE h w Gm g c u ≤ latE h w Gm g c z) (hv : ∀ z, latE h w Gm g c v ≤ latE h w Gm g c z) :
    u = v := by
  by_contra hne
  obtain ⟨k0, hk0⟩ : ∃ k, Gm k u ≠ Gm k v := by
    by_contra hall; push Not at hall
    exact hne (sub_eq_zero.mp (hP (u - v) fun k => by rw [map_sub, hall k, sub_self]))
  set m : Vn N := (1 / 2 : ℝ) • (u + v)
  have hmk : ∀ k, Gm k m + g k = (1 / 2 : ℝ) • ((Gm k u + g k) + (Gm k v + g k)) := by
    intro k; simp only [m, map_smul, map_add]; module
  have hle : ∀ k ∈ Finset.univ, w k * h ‖Gm k m + g k‖
      ≤ (w k * h ‖Gm k u + g k‖ + w k * h ‖Gm k v + g k‖) / 2 := by
    intro k _
    rw [hmk k]
    have := mid_le hc.convexOn hm.monotoneOn (Gm k u + g k) (Gm k v + g k)
    nlinarith [hw k]
  have hlt : ∃ k ∈ Finset.univ, w k * h ‖Gm k m + g k‖
      < (w k * h ‖Gm k u + g k‖ + w k * h ‖Gm k v + g k‖) / 2 := by
    refine ⟨k0, Finset.mem_univ _, ?_⟩
    rw [hmk k0]
    have hne' : Gm k0 u + g k0 ≠ Gm k0 v + g k0 := fun h' => hk0 (add_right_cancel h')
    have := mid_lt hc hm hne'
    nlinarith [hw k0]
  have hs := Finset.sum_lt_sum hle hlt
  rw [← Finset.sum_div, Finset.sum_add_distrib] at hs
  have hi : inner ℝ c m = (inner ℝ c u + inner ℝ c v) / 2 := by
    simp only [m, inner_smul_right, inner_add_right]; ring
  have hEm : latE h w Gm g c m < (latE h w Gm g c u + latE h w Gm g c v) / 2 := by
    unfold latE; rw [hi]; linarith
  have h1 := hu m; have h2 := hu v; have h3 := hv u
  linarith


/-! ## L3: existence -/

theorem poinc_bound {Gm : Fin K → Vn N →L[ℝ] Vn d} (hP : Poinc Gm) :
    ∃ C > 0, ∀ u, ‖u‖ ≤ C * ∑ k, ‖Gm k u‖ := by
  set T : Vn N →ₗ[ℝ] (Fin K → Vn d) := LinearMap.pi (fun k => (Gm k).toLinearMap) with hTdef
  have hTk : ∀ u k, T u k = Gm k u := fun u k => rfl
  have hT : Function.Injective T := by
    intro a b hab
    refine sub_eq_zero.mp (hP (a - b) fun k => ?_)
    have := congrFun hab k
    rw [hTk, hTk] at this
    rw [map_sub, this, sub_self]
  obtain ⟨K0, -, hK⟩ := (T.injective_iff_antilipschitz).mp hT
  obtain ⟨c0, hc0, hle⟩ := antilipschitzWith_iff_exists_mul_le_norm.mp ⟨K0, hK⟩
  refine ⟨1 / c0, by positivity, fun u => ?_⟩
  have hTu : ‖T u‖ ≤ ∑ k, ‖Gm k u‖ := by
    refine (pi_norm_le_iff_of_nonneg (Finset.sum_nonneg fun _ _ => norm_nonneg _)).mpr fun k => ?_
    rw [hTk]
    exact Finset.single_le_sum (f := fun k => ‖Gm k u‖) (fun _ _ => norm_nonneg _) (Finset.mem_univ k)
  have := hle u
  rw [div_mul_eq_mul_div, one_mul, le_div_iff₀ hc0]
  linarith [mul_comm c0 ‖u‖]

theorem latE_continuous {h : ℝ → ℝ} (hcont : ContinuousOn h (Ici 0)) (w : Fin K → ℝ)
    (Gm : Fin K → Vn N →L[ℝ] Vn d) (g : Fin K → Vn d) (c : Vn N) : Continuous (latE h w Gm g c) := by
  unfold latE
  refine (continuous_finset_sum _ fun k _ => continuous_const.mul ?_).add (continuous_const.inner continuous_id)
  exact hcont.comp_continuous (((Gm k).continuous.add continuous_const).norm) (fun u => norm_nonneg _)

/-- the coercive lower bound E(u) >= |u| - D -/
theorem latE_coercive {h : ℝ → ℝ} (hgrow : ∀ M, ∃ β, ∀ t, 0 ≤ t → M * t - β ≤ h t)
    {w : Fin K → ℝ} (hw : ∀ k, 0 < w k) {Gm : Fin K → Vn N →L[ℝ] Vn d} (hP : Poinc Gm)
    (g : Fin K → Vn d) (c : Vn N) : ∃ D, ∀ u, ‖u‖ - D ≤ latE h w Gm g c u := by
  obtain ⟨C, hC, hb⟩ := poinc_bound hP
  set Mt := C * (‖c‖ + 1) with hMt
  have hMt0 : 0 ≤ Mt := by positivity
  choose β hβ using fun k : Fin K => hgrow (Mt / w k)
  refine ⟨Mt * ∑ k, ‖g k‖ + ∑ k, w k * β k, fun u => ?_⟩
  have hk : ∀ k ∈ Finset.univ, Mt * ‖Gm k u‖ - Mt * ‖g k‖ - w k * β k ≤ w k * h ‖Gm k u + g k‖ := by
    intro k _
    have h1 := hβ k ‖Gm k u + g k‖ (norm_nonneg _)
    have h2 : ‖Gm k u‖ ≤ ‖Gm k u + g k‖ + ‖g k‖ := by
      have := norm_sub_le (Gm k u + g k) (g k); rwa [add_sub_cancel_right] at this
    have h3 : w k * (Mt / w k * ‖Gm k u + g k‖ - β k) ≤ w k * h ‖Gm k u + g k‖ :=
      mul_le_mul_of_nonneg_left h1 (hw k).le
    have h4 : w k * (Mt / w k * ‖Gm k u + g k‖ - β k) = Mt * ‖Gm k u + g k‖ - w k * β k := by
      field_simp [(hw k).ne']
    nlinarith
  have hs := Finset.sum_le_sum hk
  simp only [Finset.sum_sub_distrib, ← Finset.mul_sum] at hs
  have hin : -(‖c‖ * ‖u‖) ≤ inner ℝ c u := (abs_le.mp (abs_real_inner_le_norm c u)).1
  have hbu := hb u
  have hC' : Mt * ∑ k, ‖Gm k u‖ ≥ (‖c‖ + 1) * ‖u‖ := by
    have := mul_le_mul_of_nonneg_left hbu (by positivity : (0:ℝ) ≤ ‖c‖ + 1)
    nlinarith
  unfold latE
  nlinarith

/-- L3: EXISTENCE of a global minimiser (h continuous on [0, inf), superlinear; discrete Poincare) -/
theorem latE_exists {h : ℝ → ℝ} (hcont : ContinuousOn h (Ici 0)) (hgrow : ∀ M, ∃ β, ∀ t, 0 ≤ t → M * t - β ≤ h t)
    {w : Fin K → ℝ} (hw : ∀ k, 0 < w k) {Gm : Fin K → Vn N →L[ℝ] Vn d} (hP : Poinc Gm)
    (g : Fin K → Vn d) (c : Vn N) : ∃ u, ∀ z, latE h w Gm g c u ≤ latE h w Gm g c z := by
  obtain ⟨D, hD⟩ := latE_coercive hgrow hw hP g c
  set R := max 0 (D + latE h w Gm g c 0 + 1)
  have hR : 0 ≤ R := le_max_left _ _
  obtain ⟨u0, hu0, hmin⟩ := (isCompact_closedBall (0 : Vn N) R).exists_isMinOn
    ⟨0, Metric.mem_closedBall_self hR⟩ (latE_continuous hcont w Gm g c).continuousOn
  refine ⟨u0, fun z => ?_⟩
  by_cases hz : z ∈ Metric.closedBall (0 : Vn N) R
  · exact hmin hz
  · have h0 := hmin (Metric.mem_closedBall_self hR)
    simp only [Metric.mem_closedBall, dist_zero_right, not_le] at hz
    have := hD z
    have : D + latE h w Gm g c 0 + 1 ≤ R := le_max_right _ _
    simp only [mem_setOf_eq] at h0
    linarith

/-! ## Form B's lattice functional: existence and uniqueness -/

theorem fB_grow : ∀ M, ∃ β, ∀ t, 0 ≤ t → M * t - β ≤ fB t :=
  fun M => ⟨(M + 2) ^ 2 / 4, fun t ht => fB_linear M ht⟩

/-- L3 + L4: FORM B'S LATTICE AQUAL HAS EXACTLY ONE MINIMISER -/
theorem formB_lattice_existsUnique {w : Fin K → ℝ} (hw : ∀ k, 0 < w k) {Gm : Fin K → Vn N →L[ℝ] Vn d}
    (hP : Poinc Gm) (g : Fin K → Vn d) (c : Vn N) :
    ∃! u, ∀ z, latE fB w Gm g c u ≤ latE fB w Gm g c z := by
  obtain ⟨u, hu⟩ := latE_exists fB_continuousOn fB_grow hw hP g c
  exact ⟨u, hu, fun v hv => latE_unique fB_strictConvexOn fB_strictMonoOn hw hP hv hu⟩


/-! ## L5: the Euler-Lagrange equations of the minimiser -/

theorem FdB_sq_eq_muB {E : Type*} [NormedAddCommGroup E] (a : E) : ELV1.D3.FdB (‖a‖ ^ 2) = muB ‖a‖ := by
  rcases (norm_nonneg a).eq_or_lt with h | h
  · rw [← h]; simp [ELV1.D3.FdB, muB]
  · rw [ELV1.D3.FdB_pos (by positivity), Real.sqrt_sq (norm_nonneg a), muB]

theorem normsq_line_hasDeriv (a b : Vn d) :
    HasDerivAt (fun t : ℝ => ‖a + t • b‖ ^ 2) (2 * inner ℝ a b) 0 := by
  have e : (fun t : ℝ => ‖a + t • b‖ ^ 2) = fun t => ‖a‖ ^ 2 + 2 * inner ℝ a b * t + ‖b‖ ^ 2 * t ^ 2 := by
    funext t
    rw [norm_add_sq_real, norm_smul, inner_smul_right, mul_pow, Real.norm_eq_abs, sq_abs]; ring
  rw [e]
  have h1 : HasDerivAt (fun t : ℝ => 2 * inner ℝ a b * t) (2 * inner ℝ a b) 0 := by
    simpa using (hasDerivAt_id (0:ℝ)).const_mul (2 * inner ℝ a b)
  have h2 : HasDerivAt (fun t : ℝ => ‖b‖ ^ 2 * t ^ 2) 0 0 := by
    simpa using (hasDerivAt_pow 2 (0:ℝ)).const_mul (‖b‖ ^ 2)
  have h3 := (h1.const_add (‖a‖ ^ 2)).add h2
  rw [add_zero] at h3
  exact h3

/-- L5: THE EULER-LAGRANGE EQUATIONS. A minimiser u of form B's lattice functional satisfies, for every z,
    sum_k 2 w_k mu(|v_k|) <v_k, G_k z> + <c, z> = 0 with v_k = G_k u + g_k: the two-point-flux equations
    sum_faces T mu(|grad|/a0) (u_nb - u_c) = 4 pi G M_c when d = 1 -/
theorem formB_lattice_EL {w : Fin K → ℝ} {Gm : Fin K → Vn N →L[ℝ] Vn d} {g : Fin K → Vn d} {c u : Vn N}
    (hu : ∀ z, latE fB w Gm g c u ≤ latE fB w Gm g c z) (z : Vn N) :
    ∑ k, 2 * w k * muB ‖Gm k u + g k‖ * inner ℝ (Gm k u + g k) (Gm k z) + inner ℝ c z = 0 := by
  set φ : ℝ → ℝ := fun t => latE fB w Gm g c (u + t • z) with hφ
  have hfun : φ = fun t => ∑ k, w k * ELV1.D3.Fabs (‖(Gm k u + g k) + t • Gm k z‖ ^ 2)
      + (inner ℝ c u + t * inner ℝ c z) := by
    funext t
    simp only [hφ, latE, map_add, map_smul, inner_add_right, inner_smul_right, ← fB_eq_Fabs]
    congr 1
    refine Finset.sum_congr rfl fun k _ => ?_
    congr 3; abel
  have hd : HasDerivAt φ (∑ k, w k * (ELV1.D3.FdB (‖Gm k u + g k‖ ^ 2) * (2 * inner ℝ (Gm k u + g k) (Gm k z)))
      + inner ℝ c z) 0 := by
    rw [hfun]
    refine (HasDerivAt.fun_sum (u := (Finset.univ : Finset (Fin K)))
      (A := fun k (t : ℝ) => w k * ELV1.D3.Fabs (‖(Gm k u + g k) + t • Gm k z‖ ^ 2)) fun k _ => ?_).add ?_
    · have hq := normsq_line_hasDeriv (Gm k u + g k) (Gm k z)
      have := (ELV1.D3.Fabs_hasDeriv (‖(Gm k u + g k) + (0:ℝ) • Gm k z‖ ^ 2)).comp (0:ℝ) hq
      simp only [zero_smul, add_zero] at this
      exact this.const_mul (w k)
    · simpa using ((hasDerivAt_id (0:ℝ)).mul_const (inner ℝ c z)).const_add (inner ℝ c u)
  have hmin : IsLocalMin φ 0 := Filter.Eventually.of_forall fun t => by
    simp only [hφ, zero_smul, add_zero]; exact hu _
  have h0 := hmin.hasDerivAt_eq_zero hd
  rw [← h0]
  congr 1
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [FdB_sq_eq_muB]; ring

end DRV1.LAT
