import LCC3_Tools
/-! The geometry of uniform space: inverse, volume, Christoffel's symbols, theta and curvature (X3). n, r: clock rate and size at one time; n', r' their slopes. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC3
open LCC1 LCC2

lemma ev_apply (N a : ℝ) (i j : Fin 4) : even N a i j = if i = j then ![-N ^ 2, a ^ 2, a ^ 2, a ^ 2] i else 0 := by simp [even, Matrix.diagonal]

/-- the inverse, on the diagonal -/
noncomputable def ev (n r : ℝ) (i : Fin 4) : ℝ := ![-(1 / n ^ 2), 1 / r ^ 2, 1 / r ^ 2, 1 / r ^ 2] i
/-- the slopes -/
def evk (n r n' r' : ℝ) : Slopes := fun c i j => if c = 0 ∧ i = j then ![-(2 * n * n'), 2 * r * r', 2 * r * r', 2 * r * r'] i else 0
/-- Christoffel's symbols -/
noncomputable def evG (p q h : ℝ) (c i j : Fin 4) : ℝ :=
  if c = 0 then (if i = j then (if i = 0 then p else q) else 0) else if (i = 0 ∧ j = c) ∨ (j = 0 ∧ i = c) then h else 0

lemma even_det (n r : ℝ) : (even n r).det = -(n ^ 2 * r ^ 6) := by simp [even, Matrix.det_diagonal, Fin.prod_univ_four]; ring
lemma even_symm (n r : ℝ) : (even n r).IsSymm := Matrix.isSymm_diagonal _

section
variable {n r : ℝ} (hn : 0 < n) (hr : 0 < r)
include hn hr

lemma even_neg : (even n r).det < 0 := by rw [even_det]; have : 0 < n ^ 2 * r ^ 6 := by positivity
                                          linarith

lemma even_inv (i j : Fin 4) : (even n r)⁻¹ i j = if i = j then ev n r i else 0 := by
  have : (even n r)⁻¹ = Matrix.diagonal (ev n r) := by
    refine Matrix.inv_eq_left_inv ?_
    rw [even, Matrix.diagonal_mul_diagonal, ← Matrix.diagonal_one]
    congr 1; funext i
    fin_cases i <;> simp [ev] <;> field_simp
  rw [this, Matrix.diagonal_apply]

lemma even_vol : vol (even n r) = n * r ^ 3 := by
  rw [vol, even_det, show -(-(n ^ 2 * r ^ 6)) = (n * r ^ 3) ^ 2 by ring, Real.sqrt_sq (by positivity)]

lemma even_i00 : (even n r)⁻¹ 0 0 < 0 := by
  rw [even_inv hn hr]; simp [ev]; positivity

lemma even_lapse : lapse (even n r) = n := by
  rw [lapse, even_inv hn hr]; simp [ev, Real.sqrt_inv, Real.sqrt_sq hn.le]

lemma gam_diag {k : Slopes} (c i j : Fin 4) : Gam (even n r) k c i j = 1 / 2 * (ev n r c * (k i c j + k j c i - k c i j)) := by
  unfold Gam; simp only [even_inv hn hr, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true]

lemma dinv_diag {k : Slopes} (c i j : Fin 4) : dinv (even n r) k c i j = -(ev n r i * k c i j * ev n r j) := by
  unfold dinv
  simp only [even_inv hn hr, ite_mul, zero_mul, mul_ite, mul_zero, Finset.sum_ite_eq, Finset.sum_ite_eq', Finset.mem_univ, ite_true]

lemma gam_even (n' r' : ℝ) (c i j : Fin 4) : Gam (even n r) (evk n r n' r') c i j = evG (n' / n) (r * r' / n ^ 2) (r' / r) c i j := by
  rw [gam_diag hn hr]
  fin_cases c <;> fin_cases i <;> fin_cases j <;> simp [evk, evG, ev] <;> field_simp

lemma theta_even (n' r' : ℝ) : Theta (even n r) (evk n r n' r') = 3 * (r' / (r * n)) := by
  unfold Theta clock
  simp only [gam_even hn hr, dinv_diag hn hr, even_inv hn hr, even_lapse hn hr, Fin.sum_univ_four]
  simp [evk, evG, ev]
  field_simp; ring
end

section time
variable {N a : ℝ → ℝ} {e : Event} {n' r' : ℝ} (hN : HasDerivAt N n' (e 0)) (ha : HasDerivAt a r' (e 0))
include hN ha

lemma even_time (i j : Fin 4) : HasDerivAt (fun t => even (N t) (a t) i j) (evk (N (e 0)) (a (e 0)) n' r' 0 i j) (e 0) := by
  have h1 := (hN.fun_pow 2).fun_neg
  have h2 := ha.fun_pow 2
  simp only [ev_apply, evk, true_and]
  by_cases h : i = j
  · subst h
    simp only [ite_true]
    refine Fin.cases ?_ (fun k => ?_) i
    · simpa using h1
    · fin_cases k <;> simpa using h2
  · simp only [h, ite_false]; exact hasDerivAt_const _ _

lemma even_slopes : slopes (fun z : Event => even (N (z 0)) (a (z 0))) e = evk (N (e 0)) (a (e 0)) n' r' := by
  funext c i j
  refine Fin.cases ?_ (fun k => ?_) c
  · exact timeD (φ := fun t => even (N t) (a t) i j) (even_time hN ha i j)
  · rw [show evk (N (e 0)) (a (e 0)) n' r' k.succ i j = 0 by simp [evk, Fin.succ_ne_zero]]
    exact timeline (fun t => even (N t) (a t) i j) k e
end time

lemma evG_D {p q h : ℝ → ℝ} {e : Event} {q' h' : ℝ} (hq : HasDerivAt q q' (e 0)) (hh : HasDerivAt h h' (e 0)) (d c i j : Fin 4) :
    D d (fun z => evG (p (z 0)) (q (z 0)) (h (z 0)) c i j) e = if d = 0 then evG (D 0 (fun z => p (z 0)) e) q' h' c i j else 0 := by
  refine Fin.cases ?_ (fun k => ?_) d
  · rw [ite_eq_left rfl]
    have z : D 0 (fun _ : Event => (0 : ℝ)) e = 0 := by simp [D]
    unfold evG
    split_ifs
    · rfl
    · exact timeD hq
    · exact z
    · exact timeD hh
    · exact z
  · rw [ite_eq_right (Fin.succ_ne_zero k)]
    exact timeline (fun t => evG (p t) (q t) (h t) c i j) k e

theorem x3 : X3 := by
  intro T N a hT hF e he
  have pN := hF.N0 _ he
  have pa := hF.a0 _ he
  have dN : ∀ t ∈ T, HasDerivAt N (deriv N t) t := fun t ht => ((hF.N1 t ht).differentiableAt (by simp)).hasDerivAt
  have da : ∀ t ∈ T, HasDerivAt a (deriv a t) t := fun t ht => ((hF.a2 t ht).differentiableAt (by simp)).hasDerivAt
  have dda : HasDerivAt (deriv a) (deriv (deriv a) (e 0)) (e 0) := ((cd_deriv (hF.a2 _ he)).differentiableAt (by simp)).hasDerivAt
  have sl : ∀ z : Event, z 0 ∈ T → slopes (fun z : Event => even (N (z 0)) (a (z 0))) z = evk (N (z 0)) (a (z 0)) (deriv N (z 0)) (deriv a (z 0)) := fun z hz =>
    even_slopes (dN _ hz) (da _ hz)
  refine ⟨?_, ?_⟩
  · simp only [sl e he, theta_even pN pa]; rfl
  · let p : ℝ → ℝ := fun t => deriv N t / N t
    let q : ℝ → ℝ := fun t => a t * deriv a t / N t ^ 2
    let h : ℝ → ℝ := fun t => deriv a t / a t
    have C : ∀ z : Event, z 0 ∈ T → ∀ c i j, Chr (fun z : Event => even (N (z 0)) (a (z 0))) c i j z = evG (p (z 0)) (q (z 0)) (h (z 0)) c i j := fun z hz c i j => by
      unfold Chr; rw [sl z hz]; exact gam_even (hF.N0 _ hz) (hF.a0 _ hz) _ _ c i j
    have C' : ∀ d c i j, D d (Chr (fun z : Event => even (N (z 0)) (a (z 0))) c i j) e = D d (fun z => evG (p (z 0)) (q (z 0)) (h (z 0)) c i j) e := fun d c i j => by
      unfold D; rw [Filter.EventuallyEq.fderiv_eq]
      filter_upwards [(slab hT).mem_nhds he] with z hz using C z hz c i j
    have hq : HasDerivAt q _ (e 0) := ((da _ he).fun_mul dda).fun_div ((dN _ he).fun_pow 2) (pow_pos pN 2).ne'
    have hh : HasDerivAt h _ (e 0) := dda.fun_div (da _ he) pa.ne'
    have hr : HasDerivAt (rate N a) _ (e 0) := dda.fun_div ((da _ he).fun_mul (dN _ he)) (mul_pos pa pN).ne'
    unfold Scal
    simp only [even_inv pN pa, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
    unfold Ric
    simp only [C', C e he, evG_D hq hh]
    rw [hr.deriv]
    generalize D 0 (fun z => p (z 0)) e = P
    simp only [Fin.sum_univ_four]
    simp [evG, ev, p, q, h, rate]
    field_simp; ring

end LCC3
