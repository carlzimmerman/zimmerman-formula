import LCC4_Jet
import LCC3_Vary
/-! The metric E + r G + s H about uniform space (N = 1, size a, a' = p) to second order: inverse, volume, lapse, Christoffel's symbols. -/
open Set Filter Topology
open scoped ContDiff
namespace LCC4
open LCC1 LCC2 LCC3

/-- the metric with the ripple G and the change H -/
noncomputable abbrev met (a : ℝ) (G H : Tab) (r s : ℝ) : Tab := even 1 a + r • G + s • H
noncomputable abbrev slo (a p : ℝ) (KG KH : Slopes) (r s : ℝ) : Slopes := evk 1 a 0 p + r • KG + s • KH

lemma met_jet (a : ℝ) (G H : Tab) (i j : Fin 4) : Jet (fun r s => met a G H r s i j) (even 1 a i j) (G i j) (H i j) 0 := Jet.line _ _ _
lemma slo_jet (a p : ℝ) (KG KH : Slopes) (c i j : Fin 4) : Jet (fun r s => slo a p KG KH r s c i j) (evk 1 a 0 p c i j) (KG c i j) (KH c i j) 0 := Jet.line _ _ _

lemma inv_gen (A H : Tab) (d : A.det ≠ 0) (i j : Fin 4) : HasDerivAt (fun s : ℝ => (A + s • H)⁻¹ i j) (-∑ k, ∑ l, A⁻¹ i k * H k l * A⁻¹ l j) 0 := by
  have z : A + (0 : ℝ) • H = A := by simp
  have d' : (A + (0 : ℝ) • H).det ≠ 0 := by rw [z]; exact d
  have h := line_cd A H
  have a := ((cd_inv (g := fun s : ℝ => A + s • H) (x := 0) (fun a b => h a b 0) d' i j).differentiableAt (by simp)).hasDerivAt
  refine a.congr_deriv ?_
  have b := d_inv (g := fun s : ℝ => A + s • H) (x := 0) (fun a b => h a b 0) d' (1 : ℝ) i j
  have e : ∀ i j, fderiv ℝ (fun s : ℝ => (A + s • H) i j) 0 1 = H i j := fun i j => (entry_line A H i j 0).deriv
  change fderiv ℝ (fun s : ℝ => (A + s • H)⁻¹ i j) 0 1 = _
  rw [b]; simp only [e, z]

lemma vol_gen (A H : Tab) (d : A.det < 0) : HasDerivAt (fun s : ℝ => vol (A + s • H)) (vol A * (1 / 2 * ∑ i, ∑ j, A⁻¹ i j * H j i)) 0 := by
  have z : A + (0 : ℝ) • H = A := by simp
  have d' : (A + (0 : ℝ) • H).det < 0 := by rw [z]; exact d
  have a := d_vol (g := fun s : ℝ => A + s • H) (x := 0) (fun a b => (line_cd A H a b 0).differentiableAt (by simp)) d' (1 : ℝ)
  have b : HasDerivAt (fun s : ℝ => vol (A + s • H)) (fderiv ℝ (fun s : ℝ => vol (A + s • H)) 0 1) 0 := a.1.hasDerivAt
  refine b.congr_deriv ?_
  have e : ∀ i j, fderiv ℝ (fun s : ℝ => (A + s • H) i j) 0 1 = H i j := fun i j => (entry_line A H i j 0).deriv
  rw [a.2]; simp only [e, z]

section
variable {a : ℝ} (ha : 0 < a) (G H : Tab)
include ha

lemma near_det : ∀ᶠ r : ℝ in 𝓝 0, (even 1 a + r • G).det < 0 := by
  have c : ContDiffAt ℝ 1 (fun r : ℝ => (even 1 a + r • G).det) 0 := cd_det fun i j => line_cd (even 1 a) G i j 0
  refine c.continuousAt.eventually_lt continuousAt_const ?_
  simpa using even_neg one_pos ha

lemma inv_jet (i j : Fin 4) : Jet (fun r s => (met a G H r s)⁻¹ i j) (if i = j then ev 1 a i else 0) (-(ev 1 a i * G i j * ev 1 a j)) (-(ev 1 a i * H i j * ev 1 a j))
    (ev 1 a i * (∑ l, (G i l * ev 1 a l * H l j + H i l * ev 1 a l * G l j)) * ev 1 a j) := by
  have I := fun i j => inv_line one_pos ha (H := G) i j
  refine ⟨by simp [met, even_inv one_pos ha], by simpa [met] using I i j, fun r => -∑ k, ∑ l, (even 1 a + r • G)⁻¹ i k * H k l * (even 1 a + r • G)⁻¹ l j, ?_, ?_, ?_⟩
  · filter_upwards [near_det ha G] with r hr using inv_gen _ H hr.ne i j
  · simp only [zero_smul, add_zero, even_inv one_pos ha, ite_mul, zero_mul, mul_ite, mul_zero, Finset.sum_ite_eq, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
  · refine ((HasDerivAt.fun_sum fun k _ => HasDerivAt.fun_sum fun l _ => ((I i k).mul_const (H k l)).fun_mul (I l j)).fun_neg).congr_deriv ?_
    simp only [zero_smul, add_zero, even_inv one_pos ha, ite_mul, zero_mul, mul_ite, mul_zero, Finset.sum_add_distrib, Finset.sum_ite_eq, Finset.sum_ite_eq', Finset.mem_univ, ite_true, Fin.sum_univ_four]
    fin_cases i <;> fin_cases j <;> simp <;> ring

lemma vol_jet : Jet (fun r s => vol (met a G H r s)) (a ^ 3) (a ^ 3 * (1 / 2 * ∑ i, ev 1 a i * G i i)) (a ^ 3 * (1 / 2 * ∑ i, ev 1 a i * H i i))
    (a ^ 3 * (1 / 4 * (∑ i, ev 1 a i * G i i) * (∑ i, ev 1 a i * H i i) - 1 / 2 * ∑ i, ∑ j, ev 1 a i * G i j * ev 1 a j * H j i)) := by
  have V := vol_line one_pos ha (H := G)
  have I := fun i j => inv_line one_pos ha (H := G) i j
  refine ⟨by simp [met, even_vol one_pos ha], by simpa [met] using V, fun r => vol (even 1 a + r • G) * (1 / 2 * ∑ i, ∑ j, (even 1 a + r • G)⁻¹ i j * H j i), ?_, ?_, ?_⟩
  · filter_upwards [near_det ha G] with r hr using vol_gen _ H hr
  · simp only [zero_smul, add_zero, even_inv one_pos ha, even_vol one_pos ha, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true, one_mul]
  · refine (V.fun_mul ((HasDerivAt.fun_sum fun i _ => HasDerivAt.fun_sum fun j _ => (I i j).mul_const (H j i)).const_mul (1 / 2))).congr_deriv ?_
    simp only [zero_smul, add_zero, even_inv one_pos ha, even_vol one_pos ha, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true, Fin.sum_univ_four]
    ring

/-- the lapse 1/sqrt(-g^00) -/
lemma lapse_jet : Jet (fun r s => lapse (met a G H r s)) 1 (-(G 0 0) / 2) (-(H 0 0) / 2)
    (-(1 / 4) * G 0 0 * H 0 0 + (∑ i : Fin 3, G 0 i.succ * H i.succ 0 + ∑ i : Fin 3, H 0 i.succ * G i.succ 0) / (2 * a ^ 2)) := by
  have h := ((inv_jet ha G H 0 0).neg.sqrt (by simp [ev])).inv (by simp [ev])
  refine (h.vals ?_ ?_ ?_ ?_).same fun r s => by unfold lapse; rw [one_div]
  · simp [ev]
  · simp [ev]; ring
  · simp [ev]; ring
  · simp [ev, Fin.sum_univ_four, Fin.sum_univ_three]; field_simp; ring

/-- the change of Christoffel's symbols by a bending G with slopes K -/
noncomputable def cg (a p : ℝ) (G : Tab) (K : Slopes) (c i j : Fin 4) : ℝ := ev 1 a c * (1 / 2 * (K i c j + K j c i - K c i j) - ∑ d, G c d * evG 0 (a * p) (p / a) d i j)

omit G H in
/-- Christoffel's symbols: to second order the change of the change is -g^-1 (G dGam_H + H dGam_G) -/
lemma gam_jet (p : ℝ) (G H : Tab) (KG KH : Slopes) (c i j : Fin 4) : Jet (fun r s => Gam (met a G H r s) (slo a p KG KH r s) c i j) (evG 0 (a * p) (p / a) c i j) (cg a p G KG c i j) (cg a p H KH c i j)
    (-(ev 1 a c * ∑ l, (G c l * cg a p H KH l i j + H c l * cg a p G KG l i j))) := by
  have e := gam_even (n := 1) (r := a) one_pos ha 0 p
  have e' : ∀ c i j, evG 0 (a * p) (p / a) c i j = 1 / 2 * (ev 1 a c * (evk 1 a 0 p i c j + evk 1 a 0 p j c i - evk 1 a 0 p c i j)) := fun c i j => by
    rw [← gam_diag one_pos ha, e]; simp
  have k := slo_jet a p KG KH
  have J := (Jet.sum Finset.univ fun d _ => (inv_jet ha G H c d).mul (((k i d j).add (k j d i)).sub (k d i j))).scale (1 / 2)
  have q : 0 < a ^ 2 := by positivity
  refine (J.vals ?_ ?_ ?_ ?_).same fun r s => rfl
  · rw [e' c i j]; simp only [ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
  · simp only [cg, e', ite_mul, zero_mul, Finset.sum_add_distrib, Finset.sum_ite_eq, Finset.mem_univ, ite_true, Fin.sum_univ_four]; ring
  · simp only [cg, e', ite_mul, zero_mul, Finset.sum_add_distrib, Finset.sum_ite_eq, Finset.mem_univ, ite_true, Fin.sum_univ_four]; ring
  · simp only [cg, e', Finset.sum_add_distrib, Fin.sum_univ_four, mul_zero, add_zero, sub_zero]; ring
end

/-- the shape of Einstein's action by first slopes -/
def Tri (u : Fin 4 → Fin 4 → ℝ) (X Y : Fin 4 → Fin 4 → Fin 4 → ℝ) : ℝ := ∑ a, ∑ b, ∑ c, ∑ d, u a b * (X c a d * Y d b c - X c a b * Y d c d)

lemma tri_jet {u : ℝ → ℝ → Fin 4 → Fin 4 → ℝ} {X Y : ℝ → ℝ → Fin 4 → Fin 4 → Fin 4 → ℝ} {u0 u1 u2 u3 : Fin 4 → Fin 4 → ℝ} {x0 x1 x2 x3 y0 y1 y2 y3 : Fin 4 → Fin 4 → Fin 4 → ℝ}
    (hu : ∀ i j, Jet (fun r s => u r s i j) (u0 i j) (u1 i j) (u2 i j) (u3 i j)) (hX : ∀ c i j, Jet (fun r s => X r s c i j) (x0 c i j) (x1 c i j) (x2 c i j) (x3 c i j))
    (hY : ∀ c i j, Jet (fun r s => Y r s c i j) (y0 c i j) (y1 c i j) (y2 c i j) (y3 c i j)) :
    Jet (fun r s => Tri (u r s) (X r s) (Y r s)) (Tri u0 x0 y0) (Tri u1 x0 y0 + Tri u0 x1 y0 + Tri u0 x0 y1) (Tri u2 x0 y0 + Tri u0 x2 y0 + Tri u0 x0 y2)
      (Tri u3 x0 y0 + Tri u0 x3 y0 + Tri u0 x0 y3 + Tri u1 x2 y0 + Tri u1 x0 y2 + Tri u2 x1 y0 + Tri u2 x0 y1 + Tri u0 x1 y2 + Tri u0 x2 y1) := by
  have J := Jet.sum Finset.univ fun a _ => Jet.sum Finset.univ fun b _ => Jet.sum Finset.univ fun c _ => Jet.sum Finset.univ fun d _ =>
    (hu a b).mul (((hX c a d).mul (hY d b c)).sub ((hX c a b).mul (hY d c d)))
  refine (J.vals rfl ?_ ?_ ?_).same fun r s => rfl
  all_goals
    simp only [Tri, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun c _ => Finset.sum_congr rfl fun d _ => by ring

lemma lag_tri (g : Tab) (k : Slopes) : Lag g k = vol g * Tri (fun i j => g⁻¹ i j) (Gam g k) (Gam g k) := rfl

end LCC4
