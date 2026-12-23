import GRD1_Statement2
import GRD1_Basic2

/-! GRD1, the solver's own cell masses, first part: the nine Gauss points of a cell, and the masses of a continuous density. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1
namespace PG

theorem s_pos : 0 < √(3 / 5 : ℝ) := Real.sqrt_pos.2 (by norm_num)
theorem s_lt : √(3 / 5 : ℝ) < 1 := by rw [Real.sqrt_lt' one_pos]; norm_num
theorem gw_pos (a : Fin 3) : 0 < gw a := by fin_cases a <;> simp [gw]
theorem gx_lt (a : Fin 3) : gx a < 1 := by
  have h1 := s_pos; have h2 := s_lt
  fin_cases a
  · change -√(3 / 5 : ℝ) < 1; linarith
  · change (0 : ℝ) < 1; exact one_pos
  · exact h2
theorem gx_gt (a : Fin 3) : -1 < gx a := by
  have h1 := s_pos; have h2 := s_lt
  fin_cases a
  · change -1 < -√(3 / 5 : ℝ); linarith
  · change (-1 : ℝ) < 0; norm_num
  · change -1 < √(3 / 5 : ℝ); linarith

/-- a Gauss point lies in its cell -/
theorem node_mem {L : ℝ} (r : Row L) {i : ℕ} (hi : i < r.N) (a : Fin 3) : r.c i + gx a * r.d i / 2 ∈ r.cell i := by
  have hd := r.d_pos hi
  have h1 := mul_lt_mul_of_pos_right (gx_lt a) hd
  have h2 := mul_lt_mul_of_pos_right (gx_gt a) hd
  have e1 : r.f i = r.c i - r.d i / 2 := by rw [r.c_eq]; ring
  have e2 : r.f (i + 1) = r.c i + r.d i / 2 := by unfold Row.c Row.d; ring
  constructor
  · rw [e1]; linarith
  · rw [e2]; linarith
theorem centre_mem {L : ℝ} (r : Row L) {i : ℕ} (hi : i < r.N) : r.c i ∈ r.cell i := ⟨r.c_gt hi, r.c_lt hi⟩
/-- two points of a cell are closer than its width -/
theorem cell_dist {L : ℝ} (r : Row L) {i : ℕ} {s t : ℝ} (hs : s ∈ r.cell i) (ht : t ∈ r.cell i) : dist s t < r.d i := by
  rw [Real.dist_eq, abs_lt]; unfold Row.d
  constructor <;> linarith [hs.1, hs.2, ht.1, ht.2]

variable {X Z : ℝ} (g : Grid X Z)
/-- the weight of a Gauss point -/
def wt (i j : ℕ) (a b : Fin 3) : ℝ := gw a * gw b / 4 * (g.R.c i + gx a * g.R.d i / 2) * g.R.d i * g.z.d j
theorem wt_nonneg {i j : ℕ} (hi : i < g.R.N) (hj : j < g.z.N) (a b : Fin 3) : 0 ≤ wt g i j a b := by
  have h1 : 0 < g.R.c i + gx a * g.R.d i / 2 := (g.R.f_nonneg hi.le).trans_lt (node_mem g.R hi a).1
  have := gw_pos a; have := gw_pos b; have := g.R.d_pos hi; have := g.z.d_pos hj
  unfold wt; positivity
theorem wt_sum (i j : ℕ) : ∑ a, ∑ b, wt g i j a b = g.ring i * g.z.d j := by
  rw [g.ring_eq]
  simp only [wt, Fin.sum_univ_three, gw, gx, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
  ring
theorem gauss_eq (ρ : ℝ × ℝ → ℝ) (i j : ℕ) : g.gauss ρ i j =
    ∑ a, ∑ b, wt g i j a b * ρ (g.R.c i + gx a * g.R.d i / 2, g.z.c j + gx b * g.z.d j / 2) := by
  unfold Grid.gauss wt
  exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by ring
theorem vol_pos {i j : ℕ} (hi : i < g.R.N) (hj : j < g.z.N) : 0 < g.ring i * g.z.d j := mul_pos (g.ring_pos hi) (g.z.d_pos hj)

/-- if the density is within η of a number r on a cell, the Gauss mass is right to 2 η times the volume -/
theorem gauss_err {ρ : ℝ × ℝ → ℝ} (hρ : Integrable ρ (mu X Z)) {i j : ℕ} (hi : i < g.R.N) (hj : j < g.z.N) {r η : ℝ}
    (h : ∀ p ∈ g.R.cell i ×ˢ g.z.cell j, |ρ p - r| ≤ η) :
    |g.gauss ρ i j - ∫ p in g.R.cell i ×ˢ g.z.cell j, ρ p ∂mu X Z| ≤ 2 * η * (g.ring i * g.z.d j) := by
  have h1 : |g.gauss ρ i j - r * (g.ring i * g.z.d j)| ≤ η * (g.ring i * g.z.d j) := by
    rw [gauss_eq, ← wt_sum, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun a _ => ?_)
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun b _ => ?_)
    have hw := wt_nonneg g hi hj a b
    rw [mul_comm r, ← mul_sub, abs_mul, abs_of_nonneg hw, mul_comm η]
    exact mul_le_mul_of_nonneg_left (h _ ⟨node_mem g.R hi a, node_mem g.z hj b⟩) hw
  have h2 : |(∫ p in g.R.cell i ×ˢ g.z.cell j, ρ p ∂mu X Z) - r * (g.ring i * g.z.d j)| ≤ η * (g.ring i * g.z.d j) := by
    have e : (∫ p in g.R.cell i ×ˢ g.z.cell j, (ρ p - r) ∂mu X Z) = (∫ p in g.R.cell i ×ˢ g.z.cell j, ρ p ∂mu X Z) - r * (g.ring i * g.z.d j) := by
      rw [integral_sub hρ.integrableOn (integrable_const _), setIntegral_const, g.mu_cell hi hj, smul_eq_mul, mul_comm r]
    rw [← e, ← g.mu_cell hi hj, ← Real.norm_eq_abs]
    exact norm_setIntegral_le_of_norm_le_const (measure_lt_top _ _) h
  have h3 := abs_le.1 h1; have h4 := abs_le.1 h2
  rw [abs_le]; constructor <;> linarith [h3.1, h3.2, h4.1, h4.2]
end PG

theorem gaussMass : GaussMass := by
  intro X Z _ _ ρ hρ ε hε
  have hu := (isCompact_Icc.prod isCompact_Icc : IsCompact (Icc 0 X ×ˢ Icc 0 Z)).uniformContinuousOn_of_continuous hρ.continuousOn
  obtain ⟨δ, hδ, H⟩ := Metric.uniformContinuousOn_iff.1 hu (ε / 2) (by positivity)
  refine ⟨δ, hδ, fun g hg i hi j hj => ?_⟩
  have hsub : ∀ p ∈ g.R.cell i ×ˢ g.z.cell j, p ∈ Icc 0 X ×ˢ Icc 0 Z := fun p hp =>
    ⟨Ioo_subset_Icc_self (g.R.cell_sub hi hp.1), Ioo_subset_Icc_self (g.z.cell_sub hj hp.2)⟩
  have hc : (g.R.c i, g.z.c j) ∈ g.R.cell i ×ˢ g.z.cell j := ⟨PG.centre_mem g.R hi, PG.centre_mem g.z hj⟩
  have h := PG.gauss_err g (integrable_mu hρ) hi hj (r := ρ (g.R.c i, g.z.c j)) (η := ε / 2) fun p hp => by
    have h1 : dist p (g.R.c i, g.z.c j) < δ := by
      rw [Prod.dist_eq]
      exact max_lt ((PG.cell_dist g.R hp.1 hc.1).trans_le (hg.1.1 i hi)) ((PG.cell_dist g.z hp.2 hc.2).trans_le (hg.2.1 j hj))
    have h2 := H p (hsub p hp) _ (hsub _ hc) h1
    rw [Real.dist_eq] at h2; exact h2.le
  rwa [mul_div_cancel₀ _ (two_ne_zero' ℝ)] at h
end GRD1
#print axioms GRD1.gaussMass
