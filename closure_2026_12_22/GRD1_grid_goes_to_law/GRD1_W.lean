import GRD1_P
import GRD1_Statement2

/-! GRD1, part W: the solver's energy is the law's energy of the two face fields, half each, up to a fraction of order e;
for every square integrable density, and from it for every continuous one. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PP

theorem Pf_at_zero (K : SOB1.Coef) : K.Pf (0 : Ve 2) = 0 := by
  have h := K.Pf_le (0 : Ve 2)
  rw [norm_zero] at h
  exact le_antisymm (by linarith) (K.Pf_nonneg _)

/-- the face radius is the middle radius of its block up to a fraction of order e -/
theorem face_weight {X : ℝ} (r : Row X) {e : ℝ} (he : 0 ≤ e) (h : r.Fine e) {i : ℕ} (hi : i < r.N) :
    |r.f (i + 1) - (r.c i + r.next i) / 2| ≤ e * (1 / 2 + 1 / (2 * X)) * ((r.c i + r.next i) / 2) := by
  have hX := r.L_pos
  have hc := r.c_pos hi
  have hn := r.c_lt_next hi
  have hd := r.d_pos hi
  have hdc := r.half_d_le_c hi
  rcases Nat.lt_or_ge (i + 1) r.N with h1 | h1
  · have e1 : r.f (i + 1) - (r.c i + r.next i) / 2 = -((r.d (i + 1) - r.d i) / 4) := by
      rw [r.next_of h1]; unfold Row.c Row.d; ring
    rw [e1, abs_neg, abs_div, abs_of_pos (show (0 : ℝ) < 4 by norm_num)]
    have h2 := h.2 i h1
    have h3 : e * r.d i ≤ e * (r.c i + r.next i) := mul_le_mul_of_nonneg_left (by linarith) he
    have h4 : 0 ≤ e * (1 / (2 * X)) * ((r.c i + r.next i) / 2) :=
      mul_nonneg (mul_nonneg he (by positivity)) (by linarith)
    nlinarith
  · have hl : i + 1 = r.N := by omega
    have hf : r.f (i + 1) = X := by rw [hl]; exact r.last
    have hdd : r.d i = 2 * (X - r.c i) := by unfold Row.d Row.c; rw [hf]; ring
    rw [r.next_last hl, hf, show X - (r.c i + X) / 2 = r.d i / 4 by rw [hdd]; ring, abs_of_pos (by linarith)]
    have h2 := h.1 i hi
    have h3 : 0 ≤ e * (1 / 2) * ((r.c i + X) / 2) := mul_nonneg (by linarith) (by linarith)
    have h4 : e / 4 ≤ e * (1 / (2 * X)) * ((r.c i + X) / 2) := by
      have h5 : e * (1 / (2 * X)) * (X / 2) = e / 4 := by field_simp; ring
      rw [← h5]
      exact mul_le_mul_of_nonneg_left (by linarith) (mul_nonneg he (by positivity))
    nlinarith

theorem sum2_abs_le {N M : ℕ} {F G : ℕ → ℕ → ℝ} (h : ∀ i < N, ∀ j < M, |F i j| ≤ G i j) :
    |∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, F i j| ≤ ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, G i j :=
  (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun i hi =>
    (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j hj => h i (Finset.mem_range.1 hi) j (Finset.mem_range.1 hj)))

variable {X Z : ℝ} (g : Grid X Z)
theorem sum_ring : ∑ i ∈ Finset.range g.R.N, g.ring i = X ^ 2 / 2 := by
  unfold Grid.ring
  rw [← Finset.sum_div, Finset.sum_range_sub (fun i => g.R.f i ^ 2), g.R.zero, g.R.last]; ring
theorem sum_vol : ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.d j = X ^ 2 / 2 * Z := by
  rw [← Finset.sum_mul_sum, sum_ring, g.z.sum_d]

/-- the R-faces -/
theorem faces_err (K : SOB1.Coef) {e : ℝ} (he : 0 ≤ e) (h : g.Fine e) (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ) :
    |(∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.R.f (i + 1) * g.z.d j * g.R.gap i / 2 * K.Pf (g.faceR b v i j))
        - (∫ p, K.Pf (g.fieldR b v p) ∂mu X Z) / 2|
      ≤ e * ((1 / 2 + 1 / (2 * X)) * (K.c / K.a0 ^ 2) / 2) * ∫ p, ‖g.fieldR b v p‖ ^ 2 ∂mu X Z := by
  rw [g.integral_fieldR (φ := fun w => K.Pf w) (PP.Pf_at_zero K), g.int_fieldR_sq, Finset.sum_div, ← Finset.sum_sub_distrib, Finset.mul_sum]
  simp_rw [Finset.sum_div, ← Finset.sum_sub_distrib, Finset.mul_sum]
  refine sum2_abs_le fun i hi j hj => ?_
  have h1 := face_weight g.R he h.1 hi
  have hP := K.Pf_nonneg (g.faceR b v i j)
  have hP2 := K.Pf_le (g.faceR b v i j)
  have hw : 0 ≤ g.z.d j * g.R.gap i / 2 := by have := g.z.d_pos hj; have := g.R.gap_pos hi; positivity
  set m := (g.R.c i + g.R.next i) / 2 with hm
  have hm0 : 0 ≤ m := by have := g.R.c_pos hi; have := g.R.c_lt_next hi; rw [hm]; linarith
  set P := K.Pf (g.faceR b v i j) with hPd
  have e1 : g.R.f (i + 1) * g.z.d j * g.R.gap i / 2 * P - (g.R.gap i * m * g.z.d j) • P / 2
      = (g.R.f (i + 1) - m) * ((g.z.d j * g.R.gap i / 2) * P) := by rw [smul_eq_mul]; ring
  rw [e1, abs_mul, abs_of_nonneg (mul_nonneg hw hP)]
  have hX := g.R.L_pos
  have hA : 0 ≤ e * (1 / 2 + 1 / (2 * X)) * m := by positivity
  calc _ ≤ (e * (1 / 2 + 1 / (2 * X)) * m) * ((g.z.d j * g.R.gap i / 2) * (K.c / K.a0 ^ 2 * ‖g.faceR b v i j‖ ^ 2)) :=
        mul_le_mul h1 (mul_le_mul_of_nonneg_left hP2 hw) (mul_nonneg hw hP) hA
    _ = _ := by ring

theorem sum2_cs {N M : ℕ} {r f q : ℕ → ℕ → ℝ} (hf : ∀ i < N, ∀ j < M, 0 ≤ f i j) (hq : ∀ i < N, ∀ j < M, 0 ≤ q i j)
    (h : ∀ i < N, ∀ j < M, r i j ^ 2 ≤ f i j * q i j) :
    (∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, r i j) ^ 2
      ≤ (∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, f i j) * ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, q i j := by
  rw [← Finset.sum_product', ← Finset.sum_product', ← Finset.sum_product']
  have hm : ∀ p ∈ Finset.range N ×ˢ Finset.range M, p.1 < N ∧ p.2 < M := fun p hp =>
    ⟨Finset.mem_range.1 (Finset.mem_product.1 hp).1, Finset.mem_range.1 (Finset.mem_product.1 hp).2⟩
  exact Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul _ (fun p hp => hf _ (hm p hp).1 _ (hm p hp).2)
    (fun p hp => hq _ (hm p hp).1 _ (hm p hp).2) fun p hp => h _ (hm p hp).1 _ (hm p hp).2

/-- the masses -/
theorem mass_err {ρ : ℝ × ℝ → ℝ} (hρ : Integrable ρ (mu X Z)) {M : ℕ → ℕ → ℝ} {e : ℝ} (he : 0 ≤ e) (hM : g.MassL2 ρ M e) (v : ℕ → ℕ → ℝ) :
    |(∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, M i j * v i j) - ∫ p, ρ p * g.pot v p ∂mu X Z|
      ≤ e * ((1 + ∫ p, g.pot v p ^ 2 ∂mu X Z) / 2) := by
  have hw : ∀ i < g.R.N, ∀ j < g.z.N, 0 < g.ring i * g.z.d j := fun i hi j hj => mul_pos (g.ring_pos hi) (g.z.d_pos hj)
  have hp : 0 ≤ ∫ p, g.pot v p ^ 2 ∂mu X Z := integral_nonneg fun _ => sq_nonneg _
  have h1 := sum2_cs (N := g.R.N) (M := g.z.N) (r := fun i j => (M i j - ∫ p in g.R.cell i ×ˢ g.z.cell j, ρ p ∂mu X Z) * v i j)
    (f := fun i j => (M i j - ∫ p in g.R.cell i ×ˢ g.z.cell j, ρ p ∂mu X Z) ^ 2 / (g.ring i * g.z.d j))
    (q := fun i j => g.ring i * g.z.d j * v i j ^ 2)
    (fun i hi j hj => div_nonneg (sq_nonneg _) (hw i hi j hj).le) (fun i hi j hj => mul_nonneg (hw i hi j hj).le (sq_nonneg _))
    (fun i hi j hj => le_of_eq (by
      have := (hw i hi j hj).ne'
      rw [← mul_assoc, div_mul_cancel₀ _ this, mul_pow]))
  rw [← g.int_pot_sq] at h1
  have h2 := h1.trans (mul_le_mul_of_nonneg_right hM hp)
  have e1 : (∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, M i j * v i j) - ∫ p, ρ p * g.pot v p ∂mu X Z
      = ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, (M i j - ∫ p in g.R.cell i ×ˢ g.z.cell j, ρ p ∂mu X Z) * v i j := by
    rw [g.integral_mul_pot hρ, ← Finset.sum_sub_distrib]
    simp_rw [← Finset.sum_sub_distrib, sub_mul]
  rw [e1]
  generalize (∫ p, g.pot v p ^ 2 ∂mu X Z) = Q at *
  refine abs_le_of_sq_le_sq (h2.trans ?_) (by positivity)
  have h3 : Q ≤ ((1 + Q) / 2) ^ 2 := by nlinarith [sq_nonneg (Q - 1)]
  rw [mul_pow]; exact mul_le_mul_of_nonneg_left h3 (sq_nonneg e)

/-- masses right cell by cell are right in the mean square -/
theorem massL2_of_mass {ρ : ℝ × ℝ → ℝ} {M : ℕ → ℕ → ℝ} {e : ℝ} (hM : g.Mass ρ M e) : g.MassL2 ρ M (e * √(X ^ 2 / 2 * Z)) := by
  have hZ := g.z.L_pos
  unfold Grid.MassL2
  rw [mul_pow, Real.sq_sqrt (by positivity), ← sum_vol g, Finset.mul_sum]
  simp_rw [Finset.mul_sum]
  refine sum2_le fun i hi j hj => ?_
  have hw : 0 < g.ring i * g.z.d j := mul_pos (g.ring_pos hi) (g.z.d_pos hj)
  rw [div_le_iff₀ hw]
  have h := pow_le_pow_left₀ (abs_nonneg _) (hM i hi j hj) 2
  rw [sq_abs] at h
  linarith
end GRD1.PP

namespace GRD1
theorem weightsL2 (K : SOB1.Coef) : WeightsL2 K := by
  intro X Z hX hZ ρ hρ
  have hS : 0 ≤ K.c / K.a0 ^ 2 := by have := K.c_pos; positivity
  set A := (1 / 2 + 1 / (2 * X)) * (K.c / K.a0 ^ 2) / 2 with hA
  have hA0 : 0 ≤ A := by rw [hA]; positivity
  refine ⟨A + 1 / 2, fun e he g hg M hM b v => ?_⟩
  have h1 := PP.faces_err g K he hg b v
  have h2 := PP.mass_err g (hρ.integrable one_le_two) he hM v
  rw [← hA] at h1
  have h3 : (∫ p, K.Pf (g.fieldz b v p) ∂mu X Z) / 2
      = (∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.gap j / 2 * K.Pf (g.facez b v i j))
        + ∑ i ∈ Finset.range g.R.N, g.ring i * g.z.c 0 / 2 * K.Pf (g.plane v i) := by
    rw [g.integral_fieldz (φ := fun w => K.Pf w) (PP.Pf_at_zero K), add_div, Finset.sum_div, Finset.sum_div]
    simp_rw [Finset.sum_div, smul_eq_mul]
    congr 1
    · exact PP.sum2_congr fun i _ j _ => by ring
    · exact Finset.sum_congr rfl fun i _ => by ring
  rw [h3]
  unfold Grid.energy
  have hp : 0 ≤ ∫ p, g.pot v p ^ 2 ∂mu X Z := integral_nonneg fun _ => sq_nonneg _
  have hR : 0 ≤ ∫ p, ‖g.fieldR b v p‖ ^ 2 ∂mu X Z := integral_nonneg fun _ => sq_nonneg _
  generalize (∫ p, g.pot v p ^ 2 ∂mu X Z) = p at *
  generalize (∫ p, ‖g.fieldR b v p‖ ^ 2 ∂mu X Z) = q at *
  have h4 : 0 ≤ e * (A * (1 + p) + 1 / 2 * q) := by positivity
  rw [abs_le] at h1 h2 ⊢
  constructor <;> nlinarith [h1.1, h1.2, h2.1, h2.2, h4]
theorem weights (K : SOB1.Coef) : Weights K := by
  intro X Z hX hZ ρ hρ
  obtain ⟨C, hC⟩ := weightsL2 K X Z hX hZ ρ (memLp_mu hρ 2)
  set l := max 1 √(X ^ 2 / 2 * Z) with hl
  refine ⟨C * l, fun e he g hg M hM b v => ?_⟩
  have hl1 : 1 ≤ l := le_max_left _ _
  have hle : e ≤ e * l := le_mul_of_one_le_right he hl1
  have hM' : g.MassL2 ρ M (e * l) := (PP.massL2_of_mass g hM).trans
    (pow_le_pow_left₀ (mul_nonneg he (Real.sqrt_nonneg _)) (mul_le_mul_of_nonneg_left (le_max_right _ _) he) 2)
  have h := hC (e * l) (he.trans hle) g ⟨hg.1.mono hle, hg.2.mono hle⟩ M hM' b v
  rwa [show C * (e * l) = C * l * e by ring] at h
end GRD1
#print axioms GRD1.weightsL2
#print axioms GRD1.weights
