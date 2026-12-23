import GRD1_Basic

/-! GRD1, shared facts II: the lattice potential and the two face fields: linear in the values, integrals as sums over blocks, square integrable. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1

@[simp] theorem vec_zero (a b : ℝ) : vec a b 0 = a := rfl
@[simp] theorem vec_one (a b : ℝ) : vec a b 1 = b := rfl
theorem vec_comb (s t a b a' b' : ℝ) : vec (s * a + t * a') (s * b + t * b') = s • vec a b + t • vec a' b' := by
  ext i; fin_cases i <;> simp [vec]
theorem norm_sq_two (w : Ve 2) : ‖w‖ ^ 2 = w 0 ^ 2 + w 1 ^ 2 := by
  rw [EuclideanSpace.norm_sq_eq]; simp [Fin.sum_univ_two]
theorem norm_vec_sq (a b : ℝ) : ‖vec a b‖ ^ 2 = a ^ 2 + b ^ 2 := by rw [norm_sq_two]; rfl

namespace Row
variable {L : ℝ} (r : Row L)
theorem slope_comb (s t : ℝ) (u u' : ℕ → ℝ) (b b' : ℝ) (i : ℕ) :
    r.slope (fun k => s * u k + t * u' k) (s * b + t * b') i = s * r.slope u b i + t * r.slope u' b' i := by
  unfold slope; split_ifs <;> ring
theorem mid_comb (s t : ℝ) (u u' : ℕ → ℝ) (i : ℕ) : r.mid (fun k => s * u k + t * u' k) i = s * r.mid u i + t * r.mid u' i := by
  unfold mid; split_ifs <;> ring
theorem toFace_comb (s t : ℝ) (u u' : ℕ → ℝ) (i : ℕ) : r.toFace (fun k => s * u k + t * u' k) i = s * r.toFace u i + t * r.toFace u' i := by
  unfold toFace; split_ifs <;> ring
theorem meas_cell (i : ℕ) : MeasurableSet (r.cell i) := measurableSet_Ioo
theorem meas_dual (i : ℕ) : MeasurableSet (r.dual i) := measurableSet_Ioo
theorem disj_cell : Disj r.N r.cell := fun _ hi _ hj h => r.cell_disj hi hj h
theorem disj_dual : Disj r.N r.dual := fun _ hi _ hj h => r.dual_disj hi hj h
end Row
theorem meas_strip (a b : ℝ) (_i : ℕ) : MeasurableSet ((fun _ : ℕ => Ioo a b) _i) := measurableSet_Ioo
theorem disj_one (A : ℕ → Set ℝ) : Disj 1 A := fun i hi j hj h => absurd (show i = j by omega) h

namespace Grid
variable {X Z : ℝ} (g : Grid X Z)

theorem ring_eq (i : ℕ) : g.ring i = g.R.d i * g.R.c i := by unfold ring Row.d Row.c; ring
theorem ring_pos {i : ℕ} (hi : i < g.R.N) : 0 < g.ring i := by rw [ring_eq]; exact mul_pos (g.R.d_pos hi) (g.R.c_pos hi)

/-! ### linear in (wall values, cell values) -/
theorem faceR_comb (s t : ℝ) (b b' : ℝ × ℝ → ℝ) (v v' : ℕ → ℕ → ℝ) (i j : ℕ) :
    g.faceR (fun p => s * b p + t * b' p) (fun k l => s * v k l + t * v' k l) i j = s • g.faceR b v i j + t • g.faceR b' v' i j := by
  unfold faceR
  rw [← vec_comb, ← g.R.slope_comb s t (fun k => v k j) (fun k => v' k j), ← g.R.toFace_comb]
  have h : (fun k => g.z.mid (fun l => s * v k l + t * v' k l) j) = fun k => s * g.z.mid (v k) j + t * g.z.mid (v' k) j :=
    funext fun k => g.z.mid_comb s t (v k) (v' k) j
  rw [h]
theorem facez_comb (s t : ℝ) (b b' : ℝ × ℝ → ℝ) (v v' : ℕ → ℕ → ℝ) (i j : ℕ) :
    g.facez (fun p => s * b p + t * b' p) (fun k l => s * v k l + t * v' k l) i j = s • g.facez b v i j + t • g.facez b' v' i j := by
  unfold facez
  rw [← vec_comb, ← g.z.slope_comb s t (v i) (v' i), ← g.z.toFace_comb]
  have h : (fun k => g.R.mid (fun l => s * v l k + t * v' l k) i) = fun k => s * g.R.mid (fun l => v l k) i + t * g.R.mid (fun l => v' l k) i :=
    funext fun k => g.R.mid_comb s t (fun l => v l k) (fun l => v' l k) i
  rw [h]
theorem plane_comb (s t : ℝ) (v v' : ℕ → ℕ → ℝ) (i : ℕ) :
    g.plane (fun k l => s * v k l + t * v' k l) i = s • g.plane v i + t • g.plane v' i := by
  unfold plane
  rw [← vec_comb, ← g.R.mid_comb s t (fun l => v l 0) (fun l => v' l 0)]; simp
theorem pot_comb (s t : ℝ) (v v' : ℕ → ℕ → ℝ) (p : ℝ × ℝ) : g.pot (fun k l => s * v k l + t * v' k l) p = s * g.pot v p + t * g.pot v' p := by
  unfold pot
  rw [step_add (fun i j => s * v i j) (fun i j => t * v' i j)]
  exact congrArg₂ (· + ·) (step_smul s v p) (step_smul t v' p)
theorem fieldR_comb (s t : ℝ) (b b' : ℝ × ℝ → ℝ) (v v' : ℕ → ℕ → ℝ) (p : ℝ × ℝ) :
    g.fieldR (fun p => s * b p + t * b' p) (fun k l => s * v k l + t * v' k l) p = s • g.fieldR b v p + t • g.fieldR b' v' p := by
  unfold fieldR
  rw [show g.faceR (fun p => s * b p + t * b' p) (fun k l => s * v k l + t * v' k l) = fun i j => s • g.faceR b v i j + t • g.faceR b' v' i j from
    funext fun i => funext fun j => g.faceR_comb s t b b' v v' i j, step_add (fun i j => s • g.faceR b v i j) (fun i j => t • g.faceR b' v' i j)]
  exact congrArg₂ (· + ·) (step_smul s _ p) (step_smul t _ p)
theorem fieldz_comb (s t : ℝ) (b b' : ℝ × ℝ → ℝ) (v v' : ℕ → ℕ → ℝ) (p : ℝ × ℝ) :
    g.fieldz (fun p => s * b p + t * b' p) (fun k l => s * v k l + t * v' k l) p = s • g.fieldz b v p + t • g.fieldz b' v' p := by
  unfold fieldz
  rw [show g.facez (fun p => s * b p + t * b' p) (fun k l => s * v k l + t * v' k l) = fun i j => s • g.facez b v i j + t • g.facez b' v' i j from
    funext fun i => funext fun j => g.facez_comb s t b b' v v' i j,
    show (fun i (_ : ℕ) => g.plane (fun k l => s * v k l + t * v' k l) i) = fun i _ => s • g.plane v i + t • g.plane v' i from
    funext fun i => funext fun _ => g.plane_comb s t v v' i,
    step_add (fun i j => s • g.facez b v i j) (fun i j => t • g.facez b' v' i j), step_add (fun i _ => s • g.plane v i) (fun i _ => t • g.plane v' i),
    step_smul s (g.facez b v), step_smul t (g.facez b' v'), step_smul s (fun i _ => g.plane v i), step_smul t (fun i _ => g.plane v' i),
    smul_add, smul_add]
  abel
/-- differences do not see the wall values -/
theorem pot_sub (v v' : ℕ → ℕ → ℝ) (p : ℝ × ℝ) : g.pot v p - g.pot v' p = g.pot (fun k l => v k l - v' k l) p := by
  have h := g.pot_comb 1 (-1) v v' p
  simp only [one_mul, neg_mul, ← sub_eq_add_neg] at h; exact h.symm
theorem fieldR_sub (b b' : ℝ × ℝ → ℝ) (v v' : ℕ → ℕ → ℝ) (p : ℝ × ℝ) :
    g.fieldR b v p - g.fieldR b' v' p = g.fieldR (fun p => b p - b' p) (fun k l => v k l - v' k l) p := by
  have h := g.fieldR_comb 1 (-1) b b' v v' p
  simp only [one_mul, neg_mul, ← sub_eq_add_neg, one_smul, neg_smul] at h; exact h.symm
theorem fieldz_sub (b b' : ℝ × ℝ → ℝ) (v v' : ℕ → ℕ → ℝ) (p : ℝ × ℝ) :
    g.fieldz b v p - g.fieldz b' v' p = g.fieldz (fun p => b p - b' p) (fun k l => v k l - v' k l) p := by
  have h := g.fieldz_comb 1 (-1) b b' v v' p
  simp only [one_mul, neg_mul, ← sub_eq_add_neg, one_smul, neg_smul] at h; exact h.symm
theorem fieldR_sub_same (b : ℝ × ℝ → ℝ) (v v' : ℕ → ℕ → ℝ) (p : ℝ × ℝ) : g.fieldR b v p - g.fieldR b v' p = g.fieldR 0 (fun k l => v k l - v' k l) p := by
  rw [fieldR_sub]; congr 1; funext q; exact sub_self _
theorem fieldz_sub_same (b : ℝ × ℝ → ℝ) (v v' : ℕ → ℕ → ℝ) (p : ℝ × ℝ) : g.fieldz b v p - g.fieldz b v' p = g.fieldz 0 (fun k l => v k l - v' k l) p := by
  rw [fieldz_sub]; congr 1; funext q; exact sub_self _

/-! ### measures of the blocks -/
theorem mu_cell {i j : ℕ} (hi : i < g.R.N) (hj : j < g.z.N) : (mu X Z).real (g.R.cell i ×ˢ g.z.cell j) = g.ring i * g.z.d j := by
  unfold Row.cell
  rw [mu_block (g.R.f_nonneg hi.le) (g.R.up i hi).le (g.R.f_le_L hi) (g.z.f_nonneg hj.le) (g.z.up j hj).le (g.z.f_le_L hj)]; rfl
theorem mu_dualR {i j : ℕ} (hi : i < g.R.N) (hj : j < g.z.N) :
    (mu X Z).real (g.R.dual i ×ˢ g.z.cell j) = g.R.gap i * ((g.R.c i + g.R.next i) / 2) * g.z.d j := by
  unfold Row.cell Row.dual
  rw [mu_block (g.R.c_pos hi).le (g.R.c_lt_next hi).le (g.R.next_le_L hi) (g.z.f_nonneg hj.le) (g.z.up j hj).le (g.z.f_le_L hj)]
  unfold Row.gap Row.d; ring
theorem mu_dualz {i j : ℕ} (hi : i < g.R.N) (hj : j < g.z.N) : (mu X Z).real (g.R.cell i ×ˢ g.z.dual j) = g.ring i * g.z.gap j := by
  unfold Row.cell Row.dual
  rw [mu_block (g.R.f_nonneg hi.le) (g.R.up i hi).le (g.R.f_le_L hi) (g.z.c_pos hj).le (g.z.c_lt_next hj).le (g.z.next_le_L hj)]; rfl
theorem mu_strip {i : ℕ} (hi : i < g.R.N) : (mu X Z).real (g.R.cell i ×ˢ Ioo 0 (g.z.c 0)) = g.ring i * g.z.c 0 := by
  unfold Row.cell
  rw [mu_block (g.R.f_nonneg hi.le) (g.R.up i hi).le (g.R.f_le_L hi) le_rfl (g.z.c_pos g.z.N_pos).le (g.z.c_lt_L g.z.N_pos).le, sub_zero]; rfl

/-! ### integrals of functions of the lattice potential and fields -/
section Int
variable {F : Type} [NormedAddCommGroup F] [NormedSpace ℝ F] [CompleteSpace F]
theorem integral_pot {φ : ℝ → F} (h0 : φ 0 = 0) (v : ℕ → ℕ → ℝ) :
    ∫ p, φ (g.pot v p) ∂mu X Z = ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, (g.ring i * g.z.d j) • φ (v i j) := by
  unfold pot
  simp_rw [comp_step g.R.disj_cell g.z.disj_cell φ h0]
  rw [integral_step _ g.R.meas_cell g.z.meas_cell]
  exact Finset.sum_congr rfl fun i hi => Finset.sum_congr rfl fun j hj => by rw [g.mu_cell (Finset.mem_range.1 hi) (Finset.mem_range.1 hj)]
theorem integral_fieldR {φ : Ve 2 → F} (h0 : φ 0 = 0) (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ) :
    ∫ p, φ (g.fieldR b v p) ∂mu X Z = ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N,
      (g.R.gap i * ((g.R.c i + g.R.next i) / 2) * g.z.d j) • φ (g.faceR b v i j) := by
  unfold fieldR
  simp_rw [comp_step g.R.disj_dual g.z.disj_cell φ h0]
  rw [integral_step _ g.R.meas_dual g.z.meas_cell]
  exact Finset.sum_congr rfl fun i hi => Finset.sum_congr rfl fun j hj => by rw [g.mu_dualR (Finset.mem_range.1 hi) (Finset.mem_range.1 hj)]
omit [NormedSpace ℝ F] [CompleteSpace F] in
/-- below the first centre only the plane's part counts, above it only the z-faces' part -/
theorem comp_fieldz {φ : Ve 2 → F} (h0 : φ 0 = 0) (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ) (p : ℝ × ℝ) :
    φ (g.fieldz b v p) = step g.R.N g.z.N g.R.cell g.z.dual (fun i j => φ (g.facez b v i j)) p
      + step g.R.N 1 g.R.cell (fun _ => Ioo 0 (g.z.c 0)) (fun i _ => φ (g.plane v i)) p := by
  unfold fieldz
  by_cases h : p.2 ∈ Ioo 0 (g.z.c 0)
  · rw [step_of_notMem fun i _ j hj hp => g.z.strip_dual hj h hp.2, step_of_notMem fun i _ j hj hp => g.z.strip_dual hj h hp.2,
      zero_add, zero_add, comp_step g.R.disj_cell (disj_one _) φ h0]
  · rw [step_of_notMem (N := g.R.N) (M := 1) fun i _ j _ hp => h hp.2, step_of_notMem (N := g.R.N) (M := 1) fun i _ j _ hp => h hp.2,
      add_zero, add_zero, comp_step g.R.disj_cell g.z.disj_dual φ h0]
theorem integral_fieldz {φ : Ve 2 → F} (h0 : φ 0 = 0) (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ) :
    ∫ p, φ (g.fieldz b v p) ∂mu X Z = (∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, (g.ring i * g.z.gap j) • φ (g.facez b v i j))
      + ∑ i ∈ Finset.range g.R.N, (g.ring i * g.z.c 0) • φ (g.plane v i) := by
  simp_rw [g.comp_fieldz h0]
  rw [integral_add (integrable_step _ g.R.meas_cell g.z.meas_dual _)
      (integrable_step _ g.R.meas_cell (meas_strip 0 (g.z.c 0)) _),
    integral_step _ g.R.meas_cell g.z.meas_dual, integral_step _ g.R.meas_cell (meas_strip 0 (g.z.c 0))]
  congr 1
  · exact Finset.sum_congr rfl fun i hi => Finset.sum_congr rfl fun j hj => by rw [g.mu_dualz (Finset.mem_range.1 hi) (Finset.mem_range.1 hj)]
  · exact Finset.sum_congr rfl fun i hi => by rw [Finset.sum_range_one, g.mu_strip (Finset.mem_range.1 hi)]
end Int
theorem int_pot_sq (v : ℕ → ℕ → ℝ) :
    ∫ p, g.pot v p ^ 2 ∂mu X Z = ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.d j * v i j ^ 2 :=
  g.integral_pot (φ := fun s : ℝ => s ^ 2) (by simp) v
theorem int_fieldR_sq (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ) :
    ∫ p, ‖g.fieldR b v p‖ ^ 2 ∂mu X Z = ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N,
      g.R.gap i * ((g.R.c i + g.R.next i) / 2) * g.z.d j * ‖g.faceR b v i j‖ ^ 2 :=
  g.integral_fieldR (φ := fun w => ‖w‖ ^ 2) (by simp) b v
theorem int_fieldz_sq (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ) :
    ∫ p, ‖g.fieldz b v p‖ ^ 2 ∂mu X Z = (∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.gap j * ‖g.facez b v i j‖ ^ 2)
      + ∑ i ∈ Finset.range g.R.N, g.ring i * g.z.c 0 * ‖g.plane v i‖ ^ 2 :=
  g.integral_fieldz (φ := fun w => ‖w‖ ^ 2) (by simp) b v
theorem memLp_pot (v : ℕ → ℕ → ℝ) (s : ENNReal) : MemLp (g.pot v) s (mu X Z) :=
  memLp_step _ g.R.meas_cell g.z.meas_cell _ s
theorem memLp_fieldR (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ) (s : ENNReal) : MemLp (g.fieldR b v) s (mu X Z) :=
  memLp_step _ g.R.meas_dual g.z.meas_cell _ s
theorem memLp_fieldz (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ) (s : ENNReal) : MemLp (g.fieldz b v) s (mu X Z) := by
  have h1 : MemLp (step g.R.N g.z.N g.R.cell g.z.dual (g.facez b v)) s (mu X Z) := memLp_step _ g.R.meas_cell g.z.meas_dual _ s
  have h2 : MemLp (step g.R.N 1 g.R.cell (fun _ => Ioo 0 (g.z.c 0)) (fun i _ => g.plane v i)) s (mu X Z) :=
    memLp_step _ g.R.meas_cell (meas_strip 0 (g.z.c 0)) _ s
  exact h1.add h2
/-- a density against the lattice potential: the cell masses times the values -/
theorem integral_mul_pot {ρ : ℝ × ℝ → ℝ} (hρ : Integrable ρ (mu X Z)) (v : ℕ → ℕ → ℝ) :
    ∫ p, ρ p * g.pot v p ∂mu X Z = ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, (∫ p in g.R.cell i ×ˢ g.z.cell j, ρ p ∂mu X Z) * v i j := by
  have hS : ∀ i j, MeasurableSet (g.R.cell i ×ˢ g.z.cell j) := fun i j => measurableSet_Ioo.prod measurableSet_Ioo
  have e : ∀ p, ρ p * g.pot v p = ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, (g.R.cell i ×ˢ g.z.cell j).indicator (fun q => ρ q * v i j) p := by
    intro p; unfold pot step
    rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun j _ => ?_
    by_cases h : p ∈ g.R.cell i ×ˢ g.z.cell j
    · simp only [indicator_of_mem h]
    · simp only [indicator_of_notMem h, mul_zero]
  simp_rw [e]
  rw [integral_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => (hρ.mul_const _).indicator (hS i j)]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [integral_finsetSum _ fun j _ => (hρ.mul_const _).indicator (hS i j)]
  exact Finset.sum_congr rfl fun j _ => by rw [integral_indicator (hS i j), integral_mul_const]
end Grid

/-! ## Continuous functions and mean squares on the rectangle -/
section Cont
variable {X Z : ℝ} {E : Type} [NormedAddCommGroup E]
theorem memLp_mu {f : ℝ × ℝ → E} (hf : Continuous f) (s : ENNReal) : MemLp f s (mu X Z) := by
  obtain ⟨C, hC⟩ := (isCompact_Icc.prod isCompact_Icc : IsCompact (Icc 0 X ×ˢ Icc 0 Z)).exists_bound_of_continuousOn hf.continuousOn
  refine MemLp.of_bound hf.aestronglyMeasurable C ?_
  filter_upwards [ae_mu] with p hp
  exact hC p ⟨Ioo_subset_Icc_self hp.1, Ioo_subset_Icc_self hp.2⟩
theorem integrable_mu {f : ℝ × ℝ → E} (hf : Continuous f) : Integrable f (mu X Z) := memLp_one_iff_integrable.1 (memLp_mu hf 1)
theorem grad_continuous {φ : ℝ × ℝ → ℝ} (hφ : ContDiff ℝ 1 φ) : Continuous (grad φ) := by
  have h : Continuous (fderiv ℝ φ) := hφ.continuous_fderiv one_ne_zero
  unfold grad vec
  exact (PiLp.continuous_toLp 2 _).comp (continuous_pi fun i => by fin_cases i <;> simp <;> fun_prop)
theorem grad_comb {φ ψ : ℝ × ℝ → ℝ} (hφ : ContDiff ℝ 1 φ) (hψ : ContDiff ℝ 1 ψ) (s t : ℝ) (p : ℝ × ℝ) :
    grad (fun q => s * φ q + t * ψ q) p = s • grad φ p + t • grad ψ p := by
  have h1 : DifferentiableAt ℝ φ p := (hφ.differentiable one_ne_zero) p
  have h2 : DifferentiableAt ℝ ψ p := (hψ.differentiable one_ne_zero) p
  unfold grad
  rw [fderiv_fun_add (h1.const_mul s) (h2.const_mul t), fderiv_const_mul h1, fderiv_const_mul h2, ← vec_comb]
  rfl
/-- mean square at most eps^2 is what the statements write as eLpNorm at most eps -/
theorem eLpNorm_le_of_sq {Ω : Type} [MeasurableSpace Ω] {ν : Measure Ω} {f : Ω → E} (hf : MemLp f 2 ν) {ε : ℝ} (hε : 0 ≤ ε)
    (h : ∫ x, ‖f x‖ ^ 2 ∂ν ≤ ε ^ 2) : eLpNorm f 2 ν ≤ ENNReal.ofReal ε := by
  rw [hf.eLpNorm_eq_integral_rpow_norm (by norm_num) (by norm_num)]
  refine ENNReal.ofReal_le_ofReal ?_
  simp only [ENNReal.toReal_ofNat, Real.rpow_ofNat]
  rw [← one_div, ← Real.sqrt_eq_rpow]
  exact Real.sqrt_le_iff.2 ⟨hε, h⟩
theorem sq_le_of_eLpNorm {Ω : Type} [MeasurableSpace Ω] {ν : Measure Ω} {f : Ω → E} (hf : MemLp f 2 ν) {ε : ℝ} (hε : 0 ≤ ε)
    (h : eLpNorm f 2 ν ≤ ENNReal.ofReal ε) : ∫ x, ‖f x‖ ^ 2 ∂ν ≤ ε ^ 2 := by
  rw [hf.eLpNorm_eq_integral_rpow_norm (by norm_num) (by norm_num), ENNReal.ofReal_le_ofReal_iff hε] at h
  simp only [ENNReal.toReal_ofNat, Real.rpow_ofNat] at h
  rw [← one_div, ← Real.sqrt_eq_rpow] at h
  exact (Real.sqrt_le_left hε).1 h
end Cont
end GRD1
