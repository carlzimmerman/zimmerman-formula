import GRD1_P

/-! GRD1, part F: the solver's lattice has exactly one state of least energy. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PP

/-! ### the energy sees the cells only -/
section Congr
variable {L : ℝ} (r : Row L) {u u' : ℕ → ℝ} {i : ℕ}
theorem slope_congr (h : ∀ k < r.N, u k = u' k) (hi : i < r.N) (b : ℝ) : r.slope u b i = r.slope u' b i := by
  unfold Row.slope; split_ifs with h1
  · rw [h _ h1, h _ hi]
  · rw [h _ hi]
theorem mid_congr (h : ∀ k < r.N, u k = u' k) (hi : i < r.N) : r.mid u i = r.mid u' i := by
  have h2 := r.two
  unfold Row.mid; split_ifs with h0 h1
  · rw [h 1 (by omega), h 0 (by omega)]
  · rw [h _ h1, h (i - 1) (by omega)]
  · rw [h _ hi, h (i - 1) (by omega)]
theorem toFace_congr (h : ∀ k < r.N, u k = u' k) (hi : i < r.N) : r.toFace u i = r.toFace u' i := by
  unfold Row.toFace; split_ifs with h1
  · rw [h _ h1, h _ hi]
  · rw [h _ hi]
end Congr

variable {X Z : ℝ} (g : Grid X Z) (K : SOB1.Coef) (b : ℝ × ℝ → ℝ) (M : ℕ → ℕ → ℝ)
theorem energy_congr {v v' : ℕ → ℕ → ℝ} (h : ∀ i < g.R.N, ∀ j < g.z.N, v i j = v' i j) : g.energy K b M v = g.energy K b M v' := by
  have h1 : ∀ i < g.R.N, ∀ j < g.z.N, g.faceR b v i j = g.faceR b v' i j := fun i hi j hj => by
    unfold Grid.faceR
    rw [slope_congr g.R (fun k hk => h k hk j hj) hi, toFace_congr g.R (fun k hk => mid_congr g.z (h k hk) hj) hi]
  have h2 : ∀ i < g.R.N, ∀ j < g.z.N, g.facez b v i j = g.facez b v' i j := fun i hi j hj => by
    unfold Grid.facez
    rw [slope_congr g.z (h i hi) hj, toFace_congr g.z (fun k hk => mid_congr g.R (fun l hl => h l hl k hk) hi) hj]
  have h3 : ∀ i < g.R.N, g.plane v i = g.plane v' i := fun i hi => by
    unfold Grid.plane
    rw [mid_congr g.R (fun l hl => h l hl 0 g.z.N_pos) hi]
  unfold Grid.energy
  congr 1
  · congr 1
    · congr 1
      · exact sum2_congr fun i hi j hj => by rw [h1 i hi j hj]
      · exact sum2_congr fun i hi j hj => by rw [h2 i hi j hj]
    · exact Finset.sum_congr rfl fun i hi => by rw [h3 i (Finset.mem_range.1 hi)]
  · exact sum2_congr fun i hi j hj => by rw [h i hi j hj]

/-! ### the energy is continuous -/
section Cont
variable {T : Type} [TopologicalSpace T]
theorem cont_slope {L : ℝ} (r : Row L) {u : ℕ → T → ℝ} (h : ∀ k, Continuous (u k)) (b : ℝ) (i : ℕ) :
    Continuous fun w => r.slope (fun k => u k w) b i := by
  unfold Row.slope; split_ifs
  · exact ((h _).sub (h _)).div_const _
  · exact (continuous_const.sub (h _)).div_const _
theorem cont_mid {L : ℝ} (r : Row L) {u : ℕ → T → ℝ} (h : ∀ k, Continuous (u k)) (i : ℕ) :
    Continuous fun w => r.mid (fun k => u k w) i := by
  unfold Row.mid; split_ifs
  · exact ((h _).sub (h _)).div_const _
  · exact ((h _).sub (h _)).div_const _
  · exact ((h _).sub (h _)).div_const _
theorem cont_toFace {L : ℝ} (r : Row L) {u : ℕ → T → ℝ} (h : ∀ k, Continuous (u k)) (i : ℕ) :
    Continuous fun w => r.toFace (fun k => u k w) i := by
  unfold Row.toFace; split_ifs
  · exact ((h _).const_mul _).add ((h _).const_mul _)
  · exact h _
theorem cont_vec {a c : T → ℝ} (ha : Continuous a) (hc : Continuous c) : Continuous fun w => vec (a w) (c w) := by
  unfold vec
  exact (PiLp.continuous_toLp 2 _).comp (continuous_pi fun i => by fin_cases i <;> simpa)
theorem cont_energy {v : ℕ → ℕ → T → ℝ} (h : ∀ i j, Continuous (v i j)) : Continuous fun w => g.energy K b M (fun i j => v i j w) := by
  unfold Grid.energy
  refine ((Continuous.add ?_ ?_).add ?_).add ?_
  · refine continuous_finsetSum _ fun i _ => continuous_finsetSum _ fun j _ => (K.Pf_continuous.comp ?_).const_mul _
    exact cont_vec (cont_slope g.R (fun k => h k j) _ i) (cont_toFace g.R (u := fun k w => g.z.mid (fun l => v k l w) j) (fun k => cont_mid g.z (h k) j) i)
  · refine continuous_finsetSum _ fun i _ => continuous_finsetSum _ fun j _ => (K.Pf_continuous.comp ?_).const_mul _
    exact cont_vec (cont_toFace g.z (u := fun k w => g.R.mid (fun l => v l k w) i) (fun k => cont_mid g.R (fun l => h l k) i) j) (cont_slope g.z (h i) _ j)
  · refine continuous_finsetSum _ fun i _ => (K.Pf_continuous.comp ?_).const_mul _
    exact cont_vec (cont_mid g.R (fun l => h l 0) i) continuous_const
  · exact continuous_finsetSum _ fun i _ => continuous_finsetSum _ fun j _ => (h i j).const_mul _
end Cont

/-! ### the energy grows like the square of the state -/
theorem facez_sub_same (v v' : ℕ → ℕ → ℝ) (i j : ℕ) : g.facez b v i j - g.facez b v' i j = g.facez 0 (fun k l => v k l - v' k l) i j := by
  have h := g.facez_comb 1 (-1) b b v v' i j
  simp only [one_mul, neg_mul, ← sub_eq_add_neg, one_smul, neg_smul, sub_self] at h; exact h.symm

theorem energy_ge : ∃ B : ℝ, ∀ v : ℕ → ℕ → ℝ,
    (∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, (K.c / K.a0 ^ 2 / (8 * Z ^ 2) * (g.ring i * g.z.d j) * v i j ^ 2 + M i j * v i j)) - B
      ≤ g.energy K b M v := by
  have hZ := g.z.L_pos
  have hS : 0 < K.c / K.a0 ^ 2 := by have := K.c_pos; have := K.a0_pos; positivity
  set S := K.c / K.a0 ^ 2 with hSd
  refine ⟨∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.gap j / 2 * (S / 2 * ‖g.facez b (fun _ _ => 0) i j‖ ^ 2 + 2 * K.c), fun v => ?_⟩
  have h0 := poinc_sum g v
  set Q := ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.d j * v i j ^ 2 with hQ
  set T := ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.gap j * ‖g.facez 0 v i j‖ ^ 2 with hT
  have h1 : (∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, (S / (8 * Z ^ 2) * (g.ring i * g.z.d j) * v i j ^ 2 + M i j * v i j))
      = S / (8 * Z ^ 2) * Q + ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, M i j * v i j := by
    simp_rw [Finset.sum_add_distrib, hQ, Finset.mul_sum, mul_assoc]
  have h2 : S / (8 * Z ^ 2) * Q ≤ S / 8 * T := by
    have h := mul_le_mul_of_nonneg_left h0 (show 0 ≤ S / (8 * Z ^ 2) by positivity)
    have e1 : S / (8 * Z ^ 2) * (Z ^ 2 * T) = S / 8 * T := by field_simp
    rwa [e1] at h
  have h3 : S / 8 * T - (∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.gap j / 2 * (S / 2 * ‖g.facez b (fun _ _ => 0) i j‖ ^ 2 + 2 * K.c))
      ≤ ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.gap j / 2 * K.Pf (g.facez b v i j) := by
    rw [hT, Finset.mul_sum, ← Finset.sum_sub_distrib]
    simp_rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
    refine sum2_le fun i hi j hj => ?_
    have hw : 0 ≤ g.ring i * g.z.gap j / 2 := by have := g.ring_pos hi; have := g.z.gap_pos hj; positivity
    have h4 := K.Pf_ge (g.facez b v i j)
    rw [← hSd] at h4
    have h5 := facez_sub_same g b v (fun _ _ => 0) i j
    simp only [sub_zero] at h5
    have h6 : ‖g.facez 0 v i j‖ ^ 2 ≤ 2 * ‖g.facez b v i j‖ ^ 2 + 2 * ‖g.facez b (fun _ _ => 0) i j‖ ^ 2 := by
      rw [← h5]
      have h7 := norm_sub_le (g.facez b v i j) (g.facez b (fun _ _ => 0) i j)
      have h8 := norm_nonneg (g.facez b v i j - g.facez b (fun _ _ => 0) i j)
      nlinarith [sq_nonneg (‖g.facez b v i j‖ - ‖g.facez b (fun _ _ => 0) i j‖)]
    have h9 : S / 4 * ‖g.facez 0 v i j‖ ^ 2 - (S / 2 * ‖g.facez b (fun _ _ => 0) i j‖ ^ 2 + 2 * K.c) ≤ K.Pf (g.facez b v i j) := by
      have := mul_le_mul_of_nonneg_left h6 (show 0 ≤ S / 4 by positivity)
      linarith
    have h10 := mul_le_mul_of_nonneg_left h9 hw
    linarith
  have h4 : 0 ≤ ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.R.f (i + 1) * g.z.d j * g.R.gap i / 2 * K.Pf (g.faceR b v i j) :=
    sum2_nonneg fun i hi j hj => mul_nonneg (div_nonneg (mul_nonneg (mul_nonneg (g.R.f_nonneg hi) (g.z.d_pos hj).le) (g.R.gap_pos hi).le) (by norm_num)) (K.Pf_nonneg _)
  have h5 : 0 ≤ ∑ i ∈ Finset.range g.R.N, g.ring i * g.z.c 0 / 2 * K.Pf (g.plane v i) :=
    Finset.sum_nonneg fun i hi => mul_nonneg (div_nonneg (mul_nonneg (g.ring_pos (Finset.mem_range.1 hi)).le (g.z.c_pos g.z.N_pos).le) (by norm_num)) (K.Pf_nonneg _)
  rw [h1]; unfold Grid.energy; linarith

/-- states of bounded energy are bounded -/
theorem bounded_of_energy (E : ℝ) : ∃ D : ℝ, 0 ≤ D ∧ ∀ v : ℕ → ℕ → ℝ, g.energy K b M v ≤ E → ∀ i < g.R.N, ∀ j < g.z.N, |v i j| ≤ D := by
  obtain ⟨B, hB⟩ := energy_ge g K b M
  have hZ := g.z.L_pos
  have hS : 0 < K.c / K.a0 ^ 2 / (8 * Z ^ 2) := by have := K.c_pos; have := K.a0_pos; positivity
  set q : ℕ → ℕ → ℝ := fun i j => K.c / K.a0 ^ 2 / (8 * Z ^ 2) * (g.ring i * g.z.d j) with hq
  have hq0 : ∀ i < g.R.N, ∀ j < g.z.N, 0 < q i j := fun i hi j hj => mul_pos hS (mul_pos (g.ring_pos hi) (g.z.d_pos hj))
  set D := E + B + ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, M i j ^ 2 / (2 * q i j) with hD
  have hpos : ∀ i < g.R.N, ∀ j < g.z.N, 0 ≤ 1 + 2 * |D| / q i j := fun i hi j hj => by have := hq0 i hi j hj; positivity
  refine ⟨∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, (1 + 2 * |D| / q i j), sum2_nonneg hpos, fun v hv i hi j hj => ?_⟩
  refine le_trans ?_ (le_sum2 hpos hi hj)
  have h1 : ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, q i j * v i j ^ 2 / 2 ≤ D := by
    have h2 : ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, q i j * v i j ^ 2 / 2
        ≤ ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, ((q i j * v i j ^ 2 + M i j * v i j) + M i j ^ 2 / (2 * q i j)) := by
      refine sum2_le fun i hi j hj => ?_
      have h := hq0 i hi j hj
      have e1 : (q i j * v i j ^ 2 + M i j * v i j) + M i j ^ 2 / (2 * q i j) - q i j * v i j ^ 2 / 2 = (q i j * v i j + M i j) ^ 2 / (2 * q i j) := by
        field_simp; ring
      have e2 : 0 ≤ (q i j * v i j + M i j) ^ 2 / (2 * q i j) := by positivity
      linarith
    have h3 := hB v
    simp_rw [Finset.sum_add_distrib] at h2 h3
    rw [hD]; linarith
  have h2 := le_sum2 (F := fun i j => q i j * v i j ^ 2 / 2) (fun i hi j hj => by have := hq0 i hi j hj; positivity) hi hj
  have h := hq0 i hi j hj
  have h3 : v i j ^ 2 ≤ 2 * |D| / q i j := by
    rw [le_div_iff₀ h]; have := le_abs_self D; linarith
  nlinarith [sq_abs (v i j), sq_nonneg (|v i j| - 1), abs_nonneg (v i j)]

/-! ### one state of least energy -/
/-- finitely many numbers as a lattice state, 0 off the cells -/
def ext (w : Fin g.R.N → Fin g.z.N → ℝ) (i j : ℕ) : ℝ := if h : i < g.R.N ∧ j < g.z.N then w ⟨i, h.1⟩ ⟨j, h.2⟩ else 0
theorem ext_cont (i j : ℕ) : Continuous fun w => ext g w i j := by
  unfold ext; split_ifs with h
  · exact (continuous_apply _).comp (continuous_apply _)
  · exact continuous_const
theorem exists_least : ∃ v, ∀ v', g.energy K b M v ≤ g.energy K b M v' := by
  have hc : Continuous fun w => g.energy K b M (ext g w) := cont_energy g K b M (v := fun i j w => ext g w i j) (ext_cont g)
  obtain ⟨D, hD0, hD⟩ := bounded_of_energy g K b M (g.energy K b M (ext g 0))
  obtain ⟨w, hw⟩ := hc.exists_forall_le' 0 (by
    filter_upwards [(isCompact_closedBall (0 : Fin g.R.N → Fin g.z.N → ℝ) D).compl_mem_cocompact] with w hw
    by_contra h
    refine hw ?_
    rw [mem_closedBall_zero_iff]
    refine (pi_norm_le_iff_of_nonneg hD0).2 fun i => (pi_norm_le_iff_of_nonneg hD0).2 fun j => ?_
    have h1 := hD (ext g w) (not_le.1 h).le i i.2 j j.2
    have h2 : ext g w i j = w i j := by unfold ext; rw [dite_eq_left ⟨i.2, j.2⟩]
    rwa [h2] at h1)
  refine ⟨ext g w, fun v' => ?_⟩
  have h := hw fun i j => v' i j
  rwa [energy_congr g K b M (v := ext g fun i j => v' i j) (v' := v') fun i hi j hj => by
    unfold ext; rw [dite_eq_left ⟨hi, hj⟩]] at h

/-- energy saved by going to the midpoint: at least the share of the z-faces -/
theorem mid_gain (v₁ v₂ : ℕ → ℕ → ℝ) :
    ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.gap j / 2 *
        ((K.Pf (g.facez b v₁ i j) + K.Pf (g.facez b v₂ i j)) / 2 - K.Pf ((1 / 2 : ℝ) • (g.facez b v₁ i j + g.facez b v₂ i j)))
      ≤ (g.energy K b M v₁ + g.energy K b M v₂) / 2 - g.energy K b M (fun k l => 1 / 2 * v₁ k l + 1 / 2 * v₂ k l) := by
  have hb : (fun p => 1 / 2 * b p + 1 / 2 * b p) = b := by funext p; ring
  have hR : ∀ i j, g.faceR b (fun k l => 1 / 2 * v₁ k l + 1 / 2 * v₂ k l) i j = (1 / 2 : ℝ) • (g.faceR b v₁ i j + g.faceR b v₂ i j) := fun i j => by
    have h := g.faceR_comb (1 / 2) (1 / 2) b b v₁ v₂ i j
    rwa [hb, ← smul_add] at h
  have hz : ∀ i j, g.facez b (fun k l => 1 / 2 * v₁ k l + 1 / 2 * v₂ k l) i j = (1 / 2 : ℝ) • (g.facez b v₁ i j + g.facez b v₂ i j) := fun i j => by
    have h := g.facez_comb (1 / 2) (1 / 2) b b v₁ v₂ i j
    rwa [hb, ← smul_add] at h
  have hp : ∀ i, g.plane (fun k l => 1 / 2 * v₁ k l + 1 / 2 * v₂ k l) i = (1 / 2 : ℝ) • (g.plane v₁ i + g.plane v₂ i) := fun i => by
    rw [g.plane_comb, ← smul_add]
  unfold Grid.energy
  simp_rw [hR, hz, hp]
  have h1 : ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.R.f (i + 1) * g.z.d j * g.R.gap i / 2 * K.Pf ((1 / 2 : ℝ) • (g.faceR b v₁ i j + g.faceR b v₂ i j))
      ≤ ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, (g.R.f (i + 1) * g.z.d j * g.R.gap i / 2 * K.Pf (g.faceR b v₁ i j) / 2
        + g.R.f (i + 1) * g.z.d j * g.R.gap i / 2 * K.Pf (g.faceR b v₂ i j) / 2) := by
    refine sum2_le fun i hi j hj => ?_
    have h := mul_le_mul_of_nonneg_left (K.Pf_mid_le (g.faceR b v₁ i j) (g.faceR b v₂ i j))
      (show 0 ≤ g.R.f (i + 1) * g.z.d j * g.R.gap i / 2 from
        div_nonneg (mul_nonneg (mul_nonneg (g.R.f_nonneg hi) (g.z.d_pos hj).le) (g.R.gap_pos hi).le) (by norm_num))
    linarith
  have h2 : ∑ i ∈ Finset.range g.R.N, g.ring i * g.z.c 0 / 2 * K.Pf ((1 / 2 : ℝ) • (g.plane v₁ i + g.plane v₂ i))
      ≤ ∑ i ∈ Finset.range g.R.N, (g.ring i * g.z.c 0 / 2 * K.Pf (g.plane v₁ i) / 2 + g.ring i * g.z.c 0 / 2 * K.Pf (g.plane v₂ i) / 2) := by
    refine Finset.sum_le_sum fun i hi => ?_
    have h := mul_le_mul_of_nonneg_left (K.Pf_mid_le (g.plane v₁ i) (g.plane v₂ i))
      (show 0 ≤ g.ring i * g.z.c 0 / 2 from
        div_nonneg (mul_nonneg (g.ring_pos (Finset.mem_range.1 hi)).le (g.z.c_pos g.z.N_pos).le) (by norm_num))
    linarith
  have h3 : ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, M i j * (1 / 2 * v₁ i j + 1 / 2 * v₂ i j)
      = ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, (M i j * v₁ i j / 2 + M i j * v₂ i j / 2) :=
    sum2_congr fun i _ j _ => by ring
  have h4 : ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.gap j / 2 *
        ((K.Pf (g.facez b v₁ i j) + K.Pf (g.facez b v₂ i j)) / 2 - K.Pf ((1 / 2 : ℝ) • (g.facez b v₁ i j + g.facez b v₂ i j)))
      = ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, (g.ring i * g.z.gap j / 2 * K.Pf (g.facez b v₁ i j) / 2
        + g.ring i * g.z.gap j / 2 * K.Pf (g.facez b v₂ i j) / 2 - g.ring i * g.z.gap j / 2 * K.Pf ((1 / 2 : ℝ) • (g.facez b v₁ i j + g.facez b v₂ i j))) :=
    sum2_congr fun i _ j _ => by ring
  rw [h4, h3]
  simp_rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.sum_div] at h1 h2 ⊢
  linarith

theorem least_unique {v₁ v₂ : ℕ → ℕ → ℝ} (h₁ : ∀ v', g.energy K b M v₁ ≤ g.energy K b M v') (h₂ : ∀ v', g.energy K b M v₂ ≤ g.energy K b M v') :
    ∀ i < g.R.N, ∀ j < g.z.N, v₁ i j = v₂ i j := by
  have hw : ∀ i < g.R.N, ∀ j < g.z.N, 0 < g.ring i * g.z.gap j / 2 := fun i hi j hj => by
    have := g.ring_pos hi; have := g.z.gap_pos hj; positivity
  have h := mid_gain g K b M v₁ v₂
  have h3 := h₁ fun k l => 1 / 2 * v₁ k l + 1 / 2 * v₂ k l
  have h4 := h₂ fun k l => 1 / 2 * v₁ k l + 1 / 2 * v₂ k l
  have hface : ∀ i < g.R.N, ∀ j < g.z.N, g.facez b v₁ i j = g.facez b v₂ i j := fun i hi j hj => by
    by_contra hne
    have h5 := mul_pos (hw i hi j hj) (sub_pos.2 (K.Pf_strict_mid hne))
    have h6 := le_sum2 (F := fun i j => g.ring i * g.z.gap j / 2 *
        ((K.Pf (g.facez b v₁ i j) + K.Pf (g.facez b v₂ i j)) / 2 - K.Pf ((1 / 2 : ℝ) • (g.facez b v₁ i j + g.facez b v₂ i j))))
      (fun i hi j hj => mul_nonneg (hw i hi j hj).le (sub_nonneg.2 (K.Pf_mid_le _ _))) hi hj
    linarith
  have h7 := poinc_sum g fun k l => v₁ k l - v₂ k l
  have h8 : ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.gap j * ‖g.facez 0 (fun k l => v₁ k l - v₂ k l) i j‖ ^ 2 = 0 := by
    refine Finset.sum_eq_zero fun i hi => Finset.sum_eq_zero fun j hj => ?_
    rw [← facez_sub_same g b, hface i (Finset.mem_range.1 hi) j (Finset.mem_range.1 hj), sub_self, norm_zero]; ring
  rw [h8, mul_zero] at h7
  intro i hi j hj
  have hv := mul_pos (g.ring_pos hi) (g.z.d_pos hj)
  have h9 := le_sum2 (F := fun i j => g.ring i * g.z.d j * (v₁ i j - v₂ i j) ^ 2)
    (fun i hi j hj => mul_nonneg (mul_pos (g.ring_pos hi) (g.z.d_pos hj)).le (sq_nonneg _)) hi hj
  have h10 : (v₁ i j - v₂ i j) ^ 2 ≤ 0 := by
    by_contra hc
    have := mul_pos hv (not_le.1 hc)
    linarith
  exact sub_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 (le_antisymm h10 (sq_nonneg _)))
end GRD1.PP

namespace GRD1
theorem latticeSolution (K : SOB1.Coef) : LatticeSolution K := fun _ _ _ _ g b M =>
  ⟨PP.exists_least g K b M, fun _ _ h₁ h₂ => PP.least_unique g K b M h₁ h₂⟩
end GRD1
#print axioms GRD1.latticeSolution
