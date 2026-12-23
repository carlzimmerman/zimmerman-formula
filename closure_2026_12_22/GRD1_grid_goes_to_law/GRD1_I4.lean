import GRD1_I3
import Mathlib.Analysis.Calculus.ContDiff.RCLike

/-! GRD1, part I, step 4: seen through a fixed smooth window, the lattice potential and both lattice fields are those of the smooth function. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PI
variable {X Z : ℝ}

theorem win_exists {ψ : ℝ × ℝ → ℝ} (h1 : ContDiff ℝ 1 ψ) (h2 : HasCompactSupport ψ) (h3 : tsupport ψ ⊆ Ioo 0 X ×ˢ Ioo 0 Z) :
    ∃ t B Λ : ℝ, 0 < t ∧ 0 ≤ B ∧ 0 ≤ Λ ∧ Win X Z t B Λ fun p => p.1 * ψ p := by
  have q1 : ContDiff ℝ 1 fun p : ℝ × ℝ => p.1 * ψ p := contDiff_fst.mul h1
  have q2 : HasCompactSupport fun p : ℝ × ℝ => p.1 * ψ p := h2.mul_left
  obtain ⟨C, hC⟩ := ContDiff.lipschitzWith_of_hasCompactSupport q2 q1 one_ne_zero
  obtain ⟨B, hB⟩ := q2.exists_bound_of_continuous q1.continuous
  obtain ⟨t, ht, hsub⟩ := IsCompact.exists_cthickening_subset_open (s := tsupport ψ) h2 (isOpen_Ioo.prod isOpen_Ioo) h3
  refine ⟨t, B, C, ht, (norm_nonneg _).trans (hB 0), C.2, q1.continuous, hB, fun a b a' b' δ d1 d2 => ?_, fun a b hab => ?_⟩
  · have h := hC.dist_le_mul (a, b) (a', b')
    rw [Real.dist_eq, Prod.dist_eq, Real.dist_eq, Real.dist_eq] at h
    exact h.trans (mul_le_mul_of_nonneg_left (max_le d1 d2) C.2)
  · by_contra hne
    have hp : (a, b) ∈ tsupport ψ := subset_tsupport _ (right_ne_zero_of_mul hne)
    have hp' := h3 hp
    have a1 : 0 < a := hp'.1.1
    have a2 : a < X := hp'.1.2
    have a3 : 0 < b := hp'.2.1
    have a4 : b < Z := hp'.2.2
    have far : ∀ a' b' : ℝ, |a' - a| ≤ t → |b' - b| ≤ t → (0 < a' ∧ a' < X) ∧ 0 < b' ∧ b' < Z := fun a' b' e1 e2 =>
      hsub (Metric.mem_cthickening_of_dist_le (a', b') (a, b) t _ hp (by rw [Prod.dist_eq, Real.dist_eq, Real.dist_eq]; exact max_le e1 e2))
    have zz : ∀ x : ℝ, |x - x| ≤ t := fun x => by rw [sub_self, abs_zero]; exact ht.le
    rcases hab with h | h | h | h
    · exact absurd (far 0 b (by rw [abs_le]; constructor <;> linarith) (zz b)).1.1 (lt_irrefl _)
    · exact absurd (far X b (by rw [abs_le]; constructor <;> linarith) (zz b)).1.2 (lt_irrefl _)
    · exact absurd (far a 0 (zz a) (by rw [abs_le]; constructor <;> linarith)).2.1 (lt_irrefl _)
    · exact absurd (far a Z (zz a) (by rw [abs_le]; constructor <;> linarith)).2.2 (lt_irrefl _)

/-- the integrals of the statement as plain ones -/
theorem to_plain {ψ F G F' G' : ℝ × ℝ → ℝ} (hF : ∀ p : ℝ × ℝ, p.1 * ψ p ≠ 0 → F p = F' p) (hG : ∀ p : ℝ × ℝ, G p = G' p) :
    ∫ p, ψ p * (F p - G p) ∂mu X Z = ∫ p : ℝ × ℝ, (p.1 * ψ p) * (F' p - G' p) ∂((nu X).prod (nu Z)) := by
  rw [integral_mu, prod_nu]
  refine integral_congr_ae (Eventually.of_forall fun p => ?_)
  show p.1 * (ψ p * (F p - G p)) = _
  by_cases h : p.1 * ψ p = 0
  · simp only [h, zero_mul]; rw [← mul_assoc, h, zero_mul]
  · simp only [hF p h, hG p]; ring

theorem _root_.GRD1.sameWeakLimit : GRD1.SameWeakLimit := by
  intro X Z hX hZ ψ h1 h2 h3 ε hε
  obtain ⟨t, B, Λ, ht, hB, hΛ, hq⟩ := win_exists h1 h2 h3
  have hA2 : 2 ≤ 2 + Cs := by linarith [Cs_nonneg]
  have hAC : Cs ≤ 2 + Cs := by linarith
  have hA : 0 ≤ 2 + Cs := by linarith
  have hC : 0 ≤ Cq X Z t (2 + Cs) B Λ := Cq_nonneg hA hB hΛ
  refine ⟨min (min (t / 20) (1 / 2)) (ε / (Cq X Z t (2 + Cs) B Λ + 1)), by positivity, fun g hg v => ?_⟩
  set e := min (min (t / 20) (1 / 2)) (ε / (Cq X Z t (2 + Cs) B Λ + 1)) with he
  have h0 : 0 < e := hg.1.pos
  have e1 : e ≤ t / 20 := (min_le_left _ _).trans (min_le_left _ _)
  have e2 : e ≤ 1 / 2 := (min_le_left _ _).trans (min_le_right _ _)
  have e3 : Cq X Z t (2 + Cs) B Λ * e ≤ ε := by
    have : e ≤ ε / (Cq X Z t (2 + Cs) B Λ + 1) := min_le_right _ _
    rw [le_div_iff₀ (by positivity)] at this
    nlinarith
  clear_value e
  have fin : ∀ {x I J : ℝ}, x ≤ Cq X Z t (2 + Cs) B Λ * e * √I → I ≤ J → x ≤ ε * √J := fun h hIJ =>
    h.trans (mul_le_mul e3 (Real.sqrt_le_sqrt hIJ) (Real.sqrt_nonneg _) hε.le)
  have hz : ∀ p : ℝ × ℝ, p.1 * ψ p ≠ 0 → g.z.c 0 < p.2 := fun p hp => by
    by_contra h
    refine hp (hq.off p.1 p.2 (Or.inr (Or.inr (Or.inl ?_))))
    have := g.z.c_zero; have := hg.2.1 0 g.z.N_pos; linarith [not_lt.1 h]
  have dR : ∀ i < g.R.N, 0 ≤ g.R.d i := fun i hi => (g.R.d_pos hi).le
  have dz : ∀ i < g.z.N, 0 ≤ g.z.d i := fun i hi => (g.z.d_pos hi).le
  have gR : ∀ i < g.R.N, 0 ≤ g.R.gap i := fun i hi => (g.R.gap_pos hi).le
  have gz : ∀ i < g.z.N, 0 ≤ g.z.gap i := fun i hi => (g.z.gap_pos hi).le
  -- the weights
  have W1 : ∀ i < g.R.N, ∀ j < g.z.N, 0 ≤ g.ring i * g.z.d j := fun i hi j hj => mul_nonneg (g.ring_pos hi).le (dz j hj)
  have W1' : ∀ i < g.R.N, ∀ j < g.z.N, t / 2 ≤ g.R.c i → t / 2 * (g.R.d i * g.z.d j) ≤ g.ring i * g.z.d j := fun i hi j hj hc => by
    rw [g.ring_eq]; have := mul_le_mul_of_nonneg_right hc (mul_nonneg (dR i hi) (dz j hj)); linarith
  have W2 : ∀ i < g.R.N, ∀ j < g.z.N, 0 ≤ g.R.gap i * ((g.R.c i + g.R.next i) / 2) * g.z.d j := fun i hi j hj => by
    have a1 := g.R.c_pos hi; have a2 := g.R.c_lt_next hi
    exact mul_nonneg (mul_nonneg (gR i hi) (by linarith)) (dz j hj)
  have W2' : ∀ i < g.R.N, ∀ j < g.z.N, t / 2 ≤ g.R.c i →
      t / 2 * (g.R.gap i * g.z.d j) ≤ g.R.gap i * ((g.R.c i + g.R.next i) / 2) * g.z.d j := fun i hi j hj hc => by
    have a2 := g.R.c_lt_next hi
    have := mul_le_mul_of_nonneg_right (show t / 2 ≤ (g.R.c i + g.R.next i) / 2 by linarith) (mul_nonneg (gR i hi) (dz j hj)); linarith
  have W3 : ∀ i < g.R.N, ∀ j < g.z.N, 0 ≤ g.ring i * g.z.gap j := fun i hi j hj => mul_nonneg (g.ring_pos hi).le (gz j hj)
  have W3' : ∀ i < g.R.N, ∀ j < g.z.N, t / 2 ≤ g.R.c i → t / 2 * (g.R.d i * g.z.gap j) ≤ g.ring i * g.z.gap j := fun i hi j hj hc => by
    rw [g.ring_eq]; have := mul_le_mul_of_nonneg_right hc (mul_nonneg (dR i hi) (gz j hj)); linarith
  have IR : 0 ≤ ∫ p, ‖g.fieldR 0 v p‖ ^ 2 ∂mu X Z := integral_nonneg fun _ => sq_nonneg _
  have Iz : 0 ≤ ∫ p, ‖g.fieldz 0 v p‖ ^ 2 ∂mu X Z := integral_nonneg fun _ => sq_nonneg _
  have lR : ∫ p, ‖g.fieldR 0 v p‖ ^ 2 ∂mu X Z ≤ (∫ p, ‖g.fieldR 0 v p‖ ^ 2 ∂mu X Z) + ∫ p, ‖g.fieldz 0 v p‖ ^ 2 ∂mu X Z := by linarith
  have lz : ∫ p, ‖g.fieldz 0 v p‖ ^ 2 ∂mu X Z ≤ (∫ p, ‖g.fieldR 0 v p‖ ^ 2 ∂mu X Z) + ∫ p, ‖g.fieldz 0 v p‖ ^ 2 ∂mu X Z := by linarith
  -- the kernels
  have bR := ker_bump (t := t) hg.1 hAC
  have bz := ker_bump (t := t) hg.2 hAC
  have aR := ker_hat hg.1 e2 e1 hA2
  have az := ker_hat hg.2 e2 e1 hA2
  have cR := ker_cell (t := t) hg.1 e2 hA2
  have cz := ker_cell (t := t) hg.2 e2 hA2
  have uR := ker_dual (t := t) hg.1 e2 hA2
  have uz := ker_dual (t := t) hg.2 e2 hA2
  have mR := ker_mid hg.1 e2 e1 hA2
  have mz := ker_mid hg.2 e2 e1 hA2
  have fR := ker_face hg.1 e2 e1 hA2
  have fz := ker_face hg.2 e2 e1 hA2
  refine ⟨?_, fun k => ?_⟩
  · rw [to_plain (fun p _ => pot_dbl g v p) (smooth_dbl g v)]
    exact fin (compare hq cR cz aR az h0 e1 hA hB hΛ dR dz g.R.sum_d.le g.z.sum_d.le v _ W1 W1' (g.int_pot_sq v).ge) le_rfl
  · fin_cases k
    · refine ⟨?_, ?_⟩
      · refine (congrArg abs (to_plain (fun p _ => fieldR0_dbl g v p) (grad0_dbl g v))).trans_le ?_
        exact fin (compare hq uR cz bR az h0 e1 hA hB hΛ gR dz (gap_sum_le g.R) g.z.sum_d.le (sR g v) _ W2 W2' (int_sR g v)) lR
      · refine (congrArg abs (to_plain (fun p hp => fieldz0_dbl g v (hz p hp)) (grad0_dbl g v))).trans_le ?_
        exact fin (compare hq mR fz bR az h0 e1 hA hB hΛ gR dz (gap_sum_le g.R) g.z.sum_d.le (sR g v) _ W2 W2' (int_sR g v)) lR
    · refine ⟨?_, ?_⟩
      · refine (congrArg abs (to_plain (fun p _ => fieldR1_dbl g v p) (grad1_dbl g v))).trans_le ?_
        exact fin (compare hq fR mz aR bz h0 e1 hA hB hΛ dR gz g.R.sum_d.le (gap_sum_le g.z) (sz g v) _ W3 W3' (int_sz g v)) lz
      · refine (congrArg abs (to_plain (fun p hp => fieldz1_dbl g v (hz p hp)) (grad1_dbl g v))).trans_le ?_
        exact fin (compare hq cR uz aR bz h0 e1 hA hB hΛ dR gz g.R.sum_d.le (gap_sum_le g.z) (sz g v) _ W3 W3' (int_sz g v)) lz
end GRD1.PI
#print axioms GRD1.sameWeakLimit
