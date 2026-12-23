import GRD1_I1

/-! GRD1, part I, step 1 continued: the kernels of the central differences (`Row.mid`) and of the interpolation to faces (`Row.toFace`). -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PI
variable {L : ℝ} {r : Row L} {t e A : ℝ}

/-- share of the outer slope in the central difference -/
def be (r : Row L) (i : ℕ) : ℝ := if i + 1 < r.N then (if i = 0 then r.gap 0 / (r.c 1 + r.c 0) else r.gap i / (r.gap (i - 1) + r.gap i)) else 0
/-- share of the inner slope -/
def al (r : Row L) (i : ℕ) : ℝ := if i + 1 < r.N then r.gap (i - 1) / (r.gap (i - 1) + r.gap i) else 1
/-- share of the outer value on a face -/
def lam (r : Row L) (i : ℕ) : ℝ := if i + 1 < r.N then r.wl i else 0
/-- kernel of the central differences -/
def kmid (r : Row L) (i : ℕ) (s : ℝ) : ℝ := be r i * ind (r.cell i) s + if i + 1 < r.N then al r (i + 1) * ind (r.cell (i + 1)) s else 0
/-- kernel of the interpolation -/
def kface (r : Row L) (i : ℕ) (s : ℝ) : ℝ := (1 - lam r i) * ind (r.dual i) s + if i = 0 then 0 else lam r (i - 1) * ind (r.dual (i - 1)) s

theorem gap_c {i : ℕ} (hi : i + 1 < r.N) : r.gap i = r.c (i + 1) - r.c i := by unfold Row.gap; rw [r.next_of hi]
theorem be_nonneg {i : ℕ} (hi : i < r.N) : 0 ≤ be r i := by
  unfold be; split_ifs with h h'
  · have := r.gap_pos (i := 0) (by omega); have := r.c_pos (i := 0) (by omega); have := r.c_pos (i := 1) (by omega); positivity
  · have := r.gap_pos hi; have := r.gap_pos (i := i - 1) (by omega); positivity
  · exact le_rfl
theorem al_nonneg {i : ℕ} (hi : i < r.N) : 0 ≤ al r i := by
  unfold al; split_ifs with h
  · have := r.gap_pos hi; have := r.gap_pos (i := i - 1) (by omega); positivity
  · exact zero_le_one
theorem wl_gap {i : ℕ} (hi : i + 1 < r.N) : r.wl i * r.gap i = r.d i / 2 := by
  have h := (r.gap_pos (i := i) (by omega)).ne'
  unfold Row.wl
  rw [← gap_c hi, div_mul_cancel₀ _ h]; unfold Row.c Row.d; ring
theorem lam_nonneg {i : ℕ} (hi : i < r.N) : 0 ≤ lam r i := by
  unfold lam; split_ifs with h
  · have h1 := wl_gap h; have h2 := r.gap_pos hi; have h3 := r.d_pos hi
    by_contra h4; nlinarith [mul_neg_of_neg_of_pos (not_le.1 h4) h2]
  · exact le_rfl
theorem lam_le_one {i : ℕ} (hi : i < r.N) : lam r i ≤ 1 := by
  unfold lam; split_ifs with h
  · have h1 := wl_gap h; have h2 := r.gap_pos hi; have h3 := r.d_pos h
    have h4 := r.gap_eq h
    by_contra h5; nlinarith [mul_pos (sub_pos.2 (not_le.1 h5)) h2]
  · exact zero_le_one

/-! ### the algebra -/
theorem mid_eq (u : ℕ → ℝ) {i : ℕ} (hi : i < r.N) :
    r.mid u i = (if i = 0 then 0 else al r i * r.slope u 0 (i - 1)) + be r i * r.slope u 0 i := by
  have h2 := r.two
  rcases Nat.eq_zero_or_pos i with rfl | hp
  · have a1 : r.gap 0 ≠ 0 := (r.gap_pos hi).ne'
    have a2 := r.c_pos (i := 0) (by omega); have a3 := r.c_pos (i := 1) (by omega)
    have a4 : r.c 1 + r.c 0 ≠ 0 := by positivity
    simp only [Row.mid, be, Row.slope, ↓reduceIte, zero_add, ite_eq_left (show 1 < r.N by omega)]
    field_simp
  · obtain ⟨k, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hp.ne'
    simp only [Nat.succ_eq_add_one] at *
    have a1 : r.gap k ≠ 0 := (r.gap_pos (by omega)).ne'
    have a2 : r.gap (k + 1) ≠ 0 := (r.gap_pos hi).ne'
    have a3 : 0 < r.gap k := r.gap_pos (by omega)
    have a4 : 0 < r.gap (k + 1) := r.gap_pos hi
    have a5 : r.gap k + r.gap (k + 1) ≠ 0 := by positivity
    have a6 := gap_c hi
    by_cases hN : k + 1 + 1 < r.N
    · have a7 : r.c (k + 1 + 1) - r.c k = r.gap k + r.gap (k + 1) := by rw [gap_c hi, gap_c hN]; ring
      simp only [Row.mid, be, al, Row.slope, Nat.add_sub_cancel, ite_eq_left hN, ite_eq_left hi, ite_eq_right (Nat.succ_ne_zero k), a7]
      field_simp; ring
    · simp only [Row.mid, be, al, Row.slope, Nat.add_sub_cancel, ite_eq_right hN, ite_eq_left hi, ite_eq_right (Nat.succ_ne_zero k), ← a6]
      ring
theorem sum_mid (r : Row L) (u : ℕ → ℝ) (s : ℝ) :
    ∑ i ∈ Finset.range r.N, r.mid u i * ind (r.cell i) s = ∑ i ∈ Finset.range r.N, r.slope u 0 i * kmid r i s := by
  rw [Finset.sum_congr rfl fun i hi => show r.mid u i * ind (r.cell i) s
      = (if i = 0 then 0 else al r i * r.slope u 0 (i - 1) * ind (r.cell i) s) + be r i * r.slope u 0 i * ind (r.cell i) s by
    rw [mid_eq u (Finset.mem_range.1 hi)]; split_ifs <;> ring]
  rw [Finset.sum_congr rfl fun i _ => show r.slope u 0 i * kmid r i s
      = (if i + 1 < r.N then al r (i + 1) * r.slope u 0 i * ind (r.cell (i + 1)) s else 0) + be r i * r.slope u 0 i * ind (r.cell i) s by
    unfold kmid; split_ifs <;> ring]
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib]
  congr 1
  obtain ⟨n, hn⟩ : ∃ n, r.N = n + 1 := ⟨r.N - 1, by have := r.N_pos; omega⟩
  rw [hn, Finset.sum_range_succ', Finset.sum_range_succ]
  simp only [↓reduceIte, add_zero, lt_irrefl, Nat.succ_ne_zero, Nat.add_sub_cancel]
  exact Finset.sum_congr rfl fun i hi => by rw [ite_eq_left (by have := Finset.mem_range.1 hi; omega)]
theorem sum_toFace (r : Row L) (x : ℕ → ℝ) (s : ℝ) :
    ∑ i ∈ Finset.range r.N, r.toFace x i * ind (r.dual i) s = ∑ i ∈ Finset.range r.N, x i * kface r i s := by
  rw [Finset.sum_congr rfl fun i _ => show r.toFace x i * ind (r.dual i) s
      = (if i + 1 < r.N then lam r i * x (i + 1) * ind (r.dual i) s else 0) + (1 - lam r i) * x i * ind (r.dual i) s by
    unfold Row.toFace lam; split_ifs <;> ring]
  rw [Finset.sum_congr rfl fun i _ => show x i * kface r i s
      = (if i = 0 then 0 else lam r (i - 1) * x i * ind (r.dual (i - 1)) s) + (1 - lam r i) * x i * ind (r.dual i) s by
    unfold kface; split_ifs <;> ring]
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib]
  congr 1
  obtain ⟨n, hn⟩ : ∃ n, r.N = n + 1 := ⟨r.N - 1, by have := r.N_pos; omega⟩
  rw [hn, Finset.sum_range_succ, Finset.sum_range_succ']
  simp only [↓reduceIte, add_zero, lt_irrefl, Nat.succ_ne_zero, Nat.add_sub_cancel]
  exact Finset.sum_congr rfl fun i hi => by rw [ite_eq_left (by have := Finset.mem_range.1 hi; omega)]

/-! ### the kernels -/
theorem kmid_int (r : Row L) (i : ℕ) : Integrable (kmid r i) (nu L) := by
  unfold kmid
  refine ((cell_int r i).const_mul _).add ?_
  split_ifs
  · exact (cell_int r (i + 1)).const_mul _
  · exact integrable_zero _ _ _
theorem kface_int (r : Row L) (i : ℕ) : Integrable (kface r i) (nu L) := by
  unfold kface
  refine ((dual_int r i).const_mul _).add ?_
  split_ifs
  · exact integrable_zero _ _ _
  · exact (dual_int r (i - 1)).const_mul _
theorem half_share {a b c : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (h0 : 0 < e) (h1 : |b - a| ≤ e * a) (h2 : |c - b| ≤ e * b) (h3 : a ≤ 2 * b) :
    |b / ((a + b) / 2 + (b + c) / 2) - 1 / 2| ≤ 3 / 4 * e := by
  have hG : 0 < (a + b) / 2 + (b + c) / 2 := by positivity
  rw [div_sub_div _ _ hG.ne' two_ne_zero, abs_div, abs_of_pos (mul_pos hG two_pos), div_le_iff₀ (mul_pos hG two_pos)]
  have a1 := abs_le.1 h1
  have a2 := abs_le.1 h2
  have a3 : e * a ≤ e * (2 * b) := mul_le_mul_of_nonneg_left h3 h0.le
  have a4 := mul_pos h0 ha
  have a5 := mul_pos h0 hc
  have a6 := mul_pos h0 hb
  rw [abs_le]; constructor <;> nlinarith [a1.1, a1.2, a2.1, a2.2]

variable (h : r.Fine e) (h1 : e ≤ 1 / 2) (he : e ≤ t / 20) (hA : 2 ≤ A)
include h h1 he hA
theorem ker_mid : Ker r t e A r.gap (kmid r) := by
  have h0 := h.pos
  refine Ker.of_nonneg hA h0 h1 (fun i hi => (r.gap_pos hi).le) (fun i _ => kmid_int r i) ?_ ?_ ?_
  · intro i hi s _ hne
    by_cases a1 : s ∈ r.cell i
    · exact (cell_near h hi a1).trans (by linarith)
    · unfold kmid at hne
      rw [ind_notMem a1, mul_zero, zero_add] at hne
      split_ifs at hne with hN
      · have a2 := abs_le.1 (cell_near h hN (mem_of_ind (right_ne_zero_of_mul hne)))
        have a3 := gap_c hN
        have a4 := h.gap_le hi
        have a5 := r.gap_pos hi
        rw [abs_le]; constructor <;> linarith [a2.1, a2.2]
      · exact absurd rfl hne
  · intro i hi s
    unfold kmid
    refine add_nonneg (mul_nonneg (be_nonneg hi) (ind_nonneg _ _)) ?_
    split_ifs with hN
    · exact mul_nonneg (al_nonneg hN) (ind_nonneg _ _)
    · exact le_rfl
  · intro i hi g1 g2
    obtain ⟨hz, hN⟩ := inside h he hi g1 g2
    obtain ⟨k, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hz
    simp only [Nat.succ_eq_add_one] at *
    have hN' : k + 1 + 1 < r.N := by omega
    have e1 : ∫ s, kmid r (k + 1) s ∂nu L = r.gap (k + 1) * (r.d (k + 1) / (r.gap k + r.gap (k + 1)))
        + r.gap (k + 1) * (r.d (k + 1 + 1) / (r.gap (k + 1) + r.gap (k + 1 + 1))) := by
      unfold kmid
      simp only [ite_eq_left hN']
      rw [integral_add ((cell_int r _).const_mul _) ((cell_int r _).const_mul _), integral_const_mul, integral_const_mul, cell_val r hi, cell_val r hN']
      unfold be al
      rw [ite_eq_left hN', ite_eq_right (Nat.succ_ne_zero k), ite_eq_left (by omega)]
      simp only [Nat.add_sub_cancel]
      ring
    rw [e1]
    have b1 := half_share (r.d_pos (i := k) (by omega)) (r.d_pos hi) (r.d_pos hN') h0 (h.2 k hi) (h.2 (k + 1) hN') (h.down h1 hi)
    have b2 := half_share (r.d_pos hi) (r.d_pos hN') (r.d_pos (i := k + 1 + 1 + 1) (by omega)) h0 (h.2 (k + 1) hN') (h.2 (k + 1 + 1) (by omega)) (h.down h1 hN')
    rw [← r.gap_eq hi, ← r.gap_eq hN'] at b1
    rw [← r.gap_eq hN', ← r.gap_eq (show k + 1 + 1 + 1 < r.N by omega)] at b2
    have hg := r.gap_pos hi
    generalize r.d (k + 1) / (r.gap k + r.gap (k + 1)) = x at *
    generalize r.d (k + 1 + 1) / (r.gap (k + 1) + r.gap (k + 1 + 1)) = y at *
    rw [show r.gap (k + 1) * x + r.gap (k + 1) * y - r.gap (k + 1) = r.gap (k + 1) * ((x - 1 / 2) + (y - 1 / 2)) by ring, abs_mul, abs_of_pos hg]
    calc r.gap (k + 1) * |(x - 1 / 2) + (y - 1 / 2)| ≤ r.gap (k + 1) * (3 / 4 * e + 3 / 4 * e) :=
          mul_le_mul_of_nonneg_left ((abs_add_le _ _).trans (add_le_add b1 b2)) hg.le
      _ = 3 / 2 * e * r.gap (k + 1) := by ring
theorem ker_face : Ker r t e A r.d (kface r) := by
  have h0 := h.pos
  refine Ker.of_nonneg hA h0 h1 (fun i hi => (r.d_pos hi).le) (fun i _ => kface_int r i) ?_ ?_ ?_
  · intro i hi s _ hne
    by_cases a1 : s ∈ r.dual i
    · exact (dual_near h hi a1).trans (by linarith)
    · unfold kface at hne
      rw [ind_notMem a1, mul_zero, zero_add] at hne
      split_ifs at hne with hN
      · exact absurd rfl hne
      · have a2 := abs_le.1 (dual_near h (i := i - 1) (by omega) (mem_of_ind (right_ne_zero_of_mul hne)))
        have a3 := gap_c (r := r) (i := i - 1) (by omega)
        rw [Nat.sub_add_cancel (by omega)] at a3
        have a4 := h.gap_le (i := i - 1) (by omega)
        have a5 := r.gap_pos (i := i - 1) (by omega)
        rw [abs_le]; constructor <;> linarith [a2.1, a2.2]
  · intro i hi s
    unfold kface
    refine add_nonneg (mul_nonneg (sub_nonneg.2 (lam_le_one hi)) (ind_nonneg _ _)) ?_
    split_ifs with hN
    · exact le_rfl
    · exact mul_nonneg (lam_nonneg (by omega)) (ind_nonneg _ _)
  · intro i hi g1 g2
    obtain ⟨hz, hN⟩ := inside h he hi g1 g2
    obtain ⟨k, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hz
    simp only [Nat.succ_eq_add_one] at *
    have hN' : k + 1 + 1 < r.N := by omega
    have e1 : ∫ s, kface r (k + 1) s ∂nu L = (r.d k + r.d (k + 1 + 1)) / 2 := by
      unfold kface
      simp only [ite_eq_right (Nat.succ_ne_zero k), Nat.add_sub_cancel]
      rw [integral_add ((dual_int r _).const_mul _) ((dual_int r _).const_mul _), integral_const_mul, integral_const_mul, dual_val r hi,
        dual_val r (by omega)]
      unfold lam
      rw [ite_eq_left hN', ite_eq_left hi, sub_mul, wl_gap hN', wl_gap hi, r.gap_eq hN']; ring
    rw [e1]
    have a1 := abs_le.1 (h.2 k hi)
    have a2 := abs_le.1 (h.2 (k + 1) hN')
    have a3 : e * r.d k ≤ e * (2 * r.d (k + 1)) := mul_le_mul_of_nonneg_left (h.down h1 hi) h0.le
    have a4 := mul_pos h0 (r.d_pos hi)
    rw [abs_le]; constructor <;> linarith [a1.1, a1.2, a2.1, a2.2]
end GRD1.PI
