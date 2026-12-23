import GRD1_Basic
import Mathlib.Analysis.Calculus.Deriv.MeanValue

/-! GRD1, part D, one row: the lattice slopes of the samples of a differentiable function are values of its derivative nearby. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PD

theorem mvt {u u' : ℝ → ℝ} (hu : ∀ x, HasDerivAt u (u' x) x) {a b : ℝ} (hab : a < b) :
    ∃ ξ ∈ Icc a b, (u b - u a) / (b - a) = u' ξ := by
  obtain ⟨ξ, h1, h2⟩ := exists_hasDerivAt_eq_slope u u' hab
    (fun x _ => (hu x).continuousAt.continuousWithinAt) (fun x _ => hu x)
  exact ⟨ξ, Ioo_subset_Icc_self h1, h2.symm⟩

variable {L : ℝ} {r : Row L} {u u' : ℝ → ℝ}

theorem slope_eq (hu : ∀ x, HasDerivAt u (u' x) x) {i : ℕ} (hi : i < r.N) :
    ∃ ξ ∈ Icc (r.c i) (r.next i), r.slope (fun k => u (r.c k)) (u L) i = u' ξ := by
  obtain ⟨ξ, h1, h2⟩ := mvt hu (r.c_lt_next hi)
  refine ⟨ξ, h1, ?_⟩
  rw [← h2]; unfold Row.slope Row.gap Row.next
  split_ifs <;> rfl

theorem mid_eq (hu : ∀ x, HasDerivAt u (u' x) x) {i : ℕ} (hi : i < r.N) (h0 : i ≠ 0) :
    ∃ ξ ∈ Icc (r.c (i - 1)) (r.next i), r.mid (fun k => u (r.c k)) i = u' ξ := by
  by_cases h : i + 1 < r.N
  · obtain ⟨ξ, h1, h2⟩ := mvt hu (r.c_lt_c (show i - 1 < i + 1 by omega) h)
    refine ⟨ξ, by rwa [r.next_of h], ?_⟩
    rw [← h2]; unfold Row.mid
    rw [ite_eq_right h0, ite_eq_left h]
  · obtain ⟨ξ, h1, h2⟩ := mvt hu (r.c_lt_c (show i - 1 < i by omega) hi)
    refine ⟨ξ, ⟨h1.1, h1.2.trans (r.c_lt_next hi).le⟩, ?_⟩
    rw [← h2]; unfold Row.mid
    rw [ite_eq_right h0, ite_eq_right h]

theorem mid_zero (hu : ∀ x, HasDerivAt u (u' x) x) :
    ∃ ξ ∈ Icc (r.c 0) (r.c 1), ∃ t ∈ Icc (0 : ℝ) 1, r.mid (fun k => u (r.c k)) 0 = t * u' ξ := by
  have h1N : 1 < r.N := r.two
  have h01 := r.c_lt_c Nat.zero_lt_one h1N
  have hc := r.c_pos r.N_pos
  obtain ⟨ξ, h1, h2⟩ := mvt hu h01
  refine ⟨ξ, h1, (r.c 1 - r.c 0) / (r.c 1 + r.c 0),
    ⟨div_nonneg (by linarith) (by linarith), (div_le_one (by linarith)).2 (by linarith)⟩, ?_⟩
  rw [← h2]; unfold Row.mid
  rw [ite_eq_left rfl]
  have h3 : r.c 1 - r.c 0 ≠ 0 := by linarith
  have h4 : r.c 1 + r.c 0 ≠ 0 := by linarith
  field_simp

/-- the slope across a face is near the derivative anywhere between the two centres -/
theorem slope_near (hu : ∀ x, HasDerivAt u (u' x) x) {e : ℝ} (hr : r.Fine e) {i : ℕ} (hi : i < r.N) {s a η : ℝ}
    (hs : s ∈ r.dual i) (h : ∀ ξ ∈ Icc 0 L, |ξ - s| ≤ 3 * e → |u' ξ - a| ≤ η) :
    |r.slope (fun k => u (r.c k)) (u L) i - a| ≤ η := by
  obtain ⟨ξ, h1, h2⟩ := slope_eq hu hi
  rw [h2]
  have hg := hr.gap_le hi
  unfold Row.gap at hg
  have he := hr.pos
  refine h ξ ⟨(r.c_pos hi).le.trans h1.1, h1.2.trans (r.next_le_L hi)⟩ ?_
  rw [abs_le]; constructor <;> linarith [h1.1, h1.2, hs.1, hs.2]
theorem slope_bound (hu : ∀ x, HasDerivAt u (u' x) x) {i : ℕ} (hi : i < r.N) {B : ℝ}
    (h : ∀ ξ ∈ Icc 0 L, |u' ξ| ≤ B) : |r.slope (fun k => u (r.c k)) (u L) i| ≤ B := by
  obtain ⟨ξ, h1, h2⟩ := slope_eq hu hi
  rw [h2]
  exact h ξ ⟨(r.c_pos hi).le.trans h1.1, h1.2.trans (r.next_le_L hi)⟩

theorem mid_near (hu : ∀ x, HasDerivAt u (u' x) x) {e : ℝ} (hr : r.Fine e) {i : ℕ} (hi : i < r.N) (h0 : i ≠ 0) {s a η : ℝ}
    (hs : s ∈ r.cell i) (h : ∀ ξ ∈ Icc 0 L, |ξ - s| ≤ 3 * e → |u' ξ - a| ≤ η) :
    |r.mid (fun k => u (r.c k)) i - a| ≤ η := by
  obtain ⟨ξ, h1, h2⟩ := mid_eq hu hi h0
  rw [h2]
  have hg := hr.gap_le hi
  have hg' := hr.gap_le (show i - 1 < r.N by omega)
  have hd := hr.1 i hi
  have hn := r.next_of (show i - 1 + 1 < r.N by omega)
  rw [show i - 1 + 1 = i by omega] at hn
  have e1 := r.c_gt hi
  have e2 := r.c_lt hi
  unfold Row.gap at hg hg'
  unfold Row.d at hd
  rw [hn] at hg'
  have he := hr.pos
  refine h ξ ⟨(r.c_pos (show i - 1 < r.N by omega)).le.trans h1.1, h1.2.trans (r.next_le_L hi)⟩ ?_
  rw [abs_le]; constructor <;> linarith [h1.1, h1.2, hs.1, hs.2]
theorem mid_bound (hu : ∀ x, HasDerivAt u (u' x) x) {i : ℕ} (hi : i < r.N) {B : ℝ}
    (h : ∀ ξ ∈ Icc 0 L, |u' ξ| ≤ B) : |r.mid (fun k => u (r.c k)) i| ≤ B := by
  by_cases h0 : i = 0
  · subst h0
    obtain ⟨ξ, h1, t, ht, h2⟩ := mid_zero (r := r) hu
    have h3 := h ξ ⟨(r.c_pos hi).le.trans h1.1, h1.2.trans (r.c_lt_L r.two).le⟩
    rw [h2, abs_mul, abs_of_nonneg ht.1]
    exact (mul_le_of_le_one_left (abs_nonneg _) ht.2).trans h3
  · obtain ⟨ξ, h1, h2⟩ := mid_eq hu hi h0
    rw [h2]
    exact h ξ ⟨(r.c_pos (show i - 1 < r.N by omega)).le.trans h1.1, h1.2.trans (r.next_le_L hi)⟩

/-- a value carried to a face is near whatever both neighbours are near -/
theorem toFace_near {v : ℕ → ℝ} {i : ℕ} (hi : i < r.N) {a η : ℝ}
    (h : ∀ k < r.N, k = i ∨ k = i + 1 → |v k - a| ≤ η) : |r.toFace v i - a| ≤ η := by
  unfold Row.toFace
  split_ifs with h1
  · have h2 := abs_le.1 (h i hi (Or.inl rfl))
    have h3 := abs_le.1 (h (i + 1) h1 (Or.inr rfl))
    have e1 := r.c_lt hi
    have e2 := r.c_gt h1
    have w0 : 0 ≤ r.wl i := div_nonneg (by linarith) (by linarith)
    have w1 : r.wl i ≤ 1 := (div_le_one (by linarith)).2 (by linarith)
    rw [abs_le]
    constructor <;> nlinarith [mul_nonneg w0 (sub_nonneg.2 h2.1), mul_nonneg w0 (sub_nonneg.2 h3.1), mul_nonneg (sub_nonneg.2 w1) (sub_nonneg.2 h2.1),
      mul_nonneg (sub_nonneg.2 w1) (sub_nonneg.2 h2.2), mul_nonneg w0 (sub_nonneg.2 h3.2)]
  · exact h i hi (Or.inl rfl)

/-- centres near a point of a dual cell, or of a cell -/
theorem c_near_dual {e : ℝ} (hr : r.Fine e) {i : ℕ} (hi : i < r.N) {s : ℝ} (hs : s ∈ r.dual i) {k : ℕ} (hk : k < r.N)
    (h : k = i ∨ k = i + 1) : |r.c k - s| ≤ 3 * e := by
  have hg := hr.gap_le hi
  have he := hr.pos
  unfold Row.gap at hg
  rcases h with rfl | rfl
  · rw [abs_le]; constructor <;> linarith [hs.1, hs.2]
  · rw [← r.next_of hk, abs_le]; constructor <;> linarith [hs.1, hs.2]
theorem c_near_cell {e : ℝ} (hr : r.Fine e) {i : ℕ} (hi : i < r.N) {s : ℝ} (hs : s ∈ r.cell i) : |r.c i - s| ≤ 3 * e := by
  have hd := hr.1 i hi
  have he := hr.pos
  have e1 := r.c_gt hi
  have e2 := r.c_lt hi
  unfold Row.d at hd
  rw [abs_le]; constructor <;> linarith [hs.1, hs.2]
theorem c_mem {i : ℕ} (hi : i < r.N) : r.c i ∈ Icc 0 L := ⟨(r.c_pos hi).le, (r.c_lt_L hi).le⟩
theorem c_zero_lt {e : ℝ} (hr : r.Fine e) : r.c 0 < e := by
  have := hr.1 0 r.N_pos; have h2 := r.d_pos r.N_pos; rw [r.c_zero]; linarith
/-- a point at distance e or more from 0 is not in cell 0 -/
theorem cell_ne_zero {e : ℝ} (hr : r.Fine e) {s : ℝ} (hs : e ≤ s) {i : ℕ} (h : s ∈ r.cell i) : i ≠ 0 := by
  rintro rfl
  have h1 := hr.1 0 r.N_pos
  have h2 := h.2
  unfold Row.d at h1
  rw [r.zero] at h1
  linarith
end GRD1.PD
