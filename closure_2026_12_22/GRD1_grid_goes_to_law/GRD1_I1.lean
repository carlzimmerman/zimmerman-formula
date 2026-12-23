import GRD1_Hat

/-! GRD1, part I, step 1: families of one-dimensional kernels on a row; cells, duals, hats, bumps. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PI

/-- plain length on (0, L) -/
abbrev nu (L : ℝ) : Measure ℝ := volume.restrict (Ioo 0 L)
/-- the function 1 on S, 0 elsewhere -/
def ind (S : Set ℝ) (s : ℝ) : ℝ := S.indicator (fun _ => (1 : ℝ)) s
theorem ind_mem {S : Set ℝ} {s : ℝ} (h : s ∈ S) : ind S s = 1 := indicator_of_mem h _
theorem ind_notMem {S : Set ℝ} {s : ℝ} (h : s ∉ S) : ind S s = 0 := indicator_of_notMem h _
theorem ind_nonneg (S : Set ℝ) (s : ℝ) : 0 ≤ ind S s := by
  by_cases h : s ∈ S
  · rw [ind_mem h]; exact zero_le_one
  · rw [ind_notMem h]
theorem mem_of_ind {S : Set ℝ} {s : ℝ} (h : ind S s ≠ 0) : s ∈ S := by by_contra h'; exact h (ind_notMem h')
theorem ind_int (L a b : ℝ) : Integrable (ind (Ioo a b)) (nu L) := (integrable_const (1 : ℝ)).indicator measurableSet_Ioo
theorem ind_val {L a b : ℝ} (ha : 0 ≤ a) (hab : a ≤ b) (hb : b ≤ L) : ∫ s, ind (Ioo a b) s ∂nu L = b - a := by
  show ∫ s, (Ioo a b).indicator (fun _ => (1 : ℝ)) s ∂nu L = _
  rw [integral_indicator_const _ measurableSet_Ioo, smul_eq_mul, mul_one, vol_real ha hab hb]

variable {L : ℝ} {r : Row L} {t e A : ℝ}
theorem cell_int (r : Row L) (i : ℕ) : Integrable (ind (r.cell i)) (nu L) := ind_int _ _ _
theorem dual_int (r : Row L) (i : ℕ) : Integrable (ind (r.dual i)) (nu L) := ind_int _ _ _
theorem cell_val (r : Row L) {i : ℕ} (hi : i < r.N) : ∫ s, ind (r.cell i) s ∂nu L = r.d i :=
  ind_val (r.f_nonneg hi.le) (r.up i hi).le (r.f_le_L hi)
theorem dual_val (r : Row L) {i : ℕ} (hi : i < r.N) : ∫ s, ind (r.dual i) s ∂nu L = r.gap i :=
  ind_val (r.c_pos hi).le (r.c_lt_next hi).le (r.next_le_L hi)

theorem cell_near (h : r.Fine e) {i : ℕ} (hi : i < r.N) {s : ℝ} (hs : s ∈ r.cell i) : |s - r.c i| ≤ e := by
  have h1 := h.1 i hi
  have h2 := r.c_eq i
  have h3 : s < r.f i + r.d i := by have := hs.2; unfold Row.d; linarith
  have h4 := hs.1
  have h5 := h.pos
  rw [abs_le]; constructor <;> linarith
theorem dual_near (h : r.Fine e) {i : ℕ} (hi : i < r.N) {s : ℝ} (hs : s ∈ r.dual i) : |s - r.c i| ≤ e := by
  have h1 := h.gap_le hi
  have h2 := r.next_eq i
  have h3 := hs.1
  have h4 := hs.2
  have h5 := h.pos
  rw [abs_le]; constructor <;> linarith
/-- centres away from the ends belong to inner cells -/
theorem inside (h : r.Fine e) (he : e ≤ t / 20) {i : ℕ} (hi : i < r.N) (h1 : t / 2 ≤ r.c i) (h2 : r.c i ≤ L - t / 2) :
    i ≠ 0 ∧ i + 2 < r.N := by
  have h0 := h.pos
  constructor
  · rintro rfl
    have := r.c_zero; have := h.1 0 hi; linarith
  · by_contra h3
    rcases Nat.lt_or_ge (i + 1) r.N with h4 | h4
    · have a1 := r.next_eq i
      rw [r.next_of h4] at a1
      have a2 := r.next_eq (i + 1)
      rw [r.next_last (by omega), r.gap_last (by omega)] at a2
      have := h.gap_le hi; have := h.1 (i + 1) h4; linarith
    · have a2 := r.next_eq i
      rw [r.next_last (by omega), r.gap_last (by omega)] at a2
      have := h.1 i hi; linarith

/-- a family of kernels, one per cell, that lives near its cell and has the integral ω i up to the fraction A e away from the ends of the row -/
structure Ker (r : Row L) (t e A : ℝ) (ω : ℕ → ℝ) (K : ℕ → ℝ → ℝ) : Prop where
  int : ∀ i < r.N, Integrable (K i) (nu L)
  supp : ∀ i < r.N, ∀ s ∈ Ioo 0 L, K i s ≠ 0 → |s - r.c i| ≤ 3 * e
  mass : ∀ i < r.N, t / 2 ≤ r.c i → r.c i ≤ L - t / 2 → |∫ s, K i s ∂nu L - ω i| ≤ A * e * ω i
  size : ∀ i < r.N, t / 2 ≤ r.c i → r.c i ≤ L - t / 2 → ∫ s, |K i s| ∂nu L ≤ A * ω i

theorem Ker.of_nonneg {ω : ℕ → ℝ} {K : ℕ → ℝ → ℝ} (hA : 2 ≤ A) (h0 : 0 < e) (h1 : e ≤ 1 / 2) (hω : ∀ i < r.N, 0 ≤ ω i)
    (int : ∀ i < r.N, Integrable (K i) (nu L)) (supp : ∀ i < r.N, ∀ s ∈ Ioo 0 L, K i s ≠ 0 → |s - r.c i| ≤ 3 * e)
    (nn : ∀ i < r.N, ∀ s, 0 ≤ K i s)
    (mass : ∀ i < r.N, t / 2 ≤ r.c i → r.c i ≤ L - t / 2 → |∫ s, K i s ∂nu L - ω i| ≤ 3 / 2 * e * ω i) : Ker r t e A ω K := by
  refine ⟨int, supp, fun i hi a b => (mass i hi a b).trans ?_, fun i hi a b => ?_⟩
  · have := mul_nonneg h0.le (hω i hi); nlinarith
  · simp_rw [abs_of_nonneg (nn i hi _)]
    have a1 := (abs_le.1 (mass i hi a b)).2
    have a2 := hω i hi
    have a3 : e * ω i ≤ 1 / 2 * ω i := mul_le_mul_of_nonneg_right h1 a2
    nlinarith

section Fams
variable (h : r.Fine e) (h1 : e ≤ 1 / 2) (he : e ≤ t / 20) (hA : 2 ≤ A)
include h h1 hA
theorem ker_cell : Ker r t e A r.d (fun i => ind (r.cell i)) :=
  Ker.of_nonneg hA h.pos h1 (fun i hi => (r.d_pos hi).le) (fun i _ => cell_int r i)
    (fun i hi s _ hs => (cell_near h hi (mem_of_ind hs)).trans (by linarith [h.pos])) (fun i _ s => ind_nonneg _ s)
    fun i hi _ _ => by
      rw [cell_val r hi, sub_self, abs_zero]; have := h.pos; have := r.d_pos hi; positivity
theorem ker_dual : Ker r t e A r.gap (fun i => ind (r.dual i)) :=
  Ker.of_nonneg hA h.pos h1 (fun i hi => (r.gap_pos hi).le) (fun i _ => dual_int r i)
    (fun i hi s _ hs => (dual_near h hi (mem_of_ind hs)).trans (by linarith [h.pos])) (fun i _ s => ind_nonneg _ s)
    fun i hi _ _ => by
      rw [dual_val r hi, sub_self, abs_zero]; have := h.pos; have := r.gap_pos hi; positivity
include he
theorem ker_hat : Ker r t e A r.d r.hat := by
  have h0 := h.pos
  refine Ker.of_nonneg hA h0 h1 (fun i hi => (r.d_pos hi).le)
    (fun i _ => ((r.hat_continuous i).integrableOn_Icc (a := 0) (b := L)).mono_set Ioo_subset_Icc_self) ?_ (fun i hi s => r.hat_nonneg hi s) ?_
  · intro i hi s hs hne
    have a1 : s < r.next i := by by_contra h'; exact hne (r.hat_high hi (not_lt.1 h'))
    rw [r.next_eq] at a1
    have a2 := h.gap_le hi
    have a3 : r.c i - e ≤ s := by
      by_cases hz : i = 0
      · subst hz; have := r.c_zero; have := h.1 0 hi; have := hs.1; linarith
      · have b1 : r.c (i - 1) < s := by by_contra h'; exact hne (r.hat_low hi hz (not_lt.1 h'))
        have b2 := r.next_eq (i - 1)
        rw [r.next_of (by omega), Nat.sub_add_cancel (by omega)] at b2
        have b3 := h.gap_le (i := i - 1) (by omega)
        linarith
    rw [abs_le]; constructor <;> linarith
  · intro i hi g1 g2
    obtain ⟨hz, hN⟩ := inside h he hi g1 g2
    obtain ⟨k, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hz
    simp only [Nat.succ_eq_add_one] at *
    rw [← integral_Ioc_eq_integral_Ioo, ← intervalIntegral.integral_of_le r.L_pos.le, r.integral_hat_succ hi, r.gap_eq hi,
      r.gap_eq (show k + 1 + 1 < r.N by omega)]
    have a1 := abs_le.1 (h.2 k hi)
    have a2 := abs_le.1 (h.2 (k + 1) (by omega))
    have a3 : e * r.d k ≤ e * (2 * r.d (k + 1)) := mul_le_mul_of_nonneg_left (h.down h1 hi) h0.le
    have a4 := mul_pos h0 (r.d_pos hi)
    rw [abs_le]; constructor <;> linarith [a1.1, a1.2, a2.1, a2.2]
end Fams

theorem bump_int (r : Row L) (i : ℕ) : Integrable (r.bump i) (nu L) :=
  ((r.bump_continuous i).integrableOn_Icc (a := 0) (b := L)).mono_set Ioo_subset_Icc_self
theorem bump_eq (r : Row L) {i : ℕ} (hi : i < r.N) (s : ℝ) : r.bump i s = (r.dual i).indicator (r.bump i) s := by
  by_cases hs : s ∈ r.dual i
  · rw [indicator_of_mem hs]
  · rw [indicator_of_notMem hs, r.bump_off hi hs]
theorem bump_val (r : Row L) {i : ℕ} (hi : i < r.N) : ∫ s, r.bump i s ∂nu L = r.gap i := by
  rw [integral_congr_ae (Eventually.of_forall (bump_eq r hi)), integral_indicator (r.meas_dual i), Measure.restrict_restrict (r.meas_dual i),
    inter_eq_left.2 (r.dual_sub hi), Row.dual, ← integral_Ioc_eq_integral_Ioo, ← intervalIntegral.integral_of_le (r.c_lt_next hi).le,
    r.integral_bump hi]
theorem ker_bump (h : r.Fine e) (hA : Cs ≤ A) : Ker r t e A r.gap r.bump := by
  have h0 := h.pos
  have hA0 := Cs_nonneg.trans hA
  refine ⟨fun i _ => bump_int r i, fun i hi s _ hs => ?_, fun i hi _ _ => ?_, fun i hi _ _ => ?_⟩
  · have : s ∈ r.dual i := by by_contra h'; exact hs (r.bump_off hi h')
    exact (dual_near h hi this).trans (by linarith)
  · rw [bump_val r hi, sub_self, abs_zero]; have := r.gap_pos hi; positivity
  · have a1 : ∫ s, |r.bump i s| ∂nu L ≤ ∫ s, A * ind (r.dual i) s ∂nu L := by
      refine integral_mono (bump_int r i).abs ((dual_int r i).const_mul A) fun s => ?_
      by_cases hs : s ∈ r.dual i
      · simp only [ind_mem hs, mul_one]; exact (r.bump_le i s).trans hA
      · simp only [ind_notMem hs, r.bump_off hi hs, abs_zero, mul_zero, le_refl]
    rwa [integral_const_mul, dual_val r hi] at a1

end GRD1.PI
