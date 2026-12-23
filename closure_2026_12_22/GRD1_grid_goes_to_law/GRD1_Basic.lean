import GRD1_Statement
import Mathlib.MeasureTheory.Measure.WithDensityFinite
import Mathlib.MeasureTheory.Measure.Prod
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic

/-! GRD1, shared facts I: rows of cells, step functions, the measure R dR dz on blocks. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1

/-! ## Rows -/
namespace Row
variable {L : ℝ} (r : Row L)

theorem f_lt {i j : ℕ} (h : i < j) (hj : j ≤ r.N) : r.f i < r.f j := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_lt h
  clear h
  induction k with
  | zero => exact r.up i (by omega)
  | succ k ih => exact (ih (by omega)).trans (r.up (i + k + 1) (by omega))
theorem f_le {i j : ℕ} (h : i ≤ j) (hj : j ≤ r.N) : r.f i ≤ r.f j := by
  rcases h.eq_or_lt with rfl | h
  · exact le_rfl
  · exact (r.f_lt h hj).le
theorem f_nonneg {i : ℕ} (hi : i ≤ r.N) : 0 ≤ r.f i := by
  have := r.f_le (Nat.zero_le i) hi; rwa [r.zero] at this
theorem f_le_L {i : ℕ} (hi : i ≤ r.N) : r.f i ≤ L := by
  have := r.f_le hi le_rfl; rwa [r.last] at this
theorem N_pos : 0 < r.N := by have := r.two; omega
include r in
theorem L_pos : 0 < L := by have := r.f_lt r.N_pos le_rfl; rwa [r.zero, r.last] at this
theorem d_pos {i : ℕ} (hi : i < r.N) : 0 < r.d i := sub_pos.2 (r.up i hi)
theorem c_gt {i : ℕ} (hi : i < r.N) : r.f i < r.c i := by have := r.up i hi; unfold c; linarith
theorem c_lt {i : ℕ} (hi : i < r.N) : r.c i < r.f (i + 1) := by have := r.up i hi; unfold c; linarith
theorem c_pos {i : ℕ} (hi : i < r.N) : 0 < r.c i := (r.f_nonneg hi.le).trans_lt (r.c_gt hi)
theorem c_lt_L {i : ℕ} (hi : i < r.N) : r.c i < L := (r.c_lt hi).trans_le (r.f_le_L hi)
theorem c_lt_c {i j : ℕ} (h : i < j) (hj : j < r.N) : r.c i < r.c j :=
  (r.c_lt (h.trans hj)).trans_le ((r.f_le h hj.le).trans (r.c_gt hj).le)
theorem c_le_c {i j : ℕ} (h : i ≤ j) (hj : j < r.N) : r.c i ≤ r.c j := by
  rcases h.eq_or_lt with rfl | h
  · exact le_rfl
  · exact (r.c_lt_c h hj).le
theorem next_of {i : ℕ} (hi : i + 1 < r.N) : r.next i = r.c (i + 1) := ite_eq_left hi
theorem next_last {i : ℕ} (hi : i + 1 = r.N) : r.next i = L := ite_eq_right (by omega)
theorem next_ge {i : ℕ} (hi : i < r.N) : r.f (i + 1) ≤ r.next i := by
  unfold next; split_ifs with h
  · exact (r.c_gt h).le
  · exact r.f_le_L hi
theorem next_le_L {i : ℕ} (_hi : i < r.N) : r.next i ≤ L := by
  unfold next; split_ifs with h
  · exact (r.c_lt_L h).le
  · exact le_rfl
theorem c_lt_next {i : ℕ} (hi : i < r.N) : r.c i < r.next i := (r.c_lt hi).trans_le (r.next_ge hi)
theorem gap_pos {i : ℕ} (hi : i < r.N) : 0 < r.gap i := sub_pos.2 (r.c_lt_next hi)
theorem next_le_c {i j : ℕ} (h : i < j) (hj : j < r.N) : r.next i ≤ r.c j := by
  rw [r.next_of (by omega)]; exact r.c_le_c h hj
theorem gap_eq {i : ℕ} (hi : i + 1 < r.N) : r.gap i = (r.d i + r.d (i + 1)) / 2 := by
  unfold gap; rw [r.next_of hi]; unfold c d; ring
theorem gap_last {i : ℕ} (hi : i + 1 = r.N) : r.gap i = r.d i / 2 := by
  have h := r.last
  rw [← hi] at h
  unfold gap; rw [r.next_last hi]; unfold c d; rw [h]; ring
theorem c_zero : r.c 0 = r.d 0 / 2 := by unfold c d; rw [r.zero]; ring
theorem c_eq (i : ℕ) : r.c i = r.f i + r.d i / 2 := by unfold c d; ring
theorem half_d_le_c {i : ℕ} (hi : i < r.N) : r.d i / 2 ≤ r.c i := by rw [r.c_eq]; linarith [r.f_nonneg hi.le]
theorem sum_d : ∑ i ∈ Finset.range r.N, r.d i = L := by
  unfold d; rw [Finset.sum_range_sub, r.zero, r.last, sub_zero]

/-- centre k for k < N, the wall for k = N -/
def cw (k : ℕ) : ℝ := if k < r.N then r.c k else L
theorem cw_of {k : ℕ} (hk : k < r.N) : r.cw k = r.c k := ite_eq_left hk
theorem cw_N : r.cw r.N = L := ite_eq_right (lt_irrefl _)
theorem cw_succ {k : ℕ} : r.cw (k + 1) = r.next k := rfl
theorem gap_cw {k : ℕ} (hk : k < r.N) : r.gap k = r.cw (k + 1) - r.cw k := by rw [r.cw_of hk, r.cw_succ]; rfl
theorem sum_gap {j : ℕ} (hj : j < r.N) : ∑ k ∈ Finset.Ico j r.N, r.gap k = L - r.c j := by
  rw [Finset.sum_congr rfl (fun k hk => r.gap_cw (Finset.mem_Ico.1 hk).2), Finset.sum_Ico_eq_sub _ hj.le,
    Finset.sum_range_sub, Finset.sum_range_sub, r.cw_N, r.cw_of hj]
  ring

theorem cell_disj {i j : ℕ} (hi : i < r.N) (hj : j < r.N) (h : i ≠ j) : Disjoint (r.cell i) (r.cell j) := by
  wlog hij : i < j generalizing i j
  · exact (this hj hi h.symm (by omega)).symm
  refine Set.disjoint_left.2 fun s hs ht => ?_
  have := r.f_le (show i + 1 ≤ j from hij) hj.le
  exact absurd (hs.2.trans_le this) (not_lt.2 ht.1.le)
theorem dual_disj {i j : ℕ} (hi : i < r.N) (hj : j < r.N) (h : i ≠ j) : Disjoint (r.dual i) (r.dual j) := by
  wlog hij : i < j generalizing i j
  · exact (this hj hi h.symm (by omega)).symm
  refine Set.disjoint_left.2 fun s hs ht => ?_
  exact absurd (hs.2.trans_le (r.next_le_c hij hj)) (not_lt.2 ht.1.le)
theorem strip_dual {i : ℕ} (hi : i < r.N) {s : ℝ} (h0 : s ∈ Ioo 0 (r.c 0)) : s ∉ r.dual i := fun h =>
  absurd (h0.2.trans_le (r.c_le_c (Nat.zero_le i) hi)) (not_lt.2 h.1.le)
theorem cell_sub {i : ℕ} (hi : i < r.N) : r.cell i ⊆ Ioo 0 L := Ioo_subset_Ioo (r.f_nonneg hi.le) (r.f_le_L hi)
theorem dual_sub {i : ℕ} (hi : i < r.N) : r.dual i ⊆ Ioo 0 L := Ioo_subset_Ioo (r.c_pos hi).le (r.next_le_L hi)

/-- every point of (0, L) that is not a face lies in a cell -/
theorem mem_cell {s : ℝ} (h0 : 0 < s) (hL : s < L) (hs : ∀ i ≤ r.N, s ≠ r.f i) : ∃ i < r.N, s ∈ r.cell i := by
  have hex : ∃ k, k ≤ r.N ∧ s < r.f k := ⟨r.N, le_rfl, by rwa [r.last]⟩
  classical
  have hk := Nat.find_spec hex
  have h1 : Nat.find hex ≠ 0 := by intro h; rw [h, r.zero] at hk; exact absurd hk.2 (not_lt.2 h0.le)
  obtain ⟨m, hm⟩ := Nat.exists_eq_succ_of_ne_zero h1
  have h2 : ¬ (m ≤ r.N ∧ s < r.f m) := Nat.find_min hex (by omega)
  rw [hm] at hk
  have h3 : r.f m ≤ s := by by_contra h; exact h2 ⟨by omega, not_le.1 h⟩
  exact ⟨m, by omega, lt_of_le_of_ne h3 (hs m (by omega)).symm, hk.2⟩
/-- every point of (0, L) that is not a centre lies before the first centre or in a dual cell -/
theorem mem_dual {s : ℝ} (h0 : 0 < s) (hL : s < L) (hs : ∀ i < r.N, s ≠ r.c i) : s ∈ Ioo 0 (r.c 0) ∨ ∃ i < r.N, s ∈ r.dual i := by
  have hex : ∃ k, k ≤ r.N ∧ s < r.cw k := ⟨r.N, le_rfl, by rwa [r.cw_N]⟩
  classical
  have hk := Nat.find_spec hex
  rcases Nat.eq_zero_or_pos (Nat.find hex) with h | h
  · left; rw [h, r.cw_of r.N_pos] at hk; exact ⟨h0, hk.2⟩
  · right
    obtain ⟨m, hm⟩ := Nat.exists_eq_succ_of_ne_zero h.ne'
    have h2 : ¬ (m ≤ r.N ∧ s < r.cw m) := Nat.find_min hex (by omega)
    rw [hm] at hk
    have hmN : m < r.N := by omega
    have h3 : r.c m ≤ s := by rw [← r.cw_of hmN]; by_contra h; exact h2 ⟨by omega, not_le.1 h⟩
    exact ⟨m, hmN, lt_of_le_of_ne h3 (hs m hmN).symm, hk.2⟩
theorem ae_cell : ∀ᵐ s ∂(volume.restrict (Ioo 0 L)), ∃ i < r.N, s ∈ r.cell i := by
  have hfin : (r.f '' (Finset.range (r.N + 1) : Set ℕ)).Finite := (Finset.finite_toSet _).image _
  rw [ae_restrict_iff' measurableSet_Ioo]
  filter_upwards [hfin.countable.ae_notMem volume] with s hs h
  exact r.mem_cell h.1 h.2 fun i hi e => hs ⟨i, by simp; omega, e.symm⟩
theorem ae_dual : ∀ᵐ s ∂(volume.restrict (Ioo 0 L)), s ∈ Ioo 0 (r.c 0) ∨ ∃ i < r.N, s ∈ r.dual i := by
  have hfin : (r.c '' (Finset.range (r.N + 1) : Set ℕ)).Finite := (Finset.finite_toSet _).image _
  rw [ae_restrict_iff' measurableSet_Ioo]
  filter_upwards [hfin.countable.ae_notMem volume] with s hs h
  exact r.mem_dual h.1 h.2 fun i hi e => hs ⟨i, by simp; omega, e.symm⟩

variable {r}
theorem Fine.pos {e : ℝ} (h : r.Fine e) : 0 < e := (r.d_pos r.N_pos).trans_le (h.1 0 r.N_pos)
theorem Fine.mono {e e' : ℝ} (h : r.Fine e) (he : e ≤ e') : r.Fine e' :=
  ⟨fun i hi => (h.1 i hi).trans he, fun i hi => (h.2 i hi).trans (mul_le_mul_of_nonneg_right he (r.d_pos (by omega)).le)⟩
theorem Fine.up {e : ℝ} (h : r.Fine e) (he : e ≤ 1 / 2) {i : ℕ} (hi : i + 1 < r.N) : r.d (i + 1) ≤ 3 / 2 * r.d i := by
  have h1 := (abs_le.1 ((h.mono he).2 i hi)).2; linarith
theorem Fine.down {e : ℝ} (h : r.Fine e) (he : e ≤ 1 / 2) {i : ℕ} (hi : i + 1 < r.N) : r.d i ≤ 2 * r.d (i + 1) := by
  have h1 := (abs_le.1 ((h.mono he).2 i hi)).1; linarith
theorem Fine.gap_le {e : ℝ} (h : r.Fine e) {i : ℕ} (hi : i < r.N) : r.gap i ≤ e := by
  rcases Nat.lt_or_ge (i + 1) r.N with h1 | h1
  · rw [r.gap_eq h1]; linarith [h.1 i hi, h.1 (i + 1) h1]
  · rw [r.gap_last (by omega)]; linarith [h.1 i hi, r.d_pos hi]
end Row

/-! ## Step functions -/
/-- the first N sets are pairwise disjoint -/
def Disj (N : ℕ) (A : ℕ → Set ℝ) : Prop := ∀ i < N, ∀ j < N, i ≠ j → Disjoint (A i) (A j)

section Step
variable {F : Type} [NormedAddCommGroup F] {N M : ℕ} {A B : ℕ → Set ℝ}

theorem step_of_mem (hA : Disj N A) (hB : Disj M B) {q : ℕ → ℕ → F} {i j : ℕ} (hi : i < N) (hj : j < M) {p : ℝ × ℝ}
    (hp : p ∈ A i ×ˢ B j) : step N M A B q p = q i j := by
  unfold step
  rw [Finset.sum_eq_single_of_mem i (Finset.mem_range.2 hi), Finset.sum_eq_single_of_mem j (Finset.mem_range.2 hj),
    indicator_of_mem hp]
  · intro k hk hkj
    exact indicator_of_notMem (fun h => Set.disjoint_left.1 (hB k (Finset.mem_range.1 hk) j hj hkj) h.2 hp.2) _
  · intro k hk hki
    exact Finset.sum_eq_zero fun l _ =>
      indicator_of_notMem (fun h => Set.disjoint_left.1 (hA k (Finset.mem_range.1 hk) i hi hki) h.1 hp.1) _
theorem step_of_notMem {q : ℕ → ℕ → F} {p : ℝ × ℝ} (hp : ∀ i < N, ∀ j < M, p ∉ A i ×ˢ B j) : step N M A B q p = 0 :=
  Finset.sum_eq_zero fun i hi => Finset.sum_eq_zero fun j hj =>
    indicator_of_notMem (hp i (Finset.mem_range.1 hi) j (Finset.mem_range.1 hj)) _
theorem comp_step {F' : Type} [NormedAddCommGroup F'] (hA : Disj N A) (hB : Disj M B) (φ : F → F') (h0 : φ 0 = 0)
    (q : ℕ → ℕ → F) (p : ℝ × ℝ) : φ (step N M A B q p) = step N M A B (fun i j => φ (q i j)) p := by
  by_cases h : ∃ i < N, ∃ j < M, p ∈ A i ×ˢ B j
  · obtain ⟨i, hi, j, hj, hp⟩ := h
    rw [step_of_mem hA hB hi hj hp, step_of_mem hA hB hi hj hp]
  · push Not at h
    rw [step_of_notMem h, step_of_notMem h, h0]
theorem step_add (q q' : ℕ → ℕ → F) (p : ℝ × ℝ) :
    step N M A B (fun i j => q i j + q' i j) p = step N M A B q p + step N M A B q' p := by
  unfold step
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun j _ => ?_
  by_cases h : p ∈ A i ×ˢ B j
  · simp only [indicator_of_mem h]
  · simp only [indicator_of_notMem h, add_zero]
theorem step_congr {q q' : ℕ → ℕ → F} (h : ∀ i < N, ∀ j < M, q i j = q' i j) : step N M A B q = step N M A B q' := by
  funext p; unfold step
  exact Finset.sum_congr rfl fun i hi => Finset.sum_congr rfl fun j hj => by rw [h i (Finset.mem_range.1 hi) j (Finset.mem_range.1 hj)]

variable [NormedSpace ℝ F]
theorem step_smul (t : ℝ) (q : ℕ → ℕ → F) (p : ℝ × ℝ) : step N M A B (fun i j => t • q i j) p = t • step N M A B q p := by
  unfold step
  rw [Finset.smul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Finset.smul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  by_cases h : p ∈ A i ×ˢ B j
  · simp only [indicator_of_mem h]
  · simp only [indicator_of_notMem h, smul_zero]

variable (μ : Measure (ℝ × ℝ)) [IsFiniteMeasure μ]
omit [NormedSpace ℝ F] in
theorem integrable_step (hA : ∀ i, MeasurableSet (A i)) (hB : ∀ j, MeasurableSet (B j)) (q : ℕ → ℕ → F) :
    Integrable (step N M A B q) μ := by
  unfold step
  exact integrable_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => (integrable_const _).indicator ((hA i).prod (hB j))
omit [NormedSpace ℝ F] in
theorem memLp_step (hA : ∀ i, MeasurableSet (A i)) (hB : ∀ j, MeasurableSet (B j)) (q : ℕ → ℕ → F) (s : ENNReal) :
    MemLp (step N M A B q) s μ := by
  unfold step
  exact memLp_finsetSum _ fun i _ => memLp_finsetSum _ fun j _ =>
    memLp_indicator_const s ((hA i).prod (hB j)) _ (Or.inr (measure_ne_top _ _))
theorem integral_step [CompleteSpace F] (hA : ∀ i, MeasurableSet (A i)) (hB : ∀ j, MeasurableSet (B j)) (q : ℕ → ℕ → F) :
    ∫ p, step N M A B q p ∂μ = ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, μ.real (A i ×ˢ B j) • q i j := by
  unfold step
  rw [integral_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => (integrable_const _).indicator ((hA i).prod (hB j))]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [integral_finsetSum _ fun j _ => (integrable_const _).indicator ((hA i).prod (hB j))]
  exact Finset.sum_congr rfl fun j _ => integral_indicator_const _ ((hA i).prod (hB j))
end Step

/-! ## The measure R dR dz -/
section Mu
variable {X Z : ℝ}

theorem muR_Ioo {a b : ℝ} (ha : 0 ≤ a) (hab : a ≤ b) (hb : b ≤ X) : muR X (Ioo a b) = ENNReal.ofReal ((b ^ 2 - a ^ 2) / 2) := by
  unfold muR
  rw [withDensity_apply _ measurableSet_Ioo, Measure.restrict_restrict measurableSet_Ioo,
    inter_eq_left.2 (Ioo_subset_Ioo ha hb), ← ofReal_integral_eq_lintegral_ofReal]
  · rw [← integral_Ioc_eq_integral_Ioo, ← intervalIntegral.integral_of_le hab, integral_id]
  · exact (continuous_id.integrableOn_Icc (a := a) (b := b)).mono_set Ioo_subset_Icc_self
  · filter_upwards [ae_restrict_mem measurableSet_Ioo] with s hs
    exact ha.trans hs.1.le
theorem muR_real {a b : ℝ} (ha : 0 ≤ a) (hab : a ≤ b) (hb : b ≤ X) : (muR X).real (Ioo a b) = (b ^ 2 - a ^ 2) / 2 := by
  rw [measureReal_def, muR_Ioo ha hab hb, ENNReal.toReal_ofReal]; nlinarith
instance : IsFiniteMeasure (muR X) := by
  unfold muR
  refine isFiniteMeasure_withDensity_ofReal ?_
  exact ((continuous_id.integrableOn_Icc (a := 0) (b := X)).mono_set Ioo_subset_Icc_self).2
instance : IsFiniteMeasure (mu X Z) := by unfold mu; infer_instance
theorem vol_real {a b : ℝ} (ha : 0 ≤ a) (hab : a ≤ b) (hb : b ≤ Z) : (volume.restrict (Ioo 0 Z)).real (Ioo a b) = b - a := by
  rw [measureReal_restrict_apply measurableSet_Ioo, inter_eq_left.2 (Ioo_subset_Ioo ha hb), Real.volume_real_Ioo_of_le hab]
theorem mu_real (S T : Set ℝ) : (mu X Z).real (S ×ˢ T) = (muR X).real S * (volume.restrict (Ioo 0 Z)).real T := by
  unfold mu; rw [measureReal_def, Measure.prod_prod, ENNReal.toReal_mul]; rfl
theorem mu_block {a b a' b' : ℝ} (ha : 0 ≤ a) (hab : a ≤ b) (hb : b ≤ X) (ha' : 0 ≤ a') (hab' : a' ≤ b') (hb' : b' ≤ Z) :
    (mu X Z).real (Ioo a b ×ˢ Ioo a' b') = (b ^ 2 - a ^ 2) / 2 * (b' - a') := by
  rw [mu_real, muR_real ha hab hb, vol_real ha' hab' hb']
/-- mu is the plain area on (0, X) x (0, Z) with the density R -/
theorem mu_eq : mu X Z = (volume.restrict (Ioo 0 X ×ˢ Ioo 0 Z)).withDensity fun p => ENNReal.ofReal p.1 := by
  unfold mu muR
  rw [prod_withDensity_left (by fun_prop), Measure.prod_restrict, ← Measure.volume_eq_prod]
theorem mu_ac : mu X Z ≪ volume := by
  rw [mu_eq]; exact (withDensity_absolutelyContinuous _ _).trans Measure.absolutelyContinuous_restrict
theorem ae_mu : ∀ᵐ p ∂(mu X Z), p ∈ Ioo 0 X ×ˢ Ioo 0 Z := by
  rw [mu_eq]; exact (withDensity_absolutelyContinuous _ _).ae_le (ae_restrict_mem (measurableSet_Ioo.prod measurableSet_Ioo))
theorem integral_mu {F : Type} [NormedAddCommGroup F] [NormedSpace ℝ F] (f : ℝ × ℝ → F) :
    ∫ p, f p ∂(mu X Z) = ∫ p in Ioo 0 X ×ˢ Ioo 0 Z, p.1 • f p := by
  rw [mu_eq, integral_withDensity_eq_integral_toReal_smul (by fun_prop) (Eventually.of_forall fun _ => ENNReal.ofReal_lt_top)]
  refine setIntegral_congr_fun (measurableSet_Ioo.prod measurableSet_Ioo) fun p hp => ?_
  simp only [ENNReal.toReal_ofReal hp.1.1.le]
/-- a property that holds for almost every R in (0, X) and one for almost every z in (0, Z) hold together almost everywhere -/
theorem ae_prod {P Q : ℝ → Prop} (hP : ∀ᵐ s ∂(volume.restrict (Ioo 0 X)), P s) (hQ : ∀ᵐ t ∂(volume.restrict (Ioo 0 Z)), Q t) :
    ∀ᵐ p ∂(mu X Z), P p.1 ∧ Q p.2 := by
  have h1 : ∀ᵐ s ∂(muR X), P s := (withDensity_absolutelyContinuous _ _).ae_le hP
  unfold mu
  exact (Measure.quasiMeasurePreserving_fst.ae h1).and (Measure.quasiMeasurePreserving_snd.ae hQ)
end Mu
end GRD1
