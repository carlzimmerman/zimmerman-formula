import GRD1_B1
import Mathlib.Algebra.Order.Chebyshev

/-! GRD1, target 3, file 2: the slopes control the values (Poincare on the lattice), and the lattice has a state of least energy. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PB
variable {n : ℕ} (B : SOB1.Box n) (m : ℕ)

theorem diff_apply (v : Nd n → ℝ) (k : Nd n) (i : Fin (n + 1)) :
    boxDiff B m v k i = (v (k + Pi.single i 1) - v k) / side B m i := rfl

theorem diff_sub (v v' : Nd n → ℝ) : boxDiff B m (v - v') = boxDiff B m v - boxDiff B m v' := by
  funext k; ext i
  simp only [Pi.sub_apply, PiLp.sub_apply, diff_apply]
  ring

theorem update_succ (k : Nd n) (l : ℕ) : Function.update k 0 l + Pi.single 0 1 = Function.update k 0 (l + 1) := by
  funext j
  by_cases h : j = 0
  · subst h; simp
  · simp [h]

theorem tele (hm : 0 < m) {v : Nd n → ℝ} (h0 : ∀ k : Nd n, k 0 = 0 → v k = 0) (k : Nd n) (j : ℕ) :
    v (Function.update k 0 j) = ∑ l ∈ Finset.range j, side B m 0 * boxDiff B m v (Function.update k 0 l) 0 := by
  have hs := (side_pos B m hm 0).ne'
  induction j with
  | zero => rw [h0 _ (by simp)]; simp
  | succ l ih =>
    rw [Finset.sum_range_succ, ← ih, diff_apply, update_succ]
    field_simp
    ring

theorem swap_sum (f : Nd n → ℝ) :
    ∑ k ∈ boxCells n m, ∑ l ∈ Finset.range m, f (Function.update k 0 l) = m * ∑ k ∈ boxCells n m, f k := by
  rw [← Finset.sum_product']
  have h : ∑ p ∈ boxCells n m ×ˢ Finset.range m, f (Function.update p.1 0 p.2)
      = ∑ p ∈ boxCells n m ×ˢ Finset.range m, f p.1 := by
    refine Finset.sum_nbij' (fun p => (Function.update p.1 0 p.2, p.1 0)) (fun p => (Function.update p.1 0 p.2, p.1 0))
      ?_ ?_ ?_ ?_ ?_
    · intro p hp
      rw [Finset.mem_product, mem_cells, Finset.mem_range] at hp ⊢
      refine ⟨fun i => ?_, hp.1 0⟩
      by_cases h : i = 0
      · subst h; simpa using hp.2
      · simpa [h] using hp.1 i
    · intro p hp
      rw [Finset.mem_product, mem_cells, Finset.mem_range] at hp ⊢
      refine ⟨fun i => ?_, hp.1 0⟩
      by_cases h : i = 0
      · subst h; simpa using hp.2
      · simpa [h] using hp.1 i
    · intro p _; simp
    · intro p _; simp
    · intro p _; rfl
  rw [h, Finset.sum_product]
  simp only [Finset.sum_const, Finset.card_range, nsmul_eq_mul]
  rw [Finset.mul_sum]

theorem poinc_sum (hm : 0 < m) {v : Nd n → ℝ} (h0 : ∀ k : Nd n, k 0 = 0 → v k = 0) :
    ∑ k ∈ boxCells n m, v k ^ 2 ≤ B.L 0 ^ 2 * ∑ k ∈ boxCells n m, ‖boxDiff B m v k‖ ^ 2 := by
  have h1 : ∀ k ∈ boxCells n m, v k ^ 2
      ≤ m * (side B m 0 ^ 2 * ∑ l ∈ Finset.range m, ‖boxDiff B m v (Function.update k 0 l)‖ ^ 2) := by
    intro k hk
    have hk0 := (mem_cells m).1 hk 0
    have e := tele B m hm h0 k (k 0)
    rw [Function.update_eq_self] at e
    rw [e]
    refine sq_sum_le_card_mul_sum_sq.trans ?_
    rw [Finset.card_range]
    refine mul_le_mul (by exact_mod_cast hk0.le) ?_ (Finset.sum_nonneg fun _ _ => sq_nonneg _) (Nat.cast_nonneg _)
    rw [Finset.mul_sum]
    refine (Finset.sum_le_sum_of_subset_of_nonneg (Finset.range_subset_range.2 hk0.le) fun _ _ _ => sq_nonneg _).trans ?_
    refine Finset.sum_le_sum fun l _ => ?_
    rw [mul_pow]
    refine mul_le_mul_of_nonneg_left ?_ (sq_nonneg _)
    have := PiLp.norm_apply_le (boxDiff B m v (Function.update k 0 l)) 0
    rw [← sq_abs, ← Real.norm_eq_abs]
    exact pow_le_pow_left₀ (norm_nonneg _) this 2
  refine (Finset.sum_le_sum h1).trans (le_of_eq ?_)
  rw [← Finset.mul_sum, ← Finset.mul_sum, swap_sum m (fun k => ‖boxDiff B m v k‖ ^ 2), ← m_side B m hm 0]
  ring

/-- the slopes control the values -/
theorem poinc (hm : 0 < m) {v : Nd n → ℝ} (h0 : ∀ k : Nd n, k 0 = 0 → v k = 0) :
    ‖st B m v‖ ≤ B.L 0 * ‖st B m (boxDiff B m v)‖ := by
  refine le_of_sq_le_sq ?_ (mul_nonneg (B.L_pos 0).le (norm_nonneg _))
  rw [mul_pow, st_norm_sq B m hm, st_norm_sq B m hm, ← Finset.mul_sum, ← Finset.mul_sum]
  have h := mul_le_mul_of_nonneg_left (poinc_sum B m hm h0) (vol_pos B m hm).le
  simp only [Real.norm_eq_abs, sq_abs]
  linarith

theorem walls_zero {v : Nd n → ℝ} (h : Walls m v) (k : Nd n) (hk : k 0 = 0) : v k = 0 := h k ⟨0, Or.inl hk⟩

/-- the lower bound of the lattice energy by the fields -/
theorem energy_lower (hm : 0 < m) (K : SOB1.Coef) (γ : Nd n → SOB1.Vec n) (ρ : B.L2Q) {v : Nd n → ℝ} (hv : Walls m v) :
    K.c / K.a0 ^ 2 / 2 * ‖st B m (boxDiff B m v + γ)‖ ^ 2 - 2 * K.c * B.μ.real univ
      - ‖ρ‖ * (B.L 0 * (‖st B m (boxDiff B m v + γ)‖ + ‖st B m γ‖)) ≤ boxEnergy B m K γ ρ v := by
  rw [energy_eq B m hm]
  have h1 := B.Phi0_lower K (st B m (boxDiff B m v + γ))
  unfold SOB1.Box.Phi0 at h1
  have h2 := (abs_le.1 (abs_real_inner_le_norm ρ (st B m v))).1
  have h3 := poinc B m hm (walls_zero m hv)
  have h4 : ‖st B m (boxDiff B m v)‖ ≤ ‖st B m (boxDiff B m v + γ)‖ + ‖st B m γ‖ := by
    have : st B m (boxDiff B m v) = st B m (boxDiff B m v + γ) - st B m γ := by rw [st_add, add_sub_cancel_right]
    rw [this]; exact norm_sub_le _ _
  have h5 := mul_le_mul_of_nonneg_left (h3.trans (mul_le_mul_of_nonneg_left h4 (B.L_pos 0).le)) (norm_nonneg ρ)
  linarith

/-- the inner nodes -/
abbrev Inn (n m : ℕ) := {k : Nd n // k ∈ (boxCells n m).filter fun k : Nd n => ∀ i, k i ≠ 0}

/-- values on the inner nodes, continued by 0 -/
def ext (u : Inn n m → ℝ) (k : Nd n) : ℝ :=
  if h : k ∈ (boxCells n m).filter fun k => ∀ i, k i ≠ 0 then u ⟨k, h⟩ else 0

theorem ext_walls (u) : Walls m (ext (n := n) m u) := by
  intro k ⟨i, hi⟩
  unfold ext
  rw [dite_eq_right]
  intro h
  rw [Finset.mem_filter, mem_cells] at h
  rcases hi with hi | hi
  · exact h.2 i hi
  · exact absurd (h.1 i) (not_lt.2 hi)

theorem ext_surj {v : Nd n → ℝ} (hv : Walls m v) : ext m (fun k => v k.1) = v := by
  funext k
  unfold ext
  split_ifs with h
  · rfl
  · rw [Finset.mem_filter, mem_cells] at h
    refine (hv k ?_).symm
    by_contra hc
    push Not at hc
    exact h ⟨fun i => (hc i).2, fun i => (hc i).1⟩

theorem ext_continuous (k : Nd n) : Continuous fun u => ext m u k := by
  unfold ext
  split_ifs
  · exact continuous_apply _
  · exact continuous_const

theorem energy_continuous (K : SOB1.Coef) (γ : Nd n → SOB1.Vec n) (ρ : B.L2Q) :
    Continuous fun u => boxEnergy B m K γ ρ (ext m u) := by
  unfold boxEnergy
  refine (continuous_finsetSum _ fun k _ => continuous_const.mul (K.Pf_continuous.comp (Continuous.add ?_ continuous_const))).add
    (continuous_finsetSum _ fun k _ => continuous_const.mul (ext_continuous m k))
  unfold boxDiff
  exact (PiLp.continuous_toLp 2 _).comp (continuous_pi fun i =>
    ((ext_continuous m _).sub (ext_continuous m k)).div_const _)

theorem coer (α r q t : ℝ) (hα : 0 < α) (hr : 0 ≤ r) (ht : 1 + (r + |q|) / α ≤ t) : q ≤ α * t ^ 2 - r * t := by
  have h1 : 1 ≤ t := le_trans (by have : 0 ≤ (r + |q|) / α := by positivity
                                  linarith) ht
  have h2 : r + |q| ≤ α * t := by
    have : (r + |q|) / α ≤ t := by linarith
    rw [div_le_iff₀ hα] at this; linarith
  have h3 := mul_le_mul_of_nonneg_right h2 (by linarith : (0:ℝ) ≤ t)
  have h4 := le_abs_self q
  have h5 := mul_le_mul_of_nonneg_left h1 (abs_nonneg q)
  nlinarith

/-- the lattice has a state of least energy -/
theorem lattice_exists (hm : 0 < m) (K : SOB1.Coef) (γ : Nd n → SOB1.Vec n) (ρ : B.L2Q) :
    ∃ v, Walls m v ∧ ∀ v', Walls m v' → boxEnergy B m K γ ρ v ≤ boxEnergy B m K γ ρ v' := by
  set J := fun u => boxEnergy B m K γ ρ (ext m u) with hJ
  have hα : 0 < K.c / K.a0 ^ 2 / 2 := by have := K.c_pos; have := K.a0_pos; positivity
  have hL := B.L_pos 0
  set V := ∏ i, side B m i with hV
  have hVp : 0 < V := vol_pos B m hm
  set r := ‖ρ‖ * B.L 0 with hr
  have hr0 : 0 ≤ r := by positivity
  set G := ‖st B m γ‖ with hG
  set q := J 0 + 2 * K.c * B.μ.real univ + r * G with hq
  set T0 := 1 + (r + |q|) / (K.c / K.a0 ^ 2 / 2) with hT0
  have hT0' : 0 ≤ T0 := by positivity
  set R := B.L 0 * (T0 + G) / √V with hR
  have hR0 : 0 ≤ R := by positivity
  have hev : ∀ᶠ u in cocompact (Inn n m → ℝ), J 0 ≤ J u := by
    filter_upwards [(tendsto_norm_cocompact_atTop (E := Inn n m → ℝ)).eventually
      (eventually_gt_atTop R)] with u hu
    have hw := ext_walls m u
    set t := ‖st B m (boxDiff B m (ext m u) + γ)‖ with ht
    have hlow := energy_lower B m hm K γ ρ hw
    rw [← ht, ← hG] at hlow
    have hP := poinc B m hm (walls_zero m hw)
    have h4 : ‖st B m (boxDiff B m (ext m u))‖ ≤ t + G := by
      have : st B m (boxDiff B m (ext m u)) = st B m (boxDiff B m (ext m u) + γ) - st B m γ := by
        rw [st_add, add_sub_cancel_right]
      rw [this]; exact norm_sub_le _ _
    have h5 : √V * R < √V * ‖u‖ := mul_lt_mul_of_pos_left hu (Real.sqrt_pos.2 hVp)
    have h6 : √V * ‖u‖ ≤ ‖st B m (ext m u)‖ := by
      have hle : ‖u‖ ≤ ‖st B m (ext m u)‖ / √V := by
        refine (pi_norm_le_iff_of_nonneg (by positivity)).2 fun k => ?_
        rw [le_div_iff₀ (Real.sqrt_pos.2 hVp)]
        refine le_of_sq_le_sq ?_ (norm_nonneg _)
        rw [mul_pow, Real.sq_sqrt hVp.le, st_norm_sq B m hm]
        have hk := (Finset.mem_filter.1 k.2).1
        have := Finset.single_le_sum (f := fun k => V * ‖ext m u k‖ ^ 2) (fun j _ => by positivity) hk
        have e : ext m u k.1 = u k := by unfold ext; rw [dite_eq_left k.2]
        simp only [e] at this
        linarith
      rw [le_div_iff₀ (Real.sqrt_pos.2 hVp)] at hle
      linarith
    have h7 : √V * R = B.L 0 * (T0 + G) := by
      rw [hR]; have := (Real.sqrt_pos.2 hVp).ne'; field_simp
    have h8 : B.L 0 * (T0 + G) < B.L 0 * (t + G) := by
      rw [← h7]; exact h5.trans_le (h6.trans (hP.trans (mul_le_mul_of_nonneg_left h4 hL.le)))
    have h9 : T0 < t := by have := lt_of_mul_lt_mul_left h8 hL.le; linarith
    have h10 := coer _ r q t hα hr0 h9.le
    have h11 : ‖ρ‖ * (B.L 0 * (t + G)) = r * t + r * G := by rw [hr]; ring
    rw [h11] at hlow
    show J 0 ≤ boxEnergy B m K γ ρ (ext m u)
    linarith
  obtain ⟨u, hu⟩ := (energy_continuous B m K γ ρ).exists_forall_le' 0 hev
  refine ⟨ext m u, ext_walls m u, fun v' hv' => ?_⟩
  have := hu (fun k => v' k.1)
  rwa [ext_surj m hv'] at this

end GRD1.PB
