import GRD1_A2
import Mathlib.Algebra.Order.Chebyshev

/-! GRD1, part A, file 3. Lattice side: coercivity uniform in n (`field_bound`), the reached pairs (`recovery`), and the lower bound for the energies along any filter (`lower_lim`). -/
noncomputable section
open Set Filter Topology
namespace GRD1.PA
variable {H₁ H₂ : Type*} [NormedAddCommGroup H₁] [InnerProductSpace ℝ H₁] [NormedAddCommGroup H₂] [InnerProductSpace ℝ H₂]
  {F : H₂ → ℝ} {D : H₂ → H₂} {gap : H₂ → ℝ} {σ S : Type*} [Fintype σ] {α : σ → ℝ} {ρ : H₁}
  {P : ℕ → S → H₁} {T : ℕ → σ → S → H₂} {En : ℕ → S → ℝ} {ε : ℕ → ℝ}

/-- the energies are those of F up to the fraction ε -/
def Close (F : H₂ → ℝ) (α : σ → ℝ) (ρ : H₁) (P : ℕ → S → H₁) (T : ℕ → σ → S → H₂) (En : ℕ → S → ℝ) (ε : ℕ → ℝ) : Prop :=
  ∀ n v, |En n v - ((∑ s, α s * F (T n s v)) + inner ℝ ρ (P n v))| ≤ ε n * (1 + ‖P n v‖ ^ 2 + ∑ s, ‖T n s v‖ ^ 2)

theorem field_bound [Nonempty σ] (hN : Nice F D gap) (hα : ∀ s, 0 < α s) (hα1 : ∑ s, α s = 1) (hε : Tendsto ε atTop (𝓝 0))
    (hE : Close F α ρ P T En ε) {B : ℝ} (hB : 0 ≤ B) (R : ℝ) :
    ∃ M, ∀ᶠ n in atTop, ∀ v, ‖P n v‖ ≤ B * (1 + ∑ s, ‖T n s v‖) → En n v ≤ R → ∀ s, ‖T n s v‖ ≤ M := by
  obtain ⟨c₁, hc₁, c₂, hc₂, hc⟩ := hN.coer
  obtain ⟨s₀, hs₀⟩ := Finite.exists_min α
  set N : ℝ := (Fintype.card σ : ℝ)
  have hNpos : 0 < N := by simp only [N]; exact_mod_cast Fintype.card_pos
  set m := c₁ * α s₀ / 2 with hm
  have hmpos : 0 < m := by have := hα s₀; positivity
  set β := ‖ρ‖ * B with hβ
  have hβ0 : 0 ≤ β := by positivity
  set Q := R + c₂ + 1 + β + β ^ 2 * N / (2 * m) with hQ
  refine ⟨1 + 2 * Q / m, ?_⟩
  have e1 : Tendsto (fun n => ε n * (2 * B ^ 2 * N + 1)) atTop (𝓝 0) := by simpa using hε.mul_const (2 * B ^ 2 * N + 1)
  have e2 : Tendsto (fun n => ε n * (1 + 2 * B ^ 2)) atTop (𝓝 0) := by simpa using hε.mul_const (1 + 2 * B ^ 2)
  filter_upwards [e1.eventually (gt_mem_nhds hmpos), e2.eventually (gt_mem_nhds one_pos)] with n h1 h2 v hP hR s
  set τ := ∑ s, ‖T n s v‖ with hτ
  set q := ∑ s, ‖T n s v‖ ^ 2 with hq
  have hτ0 : 0 ≤ τ := Finset.sum_nonneg fun _ _ => norm_nonneg _
  have hq0 : 0 ≤ q := Finset.sum_nonneg fun _ _ => sq_nonneg _
  have hτq : τ ^ 2 ≤ N * q := by
    have := _root_.sq_sum_le_card_mul_sum_sq (s := (Finset.univ : Finset σ)) (f := fun s => ‖T n s v‖)
    simpa [N, τ, q] using this
  have hE' := (abs_le.1 (hE n v)).1
  have hε0 : 0 ≤ ε n := by
    have h3 := (abs_nonneg _).trans (hE n v)
    exact nonneg_of_mul_nonneg_left h3 (by positivity)
  have h3 : 2 * m * q - c₂ ≤ ∑ s, α s * F (T n s v) := by
    have : ∀ s ∈ Finset.univ, 2 * m * ‖T n s v‖ ^ 2 - α s * c₂ ≤ α s * F (T n s v) := fun s _ => by
      have h4 := mul_le_mul_of_nonneg_left (hc (T n s v)) (hα s).le
      have h5 := mul_le_mul_of_nonneg_right (hs₀ s) (show 0 ≤ c₁ * ‖T n s v‖ ^ 2 by positivity)
      rw [hm]; linarith
    have := Finset.sum_le_sum this
    rwa [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.sum_mul, hα1, one_mul] at this
  have h4 : -(β * (1 + τ)) ≤ inner ℝ ρ (P n v) := by
    have h5 := neg_le_of_abs_le (abs_real_inner_le_norm ρ (P n v))
    have h6 := mul_le_mul_of_nonneg_left hP (norm_nonneg ρ)
    rw [hβ]; linarith
  have h5 : ‖P n v‖ ^ 2 ≤ 2 * B ^ 2 + 2 * B ^ 2 * N * q := by
    have h6 := pow_le_pow_left₀ (norm_nonneg _) hP 2
    have h7 : (B * (1 + τ)) ^ 2 ≤ B ^ 2 * (2 + 2 * τ ^ 2) := by
      rw [mul_pow]; exact mul_le_mul_of_nonneg_left (by nlinarith [sq_nonneg (1 - τ)]) (sq_nonneg B)
    have h8 := mul_le_mul_of_nonneg_left hτq (show 0 ≤ 2 * B ^ 2 by positivity)
    linarith
  have h6 : ε n * (1 + ‖P n v‖ ^ 2 + q) ≤ 1 + m * q := by
    have h7 : ε n * (1 + ‖P n v‖ ^ 2 + q) ≤ ε n * (1 + 2 * B ^ 2 + (2 * B ^ 2 * N + 1) * q) :=
      mul_le_mul_of_nonneg_left (by linarith) hε0
    have h8 := mul_le_mul_of_nonneg_right h1.le hq0
    linarith
  have h7 : β * τ ≤ m / 2 * q + β ^ 2 * N / (2 * m) := by
    have h8 : β * τ ≤ m / (2 * N) * τ ^ 2 + β ^ 2 * N / (2 * m) := by
      have : m / (2 * N) * τ ^ 2 + β ^ 2 * N / (2 * m) - β * τ = m / (2 * N) * (τ - β * N / m) ^ 2 := by
        field_simp; ring
      have h9 : 0 ≤ m / (2 * N) * (τ - β * N / m) ^ 2 := by positivity
      linarith
    have h9 : m / (2 * N) * τ ^ 2 ≤ m / 2 * q := by
      calc m / (2 * N) * τ ^ 2 ≤ m / (2 * N) * (N * q) := mul_le_mul_of_nonneg_left hτq (by positivity)
        _ = m / 2 * q := by field_simp
    linarith
  have h8 : m / 2 * q ≤ Q := by rw [hQ]; linarith
  have h9 : ‖T n s v‖ ^ 2 ≤ q := Finset.single_le_sum (f := fun s => ‖T n s v‖ ^ 2) (fun _ _ => sq_nonneg _) (Finset.mem_univ s)
  have h10 : q ≤ 2 * Q / m := by rw [le_div_iff₀ hmpos]; linarith
  nlinarith [sq_nonneg (‖T n s v‖ - 1), norm_nonneg (T n s v)]

/-- the error term goes to 0 along bounded states -/
theorem err_lim {l : Filter ℕ} (hl : l ≤ atTop) (hε : Tendsto ε atTop (𝓝 0)) {v : ℕ → S} {M M' : ℝ}
    (hT : ∀ᶠ n in l, ∀ s, ‖T n s (v n)‖ ≤ M) (hP : ∀ᶠ n in l, ‖P n (v n)‖ ≤ M') :
    Tendsto (fun n => ε n * (1 + ‖P n (v n)‖ ^ 2 + ∑ s, ‖T n s (v n)‖ ^ 2)) l (𝓝 0) := by
  have h1 : Tendsto (fun n => |ε n| * (1 + M' ^ 2 + ∑ _s : σ, M ^ 2)) l (𝓝 0) := by
    have h0 := ((hε.mono_left hl).abs).mul_const (1 + M' ^ 2 + ∑ _s : σ, M ^ 2)
    rwa [abs_zero, zero_mul] at h0
  refine squeeze_zero_norm' ?_ h1
  filter_upwards [hT, hP] with n h2 h3
  have h4 : 0 ≤ 1 + ‖P n (v n)‖ ^ 2 + ∑ s, ‖T n s (v n)‖ ^ 2 := by positivity
  rw [norm_mul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg h4]
  refine mul_le_mul_of_nonneg_left ?_ (abs_nonneg _)
  have h5 := pow_le_pow_left₀ (norm_nonneg _) h3 2
  have h6 : ∑ s, ‖T n s (v n)‖ ^ 2 ≤ ∑ _s : σ, M ^ 2 := Finset.sum_le_sum fun s _ => pow_le_pow_left₀ (norm_nonneg _) (h2 s) 2
  linarith

/-- the energies lie above a sequence that converges, plus the gaps -/
theorem lower_lim (hN : Nice F D gap) (hα : ∀ s, 0 < α s) (hα1 : ∑ s, α s = 1) (hε : Tendsto ε atTop (𝓝 0))
    (hE : Close F α ρ P T En ε) {l : Filter ℕ} (hl : l ≤ atTop) {v : ℕ → S} {M M' : ℝ}
    (hT : ∀ᶠ n in l, ∀ s, ‖T n s (v n)‖ ≤ M) (hP : ∀ᶠ n in l, ‖P n (v n)‖ ≤ M') {w : H₁} {G' : H₂} (G : H₂)
    (hw : Tendsto (fun n => inner ℝ ρ (P n (v n))) l (𝓝 (inner ℝ ρ w)))
    (hG : ∀ s, Tendsto (fun n => inner ℝ (D G) (T n s (v n))) l (𝓝 (inner ℝ (D G) G'))) :
    ∃ L : ℕ → ℝ, Tendsto L l (𝓝 (F G + inner ℝ (D G) (G' - G) + inner ℝ ρ w)) ∧
      ∀ n, L n + ∑ s, α s * gap (T n s (v n) - G) ≤ En n (v n) := by
  refine ⟨fun n => (∑ s, α s * (F G + (inner ℝ (D G) (T n s (v n)) - inner ℝ (D G) G))) + inner ℝ ρ (P n (v n))
    - ε n * (1 + ‖P n (v n)‖ ^ 2 + ∑ s, ‖T n s (v n)‖ ^ 2), ?_, fun n => ?_⟩
  · have h1 : Tendsto (fun n => ∑ s, α s * (F G + (inner ℝ (D G) (T n s (v n)) - inner ℝ (D G) G))) l
        (𝓝 (∑ s, α s * (F G + (inner ℝ (D G) G' - inner ℝ (D G) G)))) :=
      tendsto_finsetSum _ fun s _ => (((hG s).sub_const _).const_add _).const_mul _
    rw [← Finset.sum_mul, hα1, one_mul, ← inner_sub_right] at h1
    simpa using (h1.add hw).sub (err_lim hl hε hT hP)
  · have h1 := (abs_le.1 (hE n (v n))).1
    have h2 : ∑ s, (α s * (F G + (inner ℝ (D G) (T n s (v n)) - inner ℝ (D G) G)) + α s * gap (T n s (v n) - G)) ≤
        ∑ s, α s * F (T n s (v n)) := Finset.sum_le_sum fun s _ => by
      have h3 := mul_le_mul_of_nonneg_left (hN.lower G (T n s (v n))) (hα s).le
      rw [inner_sub_right] at h3
      linarith
    rw [Finset.sum_add_distrib] at h2
    show _ - _ + _ ≤ _
    linarith

/-- strongly convergent states: the energies converge -/
theorem energy_lim (hN : Nice F D gap) (hα1 : ∑ s, α s = 1) (hε : Tendsto ε atTop (𝓝 0))
    (hE : Close F α ρ P T En ε) {v : ℕ → S} {w : H₁} {G : H₂}
    (hP : Tendsto (fun n => P n (v n)) atTop (𝓝 w)) (hT : ∀ s, Tendsto (fun n => T n s (v n)) atTop (𝓝 G)) :
    Tendsto (fun n => En n (v n)) atTop (𝓝 (F G + inner ℝ ρ w)) := by
  have h1 : Tendsto (fun n => (∑ s, α s * F (T n s (v n))) + inner ℝ ρ (P n (v n))) atTop (𝓝 (F G + inner ℝ ρ w)) := by
    have h2 : Tendsto (fun n => ∑ s, α s * F (T n s (v n))) atTop (𝓝 (∑ s, α s * F G)) :=
      tendsto_finsetSum _ fun s _ => ((hN.continuous.tendsto G).comp (hT s)).const_mul _
    rw [← Finset.sum_mul, hα1, one_mul] at h2
    exact h2.add (tendsto_const_nhds.inner hP)
  have h3 : Tendsto (fun n => ε n * (1 + ‖P n (v n)‖ ^ 2 + ∑ s, ‖T n s (v n)‖ ^ 2)) atTop (𝓝 0) := by
    have h4 : Tendsto (fun n => 1 + ‖P n (v n)‖ ^ 2 + ∑ s, ‖T n s (v n)‖ ^ 2) atTop (𝓝 (1 + ‖w‖ ^ 2 + ∑ _s : σ, ‖G‖ ^ 2)) :=
      ((hP.norm.pow 2).const_add 1).add (tendsto_finsetSum _ fun s _ => (hT s).norm.pow 2)
    simpa using hε.mul h4
  have h5 : Tendsto (fun n => En n (v n) - ((∑ s, α s * F (T n s (v n))) + inner ℝ ρ (P n (v n)))) atTop (𝓝 0) :=
    squeeze_zero_norm (fun n => hE n (v n)) h3
  simpa using h5.add h1

omit [InnerProductSpace ℝ H₁] [InnerProductSpace ℝ H₂] in
/-- best approximation: a pair that is reached within every δ is reached in the limit -/
theorem recovery {w : H₁} {G : H₂}
    (h : ∀ δ > 0, ∃ r : ℕ → S, ∀ᶠ n in atTop, ‖P n (r n) - w‖ ≤ δ ∧ ∀ s, ‖T n s (r n) - G‖ ≤ δ) :
    ∃ r : ℕ → S, Tendsto (fun n => P n (r n)) atTop (𝓝 w) ∧ ∀ s, Tendsto (fun n => T n s (r n)) atTop (𝓝 G) := by
  set dist' : ℕ → S → ℝ := fun n v => ‖P n v - w‖ + ∑ s, ‖T n s v - G‖
  have hd0 : ∀ n v, 0 ≤ dist' n v := fun n v => by positivity
  have hne : Nonempty S := by obtain ⟨r, -⟩ := h 1 one_pos; exact ⟨r 0⟩
  have hbdd : ∀ n, BddBelow (range (dist' n)) := fun n => ⟨0, by rintro _ ⟨v, rfl⟩; exact hd0 n v⟩
  have hex : ∀ n : ℕ, ∃ v, dist' n v < (⨅ v, dist' n v) + 1 / ((n : ℝ) + 1) := fun n =>
    exists_lt_of_ciInf_lt (lt_add_of_pos_right _ (by positivity))
  choose r hr using hex
  have hlim : Tendsto (fun n => dist' n (r n)) atTop (𝓝 0) := by
    refine tendsto_order.2 ⟨fun a ha => Eventually.of_forall fun n => ha.trans_le (hd0 n _), fun a ha => ?_⟩
    set N : ℝ := (Fintype.card σ : ℝ)
    have hN0 : 0 ≤ N := Nat.cast_nonneg _
    obtain ⟨r', hr'⟩ := h (a / 2 / (1 + N)) (by positivity)
    filter_upwards [hr', tendsto_one_div_add_atTop_nhds_zero_nat.eventually (gt_mem_nhds (half_pos ha))] with n h1 h2
    have h3 : dist' n (r' n) ≤ a / 2 := by
      have h4 : ∑ s, ‖T n s (r' n) - G‖ ≤ ∑ _s : σ, a / 2 / (1 + N) := Finset.sum_le_sum fun s _ => h1.2 s
      rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul] at h4
      have h5 : a / 2 / (1 + N) + N * (a / 2 / (1 + N)) = a / 2 := by field_simp
      show _ + _ ≤ _
      linarith [h1.1]
    have h6 := ciInf_le (hbdd n) (r' n)
    linarith [hr n]
  refine ⟨r, ?_, fun s => ?_⟩
  · refine tendsto_iff_norm_sub_tendsto_zero.2 (squeeze_zero (fun _ => norm_nonneg _) (fun n => ?_) hlim)
    exact le_add_of_nonneg_right (Finset.sum_nonneg fun _ _ => norm_nonneg _)
  · refine tendsto_iff_norm_sub_tendsto_zero.2 (squeeze_zero (fun _ => norm_nonneg _) (fun n => ?_) hlim)
    have := Finset.single_le_sum (f := fun s => ‖T n s (r n) - G‖) (fun _ _ => norm_nonneg _) (Finset.mem_univ s)
    exact this.trans (le_add_of_nonneg_left (norm_nonneg _))

end GRD1.PA
