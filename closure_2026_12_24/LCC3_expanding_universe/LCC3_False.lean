import LCC3_Expand
import LCC3_Bit
/-! Altered statements, each proved false. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC3
open LCC1 LCC2

/-- F1. X4 with the lam term forgotten -/
def F1 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (N a y nu kap mu : ℝ → ℝ), IsOpen T → Fine T N a →
  ContinuousOn y T → ContinuousOn nu T → ContinuousOn kap T → ContinuousOn mu T →
  (Steady w (spread M m f) T (uniform k N a y nu kap mu) ↔ Expands { w with lam := 0 } M m f T N a y nu kap mu)
/-- F2. X4 with the cold charge itself counted as weight beside the rest mass -/
def F2 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (N a y nu kap mu : ℝ → ℝ), IsOpen T → Fine T N a →
  ContinuousOn y T → ContinuousOn nu T → ContinuousOn kap T → ContinuousOn mu T →
  (Steady w (spread M m f) T (uniform k N a y nu kap mu) ↔ Expands w (fun j => M j + m j) m f T N a y nu kap mu)
/-- F3. X5's first part also where the universe stands still -/
def F3 : Prop := ∀ (lam A Lam : ℝ) (T : Set ℝ) (N a : ℝ → ℝ), IsOpen T → Fine T N a → (∀ t ∈ T, (1 + 3 * lam / 2) * rate N a t ^ 2 = (8 * Real.pi * (A / a t ^ 3) + Lam) / 3) →
    ∀ t ∈ T, (1 + 3 * lam / 2) * (deriv (rate N a) t / N t) = -(4 * Real.pi * (A / a t ^ 3))
/-- F4. X6 (b) without "that grows" -/
def F4 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ), 0 < 1 + 3 * w.lam / 2 → 0 < w.Lam → 0 < ∑ j, M j →
  ∀ (t0 t1 : ℝ) (a y nu kap mu : ℝ → ℝ), t0 < t1 → Fine (Ioo t0 t1) (fun _ => 1) a →
    ContinuousOn y (Ioo t0 t1) → ContinuousOn nu (Ioo t0 t1) → ContinuousOn kap (Ioo t0 t1) → ContinuousOn mu (Ioo t0 t1) →
    Steady w (spread M m f) (Ioo t0 t1) (uniform k (fun _ => 1) a y nu kap mu) → ∃ b ≤ t0, ∀ t ∈ Ioo t0 t1, a t = size w (∑ j, M j) (t - b)
/-- F5. X7 with X' itself staying the same: own motion would not die away -/
def F5 : Prop := ∀ (M m f t0 t1 : ℝ) (N a y kap : ℝ → ℝ) (X : ℝ → Space), 0 < M → t0 < t1 → Fine (Ioo t0 t1) N a → ContDiffOn ℝ 2 X (Ioo t0 t1) →
  (∀ t ∈ Ioo t0 t1, a t * ‖deriv X t‖ < N t) →
  ((∀ V : ℝ → Space, ContDiff ℝ ∞ V → HasCompactSupport V → tsupport V ⊆ Ioo t0 t1 →
      HasDerivAt (fun s : ℝ => ∫ t in Ioo t0 t1, (bit M m f (even (N t) (a t)) (y t) (kap t) (step (fun t => X t + s • V t) t) - bit M m f (even (N t) (a t)) (y t) (kap t) (step X t))) 0 0) ↔
    ∃ p : Space, ∀ t ∈ Ioo t0 t1, deriv X t = p)

/-- numbers for a test: all one -/
def ones : Law := ⟨⟨1, 1, 1, 1, one_pos, one_pos, one_pos, one_pos⟩, fun _ => 1, fun _ => one_pos, 1, 1⟩
def I1 : Fin 1 → ℝ := fun _ => 1

lemma ones_all : 0 < 1 + 3 * ones.lam / 2 ∧ 0 < ones.Lam ∧ 0 < ∑ j, I1 j := by simp [ones, I1]; norm_num

lemma ones_fine : Fine (Ioi 0) (fun _ => 1) (size ones (∑ j, I1 j)) := size_fine ones_all.1 ones_all.2.1 ones_all.2.2
lemma ones_cont (c : ℝ) : ContinuousOn (fun t => c / size ones (∑ j, I1 j) t ^ 3) (Ioi 0) :=
  continuousOn_const.div (ContinuousOn.pow (fun t ht => (ones_fine.a2 t ht).continuousAt.continuousWithinAt) 3) fun t ht => (pow_pos (ones_fine.a0 t ht) 3).ne'

theorem not_f1 : ¬ F1 := fun h => by
  obtain ⟨h1, h2, h3⟩ := ones_all
  have e := ((h 1 ones I1 I1 I1 (Ioi 0) _ _ _ _ _ _ isOpen_Ioi ones_fine continuousOn_const (ones_cont _) continuousOn_const (ones_cont _)).1 (x6 1 ones I1 I1 I1 h1 h2 h3).1).first 1 (mem_Ioi.2 one_pos)
  have g := size_first h1 h2 h3 (one_pos (α := ℝ))
  have p := pow_pos (size_pos h1 h2 h3 (one_pos (α := ℝ))) 3
  have pi := Real.pi_pos
  have q : 0 < (8 * Real.pi * ones.c.G * ((∑ j, I1 j) / size ones (∑ j, I1 j) 1 ^ 3) + ones.Lam) / 3 := by have := ones.c.hG; positivity
  have l : ones.lam = 1 := rfl
  change (1 + 3 * (0 : ℝ) / 2) * _ = (8 * Real.pi * ones.c.G * ((∑ j, I1 j) / size ones (∑ j, I1 j) 1 ^ 3) + ones.Lam) / 3 at e
  rw [l] at g
  linarith

theorem not_f2 : ¬ F2 := fun h => by
  obtain ⟨h1, h2, h3⟩ := ones_all
  have e := ((h 1 ones I1 I1 I1 (Ioi 0) _ _ _ _ _ _ isOpen_Ioi ones_fine continuousOn_const (ones_cont _) continuousOn_const (ones_cont _)).1 (x6 1 ones I1 I1 I1 h1 h2 h3).1).first 1 (mem_Ioi.2 one_pos)
  have g := size_first h1 h2 h3 (one_pos (α := ℝ))
  have p := pow_pos (size_pos h1 h2 h3 (one_pos (α := ℝ))) 3
  have pi := Real.pi_pos
  have s : ∑ j, (I1 j + I1 j) = 2 * ∑ j, I1 j := by simp [I1]; norm_num
  rw [s] at e
  have q : 0 < 8 * Real.pi * ones.c.G * ((∑ j, I1 j) / size ones (∑ j, I1 j) 1 ^ 3) := by have := ones.c.hG; positivity
  rw [g, mul_div_assoc] at e
  linarith

theorem not_f3 : ¬ F3 := fun h => by
  have pi := Real.pi_pos
  have r : rate (fun _ => 1) (fun _ => 1) = fun _ => 0 := by funext t; simp [rate]
  have := h 0 1 (-(8 * Real.pi)) univ (fun _ => 1) (fun _ => 1) isOpen_univ ⟨fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => one_pos, fun _ _ => one_pos⟩
    (fun t _ => by rw [r]; norm_num) 0 (mem_univ _)
  rw [r] at this; norm_num at this

theorem not_f4 : ¬ F4 := fun h => by
  obtain ⟨h1, h2, h3⟩ := ones_all
  let A := ∑ j, I1 j
  let a : ℝ → ℝ := fun t => size ones A (-t)
  have neg : ∀ t ∈ Ioo (-2 : ℝ) (-1), 0 < -t := fun t ht => by linarith [ht.2]
  have da : ∀ t ∈ Ioo (-2 : ℝ) (-1), HasDerivAt a (-(deriv (size ones A) (-t))) t := fun t ht => by
    have := (size_deriv (A := A) h1 h2 (neg t ht)).differentiableAt.hasDerivAt.comp t (hasDerivAt_neg t)
    rw [mul_neg_one] at this; exact this
  have hF : Fine (Ioo (-2) (-1)) (fun _ => 1) a := ⟨fun _ _ => contDiffAt_const, fun t ht => (ones_fine.a2 (-t) (neg t ht)).comp t contDiffAt_id.neg, fun _ _ => one_pos, fun t ht => size_pos h1 h2 h3 (neg t ht)⟩
  have up : ∀ t : ℝ, 0 < t → 0 < deriv (size ones A) t := fun t ht => by
    rw [(size_deriv h1 h2 ht).deriv]
    have := size_pos h1 h2 h3 ht
    have := tempo_pos h1 h2
    have := sinh_pos h1 h2 ht
    have := Real.cosh_pos (3 / 2 * tempo ones * t)
    positivity
  have fst : ∀ t ∈ Ioo (-2 : ℝ) (-1), (1 + 3 * ones.lam / 2) * rate (fun _ => 1) a t ^ 2 = (8 * Real.pi * ones.c.G * (A / a t ^ 3) + ones.Lam) / 3 := fun t ht => by
    rw [← size_first h1 h2 h3 (neg t ht)]; congr 1
    unfold rate; rw [(da t ht).deriv]; simp only [a]; ring
  have ca : ContinuousOn a (Ioo (-2) (-1)) := fun t ht => (hF.a2 t ht).continuousAt.continuousWithinAt
  have cc : ∀ c : ℝ, ContinuousOn (fun t => c / a t ^ 3) (Ioo (-2) (-1)) := fun c => continuousOn_const.div (ca.pow 3) fun t ht => (pow_pos (hF.a0 t ht) 3).ne'
  have S := (x4 1 ones I1 I1 I1 (Ioo (-2) (-1)) (fun _ => 1) a (fun _ => 0) (fun t => (∑ j, I1 j * I1 j) / a t ^ 3) (fun _ => 0) (fun t => (∑ j, I1 j) / a t ^ 3)
    isOpen_Ioo hF continuousOn_const (cc _) continuousOn_const (cc _)).2 ⟨fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fst, fun t ht => by
      have e : ∀ t ∈ Ioo (-2 : ℝ) (-1), (1 + 3 * ones.lam / 2) * rate (fun _ => 1) a t ^ 2 = (8 * Real.pi * (ones.c.G * A / a t ^ 3) + ones.Lam) / 3 := fun t ht => by rw [fst t ht]; ring
      rw [second_of isOpen_Ioo hF e ht (by rw [(da t ht).deriv]; exact neg_ne_zero.2 (up _ (neg t ht)).ne')]; ring⟩
  obtain ⟨b, hb, e⟩ := h 1 ones I1 I1 I1 h1 h2 h3 (-2) (-1) a _ _ _ _ (by norm_num) hF continuousOn_const (cc _) continuousOn_const (cc _) S
  have ht : (-3 / 2 : ℝ) ∈ Ioo (-2 : ℝ) (-1) := by constructor <;> norm_num
  have d1 := da _ ht
  have p : 0 < -3 / 2 - b := by linarith
  have d2 : HasDerivAt (fun t => size ones A (t - b)) (deriv (size ones A) (-3 / 2 - b)) (-3 / 2) := by
    have := (size_deriv (A := A) h1 h2 p).differentiableAt.hasDerivAt.comp (-3 / 2) ((hasDerivAt_id (-3 / 2 : ℝ)).sub_const b)
    rw [mul_one] at this; exact this
  have := d1.unique (d2.congr_of_eventuallyEq (by filter_upwards [isOpen_Ioo.mem_nhds ht] with s hs using e s hs))
  linarith [up _ (neg _ ht), up _ p]

theorem not_f5 : ¬ F5 := fun h => by
  let v : Space := EuclideanSpace.single 0 (1 / 4)
  have nv : ‖v‖ = 1 / 4 := by simp [v]
  let X : ℝ → Space := fun t => t • v
  have dX : ∀ t, deriv X t = v := fun t => by have := (hasDerivAt_id t).smul_const v; simpa using this.deriv
  let a : ℝ → ℝ := fun t => 1 + t
  have hF : Fine (Ioo 0 1) (fun _ => 1) a := ⟨fun _ _ => contDiffAt_const, fun _ _ => (contDiff_const.add contDiff_id).contDiffAt, fun _ _ => one_pos, fun t ht => by simp only [a]; linarith [ht.1]⟩
  have cX : ContDiffOn ℝ 2 X (Ioo 0 1) := (contDiff_id.smul contDiff_const).contDiffOn
  have sl : ∀ t ∈ Ioo (0 : ℝ) 1, a t * ‖deriv X t‖ < 1 := fun t ht => by rw [dX, nv]; simp only [a]; linarith [ht.2]
  have st := (h 1 0 0 0 1 (fun _ => 1) a (fun _ => 0) (fun _ => 0) X one_pos one_pos hF cX sl).2 ⟨v, fun t _ => dX t⟩
  obtain ⟨p, hp⟩ := (x7 1 0 0 0 1 (fun _ => 1) a (fun _ => 0) (fun _ => 0) X one_pos one_pos hF cX sl).1 st
  have e := (hp (1 / 4) (by constructor <;> norm_num)).trans (hp (1 / 2) (by constructor <;> norm_num)).symm
  simp only [dX, nv, a] at e
  have e' := congrArg (fun u : Space => u 0) e
  simp [v] at e'
  have r1 : 0 < √(1 - (1 + (1 / 2 : ℝ)) ^ 2 * (1 / 4) ^ 2) := Real.sqrt_pos.2 (by norm_num)
  have r2 : √(1 - (1 + (1 / 2 : ℝ)) ^ 2 * (1 / 4) ^ 2) ≤ √(1 - (1 + (1 / 4 : ℝ)) ^ 2 * (1 / 4) ^ 2) := Real.sqrt_le_sqrt (by norm_num)
  have lt : (1 + (1 / 4 : ℝ)) ^ 2 / √(1 - (1 + (1 / 4 : ℝ)) ^ 2 * (1 / 4) ^ 2) < (1 + (1 / 2 : ℝ)) ^ 2 / √(1 - (1 + (1 / 2 : ℝ)) ^ 2 * (1 / 4) ^ 2) :=
    div_lt_div₀ (by norm_num) r2 (by norm_num) r1
  norm_num at e' lt
  linarith

end LCC3
