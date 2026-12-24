import LCC4_R3
import LCC4_Growth
import LCC3_False
/-! Altered statements, each proved false. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2
open LCC3 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5

/-- F1. R2 with Poisson's G weakened by 1 + 3 lam/2, as the expansion's is -/
def F1 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k) (q : Space) (al be ga : ℝ → ℝ) (h : Fin k → ℝ → ℝ),
  IsOpen T → (∀ t ∈ T, ContDiffAt ℝ ∞ a t) → (∀ t ∈ T, 0 < a t) → Continuous w.thr → 0 < k → (∀ j, 0 < M j) → Expands w M m f T (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu → Smooth T G → q ≠ 0 →
  Wave T q al be ga h G → Rides w (spread M m f) T (uniform k (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu) a G →
  (∀ t ∈ T, al t + deriv be t = -(ga t + hub a t * be t)) ∧
  (∀ t ∈ T, -(‖q‖ ^ 2 * (al t + deriv be t)) = 4 * Real.pi * (w.c.G / (1 + 3 * w.lam / 2)) * ((∑ j, M j) / a t ^ 3) * a t ^ 2 * pull w.c.G (∑ j, M j) q a (mean M h) t) ∧
  (∀ j, ∀ t ∈ T, deriv (deriv (h j)) t + 2 * hub a t * deriv (h j) t = 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * pull w.c.G (∑ j, M j) q a (mean M h) t) ∧
  Grows w.c.G (∑ j, M j) q T a (mean M h)
/-- F2. R2 with the height itself as what pulls -/
def F2 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k) (q : Space) (al be ga : ℝ → ℝ) (h : Fin k → ℝ → ℝ),
  IsOpen T → (∀ t ∈ T, ContDiffAt ℝ ∞ a t) → (∀ t ∈ T, 0 < a t) → Continuous w.thr → 0 < k → (∀ j, 0 < M j) → Expands w M m f T (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu → Smooth T G → q ≠ 0 →
  Wave T q al be ga h G → Rides w (spread M m f) T (uniform k (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu) a G →
  (∀ t ∈ T, al t + deriv be t = -(ga t + hub a t * be t)) ∧
  (∀ t ∈ T, -(‖q‖ ^ 2 * (al t + deriv be t)) = 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * a t ^ 2 * mean M h t) ∧
  (∀ j, ∀ t ∈ T, deriv (deriv (h j)) t + 2 * hub a t * deriv (h j) t = 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * mean M h t) ∧
  ∀ t ∈ T, deriv (deriv (mean M h)) t + 2 * hub a t * deriv (mean M h) t = 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * mean M h t
/-- F3. R2 with the cold charge itself counted as weight beside the rest mass -/
def F3 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k) (q : Space) (al be ga : ℝ → ℝ) (h : Fin k → ℝ → ℝ),
  IsOpen T → (∀ t ∈ T, ContDiffAt ℝ ∞ a t) → (∀ t ∈ T, 0 < a t) → Continuous w.thr → 0 < k → (∀ j, 0 < M j) → Expands w M m f T (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu → Smooth T G → q ≠ 0 →
  Wave T q al be ga h G → Rides w (spread M m f) T (uniform k (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu) a G →
  (∀ t ∈ T, al t + deriv be t = -(ga t + hub a t * be t)) ∧
  (∀ t ∈ T, -(‖q‖ ^ 2 * (al t + deriv be t)) = 4 * Real.pi * w.c.G * ((∑ j, (M j + m j)) / a t ^ 3) * a t ^ 2 * pull w.c.G (∑ j, (M j + m j)) q a (mean (fun j => M j + m j) h) t) ∧
  (∀ j, ∀ t ∈ T, deriv (deriv (h j)) t + 2 * hub a t * deriv (h j) t = 4 * Real.pi * w.c.G * ((∑ j, (M j + m j)) / a t ^ 3) * pull w.c.G (∑ j, (M j + m j)) q a (mean (fun j => M j + m j) h) t) ∧
  Grows w.c.G (∑ j, (M j + m j)) q T a (mean (fun j => M j + m j) h)
/-- F4. R4 for the height itself: RFM3's equation taken as exact for a wave of any length -/
def F4 : Prop := ∀ (w : Law) (k : ℕ) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu h : ℝ → ℝ) (q : Space), w.lam = 0 → IsOpen T → (∀ t ∈ T, ContDiffAt ℝ ∞ a t) → (∀ t ∈ T, 0 < a t) →
  Expands w M m f T (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu → 0 < ∑ j, M j → q ≠ 0 → (∀ t ∈ T, ContDiffAt ℝ ∞ h t) → Grows w.c.G (∑ j, M j) q T a h →
  ∀ t ∈ T, deriv (deriv h) t + 2 * hub a t * deriv h t = 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * h t
/-- F5. R5 with "at most as much": lam would slow the growth -/
def F5 : Prop := ∀ (w : Law) (A : ℝ) (q : Space) (T T' : Set ℝ) (a a' h h' : ℝ → ℝ) (t0 t0' : ℝ), 0 ≤ w.lam → 0 < w.Lam → 0 < A → q ≠ 0 → Pair w A q T T' a a' h h' t0 t0' →
  ∀ t ∈ T, ∀ t' ∈ T', t0 ≤ t → a t = a' t' → h' t' / h' t0' ≤ h t / h t0 ∧ h' t' / h' t0' ≤ h t / h t0 * (a t / a t0) ^ (9 * w.lam / 10)

/-! ### a universe and a wave to test with -/
section
variable {w : Law} (hk : 0 < 1 + 3 * w.lam / 2) (hL : 0 < w.Lam)

noncomputable def q1 : Space := EuclideanSpace.single 0 1
lemma q1_norm : ‖q1‖ = 1 := by simp [q1]
lemma q1_ne : q1 ≠ 0 := norm_ne_zero_iff.1 (by rw [q1_norm]; exact one_ne_zero)
lemma I1_sum : ∑ j, I1 j = 1 := by simp [I1]
lemma I1_two : ∑ j, (I1 j + I1 j) = 2 := by simp [I1]; norm_num
lemma mean1 (h : Fin 1 → ℝ → ℝ) : mean I1 h = h 0 := by funext t; simp [mean, I1]
lemma mean2 (h : Fin 1 → ℝ → ℝ) : mean (fun j => I1 j + I1 j) h = h 0 := by funext t; simp [mean, I1]

include hk hL
lemma size_cn {A : ℝ} : Cn (Ioi 0) (size w A) := fun t ht => by
  have s := sinh_pos hk hL ht
  have l : ContDiffAt ℝ ∞ (fun t : ℝ => Real.sinh (3 / 2 * tempo w * t)) t := (contDiffAt_const.mul contDiffAt_id).sinh
  exact contDiffAt_const.mul (l.rpow_const_of_ne s.ne')
lemma size_up {A : ℝ} (hA : 0 < A) {t : ℝ} (ht : 0 < t) : 0 < deriv (size w A) t := by
  have s := sinh_pos hk hL ht
  have d := size_deriv (A := A) hk hL ht
  rw [d.deriv]
  exact mul_pos (size_pos hk hL hA ht) (mul_pos (tempo_pos hk hL) (div_pos (Real.cosh_pos _) s))
lemma size_ex : Expands w I1 I1 I1 (Ioi 0) (fun _ => 1) (size w (∑ j, I1 j)) (fun _ => 0) (fun t => (∑ j, I1 j * I1 j) / size w (∑ j, I1 j) t ^ 3) (fun _ => 0) (fun t => (∑ j, I1 j) / size w (∑ j, I1 j) t ^ 3) := by
  have hA : 0 < ∑ j, I1 j := by rw [I1_sum]; exact one_pos
  have F := size_fine hk hL hA
  have c : ∀ c : ℝ, ContinuousOn (fun t => c / size w (∑ j, I1 j) t ^ 3) (Ioi 0) := fun c => continuousOn_const.div (ContinuousOn.pow (fun t ht => (F.a2 t ht).continuousAt.continuousWithinAt) 3) fun t ht => (pow_pos (F.a0 t ht) 3).ne'
  exact (x4 1 w I1 I1 I1 (Ioi 0) _ _ _ _ _ _ isOpen_Ioi F continuousOn_const (c _) continuousOn_const (c _)).1 (x6 1 w I1 I1 I1 hk hL hA).1
end

/-- a wave of height 1 that starts at rest -/
lemma play : ∃ (T : Set ℝ) (G : Ripple 1) (al be ga : ℝ → ℝ) (h : Fin 1 → ℝ → ℝ), IsOpen T ∧ T ⊆ Ioi 0 ∧ (1 : ℝ) ∈ T ∧ Smooth T G ∧ Wave T q1 al be ga h G ∧
    Rides ones (spread I1 I1 I1) T (uniform 1 (fun _ => 1) (size ones (∑ j, I1 j)) (fun _ => 0) (fun t => (∑ j, I1 j * I1 j) / size ones (∑ j, I1 j) t ^ 3) (fun _ => 0) (fun t => (∑ j, I1 j) / size ones (∑ j, I1 j) t ^ 3)) (size ones (∑ j, I1 j)) G ∧
    h 0 1 = 1 ∧ deriv (h 0) 1 = 0 := by
  obtain ⟨hk, hL, hA⟩ := ones_all
  obtain ⟨r, r0, sub, G, al, be, ga, h, S, W, R, st⟩ := r3 1 ones I1 I1 I1 (Ioi 0) _ _ _ q1 (fun _ => 1) (fun _ => 0) 1 isOpen_Ioi (size_cn hk hL) (fun t ht => size_pos hk hL hA ht) continuous_const one_pos (fun _ => one_pos) (size_ex hk hL) q1_ne (mem_Ioi.2 one_pos)
  exact ⟨_, G, al, be, ga, h, isOpen_Ioo, sub, ⟨by linarith, by linarith⟩, S, W, R, (st 0).1, (st 0).2⟩

/-- what pulls at the start: less than the height -/
lemma pull1 {g A : ℝ} {a h : ℝ → ℝ} (h1 : h 1 = 1) (h2 : deriv h 1 = 0) : pull g A q1 a h 1 = 1 / (1 + wide g A q1 a 1) := by unfold pull; rw [h1, h2]; simp

theorem not_f1 : ¬ F1 := fun hF => by
  obtain ⟨hk, hL, hA⟩ := ones_all
  obtain ⟨T, G, al, be, ga, h, hO, sub, m1, S, W, R, h1, h2⟩ := play
  have E := ex_mono sub (size_ex hk hL)
  have p := size_pos hk hL hA (one_pos (α := ℝ))
  have x := (r2 1 ones I1 I1 I1 T _ _ _ G q1 al be ga h hO (fun t ht => size_cn hk hL t (sub ht)) (fun t ht => size_pos hk hL hA (sub ht)) continuous_const one_pos (fun _ => one_pos) E S q1_ne W R).2.1 1 m1
  have y := (hF 1 ones I1 I1 I1 T _ _ _ G q1 al be ga h hO (fun t ht => size_cn hk hL t (sub ht)) (fun t ht => size_pos hk hL hA (sub ht)) continuous_const one_pos (fun _ => one_pos) E S q1_ne W R).2.1 1 m1
  rw [x, mean1, pull1 h1 h2] at y
  have g : ones.c.G = 1 := rfl
  have l : ones.lam = 1 := rfl
  have w0 : 0 < 1 + wide ones.c.G (∑ j, I1 j) q1 (size ones (∑ j, I1 j)) 1 := by unfold wide; have := Real.pi_pos; have := ones.c.hG; positivity
  rw [g, l] at y
  rw [g] at w0
  have pi := Real.pi_pos
  have : 0 < 4 * Real.pi * ((∑ j, I1 j) / size ones (∑ j, I1 j) 1 ^ 3) * size ones (∑ j, I1 j) 1 ^ 2 * (1 / (1 + wide 1 (∑ j, I1 j) q1 (size ones (∑ j, I1 j)) 1)) := by positivity
  nlinarith

theorem not_f2 : ¬ F2 := fun hF => by
  obtain ⟨hk, hL, hA⟩ := ones_all
  obtain ⟨T, G, al, be, ga, h, hO, sub, m1, S, W, R, h1, h2⟩ := play
  have E := ex_mono sub (size_ex hk hL)
  have p := size_pos hk hL hA (one_pos (α := ℝ))
  have x := (r2 1 ones I1 I1 I1 T _ _ _ G q1 al be ga h hO (fun t ht => size_cn hk hL t (sub ht)) (fun t ht => size_pos hk hL hA (sub ht)) continuous_const one_pos (fun _ => one_pos) E S q1_ne W R).2.1 1 m1
  have y := (hF 1 ones I1 I1 I1 T _ _ _ G q1 al be ga h hO (fun t ht => size_cn hk hL t (sub ht)) (fun t ht => size_pos hk hL hA (sub ht)) continuous_const one_pos (fun _ => one_pos) E S q1_ne W R).2.1 1 m1
  rw [x, mean1, pull1 h1 h2, h1] at y
  have pi := Real.pi_pos
  have g := ones.c.hG
  have w0 : 0 < wide ones.c.G (∑ j, I1 j) q1 (size ones (∑ j, I1 j)) 1 := by unfold wide; rw [q1_norm]; positivity
  have c : 0 < 4 * Real.pi * ones.c.G * ((∑ j, I1 j) / size ones (∑ j, I1 j) 1 ^ 3) * size ones (∑ j, I1 j) 1 ^ 2 := by positivity
  have z := mul_left_cancel₀ c.ne' y
  rw [div_eq_iff (by positivity)] at z
  linarith

theorem not_f3 : ¬ F3 := fun hF => by
  obtain ⟨hk, hL, hA⟩ := ones_all
  obtain ⟨T, G, al, be, ga, h, hO, sub, m1, S, W, R, h1, h2⟩ := play
  have E := ex_mono sub (size_ex hk hL)
  have p := size_pos hk hL hA (one_pos (α := ℝ))
  have x := (r2 1 ones I1 I1 I1 T _ _ _ G q1 al be ga h hO (fun t ht => size_cn hk hL t (sub ht)) (fun t ht => size_pos hk hL hA (sub ht)) continuous_const one_pos (fun _ => one_pos) E S q1_ne W R).2.1 1 m1
  have y := (hF 1 ones I1 I1 I1 T _ _ _ G q1 al be ga h hO (fun t ht => size_cn hk hL t (sub ht)) (fun t ht => size_pos hk hL hA (sub ht)) continuous_const one_pos (fun _ => one_pos) E S q1_ne W R).2.1 1 m1
  rw [x, mean1, mean2, pull1 h1 h2, pull1 h1 h2, I1_two, I1_sum] at y
  rw [I1_sum] at p
  have pi := Real.pi_pos
  have g := ones.c.hG
  unfold wide at y
  rw [q1_norm] at y
  generalize size ones 1 1 = s at *
  generalize ones.c.G = g' at *
  field_simp at y
  nlinarith

theorem not_f4 : ¬ F4 := fun hF => by
  let w0 : Law := { ones with lam := 0 }
  have hk : 0 < 1 + 3 * w0.lam / 2 := by show (0 : ℝ) < 1 + 3 * 0 / 2; norm_num
  have hL : 0 < w0.Lam := one_pos
  have hA : 0 < ∑ j, I1 j := by rw [I1_sum]; exact one_pos
  obtain ⟨r, r0, sub, h, ch, st, gr⟩ := heights (M := I1) (q := q1) w0.c.hG hA q1_ne isOpen_Ioi (size_cn (A := ∑ j, I1 j) hk hL) (fun t ht => size_pos hk hL hA ht) (fun _ => 1) (fun _ => 0) (mem_Ioi.2 one_pos)
  have m1 : (1 : ℝ) ∈ Ioo (1 - r) (1 + r) := ⟨by linarith, by linarith⟩
  have g0 := gr 0
  rw [mean1] at g0
  have y := hF w0 1 I1 I1 I1 _ _ _ _ (h 0) q1 rfl isOpen_Ioo (fun t ht => size_cn hk hL t (sub ht)) (fun t ht => size_pos hk hL hA (sub ht)) (ex_mono sub (size_ex hk hL)) hA q1_ne (ch 0) g0 1 m1
  rw [g0 1 m1, pull1 (st 0).1 (st 0).2, (st 0).1] at y
  have p := size_pos hk hL hA (one_pos (α := ℝ))
  have pi := Real.pi_pos
  have g := w0.c.hG
  have w1 : 0 < wide w0.c.G (∑ j, I1 j) q1 (size w0 (∑ j, I1 j)) 1 := by unfold wide; rw [q1_norm]; positivity
  have c : 0 < 4 * Real.pi * w0.c.G * ((∑ j, I1 j) / size w0 (∑ j, I1 j) 1 ^ 3) := by positivity
  have z := mul_left_cancel₀ c.ne' y
  rw [div_eq_iff (by positivity)] at z
  linarith

theorem not_f5 : ¬ F5 := fun hF => by
  obtain ⟨hk', hL', hA⟩ := ones_all
  rw [I1_sum] at hA
  let w0 : Law := { ones with lam := 0 }
  have hk : 0 < 1 + 3 * w0.lam / 2 := by show (0 : ℝ) < 1 + 3 * 0 / 2; norm_num
  have hL : 0 < w0.Lam := one_pos
  let a := size w0 1
  let a' := size ones 1
  let s := √(1 + 3 * ones.lam / 2)
  have s0 : 0 < s := Real.sqrt_pos.2 hk'
  have sc : ∀ t, a' (s * t) = a t := fun t => size_scale ones 1 hk' t
  have p1 : 0 < a 1 := size_pos hk hL hA one_pos
  have ps : 0 < a' s := size_pos hk' hL' hA s0
  have H1 : 0 < hub a 1 := div_pos (size_up hk hL hA one_pos) p1
  -- the two rates at the start
  have Hs : hub a' s * s = hub a 1 := by
    have d1 : HasDerivAt a' (deriv a' s) (s * 1) := by rw [mul_one]; exact (size_cn hk' hL').sl s s0
    have d2 : HasDerivAt (fun t => a' (s * t)) (deriv a' s * s) 1 := d1.comp (1 : ℝ) (((hasDerivAt_id' (1 : ℝ)).const_mul s).congr_deriv (mul_one s))
    simp only [sc] at d2
    have e : a' s = a 1 := by rw [← sc 1, mul_one]
    unfold hub; rw [d2.deriv, e]; ring
  obtain ⟨r, r0, sub, h, ch, st, gr⟩ := heights (M := I1) (q := q1) (a := a) (g := ones.c.G) ones.c.hG (by rw [I1_sum]; exact one_pos) q1_ne isOpen_Ioi (size_cn hk hL) (fun t ht => size_pos hk hL hA ht) (fun _ => 1) (fun _ => hub a 1) (mem_Ioi.2 one_pos)
  obtain ⟨r', r0', sub', h', ch', st', gr'⟩ := heights (M := I1) (q := q1) (a := a') (g := ones.c.G) ones.c.hG (by rw [I1_sum]; exact one_pos) q1_ne isOpen_Ioi (size_cn hk' hL') (fun t ht => size_pos hk' hL' hA ht) (fun _ => 1) (fun _ => 19 / 10 * hub a' s) (mem_Ioi.2 s0)
  have m1 : (1 : ℝ) ∈ Ioo (1 - r) (1 + r) := ⟨by linarith, by linarith⟩
  have m1' : s ∈ Ioo (s - r') (s + r') := ⟨by linarith, by linarith⟩
  have g0 := gr 0
  have g0' := gr' 0
  rw [mean1, I1_sum] at g0 g0'
  have Hs0 : 0 < hub a' s := (mul_pos_iff_of_pos_right s0).1 (by rw [Hs]; exact H1)
  have f1 : pitch a (h 0) 1 = 1 := by unfold pitch; rw [(st 0).1, (st 0).2, mul_one, div_self H1.ne']
  have f1' : pitch a' (h' 0) s = 19 / 10 := by unfold pitch; rw [(st' 0).1, (st' 0).2]; field_simp
  have R : ∀ a : ℝ → ℝ, rate (fun _ => 1) a = hub a := fun a => by funext t; simp [rate, hub]
  have l : ones.lam = 1 := rfl
  have P : Pair ones 1 q1 (Ioo (1 - r) (1 + r)) (Ioo (s - r') (s + r')) a a' (h 0) (h' 0) 1 s :=
    { open_T := ⟨_, _, rfl⟩, open_T' := ⟨_, _, rfl⟩
      fine := ⟨fun t ht => (size_fine hk hL hA).N1 t (sub ht), fun t ht => (size_fine hk hL hA).a2 t (sub ht), fun t ht => (size_fine hk hL hA).N0 t (sub ht), fun t ht => (size_fine hk hL hA).a0 t (sub ht)⟩
      fine' := ⟨fun t ht => (size_fine hk' hL' hA).N1 t (sub' ht), fun t ht => (size_fine hk' hL' hA).a2 t (sub' ht), fun t ht => (size_fine hk' hL' hA).N0 t (sub' ht), fun t ht => (size_fine hk' hL' hA).a0 t (sub' ht)⟩
      up := fun t ht => size_up hk hL hA (sub ht), up' := fun t ht => size_up hk' hL' hA (sub' ht)
      first := fun t ht => by
        have e := size_first hk hL hA (sub ht)
        rw [R] at e
        have z : (1 + 3 * w0.lam / 2) = 1 := by show (1 : ℝ) + 3 * 0 / 2 = 1; norm_num
        rw [z, one_mul] at e; exact e
      first' := fun t ht => by have e := size_first hk' hL' hA (sub' ht); rw [R] at e; exact e
      smooth := fun t ht => (ch 0 t ht).of_le (by simp), smooth' := fun t ht => (ch' 0 t ht).of_le (by simp)
      grows := g0, grows' := g0', mem := m1, mem' := m1', same := by rw [← sc 1, mul_one]
      pos := by rw [(st 0).1]; exact one_pos
      pos' := by rw [(st' 0).1]; exact one_pos
      start := by
        rw [f1, mul_one]
        have : 0 < wide ones.c.G 1 q1 a 1 := by unfold wide; rw [q1_norm]; have := Real.pi_pos; have := ones.c.hG; positivity
        linarith
      low := by rw [f1, f1']; norm_num
      high := by rw [f1, f1', l]; norm_num }
  have y := hF ones 1 q1 _ _ a a' (h 0) (h' 0) 1 s (by rw [l]; norm_num) hL' one_pos q1_ne P
  -- just after the start the wave with lam is ahead
  have D : HasDerivAt (fun t => h' 0 (s * t) - h 0 t) (9 / 10 * hub a 1) 1 := by
    have d1 : HasDerivAt (h' 0) (deriv (h' 0) s) (s * 1) := by rw [mul_one]; exact (ch' 0).sl s m1'
    have d2 : HasDerivAt (fun t => h' 0 (s * t)) (deriv (h' 0) s * s) 1 := d1.comp (1 : ℝ) (((hasDerivAt_id' (1 : ℝ)).const_mul s).congr_deriv (mul_one s))
    refine (d2.fun_sub ((ch 0).sl 1 m1)).congr_deriv ?_
    rw [(st 0).2, (st' 0).2, ← Hs]; ring
  have c : 0 < 9 / 10 * hub a 1 := by positivity
  have up := ((hasDerivAt_iff_tendsto_slope.1 D).mono_left (nhdsGT_le_nhdsNE 1)).eventually (lt_mem_nhds c)
  have nT : ∀ᶠ t in 𝓝[>] (1 : ℝ), t ∈ Ioo (1 - r) (1 + r) := nhdsWithin_le_nhds (isOpen_Ioo.mem_nhds m1)
  have nT' : ∀ᶠ t in 𝓝[>] (1 : ℝ), s * t ∈ Ioo (s - r') (s + r') := nhdsWithin_le_nhds ((continuous_const.mul continuous_id).continuousAt.preimage_mem_nhds (isOpen_Ioo.mem_nhds (by show s * 1 ∈ _; rw [mul_one]; exact m1')))
  obtain ⟨t, ⟨⟨u, v⟩, v'⟩, t1⟩ := (((up.and nT).and nT').and self_mem_nhdsWithin).exists
  have z := (y t v (s * t) v' (le_of_lt t1) (sc t).symm).1
  rw [(st 0).1, (st' 0).1, div_one, div_one] at z
  rw [slope_def_field, mul_one, (st 0).1, (st' 0).1, sub_self, sub_zero] at u
  have := (div_pos_iff_of_pos_right (sub_pos.2 (mem_Ioi.1 t1))).1 u
  linarith
end LCC4
