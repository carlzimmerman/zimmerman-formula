import LCC10_Mix
/-! Gravity's part with first slopes, told by N, V, h: how fast the slices bend, their own curvature, the clock's slope, and a rest that is a sum of slopes. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3

/-- the slope of a metric with no drift at the place looked at: n, v, s the slopes of N, V, h -/
noncomputable def kb (N : ℝ) (h : Shape) (n : ℝ) (v : Fin 3 → ℝ) (s : Shape) : Tab := Matrix.of
  (Fin.cons (Fin.cons (-(2 * N * n)) fun j => ∑ i, h i j * v i) fun i => Fin.cons (∑ j, h i j * v j) (s i))
section
variable (N n : ℝ) (h s : Shape) (v : Fin 3 → ℝ) (i j : Fin 3)
@[simp] lemma kb00 : kb N h n v s 0 0 = -(2 * N * n) := rfl
@[simp] lemma kb0s : kb N h n v s 0 j.succ = ∑ i, h i j * v i := rfl
@[simp] lemma kbs0 : kb N h n v s i.succ 0 = ∑ j, h i j * v j := rfl
@[simp] lemma kbss : kb N h n v s i.succ j.succ = s i j := rfl
end

/-- the bending rate times N, by the slopes v of V and s of h -/
noncomputable def Eb (h : Shape) (v : Fin 4 → Fin 3 → ℝ) (s0 : Shape) (i j : Fin 3) : ℝ := (s0 i j - ∑ l, h l j * v i.succ l - ∑ l, h i l * v j.succ l) / 2
/-- one index up -/
noncomputable def up (q E : Shape) (i j : Fin 3) : ℝ := ∑ l, q i l * E l j
/-- Christoffel's symbols of the slice -/
noncomputable def ga (q : Shape) (s : Fin 4 → Shape) (k i j : Fin 3) : ℝ := 1 / 2 * ∑ l, q k l * (s i.succ l j + s j.succ l i - s l.succ i j)
noncomputable def L3 (q : Shape) (s : Fin 4 → Shape) : ℝ := ∑ i, ∑ j, ∑ k, ∑ l, q i j * (ga q s k i l * ga q s l j k - ga q s k i j * ga q s l k l)
/-- what the clock's slope meets -/
noncomputable def Fl (q : Shape) (s : Fin 4 → Shape) (k : Fin 3) : ℝ := ∑ i, ∑ j, q i j * ga q s k i j - ∑ j, q k j * ∑ l, ga q s l j l

lemma blk_mix (N : ℝ) (h : Shape) : blk (-N ^ 2) h = mix N 0 h := by
  refine tab_ext ?_ (fun j => ?_) (fun i => ?_) fun i j => ?_ <;> simp

/-- the sum over all indices, once Christoffel's symbols are split -/
lemma core (q E W : Shape) (γ : Fin 3 → Fin 3 → Fin 3 → ℝ) (ν v0 : Fin 3 → ℝ) (n0 N m : ℝ) (hm : N * m = 1) (qs : ∀ i j, q i j = q j i) (Es : ∀ i j, E i j = E j i) (gs : ∀ k i j, γ k i j = γ k j i) :
    -(m ^ 2) * (m * n0 * (m * n0) - m * n0 * (m * n0) + ∑ d : Fin 3, (m * ν d * (v0 d + N * ∑ l, q d l * ν l) - m * n0 * (up q E d d + W d d))
        + ∑ c : Fin 3, ((v0 c + N * ∑ l, q c l * ν l) * (m * ν c) - (v0 c + N * ∑ l, q c l * ν l) * (m * ν c)
          + ∑ d : Fin 3, ((up q E c d + W c d) * (up q E d c + W d c) - (v0 c + N * ∑ l, q c l * ν l) * γ d c d)))
      + ∑ i : Fin 3, ∑ j : Fin 3, q i j * (m * ν i * (m * ν j) - m ^ 2 * E i j * (m * n0) + ∑ d : Fin 3, (m ^ 2 * E i d * (up q E d j + W d j) - m ^ 2 * E i j * (up q E d d + W d d))
        + ∑ c : Fin 3, ((up q E c i + W c i) * (m ^ 2 * E j c) - γ c i j * (m * ν c) + ∑ d : Fin 3, (γ c i d * γ d j c - γ c i j * γ d c d)))
    = m ^ 2 * (∑ i, ∑ j, up q E i j * up q E j i - (∑ i, up q E i i) ^ 2) + (∑ i, ∑ j, ∑ k, ∑ l, q i j * (γ k i l * γ l j k - γ k i j * γ l k l)) - m * ∑ k, ν k * (∑ i, ∑ j, q i j * γ k i j - ∑ j, q k j * ∑ l, γ l j l)
      + m ^ 2 * (-(∑ i, ∑ j, W i j * W j i) - (∑ i, up q E i i) * (∑ i, W i i) + m * n0 * (∑ i, W i i) + ∑ i, (∑ l, γ l i l - m * ν i) * v0 i) := by
  -- the slice's own part stands on both sides
  have g3 : ∑ i : Fin 3, ∑ j : Fin 3, q i j * (m * ν i * (m * ν j) - m ^ 2 * E i j * (m * n0) + ∑ d : Fin 3, (m ^ 2 * E i d * (up q E d j + W d j) - m ^ 2 * E i j * (up q E d d + W d d))
        + ∑ c : Fin 3, ((up q E c i + W c i) * (m ^ 2 * E j c) - γ c i j * (m * ν c) + ∑ d : Fin 3, (γ c i d * γ d j c - γ c i j * γ d c d)))
      = (∑ i, ∑ j, q i j * (m * ν i * (m * ν j) - m ^ 2 * E i j * (m * n0) + ∑ d : Fin 3, (m ^ 2 * E i d * (up q E d j + W d j) - m ^ 2 * E i j * (up q E d d + W d d))
        + ∑ c : Fin 3, ((up q E c i + W c i) * (m ^ 2 * E j c) - γ c i j * (m * ν c)))) + ∑ i, ∑ j, ∑ k, ∑ l, q i j * (γ k i l * γ l j k - γ k i j * γ l k l) := by
    rw [← Finset.sum_add_distrib]; refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_add_distrib]; refine Finset.sum_congr rfl fun j _ => ?_
    rw [Finset.sum_add_distrib, ← add_assoc, mul_add (q i j)]
    congr 1; simp only [Finset.mul_sum]
  rw [g3]
  generalize ∑ i, ∑ j, ∑ k, ∑ l, q i j * (γ k i l * γ l j k - γ k i j * γ l k l) = Z
  have q1 := qs 1 0; have q2 := qs 2 0; have q3 := qs 2 1; have e1 := Es 1 0; have e2 := Es 2 0; have e3 := Es 2 1
  have c1 := fun k => gs k 1 0; have c2 := fun k => gs k 2 0; have c3 := fun k => gs k 2 1
  simp only [up, Fin.sum_univ_three, q1, q2, q3, e1, e2, e3, c1, c2, c3]
  linear_combination (exp := 1) (m * (ν 0 * (q 0 0 * (γ 0 0 0 + γ 1 0 1 + γ 2 0 2 - m * ν 0) + q 0 1 * (γ 0 0 1 + γ 1 1 1 + γ 2 1 2 - m * ν 1) + q 0 2 * (γ 0 0 2 + γ 1 1 2 + γ 2 2 2 - m * ν 2))
    + ν 1 * (q 0 1 * (γ 0 0 0 + γ 1 0 1 + γ 2 0 2 - m * ν 0) + q 1 1 * (γ 0 0 1 + γ 1 1 1 + γ 2 1 2 - m * ν 1) + q 1 2 * (γ 0 0 2 + γ 1 1 2 + γ 2 2 2 - m * ν 2))
    + ν 2 * (q 0 2 * (γ 0 0 0 + γ 1 0 1 + γ 2 0 2 - m * ν 0) + q 1 2 * (γ 0 0 1 + γ 1 1 1 + γ 2 1 2 - m * ν 1) + q 2 2 * (γ 0 0 2 + γ 1 1 2 + γ 2 2 2 - m * ν 2)))) * hm

section pieces
variable {N : ℝ} (hN : N ≠ 0) {h q : Shape} (H : Inv h q) (hs : ∀ i j, h i j = h j i) (qs : ∀ i j, q i j = q j i) {n : Fin 4 → ℝ} {v : Fin 4 → Fin 3 → ℝ} {s : Fin 4 → Shape} (ss : ∀ c i j, s c i j = s c j i)

lemma Inv.lift (H : Inv h q) (hs : ∀ i j, h i j = h j i) (qs : ∀ i j, q i j = q j i) (x : Fin 3 → ℝ) (i : Fin 3) : ∑ l, q i l * ∑ m, h l m * x m = x i := by
  have e : x i = x 0 * (if (0 : Fin 3) = i then 1 else 0) + x 1 * (if (1 : Fin 3) = i then 1 else 0) + x 2 * (if (2 : Fin 3) = i then 1 else 0) := by fin_cases i <;> simp
  rw [e, ← H.at 0 i, ← H.at 1 i, ← H.at 2 i]
  simp only [Fin.sum_univ_three]
  rw [qs i 0, qs i 1, qs i 2, hs 1 0, hs 2 0, hs 2 1]; ring
lemma Gam_sym (hs : ∀ i j, h i j = h j i) (ss : ∀ c i j, s c i j = s c j i) (c a b : Fin 4) :
    Gam (blk (-N ^ 2) h) (fun d => kb N h (n d) (v d) (s d)) c a b = Gam (blk (-N ^ 2) h) (fun d => kb N h (n d) (v d) (s d)) c b a := by
  have k : ∀ d a b, kb N h (n d) (v d) (s d) a b = kb N h (n d) (v d) (s d) b a := fun d a b => by
    refine Fin.cases (Fin.cases rfl (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
    · simp only [kbs0, kb0s, hs j]
    · simp only [kbs0, kb0s, hs i]
    · simp only [kbss, ss d i j]
  unfold Gam; congr 1; refine Finset.sum_congr rfl fun d _ => ?_
  beta_reduce; rw [k d a b]; ring
include hN H

lemma g000 : Gam (blk (-N ^ 2) h) (fun d => kb N h (n d) (v d) (s d)) 0 0 0 = N⁻¹ * n 0 := by
  unfold Gam; rw [blk_mix, mix_inv hN 0 H, Fin.sum_univ_succ]
  simp; field_simp
lemma g00s (j : Fin 3) : Gam (blk (-N ^ 2) h) (fun d => kb N h (n d) (v d) (s d)) 0 0 j.succ = N⁻¹ * n j.succ := by
  unfold Gam; rw [blk_mix, mix_inv hN 0 H, Fin.sum_univ_succ]
  simp; field_simp
include hs
lemma g0ss (i j : Fin 3) : Gam (blk (-N ^ 2) h) (fun d => kb N h (n d) (v d) (s d)) 0 i.succ j.succ = N⁻¹ ^ 2 * Eb h v (s 0) i j := by
  unfold Gam Eb; rw [blk_mix, mix_inv hN 0 H, Fin.sum_univ_succ]
  simp [Fin.sum_univ_three]
  rw [hs i 0, hs i 1, hs i 2]; ring
include qs
lemma gs00 (i : Fin 3) : Gam (blk (-N ^ 2) h) (fun d => kb N h (n d) (v d) (s d)) i.succ 0 0 = v 0 i + N * ∑ l, q i l * n l.succ := by
  unfold Gam; rw [blk_mix, mix_inv hN 0 H, Fin.sum_univ_succ]
  simp only [inms0, inmss, kb00, kbs0, PiLp.zero_apply, zero_mul, sub_zero, zero_add]
  rw [← H.lift hs qs (v 0) i]; simp only [Fin.sum_univ_three]
  ring
lemma gs0s (i j : Fin 3) : Gam (blk (-N ^ 2) h) (fun d => kb N h (n d) (v d) (s d)) i.succ 0 j.succ = up q (Eb h v (s 0)) i j + v j.succ i := by
  unfold Gam up Eb; rw [blk_mix, mix_inv hN 0 H, Fin.sum_univ_succ]
  simp only [inms0, inmss, kb0s, kbs0, kbss, PiLp.zero_apply, zero_mul, sub_zero, zero_add]
  rw [← H.lift hs qs (v j.succ) i]; simp only [Fin.sum_univ_three]
  ring
omit hs qs
lemma gsss (i j k : Fin 3) : Gam (blk (-N ^ 2) h) (fun d => kb N h (n d) (v d) (s d)) k.succ i.succ j.succ = ga q s k i j := by
  unfold Gam ga; rw [blk_mix, mix_inv hN 0 H, Fin.sum_univ_succ]
  simp only [inms0, inmss, kbss, PiLp.zero_apply, zero_mul, sub_zero, zero_add]

include hs qs ss
/-- gravity's part where there is no drift -/
lemma Lag_kb (hN' : 0 < N) : Lag (blk (-N ^ 2) h) (fun d => kb N h (n d) (v d) (s d)) = N * √(Matrix.of h).det * (
    N⁻¹ ^ 2 * (∑ i, ∑ j, up q (Eb h v (s 0)) i j * up q (Eb h v (s 0)) j i - (∑ i, up q (Eb h v (s 0)) i i) ^ 2) + L3 q s - N⁻¹ * ∑ k, n k.succ * Fl q s k
    + N⁻¹ ^ 2 * (-(∑ i, ∑ j : Fin 3, v j.succ i * v i.succ j) - (∑ i, up q (Eb h v (s 0)) i i) * (∑ i : Fin 3, v i.succ i) + N⁻¹ * n 0 * (∑ i : Fin 3, v i.succ i)
      + ∑ i : Fin 3, (∑ l, ga q s l i l - N⁻¹ * n i.succ) * v 0 i)) := by
  have Es : ∀ i j, Eb h v (s 0) i j = Eb h v (s 0) j i := fun i j => by unfold Eb; rw [ss 0 i j]; simp only [Fin.sum_univ_three]; rw [hs j 0, hs j 1, hs j 2, hs i 0, hs i 1, hs i 2]; ring
  have gs : ∀ k i j, ga q s k i j = ga q s k j i := fun k i j => by unfold ga; congr 1; refine Finset.sum_congr rfl fun l _ => ?_; rw [ss l.succ i j]; ring
  have nn : N * N⁻¹ = 1 := mul_inv_cancel₀ hN
  have v0 : vol (blk (-N ^ 2) h) = N * √(Matrix.of h).det := by rw [blk_mix, mix_vol hN']
  unfold Lag; rw [v0]; congr 1
  have inv : (blk (-N ^ 2) h)⁻¹ = inm N 0 q := by rw [blk_mix, mix_inv hN 0 H]
  have split : ∀ f : Fin 4 → Fin 4 → ℝ, ∑ a, ∑ b, (blk (-N ^ 2) h)⁻¹ a b * f a b = -(N⁻¹ ^ 2) * f 0 0 + ∑ i : Fin 3, ∑ j : Fin 3, q i j * f i.succ j.succ := fun f => by
    rw [inv, Fin.sum_univ_succ, Fin.sum_univ_succ]; simp [Fin.sum_univ_succ (n := 3)]
  simp only [← Finset.mul_sum]; rw [split]
  have k00 := g000 hN H (n := n) (v := v) (s := s)
  have k0s := g00s hN H (n := n) (v := v) (s := s)
  have k0s' : ∀ j : Fin 3, _ = _ := fun j => (Gam_sym hs ss (n := n) (v := v) 0 j.succ 0).trans (k0s j)
  have kss := g0ss hN H hs (n := n) (v := v) (s := s)
  have l00 := gs00 hN H hs qs (n := n) (v := v) (s := s)
  have l0s := gs0s hN H hs qs (n := n) (v := v) (s := s)
  have l0s' : ∀ i j : Fin 3, _ = _ := fun i j => (Gam_sym hs ss (n := n) (v := v) i.succ j.succ 0).trans (l0s i j)
  have lss := gsss hN H (n := n) (v := v) (s := s)
  simp only [Fin.sum_univ_succ (n := 3), k00, k0s, k0s', kss, l00, l0s, l0s', lss]
  exact core q (Eb h v (s 0)) (fun i j => v j.succ i) (ga q s) (fun k => n k.succ) (v 0) (n 0) N N⁻¹ nn qs Es gs
end pieces
end LCC10
