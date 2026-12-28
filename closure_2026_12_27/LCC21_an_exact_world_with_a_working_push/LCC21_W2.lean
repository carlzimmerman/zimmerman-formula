import LCC21_World11
import LCC13_Calm
import LCC13_Long
/-! W2: the world lies within the limits of LCC13's theorem, so that theorem speaks of worlds with a push at work. -/
set_option linter.unusedSectionVars false
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21.World
open LCC1 LCC2 LCC3 LCC13 LCC19

section
variable {c : Par} {om : ℝ} (h0 : 0 < om) (h1 : om ≤ 1 / 1000)
include h0 h1
lemma w_h (e : Event) (u : Fin 3 → ℝ) : ∑ i, ∑ j, ((world c om).story 1).h e i j * u i * u j = Ln c om ^ 2 * EE c om (e 1) * u 0 ^ 2 + Ln c om ^ 2 * bb om (e 1) ^ 2 * (u 1 ^ 2 + u 2 ^ 2) := by
  show ∑ i : Fin 3, ∑ j : Fin 3, (if i = j then ![Ln c om ^ 2 * EE c om (e 1), Ln c om ^ 2 * bb om (e 1) ^ 2, Ln c om ^ 2 * bb om (e 1) ^ 2] i else 0) * u i * u j = _
  simp [Fin.sum_univ_three]; ring
lemma w_root (e : Event) : ((world c om).story 1).root e = Ln c om ^ 3 * (ll c om (e 1) * bb om (e 1) ^ 2) := by
  have : (Matrix.of (((world c om).story 1).h e)) = Matrix.diagonal ![Ln c om ^ 2 * EE c om (e 1), Ln c om ^ 2 * bb om (e 1) ^ 2, Ln c om ^ 2 * bb om (e 1) ^ 2] := by ext i j; rw [Matrix.diagonal_apply]; rfl
  unfold Story.root; rw [this, Matrix.det_diagonal, Fin.prod_univ_three]
  show √(Ln c om ^ 2 * EE c om (e 1) * (Ln c om ^ 2 * bb om (e 1) ^ 2) * (Ln c om ^ 2 * bb om (e 1) ^ 2)) = _
  rw [← ll_sq c h0 h1 (e 1), show Ln c om ^ 2 * ll c om (e 1) ^ 2 * (Ln c om ^ 2 * bb om (e 1) ^ 2) * (Ln c om ^ 2 * bb om (e 1) ^ 2) = (Ln c om ^ 3 * (ll c om (e 1) * bb om (e 1) ^ 2)) ^ 2 by ring]
  exact Real.sqrt_sq (mul_nonneg (pow_pos (Ln_pos h0) 3).le (g0_pos h0 h1 _).le)
/-- b half of L, q = 9/4: a crude length of the slice is enough -/
lemma w_long (t : ℝ) : Long (2 * Real.pi) t √(3 / 2 * (9 / 4) ^ 5 * (Ln c om / 2 * (2 * Real.pi)) ^ 2) ((world c om).story 1) := by
  have L := Ln_pos (c := c) h0; have M := motion (c := c) h0 h1
  refine g3a _ t _ _ _ (by have := Real.pi_pos; linarith) (half_pos L) (by norm_num) (fun e _ => (M.h.1 e (mem_univ _)).continuousAt) (fun e _ => M.h.2 e (mem_univ _)) fun e _ u => ?_
  have E := EE_bd c h0 h1 (e 1); have b := bb_bd h0 h1 (e 1); have b0 := bb_pos h0 (e 1)
  have b2 : 1 / 4 ≤ bb om (e 1) ^ 2 ∧ bb om (e 1) ^ 2 ≤ 81 / 64 := by constructor <;> nlinarith [b.1, b.2]
  rw [w_h h0 h1, Fin.sum_univ_three]
  have L2 := (pow_pos L 2).le
  have p0 := mul_nonneg L2 (sq_nonneg (u 0)); have p1 := mul_nonneg L2 (add_nonneg (sq_nonneg (u 1)) (sq_nonneg (u 2)))
  constructor
  · nlinarith [mul_le_mul_of_nonneg_left E.1 p0, mul_le_mul_of_nonneg_left b2.1 p1]
  · nlinarith [mul_le_mul_of_nonneg_left E.2 p0, mul_le_mul_of_nonneg_left b2.2 p1]
/-- how deep the push's potential is -/
lemma w_deep (e e' : Event) : ((world c om).story 1).Y e - ((world c om).story 1).Y e' ≤ Ln c om * r0 c * om := by
  have L := Ln_pos (c := c) h0; have r := (r0_bd c).1
  have f : ∀ z, ((world c om).story 1).Y z = 2 * Ln c om * (Y0 c om - RR c om (z 1)) := fun z => by
    show 2 * (Ln c om * NN om (z 1)) * ((Y0 c om - RR c om (z 1)) / NN om (z 1)) = _
    have := (NN_pos h0 (z 1)).ne'; field_simp
  have H := HH_bd h0.le (e' 1); have H' := HH_bd h0.le (e 1)
  have w := abs_le.1 (p2 (w0_o h0 (e' 1)))
  have o2 : om ^ 2 ≤ om / 1000 := by nlinarith
  have : HH om (e' 1) + w0 om (e' 1) ^ 2 - (HH om (e 1) + w0 om (e 1) ^ 2) ≤ om / 2 := by linarith [w.2, sq_nonneg (w0 om (e 1))]
  have := mul_le_mul_of_nonneg_left this (mul_pos L r).le
  rw [f, f]; unfold RR; linarith
/-- how much rest mass there is, on the mean -/
lemma w_mass (t : ℝ) : 69 / 100 / (8 * Real.pi * c.G * Ln c om ^ 2) ≤ mass (heap (M0 c om) (m0 c om) (Ms c om) (ms c om)) (2 * Real.pi) t ((world c om).story 1) := by
  have L := Ln_pos (c := c) h0; have G := c.hG; have pi := Real.pi_pos; have A0 : 0 < 2 * Real.pi := by linarith
  have M := motion (c := c) h0 h1; have hK := heap_stuff (hp (c := c) h0 h1)
  unfold mass; rw [le_div_iff₀ (bulk_pos A0 M (mem_univ t))]
  have one := Finset.single_le_sum (f := fun j => Sum (2 * Real.pi) t fun e => (heap (M0 c om) (m0 c om) (Ms c om) (ms c om) j).M (place e)) (fun j _ => Sum_nonneg fun e _ => (hK.pos j (place e)).1) (Finset.mem_univ 0)
  refine le_trans ?_ one
  show _ * Sum (2 * Real.pi) t ((world c om).story 1).root ≤ _
  rw [← Sum_mul]
  refine SFle ((Fn.const _).mul (troot M (mem_univ t)).fn) (fM hK t 0) fun e _ => ?_
  show _ ≤ M0 c om (e 1)
  refine le_trans ?_ (M0_ge h0 h1 (e 1))
  have g := (lb_bd (c := c) h0 h1 (e 1)).2
  rw [w_root h0 h1]
  have u : 69 / 100 / (8 * Real.pi * c.G * Ln c om ^ 2) * (Ln c om ^ 3 * (ll c om (e 1) * bb om (e 1) ^ 2)) = UU c om * (69 / 100 * (ll c om (e 1) * bb om (e 1) ^ 2)) := by unfold UU; field_simp
  rw [u]; exact mul_le_mul_of_nonneg_left (by linarith) (UU_pos h0).le
lemma w_calm (t : ℝ) : calm (heap (M0 c om) (m0 c om) (Ms c om) (ms c om)) (2 * Real.pi) t ((world c om).story 1) = m1 c om :=
  (nu_num isOpen_univ (by have := Real.pi_pos; linarith) (heap_stuff (hp h0 h1)) (motion h0 h1) (mem_univ t) (e := Fin.cons t 0) rfl).symm
theorem w_reach (t : ℝ) : Reach (law c om) (heap (M0 c om) (m0 c om) (Ms c om) (ms c om)) (2 * Real.pi) t ((world c om).story 1) (2 * Ln c om) (2 * Ln c om * (1 + om)) (Ln c om * r0 c * om) √(3 / 2 * (9 / 4) ^ 5 * (Ln c om / 2 * (2 * Real.pi)) ^ 2) := by
  have L := Ln_pos (c := c) h0; have G := c.hG; have pi := Real.pi_pos; have r := (r0_bd c).1
  refine ⟨⟨by linarith, fun e _ => ?_⟩, fun e e' _ _ => w_deep h0 h1 e e', fun e _ => ?_, w_long h0 h1 t, ?_⟩
  · have n := NN_bd h0 (e 1)
    show 2 * Ln c om ≤ 2 * (Ln c om * NN om (e 1)) ∧ 2 * (Ln c om * NN om (e 1)) ≤ 2 * Ln c om * (1 + om)
    constructor <;> nlinarith [n.1, n.2]
  · have : (law c om).Lam < 0 := div_neg_of_neg_of_pos (by norm_num) (pow_pos L 2)
    nlinarith [sq_nonneg (((world c om).story 1).grow e)]
  · refine lt_of_lt_of_le ?_ (mul_le_mul_of_nonneg_left (w_mass h0 h1 t) (by positivity))
    rw [w_calm h0 h1, mul_pow, Real.sq_sqrt (by positivity)]
    show 9 * Real.pi * c.G * m1 c om ^ 2 * (2 * Ln c om * (1 + om)) * (3 / 2 * (9 / 4) ^ 5 * (Ln c om / 2 * (2 * Real.pi)) ^ 2 * (Ln c om * r0 c * om) ^ 2) < _
    have e1 : 9 * Real.pi * c.G * m1 c om ^ 2 * (2 * Ln c om * (1 + om)) * (3 / 2 * (9 / 4) ^ 5 * (Ln c om / 2 * (2 * Real.pi)) ^ 2 * (Ln c om * r0 c * om) ^ 2) = Ln c om / (8 * Real.pi * c.G) * (9 * 2 / 8 * (1 + om) * (3 / 2 * (9 / 4) ^ 5 * Real.pi ^ 2) * om ^ 2) := by unfold m1; field_simp
    have e2 : (2 * Ln c om) ^ 3 * (69 / 100 / (8 * Real.pi * c.G * Ln c om ^ 2)) = Ln c om / (8 * Real.pi * c.G) * (8 * (69 / 100)) := by field_simp; ring
    rw [e1, e2]
    refine mul_lt_mul_of_pos_left ?_ (by positivity)
    have p2 : Real.pi ^ 2 ≤ 10 := by have := Real.pi_lt_d2; nlinarith
    have o2 : om ^ 2 ≤ 1 / 1000000 := by nlinarith
    calc 9 * 2 / 8 * (1 + om) * (3 / 2 * (9 / 4) ^ 5 * Real.pi ^ 2) * om ^ 2 ≤ 9 * 2 / 8 * 2 * (3 / 2 * (9 / 4) ^ 5 * 10) * (1 / 1000000) := by gcongr; linarith
      _ < _ := by norm_num
theorem w_shallow (he : c.eps ≤ 1) (t : ℝ) : Shallow (law c om) (heap (M0 c om) (m0 c om) (Ms c om) (ms c om)) (2 * Real.pi) t ((world c om).story 1) (2 * Ln c om) (2 * Ln c om * (1 + om)) (Ln c om * r0 c * om) := by
  have L := Ln_pos (c := c) h0; have G := c.hG; have pi := Real.pi_pos; obtain ⟨r, r', _, _⟩ := r0_bd c
  have ro : r0 c * om ≤ 1 / 4 := by nlinarith
  refine ⟨he, by nlinarith, by nlinarith [mul_le_mul_of_nonneg_left ro L.le], ?_⟩
  refine lt_of_lt_of_le ?_ (mul_le_mul_of_nonneg_left (w_mass h0 h1 t) (by positivity))
  have q : charge (heap (M0 c om) (m0 c om) (Ms c om) (ms c om)) (2 * Real.pi) t ((world c om).story 1) = m1 c om := ((held (c := c) h0 h1).reads (Fin.cons t 0)).2.symm
  rw [w_calm h0 h1, q, thr_m1 h0 h1]
  show 17 * m1 c om * (Ln c om * r0 c * om) + 16 * (c.a0 * c.D0 * (Ln c om * r0 c * om)) ^ 2 / (Real.pi * c.G * (2 * Ln c om)) < _
  have a : c.a0 * c.D0 * (Ln c om * r0 c * om) = 2 * (r0 c * om) ^ 2 := by have := Ln_eq (c := c) h0; unfold dl at this; linear_combination (r0 c * om) * this
  have e1 : 17 * m1 c om * (Ln c om * r0 c * om) = 1 / (8 * Real.pi * c.G * Ln c om) * (17 * om) := by unfold m1; field_simp
  have e2 : 16 * (2 * (r0 c * om) ^ 2) ^ 2 / (Real.pi * c.G * (2 * Ln c om)) = 1 / (8 * Real.pi * c.G * Ln c om) * (256 * (r0 c * om) ^ 4) := by field_simp; ring
  have e3 : 3 * (2 * Ln c om) * (69 / 100 / (8 * Real.pi * c.G * Ln c om ^ 2)) = 1 / (8 * Real.pi * c.G * Ln c om) * (6 * (69 / 100)) := by field_simp; ring
  rw [a, e1, e2, e3, ← mul_add]
  refine mul_lt_mul_of_pos_left ?_ (by positivity)
  have : (r0 c * om) ^ 4 ≤ (1 / 4 * (1 / 1000)) ^ 4 := by gcongr
  norm_num at this ⊢; linarith
end
end LCC21.World
namespace LCC21
open LCC1 LCC2 LCC3 LCC13 LCC19
/-- W2 HOLDS -/
theorem w2 : W2 := fun c om h0 h1 he => ⟨_, _, _, _, World.held h0 h1, fun J t S' oJ ht M' s p =>
  g2 _ _ _ J _ t _ _ _ _ _ S' oJ ht (by have := Real.pi_pos; linarith) (heap_stuff (World.hp h0 h1)) (World.sheet_motion (World.w_good h0 h1) World.law_smooth (World.allows h0 h1 J)) M' s p (World.w_reach h0 h1 t) (World.w_shallow h0 h1 he t)⟩
end LCC21
#print axioms LCC21.w2
