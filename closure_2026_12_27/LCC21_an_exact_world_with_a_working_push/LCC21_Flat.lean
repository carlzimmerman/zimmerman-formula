import LCC21_Below
/-! BESIDE THE FROZEN TEXT, proved after it: WHAT EVERY WORLD AT REST MADE OF FLAT SHEETS COSTS. The frozen page has the entry `steep` of `Price` as "by hand, not a target". -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3 LCC13 LCC19
open LCC9 (Glued cube)

section
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {A : ℝ} {S : Story k} {u : Fin k → Space}
variable (hA : 0 < A) (hK : Stuff K A) (M : LCC13.Motion w K univ A S) (R : Rests S u) (t : ℝ)
include hA hK M R
/-- the action is stationary under the change of the lengths `box`; at rest nothing of it is left in time -/
lemma box_law : Sum A t (fun e => Gd w S e (look (cH (box S) e, slop (cH (box S)) e))) = ∑ j, Sum A t (Mt K S j (cH (box S))) := by
  have c1 : ∀ e, ContDiffAt ℝ 1 (box S) e := fun e => contDiffAt_pi.2 fun i => contDiffAt_pi.2 fun j => by
    have dh : ∀ i j, ContDiffAt ℝ 1 (fun z => S.h z i j) e := fun i j => (M.h2 (mem_univ (e 0)) i j).of_le (by norm_num)
    by_cases h : i = j
    · subst h; unfold box LCC18.Rate.tri; fin_cases i <;> simp <;> first | exact contDiffAt_const.mul (dh 0 0) | exact dh _ _
    · unfold box LCC18.Rate.tri; simp only [h, ite_false]; exact contDiffAt_const
  have g1 : ∀ e, e 0 ∈ univ → ContDiffAt ℝ 1 (cH (box S)) e := fun e _ => (contDiffAt_const.prodMk (c1 e)).prodMk contDiffAt_const
  have gg : Glued A (cH (box S)) := fun e m => by unfold cH box; rw [glue_h M e m]
  have law := law_told isOpen_univ hA hK M (mem_univ t) g1 gg
  have z : (fun s => Sum A s fun e => Gd w S e (look (0, Pi.single 0 (cH (box S) e)))) = fun _ => 0 := funext fun s => by
    rw [Sum_congr (g := fun _ => 0) fun e _ => by
      rw [look_rate, Gd_rate M (mem_univ _), r_grow R]; simp [r_mb R]]
    exact integral_zero _ _
  rw [z] at law
  have := law.unique (hasDerivAt_const t (0 : ℝ)); linarith

/-- the balance: the threshold's pull against the rest mass, what the push stores and what it gives back -/
lemma balance : -(S.kp (Fin.cons t 0) * S.F.mu (Fin.cons t 0)) * bulk A t S =
    Sum A t (fun e => S.root e * S.N e * (S.H w e + S.W w e)) + ∑ j, Sum A t (fun e => (K j).M (place e) * (3 / 2 * S.gam j e - 1 / 2 * (1 / S.gam j e)) * S.N (spot (S.F.v j) e)) := by
  have ht : t ∈ (univ : Set ℝ) := mem_univ t
  have G := w.c.hG.ne'; have pi := Real.pi_ne_zero
  have r := (troot M ht).fn; have n := (tN M ht).fn; have H := fH M ht; have W := fW M ht; have y := (tY M ht).fn
  have b := box_law hA hK M R t
  have m : ∀ j, Sum A t (Mt K S j (cH (box S))) = Sum A t fun e => -(1 / 2) * ((K j).M (place e) * (S.gam j e - 1 / S.gam j e) * S.N (spot (S.F.v j) e)) := fun j => Sum_congr fun e he => by
    have o := own_pos M (mem_univ (e 0)) j
    have n : 0 < S.N (spot (S.F.v j) e) := M.N.2 _ (mem_univ _)
    have o2 : S.own j e ^ 2 = S.N (spot (S.F.v j) e) ^ 2 - LCC13.sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e) := Real.sq_sqrt (Real.sqrt_pos.1 o).le
    have v0 : dash (S.F.v j) e 0 = 0 := by
      show D 0 (fun z => S.F.v j z 0) e = 0
      have : (fun z => S.F.v j z 0) = fun _ => 0 := funext fun z => by rw [(R.runs j z).1]; show z 0 * u j 0 = 0; rw [(R.runs j z).2, mul_zero]
      rw [this, D_num]
    have x : LCC13.sq (box S (spot (S.F.v j) e)) (dash (S.F.v j) e) = S.N (spot (S.F.v j) e) ^ 2 - S.own j e ^ 2 := by
      rw [o2, sub_sub_cancel]; conv_rhs => rw [r_h R (spot (S.F.v j) e)]
      unfold LCC13.sq box; simp only [Fin.sum_univ_three, v0, LCC18.Rate.tri]; simp
    unfold Mt Story.gam
    show (K j).M (place e) * ((S.N (spot (S.F.v j) e) * 0 - LCC13.sq (box S (spot (S.F.v j) e)) (dash (S.F.v j) e) / 2) / S.own j e) + (K j).m (place e) * ((K j).f * 0 + 0) = _
    rw [x]; field_simp; ring
  have l : Sum A t (fun e => Gd w S e (look (cH (box S) e, slop (cH (box S)) e))) =
      -(4 * w.Lam / (16 * Real.pi * w.c.G)) * Sum A t (fun e => S.root e * S.N e) + (Sum A t (fun e => S.root e * S.N e * S.H w e) - Sum A t (fun e => S.root e * S.N e * S.W w e)) + 2 * (S.kp (Fin.cons t 0) * S.F.mu (Fin.cons t 0)) * bulk A t S := by
    have e1 : Sum A t (fun e => S.root e * S.Y e) = 0 := Y_mean isOpen_univ hA hK M ht
    rw [← Sum_mul, ← SFsub ((r.mul n).mul H) ((r.mul n).mul W), show bulk A t S = Sum A t S.root from rfl, ← Sum_mul, ← SFadd ((Fn.const _).mul (r.mul n)) (((r.mul n).mul H).sub ((r.mul n).mul W)),
      ← SFadd (((Fn.const _).mul (r.mul n)).add (((r.mul n).mul H).sub ((r.mul n).mul W))) ((Fn.const _).mul r)]
    have e2 : ∀ F : Event → ℝ, Fn A t F → Sum A t F = Sum A t fun e => F e + 2 * calm K A t S * (S.root e * S.Y e) := fun F hF => by rw [SFadd hF ((Fn.const _).mul (r.mul y)), Sum_mul, e1]; ring
    rw [e2 _ ((((Fn.const _).mul (r.mul n)).add (((r.mul n).mul H).sub ((r.mul n).mul W))).add ((Fn.const _).mul r))]
    refine Sum_congr fun e he => ?_
    rw [Gd_box M R e ⟨nu_even isOpen_univ hA hK M (mem_univ _), kp_even isOpen_univ hA hK M (mem_univ _), mu_even isOpen_univ hA hK M (mem_univ _)⟩ (push_eq isOpen_univ hA hK M (mem_univ _)),
      kp_num isOpen_univ hA hK M ht he, mu_num isOpen_univ hA hK M ht he, mu_num isOpen_univ hA hK M ht (show (Fin.cons t 0 : Event) 0 = t from rfl), nu_num isOpen_univ hA hK M ht he]
    ring
  have eq := clock_eq isOpen_univ hA hK M ht (Test.const 1)
  have z1 : Sum A t (fun e => S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ (fun _ => (1 : ℝ)) e) = 0 := by
    rw [Sum_congr (g := fun _ => 0) fun e _ => by simp [D_num]]; exact integral_zero _ _
  have z2 : Sum A t (fun e => S.root e * S.F.nu e * S.Y e * 1) = 0 := by
    rw [Sum_congr (g := fun e => calm K A t S * (S.root e * S.Y e)) fun e he => by rw [nu_num isOpen_univ hA hK M ht he]; ring, Sum_mul, Y_mean isOpen_univ hA hK M ht, mul_zero]
  have z3 : Sum A t (fun e => S.root e * 1) = bulk A t S := Sum_congr fun e _ => mul_one _
  have z4 : Sum A t (fun e => S.root e * S.N e * S.H w e * 1) = Sum A t (fun e => S.root e * S.N e * S.H w e) := Sum_congr fun e _ => mul_one _
  have z5 : Sum A t (fun e => S.root e * S.N e * 1 * (S.kk e - w.Lam)) = -w.Lam * Sum A t (fun e => S.root e * S.N e) := by
    rw [← Sum_mul]; exact Sum_congr fun e _ => by rw [r_kk R]; ring
  have c1 : S.c1 w t = -24 * Real.pi * w.c.G * (S.kp (Fin.cons t 0) * S.F.mu (Fin.cons t 0)) := by
    have : S.grow = fun _ => 0 := funext (r_grow R)
    unfold Story.c1; rw [this, D_num]; ring
  rw [z1, z2, z3, z4, z5, c1] at eq
  rw [l] at b; simp only [m] at b
  have s1 : ∑ j, Sum A t (fun e => (K j).M (place e) * (3 / 2 * S.gam j e - 1 / 2 * (1 / S.gam j e)) * S.N (spot (S.F.v j) e)) =
      ∑ j, Sum A t (fun e => (K j).M (place e) * (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * 1)) + ∑ j, Sum A t (fun e => -(1 / 2) * ((K j).M (place e) * (S.gam j e - 1 / S.gam j e) * S.N (spot (S.F.v j) e))) := by
    rw [← Finset.sum_add_distrib]; refine Finset.sum_congr rfl fun j _ => ?_
    have g := fgam M ht j; have m := fM hK t j; have ns := fspot M ht j n
    have gi : Fn A t fun e => 1 / S.gam j e := (Fn.const 1).div g fun e he => by have := gam_one M (e := e) (mem_univ _) j; linarith
    rw [← SFadd ((m.mul (((Fn.const 2).mul g).sub gi)).mul (ns.mul (Fn.const 1))) ((Fn.const _).mul ((m.mul (g.sub gi)).mul ns))]
    exact Sum_congr fun e _ => by ring
  have s2 : Sum A t (fun e => S.root e * S.N e * (S.H w e + S.W w e)) = Sum A t (fun e => S.root e * S.N e * S.H w e) + Sum A t (fun e => S.root e * S.N e * S.W w e) := by
    rw [← SFadd ((r.mul n).mul H) ((r.mul n).mul W)]; exact Sum_congr fun e _ => by ring
  rw [s1, s2, ← b]
  generalize ∑ j, Sum A t (fun e => (K j).M (place e) * (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * 1)) = E at *
  generalize Sum A t (fun e => S.root e * S.N e * S.H w e) = h at *
  generalize Sum A t (fun e => S.root e * S.N e * S.W w e) = v at *
  generalize Sum A t (fun e => S.root e * S.N e) = nn at *
  generalize S.kp (Fin.cons t 0) * S.F.mu (Fin.cons t 0) = c at *
  have e' : E = -3 * c * bulk A t S + w.Lam / (4 * Real.pi * w.c.G) * nn - 2 * h := by field_simp; linear_combination (-(1 : ℝ) / 2) * eq
  rw [e']; field_simp; ring
omit hA hK M in
lemma n_spot (j : Fin k) (e : Event) : S.N (spot (S.F.v j) e) = S.N e := (R.alike _ _ (by
  show e 1 + S.F.v j e 0 = e 1
  rw [(R.runs j e).1]; show e 1 + e 0 * u j 0 = e 1; rw [(R.runs j e).2, mul_zero, add_zero])).1
end
end LCC21

namespace LCC21
open LCC1 LCC2 LCC3 LCC13 LCC19
open LCC9 (Glued cube)
variable {k : ℕ}
/-- WHAT EVERY WORLD AT REST MADE OF FLAT SHEETS COSTS, in a box with glued sides. No sign of Lambda is asked for; any number of kinds of matter; each rests or runs along the sheets.
W is what the push stores at a place; H is its pull times its flux, less W. Both are zero where it does not act -/
structure Price (w : Law) (K : Fin k → Kind) (A : ℝ) (S : Story k) : Prop where
  /-- if there is rest mass anywhere, or a push that acts, Lambda is below zero -/
  below : ((∃ j x, 0 < (K j).M x) ∨ ∃ e, Acts w S e) → w.Lam < 0
  /-- if there is rest mass anywhere, the push acts somewhere -/
  push : (∃ j x, 0 < (K j).M x) → ∃ e, Acts w S e
  /-- if the push acts somewhere, the threshold rises more steeply than in proportion to the mean charge -/
  steep : (∃ e, Acts w S e) → ∀ e, w.thr (S.F.mu e) < S.F.mu e * deriv w.thr (S.F.mu e)
  /-- how much more: it is at least (rest mass + H + W) / H times as steep as in proportion, each weighed with the clock's rate and summed over the slice -/
  how : ∀ t, w.thr (charge K A t S) * (∑ j, Sum A t (fun e => (K j).M (place e) * S.N e) + Sum A t (fun e => S.root e * S.N e * (S.H w e + S.W w e))) ≤ charge K A t S * deriv w.thr (charge K A t S) * Sum A t (fun e => S.root e * S.N e * S.H w e)
  /-- with a threshold whose square is a constant plus a multiple of the mean charge, as the record has it, there is no rest mass in such a world, and no push that acts, if its mean charge is above zero -/
  rule : ∀ a b : ℝ, 0 ≤ a → 0 ≤ b → (∀ m, 0 < m → w.thr m ^ 2 = a + b * m) → (∀ e, 0 < S.F.mu e) → (∀ j x, (K j).M x = 0) ∧ ∀ e, ¬ Acts w S e

theorem sheets_price {w : Law} {K : Fin k → Kind} {A : ℝ} {S : Story k} {u : Fin k → Space} (hA : 0 < A) (hK : Stuff K A) (M : LCC13.Motion w K univ A S) (R : Rests S u) : Price w K A S := by
  have N0 : ∀ e, 0 < S.N e := fun e => M.N.2 e (mem_univ _)
  have r0 : ∀ e, 0 < S.root e := fun e => root_pos M (mem_univ _)
  have W0 : ∀ e, 0 ≤ S.W w e := fun e => by rw [show S.W w e = (w.par (S.F.mu e)).W (S.p e) from (Wr_eq w _ _).symm]; exact LCC9.W_nonneg _ _
  have H0 : ∀ e, 0 ≤ S.H w e := fun e => H_nonneg
  have mass0 : ∀ t j, 0 ≤ Sum A t (fun e => (K j).M (place e) * S.N e) := fun t j => Sum_nonneg fun e _ => mul_nonneg (hK.pos j _).1 (N0 e).le
  have how : ∀ t, w.thr (charge K A t S) * (∑ j, Sum A t (fun e => (K j).M (place e) * S.N e) + Sum A t (fun e => S.root e * S.N e * (S.H w e + S.W w e))) ≤ charge K A t S * deriv w.thr (charge K A t S) * Sum A t (fun e => S.root e * S.N e * S.H w e) := fun t => by
    have ht : t ∈ (univ : Set ℝ) := mem_univ t
    have r := (troot M ht).fn; have n := (tN M ht).fn
    have bal := balance hA hK M R t
    obtain ⟨X, x0, k1, x1⟩ := feels isOpen_univ ht hA hK M
    have mu : S.F.mu (Fin.cons t 0) = charge K A t S := mu_num isOpen_univ hA hK M ht rfl
    have more : ∑ j, Sum A t (fun e => (K j).M (place e) * S.N e) ≤ ∑ j, Sum A t (fun e => (K j).M (place e) * (3 / 2 * S.gam j e - 1 / 2 * (1 / S.gam j e)) * S.N (spot (S.F.v j) e)) := Finset.sum_le_sum fun j _ => by
      have g := fgam M ht j; have m := fM hK t j; have ns := fspot M ht j n
      have gi : Fn A t fun e => 1 / S.gam j e := (Fn.const 1).div g fun e he => by have := gam_one M (e := e) (mem_univ _) j; linarith
      refine SFle (m.mul n) ((m.mul (((Fn.const _).mul g).sub ((Fn.const _).mul gi))).mul ns) fun e _ => ?_
      have g1 := gam_one M (e := e) (mem_univ _) j
      have g2 : 1 / S.gam j e ≤ 1 := by rw [div_le_one (by linarith)]; exact g1
      rw [n_spot R j e]
      have := mul_le_mul_of_nonneg_left (show 1 ≤ 3 / 2 * S.gam j e - 1 / 2 * (1 / S.gam j e) by linarith) (mul_nonneg (hK.pos j (place e)).1 (N0 e).le)
      linarith
    have h0 : 0 ≤ Sum A t (fun e => S.root e * S.N e * S.H w e) := Sum_nonneg fun e _ => mul_nonneg (mul_pos (r0 e) (N0 e)).le (H0 e)
    have v0 : 0 ≤ Sum A t (fun e => S.root e * S.N e * S.W w e) := Sum_nonneg fun e _ => mul_nonneg (mul_pos (r0 e) (N0 e)).le (W0 e)
    have m0 := Finset.sum_nonneg fun j (_ : j ∈ Finset.univ) => mass0 t j
    have s2 : Sum A t (fun e => S.root e * S.N e * (S.H w e + S.W w e)) = Sum A t (fun e => S.root e * S.N e * S.H w e) + Sum A t (fun e => S.root e * S.N e * S.W w e) := by
      rw [← SFadd ((r.mul n).mul (fH M ht)) ((r.mul n).mul (fW M ht))]; exact Sum_congr fun e _ => by ring
    have d := w.pos (charge K A t S); have e0 := w.c.he
    have κ0 : 0 ≤ w.c.eps / (1 + w.c.eps) := by positivity
    have κv := mul_nonneg κ0 v0
    have k2 : -(S.kp (Fin.cons t 0) * S.F.mu (Fin.cons t 0)) * bulk A t S = charge K A t S * deriv w.thr (charge K A t S) * -X := by rw [mu]; linear_combination (-(charge K A t S)) * k1
    rw [k2] at bal; rw [s2] at bal ⊢
    generalize charge K A t S * deriv w.thr (charge K A t S) = T at *
    generalize w.thr (charge K A t S) = d' at *
    generalize ∑ j, Sum A t (fun e => (K j).M (place e) * S.N e) = E at *
    generalize ∑ j, Sum A t (fun e => (K j).M (place e) * (3 / 2 * S.gam j e - 1 / 2 * (1 / S.gam j e)) * S.N (spot (S.F.v j) e)) = E' at *
    generalize Sum A t (fun e => S.root e * S.N e * S.H w e) = h at *
    generalize Sum A t (fun e => S.root e * S.N e * S.W w e) = v at *
    have big : E + (h + v) ≤ T * -X := by linarith
    rcases x0.lt_or_eq with x | x
    · have T0 : 0 ≤ T := le_of_mul_le_mul_right (by linarith : 0 * -X ≤ T * -X) (neg_pos.2 x)
      have a := mul_le_mul_of_nonneg_left big d.le
      have b := mul_le_mul_of_nonneg_left (show d' * -X ≤ h by linarith) T0
      linarith
    · rw [x, neg_zero, mul_zero] at big
      have : h = 0 := by linarith
      rw [this, mul_zero]; exact mul_nonpos_of_nonneg_of_nonpos d.le (by linarith)
  have split : ∀ t, Sum A t (fun e => S.root e * S.N e * (S.H w e + S.W w e)) = Sum A t (fun e => S.root e * S.N e * S.H w e) + Sum A t (fun e => S.root e * S.N e * S.W w e) := fun t => by
    have r := (troot M (mem_univ t)).fn; have n := (tN M (mem_univ t)).fn
    rw [← SFadd ((r.mul n).mul (fH M (mem_univ t))) ((r.mul n).mul (fW M (mem_univ t)))]; exact Sum_congr fun e _ => by ring
  have steep : (∃ e, Acts w S e) → ∀ e, w.thr (S.F.mu e) < S.F.mu e * deriv w.thr (S.F.mu e) := fun ⟨z, ac⟩ e => by
    -- the push acts at that height at all times
    have ac' : Acts w S (Fin.cons (e 0) fun i : Fin 3 => z i.succ) := by
      rw [acts_W M] at ac ⊢
      obtain ⟨_, a2, _, a4, _, _, a7, _⟩ := R.alike (Fin.cons (e 0) fun i : Fin 3 => z i.succ) z rfl
      unfold Story.W Story.p at *; rw [a2, a4, a7]; exact ac
    have v := stores (mem_univ (e 0)) hA M (z := Fin.cons (e 0) fun i : Fin 3 => z i.succ) rfl ac'
    have h := how (e 0); rw [split] at h
    have h0 : 0 ≤ Sum A (e 0) (fun e => S.root e * S.N e * S.H w e) := Sum_nonneg fun e _ => mul_nonneg (mul_pos (r0 e) (N0 e)).le (H0 e)
    have m0 := Finset.sum_nonneg fun j (_ : j ∈ Finset.univ) => mass0 (e 0) j
    rw [mu_num isOpen_univ hA hK M (mem_univ (e 0)) rfl]
    have d := w.pos (charge K A (e 0) S)
    generalize charge K A (e 0) S * deriv w.thr (charge K A (e 0) S) = T at *
    generalize w.thr (charge K A (e 0) S) = d' at *
    generalize ∑ j, Sum A (e 0) (fun e => (K j).M (place e) * S.N e) = E at *
    generalize Sum A (e 0) (fun e => S.root e * S.N e * S.H w e) = h' at *
    generalize Sum A (e 0) (fun e => S.root e * S.N e * S.W w e) = v' at *
    by_contra bad
    have a := mul_le_mul_of_nonneg_right (not_lt.1 bad) h0
    have b := mul_pos d v; have c := mul_nonneg d.le m0; linarith
  have push : (∃ j x, 0 < (K j).M x) → ∃ e, Acts w S e := fun ⟨j, x, mx⟩ => by
    by_contra none
    push Not at none
    have z : ∀ e, S.W w e = 0 ∧ S.H w e = 0 := fun e => by
      have a := none e; unfold Acts at a; rw [LCC13.len_p M, not_lt] at a
      have v : S.W w e = 0 := by rw [show S.W w e = (w.par (S.F.mu e)).W (S.p e) from (Wr_eq w _ _).symm]; exact LCC9.W_flat _ a
      refine ⟨v, ?_⟩
      unfold Story.H Story.pull; rw [v, LCC9.slope_under _ a]; ring
    have h := how 0
    have h1 : Sum A 0 (fun e => S.root e * S.N e * S.H w e) = 0 := by rw [Sum_congr (g := fun _ => 0) fun e _ => by rw [(z e).2, mul_zero]]; exact integral_zero _ _
    have h2 : Sum A 0 (fun e => S.root e * S.N e * (S.H w e + S.W w e)) = 0 := by rw [Sum_congr (g := fun _ => 0) fun e _ => by rw [(z e).1, (z e).2]; ring]; exact integral_zero _ _
    rw [h1, h2, add_zero, mul_zero] at h
    have le := le_of_mul_le_mul_left (h.trans_eq (mul_zero _).symm) (w.pos (charge K A 0 S))
    have one := (Finset.single_le_sum (fun j _ => mass0 0 j) (Finset.mem_univ j)).trans le
    have n := (tN M (mem_univ (0 : ℝ))).fn; have m := fM hK 0 j
    have := Sum_zero hA (m.mul n).c (m.mul n).g (fun e _ => mul_nonneg (hK.pos j _).1 (N0 e).le) (one.antisymm (mass0 0 j)) (Fin.cons 0 fun i : Fin 3 => x i) rfl
    exact (mul_pos mx (N0 _)).ne' this
  refine ⟨sheets_below hA hK M R, push, steep, how, fun a b a0 b0 law pos => ?_⟩
  have quiet : ∀ e, ¬ Acts w S e := fun e ac => by
    have h := steep ⟨e, ac⟩ e
    have m0 := pos e
    have td := ((M.thr e (mem_univ _)).differentiableAt (by simp)).hasDerivAt
    generalize S.F.mu e = m at *
    have d1 := td.fun_pow 2
    have d2 : HasDerivAt (fun m => w.thr m ^ 2) b m := by
      have : HasDerivAt (fun m => a + b * m) b m := (((hasDerivAt_id m).const_mul b).const_add a).congr_deriv (by simp)
      exact this.congr_of_eventuallyEq (by filter_upwards [lt_mem_nhds m0] with x hx using law x hx)
    have d3 := d1.unique d2
    have d4 := law m m0
    have d0 := w.pos m
    push_cast at d3
    have := mul_lt_mul_of_pos_left h (mul_pos two_pos d0)
    nlinarith [mul_nonneg b0 m0.le]
  refine ⟨fun j x => ?_, quiet⟩
  by_contra n
  obtain ⟨e, ac⟩ := push ⟨j, x, lt_of_le_of_ne (hK.pos j x).1 (Ne.symm n)⟩
  exact quiet e ac
end LCC21
#print axioms LCC21.sheets_price
