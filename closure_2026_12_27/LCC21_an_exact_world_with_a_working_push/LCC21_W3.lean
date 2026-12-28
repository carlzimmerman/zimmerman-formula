import LCC21_Price
import LCC21_Statement
import LCC13_Seen
/-! W3: with Lambda not above zero, a push at rest needs a threshold that rises more steeply than the mean charge to the power 2/3; for boxes of any shape. And two of the altered statements are false. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3 LCC13 LCC19

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}

/-- where the push acts its energy is above zero, and only there -/
lemma acts_W (M : LCC13.Motion w K J A S) (e : Event) : Acts w S e ↔ 0 < S.W w e := by
  have q : S.W w e = (w.par (S.F.mu e)).W (S.p e) := (Wr_eq w _ _).symm
  unfold Acts; rw [LCC13.len_p M, q]
  constructor
  · intro h
    have b := LCC9.bowl (w.par (S.F.mu e)) le_rfl h.le
    rw [LCC9.W_flat _ le_rfl, LCC9.slope_door] at b
    have G := (w.par (S.F.mu e)).hG; have E := (w.par (S.F.mu e)).he; have pi := Real.pi_pos
    have : 0 < 4 * Real.pi * (w.par (S.F.mu e)).G / (1 + (w.par (S.F.mu e)).eps) / 2 * (S.p e - LCC9.door (w.par (S.F.mu e))) ^ 2 := mul_pos (by positivity) (pow_pos (sub_pos.2 h) 2)
    linarith
  · intro h; by_contra n; rw [LCC9.W_flat _ (not_lt.1 n)] at h; exact lt_irrefl _ h

/-- how the even number kap feels the threshold, summed over a slice: X is what the push's energy loses when the threshold rises -/
lemma feels (oJ : IsOpen J) (ht : t ∈ J) (hA : 0 < A) (hK : Stuff K A) (M : LCC13.Motion w K J A S) :
    ∃ X, X ≤ 0 ∧ S.kp (Fin.cons t 0) * bulk A t S = deriv w.thr (charge K A t S) * X ∧
      w.c.eps / (1 + w.c.eps) * Sum A t (fun e => S.root e * S.N e * S.W w e) ≤ Sum A t (fun e => S.root e * S.N e * S.H w e) + w.thr (charge K A t S) * X := by
  have r := (troot M ht).fn; have n := (tN M ht).fn; have p := fp M ht; have H := fH M ht; have W := fW M ht
  have r0 : ∀ e, e 0 = t → 0 < S.root e := fun e he => root_pos M (by rwa [he])
  have n0 : ∀ e, e 0 = t → 0 < S.N e := fun e he => M.N.2 e (by rwa [he])
  have mu : ∀ e, e 0 = t → S.F.mu e = charge K A t S := fun e he => mu_num oJ hA hK M ht he
  generalize charge K A t S = m at *
  have hd : 0 < w.thr m := w.pos m
  have td : HasDerivAt w.thr (deriv w.thr m) m := by have := (M.thr (Fin.cons t 0) ht).differentiableAt (by simp); rw [mu _ rfl] at this; exact this.hasDerivAt
  let g : Event → ℝ := fun e => deriv (fun x => Wr w.c x (S.p e)) (w.thr m)
  have fg : Fn A t g := ⟨fun e he => ContinuousAt.comp (g := fun p => deriv (fun x => Wr w.c x p) (w.thr m)) (price_cont w.c hd).continuousAt (p.c e he), p.g.map fun p => deriv (fun x => Wr w.c x p) (w.thr m)⟩
  have pt : ∀ e, e 0 = t → g e ≤ 0 ∧ w.c.eps / (1 + w.c.eps) * S.W w e ≤ S.H w e + w.thr m * g e := fun e he => by
    obtain ⟨a, b⟩ := price w.c hd (p_nonneg' (S := S) (e := e))
    refine ⟨a, ?_⟩
    have eW : S.W w e = Wr w.c (w.thr m) (S.p e) := by unfold Story.W; rw [mu e he]
    have eH : S.H w e = S.p e * (pr w.c hd).slope (S.p e) - Wr w.c (w.thr m) (S.p e) := by
      unfold Story.H Story.pull; rw [eW, mu e he, mul_comm]; rfl
    rw [eW, eH]; linarith
  refine ⟨Sum A t (fun e => S.root e * S.N e * g e), ?_, ?_, ?_⟩
  · have := Sum_nonneg (A := A) (t := t) (f := fun e => S.root e * S.N e * -g e) fun e he => mul_nonneg (mul_pos (r0 e he) (n0 e he)).le (neg_nonneg.2 (pt e he).1)
    rw [Sum_congr (g := fun e => -(S.root e * S.N e * g e)) fun e _ => by ring, Sum_neg] at this; linarith
  · rw [kp_is oJ hA hK M ht, ← Sum_mul]; refine Sum_congr fun e he => ?_
    rw [mu e he]
    have : HasDerivAt (fun m => Wr w.c (w.thr m) (S.p e)) (g e * deriv w.thr m) m := HasDerivAt.comp (h₂ := fun x => Wr w.c x (S.p e)) m (price_d w.c hd (S.p e)).hasDerivAt td
    rw [this.deriv]; ring
  · rw [← Sum_mul, ← Sum_mul, ← SFadd ((r.mul n).mul H) ((Fn.const _).mul ((r.mul n).mul fg))]
    refine SFle ((Fn.const _).mul ((r.mul n).mul W)) (((r.mul n).mul H).add ((Fn.const _).mul ((r.mul n).mul fg))) fun e he => ?_
    have := mul_le_mul_of_nonneg_left (pt e he).2 (mul_pos (r0 e he) (n0 e he)).le; linarith
/-- where the push acts somewhere on a slice, it stores something there -/
lemma stores (ht : t ∈ J) (hA : 0 < A) (M : LCC13.Motion w K J A S) {z : Event} (hz : z 0 = t) (ac : Acts w S z) : 0 < Sum A t (fun e => S.root e * S.N e * S.W w e) := by
  have r := (troot M ht).fn; have n := (tN M ht).fn; have W := fW M ht
  have r0 : ∀ e, e 0 = t → 0 < S.root e := fun e he => root_pos M (by rwa [he])
  have n0 : ∀ e, e 0 = t → 0 < S.N e := fun e he => M.N.2 e (by rwa [he])
  have W0 : ∀ e, 0 ≤ S.W w e := fun e => by rw [show S.W w e = (w.par (S.F.mu e)).W (S.p e) from (Wr_eq w _ _).symm]; exact LCC9.W_nonneg _ _
  have nn : ∀ e, e 0 = t → 0 ≤ S.root e * S.N e * S.W w e := fun e he => mul_nonneg (mul_pos (r0 e he) (n0 e he)).le (W0 e)
  refine (Sum_nonneg nn).lt_of_ne fun h => ?_
  have := Sum_zero hA ((r.mul n).mul W).c ((r.mul n).mul W).g nn h.symm z hz
  exact (mul_pos (mul_pos (r0 z hz) (n0 z hz)) ((acts_W M z).1 ac)).ne' this

/-- THE PRICE OF A PUSH, summed over a slice whose spreading does not change -/
theorem w3a (oJ : IsOpen J) (ht : t ∈ J) (hA : 0 < A) (hK : Stuff K A) (M : LCC13.Motion w K J A S) (st : D 0 S.grow (Fin.cons t 0) = 0) (L0 : w.Lam ≤ 0) {z : Event} (hz : z 0 = t) (ac : Acts w S z) :
    2 * w.thr (charge K A t S) < 3 * (charge K A t S * deriv w.thr (charge K A t S)) := by
  have G0 := w.c.hG; have pi := Real.pi_pos; have e0 := w.c.he
  have r0 : ∀ e, e 0 = t → 0 < S.root e := fun e he => root_pos M (by rwa [he])
  have n0 : ∀ e, e 0 = t → 0 < S.N e := fun e he => M.N.2 e (by rwa [he])
  have κ0 : 0 < w.c.eps / (1 + w.c.eps) := by positivity
  obtain ⟨X, z8, k1, z7⟩ := feels oJ ht hA hK M
  have z9 := stores ht hA M hz ac
  have eq := clock_eq oJ hA hK M ht (Test.const 1)
  have z1 : Sum A t (fun e => S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ (fun _ => (1 : ℝ)) e) = 0 := by
    rw [Sum_congr (g := fun _ => 0) fun e _ => by simp [D_num]]; exact integral_zero _ _
  have z2 : Sum A t (fun e => S.root e * S.F.nu e * S.Y e * 1) = 0 := by
    rw [Sum_congr (g := fun e => calm K A t S * (S.root e * S.Y e)) fun e he => by rw [nu_num oJ hA hK M ht he]; ring, Sum_mul, Y_mean oJ hA hK M ht, mul_zero]
  have z3 : Sum A t (fun e => S.root e * 1) = bulk A t S := Sum_congr fun e _ => mul_one _
  have z4 : Sum A t (fun e => S.root e * S.N e * S.H w e * 1) = Sum A t (fun e => S.root e * S.N e * S.H w e) := Sum_congr fun e _ => mul_one _
  have z5 : 0 ≤ Sum A t (fun e => S.root e * S.N e * 1 * (S.kk e - w.Lam)) := Sum_nonneg fun e he => by
    have a := kk_third M (e := e) (by rwa [he]) oJ
    have := mul_pos (r0 e he) (n0 e he)
    exact mul_nonneg (by linarith) (by nlinarith [sq_nonneg (S.grow e)])
  have z6 : 0 ≤ ∑ j, Sum A t (fun e => (K j).M (place e) * (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * 1)) := Finset.sum_nonneg fun j _ => Sum_nonneg fun e he => by
    have g1 := gam_one M (e := e) (by rwa [he]) j
    have g2 : 1 / S.gam j e ≤ 1 := by rw [div_le_one (by linarith)]; exact g1
    exact mul_nonneg (mul_nonneg (hK.pos j (place e)).1 (by linarith)) (by have := n0 (spot (S.F.v j) e) he; linarith)
  have c1 : S.c1 w t * bulk A t S = -24 * Real.pi * w.c.G * charge K A t S * (deriv w.thr (charge K A t S) * X) := by rw [← k1]; unfold Story.c1; rw [st, mu_num oJ hA hK M ht (show (Fin.cons t 0 : Event) 0 = t from rfl)]; ring
  rw [z1, z2, z3, z4, c1] at eq
  generalize charge K A t S = m at *
  generalize Sum A t (fun e => S.root e * S.N e * S.W w e) = Y at *
  generalize Sum A t (fun e => S.root e * S.N e * S.H w e) = Z at *
  have pG : 0 < 8 * Real.pi * w.c.G := by positivity
  have f : 8 * Real.pi * w.c.G * (2 * Z) ≤ 8 * Real.pi * w.c.G * (-3 * m * deriv w.thr m * X) := by
    have := mul_nonneg pG.le z6; linarith
  have f' := le_of_mul_le_mul_left f pG
  have f'' := mul_pos κ0 z9
  by_contra bad
  have := mul_nonneg (sub_nonneg.2 (not_lt.1 bad)) (neg_nonneg.2 z8)
  linarith

theorem w3 : W3 := fun k w K J A t S oJ ht hA hK M st L0 => by
  have mu : ∀ e, e 0 = t → S.F.mu e = charge K A t S := fun e he => mu_num oJ hA hK M ht he
  have a : (∃ e, e 0 = t ∧ Acts w S e) → ∀ e, e 0 = t → 2 * w.thr (S.F.mu e) < 3 * (S.F.mu e * deriv w.thr (S.F.mu e)) := fun ⟨z, hz, ac⟩ e he => by
    rw [mu e he]; exact w3a oJ ht hA hK M (st _ rfl) L0 hz ac
  refine ⟨a, fun u v u0 v0 rule pos e he ac => ?_⟩
  have h := a ⟨e, he, ac⟩ e he
  have m0 := pos e he
  have td := ((M.thr e (by rwa [he])).differentiableAt (by simp)).hasDerivAt
  generalize S.F.mu e = m at *
  have d1 := td.fun_pow 2
  have d2 : HasDerivAt (fun m => w.thr m ^ 2) v m := by
    have : HasDerivAt (fun m => u + v * m) v m := (((hasDerivAt_id m).const_mul v).const_add u).congr_deriv (by simp)
    exact this.congr_of_eventuallyEq (by filter_upwards [lt_mem_nhds m0] with x hx using rule x hx)
  have d3 := d1.unique d2
  have d4 := rule m m0
  have d0 := w.pos m
  push_cast at d3
  have := mul_lt_mul_of_pos_left h (mul_pos two_pos d0)
  nlinarith [mul_nonneg v0 m0.le]

/-- F2 IS FALSE -/
theorem not_f2 : ¬F2 := fun ⟨_, w, K, J, A, t, S, oJ, ht, hA, hK, M, all⟩ => by
  obtain ⟨e, he, z⟩ := some_rest oJ hA hK M ht
  have := (acts_W M e).1 (all e he); rw [z] at this; exact lt_irrefl _ this

/-- a world at rest does not spread -/
lemma rest_grow {u : Fin k → Space} (M : LCC13.Motion w K univ A S) (R : Rests S u) : S.grow = fun _ => 0 := by
  have h0 : ∀ (e : Event) (i j : Fin 3), D 0 (fun z => S.h z i j) e = 0 := fun e i j => by
    have d := D_line ((M.h2 (mem_univ (e 0)) i j).differentiableAt (by simp)) 0
    refine d.unique ((hasDerivAt_const (0 : ℝ) (S.h e i j)).congr_of_eventuallyEq (Eventually.of_forall fun r => ?_))
    have : (e + r • (Pi.single 0 1 : Event)) 1 = e 1 := by simp
    exact congrFun (congrFun (R.alike _ _ this).2.1 i) j
  have l0 : S.l = fun _ => 0 := funext R.helper
  have b : ∀ e, S.bend e = fun _ _ => 0 := fun e => funext fun i => funext fun j => by
    rw [bend_usual]; unfold Story.usual Story.sig LCC9.spread; rw [h0, l0]; simp [D_num]
  funext e; unfold Story.grow; rw [b]; simp [Matrix.mul_apply]

/-- F3 IS FALSE -/
theorem not_f3 : ¬F3 := fun ⟨_, w, K, A, S, u, equal, L0, hA, hK, M, R, e, ac⟩ => by
  have h := w3a (t := e 0) isOpen_univ (mem_univ _) hA hK M (by rw [rest_grow M R]; exact D_num _ _ _) L0 rfl ac
  have : w.thr = fun _ => w.thr 0 := funext fun m => equal m 0
  rw [this] at h; have := w.pos 0; simp at h; linarith
end LCC21
#print axioms LCC21.w3
#print axioms LCC21.not_f2
#print axioms LCC21.not_f3
