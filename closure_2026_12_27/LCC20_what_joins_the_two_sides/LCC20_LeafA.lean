import LCC13_A2
import LCC19_p13Eqs3
import LCC20_Statement
/-! ONE SLICE ALONE. LCC19's proof that the state of a slice fixes clock and push (LCC19_p13A2, A3, A4, Once) uses of a motion only what holds on that slice. Here this is written down (`Leaf`), so that the proof serves also for the values that a world comes to from one side of a moment, where no motion is at hand. In the clock's equation a number stands (`clock`) where the motion had the slope in time of the spreading. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
namespace L
open LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump tN th
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {A : ℝ} {S S' : Story k} {t : ℝ}

/-- WHAT HOLDS ON THE SLICE t: how smooth, how glued; the numbers of the slice; and the equations of the push, of the calm charge, of the energy and of the clock's rate, each for all tests -/
structure Leaf (w : Law) (K : Fin k → Kind) (A t : ℝ) (S : Story k) : Prop where
  N1 : Test A t S.N
  N0 : ∀ e, e 0 = t → 0 < S.N e
  h1 : ∀ i j, Test A t fun e => S.h e i j
  h0 : ∀ e, e 0 = t → Real3 (S.h e)
  gss : ∀ e (i j : Fin 3), S.F.g e i.succ j.succ = S.h e i j
  Y1 : Test A t S.Y
  nuF : Fn A t S.F.nu
  PF : ∀ i, Fn A t fun e => S.F.P e i
  pF : Fn A t S.p
  WF : Fn A t (S.W w)
  pullF : Fn A t (S.pull w)
  mbF : ∀ i j, Fn A t fun e => S.mb e i j
  gamF : ∀ j, Continuous fun x : Fin 3 → ℝ => S.gam j (Fin.cons t x)
  spotF : ∀ j (f : Event → ℝ), Fn A t f → Fn A t fun e => f (spot (S.F.v j) e)
  own0 : ∀ j e, e 0 = t → 0 < S.own j e
  bs : ∀ e, e 0 = t → ∀ i j, S.bend e i j = S.bend e j i
  thr : ∀ e, e 0 = t → ContDiffAt ℝ 1 w.thr (S.F.mu e)
  nu : ∀ e, e 0 = t → S.F.nu e = calm K A t S
  mu : ∀ e, e 0 = t → S.F.mu e = charge K A t S
  grow : ∀ e, e 0 = t → S.grow e = S.grow (Fin.cons t 0)
  kp : ∀ e, e 0 = t → S.kp e = S.kp (Fin.cons t 0)
  push : ∀ e, e 0 = t → ∀ i : Fin 3, D i.succ S.Y e = S.N e * (S.pull w e / S.p e * ∑ l, S.h e i l * S.F.P e l)
  charge : ∀ φ : Event → ℝ, Test A t φ → Sum A t (fun e => S.root e * (∑ i, S.F.P e i * D i.succ φ e + S.F.nu e * φ e)) = ∑ j, Sum A t fun e => (K j).m (place e) * (K j).f * φ (spot (S.F.v j) e)
  energy : ∀ φ : Event → ℝ, Test A t φ → Sum A t (fun e => S.root e * (φ e * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ φ e * Fl (S.q e) (sD S.h e) i))
      = Sum A t (fun e => S.root e * φ e * (S.kk e - S.grow e ^ 2 + 2 * w.Lam + 16 * Real.pi * w.c.G * S.W w e))
        + 16 * Real.pi * w.c.G * ∑ j, Sum A t fun e => (K j).M (place e) * S.gam j e * φ (spot (S.F.v j) e)
  mean : Sum A t (fun e => S.root e * S.Y e) = 0
  heed : S.kp (Fin.cons t 0) * bulk A t S = Sum A t fun e => S.root e * S.N e * deriv (fun m => Wr w.c (w.thr m) (S.p e)) (S.F.mu e)
  clock : ∃ c : ℝ, ∀ ψ : Event → ℝ, Test A t ψ →
    c * Sum A t (fun e => S.root e * ψ e) - 2 * Sum A t (fun e => S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ ψ e)
      - 2 * Sum A t (fun e => S.root e * S.N e * ψ e * (S.kk e - w.Lam))
      - 8 * Real.pi * w.c.G * ∑ j, Sum A t (fun e => (K j).M (place e) * (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * ψ (spot (S.F.v j) e)))
      - 24 * Real.pi * w.c.G * Sum A t (fun e => S.root e * S.F.nu e * S.Y e * ψ e)
      = 16 * Real.pi * w.c.G * Sum A t fun e => S.root e * S.N e * S.H w e * ψ e
/-- the clock's equation with its number c -/
def Clock (w : Law) (K : Fin k → Kind) (A t : ℝ) (S : Story k) (c : ℝ) : Prop := ∀ ψ : Event → ℝ, Test A t ψ →
    c * Sum A t (fun e => S.root e * ψ e) - 2 * Sum A t (fun e => S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ ψ e)
      - 2 * Sum A t (fun e => S.root e * S.N e * ψ e * (S.kk e - w.Lam))
      - 8 * Real.pi * w.c.G * ∑ j, Sum A t (fun e => (K j).M (place e) * (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * ψ (spot (S.F.v j) e)))
      - 24 * Real.pi * w.c.G * Sum A t (fun e => S.root e * S.F.nu e * S.Y e * ψ e)
      = 16 * Real.pi * w.c.G * Sum A t fun e => S.root e * S.N e * S.H w e * ψ e

section atoms
variable (M : Leaf w K A t S)
include M
lemma tN : Test A t S.N := M.N1
lemma th (i j : Fin 3) : Test A t fun e => S.h e i j := M.h1 i j
lemma glueh : Glued A S.h := fun e m => by funext i j; exact (M.h1 i j).glue e m
lemma root_pos {e : Event} (he : e 0 = t) : 0 < S.root e := Real.sqrt_pos.2 (real_det (M.h0 e he))
lemma troot : Test A t S.root := ⟨fun e he => cd_root (fun i j => (M.h1 i j).c1 e he) (real_det (M.h0 e he)), (glueh M).map fun h => √(Matrix.of h).det⟩
lemma tq (i j : Fin 3) : Test A t fun e => S.q e i j := ⟨fun e he => cd_qi (fun i j => (M.h1 i j).c1 e he) (real_det (M.h0 e he)) i j, (glueh M).map fun h => qi h i j⟩
lemma tgrow : Fn A t S.grow := by
  have : S.grow = fun e => ∑ i, S.mb e i i := rfl
  rw [this]; exact Fn.fin fun i => M.mbF i i
lemma tkk : Fn A t S.kk := by
  have : S.kk = fun e => ∑ i, ∑ j, S.mb e i j * S.mb e j i := rfl
  rw [this]; exact Fn.fin fun i => Fn.fin fun j => (M.mbF i j).mul (M.mbF j i)
lemma tY : Test A t S.Y := M.Y1
lemma tnu : Fn A t S.F.nu := M.nuF
lemma fP (i : Fin 3) : Fn A t fun e => S.F.P e i := M.PF i
lemma fp : Fn A t S.p := M.pF
lemma fW : Fn A t (S.W w) := M.WF
lemma fpull : Fn A t (S.pull w) := M.pullF
lemma fH : Fn A t (S.H w) := ((fpull M).mul (fp M)).sub (fW M)
lemma fspot (j : Fin k) {f : Event → ℝ} (h : Fn A t f) : Fn A t fun e => f (spot (S.F.v j) e) := M.spotF j f h
end atoms
/-- it is enough to know the terms along the slice -/
lemma Sum_le' {f g : Event → ℝ} (hf : Continuous fun x : Fin 3 → ℝ => f (Fin.cons t x)) (hg : Continuous fun x : Fin 3 → ℝ => g (Fin.cons t x)) (h : ∀ e, e 0 = t → f e ≤ g e) : Sum A t f ≤ Sum A t g :=
  setIntegral_mono (hf.continuousOn.integrableOn_compact (LCC9.cube_compact A)) (hg.continuousOn.integrableOn_compact (LCC9.cube_compact A)) fun x => h (Fin.cons t x) rfl
/-! ### at a point -/
section point
variable (M : Leaf w K A t S) {e : Event} (he : e 0 = t)
include M he
omit he in
lemma len_p : len (S.F.g e) (S.F.P e) = S.p e := by
  unfold len Story.p LCC13.sq; simp only [M.gss]
lemma kk_third : S.grow e ^ 2 / 3 ≤ S.kk e := by rw [grow_tr]; exact third (M.h0 e he) fun i j => M.bs e he i j
/-- gamma knows the speed alone -/
lemma own_is (j : Fin k) : S.own j e = S.N (spot (S.F.v j) e) * √(1 - bil (S.h (spot (S.F.v j) e)) (S.speed j e) (S.speed j e)) := by
  have n : 0 < S.N (spot (S.F.v j) e) := M.N0 _ he
  unfold Story.own; rw [sq_dash n.ne', show ∀ a b : ℝ, a ^ 2 - a ^ 2 * b = a ^ 2 * (1 - b) from fun a b => by ring, Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq n.le]
lemma gam_is (j : Fin k) : S.gam j e = 1 / √(1 - bil (S.h (spot (S.F.v j) e)) (S.speed j e) (S.speed j e)) := by
  have n : 0 < S.N (spot (S.F.v j) e) := M.N0 _ he
  have o := M.own0 j e he
  unfold Story.gam; rw [own_is M he j] at o ⊢
  have := (pos_iff_pos_of_mul_pos o).1 n
  field_simp
lemma slow_is (j : Fin k) : 0 < 1 - bil (S.h (spot (S.F.v j) e)) (S.speed j e) (S.speed j e) := by
  have o := M.own0 j e he
  rw [own_is M he j] at o
  exact Real.sqrt_pos.1 ((pos_iff_pos_of_mul_pos o).1 (M.N0 _ he))
lemma gam_one (j : Fin k) : 1 ≤ S.gam j e := by
  have s := slow_is M he j
  rw [gam_is M he j, le_div_iff₀ (Real.sqrt_pos.2 s), one_mul]
  have := bil_nonneg (M.h0 (spot (S.F.v j) e) he) (S.speed j e)
  exact Real.sqrt_le_one.2 (by linarith)
end point
/-! ### numbers of the slice -/
section nums
variable (hA : 0 < A) (hK : Stuff K A) (M : Leaf w K A t S)
include M hA
lemma bulk_pos : 0 < bulk A t S := Sum_pos hA (troot M).cs (troot M).glue fun _ he => root_pos M he
omit hA in
lemma nu_num {e : Event} (he : e 0 = t) : S.F.nu e = calm K A t S := M.nu e he
omit hA in
lemma mu_num {e : Event} (he : e 0 = t) : S.F.mu e = charge K A t S := M.mu e he
omit hA in
lemma grow_num {e : Event} (he : e 0 = t) : S.grow e = S.grow (Fin.cons t 0) := M.grow e he
omit hA in
lemma kp_num {e : Event} (he : e 0 = t) : S.kp e = S.kp (Fin.cons t 0) := M.kp e he
include hK in
lemma calm_nonneg : 0 ≤ calm K A t S :=
  div_nonneg (Finset.sum_nonneg fun j _ => Sum_nonneg (f := fun e => (K j).m (place e) * (K j).f) fun _ _ => (hK.pos j _).2) (bulk_pos hA M).le
/-- |Y| is at most the depth -/
lemma Y_le {d : ℝ} (dep : ∀ e e', e 0 = t → e' 0 = t → S.Y e - S.Y e' ≤ d) {e : Event} (he : e 0 = t) : |S.Y e| ≤ d := by
  have b := bulk_pos hA M
  have r := (troot M).fn; have y := (tY M).fn
  have m := M.mean
  have r0 : ∀ e, e 0 = t → 0 ≤ S.root e := fun e he => (root_pos M he).le
  have f : ∀ x : ℝ, Sum A t (fun z => S.root z * (x - S.Y z)) = x * bulk A t S := fun x => by
    rw [Sum_congr (g := fun z => x * S.root z - S.root z * S.Y z) fun z _ => by ring, SFsub (by fn) (by fn), Sum_mul, m, sub_zero]; rfl
  have dd : Sum A t (fun z => d * S.root z) = d * bulk A t S := Sum_mul _ _
  have u : S.Y e * bulk A t S ≤ d * bulk A t S := by
    rw [← f, ← dd]; exact SFle (by fn) (by fn) fun z hz => by nlinarith [mul_le_mul_of_nonneg_left (dep e z he hz) (r0 z hz)]
  have l : -d * bulk A t S ≤ S.Y e * bulk A t S := by
    rw [neg_mul, ← dd, ← Sum_neg, ← f]; exact SFle (by fn) (by fn) fun z hz => by nlinarith [mul_le_mul_of_nonneg_left (dep z e hz he) (r0 z hz)]
  exact abs_le.2 ⟨le_of_mul_le_mul_right l b, le_of_mul_le_mul_right u b⟩
include hK in
/-- THE NUMBER c1 FROM BELOW -/
theorem c1_low {c lo : ℝ} (C : Clock w K A t S c) (l0 : 0 < lo) (rate : ∀ e, e 0 = t → lo ≤ S.N e) (grows : ∀ e, e 0 = t → 3 * w.Lam ≤ S.grow e ^ 2) :
    lo * (2 * S.grow (Fin.cons t 0) ^ 2 / 3 - 2 * w.Lam + 8 * Real.pi * w.c.G * mass K A t S) ≤ c := by
  have b := bulk_pos hA M
  have G0 := w.c.hG; have pi := Real.pi_pos
  have r := (troot M).fn; have n := (tN M).fn; have q := tkk M; have y := (tY M).fn; have nu := tnu M; have H := fH M
  have r0 : ∀ e, e 0 = t → 0 ≤ S.root e := fun e he => (root_pos M he).le
  have eq := C _ (Test.const 1)
  have z1 : Sum A t (fun e => S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ (fun _ => (1 : ℝ)) e) = 0 := by
    rw [Sum_congr (g := fun _ => 0) fun e _ => by simp [D_num]]; exact integral_zero _ _
  have z2 : Sum A t (fun e => S.root e * S.F.nu e * S.Y e * 1) = 0 := by
    rw [Sum_congr (g := fun e => calm K A t S * (S.root e * S.Y e)) fun e he => by rw [nu_num M he]; ring, Sum_mul, M.mean, mul_zero]
  have z3 : Sum A t (fun e => S.root e * 1) = bulk A t S := Sum_congr fun e _ => mul_one _
  have z4 : 0 ≤ Sum A t (fun e => S.root e * S.N e * S.H w e * 1) := Sum_nonneg fun e he => by
    have := r0 e he; have := l0.le.trans (rate e he); have := H_nonneg (S := S) (w := w) (e := e); positivity
  set be := 2 * S.grow (Fin.cons t 0) ^ 2 / 3 - 2 * w.Lam with hbe
  have be0 : 0 ≤ be := by have := grows (Fin.cons t 0) rfl; linarith
  have z5 : lo * be * bulk A t S ≤ 2 * Sum A t (fun e => S.root e * S.N e * 1 * (S.kk e - w.Lam)) := by
    have : lo * be / 2 * bulk A t S ≤ Sum A t (fun e => S.root e * S.N e * 1 * (S.kk e - w.Lam)) := by
      refine (Sum_mul (A := A) (t := t) (lo * be / 2) S.root).symm.trans_le (SFle (by fn) (by fn) fun e he => ?_)
      have a := kk_third M (e := e) he
      rw [grow_num M he] at a
      have b1 : lo * (be / 2) ≤ S.N e * (S.kk e - w.Lam) := mul_le_mul (rate e he) (by linarith) (by linarith) (l0.le.trans (rate e he))
      have := mul_le_mul_of_nonneg_left b1 (r0 e he); linarith
    linarith
  have z6 : lo * (mass K A t S * bulk A t S) ≤ ∑ j, Sum A t (fun e => (K j).M (place e) * (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * 1)) := by
    have : mass K A t S * bulk A t S = ∑ j, Sum A t fun e => (K j).M (place e) := div_mul_cancel₀ _ b.ne'
    rw [this, Finset.mul_sum]
    refine Finset.sum_le_sum fun j _ => ?_
    have g := M.gamF j; have m := fM hK t j; have ns := fspot M j n
    have gi : Continuous fun x : Fin 3 → ℝ => 1 / S.gam j (Fin.cons t x) := continuous_const.div g fun x => by have := gam_one M (e := Fin.cons t x) rfl j; linarith
    have m' : Continuous fun x : Fin 3 → ℝ => (K j).M (place (Fin.cons t x)) := m.c.cont
    have ns' : Continuous fun x : Fin 3 → ℝ => S.N (spot (S.F.v j) (Fin.cons t x)) := ns.c.cont
    rw [← Sum_mul]
    refine Sum_le' (continuous_const.mul m') ((m'.mul ((continuous_const.mul g).sub gi)).mul (ns'.mul continuous_const)) fun e he => ?_
    have g1 := gam_one M (e := e) he j
    have g2 : 1 / S.gam j e ≤ 1 := by rw [div_le_one (by linarith)]; exact g1
    have m0 := (hK.pos j (place e)).1
    have : lo * 1 ≤ S.N (spot (S.F.v j) e) * (2 * S.gam j e - 1 / S.gam j e) := mul_le_mul (rate _ he) (by linarith) zero_le_one (l0.le.trans (rate _ he))
    have := mul_le_mul_of_nonneg_left this m0; linarith
  rw [z1, z2, z3] at eq
  refine le_of_mul_le_mul_right ?_ b
  have k1 := mul_le_mul_of_nonneg_left z6 (by positivity : 0 ≤ 8 * Real.pi * w.c.G)
  have k2 := mul_nonneg (by positivity : 0 ≤ 16 * Real.pi * w.c.G) z4
  linarith
end nums
end L
end LCC20
