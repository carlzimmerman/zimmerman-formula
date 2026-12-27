import LCC18_Coer
import LCC19_Statement
import LCC19_p13A2
import LCC19_p13A5
import LCC19_p13Motion
import LCC19_p13Slip
import LCC19_p13Two6
import LCC19_p15Coer2
import LCC19_p18Coer2
/-! For the wider class of motions: what LCC18_Coer proves of a motion, changed in 1 place where the wider class asks for it. The clock's and the shape's equations have one sign on a slice within the limits, as in LCC15: the wave does not stand in either. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC18
open LCC15 hiding H_lane LN_pos LP La_r La_sq Lb Lb_pos Lr Lr_pos coer_clock coer_shape flat_H q_diag root_flat th_N th_q th_root
open LCC1 LCC2 LCC3
open LCC13
open LCC9 (Glued cube spread)
open LCC10 (Shape Real3 qi up ga L3 Fl sD)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
namespace Coer
open LCC18.Coer hiding drift_at exp_LB long_flat rat sum_slope tLB tLb tLr tLz vol
open LCC15.Coer hiding fmom tLa
open LCC19.Coer
/-- r b^3 and b / r go round without jumps -/
lemma vol (oJ : IsOpen J) (M : Motion w K J A S) (ht : t ∈ J) : (Continuous fun x => Lr S t x * Lb S t x ^ 3) ∧ Function.Periodic (fun x => Lr S t x * Lb S t x ^ 3) A ∧ ∀ x, 0 < Lr S t x * Lb S t x ^ 3 := by
  have r := tLr oJ M ht; have b := tLb oJ M ht
  exact ⟨r.cont.mul (b.cont.pow 3), fun x => by simp only [r.p x, b.p x], fun x => mul_pos (Lr_pos M ht x) (pow_pos (Lb_pos M ht x) 3)⟩
lemma rat (oJ : IsOpen J) (M : Motion w K J A S) (ht : t ∈ J) : (Continuous fun x => Lb S t x / Lr S t x) ∧ Function.Periodic (fun x => Lb S t x / Lr S t x) A ∧ ∀ x, 0 < Lb S t x / Lr S t x := by
  have r := tLr oJ M ht; have b := tLb oJ M ht
  exact ⟨b.cont.div r.cont fun x => (Lr_pos M ht x).ne', fun x => by simp only [r.p x, b.p x], fun x => div_pos (Lb_pos M ht x) (Lr_pos M ht x)⟩
/-- summed with a weight told by the height -/
lemma sum_slope (hA : 0 < A) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J) {f f' : ℝ → ℝ} (h : Tst A f f') {g : Event → ℝ} (hg : Fn A t g) (lg : ∀ e, e 0 = t → g e = g (lane e)) :
    LCC13.Sum A t (fun e => S.root e * (g e * bil (S.q e) (fun i => D i.succ (fun e => f (e 1)) e) fun i => D i.succ (fun e => f (e 1)) e)) = A ^ 2 * Rd A fun x => Lb S t x / Lr S t x * g (pt t x) * f' x ^ 2 := by
  obtain ⟨h1, h2, _⟩ := lift_test (t := t) h
  have c : Fn A t fun e : Event => f' (e 1) := by have := h1.dfn 1; rwa [funext h2] at this
  rw [Sum_congr (g := fun e => S.root e * (g e * (S.q e 0 0 * f' (e 1) ^ 2))) fun e _ => by rw [slope_sq h e],
    Sum_flat hA (fun e he => by rw [th_root F e (he ▸ ht), lg e he, show S.q e 0 0 = S.q (lane e) 0 0 from th_q F 0 0 e (he ▸ ht)]; rfl) ((troot M ht).fn.mul (hg.mul ((tq M ht 0 0).fn.mul (c.pow 2)))).c]
  congr 1; refine Rd_congr fun x => ?_
  have b0 := Lb_pos M ht x; have r0 := Lr_pos M ht x
  rw [root_flat M F ht, q_diag M F (e := pt t x) ht, ← La_sq M ht, La_r M ht]
  simp only [ite_true, Matrix.cons_val_zero, pt1]; field_simp
/-- a slice's length, told by the height -/
lemma long_flat (hA : 0 < A) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J) {C : ℝ} (L : Long A t C S) {f f' : ℝ → ℝ} (h : Tst A f f') (z : Rd A (fun x => Lr S t x * Lb S t x ^ 3 * f x) = 0) :
    Rd A (fun x => Lr S t x * Lb S t x ^ 3 * f x ^ 2) ≤ C ^ 2 * Rd A fun x => Lb S t x / Lr S t x * f' x ^ 2 := by
  have h1 := (lift_test (t := t) h).1
  have a1 : LCC13.Sum A t (fun e => S.root e * f (e 1)) = A ^ 2 * Rd A fun x => Lr S t x * Lb S t x ^ 3 * f x := by
    rw [Sum_flat hA (fun e he => by rw [th_root F e (he ▸ ht)]; rfl) ((troot M ht).fn.mul h1.fn).c]
    congr 1; exact Rd_congr fun x => by rw [root_flat M F ht]; rfl
  have a2 : LCC13.Sum A t (fun e => S.root e * f (e 1) ^ 2) = A ^ 2 * Rd A fun x => Lr S t x * Lb S t x ^ 3 * f x ^ 2 := by
    rw [Sum_flat hA (fun e he => by rw [th_root F e (he ▸ ht)]; rfl) ((troot M ht).fn.mul (h1.fn.pow 2)).c]
    congr 1; exact Rd_congr fun x => by rw [root_flat M F ht]; rfl
  have a3 := sum_slope hA M F ht h (Fn.const (t := t) 1) fun _ _ => rfl
  simp only [one_mul, mul_one] at a3
  have l : LCC13.Sum A t (fun e => S.root e * f (e 1) ^ 2) ≤ C ^ 2 * LCC13.Sum A t fun e => S.root e * bil (S.q e) (fun i => D i.succ (fun e => f (e 1)) e) (fun i => D i.succ (fun e => f (e 1)) e) :=
    L (fun e => f (e 1)) h1.c1 h1.glue (a1.trans (by rw [z, mul_zero]))
  rw [a2, a3] at l
  exact le_of_mul_le_mul_left (by linarith) (by positivity : 0 < A ^ 2)
end Coer
open LCC18.Coer hiding drift_at exp_LB long_flat rat sum_slope tLB tLb tLr tLz vol
open LCC19.Coer
open LCC15.Coer hiding fmom tLa
section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J)
include oJ hA hK M F ht
theorem coer_clock {lo hi d C : ℝ} (R : Reach w K A t S lo hi d C) : CoerN A w.c.G (Lr S t) (Lb S t) (LN S t) (LY S t) (S.c1 w t) (S.F.nu (pt t 0)) := by
  obtain ⟨⟨l0, rate⟩, dep, grows, long, thin⟩ := R
  have G0 := w.c.hG; have pi := Real.pi_pos
  obtain ⟨v1, v2, v3⟩ := vol oJ M ht
  obtain ⟨p1, p2, p3⟩ := rat oJ M ht
  have n := tst_of (tN M ht); have y := tst_of (tY M ht)
  have r := rate (pt t 0) rfl
  have hi0 : 0 < hi := l0.trans_le (r.1.trans r.2)
  have m0 : 0 < mass K A t S := by
    have : 0 ≤ 9 * Real.pi * w.c.G * calm K A t S ^ 2 * hi * (C * d) ^ 2 := by positivity
    exact (pos_iff_pos_of_mul_pos (this.trans_lt thin)).1 (by positivity)
  have low := c1_low oJ hA hK M ht l0 (fun e he => (rate e he).1) grows
  have be := grows (Fin.cons t 0) rfl
  have c1l : 8 * Real.pi * w.c.G * lo * mass K A t S ≤ S.c1 w t := by
    have := mul_nonneg l0.le (by linarith : 0 ≤ 2 * S.grow (Fin.cons t 0) ^ 2 / 3 - 2 * w.Lam); linarith
  rw [nu_num oJ hA hK M ht (e := pt t 0) rfl]
  exact clock_core hA v1 p1 n.cont y.cont v2 p2 v3 p3 l0 (fun x => (rate (pt t x) rfl).1) (fun x => (rate (pt t x) rfl).2) (fun x => Y_le oJ hA hK M ht dep (e := pt t x) rfl)
    (fun f f' h z => long_flat hA M F ht long h z) ((by positivity : 0 < 8 * Real.pi * w.c.G * lo * mass K A t S).trans_le c1l) (by
      have a := mul_lt_mul_of_pos_left thin (by positivity : 0 < 64 * Real.pi * w.c.G)
      have a' := mul_le_mul_of_nonneg_left c1l (by positivity : 0 ≤ 8 * lo ^ 2)
      linarith)
theorem coer_shape {lo hi d C : ℝ} (R : Reach w K A t S lo hi d C) (Sh : Shallow w K A t S lo hi d) :
    CoerB A w.c.G (Lr S t) (Lb S t) (LN S t) (LY S t) (fun x => Hs w.c (w.thr (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2)) (Lk S t ^ 2 / 3 - w.Lam) (S.c1 w t) (S.F.nu (pt t 0)) := by
  obtain ⟨⟨l0, rate⟩, dep, grows, -, -⟩ := R
  obtain ⟨e1, hl, dl, thin⟩ := Sh
  have G0 := w.c.hG; have pi := Real.pi_pos
  obtain ⟨v1, v2, v3⟩ := vol oJ M ht
  obtain ⟨p1, p2, p3⟩ := rat oJ M ht
  have n := tst_of (tN M ht); have y := tst_of (tY M ht)
  have H := fH (w := w) M ht
  have low := c1_low oJ hA hK M ht l0 (fun e he => (rate e he).1) grows
  have be : 3 * w.Lam ≤ Lk S t ^ 2 := grows (pt t 0) rfl
  rw [← pt_zero, show S.grow (pt t 0) = Lk S t from rfl] at low
  have nu0 := calm_nonneg hA hK M ht
  have d0 : 0 ≤ d := by have := dep (pt t 0) (pt t 0) rfl rfl; linarith
  rw [nu_num oJ hA hK M ht (e := pt t 0) rfl]
  set B := 128 * d ^ 2 * (w.c.a0 * w.thr (charge K A t S)) ^ 2 / lo + 64 * Real.pi * w.c.G * calm K A t S * d with hB
  have B0 : 0 ≤ B := by positivity
  set q := 48 * Real.pi * w.c.G * lo * mass K A t S - 144 * Real.pi * w.c.G * calm K A t S * d with hq
  have qB : 2 * B < q := by
    have a := mul_lt_mul_of_pos_left thin (by positivity : 0 < 16 * Real.pi * w.c.G)
    have x : 16 * Real.pi * w.c.G * (16 * (w.c.a0 * w.thr (charge K A t S) * d) ^ 2 / (Real.pi * w.c.G * lo)) = 2 * (128 * d ^ 2 * (w.c.a0 * w.thr (charge K A t S)) ^ 2 / lo) := by field_simp; ring
    rw [mul_add, x] at a; rw [hB, hq]; linarith
  have fHx : (fun x => Hs w.c (w.thr (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2)) = fun x => S.H w (pt t x) := funext fun x => (flat_H oJ hA hK M F ht x).symm
  rw [fHx]
  obtain ⟨c0, c00, h⟩ := shape_core hA (v := fun x => Lr S t x * Lb S t x ^ 3) (p := fun x => Lb S t x / Lr S t x) (N := LN S t) (H := fun x => S.H w (pt t x))
    (R := fun x => -8 * (Lk S t ^ 2 / 3 - w.Lam) * LN S t x + 6 * S.c1 w t - 144 * Real.pi * w.c.G * calm K A t S * LY S t x) (g := 64 * Real.pi * w.c.G) (B := 2 * B) (q := q)
    v1 p1 n.cont (Fn_rd H) (by have a : Continuous (LN S t) := n.cont; have b : Continuous (LY S t) := y.cont; fun_prop) v2 p2 n.p (go_round H.g t) v3 p3 (fun x => LN_pos M ht x) (by positivity) (by positivity)
    (fun τ τ' h => by
      have T := (lift_test (t := t) h).1
      have wg := weigh oJ hA hK M ht l0 (fun e he => (rate e he).1) dep e1 dl T
      have i5 : LCC13.Sum A t (fun e => S.root e * S.N e * S.H w e * τ (e 1) ^ 2) ≤ LCC13.Sum A t (fun e => S.root e * (S.N e * S.p e * S.pull w e * τ (e 1) ^ 2)) := by
        have r := (troot M ht).fn; have n := (tN M ht).fn
        refine SFle (((r.mul n).mul H).mul (T.fn.pow 2)) (r.mul (((n.mul (fp M ht)).mul (fpull M ht)).mul (T.fn.pow 2))) fun e he => ?_
        have := mul_le_mul_of_nonneg_left (H_le (S := S) (w := w) (e := e)) (mul_nonneg (mul_nonneg (root_pos M (he ▸ ht)).le (l0.le.trans (rate e he).1)) (sq_nonneg (τ (e 1))))
        linarith
      rw [sum_slope hA M F ht h (tN M ht).fn fun e he => th_N F e (he ▸ ht)] at wg
      have a1 : LCC13.Sum A t (fun e => S.root e * S.N e * S.H w e * τ (e 1) ^ 2) = A ^ 2 * Rd A fun x => Lr S t x * Lb S t x ^ 3 * LN S t x * S.H w (pt t x) * τ x ^ 2 := by
        rw [Sum_flat hA (fun e he => by rw [th_root F e (he ▸ ht), th_N F e (he ▸ ht), H_lane oJ hA hK M F ht he]; rfl) ((((troot M ht).fn.mul (tN M ht).fn).mul H).mul (T.fn.pow 2)).c]
        congr 1; exact Rd_congr fun x => by rw [root_flat M F ht]; rfl
      have a2 : LCC13.Sum A t (fun e => S.root e * τ (e 1) ^ 2) = A ^ 2 * Rd A fun x => Lr S t x * Lb S t x ^ 3 * τ x ^ 2 := by
        rw [Sum_flat hA (fun e he => by rw [th_root F e (he ▸ ht)]; rfl) ((troot M ht).fn.mul (T.fn.pow 2)).c]
        congr 1; exact Rd_congr fun x => by rw [root_flat M F ht]; rfl
      rw [a2] at wg; rw [a1] at i5
      have i6 := mul_le_mul_of_nonneg_left i5 (by positivity : 0 ≤ 32 * Real.pi * w.c.G)
      refine le_of_mul_le_mul_left ?_ (by positivity : 0 < A ^ 2)
      change A ^ 2 * _ ≤ A ^ 2 * (4 * Rd A (fun x => Lb S t x / Lr S t x * S.N (pt t x) * τ' x ^ 2) + _)
      linarith)
    (fun x => by
      have a := rate (pt t x) rfl
      have b := mul_le_mul_of_nonneg_left (a.2) (by linarith : 0 ≤ 8 * (Lk S t ^ 2 / 3 - w.Lam))
      have c := mul_le_mul_of_nonneg_left hl (by linarith : 0 ≤ 4 * (Lk S t ^ 2 / 3 - w.Lam))
      have e := mul_le_mul_of_nonneg_left (abs_le.1 (Y_le oJ hA hK M ht dep (e := pt t x) rfl)).2 (by positivity : 0 ≤ 144 * Real.pi * w.c.G * calm K A t S)
      change _ ≤ -8 * (Lk S t ^ 2 / 3 - w.Lam) * S.N (pt t x) + 6 * S.c1 w t - 144 * Real.pi * w.c.G * calm K A t S * S.Y (pt t x)
      rw [hq]; linarith) qB
  refine ⟨c0, c00, fun τ τ' hτ => (h τ τ' hτ).trans (le_of_eq ?_)⟩
  congr 1
  · congr 1; exact Rd_congr fun x => by ring
  · exact Rd_congr fun x => by ring
end eqs
end LCC19
