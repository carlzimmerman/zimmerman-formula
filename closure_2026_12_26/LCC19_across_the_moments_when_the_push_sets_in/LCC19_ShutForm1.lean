import LCC19_p18Coer
/-! THE TWO PARTS OF THE SHAPE'S ESTIMATE ON ONE SLICE (LCC19_p18Coer), each by itself: what the push takes, weighed against slopes and mass, and what is left below; and the clock's number from below. In numbers that may be chosen afterwards, alike for many slices. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC18
open LCC15 hiding H_lane LN_pos LP La_r La_sq Lb Lb_pos Lr Lr_pos coer_clock coer_shape flat_H q_diag root_flat th_N th_q th_root
open LCC1 LCC2 LCC3
open LCC13
open LCC9 (Glued cube spread)
open LCC10 (Shape Real3 qi up ga L3 Fl sD)
open LCC18.Coer hiding drift_at exp_LB long_flat rat sum_slope tLB tLb tLr tLz vol
open LCC19.Coer
open LCC15.Coer hiding fmom tLa
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J)
include oJ hA hK M F ht
/-- what the push takes of the shape's equation -/
theorem weigh_flat {lo d : ℝ} (l0 : 0 < lo) (rate : ∀ e, e 0 = t → lo ≤ S.N e) (dep : ∀ e e', e 0 = t → e' 0 = t → S.Y e - S.Y e' ≤ d) (e1 : w.c.eps ≤ 1) (dl : 8 * d ≤ lo) {τ τ' : ℝ → ℝ} (h : Tst A τ τ') :
    64 * Real.pi * w.c.G * Rd A (fun x => Lr S t x * Lb S t x ^ 3 * LN S t x * S.H w (pt t x) * τ x ^ 2) ≤ 4 * Rd A (fun x => Lb S t x / Lr S t x * LN S t x * τ' x ^ 2)
      + 2 * (128 * d ^ 2 * (w.c.a0 * w.thr (charge K A t S)) ^ 2 / lo + 64 * Real.pi * w.c.G * calm K A t S * d) * Rd A fun x => Lr S t x * Lb S t x ^ 3 * τ x ^ 2 := by
  have G0 := w.c.hG; have pi := Real.pi_pos
  have H := fH (w := w) M ht
  have T := (lift_test (t := t) h).1
  have wg := weigh oJ hA hK M ht l0 rate dep e1 dl T
  have i5 : LCC13.Sum A t (fun e => S.root e * S.N e * S.H w e * τ (e 1) ^ 2) ≤ LCC13.Sum A t (fun e => S.root e * (S.N e * S.p e * S.pull w e * τ (e 1) ^ 2)) := by
    have r := (troot M ht).fn; have n := (tN M ht).fn
    refine SFle (((r.mul n).mul H).mul (T.fn.pow 2)) (r.mul (((n.mul (fp M ht)).mul (fpull M ht)).mul (T.fn.pow 2))) fun e he => ?_
    have := mul_le_mul_of_nonneg_left (H_le (S := S) (w := w) (e := e)) (mul_nonneg (mul_nonneg (root_pos M (he ▸ ht)).le (l0.le.trans (rate e he))) (sq_nonneg (τ (e 1))))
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
  linarith
omit F in
/-- what is left of it is at least this -/
theorem rest_low {lo hi d : ℝ} (l0 : 0 < lo) (rate : ∀ e, e 0 = t → lo ≤ S.N e ∧ S.N e ≤ hi) (dep : ∀ e e', e 0 = t → e' 0 = t → S.Y e - S.Y e' ≤ d) (grows : ∀ e, e 0 = t → 3 * w.Lam ≤ S.grow e ^ 2) (hl : 2 * hi ≤ 3 * lo) (x : ℝ) :
    48 * Real.pi * w.c.G * lo * mass K A t S - 144 * Real.pi * w.c.G * calm K A t S * d ≤ -8 * (Lk S t ^ 2 / 3 - w.Lam) * LN S t x + 6 * S.c1 w t - 144 * Real.pi * w.c.G * calm K A t S * LY S t x := by
  have G0 := w.c.hG; have pi := Real.pi_pos
  have low := c1_low oJ hA hK M ht l0 (fun e he => (rate e he).1) grows
  have be : 3 * w.Lam ≤ Lk S t ^ 2 := grows (pt t 0) rfl
  rw [← pt_zero, show S.grow (pt t 0) = Lk S t from rfl] at low
  have nu0 := calm_nonneg hA hK M ht
  have a := rate (pt t x) rfl
  have b := mul_le_mul_of_nonneg_left (a.2) (by linarith : 0 ≤ 8 * (Lk S t ^ 2 / 3 - w.Lam))
  have c := mul_le_mul_of_nonneg_left hl (by linarith : 0 ≤ 4 * (Lk S t ^ 2 / 3 - w.Lam))
  have e := mul_le_mul_of_nonneg_left (abs_le.1 (Y_le oJ hA hK M ht dep (e := pt t x) rfl)).2 (by positivity : 0 ≤ 144 * Real.pi * w.c.G * calm K A t S)
  change _ ≤ -8 * (Lk S t ^ 2 / 3 - w.Lam) * S.N (pt t x) + 6 * S.c1 w t - 144 * Real.pi * w.c.G * calm K A t S * S.Y (pt t x)
  linarith
omit F in
/-- the clock's number is at least this -/
theorem clock_low {lo : ℝ} (l0 : 0 < lo) (rate : ∀ e, e 0 = t → lo ≤ S.N e) (grows : ∀ e, e 0 = t → 3 * w.Lam ≤ S.grow e ^ 2) : 8 * Real.pi * w.c.G * lo * mass K A t S ≤ S.c1 w t := by
  have low := c1_low oJ hA hK M ht l0 rate grows
  have be := grows (Fin.cons t 0) rfl
  have := mul_nonneg l0.le (by linarith : 0 ≤ 2 * S.grow (Fin.cons t 0) ^ 2 / 3 - 2 * w.Lam); linarith
/-- the push's weight at one place, by the flux there -/
lemma weight_le (x : ℝ) : 0 ≤ S.H w (pt t x) ∧ S.H w (pt t x) ≤ 4 * Real.pi * w.c.G / w.c.eps * (LP S t x / Lb S t x ^ 2) ^ 2 := by
  have G0 := w.c.hG; have pi := Real.pi_pos; have he := w.c.he
  refine ⟨H_nonneg, H_le.trans ?_⟩
  rw [pull_flat oJ hA hK M F ht x, flat_p oJ hA hK M F ht x]
  have a := gs_lip w.c (w.pos (S.F.mu (pt t 0))) (w.pos (S.F.mu (pt t 0))) 0 (LP S t x / Lb S t x ^ 2)
  rw [LCC15.gs_zero, sub_self, abs_zero, mul_zero, zero_add, sub_zero, sub_zero] at a
  have b := mul_le_mul_of_nonneg_right a (abs_nonneg (LP S t x / Lb S t x ^ 2))
  refine b.trans_eq ?_
  rw [← sq_abs (LP S t x / Lb S t x ^ 2)]; ring
end eqs
/-- a length told by one slice is, made a little longer, one of the slices near it -/
lemma long_move {A C ε : ℝ} (hA : 0 < A) (ε0 : 0 ≤ ε) {v0 p0 v p : ℝ → ℝ} (cv0 : Continuous v0) (cp0 : Continuous p0) (cv : Continuous v) (cp : Continuous p) (v00 : ∀ x, 0 < v0 x) (vp : ∀ x, 0 < v x)
    (hv : ∀ x, v x ≤ (1 + ε) * v0 x) (hp : ∀ x, p0 x ≤ (1 + ε) * p x)
    (L : ∀ f f' : ℝ → ℝ, Tst A f f' → Rd A (fun x => v0 x * f x) = 0 → Rd A (fun x => v0 x * f x ^ 2) ≤ C ^ 2 * Rd A fun x => p0 x * f' x ^ 2)
    {f f' : ℝ → ℝ} (h : Tst A f f') (m : Rd A (fun x => v x * f x) = 0) : Rd A (fun x => v x * f x ^ 2) ≤ ((1 + ε) * C) ^ 2 * Rd A fun x => p x * f' x ^ 2 := by
  have cf := h.cont; have cf' := h.c
  have V : 0 < Rd A v0 := intervalIntegral.intervalIntegral_pos_of_pos (cv0.intervalIntegrable _ _) v00 hA
  set μ := Rd A (fun x => v0 x * f x) / Rd A v0 with hμ
  have g : Tst A (fun x => f x - μ) f' := (h.sub (.const μ)).congr' fun x => by simp
  have z : Rd A (fun x => v0 x * (f x - μ)) = 0 := by
    have : Rd A (fun x => v0 x * (f x - μ)) = Rd A (fun x => v0 x * f x) - μ * Rd A v0 := by
      rw [← Rd_mul, ← Rd_sub (by fun_prop) (by fun_prop)]; exact Rd_congr fun x => by ring
    rw [this, hμ, div_mul_cancel₀ _ V.ne', sub_self]
  have a := L _ _ g z
  have b : Rd A (fun x => v x * f x ^ 2) ≤ Rd A fun x => v x * (f x - μ) ^ 2 := by
    have e : Rd A (fun x => v x * (f x - μ) ^ 2) = Rd A (fun x => v x * f x ^ 2) - 2 * μ * Rd A (fun x => v x * f x) + μ ^ 2 * Rd A v := by
      rw [← Rd_mul, ← Rd_mul, ← Rd_sub (by fun_prop) (by fun_prop), ← Rd_add (by fun_prop) (by fun_prop)]; exact Rd_congr fun x => by ring
    have q : 0 ≤ μ ^ 2 * Rd A v := mul_nonneg (sq_nonneg _) (Rd_nonneg hA.le fun x => (vp x).le)
    rw [e, m]; linarith
  have c : Rd A (fun x => v x * (f x - μ) ^ 2) ≤ (1 + ε) * Rd A fun x => v0 x * (f x - μ) ^ 2 := by
    rw [← Rd_mul]; exact Rd_mono hA.le (by fun_prop) (by fun_prop) fun x => by have := mul_le_mul_of_nonneg_right (hv x) (sq_nonneg (f x - μ)); linarith
  have d : Rd A (fun x => p0 x * f' x ^ 2) ≤ (1 + ε) * Rd A fun x => p x * f' x ^ 2 := by
    rw [← Rd_mul]; exact Rd_mono hA.le (by fun_prop) (by fun_prop) fun x => by have := mul_le_mul_of_nonneg_right (hp x) (sq_nonneg (f' x)); linarith
  have e1 : 0 ≤ 1 + ε := by linarith
  calc _ ≤ _ := b
    _ ≤ _ := c
    _ ≤ (1 + ε) * (C ^ 2 * Rd A fun x => p0 x * f' x ^ 2) := mul_le_mul_of_nonneg_left a e1
    _ ≤ (1 + ε) * (C ^ 2 * ((1 + ε) * Rd A fun x => p x * f' x ^ 2)) := by gcongr
    _ = _ := by ring
end LCC19
