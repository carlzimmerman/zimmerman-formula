import LCC15_Drift
import LCC15_Flat3
/-! The momentum condition along the height, in a world made of flat sheets. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued cube spread)
open LCC10 (Shape Real3 qi up ga L3 Fl sD)
namespace Coer
/-- a test of the slice, along the height -/
lemma tst_of {A t : ℝ} {f : Event → ℝ} (h : Test A t f) : Tst A (fun x => f (pt t x)) fun x => D 1 f (pt t x) :=
  ⟨fun x => der_x (h.d (e := pt t x) rfl), Fn_rd (h.dfn 1), go_round h.glue t⟩
lemma tst_sqrt {A : ℝ} {f f' : ℝ → ℝ} (h : Tst A f f') (z : ∀ x, 0 < f x) : Tst A (fun x => √(f x)) fun x => f' x / (2 * √(f x)) :=
  ⟨fun x => (h.d x).sqrt (z x).ne', h.c.div (by have := h.cont; fun_prop) fun x => by have := Real.sqrt_pos.2 (z x); positivity, fun x => by simp only [h.p x]⟩
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
lemma tLa (M : Motion w K J A S) (ht : t ∈ J) : Tst A (La S t) fun x => D 1 (fun e => S.h e 0 0) (pt t x) / (2 * La S t x) := tst_sqrt (tst_of (th M ht 0 0)) fun x => h_pos M (e := pt t x) ht 0
lemma tLb (M : Motion w K J A S) (ht : t ∈ J) : Tst A (Lb S t) fun x => D 1 (fun e => S.h e 1 1) (pt t x) / (2 * Lb S t x) := tst_sqrt (tst_of (th M ht 1 1)) fun x => h_pos M (e := pt t x) ht 1
lemma tLr (M : Motion w K J A S) (ht : t ∈ J) : Tst A (Lr S t) fun x => (D 1 (fun e => S.h e 0 0) (pt t x) / (2 * La S t x) * Lb S t x - La S t x * (D 1 (fun e => S.h e 1 1) (pt t x) / (2 * Lb S t x))) / Lb S t x ^ 2 :=
  (tLa M ht).div (tLb M ht) fun x => (Lb_pos M ht x).ne'
/-- momentum per rest mass may be summed -/
lemma fmom (M : Motion w K J A S) (ht : t ∈ J) (j : Fin k) (i : Fin 3) : Fn A t fun e => S.mom j e i := by
  have o : Fn A t (S.own j) := ⟨fun e he => (own_c1 M (he ▸ ht) j).continuousAt, glue_own M j⟩
  have d : ∀ l, Fn A t fun e => dash (S.F.v j) e l := fun l => ⟨fun e he => (dash_c1 M (he ▸ ht) j l).continuousAt, (glue_dash (M.glue_v j)).map fun p => p l⟩
  have h : ∀ l, Fn A t fun e => S.h (spot (S.F.v j) e) i l := fun l => fspot M ht j (th M ht i l).fn
  unfold Story.mom
  exact (Fn.fin fun l => (h l).mul (d l)).div o fun e he => (own_pos M (he ▸ ht) j).ne'
lemma mom_lane (oJ : IsOpen J) (F : Flat K J S) (j : Fin k) {e : Event} (he : e 0 ∈ J) (i : Fin 3) : S.mom j e i = S.mom j (lane e) i := by
  have s : spot (S.F.v j) e 0 ∈ J := he
  have d : dash (S.F.v j) e = dash (S.F.v j) (lane e) := by ext i; exact dash_lane oJ F j he i
  unfold Story.mom Story.own
  rw [th_N F _ s, F.shape _ s, spot_lane F j he, d]
end Coer
open Coer

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Flat K J S) (ht : t ∈ J)
include oJ hA hK M F ht
/-- (M) the momentum condition along the height -/
theorem flat_drift {φ φ' : ℝ → ℝ} (h : Tst A φ φ') :
    Rd A (fun x => LQ S t x * φ' x) = 4 * Real.pi * w.c.G * ∑ j, Rd A fun q => Km K j q * Lw S j t q * φ (LX S j t q) := by
  -- the shift
  have hr := tLr M ht
  have r0 := fun x => Lr_pos M ht x
  have b0 := fun x => Lb_pos M ht x
  set r' : ℝ → ℝ := fun x => (D 1 (fun e => S.h e 0 0) (pt t x) / (2 * La S t x) * Lb S t x - La S t x * (D 1 (fun e => S.h e 1 1) (pt t x) / (2 * Lb S t x))) / Lb S t x ^ 2 with hr'
  have hζ := h.div hr fun x => (r0 x).ne'
  set ζ : ℝ → ℝ := fun x => φ x / Lr S t x with hζd
  set ζ' : ℝ → ℝ := fun x => (φ' x * Lr S t x - φ x * r' x) / Lr S t x ^ 2 with hζ'
  obtain ⟨h1, h2, h3⟩ := lift_test (t := t) hζ
  let ξ : Fin 3 → Event → ℝ := ![fun e => ζ (e 1), fun _ => 0, fun _ => 0]
  have hξ : ∀ i, Test A t (ξ i) := fun i => by
    fin_cases i
    · exact h1
    · exact Test.const 0
    · exact Test.const 0
  have a := drift_eq oJ hA hK M ht hξ
  have cζ' : Fn A t fun e : Event => ζ' (e 1) := by have := h1.dfn 1; rwa [funext h2] at this
  -- matter's side
  have b : ∀ j, LCC13.Sum A t (fun e => (K j).M (place e) * ∑ i, S.mom j e i * ξ i (spot (S.F.v j) e)) = A ^ 2 * Rd A (fun q => Km K j q * Lw S j t q * φ (LX S j t q)) := fun j => by
    have c := sum_spot hA M F ht hζ.cont hζ.p j ((fM hK t j).mul (fmom M ht j 0)) fun e he => by rw [(F.stuff j e).1, mom_lane oJ F j (he ▸ ht)]
    refine (Sum_congr fun e _ => ?_).trans (c.trans ?_)
    · simp [Fin.sum_univ_three, ξ]; ring
    · congr 1; exact Rd_congr fun q => by
        have := (r0 (LX S j t q)).ne'
        change Km K j q * S.mom j (pt t q) 0 * (φ (LX S j t q) / Lr S t (LX S j t q)) = _
        unfold Lw; field_simp
  -- the slice's side, at a place
  have c : LCC13.Sum A t (fun e => S.root e * ∑ i, ∑ j, ((∑ l, S.mb e i l * S.q e l j) - S.grow e * S.q e i j) *
        ∑ l, (ξ l e * D l.succ (fun z => S.h z i j) e + S.h e l j * D i.succ (ξ l) e + S.h e i l * D j.succ (ξ l) e))
      = LCC13.Sum A t fun e => S.root e * ((-(2 / 3) * Lk S t + 2 / 3 * (S.mb e 0 0 - S.mb e 1 1)) * S.q e 0 0 * (ζ (e 1) * D 1 (fun z => S.h z 0 0) e + 2 * S.h e 0 0 * ζ' (e 1))
          + 2 * ((-(2 / 3) * Lk S t - 1 / 3 * (S.mb e 0 0 - S.mb e 1 1)) * S.q e 1 1 * (ζ (e 1) * D 1 (fun z => S.h z 1 1) e))) := Sum_congr fun e he => by
    have hJ : e 0 ∈ J := he ▸ ht
    obtain ⟨m1, m2, -, -⟩ := mb_flat oJ M F hJ
    obtain ⟨-, -, s⟩ := sD_flat oJ F hJ
    have s1 : D 1 (fun z => S.h z 2 2) e = D 1 (fun z => S.h z 1 1) e := s 1
    have q := q_diag M F hJ
    have q1 : ∀ i j, i ≠ j → S.q e i j = 0 := fun i j n => by rw [q]; simp [n]
    have q2 : S.q e 2 2 = S.q e 1 1 := by rw [q]; simp
    have g := grow_one oJ hA hK M ht he
    have g' : S.grow e = S.mb e 0 0 + S.mb e 1 1 + S.mb e 1 1 := by rw [grow_tr, Fin.sum_univ_three, m2]
    have t0 : D (0 : Fin 3).succ (ξ 0) e = ζ' (e 1) := h2 e
    have t1 : D (1 : Fin 3).succ (ξ 0) e = 0 := h3 1 (by decide) e
    have t2 : D (2 : Fin 3).succ (ξ 0) e = 0 := h3 2 (by decide) e
    have z1 : ξ 1 = fun _ => 0 := rfl
    have z2 : ξ 2 = fun _ => 0 := rfl
    have z0 : ξ 0 e = ζ (e 1) := rfl
    have o : D (0 : Fin 3).succ = D 1 := rfl
    congr 1
    simp only [Fin.sum_univ_three, z1, z2, D_num, t0, t1, t2, z0, m1 0 1 (by decide), m1 0 2 (by decide), m1 1 0 (by decide), m1 1 2 (by decide), m1 2 0 (by decide), m1 2 1 (by decide),
      q1 0 1 (by decide), q1 0 2 (by decide), q1 1 0 (by decide), q1 1 2 (by decide), q1 2 0 (by decide), q1 2 1 (by decide), m2, q2]
    rw [o, s1, ← g, g']; ring
  have dm : Fn A t fun e => S.mb e 0 0 - S.mb e 1 1 := (tmb M ht 0 0).fn.sub (tmb M ht 1 1).fn
  rw [Finset.sum_congr rfl fun j _ => b j, ← Finset.mul_sum, c, Sum_flat hA (fun e he => by
      have hJ : e 0 ∈ J := he ▸ ht
      rw [th_root F e hJ, mb_lane oJ M F hJ, show S.q e 0 0 = S.q (lane e) 0 0 from th_q F 0 0 e hJ, show S.q e 1 1 = S.q (lane e) 1 1 from th_q F 1 1 e hJ, (th_h F 0 0).D oJ 1 e hJ, (th_h F 1 1).D oJ 1 e hJ, show S.h e 0 0 = S.h (lane e) 0 0 from th_h F 0 0 e hJ]; rfl)
    ((troot M ht).fn.mul (((((Fn.const _).add ((Fn.const _).mul dm)).mul (tq M ht 0 0).fn).mul ((h1.fn.mul ((th M ht 0 0).dfn 1)).add (((Fn.const 2).mul (th M ht 0 0).fn).mul cζ'))).add
      ((Fn.const 2).mul ((((Fn.const _).sub ((Fn.const _).mul dm)).mul (tq M ht 1 1).fn).mul (h1.fn.mul ((th M ht 1 1).dfn 1)))))).c] at a
  -- the trace's part is a slope
  have hb := tLb M ht
  have tot := ((hb.mul (hb.mul hb)).mul h).smul (-(4 / 3) * Lk S t)
  have z := Rd_slope tot
  have cLQ : Continuous (LQ S t) := by
    have := Fn_rd dm; have := hb.cont; unfold LQ; fun_prop
  have e : Rd A (fun x => LQ S t x * φ' x) * 4 = Rd A fun x => S.root (pt t x) * ((-(2 / 3) * Lk S t + 2 / 3 * (S.mb (pt t x) 0 0 - S.mb (pt t x) 1 1)) * S.q (pt t x) 0 0 * (ζ (pt t x 1) * D 1 (fun z => S.h z 0 0) (pt t x) + 2 * S.h (pt t x) 0 0 * ζ' (pt t x 1))
          + 2 * ((-(2 / 3) * Lk S t - 1 / 3 * (S.mb (pt t x) 0 0 - S.mb (pt t x) 1 1)) * S.q (pt t x) 1 1 * (ζ (pt t x 1) * D 1 (fun z => S.h z 1 1) (pt t x)))) := by
    have e1 : Rd A (fun x => LQ S t x * φ' x) * 4 = Rd A (fun x => 4 * (LQ S t x * φ' x)) + 0 := by rw [Rd_mul]; ring
    rw [e1, ← z, ← Rd_add (f := fun x => 4 * (LQ S t x * φ' x)) (by have := h.c; fun_prop) tot.c]
    refine Rd_congr fun x => ?_
    have a0 := La_pos M ht x; have b0 := Lb_pos M ht x; have r0 := Lr_pos M ht x
    rw [root_flat M F ht, q_diag M F (e := pt t x) ht]
    simp only [pt1, hζd, hζ', hr', LQ, ite_true, Matrix.cons_val_zero, Matrix.cons_val_one, ← La_sq M ht, ← Lb_sq M ht]
    have la := La_r M ht x
    unfold Lr; field_simp; ring
  refine mul_right_cancel₀ (by norm_num : (4 : ℝ) ≠ 0) (e.trans (mul_left_cancel₀ (by positivity : A ^ 2 ≠ 0) (a.trans ?_)))
  ring
end eqs
end LCC15
