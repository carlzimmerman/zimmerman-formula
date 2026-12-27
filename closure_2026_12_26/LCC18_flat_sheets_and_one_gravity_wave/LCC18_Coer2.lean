import LCC15_Drift
import LCC18_Flat3
import LCC15_Coer2
/-! The momentum condition along the height, in a world made of flat sheets with straight axes: the wave carries momentum too. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC18
open LCC1 LCC2 LCC3 LCC13 LCC15
open LCC9 (Glued cube spread)
open LCC10 (Shape Real3 qi up ga L3 Fl sD)
namespace Coer
open LCC15.Coer
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
lemma tLB (oJ : IsOpen J) (M : Motion w K J A S) (ht : t ∈ J) : Tst A (LB S t) fun x => D 1 (fun z => Real.log (side S z)) (pt t x) := tst_of (tlogb oJ M ht)
lemma tLz (oJ : IsOpen J) (M : Motion w K J A S) (ht : t ∈ J) : Tst A (Lz S t) fun x => D 1 (wave S) (pt t x) := tst_of (twave oJ M ht)
lemma exp_LB (M : Motion w K J A S) (ht : t ∈ J) (x : ℝ) : Real.exp (LB S t x) = Lb S t x := Real.exp_log (Lb_pos M ht x)
/-- the mean length along the sheets slopes by B' -/
lemma tLb (oJ : IsOpen J) (M : Motion w K J A S) (ht : t ∈ J) : Tst A (Lb S t) fun x => Lb S t x * D 1 (fun z => Real.log (side S z)) (pt t x) := by
  have h := tLB oJ M ht
  have e : Lb S t = fun x => Real.exp (LB S t x) := funext fun x => (exp_LB M ht x).symm
  have d : ∀ x, HasDerivAt (Lb S t) (Lb S t x * D 1 (fun z => Real.log (side S z)) (pt t x)) x := fun x => by
    have a := (h.d x).exp; rw [exp_LB M ht x] at a; rwa [← e] at a
  have c : Continuous (Lb S t) := by have := h.cont; rw [e]; fun_prop
  exact ⟨d, c.mul h.c, fun x => by rw [e]; simp only [h.p x]⟩
lemma tLr (oJ : IsOpen J) (M : Motion w K J A S) (ht : t ∈ J) : Tst A (Lr S t) fun x => (D 1 (fun e => S.h e 0 0) (pt t x) / (2 * La S t x) * Lb S t x - La S t x * (Lb S t x * D 1 (fun z => Real.log (side S z)) (pt t x))) / Lb S t x ^ 2 :=
  (tLa M ht).div (tLb oJ M ht) fun x => (Lb_pos M ht x).ne'
lemma mom_lane (oJ : IsOpen J) (F : Sheets K J S) (j : Fin k) {e : Event} (he : e 0 ∈ J) (i : Fin 3) : S.mom j e i = S.mom j (lane e) i := by
  have s : spot (S.F.v j) e 0 ∈ J := he
  have d : dash (S.F.v j) e = dash (S.F.v j) (lane e) := by ext i; exact dash_lane oJ F j he i
  unfold Story.mom Story.own
  rw [th_N F _ s, F.shape _ s, spot_lane F j he, d]
end Coer
open Coer LCC15.Coer

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J)
include oJ hA hK M F ht
/-- the slice's side of the momentum condition at one place, for a shift along the height -/
lemma Coer.drift_at {ζ ζ' : ℝ → ℝ} {e : Event} (he : e 0 = t) (h1 : Test A t fun e : Event => ζ (e 1)) (h2 : ∀ e, D 1 (fun e : Event => ζ (e 1)) e = ζ' (e 1)) (h3 : ∀ i : Fin 3, i ≠ 0 → ∀ e, D i.succ (fun e : Event => ζ (e 1)) e = 0) :
    let ξ : Fin 3 → Event → ℝ := ![fun e => ζ (e 1), fun _ => 0, fun _ => 0]
    ∑ i, ∑ j, ((∑ l, S.mb e i l * S.q e l j) - S.grow e * S.q e i j) * ∑ l, (ξ l e * D l.succ (fun z => S.h z i j) e + S.h e l j * D i.succ (ξ l) e + S.h e i l * D j.succ (ξ l) e)
      = (-(2 / 3) * Lk S t + ((S.mb e 0 0 - S.mb e 1 1) + (S.mb e 0 0 - S.mb e 2 2)) / 3) * S.q e 0 0 * (ζ (e 1) * D 1 (fun z => S.h z 0 0) e + 2 * S.h e 0 0 * ζ' (e 1))
          + ((-(2 / 3) * Lk S t + ((S.mb e 0 0 - S.mb e 2 2) - 2 * (S.mb e 0 0 - S.mb e 1 1)) / 3) * S.q e 1 1 * (ζ (e 1) * D 1 (fun z => S.h z 1 1) e)
            + (-(2 / 3) * Lk S t + ((S.mb e 0 0 - S.mb e 1 1) - 2 * (S.mb e 0 0 - S.mb e 2 2)) / 3) * S.q e 2 2 * (ζ (e 1) * D 1 (fun z => S.h z 2 2) e)) := by
  intro ξ
  have hJ : e 0 ∈ J := he ▸ ht
  obtain ⟨m1, -⟩ := mb_flat oJ M F hJ
  have q := q_diag M F hJ
  have q1 : ∀ i j, i ≠ j → S.q e i j = 0 := fun i j n => by rw [q]; simp [n]
  have g := grow_one oJ hA hK M ht he
  have g' : S.grow e = S.mb e 0 0 + S.mb e 1 1 + S.mb e 2 2 := by rw [grow_tr, Fin.sum_univ_three]
  have t0 : D (0 : Fin 3).succ (ξ 0) e = ζ' (e 1) := h2 e
  have t1 : D (1 : Fin 3).succ (ξ 0) e = 0 := h3 1 (by decide) e
  have t2 : D (2 : Fin 3).succ (ξ 0) e = 0 := h3 2 (by decide) e
  have z1 : ξ 1 = fun _ => 0 := rfl
  have z2 : ξ 2 = fun _ => 0 := rfl
  have z0 : ξ 0 e = ζ (e 1) := rfl
  have o : D (0 : Fin 3).succ = D 1 := rfl
  simp only [Fin.sum_univ_three, z1, z2, D_num, t0, t1, t2, z0, m1 0 1 (by decide), m1 0 2 (by decide), m1 1 0 (by decide), m1 1 2 (by decide), m1 2 0 (by decide), m1 2 1 (by decide),
    q1 0 1 (by decide), q1 0 2 (by decide), q1 1 0 (by decide), q1 1 2 (by decide), q1 2 0 (by decide), q1 2 1 (by decide)]
  rw [o, ← g, g']; ring
omit oJ hA hK M F ht in
/-- the same summed by parts, at one place: numbers only -/
lemma Coer.drift_alg {a b h1 h2 k0 k1 k2 κ φ φ' a0 B z : ℝ} (ha : a ≠ 0) (hb : b ≠ 0) (p1 : h1 ≠ 0) (p2 : h2 ≠ 0) :
    4 * ((k0 - (k1 + k2) / 2) / 3 * b ^ 3 * φ' + (k1 - k2) / 2 * b ^ 3 * z * φ) + -(4 / 3) * κ * ((b * B * (b * b) + b * (b * B * b + b * (b * B))) * φ + b * (b * b) * φ')
      = a / b * b ^ 3 * ((-(2 / 3) * κ + ((k0 - k1) + (k0 - k2)) / 3) * (1 / a ^ 2) * (φ / (a / b) * a0 + 2 * a ^ 2 * ((φ' * (a / b) - φ * ((a0 / (2 * a) * b - a * (b * B)) / b ^ 2)) / (a / b) ^ 2))
        + ((-(2 / 3) * κ + ((k0 - k2) - 2 * (k0 - k1)) / 3) * (1 / h1) * (φ / (a / b) * (2 * h1 * (B + z)))
          + (-(2 / 3) * κ + ((k0 - k1) - 2 * (k0 - k2)) / 3) * (1 / h2) * (φ / (a / b) * (2 * h2 * (B - z))))) := by
  field_simp; ring
set_option maxHeartbeats 800000 in
/-- (M) the momentum condition along the height: matter's momentum, and the wave's -/
theorem flat_drift {φ φ' : ℝ → ℝ} (h : Tst A φ φ') :
    Rd A (fun x => LQ S t x * φ' x) = 4 * Real.pi * w.c.G * (∑ j, Rd A fun q => Km K j q * Lw S j t q * φ (LX S j t q)) - Rd A fun x => LZ S t x * deriv (Lz S t) x * φ x := by
  -- the shift
  have hr := tLr oJ M ht
  have r0 := fun x => Lr_pos M ht x
  have b0 := fun x => Lb_pos M ht x
  set r' : ℝ → ℝ := fun x => (D 1 (fun e => S.h e 0 0) (pt t x) / (2 * La S t x) * Lb S t x - La S t x * (Lb S t x * D 1 (fun z => Real.log (side S z)) (pt t x))) / Lb S t x ^ 2 with hr'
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
      = LCC13.Sum A t fun e => S.root e * ((-(2 / 3) * Lk S t + ((S.mb e 0 0 - S.mb e 1 1) + (S.mb e 0 0 - S.mb e 2 2)) / 3) * S.q e 0 0 * (ζ (e 1) * D 1 (fun z => S.h z 0 0) e + 2 * S.h e 0 0 * ζ' (e 1))
          + ((-(2 / 3) * Lk S t + ((S.mb e 0 0 - S.mb e 2 2) - 2 * (S.mb e 0 0 - S.mb e 1 1)) / 3) * S.q e 1 1 * (ζ (e 1) * D 1 (fun z => S.h z 1 1) e)
            + (-(2 / 3) * Lk S t + ((S.mb e 0 0 - S.mb e 1 1) - 2 * (S.mb e 0 0 - S.mb e 2 2)) / 3) * S.q e 2 2 * (ζ (e 1) * D 1 (fun z => S.h z 2 2) e))) := Sum_congr fun e he => by
    have hJ : e 0 ∈ J := he ▸ ht
    congr 1; exact drift_at oJ hA hK M F ht he h1 h2 h3
  have dm : ∀ i, Fn A t fun e => S.mb e 0 0 - S.mb e i i := fun i => (tmb M ht 0 0).fn.sub (tmb M ht i i).fn
  rw [Finset.sum_congr rfl fun j _ => b j, ← Finset.mul_sum, c, Sum_flat hA (fun e he => by
      have hJ : e 0 ∈ J := he ▸ ht
      rw [th_root F e hJ, mb_lane oJ M F hJ 0 1, mb_lane oJ M F hJ 0 2, show S.q e 0 0 = S.q (lane e) 0 0 from th_q F 0 0 e hJ, show S.q e 1 1 = S.q (lane e) 1 1 from th_q F 1 1 e hJ, show S.q e 2 2 = S.q (lane e) 2 2 from th_q F 2 2 e hJ, (th_h F 0 0).D oJ 1 e hJ, (th_h F 1 1).D oJ 1 e hJ, (th_h F 2 2).D oJ 1 e hJ, show S.h e 0 0 = S.h (lane e) 0 0 from th_h F 0 0 e hJ]; rfl)
    ((troot M ht).fn.mul (((((Fn.const _).add (((dm 1).add (dm 2)).div (Fn.const 3) fun _ _ => by norm_num)).mul (tq M ht 0 0).fn).mul ((h1.fn.mul ((th M ht 0 0).dfn 1)).add (((Fn.const 2).mul (th M ht 0 0).fn).mul cζ'))).add
      ((((((Fn.const _).add (((dm 2).sub ((Fn.const 2).mul (dm 1))).div (Fn.const 3) fun _ _ => by norm_num)).mul (tq M ht 1 1).fn).mul (h1.fn.mul ((th M ht 1 1).dfn 1)))).add
        ((((Fn.const _).add (((dm 1).sub ((Fn.const 2).mul (dm 2))).div (Fn.const 3) fun _ _ => by norm_num)).mul (tq M ht 2 2).fn).mul (h1.fn.mul ((th M ht 2 2).dfn 1)))))).c] at a
  -- the trace's part is a slope
  have hb := tLb oJ M ht
  have tot := ((hb.mul (hb.mul hb)).mul h).smul (-(4 / 3) * Lk S t)
  have z := Rd_slope tot
  have cb := hb.cont; have cφ := h.cont; have cφ' := h.c
  have cLQ : Continuous (LQ S t) := by
    have a1 := Fn_rd (dm 1); have a2 := Fn_rd (dm 2)
    have : LQ S t = fun x => ((S.mb (pt t x) 0 0 - S.mb (pt t x) 1 1) + (S.mb (pt t x) 0 0 - S.mb (pt t x) 2 2)) / 6 * Lb S t x ^ 3 := funext fun x => by unfold LQ; ring
    rw [this]; fun_prop
  have cLZ : Continuous (LZ S t) := by
    have a1 := Fn_rd (dm 1); have a2 := Fn_rd (dm 2)
    have : LZ S t = fun x => ((S.mb (pt t x) 0 0 - S.mb (pt t x) 2 2) - (S.mb (pt t x) 0 0 - S.mb (pt t x) 1 1)) / 2 * Lb S t x ^ 3 := funext fun x => by unfold LZ; ring
    rw [this]; fun_prop
  have cz : Continuous (deriv (Lz S t)) := by rw [funext fun x => (Lz_der oJ M ht x).deriv]; exact (tLz oJ M ht).c
  have e : Rd A (fun x => LQ S t x * φ' x + LZ S t x * deriv (Lz S t) x * φ x) * 4 = Rd A fun x => S.root (pt t x) * ((-(2 / 3) * Lk S t + ((S.mb (pt t x) 0 0 - S.mb (pt t x) 1 1) + (S.mb (pt t x) 0 0 - S.mb (pt t x) 2 2)) / 3) * S.q (pt t x) 0 0 * (ζ (pt t x 1) * D 1 (fun z => S.h z 0 0) (pt t x) + 2 * S.h (pt t x) 0 0 * ζ' (pt t x 1))
          + ((-(2 / 3) * Lk S t + ((S.mb (pt t x) 0 0 - S.mb (pt t x) 2 2) - 2 * (S.mb (pt t x) 0 0 - S.mb (pt t x) 1 1)) / 3) * S.q (pt t x) 1 1 * (ζ (pt t x 1) * D 1 (fun z => S.h z 1 1) (pt t x))
            + (-(2 / 3) * Lk S t + ((S.mb (pt t x) 0 0 - S.mb (pt t x) 1 1) - 2 * (S.mb (pt t x) 0 0 - S.mb (pt t x) 2 2)) / 3) * S.q (pt t x) 2 2 * (ζ (pt t x 1) * D 1 (fun z => S.h z 2 2) (pt t x)))) := by
    have e1 : Rd A (fun x => LQ S t x * φ' x + LZ S t x * deriv (Lz S t) x * φ x) * 4 = Rd A (fun x => 4 * (LQ S t x * φ' x + LZ S t x * deriv (Lz S t) x * φ x)) + 0 := by rw [Rd_mul]; ring
    rw [e1, ← z, ← Rd_add (f := fun x => 4 * (LQ S t x * φ' x + LZ S t x * deriv (Lz S t) x * φ x)) (by fun_prop) tot.c]
    refine Rd_congr fun x => ?_
    have a0 := La_pos M ht x; have b0 := Lb_pos M ht x; have r0 := Lr_pos M ht x
    have p1 := (h_pos M (e := pt t x) ht 1).ne'; have p2 := (h_pos M (e := pt t x) ht 2).ne'
    obtain ⟨s1, s2⟩ := sD_B oJ M ht x
    have s1' : D 1 (fun z => S.h z 1 1) (pt t x) = _ := s1
    have s2' : D 1 (fun z => S.h z 2 2) (pt t x) = _ := s2
    have lb := (LB_der oJ M ht x).deriv
    have la := La_sq M ht x
    have eζ : ζ' (pt t x 1) = (φ' x * (La S t x / Lb S t x) - φ x * ((D 1 (fun z => S.h z 0 0) (pt t x) / (2 * La S t x) * Lb S t x - La S t x * (Lb S t x * deriv (LB S t) x)) / Lb S t x ^ 2)) / (La S t x / Lb S t x) ^ 2 := by rw [lb]; rfl
    rw [root_flat M F ht, q_ii M F (e := pt t x) ht, q_ii M F (e := pt t x) ht, q_ii M F (e := pt t x) ht, s1', s2', ← la, ← lb, eζ]
    exact drift_alg (k0 := S.mb (pt t x) 0 0) (k1 := S.mb (pt t x) 1 1) (k2 := S.mb (pt t x) 2 2) (κ := Lk S t) (φ := φ x) (φ' := φ' x) (a0 := D 1 (fun z => S.h z 0 0) (pt t x)) (B := deriv (LB S t) x) (z := deriv (Lz S t) x) a0.ne' b0.ne' p1 p2
  have a3 : 16 * Real.pi * w.c.G * (A ^ 2 * ∑ j, Rd A fun q => Km K j q * Lw S j t q * φ (LX S j t q)) = A ^ 2 * ((4 * Real.pi * w.c.G * ∑ j, Rd A fun q => Km K j q * Lw S j t q * φ (LX S j t q)) * 4) := by ring
  have e2 := mul_right_cancel₀ (by norm_num : (4 : ℝ) ≠ 0) (e.trans (mul_left_cancel₀ (by positivity : A ^ 2 ≠ 0) (a.trans a3)))
  rw [Rd_add (by fun_prop) (by fun_prop)] at e2
  linarith
end eqs
end LCC18
