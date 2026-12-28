import LCC22_Sum
import LCC23_Pieces
/-! THE FIRST CHANGE AT AN EVENT IS THE SUM OF THE PIECES, and the pieces give nothing. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC22
open LCC1 LCC2 LCC3 LCC13 LCC21
open LCC19.Whole (Big TT Chg Den Mat Mat_cd big there see see_eq see1 slo slo_of)

variable {w : Law} {b : Body} {tau : ℝ} {T : Set ℝ} {x u z F dx du dF : ℝ → ℝ}
section
variable (E : Eqs w b tau T x u z F dx du dF) {f : Event → Chg}
include E
lemma Pc_null {J : Set ℝ} (hf : LCC3.Bump J f) : Null (Pc w b x u F f) := by
  obtain ⟨k0, kU, ky, kk', kn, km, kt, -, -⟩ := cts E
  obtain ⟨s0, sU, sy, sk, sn, sm⟩ := small E
  have p := fun L : Chg →L[ℝ] ℝ => part_cd hf L
  have n0 := fun (L : Chg →L[ℝ] ℝ) (j k : Fin 3) => null_dir k0 E.T0 (fun r h hT => (d00 E h hT).differentiableAt) s0 (p L).1 (p L).2 j k
  have nU := fun (L : Chg →L[ℝ] ℝ) (j k : Fin 3) => null_dir kU E.T0 (fun r h hT => (dU E h hT).differentiableAt) sU (p L).1 (p L).2 j k
  have ny := fun (L : Chg →L[ℝ] ℝ) (j k : Fin 3) => null_dir ky E.T0 (fun r h hT => (dY E h hT).differentiableAt) sy (p L).1 (p L).2 j k
  have nk := fun (L : Chg →L[ℝ] ℝ) (j k : Fin 3) => null_dir kk' E.T0 (fun r h hT => (E.dQ r h hT).differentiableAt) sk (p L).1 (p L).2 j k
  have nn := fun (L : Chg →L[ℝ] ℝ) (j k : Fin 3) => null_dir kn E.T0 (fun r h hT => (E.dZ r h hT).differentiableAt) sn (p L).1 (p L).2 j k
  have nm := fun (L : Chg →L[ℝ] ℝ) (j k : Fin 3) => null_dir km E.T0 (fun r h hT => (E.dXi r h hT).differentiableAt) sm (p L).1 (p L).2 j k
  exact ((((((Null.sum (t := Finset.univ) fun k _ => n0 _ k k).add (Null.sum (t := Finset.univ) fun i _ => Null.sum (t := Finset.univ) fun j _ => Null.sub (nU _ i i) (nU _ i j))).add (Null.sum (t := Finset.univ) fun k _ => ny _ k k)).add
    (Null.sum (t := Finset.univ) fun k _ => nk _ k k)).add (Null.sum (t := Finset.univ) fun k _ => nn _ k k)).add (Null.sum (t := Finset.univ) fun k _ => nm _ k k)).add (Null.sum (t := Finset.univ) fun k _ => null_time kt (p _).1 (p _).2 k)

lemma b_pair {e : Event} (h : 0 < far e) : 0 < (b.P (far e) • out e) 0 ^ 2 + (b.P (far e) • out e) 1 ^ 2 + (b.P (far e) • out e) 2 ^ 2 := by
  have B0 := (E.pos (far e)).2; have F0 := E.F0 _ h; have o := out_sq h
  simp only [PiLp.smul_apply, smul_eq_mul]
  rw [show (b.P (far e) * out e 0) ^ 2 + (b.P (far e) * out e 1) ^ 2 + (b.P (far e) * out e 2) ^ 2 = b.P (far e) ^ 2 * (out e 0 ^ 2 + out e 1 ^ 2 + out e 2 ^ 2) by ring, o, mul_one, E.P, neg_sq]
  positivity
/-- the first change of the density, as gravity, push and flows feel it -/
noncomputable def Dv (w : Law) (b : Body) (tau : ℝ) (x u z : ℝ → ℝ) (f : Event → Chg) (e : Event) : ℝ :=
  b.N (far e) * √(b.B (far e) ^ 2) * b.B (far e) ^ 2 * dL w tau (b.N (far e)) (b.B (far e) ^ 2) (fun i => x (far e) * out e i) (fun i => -(u (far e) * out e i)) (b.y (far e)) (fun i => (-(z (far e)) - b.y (far e) * x (far e)) * out e i) b.mu
    (b.P (far e) • out e) (b.Q (far e) • out e) (b.Z (far e) • out e) (b.Xi (far e) • out e) (f e).1 (fun c => (slo f e c).1) (f e).2.1.1 (f e).2.1.2.1 (f e).2.1.2.2.1 (f e).2.1.2.2.2
    (fun i => (slo f e i.succ).2.1.1) (fun i => (slo f e i.succ).2.1.2.1) (fun i => (slo f e i.succ).2.1.2.2.1) (fun i => (slo f e i.succ).2.1.2.2.2) (f e).2.2.1.1
lemma den_val (dl : Differentiable ℝ f) (fs : ∀ e i j, (f e).1 i j = (f e).1 j i) {e : Event} (h : 0 < far e) :
    fderiv ℝ (Den w) (big b.story.F b.story.l e) (see (f e, slo f e)) = Dv w b tau x u z f e := by
  have a := line_slope ((bB_cd E (far e) (out e)).differentiableAt (by simp)) (see (f e, slo f e))
  rw [story_big E h]
  rw [see_eq] at a ⊢
  have c := rden_line (a := fun i => x (far e) * out e i) (p := fun i => -(u (far e) * out e i)) (y := b.y (far e)) (y1 := fun i => (-(z (far e)) - b.y (far e) * x (far e)) * out e i) (Q := b.Q (far e) • out e) (ζ := b.Z (far e) • out e) (ξ := b.Xi (far e) • out e)
    (pos2 E (far e)).1 (pos2 E (far e)).2 w E.lam0 E.thr (b_pair E h) (H := (f e).1) (K := fun c => (slo f e c).1) (fs e) (slo_symm dl fs e) (f e).2.1.1 (f e).2.1.2.1 (f e).2.1.2.2.1 (f e).2.1.2.2.2 (∑ i, (slo f e i.succ).2.2.2 i)
    (fun i => (slo f e i.succ).2.1.1) (fun i => (slo f e i.succ).2.1.2.1) (fun i => (slo f e i.succ).2.1.2.2.1) (fun i => (slo f e i.succ).2.1.2.2.2) (f e).2.2.1.1 (f e).2.2.1.2.1 (f e).2.2.1.2.2.1 (f e).2.2.1.2.2.2
  exact a.unique c

/-! ### and the matter's part -/
set_option maxHeartbeats 1600000 in
theorem Iv_val (dl : Differentiable ℝ f) (fs : ∀ e i j, (f e).1 i j = (f e).1 j i) {e : Event} (h : 0 < far e) (hT : far e ∉ T) : Iv w b f e = Pc w b x u F f e := by
  obtain ⟨n0, X0⟩ := pos2 E (far e)
  have S : ∀ (L : Chg →L[ℝ] ℝ) (c : Fin 4), D c (fun z => L (f z)) e = L (slo f e c) := fun L c => slo_of (dl e) L c
  unfold Iv Pc
  rw [den_val E dl fs h, story_there, La_slope n0 X0 1 0 (fs e), La_slope n0 X0 0 1 (fs e)]
  simp only [div3 _ _ h]
  rw [cross3 _ (fun i j e => lH i.succ j.succ (f e)) h]
  rw [(d00 E h hT).deriv, (dU E h hT).deriv, (dY E h hT).deriv]
  rw [show deriv (gk b) (far e) = _ from (E.dQ _ h hT).deriv, show deriv (gn b) (far e) = _ from (E.dZ _ h hT).deriv, show deriv (gm b) (far e) = _ from (E.dXi _ h hT).deriv]
  simp only [S]
  unfold Dv
  rw [E.P, vol_dL (E.pos _).1 (E.pos _).2 (E.F0 _ h) (out_sq h) (E.push _ h)]
  have K := slo_symm dl fs e
  have cc := cU E h
  simp only [Fin.sum_univ_three, lH_at, ly_at, lν_at, lk_at, lm_at, Fin.succ_zero_eq_one, Fin.succ_one_eq_two, show (2 : Fin 3).succ = 3 from rfl]
  rw [fs e 2 1, fs e 3 1, fs e 3 2, K 2 2 1, K 3 3 1, K 3 3 2]
  generalize (f e).1 = H at *
  generalize slo f e = L at *
  generalize (f e).2 = g at *
  generalize far e = r at *
  generalize out e = o at *
  unfold g00 gU gy gk gn gm ht e0 c1 c2 Wf Vf at *
  linear_combination (o 0 ^ 2 * H 1 1 + o 1 ^ 2 * H 2 2 + o 2 ^ 2 * H 3 3 + 2 * (o 0 * o 1 * H 1 2 + o 0 * o 2 * H 1 3 + o 1 * o 2 * H 2 3)) * cc
end
end LCC23
