import LCC13_KindC
import LCC13_Turn
import LCC13_Conf
import LCC13_Grow
import LCC11_Same
/-! The first change of the action when the slice's shape is changed: first by one factor, then in any way. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump

/-! ### how the slice changes in time, apart from how it is curved -/
/-- the part of gravity's action that reads how fast the shape changes -/
noncomputable def Kin (N : ℝ) (h s0 : Shape) (ς : ℝ) : ℝ :=
  √(Matrix.of h).det / N * (∑ i, ∑ j, up (qi h) (fun i j => s0 i j / 2) i j * up (qi h) (fun i j => s0 i j / 2) j i - (∑ i, up (qi h) (fun i j => s0 i j / 2) i i) ^ 2)
    + (4 * (∑ i, up (qi h) (fun i j => s0 i j / 2) i i) * ς - 6 * ς ^ 2 / √(Matrix.of h).det) / N
noncomputable def Rest (Lam N : ℝ) (n : Fin 3 → ℝ) (h : Shape) (s : Fin 4 → Shape) : ℝ :=
  √(Matrix.of h).det * (N * L3 (qi h) s - ∑ i, n i * Fl (qi h) s i) - 2 * Lam * N * √(Matrix.of h).det
lemma Grav_split (Lam N : ℝ) (n : Fin 3 → ℝ) (h : Shape) (s : Fin 4 → Shape) (ς : ℝ) : Grav Lam N n h s ς = Kin N h (s 0) ς + Rest Lam N n h s := by unfold Grav Kin Rest; ring
lemma L3_slopes (q : Shape) {s s' : Fin 4 → Shape} (h : ∀ m : Fin 3, s m.succ = s' m.succ) : L3 q s = L3 q s' := by rw [← LCC11.L3_tail q s, ← LCC11.L3_tail q s']; congr 2; funext m; exact h m
lemma Fl_slopes (q : Shape) {s s' : Fin 4 → Shape} (h : ∀ m : Fin 3, s m.succ = s' m.succ) (i : Fin 3) : Fl q s i = Fl q s' i := by rw [← LCC11.Fl_tail q s, ← LCC11.Fl_tail q s']; congr 2; funext m; exact h m
lemma Rest_slopes (Lam N : ℝ) (n : Fin 3 → ℝ) (h : Shape) {s s' : Fin 4 → Shape} (H : ∀ m : Fin 3, s m.succ = s' m.succ) : Rest Lam N n h s = Rest Lam N n h s' := by
  unfold Rest; rw [L3_slopes _ H]; simp only [Fl_slopes _ H]
/-- a line and a square -/
lemma by_quad {F : ℝ → ℝ} {v c : ℝ} (h : ∀ r, F r = F 0 + r * v + r ^ 2 * c) : HasDerivAt F v 0 := by
  have a : HasDerivAt (fun r : ℝ => F 0 + r * v + r ^ 2 * c) v 0 := by
    have := (((hasDerivAt_id (0 : ℝ)).mul_const v).const_add (F 0)).add (((hasDerivAt_id (0 : ℝ)).pow 2).mul_const c)
    refine this.congr_deriv ?_; simp
  exact a.congr_of_eventuallyEq (Eventually.of_forall h)

/-- a length squared is not below zero -/
lemma sq_nn {h : Shape} (H : Real3 h) (P : Space) : 0 ≤ sq h P := by
  by_cases z : (fun i => P i) = 0
  · have : ∀ i, P i = 0 := fun i => congrFun z i
    unfold sq; simp [this]
  · have k := H.dotProduct_mulVec_pos z
    refine (k.trans_eq ?_).le
    simp only [sq, dotProduct, Matrix.mulVec, Matrix.of_apply, Finset.mul_sum, star_trivial]
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring

section one
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k} {t : ℝ}
variable (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J)
include M he
lemma ker (i j : Fin 3) : ∑ l, S.h e i l * qi (S.h e) l j = if i = j then 1 else 0 := hq M he i j
/-- how the shape's rate of change enters: the momentum -/
lemma Gd_rate (X : Shape) : Gd w S e ((0, fun _ => 0), (0, fun c => if c = 0 then X else 0), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (0, 0, 0, 0)) =
    S.root e * (∑ i, ∑ j, S.mb e i j * up (S.q e) X j i - S.grow e * ∑ i, up (S.q e) X i i) / (16 * Real.pi * w.c.G) := by
  have n := (M.N.2 e he).ne'; have r := (root0 M he).ne'; have G := w.c.hG.ne'
  refine Gd_line M he _ ?_
  simp only [fun r : ℝ => Act_line M he ((0, fun _ => 0), (0, fun c => if c = 0 then X else 0), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (0, 0, 0, 0)) r]
  simp only [mul_zero, add_zero, smul_zero, PiLp.zero_apply]
  refine HasDerivAt.add_const _ ?_
  have q : ∀ r : ℝ, Grav w.Lam (S.N e) (fun i => D i.succ S.N e) (S.h e) (sD S.h e + r • fun c => if c = 0 then X else 0) (LCC9.spread S.l e) = Kin (S.N e) (S.h e) (fun i j => sD S.h e 0 i j + r * X i j) (S.root e * S.sig e) + Rest w.Lam (S.N e) (fun i => D i.succ S.N e) (S.h e) (sD S.h e) := fun r => by
    rw [Grav_split, sig_root M he]; congr 1
    refine Rest_slopes _ _ _ _ fun m => ?_
    funext i j; simp [Pi.add_apply, Pi.smul_apply]
  simp only [q]
  refine (HasDerivAt.div_const (HasDerivAt.add_const _ ?_) _)
  have u : ∀ (r : ℝ) (i j : Fin 3), up (qi (S.h e)) (fun i j => (sD S.h e 0 i j + r * X i j) / 2) i j = S.U e i j + r * (up (S.q e) X i j / 2) := fun r i j => by
    unfold Story.U up Story.q; simp only [Fin.sum_univ_three]; ring
  unfold Kin; simp only [u]
  have m : ∀ i j, S.U e i j = S.N e * S.mb e i j + S.sig e * if i = j then 1 else 0 := fun i j => by rw [mb_eq M he]; field_simp; ring
  refine (by_quad (c := √(Matrix.of (S.h e)).det / S.N e * (∑ i, ∑ j, (up (S.q e) X i j / 2) * (up (S.q e) X j i / 2) - (∑ i, up (S.q e) X i i / 2) ^ 2))
    (v := √(Matrix.of (S.h e)).det / S.N e * (∑ i, ∑ j, S.U e i j * up (S.q e) X j i - S.θ e * ∑ i, up (S.q e) X i i) + 2 * (∑ i, up (S.q e) X i i) * (S.root e * S.sig e) / S.N e) fun r => ?_).congr_deriv ?_
  · unfold Story.θ; simp only [Fin.sum_univ_three]; ring
  · have k4 : S.θ e = S.N e * S.grow e + 3 * S.sig e := by have := grow_eq M he; linarith
    rw [k4]; simp only [m]
    show S.root e / S.N e * _ + _ = _
    simp only [Fin.sum_univ_three]; simp; field_simp; ring

/-! ### the shape changed by one factor -/
/-- what the action reads of the change psi h -/
noncomputable def oneway (S : Story k) (ψ : Event → ℝ) (e : Event) : Jets := ((0, fun _ => 0), (fun i j => ψ e * S.h e i j, fun c i j => ψ e * sD S.h e c i j + D c ψ e * S.h e i j), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (0, 0, 0, 0))
lemma h_sym (oJ : IsOpen J) (c : Fin 4) (i j : Fin 3) : sD S.h e c i j = sD S.h e c j i := close oJ (F := fun z => S.h z i j) (F' := fun z => S.h z j i) (fun _ hz => M.symm hz i j) he c
lemma look_oneway (oJ : IsOpen J) {ψ : Event → ℝ} (h : DifferentiableAt ℝ ψ e) : look (cH (fun z i j => ψ z * S.h z i j) e, slop (cH fun z i j => ψ z * S.h z i j) e) = oneway S ψ e := by
  have dh : ∀ i j, DifferentiableAt ℝ (fun z => S.h z i j) e := fun i j => (M.h2 he i j).differentiableAt (by simp)
  have sy := h_sym M he oJ
  have dX : DifferentiableAt ℝ (fun z : Event => (fun i j => ψ z * S.h z i j : Shape)) e := differentiableAt_pi.2 fun i => differentiableAt_pi.2 fun j => by
    show DifferentiableAt ℝ (fun z => ψ z * S.h z i j) e; exact h.fun_mul (dh i j)
  rw [look_cH dX]
  unfold oneway
  refine Prod.ext rfl (Prod.ext (Prod.ext ?_ ?_) rfl)
  · funext i j; show (ψ e * S.h e i j + ψ e * S.h e j i) / 2 = _; rw [M.symm he j i]; ring
  · funext c i j; show (D c (fun z => ψ z * S.h z i j) e + D c (fun z => ψ z * S.h z j i) e) / 2 = _
    rw [D_mul h (dh i j), D_mul h (dh j i)]
    have := sy c i j; unfold sD at this ⊢; rw [← this, M.symm he j i]; ring
/-- WHAT THE ACTION SAYS OF ALL LENGTHS CHANGED BY ONE FACTOR, where the slice's even numbers are even and the flux pulls as the potential slopes -/
lemma Gd_oneway (oJ : IsOpen J) {ψ : Event → ℝ} (ev : (∀ i : Fin 3, D i.succ S.F.nu e = 0) ∧ (∀ i : Fin 3, D i.succ S.kp e = 0) ∧ ∀ i : Fin 3, D i.succ S.F.mu e = 0)
    (ps : ∀ i : Fin 3, D i.succ S.Y e = S.N e * (S.pull w e / S.p e * ∑ l, S.h e i l * S.F.P e l)) :
    Gd w S e (oneway S ψ e) = (S.root e / S.N e * (3 / 2 * ψ e * (S.EE e - S.θ e ^ 2) - 2 * S.θ e * D 0 ψ e) + (6 * D 0 ψ e * (S.root e * S.sig e) + 9 * ψ e * (S.root e * S.sig e) ^ 2 / S.root e) / S.N e
        + S.root e * (1 / 2 * (S.N e * ψ e * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, (ψ e * D i.succ S.N e + S.N e * D i.succ ψ e) * Fl (S.q e) (sD S.h e) i) + 2 * ∑ i : Fin 3, D i.succ S.N e * ∑ l : Fin 3, S.q e i l * D l.succ ψ e) - 3 * w.Lam * S.N e * ψ e * S.root e) / (16 * Real.pi * w.c.G)
      + S.root e * ψ e * (S.N e * S.H w e - 1 / 2 * S.N e * S.W w e + 3 / 2 * (S.Y e * S.F.nu e + S.kp e * S.F.mu e)) := by
  have n := (M.N.2 e he).ne'
  have dt := M.det he
  refine Gd_line M he _ ?_
  unfold oneway
  simp only [fun r : ℝ => Act_line M he ((0, fun _ => 0), (fun i j => ψ e * S.h e i j, fun c i j => ψ e * sD S.h e c i j + D c ψ e * S.h e i j), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (0, 0, 0, 0)) r]
  simp only [mul_zero, add_zero, smul_zero, PiLp.zero_apply, ev.1, ev.2.1, ev.2.2, Finset.sum_const_zero]
  have g := grav_oneway dt (M.symm he) (s := sD S.h e) (h_sym M he oJ) w.Lam n (fun i => D i.succ S.N e) (LCC9.spread S.l e) (ψ e) (fun c => D c ψ e)
  have rt : HasDerivAt (fun r : ℝ => √(Matrix.of (S.h e + r • fun i j => ψ e * S.h e i j)).det) (S.root e / 2 * (3 * ψ e)) 0 := by
    have a := root_turn (H := fun r : ℝ => S.h e + r • fun i j => ψ e * S.h e i j) (X := fun i j => ψ e * S.h e i j) (h := S.h e) (r0 := 0) (fun i j => by
      have := ((hasDerivAt_id' (0 : ℝ)).mul_const (ψ e * S.h e i j)).const_add (S.h e i j)
      simpa using this) (by simp) dt
    refine a.congr_deriv ?_
    have t : ∑ i, ∑ j, qi (S.h e) i j * (ψ e * S.h e j i) = 3 * ψ e := by
      have z : ∀ i, ∑ j, qi (S.h e) i j * (ψ e * S.h e j i) = ψ e := fun i => by
        have := qh M he i i; rw [ite_eq_left rfl] at this
        calc _ = ψ e * ∑ l, S.q e i l * S.h e l i := by rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun l _ => by unfold Story.q; ring
          _ = ψ e := by rw [this, mul_one]
      simp only [z]; simp
    rw [t]; rfl
  have W := Wq_line w (S.F.mu e) (M.h.2 e he) (fun i j => ψ e * S.h e i j) (S.F.P e) 0
  simp only [smul_zero, add_zero, Wr_eq] at W
  have p0 : 0 ≤ sq (S.h e) (S.F.P e) := sq_nn (M.h.2 e he) _
  have pp : S.p e ^ 2 = sq (S.h e) (S.F.P e) := Real.sq_sqrt p0
  have X : sq (fun i j => ψ e * S.h e i j) (S.F.P e) = ψ e * S.p e ^ 2 := by rw [pp]; unfold sq; rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun i _ => ?_; rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => by ring
  have B := ((((W.const_mul (S.N e)).const_sub (∑ i : Fin 3, S.F.P e i * D i.succ S.Y e)).add_const (S.Y e * S.F.nu e)).add_const (S.kp e * S.F.mu e))
  have tot := (g.div_const (16 * Real.pi * w.c.G)).fun_add (rt.fun_mul B)
  have fl : ∑ i : Fin 3, S.F.P e i * D i.succ S.Y e = S.N e * (S.pull w e * S.p e) := by
    simp only [ps]
    have : ∑ i : Fin 3, S.F.P e i * (S.N e * (S.pull w e / S.p e * ∑ l, S.h e i l * S.F.P e l)) = S.N e * (S.pull w e / S.p e * S.p e ^ 2) := by
      rw [pp]; unfold sq; simp only [Fin.sum_univ_three]; ring
    rw [this]; congr 1
    by_cases z : S.p e = 0
    · rw [z]; simp
    · field_simp
  have pz : (w.par (S.F.mu e)).slope √(sq (S.h e) (S.F.P e)) / √(sq (S.h e) (S.F.P e)) * (1 / 2 * (ψ e * S.p e ^ 2)) = 1 / 2 * ψ e * (S.pull w e * S.p e) := by
    show S.pull w e / S.p e * _ = _
    by_cases z : S.p e = 0
    · rw [z]; simp
    · field_simp
  refine tot.congr_deriv ?_
  have z1 : √(Matrix.of (S.h e + (0 : ℝ) • fun i j => ψ e * S.h e i j)).det = S.root e := by simp only [zero_smul, add_zero]; rfl
  have z2 : Wr w.c (w.thr (S.F.mu e)) √(sq (S.h e + (0 : ℝ) • fun i j => ψ e * S.h e i j) (S.F.P e)) = S.W w e := by simp only [zero_smul, add_zero]; rfl
  have z3 : sq (fun i j => ψ e * S.h e i j) (S.F.P e) + 2 * 0 = ψ e * S.p e ^ 2 := by rw [X]; ring
  rw [z1, z2, X, fl]
  have z4 : ∑ i : Fin 3, ∑ j : Fin 3, S.h e i j * S.F.P e i * (0 : Space) j = 0 := by simp
  rw [z4, add_zero, pz, sig_root M he]
  unfold Story.H Story.EE Story.θ Story.U Story.q
  show _ / _ + _ = _
  unfold Story.root
  ring
end one
end LCC13
