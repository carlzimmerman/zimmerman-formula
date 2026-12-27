import LCC13_KindA
/-! The bending, its trace and its square from the shape's rate of change; the first change of the action for changes of the clock's rate, of the helper, and of the shape's rate of change. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k} {t : ℝ}

namespace Story
/-- h^il dh_lj/dt / 2, its trace, its square's trace -/
noncomputable def U (S : Story k) (e : Event) : Shape := up (S.q e) fun i j => sD S.h e 0 i j / 2
noncomputable def θ (S : Story k) (e : Event) : ℝ := ∑ i, S.U e i i
noncomputable def EE (S : Story k) (e : Event) : ℝ := ∑ i, ∑ j, S.U e i j * S.U e j i
end Story

section one
variable (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J)
include M he
lemma root0 : 0 < S.root e := Real.sqrt_pos.2 (M.det he)
lemma hq (i j : Fin 3) : ∑ l, S.h e i l * S.q e l j = if i = j then 1 else 0 := by rw [Fin.sum_univ_three]; exact (qi_inv (M.det he)).at i j
lemma q_sym (i j : Fin 3) : S.q e i j = S.q e j i := qi_symm (M.symm he) i j
lemma qh (i j : Fin 3) : ∑ l, S.q e i l * S.h e l j = if i = j then 1 else 0 := by
  rw [show (if i = j then (1 : ℝ) else 0) = if j = i then 1 else 0 by simp only [eq_comm], ← hq M he j i]
  exact Finset.sum_congr rfl fun l _ => by rw [q_sym M he i l, M.symm he l j]; ring
lemma bend_eq (i j : Fin 3) : S.bend e i j = (sD S.h e 0 i j / 2 - S.sig e * S.h e i j) / S.N e := by
  have n := (M.N.2 e he).ne'; have r := (root0 M he).ne'
  unfold Story.bend LCC11.bowk LCC11.bow Story.sig
  simp only [PiLp.zero_apply, D_none, zero_mul, mul_zero, add_zero, Finset.sum_const_zero, sub_zero]
  unfold sD Story.root at *; field_simp
lemma mb_eq (i j : Fin 3) : S.mb e i j = (S.U e i j - S.sig e * if i = j then 1 else 0) / S.N e := by
  have n := (M.N.2 e he).ne'
  rw [← qh M he i j]
  unfold Story.mb Story.U up
  simp only [bend_eq M he, Fin.sum_univ_three]; field_simp; ring
omit M he in
lemma grow_sum : S.grow e = ∑ i, S.mb e i i := Finset.sum_congr rfl fun i _ => by rw [Matrix.mul_apply]; rfl
lemma grow_eq : S.N e * S.grow e = S.θ e - 3 * S.sig e := by
  have n := (M.N.2 e he).ne'
  rw [grow_sum]; unfold Story.θ; simp only [mb_eq M he, Fin.sum_univ_three]; field_simp; simp; ring
lemma kk_eq : S.N e ^ 2 * S.kk e = S.EE e - 2 * S.sig e * S.θ e + 3 * S.sig e ^ 2 := by
  have n := (M.N.2 e he).ne'
  unfold Story.kk Story.EE Story.θ; simp only [mb_eq M he, Fin.sum_univ_three]; field_simp; simp; ring
lemma sig_root : LCC9.spread S.l e = S.root e * S.sig e := by unfold Story.sig; have := (root0 M he).ne'; field_simp
/-- the clock's rate is changed -/
lemma Gd_N {φ : Event → ℝ} (h : DifferentiableAt ℝ φ e) : Gd w S e (look (cN φ e, slop (cN φ) e)) =
    (S.root e * (φ e * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ φ e * Fl (S.q e) (sD S.h e) i) - S.root e * φ e * (S.kk e - S.grow e ^ 2 + 2 * w.Lam)) / (16 * Real.pi * w.c.G)
      - S.root e * φ e * S.W w e + S.root e * φ e * (∑ i : Fin 3, S.F.Z e i * D i.succ S.F.nu e + ∑ i : Fin 3, S.F.Xi e i * D i.succ S.F.mu e) := by
  have n := (M.N.2 e he).ne'; have r := (root0 M he).ne'; have G := w.c.hG.ne'
  rw [look_cN h]; refine Gd_line M he _ ?_
  simp only [fun r : ℝ => Act_line M he ((φ e, fun i : Fin 3 => D i.succ φ e), (0, fun _ => 0), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (0, 0, 0, 0)) r]
  have nil : ∀ r : ℝ, (r • fun _ : Fin 4 => (0 : Shape)) = 0 := fun r => smul_zero r
  simp only [mul_zero, add_zero, smul_zero, nil, PiLp.zero_apply]
  have ln : HasDerivAt (fun r : ℝ => S.N e + r * φ e) (φ e) 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).mul_const (φ e)).const_add (S.N e)
  have iv : ∀ c : ℝ, HasDerivAt (fun r : ℝ => c / (S.N e + r * φ e)) (-(c * φ e) / S.N e ^ 2) 0 := fun c => by
    have := (hasDerivAt_const (0 : ℝ) c).div ln (by simpa using n)
    refine this.congr_deriv ?_; simp
  -- gravity's part
  have g : HasDerivAt (fun r : ℝ => Grav w.Lam (S.N e + r * φ e) (fun i => D i.succ S.N e + r * D i.succ φ e) (S.h e) (sD S.h e) (LCC9.spread S.l e))
      (S.root e * (φ e * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ φ e * Fl (S.q e) (sD S.h e) i) - S.root e * φ e * (S.kk e - S.grow e ^ 2 + 2 * w.Lam)) 0 := by
    have q : (fun r : ℝ => Grav w.Lam (S.N e + r * φ e) (fun i => D i.succ S.N e + r * D i.succ φ e) (S.h e) (sD S.h e) (LCC9.spread S.l e)) = fun r : ℝ =>
        (S.root e * (S.EE e - S.θ e ^ 2 + 4 * S.θ e * S.sig e - 6 * S.sig e ^ 2)) / (S.N e + r * φ e) + (S.root e * ((S.N e + r * φ e) * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, (D i.succ S.N e + r * D i.succ φ e) * Fl (S.q e) (sD S.h e) i) - 2 * w.Lam * (S.N e + r * φ e) * S.root e) := by
      funext r'
      unfold Grav; rw [sig_root M he]
      show S.root e / (S.N e + r' * φ e) * (S.EE e - S.θ e ^ 2) + (4 * S.θ e * (S.root e * S.sig e) - 6 * (S.root e * S.sig e) ^ 2 / S.root e) / (S.N e + r' * φ e) + S.root e * ((S.N e + r' * φ e) * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, (D i.succ S.N e + r' * D i.succ φ e) * Fl (S.q e) (sD S.h e) i) - 2 * w.Lam * (S.N e + r' * φ e) * S.root e = _
      have : 6 * (S.root e * S.sig e) ^ 2 / S.root e = S.root e * (6 * S.sig e ^ 2) := by field_simp
      rw [this]; ring
    rw [q]
    have l := by_line (F := fun r : ℝ => S.root e * ((S.N e + r * φ e) * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, (D i.succ S.N e + r * D i.succ φ e) * Fl (S.q e) (sD S.h e) i) - 2 * w.Lam * (S.N e + r * φ e) * S.root e)
      (v := S.root e * (φ e * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ φ e * Fl (S.q e) (sD S.h e) i) - 2 * w.Lam * φ e * S.root e) fun r => by simp only [Fin.sum_univ_three]; ring
    refine ((iv _).add l).congr_deriv ?_
    have k1 := grow_eq M he; have k2 := kk_eq M he
    have k3 : S.EE e - S.θ e ^ 2 + 4 * S.θ e * S.sig e - 6 * S.sig e ^ 2 = S.N e ^ 2 * (S.kk e - S.grow e ^ 2) := by
      have : S.N e ^ 2 * (S.kk e - S.grow e ^ 2) = S.N e ^ 2 * S.kk e - (S.N e * S.grow e) ^ 2 := by ring
      rw [this, k1, k2]; ring
    rw [k3]; field_simp; ring
  have rest := by_line (F := fun r : ℝ => √(Matrix.of (S.h e)).det * (∑ i : Fin 3, S.F.P e i * D i.succ S.Y e - (S.N e + r * φ e) * Wr w.c (w.thr (S.F.mu e)) √(sq (S.h e) (S.F.P e)) + S.Y e * S.F.nu e + S.kp e * S.F.mu e
        + ∑ i : Fin 3, S.F.Q e i * D i.succ S.kp e + (S.N e + r * φ e) * ∑ i : Fin 3, S.F.Z e i * D i.succ S.F.nu e + (S.N e + r * φ e) * ∑ i : Fin 3, S.F.Xi e i * D i.succ S.F.mu e))
    (v := -(S.root e * φ e * S.W w e) + S.root e * φ e * (∑ i : Fin 3, S.F.Z e i * D i.succ S.F.nu e + ∑ i : Fin 3, S.F.Xi e i * D i.succ S.F.mu e)) fun r => by
      unfold Story.root Story.W Story.p; simp only [Fin.sum_univ_three]; ring
  exact ((g.div_const _).add rest).congr_deriv (by ring)
/-- the helper is changed: k times how much the change spreads -/
lemma Gd_L {V : Event → Space} (h : DifferentiableAt ℝ V e) : Gd w S e (look (cL V e, slop (cL V) e)) = S.grow e * (∑ i : Fin 3, D i.succ (fun z => V z i) e) / (4 * Real.pi * w.c.G) := by
  have n := (M.N.2 e he).ne'; have r := (root0 M he).ne'; have G := w.c.hG.ne'; have pi := Real.pi_ne_zero
  rw [look_cL h]; refine Gd_line M he _ ?_
  set v := ∑ i : Fin 3, D i.succ (fun z => V z i) e
  simp only [fun r : ℝ => Act_line M he ((0, fun _ => 0), (0, fun _ => 0), v, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (0, 0, 0, 0)) r]
  have nil : ∀ r : ℝ, (r • fun _ : Fin 4 => (0 : Shape)) = 0 := fun r => smul_zero r
  simp only [mul_zero, add_zero, smul_zero, nil, PiLp.zero_apply]
  have ln : HasDerivAt (fun r : ℝ => S.root e * S.sig e + r * v) v 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).mul_const v).const_add (S.root e * S.sig e)
  have g : HasDerivAt (fun r : ℝ => Grav w.Lam (S.N e) (fun i => D i.succ S.N e) (S.h e) (sD S.h e) (LCC9.spread S.l e + r * v)) (4 * S.grow e * v) 0 := by
    have q : (fun r : ℝ => Grav w.Lam (S.N e) (fun i => D i.succ S.N e) (S.h e) (sD S.h e) (LCC9.spread S.l e + r * v)) = fun r : ℝ =>
        S.root e / S.N e * (S.EE e - S.θ e ^ 2) + (4 * S.θ e * (S.root e * S.sig e + r * v) - 6 * (S.root e * S.sig e + r * v) ^ 2 / S.root e) / S.N e + S.root e * (S.N e * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ S.N e * Fl (S.q e) (sD S.h e) i) - 2 * w.Lam * S.N e * S.root e := by
      funext r'; rw [sig_root M he]; rfl
    rw [q]
    refine ((((((ln.const_mul (4 * S.θ e)).sub (((ln.pow 2).const_mul 6).div_const (S.root e))).div_const (S.N e)).const_add (S.root e / S.N e * (S.EE e - S.θ e ^ 2))).add_const _).sub_const _).congr_deriv ?_
    have k1 := grow_eq M he
    have k4 : S.θ e = S.N e * S.grow e + 3 * S.sig e := by linarith
    rw [k4]; field_simp; simp; ring
  exact ((g.div_const _).add_const _).congr_deriv (by field_simp; ring)
end one
end LCC13
