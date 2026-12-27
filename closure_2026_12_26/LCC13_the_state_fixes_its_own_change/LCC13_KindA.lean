import LCC13_Hold
import LCC13_Turn
/-! What the first change of the action is, kind by kind: changes of N y, nu, N kap, mu and of the four vectors. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (spread Glued cube slab door)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k} {t : ℝ}

lemma D_none (c : Fin 4) (e : Event) : D c (fun _ => (0 : ℝ)) e = 0 := by unfold D; simp
lemma half_none : half 0 = 0 := by funext i j; simp [half]
lemma half_nil : (half fun _ _ => (0 : ℝ)) = 0 := by funext i j; simp [half]
/-- what is read of a change, by its parts and their slopes -/
lemma look_told {g : Event → Fld} {e : Event} (h : DifferentiableAt ℝ g e) : look (g e, slop g e) =
    (((g e).1.1, fun i : Fin 3 => D i.succ (fun z => (g z).1.1) e), (half (g e).1.2, fun c => half fun i j => D c (fun z => (g z).1.2 i j) e), ∑ i : Fin 3, D i.succ (fun z => (g z).2.2.2 i) e,
      (((g e).2.1.1, fun i : Fin 3 => D i.succ (fun z => (g z).2.1.1) e), ((g e).2.1.2.1, fun i : Fin 3 => D i.succ (fun z => (g z).2.1.2.1) e), ((g e).2.1.2.2.1, fun i : Fin 3 => D i.succ (fun z => (g z).2.1.2.2.1) e), ((g e).2.1.2.2.2, fun i : Fin 3 => D i.succ (fun z => (g z).2.1.2.2.2) e)), (g e).2.2.1) := by
  rw [look_eq]
  refine Prod.ext (Prod.ext rfl (funext fun i => s_T h i.succ)) (Prod.ext (Prod.ext rfl (funext fun c => ?_)) (Prod.ext ?_ (Prod.ext (Prod.ext (Prod.ext rfl (funext fun i => s_y h i.succ)) (Prod.ext (Prod.ext rfl (funext fun i => s_n h i.succ)) (Prod.ext (Prod.ext rfl (funext fun i => s_k h i.succ)) (Prod.ext rfl (funext fun i => s_m h i.succ))))) rfl)))
  · show half (slop g e c).1.2 = _; congr 1; funext i j; exact s_X h c i j
  · show ∑ i : Fin 3, (slop g e i.succ).2.2.2 i = ∑ i : Fin 3, D i.succ (fun z => (g z).2.2.2 i) e
    exact Finset.sum_congr rfl fun i _ => s_l h i.succ i

section one
variable (M : Motion w K J A S)
include M
lemma Jt_eq {e : Event} (he : e 0 ∈ J) : Jt S e = ((S.N e, fun i : Fin 3 => D i.succ S.N e), (S.h e, sD S.h e), LCC9.spread S.l e,
    ((S.Y e, fun i : Fin 3 => D i.succ S.Y e), (S.F.nu e, fun i : Fin 3 => D i.succ S.F.nu e), (S.kp e, fun i : Fin 3 => D i.succ S.kp e), (S.F.mu e, fun i : Fin 3 => D i.succ S.F.mu e)), (S.F.P e, S.F.Q e, S.F.Z e, S.F.Xi e)) := by
  have o : (1 : WithTop ℕ∞) ≠ 0 := by simp
  have dn := (n1 M he).differentiableAt o
  have a : ∀ i : Fin 3, S.N e * D i.succ S.F.y e + S.F.y e * D i.succ S.N e = D i.succ S.Y e := fun i => by
    have := D_mul dn ((M.y e he).differentiableAt o) i.succ
    show _ = D i.succ (fun z => S.N z * S.F.y z) e; rw [this]; ring
  have b : ∀ i : Fin 3, S.N e * D i.succ S.F.kap e + S.F.kap e * D i.succ S.N e = D i.succ S.kp e := fun i => by
    have := D_mul dn ((M.even.2.1 e he).differentiableAt o) i.succ
    show _ = D i.succ (fun z => S.N z * S.F.kap z) e; rw [this]; ring
  unfold Jt jets; simp only [a, b]; rfl
/-- the action's body along a line -/
lemma Act_line {e : Event} (he : e 0 ∈ J) (δ : Jets) (r : ℝ) : Act w (Jt S e + r • δ) =
    Grav w.Lam (S.N e + r * δ.1.1) (fun i : Fin 3 => D i.succ S.N e + r * δ.1.2 i) (S.h e + r • δ.2.1.1) (sD S.h e + r • δ.2.1.2) (LCC9.spread S.l e + r * δ.2.2.1) / (16 * Real.pi * w.c.G)
      + √(Matrix.of (S.h e + r • δ.2.1.1)).det * (∑ i : Fin 3, (S.F.P e i + r * δ.2.2.2.2.1 i) * (D i.succ S.Y e + r * δ.2.2.2.1.1.2 i)
        - (S.N e + r * δ.1.1) * Wr w.c (w.thr (S.F.mu e + r * δ.2.2.2.1.2.2.2.1)) √(sq (S.h e + r • δ.2.1.1) (S.F.P e + r • δ.2.2.2.2.1))
        + (S.Y e + r * δ.2.2.2.1.1.1) * (S.F.nu e + r * δ.2.2.2.1.2.1.1) + (S.kp e + r * δ.2.2.2.1.2.2.1.1) * (S.F.mu e + r * δ.2.2.2.1.2.2.2.1)
        + ∑ i : Fin 3, (S.F.Q e i + r * δ.2.2.2.2.2.1 i) * (D i.succ S.kp e + r * δ.2.2.2.1.2.2.1.2 i)
        + (S.N e + r * δ.1.1) * ∑ i : Fin 3, (S.F.Z e i + r * δ.2.2.2.2.2.2.1 i) * (D i.succ S.F.nu e + r * δ.2.2.2.1.2.1.2 i)
        + (S.N e + r * δ.1.1) * ∑ i : Fin 3, (S.F.Xi e i + r * δ.2.2.2.2.2.2.2 i) * (D i.succ S.F.mu e + r * δ.2.2.2.1.2.2.2.2 i)) := by
  rw [Jt_eq M he]; rfl
omit M in
/-- straight lines -/
lemma by_line {F : ℝ → ℝ} {v : ℝ} (h : ∀ r, F r = F 0 + r * v) : HasDerivAt F v 0 := by
  have a : HasDerivAt (fun r => F 0 + r * v) v 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).mul_const v).const_add (F 0)
  exact a.congr_of_eventuallyEq (Eventually.of_forall h)

/-! ### the tests -/
omit M
/-- N y alone is changed; nu; N kap; mu; the flux; Q; Z; Xi; the helper; the clock's rate; the shape -/
noncomputable def cY (φ : Event → ℝ) (e : Event) : Fld := (0, (φ e, 0, 0, 0), 0, 0)
noncomputable def cn (φ : Event → ℝ) (e : Event) : Fld := (0, (0, φ e, 0, 0), 0, 0)
noncomputable def ck (φ : Event → ℝ) (e : Event) : Fld := (0, (0, 0, φ e, 0), 0, 0)
noncomputable def cm (φ : Event → ℝ) (e : Event) : Fld := (0, (0, 0, 0, φ e), 0, 0)
noncomputable def cP (V : Event → Space) (e : Event) : Fld := (0, 0, (V e, 0, 0, 0), 0)
noncomputable def cQ (V : Event → Space) (e : Event) : Fld := (0, 0, (0, V e, 0, 0), 0)
noncomputable def cZ (V : Event → Space) (e : Event) : Fld := (0, 0, (0, 0, V e, 0), 0)
noncomputable def cX (V : Event → Space) (e : Event) : Fld := (0, 0, (0, 0, 0, V e), 0)
noncomputable def cL (V : Event → Space) (e : Event) : Fld := (0, 0, 0, V e)
noncomputable def cN (φ : Event → ℝ) (e : Event) : Fld := ((φ e, 0), 0, 0, 0)
noncomputable def cH (X : Event → Shape) (e : Event) : Fld := ((0, X e), 0, 0, 0)

variable {φ : Event → ℝ} {V : Event → Space} {X : Event → Shape} {e : Event}
lemma look_cY (h : DifferentiableAt ℝ φ e) : look (cY φ e, slop (cY φ) e) = ((0, fun _ => 0), (0, fun _ => 0), 0, ((φ e, fun i : Fin 3 => D i.succ φ e), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (0, 0, 0, 0)) := by
  rw [look_told (by unfold cY; fun_prop)]; simp only [cY, Prod.fst_zero, Prod.snd_zero, Pi.zero_apply, PiLp.zero_apply, D_none, Finset.sum_const_zero, half_none, half_nil]; rfl
lemma look_cn (h : DifferentiableAt ℝ φ e) : look (cn φ e, slop (cn φ) e) = ((0, fun _ => 0), (0, fun _ => 0), 0, ((0, fun _ => 0), (φ e, fun i : Fin 3 => D i.succ φ e), (0, fun _ => 0), (0, fun _ => 0)), (0, 0, 0, 0)) := by
  rw [look_told (by unfold cn; fun_prop)]; simp only [cn, Prod.fst_zero, Prod.snd_zero, Pi.zero_apply, PiLp.zero_apply, D_none, Finset.sum_const_zero, half_none, half_nil]; rfl
lemma look_ck (h : DifferentiableAt ℝ φ e) : look (ck φ e, slop (ck φ) e) = ((0, fun _ => 0), (0, fun _ => 0), 0, ((0, fun _ => 0), (0, fun _ => 0), (φ e, fun i : Fin 3 => D i.succ φ e), (0, fun _ => 0)), (0, 0, 0, 0)) := by
  rw [look_told (by unfold ck; fun_prop)]; simp only [ck, Prod.fst_zero, Prod.snd_zero, Pi.zero_apply, PiLp.zero_apply, D_none, Finset.sum_const_zero, half_none, half_nil]; rfl
lemma look_cm (h : DifferentiableAt ℝ φ e) : look (cm φ e, slop (cm φ) e) = ((0, fun _ => 0), (0, fun _ => 0), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (φ e, fun i : Fin 3 => D i.succ φ e)), (0, 0, 0, 0)) := by
  rw [look_told (by unfold cm; fun_prop)]; simp only [cm, Prod.fst_zero, Prod.snd_zero, Pi.zero_apply, PiLp.zero_apply, D_none, Finset.sum_const_zero, half_none, half_nil]; rfl
lemma look_cP (h : DifferentiableAt ℝ V e) : look (cP V e, slop (cP V) e) = ((0, fun _ => 0), (0, fun _ => 0), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (V e, 0, 0, 0)) := by
  rw [look_told (by unfold cP; fun_prop)]; simp only [cP, Prod.fst_zero, Prod.snd_zero, Pi.zero_apply, PiLp.zero_apply, D_none, Finset.sum_const_zero, half_none, half_nil]
lemma look_cQ (h : DifferentiableAt ℝ V e) : look (cQ V e, slop (cQ V) e) = ((0, fun _ => 0), (0, fun _ => 0), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (0, V e, 0, 0)) := by
  rw [look_told (by unfold cQ; fun_prop)]; simp only [cQ, Prod.fst_zero, Prod.snd_zero, Pi.zero_apply, PiLp.zero_apply, D_none, Finset.sum_const_zero, half_none, half_nil]
lemma look_cZ (h : DifferentiableAt ℝ V e) : look (cZ V e, slop (cZ V) e) = ((0, fun _ => 0), (0, fun _ => 0), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (0, 0, V e, 0)) := by
  rw [look_told (by unfold cZ; fun_prop)]; simp only [cZ, Prod.fst_zero, Prod.snd_zero, Pi.zero_apply, PiLp.zero_apply, D_none, Finset.sum_const_zero, half_none, half_nil]
lemma look_cX (h : DifferentiableAt ℝ V e) : look (cX V e, slop (cX V) e) = ((0, fun _ => 0), (0, fun _ => 0), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (0, 0, 0, V e)) := by
  rw [look_told (by unfold cX; fun_prop)]; simp only [cX, Prod.fst_zero, Prod.snd_zero, Pi.zero_apply, PiLp.zero_apply, D_none, Finset.sum_const_zero, half_none, half_nil]
lemma look_cL (h : DifferentiableAt ℝ V e) : look (cL V e, slop (cL V) e) = ((0, fun _ => 0), (0, fun _ => 0), ∑ i : Fin 3, D i.succ (fun z => V z i) e, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (0, 0, 0, 0)) := by
  rw [look_told (by unfold cL; fun_prop)]; simp only [cL, Prod.fst_zero, Prod.snd_zero, Pi.zero_apply, D_none, half_none, half_nil]; rfl
lemma look_cN (h : DifferentiableAt ℝ φ e) : look (cN φ e, slop (cN φ) e) = ((φ e, fun i : Fin 3 => D i.succ φ e), (0, fun _ => 0), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (0, 0, 0, 0)) := by
  rw [look_told (by unfold cN; fun_prop)]; simp only [cN, Prod.fst_zero, Prod.snd_zero, Pi.zero_apply, PiLp.zero_apply, D_none, Finset.sum_const_zero, half_none, half_nil]; rfl
lemma look_cH (h : DifferentiableAt ℝ X e) : look (cH X e, slop (cH X) e) = ((0, fun _ => 0), (half (X e), fun c => half fun i j => D c (fun z => X z i j) e), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (0, 0, 0, 0)) := by
  rw [look_told (by unfold cH; fun_prop)]; simp only [cH, Prod.fst_zero, Prod.snd_zero, Pi.zero_apply, PiLp.zero_apply, D_none, Finset.sum_const_zero]; rfl
end one
end LCC13
