import LCC13_Two1
import LCC13_A3
/-! Two motions in one state: the action's first change along any change of the shape differs by the helpers' spreading alone. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}

/-- along a line the action has the slope that is written for it -/
lemma Gd_has (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J) (δ : Jets) : HasDerivAt (fun r : ℝ => Act w (Jt S e + r • δ)) (Gd w S e δ) 0 := by
  have u' := ((Act_cd (M.nice he)).differentiableAt (by simp)).hasFDerivAt
  rw [M.hat_raw he] at u'
  have u : HasFDerivAt (Act w) (Gd w S e) (Jt S e + (0 : ℝ) • δ) := by rw [zero_smul, add_zero]; exact u'
  have L : HasDerivAt (fun r : ℝ => Jt S e + r • δ) δ 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const δ).const_add (Jt S e)
  exact u.comp_hasDerivAt (0 : ℝ) L

/-- a change of the shape X with the slopes sX -/
noncomputable def turn (X : Shape) (sX : Fin 4 → Shape) : Jets := ((0, fun _ => 0), (X, sX), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (0, 0, 0, 0))

section two
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J) (s : Same t S S') (T : Told w t S S')
include oJ hA hK M M' ht s T
omit oJ hA hK in
theorem shape_change {e : Event} (he : e 0 = t) (i j : Fin 3) : D 0 (fun z => S'.h z i j) e - D 0 (fun z => S.h z i j) e = 2 * (S'.sig e - S.sig e) * S.h e i j := by
  have he' : e 0 ∈ J := by rwa [he]
  have a := congrFun (congrFun (s.bend e he) i) j
  rw [bend_eq M' he', bend_eq M he', T.clock e he, s.shape e he] at a
  have n := (M.N.2 e he').ne'
  field_simp at a
  show sD S'.h e 0 i j - sD S.h e 0 i j = _
  linarith
omit M' s T in
/-- where the flux pulls nothing the push's potential has no slope -/
lemma no_pull {e : Event} (he : e 0 = t) (z : S.pull w e = 0) (i : Fin 3) : D i.succ S.Y e = 0 := by
  rw [push_eq oJ hA hK M (by rwa [he]), z]; simp
theorem turn_diff {e : Event} (he : e 0 = t) (X : Shape) (sX : Fin 4 → Shape) (h0 : sX 0 = 0) :
    Gd w S' e (turn X sX) - Gd w S e (turn X sX) = -2 * (S'.sig e - S.sig e) * S.root e * (∑ i, ∑ a, up (S.q e) X i a * S.mb e a i) / (16 * Real.pi * w.c.G) := by
  have he' : e 0 ∈ J := by rwa [he]
  have G := w.c.hG.ne'; have pi := Real.pi_ne_zero
  have a := (Gd_has M' he' (turn X sX)).fun_sub (Gd_has M he' (turn X sX))
  refine a.unique ?_
  have nN : S'.N e = S.N e := T.clock e he
  have hh : S'.h e = S.h e := s.shape e he
  have dN : ∀ i : Fin 3, D i.succ S'.N e = D i.succ S.N e := fun i => D_slice (fun z hz => (n1 M' (by rwa [hz])).differentiableAt (by simp)) (fun z hz => (n1 M (by rwa [hz])).differentiableAt (by simp)) T.clock i he
  have yY : ∀ z, z 0 = t → S'.Y z = S.Y z := fun z hz => by unfold Story.Y; rw [T.clock z hz, T.push z hz]
  have dY' : ∀ i : Fin 3, D i.succ S'.Y e = D i.succ S.Y e := fun i => D_slice (fun z hz => (Y_c1 M' (by rwa [hz])).differentiableAt (by simp)) (fun z hz => (Y_c1 M (by rwa [hz])).differentiableAt (by simp)) yY i he
  obtain ⟨e1, e2, e3⟩ := T.even e he
  have kpe : S'.kp e = S.kp e := by unfold Story.kp; rw [nN, e2]
  have z1 : ∀ i : Fin 3, D i.succ S.F.nu e = 0 := nu_even oJ hA hK M he'
  have z2 : ∀ i : Fin 3, D i.succ S.kp e = 0 := kp_even oJ hA hK M he'
  have z3 : ∀ i : Fin 3, D i.succ S.F.mu e = 0 := mu_even oJ hA hK M he'
  have z1' : ∀ i : Fin 3, D i.succ S'.F.nu e = 0 := nu_even oJ hA hK M' he'
  have z2' : ∀ i : Fin 3, D i.succ S'.kp e = 0 := kp_even oJ hA hK M' he'
  have z3' : ∀ i : Fin 3, D i.succ S'.F.mu e = 0 := mu_even oJ hA hK M' he'
  have kk : S'.kk e = S.kk e := s_kk s he
  have gg : S'.grow e = S.grow e := s_grow s he
  have mm : S'.mb e = S.mb e := s_mb s he
  have qq : S'.q e = S.q e := s_q s he
  have rr : S'.root e = S.root e := s_root s he
  -- gravity's part
  have k1 := Kin_named M' he' X; have k2 := Kin_named M he' X
  rw [nN, hh, kk, gg, mm, qq, rr] at k1
  have g := (k1.fun_sub k2).div_const (16 * Real.pi * w.c.G)
  -- the push's part
  have pp : HasDerivAt (fun r : ℝ => √(Matrix.of (S.h e + r • X)).det * ((∑ i : Fin 3, S'.F.P e i * D i.succ S.Y e - S.N e * Wr w.c (w.thr (S.F.mu e)) √(sq (S.h e + r • X) (S'.F.P e)))
      - (∑ i : Fin 3, S.F.P e i * D i.succ S.Y e - S.N e * Wr w.c (w.thr (S.F.mu e)) √(sq (S.h e + r • X) (S.F.P e))))) 0 0 := by
    by_cases z : S.pull w e = 0
    · have d0 := no_pull oJ hA hK M ht he z
      have z' : S'.pull w e = 0 := by rw [s_pull oJ hA hK M M' ht s he, z]
      have W := Wq_line w (S.F.mu e) (M.h.2 e he') X (S.F.P e) 0
      have W' := Wq_line w (S.F.mu e) (M.h.2 e he') X (S'.F.P e) 0
      have c : (w.par (S.F.mu e)).slope √(sq (S.h e) (S.F.P e)) = 0 := z
      have c' : (w.par (S.F.mu e)).slope √(sq (S.h e) (S'.F.P e)) = 0 := by rw [← z']; unfold Story.pull Story.p; rw [e3, hh]
      rw [c, zero_div, zero_mul] at W; rw [c', zero_div, zero_mul] at W'
      simp only [smul_zero, add_zero, Wr_eq] at W W'
      have we : Wr w.c (w.thr (S.F.mu e)) √(sq (S.h e) (S'.F.P e)) = Wr w.c (w.thr (S.F.mu e)) √(sq (S.h e) (S.F.P e)) := by
        have := s_W oJ hA hK M M' ht s he; unfold Story.W Story.p at this; rwa [e3, hh] at this
      have rt := root_turn (H := fun r : ℝ => S.h e + r • X) (X := X) (h := S.h e) (r0 := 0) (fun i j => by simpa using ((hasDerivAt_id' (0 : ℝ)).mul_const (X i j)).const_add (S.h e i j)) (by simp) (M.det he')
      simp only [d0, mul_zero, Finset.sum_const_zero]
      refine (rt.fun_mul (((W'.const_mul (S.N e)).const_sub 0).fun_sub ((W.const_mul (S.N e)).const_sub 0))).congr_deriv ?_
      simp only [zero_smul, add_zero, we]; ring
    · have : S'.F.P e = S.F.P e := s_P oJ hA hK M M' ht s he z
      rw [this]; simp only [sub_self, mul_zero]; exact hasDerivAt_const _ _
  refine ((g.fun_add pp).congr_of_eventuallyEq (Eventually.of_forall fun r => ?_)).congr_deriv ?_
  · unfold turn
    simp only [Act_line M he' _ r, Act_line M' he' _ r]
    simp only [mul_zero, add_zero, smul_zero, PiLp.zero_apply, z1, z2, z3, z1', z2', z3', Finset.sum_const_zero, Grav_split]
    have q1 : ∀ s0 : Fin 4 → Shape, (s0 + r • sX) 0 = s0 0 := fun s0 => by rw [Pi.add_apply, Pi.smul_apply, h0, smul_zero, add_zero]
    have q2 : Rest w.Lam (S.N e) (fun i => D i.succ S.N e) (S.h e + r • X) (sD S'.h e + r • sX) = Rest w.Lam (S.N e) (fun i => D i.succ S.N e) (S.h e + r • X) (sD S.h e + r • sX) := Rest_slopes _ _ _ _ fun m => by
      rw [Pi.add_apply, Pi.add_apply, s_sD s M M' ht he m]
    have yy : S'.Y e = S.Y e := yY e he
    simp only [q1, nN, hh, dN, dY', e1, kpe, e3, q2, yy]
    ring
  · rw [add_zero]; field_simp; ring
end two
end LCC13
