import LCC13_A4
/-! G1: the state fixes clock and push. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}

/-- at or under the door the energy does not feel the mean charge -/
lemma deriv_low (w : Law) {m p : ℝ} (h : ContDiffAt ℝ 1 w.thr m) (hp : p ≤ door (w.par m)) : deriv (fun m => Wr w.c (w.thr m) p) m = 0 := by
  have G0 := w.c.hG; have pi := Real.pi_pos; have a0 := w.c.ha
  have q : 4 * Real.pi * w.c.G * p / w.c.a0 ≤ w.thr m := by
    have : p ≤ w.c.a0 * w.thr m / (4 * Real.pi * w.c.G) := hp
    rw [le_div_iff₀ (by positivity)] at this
    rw [div_le_iff₀ a0]; linarith
  have d := (Wr_low w.c (w.pos m) q).comp m (h.differentiableAt (by simp)).hasDerivAt
  rw [zero_mul] at d; exact d.deriv

theorem told (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J) (s : Same t S S') {lo hi d C : ℝ} (pc : Pace A t S S') (R : Reach w K A t S lo hi d C) : Told w t S S' := by
  have inJ : ∀ {e : Event}, e 0 = t → e 0 ∈ J := fun h => by rwa [h]
  have clock : ∀ e, e 0 = t → S'.N e = S.N e := fun e he => s_clock oJ hA hK M M' ht s pc R he
  have b := bulk_pos hA M ht
  have r := (troot M ht).fn; have y := (tY M ht).fn; have y' := (tY M' ht).fn
  have push : ∀ e, e 0 = t → S'.F.y e = S.F.y e := fun e he => by
    have T := (tY M' ht).sub (tY M ht)
    have n0 := fun e (he : e 0 = t) => M.N.2 e (inJ he)
    have o := fun (e' : Event) (he' : e' 0 = t) => one_number (fun e he => T.d he) (fun e he i => by
      rw [(tY M' ht).D_sub (tY M ht) i.succ he, s_dY oJ hA hK M M' ht s he, clock e he, div_self (n0 e he).ne', one_mul, sub_self]) he' he
    have a := Y_mean oJ hA hK M ht; have a' := Y_mean oJ hA hK M' ht
    have z : Sum A t (fun e => S.root e * (S'.Y e - S.Y e)) = 0 := by
      rw [Sum_congr (g := fun e => S'.root e * S'.Y e - S.root e * S.Y e) fun e he => by rw [s_root s he]; ring, Sum_sub ((troot M' ht).fn.mul y').c (r.mul y).c, a, a', sub_self]
    rw [Sum_congr (g := fun z => (S'.Y e - S.Y e) * S.root z) fun z hz => by rw [o z hz]; ring, Sum_mul] at z
    have u := (mul_eq_zero.1 z).resolve_right b.ne'
    unfold Story.Y at u; rw [clock e he, ← mul_sub] at u
    exact sub_eq_zero.1 ((mul_eq_zero.1 u).resolve_left (n0 e he).ne')
  refine ⟨clock, push, fun e he h => ?_, fun e he => ⟨s_nu oJ hA hK M M' ht s he, ?_, s_mu oJ hA hK M M' ht s he⟩⟩
  · rw [len_p M] at h
    have st := LCC9.steep (w.par (S.F.mu e)) le_rfl h.le
    rw [LCC9.slope_door, sub_zero] at st
    have G0 := w.c.hG; have pi := Real.pi_pos; have e0 := w.c.he
    have x : 0 < 4 * Real.pi * (w.par (S.F.mu e)).G / (1 + (w.par (S.F.mu e)).eps) := by
      show 0 < 4 * Real.pi * w.c.G / (1 + w.c.eps); positivity
    exact s_P oJ hA hK M M' ht s he ((mul_pos x (sub_pos.2 h)).trans_le st).ne'
  · have c0 : (Fin.cons t 0 : Event) 0 = t := rfl
    have a := kp_is oJ hA hK M ht; have a' := kp_is oJ hA hK M' ht
    have same : Sum A t (fun e => S'.root e * S'.N e * deriv (fun m => Wr w.c (w.thr m) (S'.p e)) (S'.F.mu e)) = Sum A t fun e => S.root e * S.N e * deriv (fun m => Wr w.c (w.thr m) (S.p e)) (S.F.mu e) := Sum_congr fun e he => by
      rw [s_root s he, clock e he, s_mu oJ hA hK M M' ht s he]; congr 1
      rcases s_p oJ hA hK M M' ht s he with h | ⟨h, h'⟩
      · rw [h]
      · have T := M.thr e (inJ he)
        rw [deriv_low w T h, deriv_low w T h']
    rw [same, ← a, s_bulk s] at a'
    have k0 := mul_right_cancel₀ b.ne' a'
    rw [← kp_num oJ hA hK M ht he, ← kp_num oJ hA hK M' ht he] at k0
    unfold Story.kp at k0; rw [clock e he] at k0
    exact mul_left_cancel₀ (M.N.2 e (inJ he)).ne' k0

/-- G1. THE STATE FIXES CLOCK AND PUSH -/
theorem g1 : G1 := fun _ _ _ _ _ _ _ _ _ _ _ _ oJ ht hA hK M M' s pc R => told oJ hA hK M M' ht s pc R
end LCC13
