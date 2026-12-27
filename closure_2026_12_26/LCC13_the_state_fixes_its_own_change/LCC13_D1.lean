import LCC13_A2
import LCC13_Duo
/-! THE EXACT INEQUALITY between two motions at one moment, from the equations of the slice: one inequality at each place (the push is convex), then sums. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump

/-- as `fn`, with quotients by what is at hand as not zero -/
macro "fnd" : tactic => `(tactic| repeat' first | assumption | exact Fn.const _ | with_reducible apply Fn.add | with_reducible apply Fn.sub | with_reducible apply Fn.mul | with_reducible apply Fn.div | with_reducible apply Fn.neg | with_reducible apply Fn.pow | (with_reducible apply Fn.fin; intro _) | with_reducible apply_assumption)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t u : ℝ}

/-- the inequality at one place, numbers only. a = r'/l; pq, qp: P' on the slopes of Y, P on those of Y'; x, y: the sizes of P' in h and of P in h'; Wx = W_mu'(p), Wy = W_mu(p') -/
lemma duo_alg {r a l N N' p p' v v' W W' x y Wx Wy pq qp : ℝ} (r0 : 0 < r) (a0 : 0 < a) (l0 : 0 < l) (n0 : 0 < N) (n0' : 0 < N')
    (h1 : pq ≤ N * v * x) (h2 : qp ≤ N' * v' * y) (t1 : v' * (p - p') ≤ Wx - W') (t2 : v * (p' - p) ≤ Wy - W) :
    (N' * l - N) * (a * l / l * W' - r * W) + a * l * N' * (v' * p' - W') * (1 - l * r / (a * l)) - r * N * (v * p - W) * (a * l / (l * r) - 1)
      - (r * N' * v' * (y - l * p) + a * l * N * v * (x - p' / l) + N' * l * r * (Wx - W) + N * (a * l / l) * (Wy - W'))
      ≤ a * l * (N' * v' * p' - pq) - r * (qp - N * v * p) := by
  have e1 : a * l / l = a := by field_simp
  have e2 : a * l * N' * (v' * p' - W') * (1 - l * r / (a * l)) = N' * (v' * p' - W') * (a * l - l * r) := by field_simp
  have e3 : r * N * (v * p - W) * (a * l / (l * r) - 1) = N * (v * p - W) * (a - r) := by field_simp
  have e4 : a * l * N * v * (x - p' / l) = a * l * N * v * x - a * N * v * p' := by field_simp
  rw [e1, e2, e3, e4]
  have k1 := mul_le_mul_of_nonneg_left h1 (mul_pos a0 l0).le
  have k2 := mul_le_mul_of_nonneg_left h2 r0.le
  have k3 := mul_le_mul_of_nonneg_left t1 (mul_pos (mul_pos n0' l0) r0).le
  have k4 := mul_le_mul_of_nonneg_left t2 (mul_pos n0 a0).le
  linarith

section one
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J)
include oJ hA hK M he
/-- any flux on the slopes of the potential -/
lemma flux_on (Q : Space) : ∑ i, Q i * D i.succ S.Y e = S.N e * (S.pull w e / S.p e) * bil (S.h e) (S.F.P e) Q := by
  rw [bil_low, Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => by rw [push_eq oJ hA hK M he i]; simp only [fun l => M.symm he l i]; ring
lemma flux_own : ∑ i, S.F.P e i * D i.succ S.Y e = S.N e * S.pull w e * S.p e := by
  rw [flux_on oJ hA hK M he, ← p_sq (M.h.2 e he)]
  by_cases z : S.p e = 0
  · rw [z]; simp
  · field_simp
lemma flux_le (Q : Space) : ∑ i, Q i * D i.succ S.Y e ≤ S.N e * S.pull w e * √(sq (S.h e) Q) := by
  have n0 := M.N.2 e he; have v0 : 0 ≤ S.pull w e := pull_nonneg
  have p0 : 0 ≤ S.p e := p_nonneg'
  rw [flux_on oJ hA hK M he]
  rcases p0.eq_or_lt with z | z
  · rw [← z]; simp; positivity
  · have H := M.h.2 e he
    have c := bil_cs H (S.F.P e) Q
    rw [← p_sq H, ← Real.sq_sqrt (bil_nonneg H Q), ← mul_pow] at c
    have b := (abs_le_of_sq_le_sq' c (by positivity)).2
    have b' : bil (S.h e) (S.F.P e) Q ≤ S.p e * √(sq (S.h e) Q) := b
    calc _ ≤ S.N e * (S.pull w e / S.p e) * (S.p e * √(sq (S.h e) Q)) := mul_le_mul_of_nonneg_left b' (by positivity)
      _ = _ := by field_simp
end one

theorem exact_duo (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (hu : u ∈ J) {lam : Event → ℝ} (l0 : ∀ e, e 0 = u → 0 < lam e) (l1 : Test A u lam) :
    E1 S S' lam A u - E2 w S S' lam A u - 16 * Real.pi * w.c.G * E3 K S S' lam A u + C1 w S S' lam A u - 2 * C2 S S' lam A u - 2 * C3 w S S' lam A u - 8 * Real.pi * w.c.G * C4 K S S' lam A u
      + Real.pi * w.c.G * C5 S S' lam A u - 16 * Real.pi * w.c.G * Q2 K S S' A u - 16 * Real.pi * w.c.G * Er w S S' lam A u ≤ 0 := by
  have G0 := w.c.hG; have pi := Real.pi_pos
  have inJ : ∀ {e : Event}, e 0 = u → e 0 ∈ J := fun h => by rwa [h]
  have r0 : ∀ e, e 0 = u → 0 < S.root e := fun e he => root_pos M (inJ he)
  have r0' : ∀ e, e 0 = u → 0 < S'.root e := fun e he => root_pos M' (inJ he)
  have ln : ∀ e, e 0 = u → lam e ≠ 0 := fun e he => (l0 e he).ne'
  have rn' : ∀ e, e 0 = u → S'.root e ≠ 0 := fun e he => (r0' e he).ne'
  have lrn : ∀ e, e 0 = u → lam e * S.root e ≠ 0 := fun e he => (mul_pos (l0 e he) (r0 e he)).ne'
  have gn : ∀ j e, e 0 = u → S.gam j e ≠ 0 := fun j e he => by have := gam_one M (inJ he) j; linarith
  have gn' : ∀ j e, e 0 = u → S'.gam j e ≠ 0 := fun j e he => by have := gam_one M' (inJ he) j; linarith
  -- the tests
  have Tdu : Test A u (du S S' lam) := ((tN M' hu).mul l1).sub (tN M hu)
  have Tdul : Test A u fun e => du S S' lam e / lam e := Tdu.div l1 ln
  have Tdg : Test A u (dg S S' lam) := ((troot M' hu).div (l1.mul (troot M hu)) lrn).sub (Test.const 1)
  have Tdh : Test A u (dh S S' lam) := (Test.const 1).sub ((l1.mul (troot M hu)).div (troot M' hu) rn')
  have TdY : Test A u (dY S S') := (tY M' hu).sub (tY M hu)
  -- what may be summed
  have r := (troot M hu).fn; have r' := (troot M' hu).fn; have n := (tN M hu).fn; have n' := (tN M' hu).fn; have fl := l1.fn
  have q := fun i j => (tq M hu i j).fn; have q' := fun i j => (tq M' hu i j).fn; have dn := fun i : Fin 3 => (tN M hu).dfn i.succ; have dn' := fun i : Fin 3 => (tN M' hu).dfn i.succ
  have kk := (tkk M hu).fn; have kk' := (tkk M' hu).fn; have g := (tgrow M hu).fn; have g' := (tgrow M' hu).fn; have y := (tY M hu).fn; have y' := (tY M' hu).fn
  have nu := (tnu M hu).fn; have nu' := (tnu M' hu).fn; have p := fp M hu; have p' := fp M' hu; have fw := fW M hu; have fw' := fW M' hu; have v := fpull M hu; have v' := fpull M' hu
  have H := fH M hu; have H' := fH M' hu; have P := fP M hu; have P' := fP M' hu
  have fdu := Tdu.fn; have fdul := Tdul.fn; have fdg := Tdg.fn; have fdh := Tdh.fn; have fdY := TdY.fn
  have ddu := fun i : Fin 3 => Tdu.dfn i.succ; have ddul := fun i : Fin 3 => Tdul.dfn i.succ; have ddg := fun i : Fin 3 => Tdg.dfn i.succ; have ddh := fun i : Fin 3 => Tdh.dfn i.succ; have ddY := fun i : Fin 3 => TdY.dfn i.succ
  have L : Fn A u fun e => L3 (S.q e) (sD S.h e) := ⟨fun e he => (L3_c1 M (inJ he)).continuousAt, fun e i => by simp only [glue_q M e i, glue_sD M e i]⟩
  have L' : Fn A u fun e => L3 (S'.q e) (sD S'.h e) := ⟨fun e he => (L3_c1 M' (inJ he)).continuousAt, fun e i => by simp only [glue_q M' e i, glue_sD M' e i]⟩
  have F : ∀ i, Fn A u fun e => Fl (S.q e) (sD S.h e) i := fun i => ⟨fun e he => (Fl_c1 M (inJ he) i).continuousAt, fun e i => by simp only [glue_q M e i, glue_sD M e i]⟩
  have F' : ∀ i, Fn A u fun e => Fl (S'.q e) (sD S'.h e) i := fun i => ⟨fun e he => (Fl_c1 M' (inJ he) i).continuousAt, fun e i => by simp only [glue_q M' e i, glue_sD M' e i]⟩
  have fMM := fM hK u; have fmm := fm hK u; have fg := fgam M hu; have fg' := fgam M' hu
  have hh := fun i j => (th M hu i j).fn; have hh' := fun i j => (th M' hu i j).fn
  have wr : ∀ {S S' : Story k}, Motion w K J A S → Motion w K J A S' → Fn A u fun e => Wr w.c (w.thr (S'.F.mu e)) (S.p e) := fun {S S'} M M' => by
    refine ⟨fun e he => ?_, fun e i => by simp only [(tmu M' hu).glue e i, glue_p M e i]⟩
    exact ContinuousAt.comp (g := fun z : ℝ × ℝ => Wr w.c z.1 z.2) (f := fun e => (w.thr (S'.F.mu e), S.p e)) (Wr_c1 w.c (w.pos _) _).continuousAt
      ((ContinuousAt.comp (g := w.thr) (M'.thr e (inJ he)).continuousAt ((tmu M' hu).cs e he)).prodMk (p_ca M (inJ he)))
  have w1 := wr M M; have w2 := wr M M'; have w3 := wr M' M; have w4 := wr M' M'
  have sx : Fn A u fun e => √(sq (S.h e) (S'.F.P e)) := by unfold sq; exact Fn.sqrt (by fnd)
  have sy : Fn A u fun e => √(sq (S'.h e) (S.F.P e)) := by unfold sq; exact Fn.sqrt (by fnd)
  -- 1. charge
  have c := charge_eq oJ hA hK M hu TdY; have c' := charge_eq oJ hA hK M' hu TdY
  have q2 : Q2 K S S' A u = Sum A u (fun e => S'.root e * (∑ i, S'.F.P e i * D i.succ (dY S S') e + S'.F.nu e * dY S S' e)) - Sum A u (fun e => S.root e * (∑ i, S.F.P e i * D i.succ (dY S S') e + S.F.nu e * dY S S' e)) := by
    rw [c, c', ← Finset.sum_sub_distrib]; refine Finset.sum_congr rfl fun j _ => ?_
    have a := fspot M hu j fdY; have a' := fspot M' hu j fdY; have m := fmm j
    rw [← SFsub (by fnd) (by fnd)]; exact Sum_congr fun e _ => by ring
  -- 2. at each place
  let er : Event → ℝ := fun e => S.root e * S'.N e * S'.pull w e * (√(sq (S'.h e) (S.F.P e)) - lam e * S.p e) + S'.root e * S.N e * S.pull w e * (√(sq (S.h e) (S'.F.P e)) - S'.p e / lam e)
    + S'.N e * lam e * S.root e * (Wr w.c (w.thr (S'.F.mu e)) (S.p e) - Wr w.c (w.thr (S.F.mu e)) (S.p e)) + S.N e * (S'.root e / lam e) * (Wr w.c (w.thr (S.F.mu e)) (S'.p e) - Wr w.c (w.thr (S'.F.mu e)) (S'.p e))
  have at1 : ∀ e, e 0 = u → du S S' lam e * (S'.root e / lam e * S'.W w e - S.root e * S.W w e) + S'.root e * S'.N e * S'.H w e * dh S S' lam e - S.root e * S.N e * S.H w e * dg S S' lam e - er e
      + (S'.root e * S'.F.nu e - S.root e * S.F.nu e) * dY S S' e
      ≤ S'.root e * (∑ i, S'.F.P e i * D i.succ (dY S S') e + S'.F.nu e * dY S S' e) - S.root e * (∑ i, S.F.P e i * D i.succ (dY S S') e + S.F.nu e * dY S S' e) := fun e he => by
    have hJ := inJ he
    have s : ∀ Q : Space, ∑ i, Q i * D i.succ (dY S S') e = ∑ i, Q i * D i.succ S'.Y e - ∑ i, Q i * D i.succ S.Y e := fun Q => by
      rw [← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => by
        rw [show D i.succ (dY S S') e = D i.succ S'.Y e - D i.succ S.Y e from (tY M' hu).D_sub (tY M hu) i.succ he]; ring
    have h1 := flux_le oJ hA hK M hJ (S'.F.P e); have h2 := flux_le oJ hA hK M' hJ (S.F.P e)
    have t1 : S'.pull w e * (S.p e - S'.p e) ≤ Wr w.c (w.thr (S'.F.mu e)) (S.p e) - S'.W w e := (w.par (S'.F.mu e)).W_tangent
    have t2 : S.pull w e * (S'.p e - S.p e) ≤ Wr w.c (w.thr (S.F.mu e)) (S'.p e) - S.W w e := (w.par (S.F.mu e)).W_tangent
    have ll := l0 e he
    have k := duo_alg (r0 e he) (div_pos (r0' e he) ll) ll (M.N.2 e hJ) (M'.N.2 e hJ) h1 h2 t1 t2
    rw [div_mul_cancel₀ _ ll.ne'] at k
    rw [s, s, flux_own oJ hA hK M hJ, flux_own oJ hA hK M' hJ]
    have k' : du S S' lam e * (S'.root e / lam e * S'.W w e - S.root e * S.W w e) + S'.root e * S'.N e * S'.H w e * dh S S' lam e - S.root e * S.N e * S.H w e * dg S S' lam e - er e
        ≤ S'.root e * (S'.N e * S'.pull w e * S'.p e - ∑ i, S'.F.P e i * D i.succ S.Y e) - S.root e * (∑ i, S.F.P e i * D i.succ S'.Y e - S.N e * S.pull w e * S.p e) := k
    linarith
  -- 3. summed
  have fer : Fn A u er := by simp only [er]; fnd
  have s3 := SFle (A := A) (t := u) (by fnd) (by fnd) at1
  rw [SFadd (by fnd) (by fnd), SFsub (by fnd) (by fnd), SFsub (by fnd) (by fnd), SFadd (by fnd) (by fnd), SFsub (by fnd) (by fnd), ← q2] at s3
  have hEr : Er w S S' lam A u = Sum A u er := rfl
  rw [← hEr] at s3
  -- 4. energy
  have a := energy_eq oJ hA hK M hu Tdu; have a' := energy_eq oJ hA hK M' hu Tdul
  have e1 : E1 S S' lam A u = Sum A u (fun e => S'.root e * (du S S' lam e / lam e * L3 (S'.q e) (sD S'.h e) - ∑ i : Fin 3, D i.succ (fun z => du S S' lam z / lam z) e * Fl (S'.q e) (sD S'.h e) i))
      - Sum A u (fun e => S.root e * (du S S' lam e * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ (du S S' lam) e * Fl (S.q e) (sD S.h e) i)) := SFsub (by fnd) (by fnd)
  have e2 : Sum A u (fun e => S'.root e * (du S S' lam e / lam e) * (S'.kk e - S'.grow e ^ 2 + 2 * w.Lam + 16 * Real.pi * w.c.G * S'.W w e)) - Sum A u (fun e => S.root e * du S S' lam e * (S.kk e - S.grow e ^ 2 + 2 * w.Lam + 16 * Real.pi * w.c.G * S.W w e))
      = E2 w S S' lam A u + 16 * Real.pi * w.c.G * Sum A u fun e => du S S' lam e * (S'.root e / lam e * S'.W w e - S.root e * S.W w e) := by
    unfold E2; rw [← Sum_mul, ← SFsub (by fnd) (by fnd), ← SFadd (by fnd) (by fnd)]; exact Sum_congr fun e _ => by ring
  have e3 : E3 K S S' lam A u = ∑ j, Sum A u (fun e => (K j).M (place e) * S'.gam j e * (du S S' lam (spot (S'.F.v j) e) / lam (spot (S'.F.v j) e))) - ∑ j, Sum A u fun e => (K j).M (place e) * S.gam j e * du S S' lam (spot (S.F.v j) e) := by
    unfold E3; rw [← Finset.sum_sub_distrib]; refine Finset.sum_congr rfl fun j _ => ?_
    have b := fspot M hu j fdu; have b' := fspot M' hu j fdul; have m := fMM j; have x := fg j; have x' := fg' j
    rw [← SFsub (by fnd) (by fnd)]; exact Sum_congr fun e _ => by ring
  -- 5. the clock's rate
  have b := clock_eq oJ hA hK M hu Tdg; have b' := clock_eq oJ hA hK M' hu Tdh
  have c2 : C2 S S' lam A u = Sum A u (fun e => S'.root e * ∑ i : Fin 3, ∑ j : Fin 3, S'.q e i j * D i.succ S'.N e * D j.succ (dh S S' lam) e) - Sum A u (fun e => S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ (dg S S' lam) e) := SFsub (by fnd) (by fnd)
  have c3 : C3 w S S' lam A u = Sum A u (fun e => S'.root e * S'.N e * dh S S' lam e * (S'.kk e - w.Lam)) - Sum A u (fun e => S.root e * S.N e * dg S S' lam e * (S.kk e - w.Lam)) := SFsub (by fnd) (by fnd)
  have c4 : C4 K S S' lam A u = ∑ j, Sum A u (fun e => (K j).M (place e) * (2 * S'.gam j e - 1 / S'.gam j e) * (S'.N (spot (S'.F.v j) e) * dh S S' lam (spot (S'.F.v j) e)))
      - ∑ j, Sum A u fun e => (K j).M (place e) * (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * dg S S' lam (spot (S.F.v j) e)) := by
    unfold C4; rw [← Finset.sum_sub_distrib]; refine Finset.sum_congr rfl fun j _ => ?_
    have z := fspot M hu j fdg; have z' := fspot M' hu j fdh; have zn := fspot M hu j n; have zn' := fspot M' hu j n'; have m := fMM j; have x := fg j; have x' := fg' j
    have xn := gn j; have xn' := gn' j
    rw [← SFsub (by fnd) (by fnd)]; exact Sum_congr fun e _ => by ring
  have c5 : C5 S S' lam A u = -24 * (Sum A u (fun e => S'.root e * S'.F.nu e * S'.Y e * dh S S' lam e) - Sum A u fun e => S.root e * S.F.nu e * S.Y e * dg S S' lam e) + 16 * Sum A u fun e => (S'.root e * S'.F.nu e - S.root e * S.F.nu e) * dY S S' e := by
    unfold C5; rw [← SFsub (by fnd) (by fnd), ← Sum_mul, ← Sum_mul, ← SFadd (by fnd) (by fnd)]
  -- 6. together
  have s6 := mul_le_mul_of_nonneg_left s3 (by positivity : 0 ≤ 16 * Real.pi * w.c.G)
  rw [c2, c3, c4, c5, e1, e3]; unfold C1
  linarith
end LCC13
