import LCC18_NearFacts3
import LCC15_Test
/-! Beside the frozen statements, written after H1 to H6 were proved: with a gravity wave let in, too, the limit on the growth (`Reach.grows`) holds by itself, so it is no condition here. The energy condition is tried with one over the mean length along the sheets; the wave adds to it only what is not below zero.
With rest mass somewhere the growth lies above that limit, so with Lambda not below zero such a world never turns from growing to shrinking or back.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC18
open LCC1 LCC2 LCC3 LCC13 LCC15
open NearF
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}

section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J)
include oJ hA hK M F ht
/-- 16 pi G times the energy of matter, each bit over the length along the sheets where it is, is at most twice the growth's excess times a sum over the slice -/
lemma grows_sum : 16 * Real.pi * w.c.G * ∑ j, Rd A (fun q => Km K j q * Lg S j t q * Real.exp (-LB S t (LX S j t q))) ≤ 2 * (Lk S t ^ 2 / 3 - w.Lam) * Rd A fun x => Lr S t x * Lb S t x ^ 2 := by
  have Z := slc oJ hA hK M F ht
  have b0 := Z.b.1; have r0 := Z.r.2.2
  have cr := Z.r.1; have cQ := Z.Q.1; have cP := Z.P.1
  have cb : Continuous (Lb S t) := by rw [← funext Z.b.2]; exact Z.B.cont.rexp
  have d0 := w.pos (S.F.mu (pt t 0))
  have G := w.c.hG; have pi := Real.pi_pos
  have cW : Continuous fun x => Ws w.c (w.thr (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2) := (Ws_cont w.c d0).comp (cP.div (cb.pow 2) fun x => (pow_pos (b0 x) 2).ne')
  have T : Tst A (fun x => Real.exp (-LB S t x)) fun x => Real.exp (-LB S t x) * -deriv (LB S t) x :=
    ⟨fun x => (Z.B.d x).neg.exp, Z.B.cont.neg.rexp.mul Z.B.c.neg, fun x => by simp only [Z.B.p x]⟩
  have ex : ∀ x, Real.exp (-LB S t x) = (Lb S t x)⁻¹ := fun x => by rw [Real.exp_neg, Z.b.2]
  have E := flat_energy oJ hA hK M F ht T
  -- the left side is minus twice a sum of squares
  have L : Rd A (fun x => Lb S t x / Lr S t x * (4 * (Real.exp (-LB S t x) * -deriv (LB S t) x) * deriv (LB S t) x + 2 * Real.exp (-LB S t x) * deriv (LB S t) x ^ 2)) = -2 * Rd A fun x => deriv (LB S t) x ^ 2 / Lr S t x := by
    rw [← Rd_mul]; exact Rd_congr fun x => by rw [ex]; have := (b0 x).ne'; have := (r0 x).ne'; field_simp; ring
  have L0 : 0 ≤ Rd A fun x => deriv (LB S t) x ^ 2 / Lr S t x := Rd_nonneg hA.le fun x => div_nonneg (sq_nonneg _) (r0 x).le
  -- the slice's part of the right side: unequal growth and the push's energy are not below zero
  have R : -2 * (Lk S t ^ 2 / 3 - w.Lam) * Rd A (fun x => Lr S t x * Lb S t x ^ 2) ≤ Rd A fun x => Lr S t x * Real.exp (-LB S t x) * ((6 * LQ S t x ^ 2 + 2 * LZ S t x ^ 2) / Lb S t x ^ 3 + 2 * Lb S t x * LU S t x ^ 2 - 2 * (Lk S t ^ 2 / 3 - w.Lam) * Lb S t x ^ 3
      + 16 * Real.pi * w.c.G * Lb S t x ^ 3 * Ws w.c (w.thr (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2)) := by
    rw [← Rd_mul]
    refine Rd_mono hA.le ((cr.mul (cb.pow 2)).const_mul _) ((cr.mul T.cont).mul (((((cQ.pow 2).const_mul 6).add ((Z.Z.1.pow 2).const_mul 2)).div (cb.pow 3) fun x => (pow_pos (b0 x) 3).ne').add ((cb.const_mul 2).mul (Z.U.1.pow 2)) |>.sub ((cb.pow 3).const_mul _) |>.add (((cb.pow 3).const_mul _).mul cW))) fun x => ?_
    have b1 := b0 x; have r1 := r0 x; have e0 := Real.exp_pos (-LB S t x)
    have n1 : 0 ≤ Lr S t x * Real.exp (-LB S t x) * ((6 * LQ S t x ^ 2 + 2 * LZ S t x ^ 2) / Lb S t x ^ 3 + 2 * Lb S t x * LU S t x ^ 2) := by positivity
    have n2 : 0 ≤ Lr S t x * Real.exp (-LB S t x) * (16 * Real.pi * w.c.G * Lb S t x ^ 3 * Ws w.c (w.thr (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2)) :=
      mul_nonneg (by positivity) (mul_nonneg (by positivity) (Ws_nonneg w.c d0 _))
    have n3 : Lr S t x * Real.exp (-LB S t x) * (2 * (Lk S t ^ 2 / 3 - w.Lam) * Lb S t x ^ 3) = 2 * (Lk S t ^ 2 / 3 - w.Lam) * (Lr S t x * Lb S t x ^ 2) := by rw [ex]; field_simp
    linarith
  rw [L] at E
  linarith

/-- THE GROWTH LIMIT HOLDS BY ITSELF: `Reach.grows` is no condition in a world made of flat sheets -/
theorem grows_free {e : Event} (he : e 0 = t) : 3 * w.Lam ≤ S.grow e ^ 2 := by
  rw [grow_one oJ hA hK M ht he]
  have Z := slc oJ hA hK M F ht
  have b0 := Z.b.1; have r0 := Z.r.2.2
  have cb : Continuous (Lb S t) := by rw [← funext Z.b.2]; exact Z.B.cont.rexp
  have G := w.c.hG; have pi := Real.pi_pos
  have V : 0 < Rd A fun x => Lr S t x * Lb S t x ^ 2 := Rd_pos hA (Z.r.1.mul (cb.pow 2)) (fun x => (mul_pos (r0 x) (pow_pos (b0 x) 2)).le) (x := 0) ⟨le_rfl, hA.le⟩ (mul_pos (r0 0) (pow_pos (b0 0) 2))
  have m : 0 ≤ ∑ j, Rd A (fun q => Km K j q * Lg S j t q * Real.exp (-LB S t (LX S j t q))) := Finset.sum_nonneg fun j _ => Rd_nonneg hA.le fun q => mul_nonneg (mul_nonneg (hK.pos j _).1 (Real.sqrt_nonneg _)) (Real.exp_pos _).le
  have a := (mul_nonneg (by positivity : (0 : ℝ) ≤ 16 * Real.pi * w.c.G) m).trans (grows_sum oJ hA hK M F ht)
  have := nonneg_of_mul_nonneg_left a V
  linarith

/-- with rest mass somewhere the growth is above that limit -/
theorem grows_more (mass : ∃ j x, 0 < (K j).M x) {e : Event} (he : e 0 = t) : 3 * w.Lam < S.grow e ^ 2 := by
  rw [grow_one oJ hA hK M ht he]
  have Z := slc oJ hA hK M F ht
  have b0 := Z.b.1; have r0 := Z.r.2.2
  have cb : Continuous (Lb S t) := by rw [← funext Z.b.2]; exact Z.B.cont.rexp
  have G := w.c.hG; have pi := Real.pi_pos
  have V : 0 < Rd A fun x => Lr S t x * Lb S t x ^ 2 := Rd_pos hA (Z.r.1.mul (cb.pow 2)) (fun x => (mul_pos (r0 x) (pow_pos (b0 x) 2)).le) (x := 0) ⟨le_rfl, hA.le⟩ (mul_pos (r0 0) (pow_pos (b0 0) 2))
  obtain ⟨j, x, hx⟩ := mass
  obtain ⟨cK, pK, K0, _⟩ := stuff_flat hK j
  have hx' : 0 < Km K j (x 0) := by
    have a := (F.stuff j (Fin.cons 0 fun i => x i)).1
    have p : place (Fin.cons 0 fun i => x i : Event) = x := by ext i; simp [place]
    have q : lane (Fin.cons 0 fun i => x i : Event) = pt 0 (x 0) := by rw [lane_pt]; rfl
    rw [p, q] at a; unfold Km; rwa [← a]
  obtain ⟨y, hy, ey⟩ := inbox hA pK (x 0)
  have m : 0 < ∑ j, Rd A (fun q => Km K j q * Lg S j t q * Real.exp (-LB S t (LX S j t q))) := by
    refine Finset.sum_pos' (fun j _ => Rd_nonneg hA.le fun q => mul_nonneg (mul_nonneg (hK.pos j _).1 (Real.sqrt_nonneg _)) (Real.exp_pos _).le) ⟨j, Finset.mem_univ _, ?_⟩
    have cX := (Z.X j).1; have cw := (Z.w j).1
    have cg : Continuous (Lg S j t) := (continuous_const.add ((cw.pow 2).div ((cb.comp cX).pow 2) fun q => (pow_pos (b0 _) 2).ne')).sqrt
    refine Rd_pos hA ((cK.mul cg).mul (Z.B.cont.comp cX).neg.rexp) (fun q => mul_nonneg (mul_nonneg (K0 q) (Real.sqrt_nonneg _)) (Real.exp_pos _).le) hy ?_
    exact mul_pos (mul_pos (by rwa [← ey]) (Real.sqrt_pos.2 (by positivity))) (Real.exp_pos _)
  have a := (mul_pos (by positivity : (0 : ℝ) < 16 * Real.pi * w.c.G) m).trans_le (grows_sum oJ hA hK M F ht)
  have := (pos_iff_pos_of_mul_pos a).2 V
  linarith
end eqs

/-- NO TURNING BACK: with rest mass somewhere and Lambda not below zero the even growth is nowhere zero -/
theorem never_turns (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S) (mass : ∃ j x, 0 < (K j).M x) (L : 0 ≤ w.Lam) : ∀ e, e 0 ∈ J → S.grow e ≠ 0 := fun e he z => by
  have := grows_more oJ hA hK M F he mass (e := e) rfl
  rw [z] at this; norm_num at this; linarith
#print axioms grows_free
#print axioms never_turns
end LCC18
