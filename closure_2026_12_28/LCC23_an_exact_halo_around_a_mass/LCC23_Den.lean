import LCC22_Den
import LCC23_Push
/-! THE FIRST CHANGE OF THE WHOLE DENSITY (without the matter), for a push of any strength. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC1 LCC2 LCC3 LCC13 LCC21 LCC22
open LCC10 (Shape Real3)
open LCC19.Whole (Big TT Den slip rt Runs Den_cd cd_rt cg cdg)
section
variable {n X y μ tau : ℝ} {a p y1 : Fin 3 → ℝ} {P Q ζ ξ : Space} (hn : 0 < n) (hX : 0 < X)
include hn hX
/-- the first change of the density, for each unit of volume -/
noncomputable def dL (w : Law) (tau n X : ℝ) (a p : Fin 3 → ℝ) (y : ℝ) (y1 : Fin 3 → ℝ) (μ : ℝ) (P Q ζ ξ : Space) (H : TT) (K : Fin 4 → TT) (fy fn fk fm : ℝ) (gy gn gk gm : Fin 3 → ℝ) (VP : Space) : ℝ :=
  bL n X a p (Matrix.of H) (fun c => Matrix.of (K c)) / (16 * Real.pi * w.c.G)
  + 1 / 2 * (-(H 0 0) / n ^ 2 + H 1 1 / X + (H 2 2 + H 3 3) / X) * ((P 0 * y1 0 + P 1 * y1 1 + P 2 * y1 2) - Wr w.c (w.thr μ) (pz X P) + y * (P 0 * a 0 + P 1 * a 1 + P 2 * a 2))
  + ((VP 0 * y1 0 + VP 1 * y1 1 + VP 2 * y1 2) + (P 0 * gy 0 + P 1 * gy 1 + P 2 * gy 2) + y * fn + fk * μ + (Q 0 * gk 0 + Q 1 * gk 1 + Q 2 * gk 2) + (ζ 0 * gn 0 + ζ 1 * gn 1 + ζ 2 * gn 2) + (ξ 0 * gm 0 + ξ 1 * gm 1 + ξ 2 * gm 2))
  - pg w.c (w.thr μ) (pz X P) * (((H 1 1 * P 0 ^ 2 + H 2 2 * P 1 ^ 2 + H 3 3 * P 2 ^ 2 + 2 * H 1 2 * P 0 * P 1 + 2 * H 1 3 * P 0 * P 2 + 2 * H 2 3 * P 1 * P 2) / 2 + X * (P 0 * VP 0 + P 1 * VP 1 + P 2 * VP 2)) / pz X P) - wd w.c (w.thr μ) (pz X P) * (tau * fm)
  + fy * (P 0 * a 0 + P 1 * a 1 + P 2 * a 2) + y * (VP 0 * a 0 + VP 1 * a 1 + VP 2 * a 2) + fk * (Q 0 * a 0 + Q 1 * a 1 + Q 2 * a 2)
  + y * ((P 0 * a 0 + P 1 * a 1 + P 2 * a 2) * H 0 0 / n ^ 2 - (P 0 * K 1 0 0 + P 1 * K 2 0 0 + P 2 * K 3 0 0) / (2 * n ^ 2))
set_option maxHeartbeats 1600000 in
theorem rden_line (w : Law) (hL : w.Lam = 0) (ht : HasDerivAt w.thr tau μ) (hP : 0 < P 0 ^ 2 + P 1 ^ 2 + P 2 ^ 2)
    {H : TT} {K : Fin 4 → TT} (hH : ∀ i j, H i j = H j i) (hK : ∀ c i j, K c i j = K c j i) (fy fn fk fm sp : ℝ) (gy gn gk gm : Fin 3 → ℝ) (VP VQ VZ VX : Space) :
    HasDerivAt (fun s : ℝ => Den w (rB n X a p y y1 μ P Q ζ ξ + s • ((H, K), ((fy, gy), (fn, gn), (fk, gk), (fm, gm)), (VP, VQ, VZ, VX), sp)))
      (n * √X * X * dL w tau n X a p y y1 μ P Q ζ ξ H K fy fn fk fm gy gn gk gm VP) 0 := by
  have r := rB_runs (a := a) (p := p) (y := y) (y1 := y1) (μ := μ) (P := P) (Q := Q) (ζ := ζ) (ξ := ξ) hn hX
  have R := rB_real (a := a) (p := p) (y := y) (y1 := y1) (μ := μ) (P := P) (Q := Q) (ζ := ζ) (ξ := ξ) hn hX
  obtain ⟨dT, hT⟩ := some_line (LCC3.cd_theta (n := 1) (g := fun z : Big => (Matrix.of z.1.1 : Tab)) (k := fun z : Big => fun c => Matrix.of (z.1.2 c)) cg r.1.ne r.2 cdg) ((H, K), ((fy, gy), (fn, gn), (fk, gk), (fm, gm)), (VP, VQ, VZ, VX), sp)
  obtain ⟨dq, hq⟩ := some_line ((cd_rt R).mul (LCC3.cd_lapse (n := 1) (g := fun z : Big => (Matrix.of z.1.1 : Tab)) cg r.1.ne r.2)) ((H, K), ((fy, gy), (fn, gn), (fk, gk), (fm, gm)), (VP, VQ, VZ, VX), sp)
  have rl : rt (fun i j => (sg n X X + (0 : ℝ) • Matrix.of H) i j) * lapse (sg n X X + (0 : ℝ) • Matrix.of H) ≠ 0 := by
    rw [zero_smul, add_zero]; exact mul_ne_zero (Real.sqrt_pos.2 R.det_pos).ne' (LCC8.lapse_pos r.2).ne'
  replace hT : HasDerivAt (fun s : ℝ => Theta (sg n X X + s • Matrix.of H) (bk n X a p + s • fun c => Matrix.of (K c))) dT 0 := hT
  replace hq : HasDerivAt (fun s : ℝ => rt (fun i j => (sg n X X + s • Matrix.of H) i j) * lapse (sg n X X + s • Matrix.of H)) dq 0 := hq
  have V := svol_line hn hX hX (H := Matrix.of H)
  have L := blag_line hn hX (a := a) (p := p) (H := Matrix.of H) (K := fun c => Matrix.of (K c)) hH hK
  have sl := fun c => bslip_line hn hX (a := a) (p := p) (H := Matrix.of H) (K := fun c => Matrix.of (K c)) c
  have W := W_go w ht hX hP (fun i j => H i.succ j.succ) VP fm
  have up : ∀ (U V : Space) (i : Fin 3), HasDerivAt (fun s : ℝ => (U + s • V) i) (V i) 0 := fun U V i => ln _ (V i)
  have T1 := (L.fun_sub (V.const_mul (2 * w.Lam))).div_const (16 * Real.pi * w.c.G)
  have S1 := HasDerivAt.fun_sum (u := Finset.univ) fun i _ => (up P VP i).fun_mul (ln (y1 i) (gy i))
  have S2 := HasDerivAt.fun_sum (u := Finset.univ) fun i _ => (up Q VQ i).fun_mul (ln 0 (gk i))
  have S3 := HasDerivAt.fun_sum (u := Finset.univ) fun i _ => (up ζ VZ i).fun_mul (ln 0 (gn i))
  have S4 := HasDerivAt.fun_sum (u := Finset.univ) fun i _ => (up ξ VX i).fun_mul (ln 0 (gm i))
  have T2 := V.fun_mul ((((((S1.fun_sub W).fun_add ((ln y fy).fun_mul (ln 0 fn))).fun_add ((ln 0 fk).fun_mul (ln μ fm))).fun_add S2).fun_add S3).fun_add S4)
  have U1 := HasDerivAt.fun_sum (u := Finset.univ) fun i _ => (up P VP i).fun_mul (sl i.succ)
  have U2 := HasDerivAt.fun_sum (u := Finset.univ) fun i _ => (up Q VQ i).fun_mul (sl i.succ)
  have T3 := V.fun_mul (((ln y fy).fun_mul U1).fun_add ((ln 0 fk).fun_mul U2))
  have Tq := (ln 0 sp).fun_div hq rl
  have T4 := (V.fun_mul (((hT.const_mul 4).fun_mul Tq).fun_sub ((Tq.fun_pow 2).const_mul 6))).div_const (16 * Real.pi * w.c.G)
  refine ((((T1.fun_add T2).fun_add T3).fun_add T4).congr_of_eventuallyEq (Eventually.of_forall fun s => rden_form w H K fy fn fk fm sp gy gn gk gm VP VQ VZ VX s)).congr_deriv ?_
  have v : LCC13.sq (fun i j => (if i = j then X else 0) + (0 : ℝ) * H i.succ j.succ) (P + (0 : ℝ) • VP) = X * (P 0 ^ 2 + P 1 ^ 2 + P 2 ^ 2) := by
    unfold LCC13.sq; simp only [Fin.sum_univ_three]; simp; ring
  have m0 : μ + 0 * fm = μ := by ring
  have sa := fun c => bslip_at hn hX (a := a) (p := p) c
  have hv := (sg_vol hn hX hX).symm
  rw [v, m0]
  have h12 : H 2 1 = H 1 2 := hH _ _
  have h13 : H 3 1 = H 1 3 := hH _ _
  have h23 : H 3 2 = H 2 3 := hH _ _
  unfold dL
  simp only [zero_smul, add_zero, zero_mul, sa, btheta hn hX, Fin.sum_univ_three, hv, hL]
  change _ = _
  rw [show √(X * (P 0 ^ 2 + P 1 ^ 2 + P 2 ^ 2)) = pz X P from rfl]
  generalize vol (sg n X X) = V0
  generalize Wr w.c (w.thr μ) (pz X P) = W0
  generalize pg w.c (w.thr μ) (pz X P) = pl
  generalize wd w.c (w.thr μ) (pz X P) = pw
  generalize pz X P = sP
  generalize bL n X a p (Matrix.of H) (fun c => Matrix.of (K c)) = b0
  simp [h12, h13, h23]
  ring
end
end LCC23
