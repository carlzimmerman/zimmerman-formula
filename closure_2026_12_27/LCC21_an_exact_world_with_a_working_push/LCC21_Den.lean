import LCC21_Grav2
import LCC21_Push
/-! THE FIRST CHANGE OF THE WHOLE DENSITY about a place of a resting sheet world, under any change of all fields but the places of matter, all ten parts of the metric free. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3 LCC13
open LCC10 (Shape Real3)
open LCC19.Whole (Big TT Den slip rt Runs Den_cd cd_rt cg cdg)

/-- a vector along the height -/
noncomputable abbrev up1 (x : ℝ) : Space := EuclideanSpace.single 0 x
/-- what the action reads at a place of a resting sheet world -/
noncomputable def sB (n X Z a p q y y1 ν κ κ1 μ P Q ζ ξ : ℝ) : Big :=
  ((fun i j => sg n X Z i j, fun c i j => sk n X Z a p q c i j), ((y, fun i => if i = 0 then y1 else 0), (ν, fun _ => 0), (κ, fun i => if i = 0 then κ1 else 0), (μ, fun _ => 0)), (up1 P, up1 Q, up1 ζ, up1 ξ), 0)

/-- along a line, what is smooth has some slope -/
lemma some_line {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {F : E → ℝ} {B : E} (h : ContDiffAt ℝ 1 F B) (δ : E) : ∃ d, HasDerivAt (fun s : ℝ => F (B + s • δ)) d 0 := by
  have l0 : HasDerivAt (fun s : ℝ => B + s • δ) δ 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const δ).const_add B
  exact ⟨_, HasFDerivAt.comp_hasDerivAt (0 : ℝ) (by rw [zero_smul, add_zero]; exact (h.differentiableAt (by simp)).hasFDerivAt) l0⟩
lemma ln (x y : ℝ) : HasDerivAt (fun s : ℝ => x + s * y) y 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).mul_const y).const_add x

section
variable {n X Z a p q y y1 ν κ κ1 μ P Q ζ ξ tau : ℝ} (hn : 0 < n) (hX : 0 < X) (hZ : 0 < Z)
include hn hX hZ
lemma sB_runs : Runs (Matrix.of (sB n X Z a p q y y1 ν κ κ1 μ P Q ζ ξ).1.1) := ⟨sg_neg hn hX hZ, sg_i00 hn hX hZ⟩
lemma sB_real : Real3 fun i j => (sB n X Z a p q y y1 ν κ κ1 μ P Q ζ ξ).1.1 i.succ j.succ := by
  have : (Matrix.of fun i j : Fin 3 => (sB n X Z a p q y y1 ν κ κ1 μ P Q ζ ξ).1.1 i.succ j.succ) = Matrix.diagonal ![X, Z, Z] := by
    ext i j; show sg n X Z i.succ j.succ = _
    rw [sg_apply, Matrix.diagonal_apply]; simp only [Fin.succ_inj]; fin_cases i <;> rfl
  unfold LCC10.Real3; rw [this]
  refine Matrix.PosDef.diagonal fun i => ?_
  fin_cases i <;> simpa

omit hn hX hZ in
/-- the four parts of the density along a change -/
lemma den_form (w : Law) (H : TT) (K : Fin 4 → TT) (fy fn fk fm sp : ℝ) (gy gn gk gm : Fin 3 → ℝ) (VP VQ VZ VX : Space) (s : ℝ) :
    Den w (sB n X Z a p q y y1 ν κ κ1 μ P Q ζ ξ + s • ((H, K), ((fy, gy), (fn, gn), (fk, gk), (fm, gm)), (VP, VQ, VZ, VX), sp)) =
      (Lag (sg n X Z + s • Matrix.of H) (sk n X Z a p q + s • fun c => Matrix.of (K c)) - 2 * w.Lam * vol (sg n X Z + s • Matrix.of H)) / (16 * Real.pi * w.c.G)
      + vol (sg n X Z + s • Matrix.of H) * ((∑ i : Fin 3, (up1 P + s • VP) i * ((if i = 0 then y1 else 0) + s * gy i))
          - Wr w.c (w.thr (μ + s * fm)) √(LCC13.sq (fun i j => (if i = j then ![X, Z, Z] i else 0) + s * H i.succ j.succ) (up1 P + s • VP)) + (y + s * fy) * (ν + s * fn) + (κ + s * fk) * (μ + s * fm)
          + (∑ i : Fin 3, (up1 Q + s • VQ) i * ((if i = 0 then κ1 else 0) + s * gk i)) + (∑ i : Fin 3, (up1 ζ + s • VZ) i * (0 + s * gn i)) + ∑ i : Fin 3, (up1 ξ + s • VX) i * (0 + s * gm i))
      + vol (sg n X Z + s • Matrix.of H) * ((y + s * fy) * (∑ i : Fin 3, (up1 P + s • VP) i * (slip (fun i j => (sg n X Z + s • Matrix.of H) i j) (fun c i j => (sk n X Z a p q + s • fun c => Matrix.of (K c)) c i j) i.succ / lapse (Matrix.of fun i j => (sg n X Z + s • Matrix.of H) i j)))
          + (κ + s * fk) * ∑ i : Fin 3, (up1 Q + s • VQ) i * (slip (fun i j => (sg n X Z + s • Matrix.of H) i j) (fun c i j => (sk n X Z a p q + s • fun c => Matrix.of (K c)) c i j) i.succ / lapse (Matrix.of fun i j => (sg n X Z + s • Matrix.of H) i j)))
      + vol (sg n X Z + s • Matrix.of H) * (4 * Theta (sg n X Z + s • Matrix.of H) (sk n X Z a p q + s • fun c => Matrix.of (K c)) * ((0 + s * sp) / (rt (fun i j => (sg n X Z + s • Matrix.of H) i j) * lapse (sg n X Z + s • Matrix.of H)))
          - 6 * ((0 + s * sp) / (rt (fun i j => (sg n X Z + s • Matrix.of H) i j) * lapse (sg n X Z + s • Matrix.of H))) ^ 2) / (16 * Real.pi * w.c.G) := by
  have e : (fun i j : Fin 3 => (if i = j then ![X, Z, Z] i else 0) + s * H i.succ j.succ) = fun i j => sg n X Z i.succ j.succ + s * H i.succ j.succ := by
    funext i j; rw [sg_apply]; simp only [Fin.succ_inj]; congr 1
  have u : ∀ (A B : Fin 3 → ℝ) (l : ℝ), ∑ i, A i * (B i / l) = (∑ i, A i * B i) / l := fun A B l => by
    rw [Finset.sum_div]; exact Finset.sum_congr rfl fun i _ => (mul_div_assoc _ _ _).symm
  rw [e, u, u]
  have z : ∀ x y : ℝ, x - y = x - 0 * (vol (sg n X Z + s • Matrix.of H) * Theta (sg n X Z + s • Matrix.of H) (sk n X Z a p q + s • fun c => Matrix.of (K c)) ^ 2) - y := fun x y => by ring
  rw [z (Lag _ _)]
  rfl

set_option maxHeartbeats 800000 in
theorem den_line (w : Law) (ht : HasDerivAt w.thr tau μ) (hr : kk w.c * (√X * |P|) < w.thr μ + w.c.eps * w.thr μ)
    {H : TT} {K : Fin 4 → TT} (hH : ∀ i j, H i j = H j i) (hK : ∀ c i j, K c i j = K c j i) (fy fn fk fm sp : ℝ) (gy gn gk gm : Fin 3 → ℝ) (VP VQ VZ VX : Space) :
    HasDerivAt (fun s : ℝ => Den w (sB n X Z a p q y y1 ν κ κ1 μ P Q ζ ξ + s • ((H, K), ((fy, gy), (fn, gn), (fk, gk), (fm, gm)), (VP, VQ, VZ, VX), sp)))
      (n * √X * Z * (((-(q * (q - 2 * a)) / (n ^ 2 * X) * H 0 0 - q * (2 * a + q) / X ^ 2 * H 1 1 - q ^ 2 / (X * Z) * (H 2 2 + H 3 3)
          + (p + 2 * q - a) / (n ^ 2 * X) * K 0 0 1 - 2 * q / (n ^ 2 * X) * K 1 0 0 + (a + q) / (X * Z) * (K 1 2 2 + K 1 3 3) - (a + p) / (X * Z) * (K 2 1 2 + K 3 1 3))
          - w.Lam * (-(H 0 0) / n ^ 2 + H 1 1 / X + (H 2 2 + H 3 3) / Z)) / (16 * Real.pi * w.c.G)
        + 1 / 2 * (-(H 0 0) / n ^ 2 + H 1 1 / X + (H 2 2 + H 3 3) / Z) * (P * y1 - Wr w.c (w.thr μ) (√X * |P|) + y * ν + κ * μ + Q * κ1 + (y * P + κ * Q) * a)
        + (VP 0 * y1 + P * gy 0 + fy * ν + y * fn + fk * μ + κ * fm + VQ 0 * κ1 + Q * gk 0 + ζ * gn 0 + ξ * gm 0)
        - pul w.c (w.thr μ) X P * ((H 1 1 * P ^ 2 / 2 + X * P * VP 0) / (√X * |P|) - tau * fm / kk w.c)
        + (fy * P + y * VP 0 + fk * Q + κ * VQ 0) * a + (y * P + κ * Q) * (a * H 0 0 / n ^ 2 - K 1 0 0 / (2 * n ^ 2)))) 0 := by
  have r := sB_runs (a := a) (p := p) (q := q) (y := y) (y1 := y1) (ν := ν) (κ := κ) (κ1 := κ1) (μ := μ) (P := P) (Q := Q) (ζ := ζ) (ξ := ξ) hn hX hZ
  have R := sB_real (a := a) (p := p) (q := q) (y := y) (y1 := y1) (ν := ν) (κ := κ) (κ1 := κ1) (μ := μ) (P := P) (Q := Q) (ζ := ζ) (ξ := ξ) hn hX hZ
  obtain ⟨dT, hT⟩ := some_line (LCC3.cd_theta (n := 1) (g := fun z : Big => (Matrix.of z.1.1 : Tab)) (k := fun z : Big => fun c => Matrix.of (z.1.2 c)) cg r.1.ne r.2 cdg) ((H, K), ((fy, gy), (fn, gn), (fk, gk), (fm, gm)), (VP, VQ, VZ, VX), sp)
  obtain ⟨dq, hq⟩ := some_line ((cd_rt R).mul (LCC3.cd_lapse (n := 1) (g := fun z : Big => (Matrix.of z.1.1 : Tab)) cg r.1.ne r.2)) ((H, K), ((fy, gy), (fn, gn), (fk, gk), (fm, gm)), (VP, VQ, VZ, VX), sp)
  have rl : rt (fun i j => (sg n X Z + (0 : ℝ) • Matrix.of H) i j) * lapse (sg n X Z + (0 : ℝ) • Matrix.of H) ≠ 0 := by
    rw [zero_smul, add_zero]; exact mul_ne_zero (Real.sqrt_pos.2 R.det_pos).ne' (LCC8.lapse_pos r.2).ne'
  replace hT : HasDerivAt (fun s : ℝ => Theta (sg n X Z + s • Matrix.of H) (sk n X Z a p q + s • fun c => Matrix.of (K c))) dT 0 := hT
  replace hq : HasDerivAt (fun s : ℝ => rt (fun i j => (sg n X Z + s • Matrix.of H) i j) * lapse (sg n X Z + s • Matrix.of H)) dq 0 := hq
  -- the pieces
  have V := svol_line hn hX hZ (H := Matrix.of H)
  have L := slag_line hn hX hZ (a := a) (p := p) (q := q) (H := Matrix.of H) (K := fun c => Matrix.of (K c)) hH hK
  have sl := fun c => slip_line hn hX hZ (a := a) (p := p) (q := q) (H := Matrix.of H) (K := fun c => Matrix.of (K c)) c
  have W := W_line w (Z := Z) ht hX hr (fun i j => H i.succ j.succ) VP fm
  have up : ∀ (x : ℝ) (V : Space) (i : Fin 3), HasDerivAt (fun s : ℝ => (up1 x + s • V) i) (V i) 0 := fun x V i => ln _ (V i)
  have T1 := (L.fun_sub (V.const_mul (2 * w.Lam))).div_const (16 * Real.pi * w.c.G)
  have S1 := HasDerivAt.fun_sum (u := Finset.univ) fun i _ => (up P VP i).fun_mul (ln (if i = 0 then y1 else 0) (gy i))
  have S2 := HasDerivAt.fun_sum (u := Finset.univ) fun i _ => (up Q VQ i).fun_mul (ln (if i = 0 then κ1 else 0) (gk i))
  have S3 := HasDerivAt.fun_sum (u := Finset.univ) fun i _ => (up ζ VZ i).fun_mul (ln 0 (gn i))
  have S4 := HasDerivAt.fun_sum (u := Finset.univ) fun i _ => (up ξ VX i).fun_mul (ln 0 (gm i))
  have T2 := V.fun_mul ((((((S1.fun_sub W).fun_add ((ln y fy).fun_mul (ln ν fn))).fun_add ((ln κ fk).fun_mul (ln μ fm))).fun_add S2).fun_add S3).fun_add S4)
  have U1 := HasDerivAt.fun_sum (u := Finset.univ) fun i _ => (up P VP i).fun_mul (sl i.succ)
  have U2 := HasDerivAt.fun_sum (u := Finset.univ) fun i _ => (up Q VQ i).fun_mul (sl i.succ)
  have T3 := V.fun_mul (((ln y fy).fun_mul U1).fun_add ((ln κ fk).fun_mul U2))
  have Tq := (ln 0 sp).fun_div hq rl
  have T4 := (V.fun_mul (((hT.const_mul 4).fun_mul Tq).fun_sub ((Tq.fun_pow 2).const_mul 6))).div_const (16 * Real.pi * w.c.G)
  refine ((((T1.fun_add T2).fun_add T3).fun_add T4).congr_of_eventuallyEq (Eventually.of_forall fun s => den_form w H K fy fn fk fm sp gy gn gk gm VP VQ VZ VX s)).congr_deriv ?_
  have v : LCC13.sq (fun i j => (if i = j then ![X, Z, Z] i else 0) + (0 : ℝ) * H i.succ j.succ) (up1 P + (0 : ℝ) • VP) = X * P ^ 2 := by
    unfold LCC13.sq; simp only [Fin.sum_univ_three]; simp; ring
  have r' : √(X * P ^ 2) = √X * |P| := by rw [Real.sqrt_mul hX.le, Real.sqrt_sq_eq_abs]
  have m0 : μ + 0 * fm = μ := by ring
  have sa := fun c => slip_at hn hX hZ (a := a) (p := p) (q := q) c
  have hv := (sg_vol hn hX hZ).symm
  rw [v, r', m0]
  simp only [zero_smul, add_zero, zero_mul, sa, stheta hn hX hZ, Fin.sum_univ_three, hv]
  generalize vol (sg n X Z) = V0
  generalize Wr w.c (w.thr μ) (√X * |P|) = W0
  generalize pul w.c (w.thr μ) X P = pl
  generalize √X * |P| = sP
  have h0 := hn.ne'; have h1 := hX.ne'; have h2 := hZ.ne'; have hG := w.c.hG.ne'; have hp := Real.pi_ne_zero
  simp
  field_simp
  ring
end
end LCC21
