import LCC15_Rate3
/-! What the action says when only the length across the sheets is changed, at one event of a world made of flat sheets. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC15.Rate
open LCC1 LCC2 LCC3 LCC13 LCC15
open LCC9 (Glued cube)
open LCC10 (Shape Real3 up L3 Fl ga qi sD)

/-- a shape with the axes not tilted, alike along the sheets -/
noncomputable def dia (x y : ℝ) : Shape := fun i j => if i = j then (if i = 0 then x else y) else 0
lemma dia_det (x y : ℝ) : (Matrix.of (dia x y)).det = x * y * y := by rw [Matrix.det_fin_three]; simp [dia]
lemma qi_dia {x y : ℝ} (hx : x ≠ 0) (hy : y ≠ 0) : qi (dia x y) = dia (1 / x) (1 / y) := by
  have : (Matrix.of (dia x y))⁻¹ = Matrix.of (dia (1 / x) (1 / y)) := by
    refine Matrix.inv_eq_right_inv ?_
    ext i j; rw [Matrix.mul_apply, Fin.sum_univ_three]
    fin_cases i <;> fin_cases j <;> simp [dia, hx, hy]
  funext i j; unfold qi; rw [this]; rfl
section curved
variable {x y p v : ℝ} {s : Fin 4 → Shape} (h1 : s 1 = dia p v) (h2 : s 2 = 0) (h3 : s 3 = 0)
include h1 h2 h3
lemma ga_dia (l i j : Fin 3) : ga (dia x y) s l i j = 1 / 2 * (if l = 0 then x else y) * ((if i = 0 ∧ l = j then (if j = 0 then p else v) else 0) + (if j = 0 ∧ l = i then (if i = 0 then p else v) else 0) - if l = 0 ∧ i = j then (if i = 0 then p else v) else 0) := by
  have e1 : s (0 : Fin 3).succ = dia p v := h1
  have e2 : s (1 : Fin 3).succ = 0 := h2
  have e3 : s (2 : Fin 3).succ = 0 := h3
  unfold ga; rw [Fin.sum_univ_three]
  fin_cases l <;> fin_cases i <;> fin_cases j <;> simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, e1, e2, e3] <;> simp [dia] <;> ring
lemma L3_dia : L3 (dia x y) s = x * y ^ 2 * v ^ 2 / 2 := by
  unfold L3; simp only [ga_dia h1 h2 h3, Fin.sum_univ_three]
  simp [dia]; ring
lemma Fl_dia : Fl (dia x y) s 0 = -2 * x * y * v := by
  unfold Fl; simp only [ga_dia h1 h2 h3, Fin.sum_univ_three]
  simp [dia]; ring
lemma Rest_dia {Lam N : ℝ} {n : Fin 3 → ℝ} (n1 : n 1 = 0) (n2 : n 2 = 0) (hx : 0 < x) (hy : 0 < y) : Rest Lam N n (dia x y) s = (N * v ^ 2 / (2 * y) + 2 * n 0 * v) / √x - 2 * Lam * N * y * √x := by
  unfold Rest
  rw [qi_dia hx.ne' hy.ne', L3_dia h1 h2 h3, Fin.sum_univ_three, n1, n2, Fl_dia h1 h2 h3, dia_det]
  have : √(x * y * y) = √x * y := by rw [mul_assoc, Real.sqrt_mul hx.le, Real.sqrt_mul_self hy.le]
  have q := Real.sq_sqrt hx.le; have q0 := (Real.sqrt_pos.2 hx).ne'
  rw [this]
  set z := √x
  rw [← q]; field_simp; ring
end curved

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}

/-- THE CHANGE OF THE LENGTH ACROSS THE SHEETS ALONE -/
theorem Gd_h11 (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Flat K J S) {e : Event} (he : e 0 ∈ J) (ψ : ℝ) (d : Fin 4 → ℝ) (d0 : d 0 = 0) (d2 : d 2 = 0) (d3 : d 3 = 0) :
    16 * Real.pi * w.c.G * Gd w S e (turn (fun i j => ψ * dia 1 0 i j) fun c => fun i j => d c * dia 1 0 i j) =
      bb S e ^ 2 * ψ / aa S e * (S.N e * (2 * S.mb e 0 0 * S.mb e 1 1 - S.mb e 1 1 ^ 2) - 2 * S.sig e * S.mb e 0 0)
        - (S.N e * D 1 (bb S) e ^ 2 + 2 * D 1 S.N e * bb S e * D 1 (bb S) e) * ψ / aa S e ^ 3 - w.Lam * S.N e * bb S e ^ 2 * ψ / aa S e
        + 8 * Real.pi * w.c.G * bb S e ^ 2 * ψ / aa S e * (S.Y e * S.F.nu e + S.kp e * S.F.mu e - S.N e * S.W w e) := by
  have G := w.c.hG.ne'; have pi := Real.pi_ne_zero
  have a := a0 M he; have b := b0 M he
  have z1 : ∀ i : Fin 3, D i.succ S.F.nu e = 0 := nu_even oJ hA hK M he
  have z2 : ∀ i : Fin 3, D i.succ S.kp e = 0 := kp_even oJ hA hK M he
  have z3 : ∀ i : Fin 3, D i.succ S.F.mu e = 0 := mu_even oJ hA hK M he
  have H : S.h e = dia (aa S e ^ 2) (bb S e ^ 2) := h_diag M F he
  have Q : S.q e = dia (1 / aa S e ^ 2) (1 / bb S e ^ 2) := q_diag M F he
  set X : Shape := fun i j => ψ * dia 1 0 i j with hX
  have HX : ∀ r : ℝ, S.h e + r • X = dia (aa S e ^ 2 + r * ψ) (bb S e ^ 2) := fun r => by
    rw [H]; funext i j; simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, hX, dia]
    by_cases h : i = j
    · subst h; by_cases h0 : i = 0 <;> simp [h0]
    · simp [h]
  -- gravity: how fast the shape changes
  have k1 := Kin_named M he X
  have uX : ∀ i j, up (S.q e) X i j = if i = 0 ∧ j = 0 then ψ / aa S e ^ 2 else 0 := fun i j => by
    rw [Q]; unfold up; rw [Fin.sum_univ_three]
    fin_cases i <;> fin_cases j <;> simp [hX, dia]; ring
  -- gravity: how the slice is curved
  have dN2 : D (1 : Fin 3).succ S.N e = 0 := (n_fl F).D2 oJ (fun _ h => (n1 M h).differentiableAt (by simp)) (by decide) he
  have dN3 : D (2 : Fin 3).succ S.N e = 0 := (n_fl F).D2 oJ (fun _ h => (n1 M h).differentiableAt (by simp)) (by decide) he
  have s1 := s_diag oJ M F he 1
  have s2 : sD S.h e 2 = 0 := by
    have q := s_none oJ M F he (i := 1) (by decide)
    rw [s_diag oJ M F he 2]; rw [show D 2 (aa S) e = 0 from q.1, show D 2 (bb S) e = 0 from q.2]; funext i j; simp
  have s3 : sD S.h e 3 = 0 := by
    have q := s_none oJ M F he (i := 2) (by decide)
    rw [s_diag oJ M F he 3]; rw [show D 3 (aa S) e = 0 from q.1, show D 3 (bb S) e = 0 from q.2]; funext i j; simp
  have la : HasDerivAt (fun r : ℝ => aa S e ^ 2 + r * ψ) ψ 0 := by simpa using ((hasDerivAt_id' (0 : ℝ)).mul_const ψ).const_add (aa S e ^ 2)
  have la0 : aa S e ^ 2 + 0 * ψ = aa S e ^ 2 := by ring
  have pos : ∀ᶠ r in 𝓝 (0 : ℝ), 0 < aa S e ^ 2 + r * ψ := la.continuousAt.eventually (lt_mem_nhds (by show 0 < aa S e ^ 2 + 0 * ψ; rw [la0]; positivity))
  have ls := la.sqrt (by rw [la0]; positivity)
  have sa : √(aa S e ^ 2 + 0 * ψ) = aa S e := by rw [la0, Real.sqrt_sq a.le]
  have k2 : HasDerivAt (fun r : ℝ => Rest w.Lam (S.N e) (fun i : Fin 3 => D i.succ S.N e) (S.h e + r • X) (sD S.h e + r • fun c => fun i j => d c * dia 1 0 i j))
      (-(S.N e * (2 * bb S e * D 1 (bb S) e) ^ 2 / (2 * bb S e ^ 2) + 2 * D 1 S.N e * (2 * bb S e * D 1 (bb S) e)) * (ψ / (2 * aa S e)) / aa S e ^ 2 - 2 * w.Lam * S.N e * bb S e ^ 2 * (ψ / (2 * aa S e))) 0 := by
    have l := ((hasDerivAt_const (0 : ℝ) (S.N e * (2 * bb S e * D 1 (bb S) e) ^ 2 / (2 * bb S e ^ 2) + 2 * D 1 S.N e * (2 * bb S e * D 1 (bb S) e))).fun_div ls (by rw [sa]; exact a.ne')).fun_sub (ls.const_mul (2 * w.Lam * S.N e * bb S e ^ 2))
    refine (l.congr_of_eventuallyEq (pos.mono fun r hr => ?_)).congr_deriv ?_
    · show Rest _ _ _ _ _ = _
      rw [HX r, Rest_dia (p := 2 * aa S e * D 1 (aa S) e + r * d 1) (v := 2 * bb S e * D 1 (bb S) e) (by
        rw [Pi.add_apply, s1]; funext i j; simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, dia]
        by_cases h : i = j
        · by_cases h0 : j = 0 <;> simp [h, h0]
        · simp [h]) (by rw [Pi.add_apply, s2]; funext i j; simp [d2]) (by rw [Pi.add_apply, s3]; funext i j; simp [d3]) dN2 dN3 hr (by positivity)]
      rfl
    · rw [sa]; ring
  -- the push
  have rt := root_turn (H := fun r : ℝ => S.h e + r • X) (X := X) (h := S.h e) (r0 := 0) (fun i j => by simpa using ((hasDerivAt_id' (0 : ℝ)).mul_const (X i j)).const_add (S.h e i j)) (by simp) (M.det he)
  have W := Wq_line w (S.F.mu e) (M.h.2 e he) X (S.F.P e) 0
  simp only [smul_zero, add_zero, Wr_eq] at W
  have P := F.push e he
  have sX : LCC13.sq X (S.F.P e) = ψ * S.F.P e 0 ^ 2 := by unfold LCC13.sq; simp [hX, dia, Fin.sum_univ_three, P.2.2.1, P.2.2.2]; ring
  have B := (rt.fun_mul (((((W.const_mul (S.N e)).const_sub (∑ i : Fin 3, S.F.P e i * D i.succ S.Y e)).add_const (S.Y e * S.F.nu e)).add_const (S.kp e * S.F.mu e))))
  have tot := ((k1.fun_add k2).div_const (16 * Real.pi * w.c.G)).fun_add B
  have g : Gd w S e (turn X fun c => fun i j => d c * dia 1 0 i j) = _ := (Gd_has M he _).unique (tot.congr_of_eventuallyEq (Eventually.of_forall fun r => by
    unfold turn
    simp only [Act_line M he _ r]
    simp only [mul_zero, add_zero, smul_zero, PiLp.zero_apply, z1, z2, z3, Finset.sum_const_zero, LCC13.Grav_split]
    have q1 : (sD S.h e + r • fun c => fun i j => d c * dia 1 0 i j) 0 = sD S.h e 0 := by rw [Pi.add_apply, Pi.smul_apply]; funext i j; simp [d0]
    rw [q1]))
  rw [g]
  have pe : D 1 S.Y e = S.N e * (S.pull w e / S.p e * ∑ l, S.h e 0 l * S.F.P e l) := push_eq oJ hA hK M he 0
  have pl : ∑ l, S.h e 0 l * S.F.P e l = aa S e ^ 2 * S.F.P e 0 := by rw [H]; simp [dia]
  have fl : ∑ i : Fin 3, S.F.P e i * D i.succ S.Y e = S.F.P e 0 * (S.N e * (S.pull w e / S.p e * (aa S e ^ 2 * S.F.P e 0))) := by
    rw [Fin.sum_univ_three, P.2.2.1, P.2.2.2, zero_mul, zero_mul, add_zero, add_zero, ← pl, ← pe]; rfl
  have z4 : ∑ i : Fin 3, ∑ j : Fin 3, S.h e i j * S.F.P e i * (0 : Space) j = 0 := by simp
  have z5 : √(Matrix.of (S.h e)).det = aa S e * bb S e ^ 2 := root_flat M F he
  have z6 : (w.par (S.F.mu e)).slope √(LCC13.sq (S.h e) (S.F.P e)) / √(LCC13.sq (S.h e) (S.F.P e)) = S.pull w e / S.p e := rfl
  have z7 : Wr w.c (w.thr (S.F.mu e)) √(LCC13.sq (S.h e) (S.F.P e)) = S.W w e := rfl
  have z8 : ∑ i, ∑ j, qi (S.h e) i j * X j i = ψ / aa S e ^ 2 := by
    have : ∑ i, ∑ j, qi (S.h e) i j * X j i = ∑ i, up (S.q e) X i i := rfl
    rw [this]; simp only [uX, Fin.sum_univ_three]; simp
  have o1 : S.mb e 0 1 = 0 := mb_off oJ M F he (by decide)
  have o2 : S.mb e 0 2 = 0 := mb_off oJ M F he (by decide)
  have o3 : S.mb e 1 0 = 0 := mb_off oJ M F he (by decide)
  have o4 : S.mb e 2 0 = 0 := mb_off oJ M F he (by decide)
  have o5 : S.mb e 1 2 = 0 := mb_off oJ M F he (by decide)
  have o6 : S.mb e 2 1 = 0 := mb_off oJ M F he (by decide)
  have kk : S.kk e = S.mb e 0 0 ^ 2 + 2 * S.mb e 1 1 ^ 2 := by
    unfold Story.kk; simp only [Fin.sum_univ_three]
    rw [o1, o2, o5, o3, mb2 oJ M F he]; ring
  simp only [zero_smul, add_zero, z4, z5, z6, z7, z8, fl, sX]
  simp only [kk, uX, grow_flat oJ M F he, root_flat M F he, Fin.sum_univ_three, o1, o2, o3, o4]
  simp
  have a' := a.ne'; have b' := b.ne'
  generalize S.pull w e / S.p e = pp
  generalize D 1 (bb S) e = bx; generalize D 1 S.N e = Nx; generalize S.mb e 0 0 = m0; generalize S.mb e 1 1 = m1
  generalize S.N e = N at *; generalize aa S e = α at *; generalize bb S e = β at *
  field_simp; ring
end LCC15.Rate
