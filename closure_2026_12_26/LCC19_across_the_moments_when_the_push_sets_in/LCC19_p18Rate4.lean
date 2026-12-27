import LCC18_Rate4
import LCC19_Statement
import LCC19_p13Two3
import LCC19_p18Rate1
import LCC19_p18Rate2
/-! For the wider class of motions: what LCC18_Rate4 proves of a motion, changed in 1 place where the wider class asks for it. What the action says when only the length across the sheets is changed, and when the two lengths along them are changed against each other: at one event of a world made of flat sheets with straight axes. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19.Rate
open LCC18
open LCC18.Rate hiding Gd_h11 Gd_wave LQ_ss LZ_zs a_t b0 b_c2 b_d b_t dN_none grow_flat h_t kk_mb logb_t mb0_ss mb1_ss mb2_ss mb_fl mb_flat q_tri r_d r_dt root_ab root_sqrt ss_fl wave_t zs_fl
open LCC15 hiding det_diag
open LCC1 LCC2 LCC3 LCC18
open LCC13
open LCC15.Rate (pt_t pt_x d_t d_x Fl' stay aa)
open LCC19.Rate
open LCC9 (Glued cube)
open LCC10 (Shape Real3 up L3 Fl ga qi sD)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
section facts
variable (oJ : IsOpen J) (M : Motion w K J A S) (F : Sheets K J S) {e : Event} (he : e 0 ∈ J)
include oJ F he
include M
lemma dN_none : D (1 : Fin 3).succ S.N e = 0 ∧ D (2 : Fin 3).succ S.N e = 0 :=
  ⟨(n_fl F).D2 oJ (fun _ h => (n1 M h).differentiableAt (by simp)) (by decide) he, (n_fl F).D2 oJ (fun _ h => (n1 M h).differentiableAt (by simp)) (by decide) he⟩
omit oJ in
lemma root_sqrt : √(S.h e 0 0 * S.h e 1 1 * S.h e 2 2) = S.root e := by unfold Story.root; rw [det_diag F he, mul_assoc]
lemma kk_mb : S.kk e = S.mb e 0 0 ^ 2 + S.mb e 1 1 ^ 2 + S.mb e 2 2 ^ 2 := by
  have o := (mb_flat oJ M F he).1
  unfold Story.kk; simp only [Fin.sum_univ_three]
  rw [o 0 1 (by decide), o 0 2 (by decide), o 1 0 (by decide), o 1 2 (by decide), o 2 0 (by decide)]; ring
end facts
/-- THE CHANGE OF THE LENGTH ACROSS THE SHEETS ALONE -/
theorem Gd_h11 (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S) {e : Event} (he : e 0 ∈ J) (ψ : ℝ) (d : Fin 4 → ℝ) (d0 : d 0 = 0) (d2 : d 2 = 0) (d3 : d 3 = 0) :
    16 * Real.pi * w.c.G * Gd w S e (turn (fun i j => ψ * tri 1 0 0 i j) fun c => fun i j => d c * tri 1 0 0 i j) =
      bb S e ^ 2 * ψ / aa S e * (S.N e * (S.mb e 0 0 * (S.mb e 1 1 + S.mb e 2 2) - S.mb e 1 1 * S.mb e 2 2) - 2 * S.sig e * S.mb e 0 0)
        - bb S e ^ 2 * ψ / aa S e ^ 3 * (S.N e * (D 1 (fun z => Real.log (side S z)) e ^ 2 - D 1 (wave S) e ^ 2) + 2 * D 1 S.N e * D 1 (fun z => Real.log (side S z)) e) - w.Lam * S.N e * bb S e ^ 2 * ψ / aa S e
        + 8 * Real.pi * w.c.G * bb S e ^ 2 * ψ / aa S e * (S.Y e * S.F.nu e + S.kp e * S.F.mu e - S.N e * S.W w e) := by
  have G := w.c.hG.ne'; have pi := Real.pi_ne_zero
  have a := a0 M he; have b := b0 M he
  have p0 := h_pos M he 0; have p1 := h_pos M he 1; have p2 := h_pos M he 2
  have z1 : ∀ i : Fin 3, D i.succ S.F.nu e = 0 := nu_even oJ hA hK M he
  have z2 : ∀ i : Fin 3, D i.succ S.kp e = 0 := kp_even oJ hA hK M he
  have z3 : ∀ i : Fin 3, D i.succ S.F.mu e = 0 := mu_even oJ hA hK M he
  have H := h_tri F he
  have Q := q_tri M F he
  set X : Shape := fun i j => ψ * tri 1 0 0 i j with hX
  have HX : ∀ r : ℝ, S.h e + r • X = tri (S.h e 0 0 + r * ψ) (S.h e 1 1) (S.h e 2 2) := fun r => by
    funext i j; rw [Pi.add_apply, Pi.add_apply, congrFun (congrFun H i) j]; simp only [Pi.smul_apply, smul_eq_mul, hX, tri]
    by_cases h : i = j
    · subst h; fin_cases i <;> simp
    · simp [h]
  have k1 := Kin_named M he X
  have uX : ∀ i j, up (S.q e) X i j = if i = 0 ∧ j = 0 then ψ / S.h e 0 0 else 0 := fun i j => by
    rw [Q]; unfold up; rw [Fin.sum_univ_three]
    fin_cases i <;> fin_cases j <;> simp [hX, tri]; ring
  obtain ⟨s1, s2, s3⟩ := s_tri oJ F he
  obtain ⟨dN2, dN3⟩ := dN_none oJ M F he
  have la : HasDerivAt (fun r : ℝ => S.h e 0 0 + r * ψ) ψ 0 := by simpa using ((hasDerivAt_id' (0 : ℝ)).mul_const ψ).const_add (S.h e 0 0)
  have la0 : S.h e 0 0 + 0 * ψ = S.h e 0 0 := by ring
  have pos : ∀ᶠ r in 𝓝 (0 : ℝ), 0 < S.h e 0 0 + r * ψ := la.continuousAt.eventually (lt_mem_nhds (by show 0 < S.h e 0 0 + 0 * ψ; rw [la0]; exact p0))
  have lg := log_D oJ M he 1
  have e1 : sD S.h e 1 1 1 / S.h e 1 1 = 2 * (D 1 (fun z => Real.log (side S z)) e + D 1 (wave S) e) := by rw [lg.1, lg.2]; ring
  have e2 : sD S.h e 1 2 2 / S.h e 2 2 = 2 * (D 1 (fun z => Real.log (side S z)) e - D 1 (wave S) e) := by rw [lg.1, lg.2]; ring
  set B1 := D 1 (fun z => Real.log (side S z)) e
  set z' := D 1 (wave S) e
  have rs := root_sqrt M F he
  have k2 : HasDerivAt (fun r : ℝ => Rest w.Lam (S.N e) (fun i : Fin 3 => D i.succ S.N e) (S.h e + r • X) (sD S.h e + r • fun c => fun i j => d c * tri 1 0 0 i j))
      (-(S.root e * ψ / (S.h e 0 0) ^ 2 * (S.N e * (B1 ^ 2 - z' ^ 2) + 2 * D 1 S.N e * B1)) - w.Lam * S.N e * S.root e * ψ / S.h e 0 0) 0 := by
    have ls := (((la.mul_const (S.h e 1 1)).mul_const (S.h e 2 2)).sqrt (by simp only [zero_mul, add_zero]; positivity)).fun_mul
      (((hasDerivAt_const (0 : ℝ) (S.N e * (2 * (B1 + z')) * (2 * (B1 - z')))).fun_div (la.const_mul 2) (by rw [la0]; positivity)).fun_add
        ((hasDerivAt_const (0 : ℝ) (D 1 S.N e * (2 * (B1 + z') + 2 * (B1 - z')))).fun_div la (by rw [la0]; positivity)) |>.sub_const (2 * w.Lam * S.N e))
    refine (ls.congr_of_eventuallyEq (pos.mono fun r hr => ?_)).congr_deriv ?_
    · show Rest _ _ _ _ _ = _
      rw [HX r, Rest_tri (p := sD S.h e 1 0 0 + r * d 1) (v := sD S.h e 1 1 1) (u := sD S.h e 1 2 2) (by
        rw [Pi.add_apply, s1]; funext i j; simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, tri]
        by_cases h : i = j
        · subst h; fin_cases i <;> simp
        · simp [h]) (by rw [Pi.add_apply, s2]; funext i j; simp [d2]) (by rw [Pi.add_apply, s3]; funext i j; simp [d3]) dN2 dN3 hr p1 p2, e1, e2]
      rfl
    · simp only [zero_mul, add_zero, rs]
      have r0 : S.root e ≠ 0 := (root0 M he).ne'
      have r2 : S.root e ^ 2 = S.h e 0 0 * S.h e 1 1 * S.h e 2 2 := by rw [← rs, Real.sq_sqrt (by positivity)]
      field_simp
      linear_combination -(ψ * (4 * S.N e * B1 ^ 2 - 4 * S.N e * z' ^ 2 + 8 * D 1 S.N e * B1 - 4 * S.N e * w.Lam * S.h e 0 0)) * r2
  have rt := root_turn (H := fun r : ℝ => S.h e + r • X) (X := X) (h := S.h e) (r0 := 0) (fun i j => by simpa using ((hasDerivAt_id' (0 : ℝ)).mul_const (X i j)).const_add (S.h e i j)) (by simp) (M.det he)
  have W := Wq_line w (S.F.mu e) (M.h.2 e he) X (S.F.P e) 0
  simp only [smul_zero, add_zero, Wr_eq] at W
  have P := F.push e he
  have sX : LCC13.sq X (S.F.P e) = ψ * S.F.P e 0 ^ 2 := by unfold LCC13.sq; simp [hX, tri, Fin.sum_univ_three, P.2.2.1, P.2.2.2]; ring
  have B := (rt.fun_mul (((((W.const_mul (S.N e)).const_sub (∑ i : Fin 3, S.F.P e i * D i.succ S.Y e)).add_const (S.Y e * S.F.nu e)).add_const (S.kp e * S.F.mu e))))
  have tot := ((k1.fun_add k2).div_const (16 * Real.pi * w.c.G)).fun_add B
  have g : Gd w S e (turn X fun c => fun i j => d c * tri 1 0 0 i j) = _ := (Gd_has M he _).unique (tot.congr_of_eventuallyEq (Eventually.of_forall fun r => by
    unfold turn
    simp only [Act_line M he _ r]
    simp only [mul_zero, add_zero, smul_zero, PiLp.zero_apply, z1, z2, z3, Finset.sum_const_zero, LCC13.Grav_split]
    have q1 : (sD S.h e + r • fun c => fun i j => d c * tri 1 0 0 i j) 0 = sD S.h e 0 := by rw [Pi.add_apply, Pi.smul_apply]; funext i j; simp [d0]
    rw [q1]))
  rw [g]
  have pe : D 1 S.Y e = S.N e * (S.pull w e / S.p e * ∑ l, S.h e 0 l * S.F.P e l) := push_eq oJ hA hK M he 0
  have pl : ∑ l, S.h e 0 l * S.F.P e l = S.h e 0 0 * S.F.P e 0 := by rw [Fin.sum_univ_three, P.2.2.1, P.2.2.2]; ring
  have fl : ∑ i : Fin 3, S.F.P e i * D i.succ S.Y e = S.F.P e 0 * (S.N e * (S.pull w e / S.p e * (S.h e 0 0 * S.F.P e 0))) := by
    rw [Fin.sum_univ_three, P.2.2.1, P.2.2.2, zero_mul, zero_mul, add_zero, add_zero, ← pl, ← pe]; rfl
  have z4 : ∑ i : Fin 3, ∑ j : Fin 3, S.h e i j * S.F.P e i * (0 : Space) j = 0 := by simp
  have z5 : √(Matrix.of (S.h e)).det = S.root e := rfl
  have z6 : (w.par (S.F.mu e)).slope √(LCC13.sq (S.h e) (S.F.P e)) / √(LCC13.sq (S.h e) (S.F.P e)) = S.pull w e / S.p e := rfl
  have z7 : Wr w.c (w.thr (S.F.mu e)) √(LCC13.sq (S.h e) (S.F.P e)) = S.W w e := rfl
  have z8 : ∑ i, ∑ j, qi (S.h e) i j * X j i = ψ / S.h e 0 0 := by
    have : ∑ i, ∑ j, qi (S.h e) i j * X j i = ∑ i, up (S.q e) X i i := rfl
    rw [this]; simp only [uX, Fin.sum_univ_three]; simp
  have o := (mb_flat oJ M F he).1
  simp only [zero_smul, add_zero, z4, z5, z6, z7, z8, fl, sX]
  simp only [kk_mb oJ M F he, uX, grow_flat oJ M F he, root_ab M F he, Fin.sum_univ_three, o 0 1 (by decide), o 0 2 (by decide), o 1 0 (by decide), o 2 0 (by decide), a_sq M he]
  simp
  have a' := a.ne'; have b' := b.ne'
  generalize S.pull w e / S.p e = pp
  generalize S.mb e 0 0 = m0; generalize S.mb e 1 1 = m1; generalize S.mb e 2 2 = m2
  generalize S.N e = N at *; generalize aa S e = α at *; generalize bb S e = β at *
  field_simp; ring
/-- THE TWO LENGTHS ALONG THE SHEETS CHANGED AGAINST EACH OTHER -/
theorem Gd_wave (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S) {e : Event} (he : e 0 ∈ J) (φ φ' : ℝ) (d1 d2 : Fin 4 → ℝ)
    (c0 : d1 0 = 0 ∧ d2 0 = 0) (c2 : d1 2 = 0 ∧ d2 2 = 0) (c3 : d1 3 = 0 ∧ d2 3 = 0) (c1 : d1 1 = sD S.h e 1 1 1 * φ + S.h e 1 1 * φ' ∧ d2 1 = sD S.h e 1 2 2 * φ + S.h e 2 2 * φ') :
    16 * Real.pi * w.c.G * Gd w S e (turn (tri 0 (S.h e 1 1 * φ) (-(S.h e 2 2 * φ))) fun c => tri 0 (d1 c) (-(d2 c))) =
      4 * S.root e * φ * zs S e * (S.N e * S.mb e 0 0 - S.sig e) - 2 * (S.root e * S.N e * D 1 (wave S) e / S.h e 0 0) * φ' := by
  have G := w.c.hG.ne'; have pi := Real.pi_ne_zero
  have p0 := h_pos M he 0; have p1 := h_pos M he 1; have p2 := h_pos M he 2
  have z1 : ∀ i : Fin 3, D i.succ S.F.nu e = 0 := nu_even oJ hA hK M he
  have z2 : ∀ i : Fin 3, D i.succ S.kp e = 0 := kp_even oJ hA hK M he
  have z3 : ∀ i : Fin 3, D i.succ S.F.mu e = 0 := mu_even oJ hA hK M he
  have H := h_tri F he
  have Q := q_tri M F he
  set X : Shape := tri 0 (S.h e 1 1 * φ) (-(S.h e 2 2 * φ)) with hX
  have k1 := Kin_named M he X
  have uX : up (S.q e) X = tri 0 φ (-φ) := by
    funext i j; rw [Q]; unfold up; rw [Fin.sum_univ_three]
    fin_cases i <;> fin_cases j <;> simp [hX, tri] <;> field_simp
  obtain ⟨s1, s2, s3⟩ := s_tri oJ F he
  obtain ⟨dN2, dN3⟩ := dN_none oJ M F he
  have lg := (log_D oJ M he 1).2
  have rs := root_sqrt M F he
  have k2 := Rest_wave (Lam := w.Lam) (N := S.N e) (φ := φ) (φ' := φ') (n := fun i : Fin 3 => D i.succ S.N e) (s := sD S.h e) (ds := fun c => tri 0 (d1 c) (-(d2 c))) dN2 dN3 p0 p1 p2 s1 s2 s3
    (by simp only [c1.1, c1.2]) (by simp only [c2.1, c2.2]; funext i j; fin_cases i <;> fin_cases j <;> simp [tri]) (by simp only [c3.1, c3.2]; funext i j; fin_cases i <;> fin_cases j <;> simp [tri])
  rw [← H, rs] at k2
  have rt := root_turn (H := fun r : ℝ => S.h e + r • X) (X := X) (h := S.h e) (r0 := 0) (fun i j => by simpa using ((hasDerivAt_id' (0 : ℝ)).mul_const (X i j)).const_add (S.h e i j)) (by simp) (M.det he)
  have W := Wq_line w (S.F.mu e) (M.h.2 e he) X (S.F.P e) 0
  simp only [smul_zero, add_zero, Wr_eq] at W
  have P := F.push e he
  have sX : LCC13.sq X (S.F.P e) = 0 := by unfold LCC13.sq; simp [hX, tri, Fin.sum_univ_three, P.2.2.1, P.2.2.2]
  have B := (rt.fun_mul (((((W.const_mul (S.N e)).const_sub (∑ i : Fin 3, S.F.P e i * D i.succ S.Y e)).add_const (S.Y e * S.F.nu e)).add_const (S.kp e * S.F.mu e))))
  have tot := ((k1.fun_add k2).div_const (16 * Real.pi * w.c.G)).fun_add B
  have g : Gd w S e (turn X fun c => tri 0 (d1 c) (-(d2 c))) = _ := (Gd_has M he _).unique (tot.congr_of_eventuallyEq (Eventually.of_forall fun r => by
    unfold turn
    simp only [Act_line M he _ r]
    simp only [mul_zero, add_zero, smul_zero, PiLp.zero_apply, z1, z2, z3, Finset.sum_const_zero, LCC13.Grav_split]
    have q1 : (sD S.h e + r • fun c => tri 0 (d1 c) (-(d2 c))) 0 = sD S.h e 0 := by rw [Pi.add_apply, Pi.smul_apply]; funext i j; rw [c0.1, c0.2]; fin_cases i <;> fin_cases j <;> simp [tri]
    rw [q1]))
  rw [g]
  have z4 : ∑ i : Fin 3, ∑ j : Fin 3, S.h e i j * S.F.P e i * (0 : Space) j = 0 := by simp
  have z8 : ∑ i, ∑ j, qi (S.h e) i j * X j i = 0 := by
    have : ∑ i, ∑ j, qi (S.h e) i j * X j i = ∑ i, up (S.q e) X i i := rfl
    rw [this, uX, Fin.sum_univ_three]; simp [tri]
  have o := (mb_flat oJ M F he).1
  simp only [zero_smul, add_zero, z4, z8, sX]
  simp only [uX, Fin.sum_univ_three, lg, grow_flat oJ M F he, o 0 1 (by decide), o 0 2 (by decide), o 1 0 (by decide), o 2 0 (by decide), o 1 2 (by decide), o 2 1 (by decide)]
  unfold zs
  simp [tri]
  field_simp; ring
end LCC19.Rate
