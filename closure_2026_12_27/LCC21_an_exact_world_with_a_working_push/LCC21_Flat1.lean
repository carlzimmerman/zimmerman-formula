import LCC21_W3
import LCC18_Wave1
/-! BESIDE THE FROZEN TEXT, proved after it. Flat sheets at rest, the lengths across the sheets changed twice as much as those along them, by one number all over the box. Gravity's own part does not answer to that; what the rest answers is written out here, at one event. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3 LCC13 LCC19
open LCC9 (Glued cube)
open LCC10 (Shape Real3 up L3 Fl ga qi sD)
open LCC18.Rate (tri Rest_tri tri_det qi_tri)

/-- gravity's part under that change: only Lambda's answers -/
lemma Rest_box {Lam N x y z p v u : ℝ} {n : Fin 3 → ℝ} {s ds : Fin 4 → Shape} (n1 : n 1 = 0) (n2 : n 2 = 0) (hx : 0 < x) (hy : 0 < y) (hz : 0 < z)
    (h1 : s 1 = tri p v u) (h2 : s 2 = 0) (h3 : s 3 = 0) (d1 : ds 1 = tri (2 * p) v u) (d2 : ds 2 = 0) (d3 : ds 3 = 0) :
    HasDerivAt (fun r : ℝ => Rest Lam N n (tri x y z + r • tri (2 * x) y z) (s + r • ds)) (-(4 * Lam * N * √(x * y * z))) 0 := by
  have p2 : HasDerivAt (fun r : ℝ => 1 + r * 2) 2 0 := by simpa using ((hasDerivAt_id' (0 : ℝ)).mul_const 2).const_add 1
  have p1 : HasDerivAt (fun r : ℝ => 1 + r) 1 0 := by simpa using (hasDerivAt_id' (0 : ℝ)).const_add 1
  have o2 : ∀ᶠ r in 𝓝 (0 : ℝ), 0 < 1 + r * 2 := p2.continuousAt.eventually (lt_mem_nhds (by simp))
  have o1 : ∀ᶠ r in 𝓝 (0 : ℝ), 0 < 1 + r := p1.continuousAt.eventually (lt_mem_nhds (by simp))
  have V : 0 < x * y * z := by positivity
  set G := N * (v / y) * (u / z) / (2 * x) + n 0 * (v / y + u / z) / x with hG
  have a0 := (((p2.fun_mul (p1.fun_mul p1)).const_mul (x * y * z)).sqrt (by simp; exact ⟨⟨hx.ne', hy.ne'⟩, hz.ne'⟩))
  have l := a0.fun_mul (((hasDerivAt_const (0 : ℝ) G).fun_div p2 (by simp)).sub_const (2 * Lam * N))
  refine (l.congr_of_eventuallyEq ?_).congr_deriv ?_
  · filter_upwards [o1, o2] with r r1 r2
    have H : tri x y z + r • tri (2 * x) y z = tri (x * (1 + r * 2)) (y * (1 + r)) (z * (1 + r)) := by
      funext i j; simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, tri]
      by_cases h : i = j
      · subst h; fin_cases i <;> simp <;> ring
      · simp [h]
    have D : (s + r • ds) 1 = tri (p * (1 + r * 2)) (v * (1 + r)) (u * (1 + r)) := by
      rw [Pi.add_apply, Pi.smul_apply, h1, d1]; funext i j; simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, tri]
      by_cases h : i = j
      · subst h; fin_cases i <;> simp <;> ring
      · simp [h]
    rw [H, Rest_tri D (by rw [Pi.add_apply, Pi.smul_apply, h2, d2]; simp) (by rw [Pi.add_apply, Pi.smul_apply, h3, d3]; simp) n1 n2 (mul_pos hx r2) (mul_pos hy r1) (mul_pos hz r1)]
    rw [mul_div_mul_right v y r1.ne', mul_div_mul_right u z r1.ne', show x * (1 + r * 2) * (y * (1 + r)) * (z * (1 + r)) = x * y * z * ((1 + r * 2) * ((1 + r) * (1 + r))) by ring, hG]
    congr 1; field_simp
  · have sq := Real.mul_self_sqrt V.le
    have s0 : 0 < √(x * y * z) := Real.sqrt_pos.2 V
    simp only [zero_mul, add_zero, mul_one, one_pow, zero_sub, div_one]
    generalize √(x * y * z) = q at *
    rw [← sq]; field_simp; ring

section rest
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {A : ℝ} {S : Story k} {u : Fin k → Space}
/-- what is alike along the sheets and at all times has no slope there -/
lemma flat_D {f : Event → ℝ} (h : ∀ e e' : Event, e 1 = e' 1 → f e = f e') {c : Fin 4} (hc : c ≠ 1) (e : Event) : D c f e = 0 := by
  by_cases d : DifferentiableAt ℝ f e
  · refine (D_line d c).unique ((hasDerivAt_const (0 : ℝ) (f e)).congr_of_eventuallyEq (Eventually.of_forall fun r => ?_))
    exact h _ _ (by simp [hc.symm])
  · unfold LCC2.D; rw [fderiv_zero_of_not_differentiableAt d]; rfl
section
variable (R : Rests S u)
include R
lemma r_h (e : Event) : S.h e = tri (S.h e 0 0) (S.h e 1 1) (S.h e 2 2) := by
  funext i j; by_cases h : i = j
  · subst h; fin_cases i <;> simp [tri]
  · rw [R.axes e i j h]; simp [tri, h]
lemma r_s (e : Event) (c : Fin 4) : sD S.h e c = tri (sD S.h e c 0 0) (sD S.h e c 1 1) (sD S.h e c 2 2) := by
  funext i j; by_cases h : i = j
  · subst h; fin_cases i <;> simp [tri]
  · have : (fun z => S.h z i j) = fun _ => 0 := funext fun z => R.axes z i j h
    unfold sD; rw [this, D_num]; simp [tri, h]
lemma r_s0 (e : Event) {c : Fin 4} (hc : c ≠ 1) : sD S.h e c = 0 := funext fun i => funext fun j => flat_D (fun a b h => by rw [(R.alike a b h).2.1]) hc e
lemma r_N (e : Event) {c : Fin 4} (hc : c ≠ 1) : D c S.N e = 0 := flat_D (fun a b h => (R.alike a b h).1) hc e
lemma r_Y (e : Event) {c : Fin 4} (hc : c ≠ 1) : D c S.Y e = 0 := flat_D (fun a b h => by unfold Story.Y; rw [(R.alike a b h).1, (R.alike a b h).2.2.1]) hc e
lemma r_l (e : Event) : LCC9.spread S.l e = 0 := by
  have : S.l = fun _ => 0 := funext R.helper
  unfold LCC9.spread; rw [this]; simp [D_num]
lemma r_mb (e : Event) (i j : Fin 3) : S.mb e i j = 0 := by
  have b : S.bend e = fun _ _ => 0 := funext fun i => funext fun j => by
    rw [bend_usual]; unfold Story.usual Story.sig; rw [r_l R, show D 0 (fun z => S.h z i j) e = sD S.h e 0 i j from rfl, r_s0 R e (by decide)]; simp
  unfold Story.mb up; rw [b]; simp
lemma r_kk (e : Event) : S.kk e = 0 := by unfold Story.kk; simp [r_mb R]
lemma r_grow (e : Event) : S.grow e = 0 := by rw [grow_sum]; simp [r_mb R]
end

/-- the change of the lengths: across the sheets twice, along them once -/
noncomputable def box (S : Story k) (z : Event) : Shape := tri (2 * S.h z 0 0) (S.h z 1 1) (S.h z 2 2)
variable (M : LCC13.Motion w K univ A S) (R : Rests S u) (e : Event)
include M
lemma box_diff : DifferentiableAt ℝ (box S) e := differentiableAt_pi.2 fun i => differentiableAt_pi.2 fun j => by
  have dh : ∀ i j, DifferentiableAt ℝ (fun z => S.h z i j) e := fun i j => (M.h2 (mem_univ (e 0)) i j).differentiableAt (by simp)
  by_cases h : i = j
  · subst h; unfold box tri; fin_cases i <;> simp <;> first | exact (dh 0 0).const_mul 2 | exact dh _ _
  · unfold box tri; simp [h]
lemma look_box : look (cH (box S) e, slop (cH (box S)) e) =
    ((0, fun _ => 0), (tri (2 * S.h e 0 0) (S.h e 1 1) (S.h e 2 2), fun c => tri (2 * sD S.h e c 0 0) (sD S.h e c 1 1) (sD S.h e c 2 2)), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (0, 0, 0, 0)) := by
  have dh : ∀ i j, DifferentiableAt ℝ (fun z => S.h z i j) e := fun i j => (M.h2 (mem_univ (e 0)) i j).differentiableAt (by simp)
  rw [look_cH (box_diff M e)]
  refine Prod.ext rfl (Prod.ext (Prod.ext ?_ ?_) rfl)
  · funext i j; show (box S e i j + box S e j i) / 2 = _; unfold box tri
    by_cases h : i = j
    · subst h; simp
    · simp [h, Ne.symm h]
  · funext c i j; show (D c (fun z => box S z i j) e + D c (fun z => box S z j i) e) / 2 = _
    by_cases h : i = j
    · subst h
      have : D c (fun z => box S z i i) e = tri (2 * sD S.h e c 0 0) (sD S.h e c 1 1) (sD S.h e c 2 2) i i := by
        fin_cases i
        · show D c (fun z => 2 * S.h z 0 0) e = 2 * D c (fun z => S.h z 0 0) e
          unfold LCC2.D; rw [fderiv_const_mul (dh 0 0)]; rfl
        · rfl
        · rfl
      rw [this]; ring
    · have a : (fun z => box S z i j) = fun _ => 0 := funext fun z => by simp [box, tri, h]
      have b : (fun z => box S z j i) = fun _ => 0 := funext fun z => by simp [box, tri, Ne.symm h]
      rw [a, b, D_num]; simp [tri, h]
include R
/-- WHAT THE ACTION ANSWERS TO THAT CHANGE, at one event -/
lemma Gd_box (ev : (∀ i : Fin 3, D i.succ S.F.nu e = 0) ∧ (∀ i : Fin 3, D i.succ S.kp e = 0) ∧ ∀ i : Fin 3, D i.succ S.F.mu e = 0)
    (ps : ∀ i : Fin 3, D i.succ S.Y e = S.N e * (S.pull w e / S.p e * ∑ l, S.h e i l * S.F.P e l)) :
    Gd w S e (look (cH (box S) e, slop (cH (box S)) e)) = -(4 * w.Lam * S.N e * S.root e) / (16 * Real.pi * w.c.G) + S.root e * (S.N e * (S.H w e - S.W w e) + 2 * (S.Y e * S.F.nu e + S.kp e * S.F.mu e)) := by
  have he : e 0 ∈ univ := mem_univ _
  have n := (M.N.2 e he).ne'
  have dt := M.det he
  have pd : Real3 (S.h e) := M.h.2 e he
  have x0 : 0 < S.h e 0 0 := pd.diag_pos (i := 0)
  have y0 : 0 < S.h e 1 1 := pd.diag_pos (i := 1)
  have z0 : 0 < S.h e 2 2 := pd.diag_pos (i := 2)
  have hh := r_h R e
  have rr : S.root e = √(S.h e 0 0 * S.h e 1 1 * S.h e 2 2) := (congrArg (fun h : Shape => √(Matrix.of h).det) hh).trans (by rw [tri_det])
  rw [look_box M e]
  refine Gd_line M he _ ?_
  simp only [fun r : ℝ => Act_line M he ((0, fun _ => 0), (tri (2 * S.h e 0 0) (S.h e 1 1) (S.h e 2 2), fun c => tri (2 * sD S.h e c 0 0) (sD S.h e c 1 1) (sD S.h e c 2 2)), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (0, 0, 0, 0)) r]
  simp only [mul_zero, add_zero, smul_zero, PiLp.zero_apply, ev.1, ev.2.1, ev.2.2, Finset.sum_const_zero]
  have g : HasDerivAt (fun r : ℝ => Grav w.Lam (S.N e) (fun i : Fin 3 => D i.succ S.N e) (S.h e + r • tri (2 * S.h e 0 0) (S.h e 1 1) (S.h e 2 2)) (sD S.h e + r • fun c => tri (2 * sD S.h e c 0 0) (sD S.h e c 1 1) (sD S.h e c 2 2)) (LCC9.spread S.l e))
      (-(4 * w.Lam * S.N e * S.root e)) 0 := by
    have nil : ∀ c : Fin 4, c ≠ 1 → tri (2 * sD S.h e c 0 0) (sD S.h e c 1 1) (sD S.h e c 2 2) = 0 := fun c hc => by
      rw [r_s0 R e hc]; funext i j; simp only [tri, Pi.zero_apply, mul_zero]; split_ifs <;> [fin_cases i <;> rfl; rfl]
    have q : ∀ r : ℝ, Grav w.Lam (S.N e) (fun i : Fin 3 => D i.succ S.N e) (S.h e + r • tri (2 * S.h e 0 0) (S.h e 1 1) (S.h e 2 2)) (sD S.h e + r • fun c => tri (2 * sD S.h e c 0 0) (sD S.h e c 1 1) (sD S.h e c 2 2)) (LCC9.spread S.l e)
        = Rest w.Lam (S.N e) (fun i : Fin 3 => D i.succ S.N e) (S.h e + r • tri (2 * S.h e 0 0) (S.h e 1 1) (S.h e 2 2)) (sD S.h e + r • fun c => tri (2 * sD S.h e c 0 0) (sD S.h e c 1 1) (sD S.h e c 2 2)) := fun r => by
      have s0 : (sD S.h e + r • fun c => tri (2 * sD S.h e c 0 0) (sD S.h e c 1 1) (sD S.h e c 2 2)) 0 = 0 := by
        rw [Pi.add_apply, Pi.smul_apply, nil 0 (by decide), r_s0 R e (by decide)]; simp
      rw [Grav_split, r_l R, s0]; unfold Kin; simp [up]
    simp only [q]
    have b := Rest_box (Lam := w.Lam) (N := S.N e) (n := fun i : Fin 3 => D i.succ S.N e) (s := sD S.h e) (ds := fun c => tri (2 * sD S.h e c 0 0) (sD S.h e c 1 1) (sD S.h e c 2 2)) (r_N R e (by decide)) (r_N R e (by decide)) x0 y0 z0
      (r_s R e 1) (r_s0 R e (by decide)) (r_s0 R e (by decide)) rfl (nil 2 (by decide)) (nil 3 (by decide))
    rw [← hh, ← rr] at b; exact b
  have rt : HasDerivAt (fun r : ℝ => √(Matrix.of (S.h e + r • tri (2 * S.h e 0 0) (S.h e 1 1) (S.h e 2 2))).det) (S.root e / 2 * 4) 0 := by
    have a := root_turn (H := fun r : ℝ => S.h e + r • tri (2 * S.h e 0 0) (S.h e 1 1) (S.h e 2 2)) (X := tri (2 * S.h e 0 0) (S.h e 1 1) (S.h e 2 2)) (h := S.h e) (r0 := 0) (fun i j => by
      have := ((hasDerivAt_id' (0 : ℝ)).mul_const (tri (2 * S.h e 0 0) (S.h e 1 1) (S.h e 2 2) i j)).const_add (S.h e i j)
      simpa using this) (by simp) dt
    refine a.congr_deriv ?_
    have qq : qi (S.h e) = tri (1 / S.h e 0 0) (1 / S.h e 1 1) (1 / S.h e 2 2) := (congrArg qi hh).trans (qi_tri x0.ne' y0.ne' z0.ne')
    have t : ∑ i, ∑ j, qi (S.h e) i j * tri (2 * S.h e 0 0) (S.h e 1 1) (S.h e 2 2) j i = 4 := by
      rw [qq]; simp only [Fin.sum_univ_three, tri]; simp; field_simp; norm_num
    rw [t]; rfl
  have W := Wq_line w (S.F.mu e) (M.h.2 e he) (tri (2 * S.h e 0 0) (S.h e 1 1) (S.h e 2 2)) (S.F.P e) 0
  simp only [smul_zero, add_zero, Wr_eq] at W
  have pp : S.p e ^ 2 = sq (S.h e) (S.F.P e) := Real.sq_sqrt (sq_nn (M.h.2 e he) _)
  have ph : sq (S.h e) (S.F.P e) = S.h e 0 0 * S.F.P e 0 ^ 2 + S.h e 1 1 * S.F.P e 1 ^ 2 + S.h e 2 2 * S.F.P e 2 ^ 2 := by
    unfold LCC13.sq; rw [hh]; simp only [Fin.sum_univ_three, tri]; simp; ring
  have X : sq (tri (2 * S.h e 0 0) (S.h e 1 1) (S.h e 2 2)) (S.F.P e) = 2 * S.h e 0 0 * S.F.P e 0 ^ 2 + S.h e 1 1 * S.F.P e 1 ^ 2 + S.h e 2 2 * S.F.P e 2 ^ 2 := by
    unfold LCC13.sq; simp only [Fin.sum_univ_three, tri]; simp; ring
  have off : S.pull w e / S.p e * (S.h e 1 1 * S.F.P e 1) = 0 ∧ S.pull w e / S.p e * (S.h e 2 2 * S.F.P e 2) = 0 := by
    have a := ps 1; have b := ps 2
    rw [show D (1 : Fin 3).succ S.Y e = 0 from r_Y R e (by decide), Fin.sum_univ_three, R.axes e 1 0 (by decide), R.axes e 1 2 (by decide)] at a
    rw [show D (2 : Fin 3).succ S.Y e = 0 from r_Y R e (by decide), Fin.sum_univ_three, R.axes e 2 0 (by decide), R.axes e 2 1 (by decide)] at b
    simp only [zero_mul, zero_add, add_zero] at a b
    exact ⟨(mul_eq_zero.1 a.symm).resolve_left n, (mul_eq_zero.1 b.symm).resolve_left n⟩
  have B := ((((W.const_mul (S.N e)).const_sub (∑ i : Fin 3, S.F.P e i * D i.succ S.Y e)).add_const (S.Y e * S.F.nu e)).add_const (S.kp e * S.F.mu e))
  have tot := (g.div_const (16 * Real.pi * w.c.G)).fun_add (rt.fun_mul B)
  have pl : S.pull w e / S.p e * S.p e ^ 2 = S.pull w e * S.p e := by
    by_cases z : S.p e = 0
    · rw [z]; simp
    · field_simp
  have fl : ∑ i : Fin 3, S.F.P e i * D i.succ S.Y e = S.N e * (S.pull w e * S.p e) := by
    simp only [ps]
    have : ∑ i : Fin 3, S.F.P e i * (S.N e * (S.pull w e / S.p e * ∑ l, S.h e i l * S.F.P e l)) = S.N e * (S.pull w e / S.p e * S.p e ^ 2) := by
      rw [pp]; unfold LCC13.sq; simp only [Fin.sum_univ_three]; ring
    rw [this, pl]
  have pz : (w.par (S.F.mu e)).slope √(sq (S.h e) (S.F.P e)) / √(sq (S.h e) (S.F.P e)) * (1 / 2 * (2 * S.h e 0 0 * S.F.P e 0 ^ 2 + S.h e 1 1 * S.F.P e 1 ^ 2 + S.h e 2 2 * S.F.P e 2 ^ 2)) = S.pull w e * S.p e := by
    show S.pull w e / S.p e * _ = _
    rw [← pl, pp, ph]; linear_combination (-(1 / 2) * S.F.P e 1) * off.1 + (-(1 / 2) * S.F.P e 2) * off.2
  refine tot.congr_deriv ?_
  have z1 : √(Matrix.of (S.h e + (0 : ℝ) • tri (2 * S.h e 0 0) (S.h e 1 1) (S.h e 2 2))).det = S.root e := by simp only [zero_smul, add_zero]; rfl
  have z2 : Wr w.c (w.thr (S.F.mu e)) √(sq (S.h e + (0 : ℝ) • tri (2 * S.h e 0 0) (S.h e 1 1) (S.h e 2 2)) (S.F.P e)) = S.W w e := by simp only [zero_smul, add_zero]; rfl
  rw [z1, z2, X, fl]
  have z3 : ∑ i : Fin 3, ∑ j : Fin 3, S.h e i j * S.F.P e i * (0 : Space) j = 0 := by simp
  rw [z3, add_zero, pz]; unfold Story.H; ring
end rest
end LCC21
