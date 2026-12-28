import LCC21_Flat1
/-! BESIDE THE FROZEN TEXT, proved after it: in a world at rest made of flat sheets Lambda is below zero as soon as there is rest mass or a push that acts. The reason is the box with glued sides and not the push: flat sheets that close up cannot be curved the way matter asks for, unless Lambda takes it back. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3 LCC13 LCC19
open LCC9 (Glued cube)
open LCC10 (Shape Real3 up L3 Fl ga qi sD)
open LCC18.Rate (tri tri_det qi_tri L3_tri Fl_tri)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {A : ℝ} {S : Story k} {u : Fin k → Space}
theorem sheets_below (hA : 0 < A) (hK : Stuff K A) (M : LCC13.Motion w K univ A S) (R : Rests S u) (some : (∃ j x, 0 < (K j).M x) ∨ ∃ e, Acts w S e) : w.Lam < 0 := by
  have N0 : ∀ e, 0 < S.N e := fun e => M.N.2 e (mem_univ _)
  have r0 : ∀ e, 0 < S.root e := fun e => root_pos M (mem_univ _)
  have W0 : ∀ e, 0 ≤ S.W w e := fun e => by rw [show S.W w e = (w.par (S.F.mu e)).W (S.p e) from (Wr_eq w _ _).symm]; exact LCC9.W_nonneg _ _
  have dia : ∀ e (i : Fin 3), 0 < S.h e i i := fun e i => (show Real3 (S.h e) from M.h.2 e (mem_univ _)).diag_pos (i := i)
  let φ : Event → ℝ := fun e => 1 / (S.h e 1 1 * S.h e 2 2)
  have p0 : ∀ e, 0 < φ e := fun e => one_div_pos.2 (mul_pos (dia e 1) (dia e 2))
  have G := w.c.hG; have pi := Real.pi_pos
  have main : ∀ t : ℝ, Sum A t (fun e => S.root e * φ e * (2 * w.Lam + 16 * Real.pi * w.c.G * S.W w e)) + 16 * Real.pi * w.c.G * ∑ j, Sum A t (fun e => (K j).M (place e) * S.gam j e * φ (spot (S.F.v j) e)) ≤ 0 := fun t => by
    have ht : t ∈ (univ : Set ℝ) := mem_univ t
    have tφ : Test A t φ := (Test.const 1).div ((th M ht 1 1).mul (th M ht 2 2)) fun e _ => (mul_pos (dia e 1) (dia e 2)).ne'
    have en := energy_eq isOpen_univ hA hK M ht tφ
    have a : Sum A t (fun e => S.root e * φ e * (S.kk e - S.grow e ^ 2 + 2 * w.Lam + 16 * Real.pi * w.c.G * S.W w e)) = Sum A t (fun e => S.root e * φ e * (2 * w.Lam + 16 * Real.pi * w.c.G * S.W w e)) :=
      Sum_congr fun e _ => by rw [r_kk R, r_grow R]; ring
    rw [a] at en; rw [← en]
    have b : 0 ≤ Sum A t (fun e => -(S.root e * (φ e * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ φ e * Fl (S.q e) (sD S.h e) i))) := Sum_nonneg fun e _ => by
      have x0 := dia e 0; have y0 := dia e 1; have z0 := dia e 2
      have qq : S.q e = tri (1 / S.h e 0 0) (1 / S.h e 1 1) (1 / S.h e 2 2) := (congrArg qi (r_h R e)).trans (qi_tri x0.ne' y0.ne' z0.ne')
      have al : ∀ e e' : Event, e 1 = e' 1 → φ e = φ e' := fun e e' h => by show 1 / (S.h e 1 1 * S.h e 2 2) = 1 / (S.h e' 1 1 * S.h e' 2 2); rw [(R.alike e e' h).2.1]
      have dh : ∀ i j, DifferentiableAt ℝ (fun z => S.h z i j) e := fun i j => (M.h2 (mem_univ (e 0)) i j).differentiableAt (by simp)
      have dφ : D (1 : Fin 4) φ e = -(sD S.h e 1 1 1 * S.h e 2 2 + S.h e 1 1 * sD S.h e 1 2 2) / (S.h e 1 1 * S.h e 2 2) ^ 2 := by
        have l1 := D_line (dh 1 1) 1; have l2 := D_line (dh 2 2) 1
        have n : ((fun r : ℝ => S.h (e + r • (Pi.single 1 1 : Event)) 1 1 * S.h (e + r • (Pi.single 1 1 : Event)) 2 2) 0) ≠ 0 := by simp only [zero_smul, add_zero]; exact (mul_pos y0 z0).ne'
        have l3 := ((hasDerivAt_const (0 : ℝ) (1 : ℝ)).fun_div (l1.fun_mul l2) n)
        have l4 := D_line (tφ.d (show e 0 = t from by assumption)) 1
        refine (l4.unique l3).trans ?_
        simp only [zero_smul, add_zero]; unfold sD; ring
      rw [Fin.sum_univ_three, show D (Fin.succ (0 : Fin 3)) φ e = D (1 : Fin 4) φ e from rfl, flat_D al (c := Fin.succ (1 : Fin 3)) (by decide) e, flat_D al (c := Fin.succ (2 : Fin 3)) (by decide) e, dφ, qq,
        L3_tri (r_s R e 1) (r_s0 R e (by decide)) (r_s0 R e (by decide)), Fl_tri (r_s R e 1) (r_s0 R e (by decide)) (r_s0 R e (by decide))]
      show 0 ≤ -(S.root e * (1 / (S.h e 1 1 * S.h e 2 2) * _ - _))
      generalize sD S.h e 1 1 1 = v; generalize sD S.h e 1 2 2 = u'
      generalize S.h e 0 0 = x at *; generalize S.h e 1 1 = y at *; generalize S.h e 2 2 = z at *
      have id : -(S.root e * (1 / (y * z) * (1 / x * (1 / y) * (1 / z) * v * u' / 2) - (-(v * z + y * u') / (y * z) ^ 2 * -(1 / x * (1 / y * v + 1 / z * u')) + 0 * Fl (tri (1 / x) (1 / y) (1 / z)) (sD S.h e) 1 + 0 * Fl (tri (1 / x) (1 / y) (1 / z)) (sD S.h e) 2))) =
          S.root e / (x * y * z) * ((v / y) ^ 2 + 3 / 2 * (v / y) * (u' / z) + (u' / z) ^ 2) := by field_simp; ring
      rw [id]
      exact mul_nonneg (div_nonneg (r0 e).le (by positivity)) (by nlinarith [sq_nonneg (v / y + u' / z), sq_nonneg (v / y - u' / z)])
    rw [Sum_neg] at b; linarith
  by_contra bad
  have L0 := not_lt.1 bad
  have g0 : ∀ j e, 0 < S.gam j e := fun j e => by have := gam_one M (e := e) (mem_univ _) j; linarith
  have q0 : ∀ e, 0 ≤ S.root e * φ e * (2 * w.Lam + 16 * Real.pi * w.c.G * S.W w e) := fun e => mul_nonneg (mul_pos (r0 e) (p0 e)).le (add_nonneg (by linarith) (mul_nonneg (by positivity) (W0 e)))
  have m0 : ∀ j e, 0 ≤ (K j).M (place e) * S.gam j e * φ (spot (S.F.v j) e) := fun j e => mul_nonneg (mul_nonneg (hK.pos j _).1 (g0 j e).le) (p0 _).le
  have fφ : ∀ t, Fn A t φ := fun t => ((Test.const 1).div ((th M (mem_univ t) 1 1).mul (th M (mem_univ t) 2 2)) fun e _ => (mul_pos (dia e 1) (dia e 2)).ne').fn
  have pG : 0 < 16 * Real.pi * w.c.G := by positivity
  have sm : ∀ t, 0 ≤ ∑ j, Sum A t (fun e => (K j).M (place e) * S.gam j e * φ (spot (S.F.v j) e)) := fun t => Finset.sum_nonneg fun j _ => Sum_nonneg fun e _ => m0 j e
  have sq : ∀ t, 0 ≤ Sum A t (fun e => S.root e * φ e * (2 * w.Lam + 16 * Real.pi * w.c.G * S.W w e)) := fun t => Sum_nonneg fun e _ => q0 e
  rcases some with ⟨j, x, mx⟩ | ⟨z, ac⟩
  · have h := main 0
    have le : ∑ j, Sum A 0 (fun e => (K j).M (place e) * S.gam j e * φ (spot (S.F.v j) e)) ≤ 0 := by
      by_contra n; have := mul_pos pG (not_le.1 n); linarith [sq 0]
    have one := (Finset.single_le_sum (fun j _ => Sum_nonneg (A := A) (t := 0) fun e _ => m0 j e) (Finset.mem_univ j)).trans le
    have F := ((fM hK 0 j).mul (fgam M (mem_univ (0 : ℝ)) j)).mul (fspot M (mem_univ (0 : ℝ)) j (fφ 0))
    have := Sum_zero hA F.c F.g (fun e _ => m0 j e) (one.antisymm (Sum_nonneg fun e _ => m0 j e)) (Fin.cons 0 fun i : Fin 3 => x i) rfl
    exact (mul_pos (mul_pos mx (g0 j _)) (p0 _)).ne' this
  · have h := main (z 0)
    have le : Sum A (z 0) (fun e => S.root e * φ e * (2 * w.Lam + 16 * Real.pi * w.c.G * S.W w e)) ≤ 0 := by linarith [mul_nonneg pG.le (sm (z 0))]
    have F := ((troot M (mem_univ (z 0))).fn.mul (fφ (z 0))).mul ((Fn.const (2 * w.Lam)).add ((Fn.const (16 * Real.pi * w.c.G)).mul (fW M (mem_univ (z 0)))))
    have := Sum_zero hA F.c F.g (fun e _ => q0 e) (le.antisymm (sq (z 0))) z rfl
    exact (mul_pos (mul_pos (r0 z) (p0 z)) (add_pos_of_nonneg_of_pos (by linarith) (mul_pos pG ((acts_W M z).1 ac)))).ne' this
end LCC21
#print axioms LCC21.sheets_below
