import LCC13_B13
/-! WHAT TWO MOTIONS IN ONE STATE OWE EACH OTHER: the sum of the limits, the clock's rate put in. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC9 (Glued cube)
open LCC10 hiding Same Bump
open Lim

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}
lemma cs_cx {f : Event → ℝ} (h : Cs t f) : Cx t f := h.cont
theorem second (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J) (s : Same t S S') (T : Told w t S S') :
    2 * Sum A t (fun e => S.root e * S.N e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ (fun z => S'.sig z - S.sig z) e * D j.succ (fun z => S'.sig z - S.sig z) e)
      + Sum A t (fun e => S.root e * S.N e * (S'.sig e - S.sig e) ^ 2 * (8 * S.kk e - 4 * S.grow e ^ 2 + 4 * w.Lam))
      + 8 * Real.pi * w.c.G * ∑ j, Sum A t (fun e => (K j).M (place e) * (4 * S.gam j e - 2 / S.gam j e - 1 / S.gam j e ^ 3) * S.N (spot (S.F.v j) e) * (S'.sig (spot (S.F.v j) e) - S.sig (spot (S.F.v j) e)) ^ 2)
      + 3 * S.c1 w t * Sum A t (fun e => S.root e * (S'.sig e - S.sig e) ^ 2)
      - 72 * Real.pi * w.c.G * Sum A t (fun e => S.root e * S.F.nu e * S.Y e * (S'.sig e - S.sig e) ^ 2)
      - 32 * Real.pi * w.c.G * Sum A t (fun e => S.root e * S.N e * S.H w e * (S'.sig e - S.sig e) ^ 2) ≤ 0 := by
  have P : Pr w K J A t S S' := ⟨oJ, hA, hK, M, M', ht, s, T⟩
  have L := P.limit
  -- the clock's rate, with the test (sig' - sig)^2
  have ts : Test A t fun e => (S'.sig e - S.sig e) ^ 2 := ⟨fun e he => ((sig_c1 M' (P.mem he)).sub (sig_c1 M (P.mem he))).pow 2, fun e i => by simp only [glue_sig M' e i, glue_sig M e i]⟩
  have C := clock_eq oJ hA hK M ht ts
  have dψ : ∀ e, e 0 = t → ∀ j : Fin 3, D j.succ (fun e => (S'.sig e - S.sig e) ^ 2) e = 2 * (S'.sig e - S.sig e) * D j.succ (fun z => S'.sig z - S.sig z) e := fun e he j => by
    have d : DifferentiableAt ℝ (fun z => S'.sig z - S.sig z) e := ((sig_c1 M' (P.mem he)).sub (sig_c1 M (P.mem he))).differentiableAt (by simp)
    simp only [pow_two]; rw [LCC3.D_mul d d]; ring
  -- all that is summed is continuous along the slice
  have kσ : ∀ z, z 0 = t → ContinuousAt (fun e => S'.sig e - S.sig e) z := fun z hz => (sig_c1 M' (P.mem hz)).continuousAt.sub (sig_c1 M (P.mem hz)).continuousAt
  have kD : ∀ z, z 0 = t → ∀ i : Fin 3, ContinuousAt (D i.succ fun z => S'.sig z - S.sig z) z := fun z hz i => D_ca ((sig_c1 M' (P.mem hz)).sub (sig_c1 M (P.mem hz))) _
  have x1 : Cx t fun e => S.root e * S.N e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ (fun z => S'.sig z - S.sig z) e * D j.succ (fun z => S'.sig z - S.sig z) e := cs_cx fun z hz =>
    ((kr M (P.mem hz)).mul (kN M (P.mem hz))).mul (ca_sum fun i _ => ca_sum fun j _ => ((kq M (P.mem hz) i j).mul (kD z hz i)).mul (kD z hz j))
  have x2 : Cx t fun e => S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ (fun e => (S'.sig e - S.sig e) ^ 2) e := cs_cx fun z hz =>
    (kr M (P.mem hz)).mul (ca_sum fun i _ => ca_sum fun j _ => ((kq M (P.mem hz) i j).mul (kdN M (P.mem hz) i)).mul (D_ca (ts.c1 z hz) _))
  have x3 : Cx t fun e => S.root e * S.N e * (S'.sig e - S.sig e) ^ 2 * (S.kk e - w.Lam) := cs_cx fun z hz =>
    (((kr M (P.mem hz)).mul (kN M (P.mem hz))).mul ((kσ z hz).pow 2)).mul ((kk' M (P.mem hz)).sub continuousAt_const)
  have x4 : Cx t fun e => S.root e * S.N e * (S'.sig e - S.sig e) ^ 2 * (8 * S.kk e - 4 * S.grow e ^ 2 + 4 * w.Lam) := cs_cx fun z hz =>
    (((kr M (P.mem hz)).mul (kN M (P.mem hz))).mul ((kσ z hz).pow 2)).mul (((continuousAt_const.mul (kk' M (P.mem hz))).sub (continuousAt_const.mul ((kg M (P.mem hz)).pow 2))).add continuousAt_const)
  have con : ∀ {f : Event → ℝ} (c : ℝ), Cx t f → Cx t fun e => c * f e := fun c h => continuous_const.mul h
  have plus : ∀ {f g : Event → ℝ}, Cx t f → Cx t g → Cx t fun e => f e + g e := fun h h' => Continuous.add h h'
  have c1 := ord_cx fun e he => P.o1 (e := e) he; have c2 := ord_cx fun e he => P.o2 (w := w) (e := e) he; have c3 := ord_cx fun e he => P.o3 (w := w) (e := e) he; have c4 := ord_cx fun e he => P.o4 (e := e) he
  -- the volume
  have V : Sum A t (e1v S S' t) - Sum A t (e2v w S S' t) - 2 * Sum A t (c2v S S' t) - 2 * Sum A t (c3v w S S' t)
      = 4 * Sum A t (fun e => S.root e * S.N e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ (fun z => S'.sig z - S.sig z) e * D j.succ (fun z => S'.sig z - S.sig z) e)
        + 8 * Sum A t (fun e => S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ (fun e => (S'.sig e - S.sig e) ^ 2) e)
        + 8 * Sum A t (fun e => S.root e * S.N e * (S'.sig e - S.sig e) ^ 2 * (S.kk e - w.Lam))
        + 2 * Sum A t (fun e => S.root e * S.N e * (S'.sig e - S.sig e) ^ 2 * (8 * S.kk e - 4 * S.grow e ^ 2 + 4 * w.Lam)) := by
    have a : Sum A t (e1v S S' t) - Sum A t (e2v w S S' t) - 2 * Sum A t (c2v S S' t) - 2 * Sum A t (c3v w S S' t) = Sum A t fun e => e1v S S' t e + (-1) * e2v w S S' t e + (-2) * c2v S S' t e + (-2) * c3v w S S' t e := by
      rw [cx_add (f := fun e => e1v S S' t e + (-1) * e2v w S S' t e + (-2) * c2v S S' t e) (plus (plus c1 (con (-1) c2)) (con (-2) c4)) (con (-2) c3),
        cx_add (f := fun e => e1v S S' t e + (-1) * e2v w S S' t e) (plus c1 (con (-1) c2)) (con (-2) c4), cx_add c1 (con (-1) c2), Sum_mul, Sum_mul, Sum_mul]; ring
    rw [a, ← Sum_mul, ← Sum_mul, ← Sum_mul, ← Sum_mul, ← cx_add (con 4 x1) (con 8 x2), ← cx_add (plus (con 4 x1) (con 8 x2)) (con 8 x3), ← cx_add (plus (plus (con 4 x1) (con 8 x2)) (con 8 x3)) (con 2 x4)]
    refine Sum_congr fun e he => ?_
    simp only [dψ e he]
    unfold e1v e2v c2v c3v phi psi Pr.V
    simp only [P.dtau he, Pr.tau_at he, Fin.sum_univ_three]
    ring
  -- the bits
  have ks0 : ∀ j z, z 0 = t → ContinuousAt (fun e => S'.sig (spot (S.F.v j) e) - S.sig (spot (S.F.v j) e)) z := fun j z hz => ContinuousAt.comp (g := fun e => S'.sig e - S.sig e) (f := spot (S.F.v j)) (kσ (spot (S.F.v j) z) hz) (ks M (P.mem hz) j)
  have kn0 : ∀ j z, z 0 = t → ContinuousAt (fun e => S.N (spot (S.F.v j) e)) z := fun j z hz => ContinuousAt.comp (g := S.N) (f := spot (S.F.v j)) (kN (z := spot (S.F.v j) z) M (P.mem hz)) (ks M (P.mem hz) j)
  have g0 : ∀ j z, z 0 = t → S.gam j z ≠ 0 := fun j z hz => (P.gam_pos j (P.mem hz)).ne'
  have B : ∀ j, 2 * Sum A t (e3v K S S' t j) + Sum A t (c4v K S S' t j)
      = -2 * Sum A t (fun e => (K j).M (place e) * (4 * S.gam j e - 2 / S.gam j e - 1 / S.gam j e ^ 3) * S.N (spot (S.F.v j) e) * (S'.sig (spot (S.F.v j) e) - S.sig (spot (S.F.v j) e)) ^ 2)
        + (-4) * Sum A t (fun e => (K j).M (place e) * (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * (S'.sig (spot (S.F.v j) e) - S.sig (spot (S.F.v j) e)) ^ 2)) := fun j => by
    have y1 : Cx t fun e => (K j).M (place e) * (4 * S.gam j e - 2 / S.gam j e - 1 / S.gam j e ^ 3) * S.N (spot (S.F.v j) e) * (S'.sig (spot (S.F.v j) e) - S.sig (spot (S.F.v j) e)) ^ 2 := cs_cx fun z hz => by
      have g := kgam M (P.mem hz) j
      have h1 : ContinuousAt (fun e => 4 * S.gam j e - 2 / S.gam j e - 1 / S.gam j e ^ 3) z := ((continuousAt_const.mul g).sub (continuousAt_const.div g (g0 j z hz))).sub (continuousAt_const.div (g.pow 3) (pow_ne_zero 3 (g0 j z hz)))
      exact (((P.mc j).mul h1).mul (kn0 j z hz)).mul ((ks0 j z hz).pow 2)
    have y2 : Cx t fun e => (K j).M (place e) * (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * (S'.sig (spot (S.F.v j) e) - S.sig (spot (S.F.v j) e)) ^ 2) := cs_cx fun z hz =>
      ((P.mc j).mul (kgi M (P.mem hz) j)).mul ((kn0 j z hz).mul ((ks0 j z hz).pow 2))
    rw [← Sum_mul, ← Sum_mul, ← Sum_mul, ← cx_add (con 2 (ord_cx fun e he => P.o5 (e := e) he j)) (ord_cx fun e he => P.o6 (e := e) he j), ← cx_add (con (-2) y1) (con (-4) y2)]
    refine Sum_congr fun e he => ?_
    unfold e3v c4v phi
    rw [Pr.tau_at (show spot (S.F.v j) e 0 = t from he)]
    have := g0 j e he
    field_simp; ring
  have B' := Finset.sum_congr rfl fun j (_ : j ∈ (Finset.univ : Finset (Fin k))) => B j
  simp only [Finset.sum_add_distrib, ← Finset.mul_sum] at B'
  -- the push's potential, and the volume's rate
  have Y : Sum A t (c5v S S' t) = -48 * Sum A t fun e => S.root e * S.F.nu e * S.Y e * (S'.sig e - S.sig e) ^ 2 := by
    rw [← Sum_mul]; exact Sum_congr fun e he => by unfold c5v; rw [Pr.tau_at he]
  have R : Sum A t (fun e => S.root e * tau S S' t e ^ 2) = Sum A t fun e => S.root e * (S'.sig e - S.sig e) ^ 2 := Sum_congr fun e he => by rw [Pr.tau_at he]
  rw [Y, R] at L
  have L2 := mul_le_mul_of_nonneg_left L (by norm_num : (0 : ℝ) ≤ 1 / 2)
  rw [mul_zero] at L2
  refine le_trans (le_of_eq ?_) L2
  linear_combination (-1 / 2) * V + (4 * Real.pi * w.c.G) * B' + 2 * C
end LCC13
