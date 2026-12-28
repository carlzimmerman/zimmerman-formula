import LCC21_Allow2
/-! The first change, event by event, as a sum of pieces each of which sums to nothing over space-time. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3 LCC13
open LCC4 (emb spot_emb)
open LCC19.Whole (Big TT Chg Den Mat big there Runs slo see see_eq see1 Ia chF chL den_cd mat_cd)

variable {s : Sheet} {r A : ℝ} {w : Law} {M0 m0 Ms ms : ℝ → ℝ} {tau : ℝ}

section
variable (g : Good s r A) (hw : ContDiff ℝ 1 w.thr) (E : Eqs w s r tau M0 m0 Ms ms) {f : Event → Chg}
include g hw E
/-- the first change of the density, with what each kind adds where it stands -/
lemma Ia_val (dl : Differentiable ℝ f) (fs : ∀ e i j, (f e).1 i j = (f e).1 j i) (e : Event) :
    Ia w (heap M0 m0 Ms ms) (s.story r) f e = Dv w s tau (e 1) (f e) (slo f e)
      - ∑ j : Fin 5, mv (s.n (e 1)) (s.y (e 1)) (s.κ (e 1)) (s.rj r j (e 1)) (if j = 0 then M0 (e 1) else Ms (e 1)) (if j = 0 then m0 (e 1) else ms (e 1)) (run r j) (f (spot (fun z : Event => z 0 • run r j) e)) := by
  obtain ⟨n0, X0, Z0⟩ := g.pos (e 1)
  unfold Ia
  rw [den_val g hw E dl fs e]
  congr 1
  refine Finset.sum_congr rfl fun j _ => ?_
  have hd := (mat_cd (sheet_fits g w hw univ) (K := heap M0 m0 Ms ms) (e := e) (mem_univ _) j).differentiableAt (by simp)
  have hi : spot ((s.story r).F.v j) e 1 = e 1 := run_high j e
  have t : LCC19.Whole.there (s.story r).F (spot ((s.story r).F.v j) e) = ((fun a b => sg (s.n (e 1)) (s.X (e 1)) (s.Z (e 1)) a b), s.y (e 1), s.κ (e 1)) := by
    show ((fun a b => sg (s.n (spot ((s.story r).F.v j) e 1)) (s.X (spot ((s.story r).F.v j) e 1)) (s.Z (spot ((s.story r).F.v j) e 1)) a b), s.y (spot ((s.story r).F.v j) e 1), s.κ (spot ((s.story r).F.v j) e 1)) = _
    rw [hi]
  have p : par1 (heap M0 m0 Ms ms) (s.story r) j e = ((if j = 0 then M0 (e 1) else Ms (e 1)), (if j = 0 then m0 (e 1) else ms (e 1)), run r j) := by
    unfold par1; rw [heap_M, heap_m, run_dash]
  rw [t, p, heap_f] at hd ⊢
  have R := root_run (r := r) (s.X (e 1)) (s.Z (e 1)) j
  have sl : s.X (e 1) * run r j 0 ^ 2 + s.Z (e 1) * run r j 1 ^ 2 + s.Z (e 1) * run r j 2 ^ 2 < s.n (e 1) ^ 2 := by
    rw [R]; split_ifs
    · exact pow_pos n0 2
    · exact g.slow _
  rw [mat_slope n0 X0 Z0 sl (fs _) hd, R]; rfl

/-- the pieces -/
lemma Ia_pieces (dl : Differentiable ℝ f) (fs : ∀ e i j, (f e).1 i j = (f e).1 j i) (e : Event) :
    Ia w (heap M0 m0 Ms ms) (s.story r) f e =
      (((((((((((s.V (e 1) * ((-(s.q (e 1) * (s.q (e 1) - 2 * s.a (e 1))) / (s.n (e 1) ^ 2 * s.X (e 1)) + w.Lam / s.n (e 1) ^ 2) / (16 * Real.pi * w.c.G) - s.L0 w (e 1) / (2 * s.n (e 1) ^ 2) + (s.y (e 1) * s.P (e 1) + s.κ (e 1) * s.Q (e 1)) * s.a (e 1) / s.n (e 1) ^ 2) + M0 (e 1) / (2 * s.n (e 1)) + 2 * Ms (e 1) / s.sq r (e 1) + (m0 (e 1) + 4 * ms (e 1)) * (s.y (e 1) + s.κ (e 1)) / (2 * s.n (e 1))) * lH 0 0 (f e) + s.V (e 1) * (-(2 * s.q (e 1) / (s.n (e 1) ^ 2 * s.X (e 1))) / (16 * Real.pi * w.c.G) - (s.y (e 1) * s.P (e 1) + s.κ (e 1) * s.Q (e 1)) / (2 * s.n (e 1) ^ 2)) * lH 0 0 (slo f e 1))
      + ((s.V (e 1) * ((-(s.q (e 1) ^ 2) / (s.X (e 1) * s.Z (e 1)) - w.Lam / s.Z (e 1)) / (16 * Real.pi * w.c.G) + s.L0 w (e 1) / (2 * s.Z (e 1))) + Ms (e 1) * r ^ 2 / s.sq r (e 1)) * (lH 2 2 + lH 3 3) (f e) + s.V (e 1) * ((s.a (e 1) + s.q (e 1)) / (s.X (e 1) * s.Z (e 1))) / (16 * Real.pi * w.c.G) * (lH 2 2 + lH 3 3) (slo f e 1)))
      + ((s.V (e 1) * (s.ν + s.P (e 1) * s.a (e 1)) - (m0 (e 1) + 4 * ms (e 1)) * s.n (e 1)) * ly (f e) + s.V (e 1) * s.P (e 1) * ly (slo f e 1)))
      + ((s.V (e 1) * (s.μ + s.Q (e 1) * s.a (e 1)) - (m0 (e 1) + 4 * ms (e 1)) * s.n (e 1)) * lk (f e) + s.V (e 1) * s.Q (e 1) * lk (slo f e 1)))
      + (s.V (e 1) * s.y (e 1) * lν (f e) + s.V (e 1) * s.ζ (e 1) * lν (slo f e 1)))
      + (s.V (e 1) * (s.κ (e 1) + s.u w (e 1) * tau / kk w.c) * lm (f e) + s.V (e 1) * s.ξ (e 1) * lm (slo f e 1)))
      + s.V (e 1) * ((s.p (e 1) + 2 * s.q (e 1) - s.a (e 1)) / (s.n (e 1) ^ 2 * s.X (e 1))) / (16 * Real.pi * w.c.G) * lH 0 1 (slo f e 0))
      + s.V (e 1) * (-((s.a (e 1) + s.p (e 1)) / (s.X (e 1) * s.Z (e 1)))) / (16 * Real.pi * w.c.G) * lH 1 2 (slo f e 2))
      + s.V (e 1) * (-((s.a (e 1) + s.p (e 1)) / (s.X (e 1) * s.Z (e 1)))) / (16 * Real.pi * w.c.G) * lH 1 3 (slo f e 3)))
      + ∑ j : Fin 5, (mv (s.n (e 1)) (s.y (e 1)) (s.κ (e 1)) (s.rj r j (e 1)) (if j = 0 then M0 (e 1) else Ms (e 1)) (if j = 0 then m0 (e 1) else ms (e 1)) (run r j) (f e) - mv (s.n (e 1)) (s.y (e 1)) (s.κ (e 1)) (s.rj r j (e 1)) (if j = 0 then M0 (e 1) else Ms (e 1)) (if j = 0 then m0 (e 1) else ms (e 1)) (run r j) (f (spot (fun z : Event => z 0 • run r j) e))) := by
  rw [Ia_val g hw E dl fs e, Finset.sum_sub_distrib, mat_sum g (e 1) (f e)]
  simp only [add_apply, lH_at, ly_at, lν_at, lk_at, lm_at]
  have e1 := E.e11 (e 1); have e2 := E.eP (e 1); have e3 := E.eQ (e 1)
  unfold Dv
  linear_combination s.V (e 1) * (f e).1 1 1 * e1 + s.V (e 1) * (f e).2.2.1.1 0 * e2 + s.V (e 1) * (f e).2.2.1.2.1 0 * e3
end
end LCC21
