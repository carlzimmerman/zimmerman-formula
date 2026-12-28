import LCC21_Allow
/-! The first change of the action about a resting sheet world vanishes if the equations hold at every height: all fields but the places of matter, all ten parts of the metric free. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3 LCC13
open LCC4 (emb spot_emb)
open LCC19.Whole (Big TT Chg Den Mat big there Runs slo see see_eq see1 Ia chF chL den_cd mat_cd)

variable {s : Sheet} {r A : ℝ} {w : Law} {M0 m0 Ms ms : ℝ → ℝ} {tau : ℝ}

/-! ### the parts of a change -/
noncomputable def lH (a b : Fin 4) : Chg →L[ℝ] ℝ := (ContinuousLinearMap.proj b : (Fin 4 → ℝ) →L[ℝ] ℝ) ∘L (ContinuousLinearMap.proj a : TT →L[ℝ] (Fin 4 → ℝ)) ∘L ContinuousLinearMap.fst ℝ TT _
noncomputable def l4 : Chg →L[ℝ] ℝ × ℝ × ℝ × ℝ := ContinuousLinearMap.fst ℝ _ _ ∘L ContinuousLinearMap.snd ℝ TT _
noncomputable def ly : Chg →L[ℝ] ℝ := ContinuousLinearMap.fst ℝ _ _ ∘L l4
noncomputable def lν : Chg →L[ℝ] ℝ := ContinuousLinearMap.fst ℝ _ _ ∘L ContinuousLinearMap.snd ℝ _ _ ∘L l4
noncomputable def lk : Chg →L[ℝ] ℝ := ContinuousLinearMap.fst ℝ _ _ ∘L ContinuousLinearMap.snd ℝ _ _ ∘L ContinuousLinearMap.snd ℝ _ _ ∘L l4
noncomputable def lm : Chg →L[ℝ] ℝ := ContinuousLinearMap.snd ℝ _ _ ∘L ContinuousLinearMap.snd ℝ _ _ ∘L ContinuousLinearMap.snd ℝ _ _ ∘L l4
lemma lH_at (a b : Fin 4) (φ : Chg) : lH a b φ = φ.1 a b := rfl
lemma ly_at (φ : Chg) : ly φ = φ.2.1.1 := rfl
lemma lν_at (φ : Chg) : lν φ = φ.2.1.2.1 := rfl
lemma lk_at (φ : Chg) : lk φ = φ.2.1.2.2.1 := rfl
lemma lm_at (φ : Chg) : lm φ = φ.2.1.2.2.2 := rfl
noncomputable def lV (u : Space) : Chg →L[ℝ] ℝ := lH 0 0 + (2 : ℝ) • ∑ i : Fin 3, (u i) • lH 0 i.succ + ∑ i : Fin 3, ∑ l : Fin 3, (u i * u l) • lH i.succ l.succ
lemma lV_at (u : Space) (φ : Chg) : lV u φ = HV φ.1 u := by
  unfold lV HV
  simp only [add_apply, smul_apply, sum_apply, lH_at, smul_eq_mul]
  congr 1
  · congr 2; exact Finset.sum_congr rfl fun i _ => mul_comm _ _
  · exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by ring

/-- the density's first change, at a height with the values of a sheet -/
noncomputable def Dv (w : Law) (s : Sheet) (tau x : ℝ) (φ : Chg) (K : Fin 4 → Chg) : ℝ :=
  s.V x * (((-(s.q x * (s.q x - 2 * s.a x)) / (s.n x ^ 2 * s.X x) * φ.1 0 0 - s.q x * (2 * s.a x + s.q x) / s.X x ^ 2 * φ.1 1 1 - s.q x ^ 2 / (s.X x * s.Z x) * (φ.1 2 2 + φ.1 3 3)
          + (s.p x + 2 * s.q x - s.a x) / (s.n x ^ 2 * s.X x) * (K 0).1 0 1 - 2 * s.q x / (s.n x ^ 2 * s.X x) * (K 1).1 0 0 + (s.a x + s.q x) / (s.X x * s.Z x) * ((K 1).1 2 2 + (K 1).1 3 3) - (s.a x + s.p x) / (s.X x * s.Z x) * ((K 2).1 1 2 + (K 3).1 1 3))
          - w.Lam * (-(φ.1 0 0) / s.n x ^ 2 + φ.1 1 1 / s.X x + (φ.1 2 2 + φ.1 3 3) / s.Z x)) / (16 * Real.pi * w.c.G)
        + 1 / 2 * (-(φ.1 0 0) / s.n x ^ 2 + φ.1 1 1 / s.X x + (φ.1 2 2 + φ.1 3 3) / s.Z x) * s.L0 w x
        + (φ.2.2.1.1 0 * deriv s.y x + s.P x * (K 1).2.1.1 + φ.2.1.1 * s.ν + s.y x * φ.2.1.2.1 + φ.2.1.2.2.1 * s.μ + s.κ x * φ.2.1.2.2.2 + φ.2.2.1.2.1 0 * deriv s.κ x + s.Q x * (K 1).2.1.2.2.1 + s.ζ x * (K 1).2.1.2.1 + s.ξ x * (K 1).2.1.2.2.2)
        - s.u w x * ((φ.1 1 1 * s.P x ^ 2 / 2 + s.X x * s.P x * φ.2.2.1.1 0) / s.pp x - tau * φ.2.1.2.2.2 / kk w.c)
        + (φ.2.1.1 * s.P x + s.y x * φ.2.2.1.1 0 + φ.2.1.2.2.1 * s.Q x + s.κ x * φ.2.2.1.2.1 0) * s.a x + (s.y x * s.P x + s.κ x * s.Q x) * (s.a x * φ.1 0 0 / s.n x ^ 2 - (K 1).1 0 0 / (2 * s.n x ^ 2)))

lemma root_run (X Z : ℝ) (j : Fin 5) : X * run r j 0 ^ 2 + Z * run r j 1 ^ 2 + Z * run r j 2 ^ 2 = if j = 0 then 0 else Z * r ^ 2 := by
  fin_cases j <;> simp [run]
/-- the root of each kind -/
noncomputable def Sheet.rj (s : Sheet) (r : ℝ) (j : Fin 5) (x : ℝ) : ℝ := √(s.n x ^ 2 - if j = 0 then 0 else s.Z x * r ^ 2)

section
variable (g : Good s r A)
include g
lemma rj_pos (j : Fin 5) (x : ℝ) : 0 < s.rj r j x := by
  refine Real.sqrt_pos.2 (sub_pos.2 ?_); split_ifs
  · exact pow_pos (g.pos x).1 2
  · exact g.slow x
/-- what all kinds add at one height -/
lemma mat_sum (x : ℝ) (φ : Chg) : ∑ j : Fin 5, mv (s.n x) (s.y x) (s.κ x) (s.rj r j x) (if j = 0 then M0 x else Ms x) (if j = 0 then m0 x else ms x) (run r j) φ =
    -(M0 x / (2 * s.n x) + 2 * Ms x / s.sq r x + (m0 x + 4 * ms x) * (s.y x + s.κ x) / (2 * s.n x)) * φ.1 0 0 - Ms x * r ^ 2 / s.sq r x * (φ.1 2 2 + φ.1 3 3) + (m0 x + 4 * ms x) * s.n x * (φ.2.1.1 + φ.2.1.2.2.1) := by
  have r0 : s.rj r 0 x = s.n x := by unfold Sheet.rj; simp [Real.sqrt_sq (g.pos x).1.le]
  have rs : ∀ j : Fin 5, j ≠ 0 → s.rj r j x = s.sq r x := fun j hj => by unfold Sheet.rj Sheet.sq; simp [hj]
  rw [Fin.sum_univ_five, r0, rs 1 (by decide), rs 2 (by decide), rs 3 (by decide), rs 4 (by decide)]
  unfold mv HV
  simp only [Fin.sum_univ_three]
  simp [run]
  ring

variable (hw : ContDiff ℝ 1 w.thr) (E : Eqs w s r tau M0 m0 Ms ms) {f : Event → Chg}
include hw E
lemma den_val (dl : Differentiable ℝ f) (fs : ∀ e i j, (f e).1 i j = (f e).1 j i) (e : Event) :
    fderiv ℝ (Den w) (big (s.story r).F (s.story r).l e) (see (f e, slo f e)) = Dv w s tau (e 1) (f e) (slo f e) := by
  obtain ⟨n0, X0, Z0⟩ := g.pos (e 1)
  have d := (den_cd (sheet_fits g w hw univ) (e := e) (mem_univ _)).differentiableAt (by simp)
  have a := line_slope d (see (f e, slo f e))
  have K : ∀ c i j, (slo f e c).1 i j = (slo f e c).1 j i := fun c i j => by
    have h : ∀ i j, lH i j (fderiv ℝ f e (Pi.single c 1)) = D c (fun z => (f z).1 i j) e := fun i j => congrArg (fun M => M (Pi.single c 1)) ((lH i j).hasFDerivAt.comp e (dl e).hasFDerivAt).fderiv.symm
    show lH i j (fderiv ℝ f e (Pi.single c 1)) = lH j i (fderiv ℝ f e (Pi.single c 1))
    rw [h, h]; simp only [fs _ i j]
  rw [sheet_big g e, see_eq] at a ⊢
  have b := den_line (a := deriv s.n (e 1) / s.n (e 1)) (p := deriv s.X (e 1) / (2 * s.X (e 1))) (q := deriv s.Z (e 1) / (2 * s.Z (e 1))) (y := s.y (e 1)) (y1 := deriv s.y (e 1)) (ν := s.ν) (κ := s.κ (e 1)) (κ1 := deriv s.κ (e 1)) (Q := s.Q (e 1)) (ζ := s.ζ (e 1)) (ξ := s.ξ (e 1))
    n0 X0 Z0 w E.thr (E.first (e 1)) (H := (f e).1) (K := fun c => (slo f e c).1) (fs e) K (f e).2.1.1 (f e).2.1.2.1 (f e).2.1.2.2.1 (f e).2.1.2.2.2 (∑ i, (slo f e i.succ).2.2.2 i)
    (fun i => (slo f e i.succ).2.1.1) (fun i => (slo f e i.succ).2.1.2.1) (fun i => (slo f e i.succ).2.1.2.2.1) (fun i => (slo f e i.succ).2.1.2.2.2) (f e).2.2.1.1 (f e).2.2.1.2.1 (f e).2.2.1.2.2.1 (f e).2.2.1.2.2.2
  exact a.unique b
end
end LCC21
