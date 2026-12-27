import LCC13_Place2
import LCC19_Statement
import LCC19_p13Place
/-! For the wider class of motions: what LCC13_Place2 proves of a motion, word for word. Matter's momentum and energy: how their changes differ between two motions in one state. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19
open LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb emb_zero emb_succ)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}
/-- along a line of where and how fast -/
lemma Bit_line (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J) (j : Fin k) (δ : (ℝ × ℝ × Space) × Event) : HasDerivAt (fun r : ℝ => Bit S (K j).f (qv K S j e + r • δ)) (fderiv ℝ (Bit S (K j).f) (qv K S j e) δ) 0 := by
  have c := ((Bit_at M he j).differentiableAt (by simp)).hasFDerivAt
  have L : HasDerivAt (fun r : ℝ => qv K S j e + r • δ) δ 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const δ).const_add (qv K S j e)
  have h' : HasFDerivAt (Bit S (K j).f) (fderiv ℝ (Bit S (K j).f) (qv K S j e)) (qv K S j e + (0 : ℝ) • δ) := by rw [zero_smul, add_zero]; exact c
  exact h'.comp_hasDerivAt (0 : ℝ) L
/-- the change of speed reads the momentum -/
lemma Bit_speed (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J) (j : Fin k) (ζ : Space) : fderiv ℝ (Bit S (K j).f) (qv K S j e) ((0, 0, ζ), 0) = -((K j).M (place e) * ∑ i, S.mom j e i * ζ i) := by
  refine (Bit_line M he j _).unique ?_
  have o := own_pos M he j
  have sy : ∀ a b, S.h (spot (S.F.v j) e) a b = S.h (spot (S.F.v j) e) b a := fun a b => M.symm (e := spot (S.F.v j) e) he a b
  have o2 : S.own j e ^ 2 = S.N (spot (S.F.v j) e) ^ 2 - sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e) := Real.sq_sqrt (Real.sqrt_pos.1 o).le
  have q : ∀ r : ℝ, S.N (spot (S.F.v j) e) ^ 2 - sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e + r • ζ) = S.own j e ^ 2 - r * (2 * ∑ i, (∑ l, S.h (spot (S.F.v j) e) i l * dash (S.F.v j) e l) * ζ i) - r ^ 2 * sq (S.h (spot (S.F.v j) e)) ζ := fun r => by
    rw [o2]; unfold sq; simp only [PiLp.add_apply, PiLp.smul_apply, smul_eq_mul, Fin.sum_univ_three]
    rw [sy 1 0, sy 2 0, sy 2 1]; ring
  have p : ∀ r : ℝ, qv K S j e + r • (((0, 0, ζ), 0) : (ℝ × ℝ × Space) × Event) = (((K j).M (place e), (K j).m (place e), dash (S.F.v j) e + r • ζ), spot (S.F.v j) e) := fun r =>
    Prod.ext (Prod.ext (show (K j).M (place e) + r * 0 = (K j).M (place e) by ring) (Prod.ext (show (K j).m (place e) + r * 0 = (K j).m (place e) by ring) rfl)) (show spot (S.F.v j) e + r • (0 : Event) = spot (S.F.v j) e by rw [smul_zero, add_zero])
  simp only [p]
  unfold Bit Lump; simp only [q]
  have l := ((((hasDerivAt_id' (0 : ℝ)).mul_const (2 * ∑ i, (∑ l, S.h (spot (S.F.v j) e) i l * dash (S.F.v j) e l) * ζ i)).const_sub (S.own j e ^ 2)).fun_sub (((hasDerivAt_id' (0 : ℝ)).fun_pow 2).mul_const (sq (S.h (spot (S.F.v j) e)) ζ))).sqrt (by rw [zero_mul, sub_zero, zero_pow two_ne_zero, zero_mul, sub_zero]; exact (pow_pos o 2).ne')
  refine ((l.const_mul ((K j).M (place e))).add_const _).congr_deriv ?_
  have s : √(S.own j e ^ 2 - 0 * (2 * ∑ i, (∑ l, S.h (spot (S.F.v j) e) i l * dash (S.F.v j) e l) * ζ i) - 0 ^ 2 * sq (S.h (spot (S.F.v j) e)) ζ) = S.own j e := by rw [zero_mul, sub_zero, zero_pow two_ne_zero, zero_mul, sub_zero, Real.sqrt_sq o.le]
  rw [s]
  have m : ∑ i, S.mom j e i * ζ i = (∑ i, (∑ l, S.h (spot (S.F.v j) e) i l * dash (S.F.v j) e l) * ζ i) / S.own j e := by
    rw [Finset.sum_div]; exact Finset.sum_congr rfl fun i _ => by unfold Story.mom; ring
  rw [m]; field_simp; ring
section one
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S)
include hK M in
lemma Bit_glue (j : Fin k) : Glued A fun e => fderiv ℝ (Bit S (K j).f) (qv K S j e) := fun e i => by
  have a : qv K S j (e + A • Pi.single i.succ 1) = qv K S j e + ((0, A • Pi.single i.succ 1) : (ℝ × ℝ × Space) × Event) := by
    unfold qv; rw [par1_glue hK M j e i, spot_glue (M.glue_v j) e i]; exact Prod.ext (add_zero _).symm rfl
  have b : (fun x => Bit S (K j).f (x + ((0, A • Pi.single i.succ 1) : (ℝ × ℝ × Space) × Event))) = Bit S (K j).f := funext fun x => by
    have g := M.glued
    show Lump (x.1 + 0).1 (x.1 + 0).2.1 _ (S.N (x.2 + A • Pi.single i.succ 1)) (S.h (x.2 + A • Pi.single i.succ 1)) (S.N (x.2 + A • Pi.single i.succ 1) * S.F.y (x.2 + A • Pi.single i.succ 1)) (S.N (x.2 + A • Pi.single i.succ 1) * S.F.kap (x.2 + A • Pi.single i.succ 1)) (x.1 + 0).2.2 = _
    rw [g.1 x.2 i, g.2.1 x.2 i, g.2.2.2.1 x.2 i, g.2.2.2.2.2.2.1 x.2 i, add_zero]; rfl
  show fderiv ℝ (Bit S (K j).f) (qv K S j (e + A • Pi.single i.succ 1)) = _
  rw [a, ← fderiv_comp_add_right, b]
include oJ hA hK M in
/-- MATTER'S OWN EQUATION ON A SLICE, told by what the action reads -/
theorem place_law (ht : t ∈ J) (j : Fin k) {ζ : Event → Space} (hζ : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 ζ e) (gζ : Glued A ζ) :
    HasDerivAt (fun s => Sum A s fun e => -((K j).M (place e) * ∑ i, S.mom j e i * ζ e i)) (Sum A t fun e => fderiv ℝ (Bit S (K j).f) (qv K S j e) ((0, 0, fderiv ℝ ζ e (Pi.single 0 1)), emb (ζ e))) t := by
  set Q := (ℝ × ℝ × Space) × Event
  have cQ : ∀ e, e 0 ∈ J → ContinuousAt (fun e => fderiv ℝ (Bit S (K j).f) (qv K S j e)) e := fun e he =>
    (((Bit_at M he j).fderiv_right (m := 0) (by simp)).continuousAt).comp (f := qv K S j) ((par1_ca hK M he j).prodMk (M.spot_ca he j))
  let iu : Space →L[ℝ] Q := ContinuousLinearMap.inl ℝ (ℝ × ℝ × Space) Event ∘L ContinuousLinearMap.inr ℝ ℝ (ℝ × Space) ∘L ContinuousLinearMap.inr ℝ ℝ Space
  let iz : Space →L[ℝ] Q := ContinuousLinearMap.inr ℝ (ℝ × ℝ × Space) Event ∘L emb
  have sum : ∀ (e : Event) (x : Space) (d : Fin 4 → Space), (fderiv ℝ (Bit S (K j).f) (qv K S j e) ∘L iz) x + ∑ i, (if i = 0 then fderiv ℝ (Bit S (K j).f) (qv K S j e) ∘L iu else 0) (d i) = fderiv ℝ (Bit S (K j).f) (qv K S j e) ((0, 0, d 0), emb x) := fun e x d => by
    rw [Fin.sum_univ_succ, Finset.sum_eq_zero fun i _ => by rw [ite_eq_right (Fin.succ_ne_zero i)]; rfl, add_zero, ite_eq_left rfl]
    show fderiv ℝ (Bit S (K j).f) (qv K S j e) (iz x) + fderiv ℝ (Bit S (K j).f) (qv K S j e) (iu (d 0)) = _
    rw [← map_add]; congr 1
    show (((0 : ℝ × ℝ × Space) + (0, 0, d 0)), emb x + 0) = _; rw [zero_add, add_zero]
  have s := slices (k := 0) oJ hA (E := Space) (a := fun e => fderiv ℝ (Bit S (K j).f) (qv K S j e) ∘L iz) (b := fun i e => if i = 0 then fderiv ℝ (Bit S (K j).f) (qv K S j e) ∘L iu else 0) (c := fun i => i.elim0) (v := fun i => i.elim0)
    (fun e he => (cQ e he).clm_comp continuousAt_const) (fun i e he => by
      by_cases h : i = 0
      · simp only [h, ite_true]; exact (cQ e he).clm_comp continuousAt_const
      · simp only [h, ite_false]; exact continuousAt_const) (fun i => i.elim0) (fun i => i.elim0)
    ((Bit_glue hK M j).map fun L => L ∘L iz) (fun i => (Bit_glue hK M j).map fun L => if i = 0 then L ∘L iu else 0) (fun i => i.elim0) (fun i => i.elim0) (fun f hf => by
      rw [Fin.sum_univ_zero, sub_zero, ← first_v M oJ hK j hf]
      refine integral_congr_ae (ae_of_all _ fun e => ?_)
      simp only []
      rw [sum e (f e) fun i => fderiv ℝ f e (Pi.single i 1), dash_eq ((hf.1.differentiable (by simp)) e)]) hζ gζ ht
  rw [Fin.sum_univ_zero, sub_zero] at s
  have e2 : (∫ x in cube A, ((fderiv ℝ (Bit S (K j).f) (qv K S j (Fin.cons t x)) ∘L iz) (ζ (Fin.cons t x)) + ∑ i, (if i = 0 then fderiv ℝ (Bit S (K j).f) (qv K S j (Fin.cons t x)) ∘L iu else 0) (fderiv ℝ ζ (Fin.cons t x) (Pi.single i 1)))) = Sum A t fun e => fderiv ℝ (Bit S (K j).f) (qv K S j e) ((0, 0, fderiv ℝ ζ e (Pi.single 0 1)), emb (ζ e)) :=
    integral_congr_ae (ae_of_all _ fun x => sum _ _ fun i => fderiv ℝ ζ (Fin.cons t x) (Pi.single i 1))
  rw [e2] at s
  refine s.congr_of_eventuallyEq ?_
  filter_upwards [oJ.mem_nhds ht] with s hs
  refine integral_congr_ae (ae_of_all _ fun x => ?_)
  have b := Bit_speed M (e := Fin.cons s x) hs j (ζ (Fin.cons s x))
  simp only [ite_true]
  exact b.symm
end one
end LCC19
