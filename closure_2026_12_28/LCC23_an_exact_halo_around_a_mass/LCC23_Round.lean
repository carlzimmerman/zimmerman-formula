import LCC22_Round
import LCC23_Place
/-! MOVING THE MATTER, summed over all places: the centre is no obstacle. With this the round world is `Steady`. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC22
open LCC1 LCC3 LCC21
open LCC2 hiding far
open LCC13 hiding far
open LCC19.Whole (Big TT Chg Den Mat big there Runs dens_big)

lemma root_near {n q : ℝ} (hn : 0 < n) (hq : 0 ≤ q) : |√(n ^ 2 - q) - n| ≤ q / n := by
  have t0 := Real.sqrt_nonneg (n ^ 2 - q)
  have t1 : √(n ^ 2 - q) ≤ n := by rw [Real.sqrt_le_left hn.le]; linarith
  rw [abs_of_nonpos (by linarith), le_div_iff₀ hn]
  rcases le_or_gt 0 (n ^ 2 - q) with h | h
  · have := Real.sq_sqrt h; nlinarith
  · rw [Real.sqrt_eq_zero_of_nonpos h.le]; nlinarith
lemma spd_c {V : Event → Space} (hV : ContDiff ℝ ∞ V) : Continuous (spd V) := by
  have a : Continuous fun e => dash V e := by
    rw [show (fun e => dash V e) = _ from funext fun e => dash_eq (hV.differentiable (by simp) e)]; exact (hV.continuous_fderiv (by simp)).clm_apply continuous_const
  have c : ∀ i : Fin 3, Continuous fun e => dash V e i := fun i => (EuclideanSpace.proj i : Space →L[ℝ] ℝ).continuous.comp a
  unfold spd; exact (((c 0).pow 2).add ((c 1).pow 2)).add ((c 2).pow 2)
variable {w : Law} {b : Body} {tau : ℝ} {T : Set ℝ} {x u z F dx du dF : ℝ → ℝ}
section
variable (E : Eqs w b tau T x u z F dx du dF)
include E
lemma mov_meas {V : Event → Space} (hV : ContDiff ℝ ∞ V) (s : ℝ) : Measurable (mov b V s) := by
  have r := went_c hV.continuous s
  have d := spd_c hV
  have c1 : Continuous fun e => √(b.N (went V s e) ^ 2 - b.B (went V s e) ^ 2 * (s ^ 2 * spd V e)) - b.N (far e) := by
    have := E.cN.comp r; have := E.cB.comp r; have := E.cN.comp far_c; fun_prop
  have c2 : Continuous fun e => b.N (went V s e) * b.y (went V s e) - b.N (far e) * b.y (far e) := by
    have := E.cN.comp r; have := E.cy.comp r; have := E.cN.comp far_c; have := E.cy.comp far_c; fun_prop
  exact (((E.meas.1.comp far_c.measurable).mul c1.measurable).add ((E.meas.2.comp far_c.measurable).mul c2.measurable)).neg
lemma mov_off {V : Event → Space} (hV : ContDiff ℝ ∞ V) {e : Event} (h : e ∉ tsupport V) (s : ℝ) : mov b V s e = 0 := by
  have z := near0 h
  have z1 : dash V e = 0 := by rw [dash_eq (hV.differentiable (by simp) e), z.fderiv_eq]; simp
  have q : spd V e = 0 := by unfold spd; rw [z1]; simp
  have r : went V s e = far e := by rw [went_place, z.self_of_nhds, smul_zero, add_zero]; rfl
  unfold mov; rw [q, r, mul_zero, mul_zero, sub_zero, Real.sqrt_sq (E.pos _).1.le]; ring
theorem places_none {J : Set ℝ} {V : Event → Space} (hV : LCC3.Bump J V) :
    HasDerivAt (fun s : ℝ => LCC12.change w b.stuff b.story.F b.story.l { b.story.F with v := Function.update b.story.F.v 0 fun e => b.story.F.v 0 e + s • V e } b.story.l) 0 0 := by
  have cK : IsCompact (tsupport V) := hV.2.1.isCompact
  obtain ⟨A, A0, hA⟩ := compact_room cK
  obtain ⟨C1, h1⟩ := cK.exists_bound_of_continuousOn hV.1.continuous.continuousOn
  obtain ⟨C2, h2⟩ := cK.exists_bound_of_continuousOn (spd_c hV.1).continuousOn
  set A' := A + |C1| with hA'
  have cN := E.cN; have cB := E.cB; have cy := E.cy; have cx := E.cx; have cz := E.cz
  have n0 : ∀ r, b.N r ≠ 0 := fun r => (E.pos r).1.ne'
  obtain ⟨L1, L10, l1⟩ := lip (G := b.N) (G' := fun r => b.N r * x r) cN (by fun_prop) E.dN A'
  obtain ⟨L2, L20, l2⟩ := lip (G := fun r => b.N r * b.y r) (G' := fun r => b.N r * x r * b.y r + b.N r * (-(z r) - b.y r * x r)) (by fun_prop) (by fun_prop) (fun r h => (E.dN r h).fun_mul (E.dy r h)) A'
  obtain ⟨L3, l3⟩ := (isCompact_Icc (a := (0 : ℝ)) (b := A')).exists_bound_of_continuousOn (f := fun r => b.B r ^ 2 / b.N r) (Continuous.continuousOn (by fun_prop (disch := assumption)))
  obtain ⟨C, hC⟩ := E.tame A
  set S : Set Event := {e | e ∈ tsupport V ∧ 0 < far e} with hS
  have mS : MeasurableSet S := cK.measurableSet.inter (measurableSet_lt measurable_const far_c.measurable)
  have iM := weight E.meas.1 (fun r h hr => (hC r h hr).1) cK hA
  have im := weight E.meas.2 (fun r h hr => (hC r h hr).2) cK hA
  have key := hasFDerivAt_integral_of_dominated_loc_of_lip' (𝕜 := ℝ) (μ := volume.restrict S) (F := fun s e => mov b V s e) (F' := fun _ => (0 : ℝ →L[ℝ] ℝ)) (x₀ := (0 : ℝ)) (s := Metric.closedBall 0 1)
    (bound := fun e => ‖b.M (far e)‖ * (|L3| * |C2| + L1 * |C1|) + ‖b.m (far e)‖ * (L2 * |C1|)) (Metric.closedBall_mem_nhds 0 one_pos)
    (fun s _ => (mov_meas E hV.1 s).aestronglyMeasurable) ?_ aestronglyMeasurable_const ?_ ((iM.norm.mul_const _).add (im.norm.mul_const _)) ?_
  · have k := key.2
    rw [integral_zero] at k
    refine (k.hasDerivAt.congr_deriv (by simp)).congr_of_eventuallyEq (Eventually.of_forall fun s => ?_)
    show ∫ e, (LCC11.dens w b.stuff _ b.story.l e - LCC11.dens w b.stuff b.story.F b.story.l e) = ∫ e in S, mov b V s e
    rw [setIntegral_eq_integral_of_ae_compl_eq_zero]
    · refine integral_congr_ae ?_
      filter_upwards [far_pos_ae] with e h using dens_v E hV.1 h s
    · filter_upwards [far_pos_ae] with e h he using mov_off E hV.1 (fun q => he ⟨q, h⟩) s
  · refine (integrable_zero _ _ _).congr (ae_of_all _ fun e => ?_)
    show (0 : ℝ) = mov b V 0 e
    unfold mov; rw [went0, show b.N (far e) ^ 2 - b.B (far e) ^ 2 * (0 ^ 2 * spd V e) = b.N (far e) ^ 2 by ring, Real.sqrt_sq (E.pos _).1.le]; ring
  · refine (ae_restrict_iff' mS).2 (ae_of_all _ fun e he s hs => ?_)
    have s1 : |s| ≤ 1 := by simpa using hs
    have r1 := (hA e he.1).2
    have v1 : ‖V e‖ ≤ |C1| := (h1 e he.1).trans (le_abs_self _)
    have q1 : spd V e ≤ |C2| := by have := (h2 e he.1).trans (le_abs_self _); rwa [Real.norm_of_nonneg (spd_nn V e)] at this
    have R1 : |went V s e - far e| ≤ |s| * |C1| := (went_le V s e).trans (mul_le_mul_of_nonneg_left v1 (abs_nonneg _))
    have R0 : 0 ≤ went V s e := norm_nonneg _
    have R2 : went V s e ≤ A' := by
      have := (abs_le.1 R1).2; have : |s| * |C1| ≤ 1 * |C1| := mul_le_mul_of_nonneg_right s1 (abs_nonneg _); rw [hA']; linarith
    have r2 : far e ≤ A' := by rw [hA']; have := abs_nonneg C1; linarith
    have z0 : mov b V 0 e = 0 := by
      unfold mov; rw [went0, show b.N (far e) ^ 2 - b.B (far e) ^ 2 * (0 ^ 2 * spd V e) = b.N (far e) ^ 2 by ring, Real.sqrt_sq (E.pos _).1.le]; ring
    show ‖mov b V s e - mov b V 0 e‖ ≤ _
    rw [z0, sub_zero, sub_zero, Real.norm_eq_abs, Real.norm_eq_abs, Real.norm_eq_abs, Real.norm_eq_abs]
    have a1 : |b.N (went V s e) - b.N (far e)| ≤ L1 * (|s| * |C1|) := (l1 _ _ R0 R2 he.2.le r2).trans (mul_le_mul_of_nonneg_left R1 L10)
    have a2 : |b.N (went V s e) * b.y (went V s e) - b.N (far e) * b.y (far e)| ≤ L2 * (|s| * |C1|) := (l2 _ _ R0 R2 he.2.le r2).trans (mul_le_mul_of_nonneg_left R1 L20)
    have a3 : |√(b.N (went V s e) ^ 2 - b.B (went V s e) ^ 2 * (s ^ 2 * spd V e)) - b.N (went V s e)| ≤ |L3| * (|s| * |C2|) := by
      refine (root_near (E.pos _).1 (mul_nonneg (sq_nonneg _) (mul_nonneg (sq_nonneg _) (spd_nn V e)))).trans ?_
      have b1 : b.B (went V s e) ^ 2 / b.N (went V s e) ≤ |L3| := by
        have := (l3 _ ⟨R0, R2⟩).trans (le_abs_self _)
        rwa [Real.norm_of_nonneg (div_nonneg (sq_nonneg _) (E.pos _).1.le)] at this
      have b2 : s ^ 2 * spd V e ≤ |s| * |C2| := by
        refine mul_le_mul ?_ q1 (spd_nn V e) (abs_nonneg _)
        rw [← sq_abs]; nlinarith [abs_nonneg s]
      rw [show b.B (went V s e) ^ 2 * (s ^ 2 * spd V e) / b.N (went V s e) = b.B (went V s e) ^ 2 / b.N (went V s e) * (s ^ 2 * spd V e) by ring]
      exact mul_le_mul b1 b2 (mul_nonneg (sq_nonneg _) (spd_nn V e)) (abs_nonneg _)
    have a4 : |√(b.N (went V s e) ^ 2 - b.B (went V s e) ^ 2 * (s ^ 2 * spd V e)) - b.N (far e)| ≤ (|L3| * |C2| + L1 * |C1|) * |s| := by
      refine (abs_sub_le _ (b.N (went V s e)) _).trans ((add_le_add a3 a1).trans (le_of_eq (by ring)))
    unfold mov
    rw [abs_neg]
    refine (abs_add_le _ _).trans ?_
    rw [abs_mul, abs_mul, add_mul, mul_assoc, mul_assoc]
    exact add_le_add (mul_le_mul_of_nonneg_left a4 (abs_nonneg _)) (mul_le_mul_of_nonneg_left (a2.trans (le_of_eq (by ring))) (abs_nonneg _))
  · refine (ae_restrict_iff' mS).2 (ae_of_all _ fun e he => ?_)
    exact (mov_D E V he.2).hasFDerivAt.congr_fderiv (by ext; simp)
/-- A ROUND WORLD AT REST WITH THE RELATIONS `Eqs` IS ALLOWED: the action does not change to first order under any bounded smooth change of any field, of the helper, or of the places of the matter -/
theorem round_steady (J : Set ℝ) : LCC12.Steady w b.stuff J b.story.F b.story.l := steady_of E fun _ hV => places_none E hV
end
end LCC23
