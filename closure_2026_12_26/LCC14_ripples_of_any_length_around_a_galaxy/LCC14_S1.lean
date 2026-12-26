import LCC14_Core
import LCC14_Flat
/-! S1: where the action of small ripples comes from. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb spot_emb)
open LCC9 (spread grad)
open LCC10
set_option linter.unusedSectionVars false
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G G' : Rip k} {C D' : Set Event}

/-! ### Z holds no volume in space-time -/
lemma place_null (h : volume Z = 0) : volume {e : Event | place e ∈ Z} = 0 := by
  have a := volume_preserving_piFinSuccAbove (fun _ : Fin 4 => ℝ) 0
  have b := (PiLp.volume_preserving_ofLp (Fin 3)).symm (MeasurableEquiv.toLp 2 (Fin 3 → ℝ)).symm
  obtain ⟨Z', hZ, mZ, zZ⟩ := exists_measurable_superset_of_null h
  refine measure_mono_null (t := (MeasurableEquiv.piFinSuccAbove (fun _ : Fin 4 => ℝ) 0) ⁻¹' (univ ×ˢ ((MeasurableEquiv.toLp 2 (Fin 3 → ℝ)) ⁻¹' Z'))) (fun e he => ⟨trivial, hZ he⟩) ?_
  rw [a.measure_preimage (MeasurableSet.univ.prod ((MeasurableEquiv.toLp 2 (Fin 3 → ℝ)).measurable mZ)).nullMeasurableSet, Measure.volume_eq_prod, Measure.prod_prod]
  rw [show (⇑(MeasurableEquiv.toLp 2 (Fin 3 → ℝ)) ⁻¹' Z') = WithLp.toLp 2 ⁻¹' Z' from rfl, (PiLp.volume_preserving_toLp (Fin 3)).measure_preimage mZ.nullMeasurableSet, zZ, mul_zero]

/-! ### everything read is measurable -/
lemma qi_meas (i j : Fin 3) : Measurable fun h : Shape => qi h i j := by
  unfold qi
  have : ∀ h : Shape, (Matrix.of h)⁻¹ i j = (Matrix.of h).det⁻¹ * (Matrix.of h).adjugate i j := fun h => by rw [Matrix.inv_def, Ring.inverse_eq_inv']; rfl
  simp only [this]
  have c1 : Continuous fun h : Shape => Matrix.of h := continuous_id
  exact ((Continuous.matrix_det c1).measurable.inv).mul (((continuous_apply j).comp ((continuous_apply i).comp (Continuous.matrix_adjugate c1))).measurable)
lemma sheet_meas : Measurable fun p : Shape × ℝ => sheet p.1 p.2 := sheet_cont.measurable
lemma kin_meas : Measurable kin := by
  have q : ∀ i j, Measurable fun p : KJ × ℝ => qi (sheet p.1.2.2.2.1.1 p.2) i j := fun i j => (qi_meas i j).comp (sheet_meas.comp (by fun_prop : Measurable fun p : KJ × ℝ => (p.1.2.2.2.1.1, p.2)))
  have d : Measurable fun p : KJ × ℝ => (Matrix.of (sheet p.1.2.2.2.1.1 p.2)).det := sheet_det_cont.measurable.comp (f := fun p : KJ × ℝ => (p.1.2.2.2.1.1, p.2)) (by fun_prop)
  have x : Measurable kx := by unfold kx; fun_prop
  have E : ∀ i j, Measurable fun p : KJ × ℝ => kE p i j := fun i j => by unfold kE sheet; fun_prop
  have r := d.sqrt
  unfold kin; dsimp only; fun_prop
abbrev PJ := (ℝ × ℝ × ℝ × ℝ) × ((Fin 3 → ℝ) × (Fin 3 → ℝ) × (Fin 3 → ℝ) × (Fin 3 → ℝ)) × Shape × (Fin 3 → Shape)
def ofP (p : PJ) : Jet := ⟨p.1.1, p.1.2.1, p.1.2.2.1, p.1.2.2.2, p.2.1.1, p.2.1.2.1, p.2.1.2.2.1, p.2.1.2.2.2, p.2.2.1, p.2.2.2⟩
lemma curved_meas (r : ℝ) : Measurable fun p : PJ => curved (ofP p) r := by
  have q : ∀ i j, Measurable fun p : PJ => qi (sheet p.2.2.1 r) i j := fun i j => (qi_meas i j).comp (sheet_meas.comp (by fun_prop : Measurable fun p : PJ => (p.2.2.1, r)))
  have d : Measurable fun p : PJ => (Matrix.of (sheet p.2.2.1 r)).det := sheet_det_cont.measurable.comp (f := fun p : PJ => (p.2.2.1, r)) (by fun_prop)
  have g : ∀ k i j, Measurable fun p : PJ => ga (qi (sheet p.2.2.1 r)) (Fin.cons 0 fun m => r • p.2.2.2 m) k i j := fun k i j => by unfold ga; simp only [Fin.cons_succ, Pi.smul_apply, smul_eq_mul]; fun_prop
  unfold curved L3 Fl ofP; fun_prop
lemma bowed_meas (c : Par) (r : ℝ) : Measurable fun p : (ℝ × ℝ × ℝ × ℝ) × Shape × Space × Space => bowed c p.1.1 p.1.2.1 p.1.2.2.1 p.1.2.2.2 p.2.1 p.2.2.1 p.2.2.2 r := by
  have d : Measurable fun p : (ℝ × ℝ × ℝ × ℝ) × Shape × Space × Space => (Matrix.of (sheet p.2.1 r)).det := sheet_det_cont.measurable.comp (f := fun p : (ℝ × ℝ × ℝ × ℝ) × Shape × Space × Space => (p.2.1, r)) (by fun_prop)
  have W : Measurable c.W := (continuous_iff_continuousAt.2 fun p => (c.W_deriv p).continuousAt).measurable
  have f : Measurable fun p : (ℝ × ℝ × ℝ × ℝ) × Shape × Space × Space => fs p.2.1 p.2.2.1 p.2.2.2 r := by unfold fs sheet; fun_prop
  unfold bowed; fun_prop

section
variable (hS : Home (w.par S.mu) K S Z) (oJ : IsOpen J) (hG : Fair Z J G) (cD : IsCompact D') (hD : D' ⊆ {e | e 0 ∈ J})
include hS oJ hG cD hD
omit cD hD in
lemma D_ca {F : Event → ℝ} {e : Event} (h : ContDiffAt ℝ ∞ F e) (c : Fin 4) : ContinuousAt (D c F) e := (D_cd' (n := 0) h c (by simp)).continuousAt
/-- the action less the sum of slopes can be summed over a bounded piece -/
lemma core_meas (r : ℝ) : AEMeasurable (core w K S G r) (volume.restrict {e ∈ D' | place e ∉ Z}) := by
  set A := {e ∈ D' | place e ∉ Z} with hA
  have mA : MeasurableSet A := cD.measurableSet.inter ((hS.closed.preimage place_cd.continuous).measurableSet.compl)
  have sm := fun e (he : e ∈ A) => smooth_at hS oJ hG (hD he.1) he.2
  have cm : ∀ {E : Type} [TopologicalSpace E] [MeasurableSpace E] [BorelSpace E] [TopologicalSpace.PseudoMetrizableSpace E] {F : Event → E}, (∀ e ∈ A, ContinuousAt F e) → AEMeasurable F (volume.restrict A) := fun h => (ContinuousOn.aemeasurable (fun e he => (h e he).continuousWithinAt) mA)
  have D1 := fun {F : Event → ℝ} (h : ∀ e ∈ A, ContDiffAt ℝ ∞ F e) c => cm (F := D c F) fun e he => D_ca hS oJ hG (h e he) c
  have V1 := fun {F : Event → ℝ} (h : ∀ e ∈ A, ContDiffAt ℝ ∞ F e) => cm (F := F) fun e he => (h e he).continuousAt
  have mn := fun e he => (sm e he).1.1; have mf := fun e he => (sm e he).1.2.1; have mY := fun e he => (sm e he).1.2.2.1; have mP := fun e he => (sm e he).1.2.2.2
  have ma := fun e he => (sm e he).2.1; have md := fun e he => (sm e he).2.2.1; have ms := fun i j e he => (sm e he).2.2.2.1 i j; have mb := fun i e he => (sm e he).2.2.2.2.1 i
  have ml := fun i e he => (sm e he).2.2.2.2.2.1 i; have mu := fun e he => (sm e he).2.2.2.2.2.2.1; have mp := fun e he => (sm e he).2.2.2.2.2.2.2.1; have mx := fun j i e he => (sm e he).2.2.2.2.2.2.2.2 j i
  have sp : AEMeasurable (spread G.l) (volume.restrict A) := Finset.aemeasurable_fun_sum _ fun i _ => D1 (ml i) i.succ
  have s1 : AEMeasurable G.s (volume.restrict A) := aemeasurable_pi_lambda _ fun i => aemeasurable_pi_lambda _ fun j => V1 (ms i j)
  have P1 : AEMeasurable (fun e => S.P (place e)) (volume.restrict A) := cm fun e he => (mP e he).continuousAt
  have p1 : AEMeasurable G.p (volume.restrict A) := cm fun e he => (mp e he).continuousAt
  have kj : AEMeasurable (fun e => (kjet S G e, r)) (volume.restrict A) := by
    refine AEMeasurable.prodMk (.prodMk ((V1 mn).prodMk ((V1 ma).prodMk ((V1 mf).prodMk (V1 md)))) (.prodMk ((D1 md 0).prodMk sp) (.prodMk (.prodMk ?_ (.prodMk ?_ ?_)) (.prodMk (.prodMk s1 (.prodMk ?_ ?_)) ?_)))) aemeasurable_const
    · exact aemeasurable_pi_lambda _ fun i => V1 (mb i)
    · exact aemeasurable_pi_lambda _ fun i => D1 mf i.succ
    · exact aemeasurable_pi_lambda _ fun i => D1 md i.succ
    · exact aemeasurable_pi_lambda _ fun i => aemeasurable_pi_lambda _ fun j => D1 (ms i j) 0
    · exact aemeasurable_pi_lambda _ fun i => aemeasurable_pi_lambda _ fun j => D1 (mb j) i.succ
    · exact aemeasurable_pi_lambda _ fun m => aemeasurable_pi_lambda _ fun i => aemeasurable_pi_lambda _ fun j => D1 (ms i j) m.succ
  have a1 := kin_meas.comp_aemeasurable kj
  have cj : AEMeasurable (fun e => ((((S.n (place e), G.a e, S.f (place e), G.d e), ((fun i : Fin 3 => D i.succ (fun z => S.n (place z)) e), (fun i : Fin 3 => D i.succ G.a e), (fun i : Fin 3 => D i.succ (fun z => S.f (place z)) e), fun i : Fin 3 => D i.succ G.d e), G.s e, fun m i j => D (Fin.succ m) (fun z => G.s z i j) e)) : PJ)) (volume.restrict A) := by
    refine .prodMk ((V1 mn).prodMk ((V1 ma).prodMk ((V1 mf).prodMk (V1 md)))) (.prodMk (.prodMk ?_ (.prodMk ?_ (.prodMk ?_ ?_))) (s1.prodMk ?_))
    · exact aemeasurable_pi_lambda _ fun i => D1 mn i.succ
    · exact aemeasurable_pi_lambda _ fun i => D1 ma i.succ
    · exact aemeasurable_pi_lambda _ fun i => D1 mf i.succ
    · exact aemeasurable_pi_lambda _ fun i => D1 md i.succ
    · exact aemeasurable_pi_lambda _ fun m => aemeasurable_pi_lambda _ fun i => aemeasurable_pi_lambda _ fun j => D1 (ms i j) m.succ
  have a2 := (curved_meas r).comp_aemeasurable cj
  have a3 := (bowed_meas (w.par S.mu) r).comp_aemeasurable (.prodMk ((V1 mn).prodMk ((V1 ma).prodMk ((V1 mf).prodMk (V1 md)))) (s1.prodMk (P1.prodMk p1)))
  have a4 : AEMeasurable (fun e => flow S G r e) (volume.restrict A) := by
    unfold flow
    exact Finset.aemeasurable_fun_sum _ fun i _ => ((cm fun e he => ((at3 i).continuous.continuousAt.comp (mP e he).continuousAt)).add ((cm fun e he => ((at3 i).continuous.continuousAt.comp (mp e he).continuousAt)).const_mul r)).mul ((D1 mY i.succ).add ((D1 mu i.succ).const_mul r))
  have a5 : ∀ j, AEMeasurable (fun e => clod K S G j r e) (volume.restrict A) := fun j => by
    -- the moved place
    have xc : ∀ e ∈ A, ContinuousAt (G.x j) e := fun e he => ((hG.x j).1 e (hD he.1) he.2).continuousAt
    have zc : ∀ e ∈ A, ContinuousAt (fun e => e + r • emb (G.x j e)) e := fun e he => continuousAt_id.add ((emb.continuous.continuousAt.comp (xc e he)).const_smul r)
    have mv : ∀ {F : Event → ℝ}, (∀ e, e 0 ∈ J → Lat F e) → AEMeasurable (fun e => F (e + r • emb (G.x j e))) (volume.restrict A) := fun h => cm fun e he =>
      ContinuousAt.comp (f := fun e => e + r • emb (G.x j e)) (h _ (by rw [time_moved]; exact hD he.1)).cont (zc e he)
    have n1 := mv (F := fun e => S.n (place e)) fun e _ => hS.n.lat isOpen_univ trivial
    have f1 := mv (F := fun e => S.f (place e)) fun e _ => hS.f.lat isOpen_univ trivial
    have Y1 := mv (F := fun e => S.Y (place e)) fun e _ => hS.Y.lat isOpen_univ trivial
    have a1 := mv (F := G.a) fun e he => hG.a.lat oJ he
    have d1 := mv (F := G.d) fun e he => hG.d.lat oJ he
    have u1 := mv (F := G.u) fun e he => hG.u.lat oJ he
    have b1 := fun i => mv (F := fun e => G.b e i) fun e he => (hG.b.i oJ i).lat oJ he
    have s1 := fun i m => mv (F := fun e => G.s e i m) fun e he => (hG.s.ij oJ i m).lat oJ he
    have v1 : ∀ i, AEMeasurable (fun e => D 0 (fun z => r * (G.x j z) i) e) (volume.restrict A) := fun i => D1 (fun e he => contDiffAt_const.mul (mx j i e he)) 0
    have M1 : AEMeasurable (fun e => (K j).M (place e)) (volume.restrict A) := cm fun e he => ((hS.M j).1 e trivial he.2).continuousAt
    have m1 : AEMeasurable (fun e => (K j).m (place e)) (volume.restrict A) := cm fun e he => ((hS.m j).1 e trivial he.2).continuousAt
    have x1 : AEMeasurable (fun e => size S G r (e + r • emb (G.x j e))) (volume.restrict A) := f1.add (d1.const_mul r)
    have t1 : AEMeasurable (fun e => tick S G r (e + r • emb (G.x j e))) (volume.restrict A) := (n1.add (a1.const_mul r)).div x1
    have W1 : ∀ i, AEMeasurable (fun e => D 0 (fun z => r * (G.x j z) i) e + r * G.b (e + r • emb (G.x j e)) i) (volume.restrict A) := fun i => (v1 i).add ((b1 i).const_mul r)
    have h1 : ∀ a b : Fin 3, AEMeasurable (fun e => shape S G r (e + r • emb (G.x j e)) a b) (volume.restrict A) := fun a b => (x1.pow_const 4).mul (((s1 a b).const_mul r).const_add _)
    unfold clod lump; simp only [spot_eq, PiLp.smul_apply, smul_eq_mul]
    exact (M1.mul (((t1.pow_const 2).sub (Finset.aemeasurable_fun_sum _ fun a _ => Finset.aemeasurable_fun_sum _ fun b _ => ((h1 a b).mul (W1 a)).mul (W1 b))).sqrt)).add (m1.mul (((Y1.add (u1.const_mul r)).const_mul _).add_const 0))
  exact (((((a1.const_mul (r ^ 2)).add a2).div_const _).add a4).sub a3).sub (Finset.aemeasurable_fun_sum _ fun j _ => a5 j)
end
end LCC14
