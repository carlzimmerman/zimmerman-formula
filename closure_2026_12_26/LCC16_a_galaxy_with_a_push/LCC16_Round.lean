import LCC16_Rule
import LCC14_Packet
/-! Functions of the distance squared from one place: slopes, second slopes, spread, and how smooth. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC16
open LCC1 LCC2 LCC3 LCC14
open LCC4 (HasD D_near emb D_comm)
open LCC9 (dir grad lap spread)
open LCC10 (hmul)
set_option linter.unusedSectionVars false
variable {F F1 F2 : ℝ → ℝ} {e : Event} {x v : Space} {Z : Set Space}

/-- the distance squared -/
noncomputable def far2 (e : Event) : ℝ := ‖place e‖ ^ 2
lemma far2_cd : ContDiff ℝ ∞ far2 := (contDiff_norm_sq ℝ).comp place_cd
lemma nsq (x : Space) : ‖x‖ ^ 2 = ∑ i, x i * x i := by rw [EuclideanSpace.norm_sq_eq]; exact Finset.sum_congr rfl fun i _ => by rw [Real.norm_eq_abs, sq_abs, sq]
lemma far2_D (i : Fin 3) (e : Event) : HasD i.succ far2 (2 * place e i) e := by
  have q : far2 = fun e => ∑ l : Fin 3, e l.succ * e l.succ := funext fun e => by unfold far2; rw [nsq]; rfl
  have := HasD.sum Finset.univ fun l : Fin 3 => hmul (co i.succ l.succ e) (co i.succ l.succ e)
  rw [q]; refine ⟨this.d, this.v.trans ?_⟩
  simp only [Fin.succ_inj]; simp [Finset.sum_add_distrib]; change e i.succ + e i.succ = 2 * e i.succ; ring
lemma far2_D0 (e : Event) : HasD 0 far2 0 e := by
  have q : far2 = fun e => ∑ l : Fin 3, e l.succ * e l.succ := funext fun e => by unfold far2; rw [nsq]; rfl
  have := HasD.sum Finset.univ fun l : Fin 3 => hmul (co 0 l.succ e) (co 0 l.succ e)
  rw [q]; refine ⟨this.d, this.v.trans ?_⟩; simp
lemma HasD.fn {c : Fin 4} {q : Event → ℝ} {v F' : ℝ} (hq : HasD c q v e) (h : HasDerivAt F F' (q e)) : HasD c (fun z => F (q z)) (F' * v) e := by
  have k := h.comp_hasFDerivAt e hq.d.hasFDerivAt
  refine ⟨k.differentiableAt, ?_⟩
  unfold LCC2.D; rw [show (fun z => F (q z)) = F ∘ q from rfl, k.fderiv]
  change F' • (fderiv ℝ q e (Pi.single c 1)) = _; rw [smul_eq_mul]; congr 1; exact hq.v
lemma rnd_D (h : HasDerivAt F (F1 (far2 e)) (far2 e)) (i : Fin 3) : HasD i.succ (fun z => F (far2 z)) (2 * F1 (far2 e) * place e i) e := by
  have := HasD.fn (far2_D i e) h; rwa [show F1 (far2 e) * (2 * place e i) = 2 * F1 (far2 e) * place e i by ring] at this
lemma rnd_cd (h : ContDiffAt ℝ ∞ F (far2 e)) : ContDiffAt ℝ ∞ (fun z => F (far2 z)) e := h.comp e far2_cd.contDiffAt
lemma rnd_lat (h : Lat F (far2 e)) : Lat (fun z => F (far2 z)) e := h.pre (.of (far2_cd.contDiffAt.of_le (by simp)))
lemma rnd_kink (h : ∀ u, 0 ≤ u → Lat F u) (h' : ∀ e, place e ∉ Z → ContDiffAt ℝ ∞ F (far2 e)) : Kink Z univ fun e => F (far2 e) :=
  .of isOpen_univ (fun e _ hz => rnd_cd (h' e hz)) fun e _ => rnd_lat (h _ (sq_nonneg _))
lemma rnd_soft (h : ∀ u, 0 ≤ u → HasDerivAt F (F1 u) u) (l : ∀ u, 0 ≤ u → Lat F1 u) (h' : ∀ e, place e ∉ Z → ContDiffAt ℝ ∞ F (far2 e)) : Soft Z univ fun e => F (far2 e) := by
  have d : ∀ e, HasFDerivAt (fun e => F (far2 e)) (F1 (far2 e) • fderiv ℝ far2 e) e := fun e => (h _ (sq_nonneg _)).comp_hasFDerivAt e (far2_cd.differentiable (by simp) e).hasFDerivAt
  refine .of isOpen_univ (fun e _ hz => rnd_cd (h' e hz)) (fun e _ => (d e).differentiableAt) fun e _ => ?_
  have a : Lat (fun e => F1 (far2 e)) e := rnd_lat (l _ (sq_nonneg _))
  have b : Lat (fderiv ℝ far2) e := .of ((far2_cd.fderiv_right (m := 1) (by simp)).contDiffAt)
  refine ((a.pair b).post (φ := fun p : ℝ × (Event →L[ℝ] ℝ) => p.1 • p.2) (by fun_prop)).congr (.of_forall fun e => (d e).fderiv)

/-! ### at a place -/
lemma rnd_grad (h : HasDerivAt F (F1 (‖x‖ ^ 2)) (‖x‖ ^ 2)) : HasGradientAt (fun x : Space => F (‖x‖ ^ 2)) ((2 * F1 (‖x‖ ^ 2)) • x) x := by
  have a := (hasStrictFDerivAt_norm_sq x).hasFDerivAt
  have b := h.comp_hasFDerivAt x a
  rw [hasGradientAt_iff_hasFDerivAt]; refine b.congr_fderiv ?_
  ext v; simp [InnerProductSpace.toDual_apply_apply, real_inner_smul_left]; ring
lemma rnd_twice (h : ∀ᶠ u in 𝓝 (‖x‖ ^ 2), HasDerivAt F (F1 u) u) (h2 : HasDerivAt F1 (F2 (‖x‖ ^ 2)) (‖x‖ ^ 2)) (v : Space) : twice (fun x => F (‖x‖ ^ 2)) x v = 2 * F1 (‖x‖ ^ 2) * ‖v‖ ^ 2 + 4 * F2 (‖x‖ ^ 2) * ⟪x, v⟫ ^ 2 := by
  have cn : Continuous fun x : Space => ‖x‖ ^ 2 := by fun_prop
  have e : (fun z => fderiv ℝ (fun x : Space => F (‖x‖ ^ 2)) z v) =ᶠ[𝓝 x] fun z => 2 * (F1 (‖z‖ ^ 2) * ⟪z, v⟫) := by
    filter_upwards [cn.continuousAt.eventually h] with z hz
    have := (rnd_grad hz).hasFDerivAt; rw [this.fderiv]
    simp [InnerProductSpace.toDual_apply_apply, real_inner_smul_left]; ring
  have a := h2.comp_hasFDerivAt x (hasStrictFDerivAt_norm_sq x).hasFDerivAt
  have b : HasFDerivAt (fun z : Space => ⟪z, v⟫) (innerSL ℝ v) x := by
    have : (fun z : Space => ⟪z, v⟫) = fun z => innerSL ℝ v z := funext fun z => by rw [innerSL_apply_apply, real_inner_comm]
    rw [this]; exact (innerSL ℝ v).hasFDerivAt
  have d := (a.mul b).const_mul 2
  unfold twice; rw [e.fderiv_eq]; erw [d.fderiv]
  simp [real_inner_self_eq_norm_sq]; ring
lemma rnd_lap (h : ∀ᶠ u in 𝓝 (far2 e), HasDerivAt F (F1 u) u) (h2 : HasDerivAt F1 (F2 (far2 e)) (far2 e)) : lap (fun z => F (far2 z)) e = 6 * F1 (far2 e) + 4 * F2 (far2 e) * far2 e := by
  have o : ∀ᶠ z in 𝓝 e, HasDerivAt F (F1 (far2 z)) (far2 z) := far2_cd.continuous.continuousAt.eventually h
  have one : ∀ i : Fin 3, D i.succ (D i.succ fun z => F (far2 z)) e = 2 * F1 (far2 e) + 4 * F2 (far2 e) * (place e i * place e i) := fun i => by
    rw [D_near (F := fun z => 2 * F1 (far2 z) * place z i) (o.mono fun z hz => (rnd_D hz i).v)]
    have := hmul ((rnd_D (F := F1) (F1 := F2) h2 i).cmul 2) (show HasD i.succ (fun z => place z i) 1 e by have := co i.succ i.succ e; rw [ite_eq_left rfl] at this; exact this)
    rw [this.v]; ring
  unfold LCC9.lap; rw [Finset.sum_congr rfl fun i _ => one i, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, ← nsq]; simp [far2]; ring
lemma rnd_div (h : HasDerivAt F (F1 (far2 e)) (far2 e)) : ∑ i : Fin 3, D i.succ (fun z => F (far2 z) * place z i) e = 3 * F (far2 e) + 2 * far2 e * F1 (far2 e) := by
  have one : ∀ i : Fin 3, D i.succ (fun z => F (far2 z) * place z i) e = F (far2 e) + 2 * F1 (far2 e) * (place e i * place e i) := fun i => by
    rw [(hmul (rnd_D h i) (show HasD i.succ (fun z => place z i) 1 e by have := co i.succ i.succ e; rw [ite_eq_left rfl] at this; exact this)).v]; ring
  rw [Finset.sum_congr rfl fun i _ => one i, Finset.sum_add_distrib, ← Finset.mul_sum, ← nsq]; simp [far2]; ring
/-- a countable set of distances has no volume -/
lemma rnd_null {s : Set ℝ} (hs : s.Countable) : volume {x : Space | ‖x‖ ^ 2 ∈ s} = 0 := by
  have : {x : Space | ‖x‖ ^ 2 ∈ s} ⊆ ⋃ c ∈ s, Metric.sphere (0 : Space) √c := fun x hx => mem_iUnion₂.2 ⟨_, hx, by simp [Real.sqrt_sq]⟩
  refine measure_mono_null this ((measure_biUnion_null_iff hs).2 fun c _ => Measure.addHaar_sphere _ _ _)
end LCC16
