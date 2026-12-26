import LCC12_Even
import LCC4_Nudge
import LCC4_Weak
/-! One slice of space-time as a space: slopes along it, and a helper that is bounded there. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC12
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6

/-- the place x of the slice t -/
noncomputable def pin (t : ℝ) (x : Space) : Event := Pi.single 0 t + emb x
lemma pin_time (t : ℝ) (x : Space) : pin t x 0 = t := by simp [pin, emb_zero]
lemma pin_place (e : Event) : pin (e 0) (place e) = e := by
  funext c; refine Fin.cases ?_ (fun i => ?_) c
  · simp [pin, emb_zero]
  · simp [pin, emb_succ, place]
lemma emb_side (i : Fin 3) : emb (EuclideanSpace.single i 1) = Pi.single i.succ 1 := by
  funext c; refine Fin.cases ?_ (fun j => ?_) c
  · simp [emb_zero]
  · rw [emb_succ]; simp [Pi.single_apply]
lemma pin_fd (t : ℝ) (x : Space) : HasFDerivAt (pin t) emb x := by
  have := (emb.hasFDerivAt (x := x)).const_add (Pi.single 0 t); exact this
lemma pin_cd (t : ℝ) {n : WithTop ℕ∞} : ContDiff ℝ n (pin t) := contDiff_const.add emb.contDiff

lemma slice_fd {F : Event → ℝ} {t : ℝ} {x : Space} (h : DifferentiableAt ℝ F (pin t x)) (i : Fin 3) : fderiv ℝ (fun z => F (pin t z)) x (EuclideanSpace.single i 1) = D i.succ F (pin t x) := by
  have := (h.hasFDerivAt.comp x (pin_fd t x)).fderiv
  rw [show (fun z => F (pin t z)) = F ∘ pin t from rfl, this, ContinuousLinearMap.comp_apply, emb_side]; rfl
lemma slice_cd {n : WithTop ℕ∞} {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {F : Event → E} {t : ℝ} (h : ∀ e : Event, e 0 = t → ContDiffAt ℝ n F e) : ContDiff ℝ n fun x => F (pin t x) :=
  contDiff_iff_contDiffAt.2 fun x => (h _ (pin_time t x)).comp x (pin_cd t).contDiffAt

lemma slice_vent {L : Event → Space} {t : ℝ} (h : ∀ e : Event, e 0 = t → ContDiffAt ℝ 1 L e) (x : Space) : vent (fun z => L (pin t z)) x = div L (pin t x) := by
  unfold vent div
  exact Finset.sum_congr rfl fun i _ => slice_fd (F := fun z => L z i) (((contDiffAt_piLp 2).1 (h _ (pin_time t x)) i).differentiableAt (by simp)) i

/-- a helper that is bounded on a slice and spreads there by the same number everywhere spreads there by nothing -/
theorem slice_even {L : Event → Space} {t B c : ℝ} (h : ∀ e : Event, e 0 = t → ContDiffAt ℝ 1 L e) (hB : ∀ e : Event, e 0 = t → ‖L e‖ ≤ B) (hc : ∀ e : Event, e 0 = t → div L e = c) : c = 0 := by
  have l1 : ∀ i : Fin 3, ContDiff ℝ 1 fun x => L (pin t x) i := fun i => slice_cd (F := fun z => L z i) fun e he => (contDiffAt_piLp 2).1 (h e he) i
  have a := no_even (l := fun x => L (pin t x)) l1 (B := B) (fun x => hB _ (pin_time t x)) (c := c) fun x => by rw [slice_vent h, hc _ (pin_time t x)]
  have hn : ∀ e : Event, e 0 = t → ContDiffAt ℝ 1 (fun z => -L z) e := fun e he => (h e he).neg
  have b := no_even (l := fun x => -L (pin t x)) (fun i => (l1 i).neg) (B := B) (fun x => by rw [norm_neg]; exact hB _ (pin_time t x)) (c := -c) fun x => by
    rw [slice_vent (L := fun z => -L z) hn, ← hc _ (pin_time t x)]
    have : ∀ i : Fin 3, D i.succ (fun z => (-L z) i) (pin t x) = -D i.succ (fun z => L z i) (pin t x) := fun i => by
      unfold D; rw [show (fun z => (-L z) i) = fun z => -(L z i) from rfl, fderiv_fun_neg]; rfl
    unfold div; simp only [this, Finset.sum_neg_distrib, le_refl]
  linarith

/-- no slope along the slice: the same number everywhere on it -/
lemma slice_const {F : Event → ℝ} {t : ℝ} (h : ∀ e : Event, e 0 = t → ContDiffAt ℝ 1 F e) (z : ∀ e : Event, e 0 = t → ∀ i : Fin 3, D i.succ F e = 0) {e e' : Event} (he : e 0 = t) (he' : e' 0 = t) : F e = F e' := by
  have f0 : ∀ x, fderiv ℝ (fun x => F (pin t x)) x = 0 := by
    intro x
    have g : gradient (fun x => F (pin t x)) x = 0 := by
      ext i; rw [← grad_coord, slice_fd ((h _ (pin_time t x)).differentiableAt (by simp)), z _ (pin_time t x)]; rfl
    exact (InnerProductSpace.toDual ℝ Space).symm.map_eq_zero_iff.1 g
  have := is_const_of_fderiv_eq_zero ((slice_cd h).differentiable (by simp)) f0 (place e) (place e')
  have e1 : pin t (place e) = e := by rw [← he]; exact pin_place e
  have e2 : pin t (place e') = e' := by rw [← he']; exact pin_place e'
  simpa only [e1, e2] using this
end LCC12
