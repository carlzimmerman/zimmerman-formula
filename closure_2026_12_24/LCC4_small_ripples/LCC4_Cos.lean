import LCC4_Weak
/-! Waves: slopes of (something of time) cos(q x) and sin(q x), and what the equations of small ripples say of a wave. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

section
variable {T : Set ℝ} {q : Space}

lemma qq (q : Space) : ∑ i : Fin 3, q i * q i = ‖q‖ ^ 2 := by rw [EuclideanSpace.norm_sq_eq]; exact Finset.sum_congr rfl fun i _ => by rw [Real.norm_eq_abs, sq_abs, sq]

/-- the phase as a linear map -/
noncomputable def phL (q : Space) : Event →L[ℝ] ℝ := ∑ i : Fin 3, q i • ContinuousLinearMap.proj i.succ
lemma phL_eq (q : Space) (e : Event) : phL q e = phase q e := by simp [phL, phase]
lemma ph_cd (q : Space) : ContDiff ℝ ∞ (phase q) := by
  have : phase q = phL q := by funext e; exact (phL_eq q e).symm
  rw [this]; exact (phL q).contDiff
/-- slopes of the phase -/
def qs (q : Space) (c : Fin 4) : ℝ := Fin.cases 0 (fun i => q i) c
lemma qs0 : qs q 0 = 0 := rfl
lemma qsi (i : Fin 3) : qs q i.succ = q i := rfl
lemma ph_D (c : Fin 4) (e : Event) : HasFDerivAt (phase q) (phL q) e ∧ phL q (Pi.single c 1) = qs q c := by
  constructor
  · have : phase q = phL q := by funext e; exact (phL_eq q e).symm
    rw [this]; exact (phL q).hasFDerivAt
  · rw [phL_eq]; unfold phase
    refine Fin.cases ?_ (fun i => ?_) c
    · simp [qs0, Fin.succ_ne_zero]
    · rw [qsi, Finset.sum_eq_single i (fun l _ hl => by simp [hl]) (by simp)]; simp
lemma cosD (c : Fin 4) (e : Event) : HasD c (fun z => Real.cos (phase q z)) (-(qs q c * Real.sin (phase q e))) e := by
  obtain ⟨h, h'⟩ := ph_D (q := q) c e
  refine ⟨h.cos.differentiableAt, ?_⟩
  unfold D; rw [h.cos.fderiv]; simp [h']; ring
lemma sinD (c : Fin 4) (e : Event) : HasD c (fun z => Real.sin (phase q z)) (qs q c * Real.cos (phase q e)) e := by
  obtain ⟨h, h'⟩ := ph_D (q := q) c e
  refine ⟨h.sin.differentiableAt, ?_⟩
  unfold D; rw [h.sin.fderiv]; simp [h']; ring

/-- F is φ(t) cos(q x), or φ(t) sin(q x), at the times T -/
def Co (T : Set ℝ) (q : Space) (φ : ℝ → ℝ) (F : Event → ℝ) : Prop := ∀ e, e 0 ∈ T → F e = φ (e 0) * Real.cos (phase q e)
def Si (T : Set ℝ) (q : Space) (φ : ℝ → ℝ) (F : Event → ℝ) : Prop := ∀ e, e 0 ∈ T → F e = φ (e 0) * Real.sin (phase q e)
/-- φ has the slope φ' at the times T -/
def Sl (T : Set ℝ) (φ φ' : ℝ → ℝ) : Prop := ∀ t ∈ T, HasDerivAt φ (φ' t) t

variable {φ φ' : ℝ → ℝ} {F : Event → ℝ}
lemma near (hT : IsOpen T) {F F' : Event → ℝ} (h : ∀ e, e 0 ∈ T → F e = F' e) {e : Event} (he : e 0 ∈ T) (c : Fin 4) : D c F e = D c F' e :=
  D_near (by filter_upwards [(slab hT).mem_nhds he] with z hz using h z hz) c
lemma Co.t (hT : IsOpen T) (h : Co T q φ F) (s : Sl T φ φ') : Co T q φ' (D 0 F) := fun e he => by
  rw [near hT h he, ((cosD (q := q) 0 e).tm (s _ he)).v, qs0]; simp
lemma Si.t (hT : IsOpen T) (h : Si T q φ F) (s : Sl T φ φ') : Si T q φ' (D 0 F) := fun e he => by
  rw [near hT h he, ((sinD (q := q) 0 e).tm (s _ he)).v, qs0]; simp
lemma Co.x (hT : IsOpen T) (h : Co T q φ F) (s : Sl T φ φ') (i : Fin 3) : Si T q (fun t => -(q i * φ t)) (D i.succ F) := fun e he => by
  rw [near hT h he, ((cosD (q := q) i.succ e).tm (s _ he)).v, qsi]; simp only [Fin.succ_ne_zero, ite_false]; ring
lemma Si.x (hT : IsOpen T) (h : Si T q φ F) (s : Sl T φ φ') (i : Fin 3) : Co T q (fun t => q i * φ t) (D i.succ F) := fun e he => by
  rw [near hT h he, ((sinD (q := q) i.succ e).tm (s _ he)).v, qsi]; simp only [Fin.succ_ne_zero, ite_false]; ring
lemma Sl.mul (s : Sl T φ φ') (r : ℝ) : Sl T (fun t => r * φ t) (fun t => r * φ' t) := fun t ht => (s t ht).const_mul r
lemma Sl.neg (s : Sl T φ φ') : Sl T (fun t => -φ t) (fun t => -φ' t) := fun t ht => (s t ht).fun_neg
lemma Co.xx (hT : IsOpen T) (h : Co T q φ F) (s : Sl T φ φ') (i j : Fin 3) : Co T q (fun t => -(q i * q j * φ t)) (D i.succ (D j.succ F)) := fun e he => by
  rw [(h.x hT s j).x hT (s.mul (q j)).neg i e he]; ring
lemma Co.lap (hT : IsOpen T) (h : Co T q φ F) (s : Sl T φ φ') : Co T q (fun t => -(‖q‖ ^ 2 * φ t)) (LCC4.lap F) := fun e he => by
  unfold LCC4.lap
  simp only [(h.xx hT s _ _) e he]
  rw [← qq q, Finset.sum_mul, ← Finset.sum_neg_distrib, Finset.sum_mul]

/-- a place where the phase is θ -/
noncomputable def pt (q : Space) (θ t : ℝ) : Event := Fin.cons t fun i => θ * q i / ‖q‖ ^ 2
lemma pt0 (θ t : ℝ) : pt q θ t 0 = t := rfl
lemma pt_ph (hq : q ≠ 0) (θ t : ℝ) : phase q (pt q θ t) = θ := by
  have n : ‖q‖ ^ 2 ≠ 0 := pow_ne_zero 2 (norm_ne_zero_iff.2 hq)
  have : ∀ i : Fin 3, q i * pt q θ t i.succ = q i * q i * (θ / ‖q‖ ^ 2) := fun i => by simp only [pt, Fin.cons_succ]; ring
  unfold phase; simp only [this]; rw [← Finset.sum_mul, qq]; field_simp
lemma pt_cd (θ : ℝ) : ContDiff ℝ ∞ (pt q θ) := contDiff_pi.2 fun c => by
  refine Fin.cases ?_ (fun i => ?_) c
  · exact contDiff_id
  · exact contDiff_const
/-- the height of a wave is as smooth as the wave -/
lemma Co.sm (hT : IsOpen T) (hq : q ≠ 0) (h : Co T q φ F) (hF : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ F e) : ∀ t ∈ T, ContDiffAt ℝ ∞ φ t := fun t ht => by
  have c : ContDiffAt ℝ ∞ (fun t => F (pt q 0 t)) t := (hF (pt q 0 t) ht).comp t (pt_cd 0).contDiffAt
  refine c.congr_of_eventuallyEq ?_
  filter_upwards [hT.mem_nhds ht] with s hs
  rw [h _ (show pt q 0 s 0 ∈ T from hs), pt_ph hq, Real.cos_zero, mul_one, pt0]
end
end LCC4
