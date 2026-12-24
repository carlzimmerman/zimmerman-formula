import LCC6_Names
/-! Functions of one wave number q. -/
open Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

section
variable {T : Opens ℝ} (q : Space)
noncomputable def qq : ℝ := ∑ i : Fin 3, q i ^ 2
lemma qq_pos {q : Space} (h : q ≠ 0) : 0 < qq q := by
  have : ∃ i, q i ≠ 0 := by
    by_contra n; push_neg at n; exact h (by ext i; simpa using n i)
  obtain ⟨i, hi⟩ := this
  exact Finset.sum_pos' (fun i _ => sq_nonneg _) ⟨i, Finset.mem_univ _, by positivity⟩

/-- c(t) cos(q x) + s(t) sin(q x), on the slab -/
def Bs (F : S T) : Prop := ∃ c s : ℝ → ℝ, ∀ (e : Event) (he : e 0 ∈ T), ev e he F = c (e 0) * Real.cos (phase q e) + s (e 0) * Real.sin (phase q e)
/-- the same by its slopes -/
def Bt (F : S T) : Prop := ∀ i j : Fin 3, d i.succ (d j.succ F) = -((q i * q j) • F)

variable {q}
lemma bs_mk {f : Event → ℝ} (hf : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ ∞ f e) (h : Beat q T f) : Bs q (mk f hf) := by
  obtain ⟨c, s, h⟩ := h; exact ⟨c, s, h⟩
lemma Bs.beat {F : S T} (h : Bs q F) {f : Event → ℝ} (hf : ∀ e (he : e 0 ∈ T), ev e he F = f e) : Beat q T f := by
  obtain ⟨c, s, h⟩ := h; exact ⟨c, s, fun e he => (hf e he).symm.trans (h e he)⟩

lemma phase_line (i : Fin 3) (e : Event) (t : ℝ) : phase q (e + t • Pi.single i.succ 1) = phase q e + q i * t := by
  fin_cases i <;> simp [phase, Fin.sum_univ_three, Pi.single_apply] <;> ring

/-- the slope of such a function, whatever c and s are -/
lemma slope_line {f : Event → ℝ} {c s : ℝ → ℝ} {e : Event} (he : e 0 ∈ T) (df : DifferentiableAt ℝ f e) (h : ∀ e : Event, e 0 ∈ T → f e = c (e 0) * Real.cos (phase q e) + s (e 0) * Real.sin (phase q e)) (i : Fin 3) :
    D i.succ f e = q i * s (e 0) * Real.cos (phase q e) + -(q i * c (e 0)) * Real.sin (phase q e) := by
  have l : HasDerivAt (fun t : ℝ => e + t • (Pi.single i.succ 1 : Event)) (Pi.single i.succ 1) 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (Pi.single i.succ 1 : Event)).const_add e
  have h1 : HasDerivAt (fun t : ℝ => f (e + t • (Pi.single i.succ 1 : Event))) (D i.succ f e) 0 := by
    have df' : HasFDerivAt f (fderiv ℝ f e) (e + (0 : ℝ) • (Pi.single i.succ 1 : Event)) := by simpa using df.hasFDerivAt
    exact df'.comp_hasDerivAt (0 : ℝ) l
  have z : ∀ t : ℝ, (e + t • (Pi.single i.succ 1 : Event)) 0 = e 0 := fun t => by simp [Fin.succ_ne_zero]
  have e1 : (fun t : ℝ => f (e + t • (Pi.single i.succ 1 : Event))) = fun t => c (e 0) * Real.cos (phase q e + q i * t) + s (e 0) * Real.sin (phase q e + q i * t) := by
    funext t; rw [h _ (by rw [z]; exact he), z, phase_line]
  have p : HasDerivAt (fun t : ℝ => phase q e + q i * t) (q i) 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).const_mul (q i)).const_add (phase q e)
  have h2 : HasDerivAt (fun t : ℝ => c (e 0) * Real.cos (phase q e + q i * t) + s (e 0) * Real.sin (phase q e + q i * t)) _ 0 := (p.cos.const_mul (c (e 0))).add (p.sin.const_mul (s (e 0)))
  rw [e1] at h1
  rw [h1.unique h2]; simp only [mul_zero, add_zero]; ring

lemma Bs.d_at {F : S T} {c s : ℝ → ℝ} (h : ∀ (e : Event) (he : e 0 ∈ T), ev e he F = c (e 0) * Real.cos (phase q e) + s (e 0) * Real.sin (phase q e)) (i : Fin 3) :
    ∀ (e : Event) (he : e 0 ∈ T), ev e he (d i.succ F) = (fun t => q i * s t) (e 0) * Real.cos (phase q e) + (fun t => -(q i * c t)) (e 0) * Real.sin (phase q e) := fun e he => by
  rw [ev_d]; exact slope_line he ((F.2 e he).differentiableAt (by simp)) (fun z hz => by rw [← ev_fill F hz, h z hz]) i
lemma Bs.d {F : S T} (h : Bs q F) (i : Fin 3) : Bs q (d i.succ F) := by obtain ⟨c, s, h⟩ := h; exact ⟨fun t => q i * s t, fun t => -(q i * c t), Bs.d_at h i⟩
lemma Bs.bt {F : S T} (h : Bs q F) : Bt q F := by
  obtain ⟨c, s, h⟩ := h
  intro i j
  refine S.ext' fun e he => ?_
  rw [Bs.d_at (q := q) (c := fun t => q j * s t) (s := fun t => -(q j * c t)) (Bs.d_at h j) i e he, map_neg, map_smul, h e he, smul_eq_mul]; ring
lemma Bs.add {F G : S T} (h : Bs q F) (h' : Bs q G) : Bs q (F + G) := by
  obtain ⟨c, s, h⟩ := h; obtain ⟨c', s', h'⟩ := h'
  exact ⟨fun t => c t + c' t, fun t => s t + s' t, fun e he => by rw [map_add, h, h']; ring⟩
lemma Bs.smul {F : S T} (h : Bs q F) (p : ℝ) : Bs q (p • F) := by
  obtain ⟨c, s, h⟩ := h; exact ⟨fun t => p * c t, fun t => p * s t, fun e he => by rw [map_smul, h, smul_eq_mul]; ring⟩
lemma Bs.sub {F G : S T} (h : Bs q F) (h' : Bs q G) : Bs q (F - G) := by
  obtain ⟨c, s, h⟩ := h; obtain ⟨c', s', h'⟩ := h'
  exact ⟨fun t => c t - c' t, fun t => s t - s' t, fun e he => by rw [map_sub, h, h']; ring⟩
lemma Bs.zero : Bs q (0 : S T) := ⟨fun _ => 0, fun _ => 0, fun e he => by simp⟩
lemma Bs.dv {X : Fin 3 → S T} (h : ∀ i, Bs q (X i)) : Bs q (dv X) := by
  unfold LCC6.dv; rw [Fin.sum_univ_three]; exact (((h 0).d 0).add ((h 1).d 1)).add ((h 2).d 2)

lemma Bt.add {F G : S T} (h : Bt q F) (h' : Bt q G) : Bt q (F + G) := fun i j => by rw [map_add, map_add, h, h', smul_add, neg_add]
lemma Bt.smul {F : S T} (h : Bt q F) (p : ℝ) : Bt q (p • F) := fun i j => by rw [map_smul, map_smul, h, smul_neg, smul_comm]
lemma Bt.neg {F : S T} (h : Bt q F) : Bt q (-F) := fun i j => by rw [map_neg, map_neg, h, smul_neg]
lemma Bt.sub {F G : S T} (h : Bt q F) (h' : Bt q G) : Bt q (F - G) := by rw [sub_eq_add_neg]; exact h.add h'.neg
lemma Bt.d {F : S T} (h : Bt q F) (c : Fin 4) : Bt q (LCC6.d c F) := fun i j => by rw [d_comm j.succ c, d_comm i.succ c, h, map_neg, map_smul]
lemma Bt.time {F U : S T} (h : Bt q F) (hU : ∀ i : Fin 3, LCC6.d i.succ U = 0) : Bt q (U * F) := fun i j => by rw [d_time _ (hU j), d_time _ (hU i), h]; exact S.ext' fun e he => by simp only [map_mul, map_neg, map_smul, smul_eq_mul]; ring
lemma Bt.dv {X : Fin 3 → S T} (h : ∀ i, Bt q (X i)) : Bt q (dv X) := by
  unfold LCC6.dv; rw [Fin.sum_univ_three]; exact (((h 0).d _).add ((h 1).d _)).add ((h 2).d _)
lemma Bt.lp {F : S T} (h : Bt q F) : lp' F = -(qq q • F) := by
  rw [← lp_eq]; unfold LCC6.lp qq
  simp only [h _ _, Finset.sum_smul, Finset.sum_neg_distrib, pow_two]
lemma Bt.zero_of {F : S T} (h : Bt q F) (hq : q ≠ 0) (h0 : ∀ i : Fin 3, LCC6.d i.succ F = 0) : F = 0 := by
  have := h.lp
  rw [← lp_eq] at this; unfold LCC6.lp at this
  simp only [h0, map_zero, Finset.sum_const_zero] at this
  exact (smul_eq_zero.1 (neg_eq_zero.1 this.symm)).resolve_left (qq_pos hq).ne'
end
end LCC6
