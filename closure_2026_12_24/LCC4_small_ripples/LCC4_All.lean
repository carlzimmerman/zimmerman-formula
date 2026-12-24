import LCC4_Sm
/-! A change of the metric is free in all ten parts: each part gives its own equation. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} (h : Set1 w M m st T a nu mu G)

lemma pays_mul {α β0 : Event → ℝ} {β : Fin 3 → Event → ℝ} {f : Event → ℝ} (hf : Bump T f) (q : ℝ) (e : Event) : pays α β0 β (fun z => f z * q) e = q * pays α β0 β f e := by
  have d : ∀ c, D c (fun z => f z * q) e = q * D c f e := fun c => by
    have := ((HasD.of (c := c) hf.1.contDiffAt (e := e)).cmul q).v
    rw [← this]; congr 1; funext z; ring
  simp only [pays, d, Fin.sum_univ_three]; ring

/-- 1 in place i j and 0 elsewhere, made symmetric -/
def pair (i j : Fin 4) : Tab := fun r c => (if r = i ∧ c = j then 1 else 0) + (if r = j ∧ c = i then 1 else 0)
lemma pair_symm (i j : Fin 4) : (pair i j).IsSymm := by
  ext r c; simp only [Matrix.transpose_apply, pair]; rw [add_comm]; congr 1 <;> (congr 1; exact propext and_comm)

lemma p1 : pair 0 0 0 0 = 2 := by norm_num [pair]
lemma p2 (l : Fin 3) : pair 0 0 0 l.succ = 0 := by simp [pair, Fin.succ_ne_zero]
lemma p3 (l n : Fin 3) : pair 0 0 l.succ n.succ = 0 := by simp [pair, Fin.succ_ne_zero]
lemma p4 (i : Fin 3) : pair 0 i.succ 0 0 = 0 := by simp [pair, (Fin.succ_ne_zero i).symm]
lemma p5 (i l : Fin 3) : pair 0 i.succ 0 l.succ = if l = i then 1 else 0 := by simp [pair, Fin.succ_ne_zero]
lemma p6 (i l n : Fin 3) : pair 0 i.succ l.succ n.succ = 0 := by simp [pair, Fin.succ_ne_zero]
lemma p7 (i j : Fin 3) : pair i.succ j.succ 0 0 = 0 := by simp [pair, (Fin.succ_ne_zero _).symm]
lemma p8 (i j l : Fin 3) : pair i.succ j.succ 0 l.succ = 0 := by simp [pair, (Fin.succ_ne_zero _).symm]
lemma p9 (i j l n : Fin 3) : pair i.succ j.succ l.succ n.succ = (if l = i ∧ n = j then 1 else 0) + (if l = j ∧ n = i then 1 else 0) := by simp only [pair, Fin.succ_inj]
lemma dbl (X : Fin 3 → Fin 3 → ℝ) (i j : Fin 3) : ∑ l : Fin 3, ∑ n : Fin 3, ((if l = i ∧ n = j then 1 else 0) + (if l = j ∧ n = i then 1 else 0)) * X l n = X i j + X j i := by
  fin_cases i <;> fin_cases j <;> simp [Fin.sum_univ_three] <;> ring

lemma split3 {A : Event → ℝ} {B : Fin 3 → Event → ℝ} {C : Fin 3 → Fin 3 → Event → ℝ} (iA : Integrable A) (iB : ∀ i, Integrable (B i)) (iC : ∀ i j, Integrable (C i j)) :
    ∫ e, (A e + ∑ i : Fin 3, B i e + ∑ i : Fin 3, ∑ j : Fin 3, C i j e) = (∫ e, A e) + (∑ i : Fin 3, ∫ e, B i e) + ∑ i : Fin 3, ∑ j : Fin 3, ∫ e, C i j e := by
  have b : Integrable fun e => ∑ i : Fin 3, B i e := integrable_finsetSum _ fun i _ => iB i
  have c : ∀ i, Integrable fun e => ∑ j : Fin 3, C i j e := fun i => integrable_finsetSum _ fun j _ => iC i j
  have c' : Integrable fun e => ∑ i : Fin 3, ∑ j : Fin 3, C i j e := integrable_finsetSum _ fun i _ => c i
  have ab : Integrable fun e => A e + ∑ i : Fin 3, B i e := iA.add b
  rw [integral_add ab c', integral_add iA b, integral_finset_sum _ fun i _ => iB i, integral_finset_sum _ fun i _ => c i]
  congr 1
  exact Finset.sum_congr rfl fun i _ => integral_finset_sum _ fun j _ => iC i j

include h
lemma metric_iff (sy : ∀ i j, ∀ e, e 0 ∈ T → due (as w a nu mu G i j) (bs w a G i j) (cs w a G i j) e = due (as w a nu mu G j i) (bs w a G j i) (cs w a G j i) e) :
    (∀ H : Event → Tab, (∀ e, (H e).IsSymm) → (∀ i j, Bump T fun e => H e i j) → ∫ e, mix w M m st a nu mu G { nil k with H := H } e = 0) ↔
    (∀ e, e 0 ∈ T → due (a00 w M m st a nu mu G) (b00 w a G) (c00 w M a G) e = 0) ∧ (∀ i, ∀ e, e 0 ∈ T → due (a0 w M a G i) (b0 w a G i) (c0 w a G i) e = 0) ∧
      ∀ i j, ∀ e, e 0 ∈ T → due (as w a nu mu G i j) (bs w a G i j) (cs w a G i j) e = 0 := by
  have q00 := fun {f : Event → ℝ} (hf : Bump T f) => pays_eq (sm_a00 h) (sm_b00 h) (sm_c00 h) hf
  have q0 := fun (i : Fin 3) {f : Event → ℝ} (hf : Bump T f) => pays_eq (sm_a0 h i) (sm_b0 h i) (sm_c0 h i) hf
  have qs := fun (i j : Fin 3) {f : Event → ℝ} (hf : Bump T f) => pays_eq (sm_as h i j) (sm_bs h i j) (sm_cs h i j) hf
  -- the integral, part by part
  have tot : ∀ H : Event → Tab, (∀ e, (H e).IsSymm) → (∀ i j, Bump T fun e => H e i j) → ∫ e, mix w M m st a nu mu G { nil k with H := H } e =
      (∫ e, pays (a00 w M m st a nu mu G) (b00 w a G) (c00 w M a G) (fun e => H e 0 0) e) + (∑ i : Fin 3, ∫ e, pays (a0 w M a G i) (b0 w a G i) (c0 w a G i) (fun e => H e 0 i.succ) e)
        + ∑ i : Fin 3, ∑ j : Fin 3, ∫ e, pays (as w a nu mu G i j) (bs w a G i j) (cs w a G i j) (fun e => H e i.succ j.succ) e := fun H hs hH => by
    have i0 := (q00 (hH 0 0)).1
    have i1 := fun i : Fin 3 => (q0 i (hH 0 i.succ)).1
    have i2 := fun i j : Fin 3 => (qs i j (hH i.succ j.succ)).1
    have far : ∀ e : Event, e 0 ∉ T → mix w M m st a nu mu G { nil k with H := H } e = pays (a00 w M m st a nu mu G) (b00 w a G) (c00 w M a G) (fun e => H e 0 0) e + ∑ i : Fin 3, pays (a0 w M a G i) (b0 w a G i) (c0 w a G i) (fun e => H e 0 i.succ) e
        + ∑ i : Fin 3, ∑ j : Fin 3, pays (as w a nu mu G i j) (bs w a G i j) (cs w a G i j) (fun e => H e i.succ j.succ) e := fun e he => by
      have n : ∀ i j, e ∉ tsupport fun e => H e i j := fun i j z => he ((hH i j).2.2 e z)
      have o : ∀ᶠ z in 𝓝 e, H z = 0 := by
        have : ∀ i j, ∀ᶠ z in 𝓝 e, H z i j = 0 := fun i j => by
          filter_upwards [(isClosed_tsupport _).isOpen_compl.mem_nhds (n i j)] with z hz using image_eq_zero_of_notMem_tsupport (f := fun e => H e i j) hz
        filter_upwards [eventually_all.2 fun i => eventually_all.2 fun j => this i j] with z hz
        funext i j; exact hz i j
      have z : ∀ i j {α β0 : Event → ℝ} {β : Fin 3 → Event → ℝ}, pays α β0 β (fun e => H e i j) e = 0 := fun i j α β0 β => by
        simp [pays, bump_D (hH i j) (n i j), image_eq_zero_of_notMem_tsupport (f := fun e => H e i j) (n i j)]
      rw [mix_far (o.mono fun z hz => by simp [nil, hz])]
      simp only [z, Finset.sum_const_zero, add_zero]
    have e1 : ∀ e, mix w M m st a nu mu G { nil k with H := H } e = pays (a00 w M m st a nu mu G) (b00 w a G) (c00 w M a G) (fun e => H e 0 0) e + ∑ i : Fin 3, pays (a0 w M a G i) (b0 w a G i) (c0 w a G i) (fun e => H e 0 i.succ) e
        + ∑ i : Fin 3, ∑ j : Fin 3, pays (as w a nu mu G i j) (bs w a G i j) (cs w a G i j) (fun e => H e i.succ j.succ) e := fun e => by
      by_cases he : e 0 ∈ T
      · exact ten h hs he
      · exact far e he
    simp only [e1]
    exact split3 i0 i1 i2
  constructor
  · intro z
    -- a change of two mirrored places alone
    have t : ∀ (i j : Fin 4) (f : Event → ℝ), Bump T f → pair i j 0 0 * (∫ e, pays (a00 w M m st a nu mu G) (b00 w a G) (c00 w M a G) f e) + (∑ l : Fin 3, pair i j 0 l.succ * ∫ e, pays (a0 w M a G l) (b0 w a G l) (c0 w a G l) f e)
        + ∑ l : Fin 3, ∑ n : Fin 3, pair i j l.succ n.succ * ∫ e, pays (as w a nu mu G l n) (bs w a G l n) (cs w a G l n) f e = 0 := fun i j f hf => by
      have s1 : ∀ e, (f e • pair i j).IsSymm := fun e => (pair_symm i j).smul _
      have s2 : ∀ r c, Bump T fun e => (f e • pair i j) r c := fun r c => by
        have : (fun e => (f e • pair i j) r c) = fun e => f e * pair i j r c := by funext e; simp
        rw [this]
        exact ⟨hf.1.mul contDiff_const, hf.2.1.mul_right, fun e he => hf.2.2 e (tsupport_mul_subset_left he)⟩
      have y := z _ s1 s2
      rw [tot _ s1 s2] at y
      simp only [Matrix.smul_apply, smul_eq_mul, pays_mul hf, integral_const_mul] at y
      exact y
    refine ⟨(pays_iff (sm_a00 h) (sm_b00 h) (sm_c00 h) h.op).1 fun f hf => ?_, fun i => (pays_iff (sm_a0 h i) (sm_b0 h i) (sm_c0 h i) h.op).1 fun f hf => ?_, fun i j => (pays_iff (sm_as h i j) (sm_bs h i j) (sm_cs h i j) h.op).1 fun f hf => ?_⟩
    · have y := t 0 0 f hf
      simp only [p1, p2, p3, zero_mul, Finset.sum_const_zero, add_zero] at y
      linarith
    · have y := t 0 i.succ f hf
      simp only [p4, p5, p6, zero_mul, Finset.sum_const_zero, add_zero, zero_add, ite_mul, one_mul, Finset.sum_ite_eq', Finset.mem_univ, ite_true] at y
      exact y
    · have y := t i.succ j.succ f hf
      have e : ∀ i j : Fin 3, ∫ e, pays (as w a nu mu G i j) (bs w a G i j) (cs w a G i j) f e = ∫ e, pays (as w a nu mu G j i) (bs w a G j i) (cs w a G j i) f e := fun i j => by
        rw [(qs i j hf).2, (qs j i hf).2]
        refine integral_congr_ae (ae_of_all _ fun e => ?_)
        by_cases he : e 0 ∈ T
        · simp only [sy i j e he]
        · simp only [bump_zero hf he, mul_zero]
      simp only [p7, p8, p9, zero_mul, Finset.sum_const_zero, zero_add] at y
      rw [dbl (fun l n => ∫ e, pays (as w a nu mu G l n) (bs w a G l n) (cs w a G l n) f e) i j] at y
      have e1 := e i j
      linarith
  · rintro ⟨z1, z2, z3⟩ H hs hH
    rw [tot H hs hH, (pays_iff (sm_a00 h) (sm_b00 h) (sm_c00 h) h.op).2 z1 _ (hH 0 0)]
    simp only [(pays_iff (sm_a0 h _) (sm_b0 h _) (sm_c0 h _) h.op).2 (z2 _) _ (hH 0 _), (pays_iff (sm_as h _ _) (sm_bs h _ _) (sm_cs h _ _) h.op).2 (z3 _ _) _ (hH _ _), Finset.sum_const_zero, add_zero]
end
end LCC4
