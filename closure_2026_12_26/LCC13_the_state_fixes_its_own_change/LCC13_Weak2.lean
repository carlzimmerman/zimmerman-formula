import LCC13_Weak1
/-! From changes that are zero far away to changes that fit the box: space-time box by box, and a smooth weight whose copies, one per box, add up to 1. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13.Weak
open LCC1 LCC2 LCC3
open LCC9 (Glued cube)

/-- the way to another box: p i - m boxes further on in the direction i -/
def way (A : ℝ) (m : ℕ) (p : Fin 3 → ℕ) : Event := Fin.cons 0 fun i => ((p i : ℝ) - m) * A
/-- the boxes in reach -/
def reach (m : ℕ) : Finset (Fin 3 → ℕ) := Fintype.piFinset fun _ => Finset.range (2 * m + 1)

/-- what fits the box is the same in every box -/
lemma stay {A : ℝ} {X : Type*} {f : Event → X} (h : Glued A f) (m : ℕ) (p : Fin 3 → ℕ) (e : Event) : f (e + way A m p) = f e := by
  have : e + way A m p = e + (((p 0 : ℤ) - m : ℤ) * A) • Pi.single (Fin.succ (0 : Fin 3)) 1 + (((p 1 : ℤ) - m : ℤ) * A) • Pi.single (Fin.succ (1 : Fin 3)) 1 +
      (((p 2 : ℤ) - m : ℤ) * A) • Pi.single (Fin.succ (2 : Fin 3)) 1 := by
    have w : ∀ i : Fin 3, way A m p i.succ = ((p i : ℝ) - m) * A := fun i => Fin.cons_succ _ _ _
    funext c; refine Fin.cases ?_ (fun i => ?_) c
    · simp [way]
    · rw [Pi.add_apply, w]; fin_cases i <;> simp [Fin.ext_iff]
  rw [this, h.int 2, h.int 1, h.int 0]

/-- the steps of a rise from 0 to 1 add up to 1 -/
lemma tele {S : ℝ → ℝ} (h0 : ∀ z ≤ 0, S z = 0) (h1 : ∀ z, 1 ≤ z → S z = 1) {z : ℝ} {m : ℕ} (hz : |z| ≤ m) : ∑ n ∈ Finset.range (2 * m + 1), (S (z - (n - m) + 1) - S (z - (n - m))) = 1 := by
  have k := Finset.sum_range_sub' (fun n : ℕ => S (z - (n - m) + 1)) (2 * m + 1)
  have e : ∀ n : ℕ, S (z - ((n + 1 : ℕ) - m) + 1) = S (z - (n - m)) := fun n => by congr 1; push_cast; ring
  simp only [e] at k
  rw [k, h1 _ (by push_cast; linarith [(abs_le.1 hz).1]), ← e, h0 _ (by push_cast; linarith [(abs_le.1 hz).2]), sub_zero]

/-- the weight made of a rise S from 0 to 1 -/
noncomputable def share (S : ℝ → ℝ) (A : ℝ) (e : Event) : ℝ := ∏ i : Fin 3, (S (e i.succ / A + 1) - S (e i.succ / A))

/-- its copies add up to 1 -/
lemma shares {S : ℝ → ℝ} (h0 : ∀ z ≤ 0, S z = 0) (h1 : ∀ z, 1 ≤ z → S z = 1) {A : ℝ} (hA : 0 < A) {m : ℕ} {e : Event} (he : ∀ i : Fin 3, |e i.succ| ≤ m * A) :
    ∑ p ∈ reach m, share S A (e - way A m p) = 1 := by
  have k := (Finset.prod_univ_sum (fun _ : Fin 3 => Finset.range (2 * m + 1)) fun i n => S (e i.succ / A - (n - m) + 1) - S (e i.succ / A - (n - m))).symm
  rw [Finset.prod_congr rfl fun i _ => tele h0 h1 (by rw [abs_div, abs_of_pos hA, div_le_iff₀ hA]; exact he i), Finset.prod_const_one] at k
  rw [← k]
  refine Finset.sum_congr rfl fun p _ => Finset.prod_congr rfl fun i _ => ?_
  have : (e - way A m p) i.succ / A = e i.succ / A - (p i - m) := by simp only [Pi.sub_apply, way, Fin.cons_succ]; field_simp
  rw [this]

/-- A SUM OVER ALL OF SPACE-TIME, BOX BY BOX -/
lemma boxes {A : ℝ} (hA : 0 < A) {g : Event → ℝ} (hg : Integrable g) {m : ℕ} (h0 : ∀ e, g e ≠ 0 → ∀ i : Fin 3, |e i.succ| ≤ m * A) :
    ∫ e, g e = ∫ e in LCC9.slab A, ∑ p ∈ reach m, g (e + way A m p) := by
  let B : Set Event := Set.pi (Set.range Fin.succ) fun _ => Ico 0 A
  have mB : MeasurableSet B := MeasurableSet.pi (Set.to_countable _) fun _ _ => measurableSet_Ico
  have aB : B =ᵐ[volume] LCC9.slab A := by
    have : LCC9.slab A = Set.pi (Set.range Fin.succ) fun _ => Icc 0 A := by ext e; simp only [LCC9.slab, Set.mem_pi, Set.forall_mem_range, mem_ofPred_eq]
    rw [this]; exact Measure.ae_eq_set_pi fun _ _ => Ico_ae_eq_Icc
  let H : ℝ → ℝ := fun z => if 1 ≤ z then 1 else 0
  have eB : ∀ e, share H A e = indicator B (fun _ => 1) e := fun e => by
    have s : ∀ i : Fin 3, H (e i.succ / A + 1) - H (e i.succ / A) = if e i.succ ∈ Ico 0 A then 1 else 0 := fun i => by
      have a1 : 1 ≤ e i.succ / A + 1 ↔ 0 ≤ e i.succ := by rw [le_add_iff_nonneg_left, le_div_iff₀ hA, zero_mul]
      have a2 : 1 ≤ e i.succ / A ↔ A ≤ e i.succ := by rw [le_div_iff₀ hA, one_mul]
      simp only [H, a1, a2, mem_Ico]
      by_cases x : 0 ≤ e i.succ <;> by_cases y : A ≤ e i.succ <;> simp [x, y, not_le.1, not_lt.2]
      · exact (lt_irrefl _ ((not_le.1 x).trans_le (hA.le.trans y))).elim
    unfold share
    simp only [s]
    by_cases h : e ∈ B
    · rw [indicator_of_mem h]; exact Finset.prod_eq_one fun i _ => by simp only [h _ ⟨i, rfl⟩, ite_true]
    · rw [indicator_of_notMem h]
      have : ∃ i : Fin 3, e i.succ ∉ Ico 0 A := by by_contra k; push Not at k; exact h (by rintro _ ⟨i, rfl⟩; exact k i)
      obtain ⟨i, hi⟩ := this
      exact Finset.prod_eq_zero (Finset.mem_univ i) (by simp only [hi, ite_false])
  have ig : ∀ p, Integrable fun e => g (e + way A m p) := fun p => hg.comp_add_right _
  have m1 : ∀ p e, indicator B (fun _ => (1 : ℝ)) e * g (e + way A m p) = indicator B (fun e => g (e + way A m p)) e := fun p e => by
    by_cases h : e ∈ B <;> simp [h]
  have m2 : ∀ p e, indicator B (fun _ => (1 : ℝ)) (e + way A m p - way A m p) * g (e + way A m p) = indicator B (fun e => g (e + way A m p)) e := fun p e => by
    rw [add_sub_cancel_right, m1]
  have i1 : ∀ p, Integrable fun e => indicator B (fun _ => (1 : ℝ)) (e - way A m p) * g e := fun p => by
    have := ((ig p).indicator mB).comp_sub_right (way A m p)
    refine this.congr (ae_of_all _ fun e => ?_)
    show indicator B (fun e => g (e + way A m p)) (e - way A m p) = _
    rw [← m1, sub_add_cancel]
  calc ∫ e, g e = ∫ e, ∑ p ∈ reach m, indicator B (fun _ => (1 : ℝ)) (e - way A m p) * g e := by
        refine integral_congr_ae (ae_of_all _ fun e => ?_)
        show g e = ∑ p ∈ reach m, indicator B (fun _ => (1 : ℝ)) (e - way A m p) * g e
        rw [← Finset.sum_mul]
        by_cases h : g e = 0
        · rw [h, mul_zero]
        · simp only [← eB]
          rw [shares (fun z hz => by simp [H, (by linarith : ¬1 ≤ z)]) (fun z hz => by simp [H, hz]) hA (h0 e h), one_mul]
    _ = ∑ p ∈ reach m, ∫ e, indicator B (fun _ => (1 : ℝ)) (e - way A m p) * g e := integral_finsetSum _ fun p _ => i1 p
    _ = ∑ p ∈ reach m, ∫ e in B, g (e + way A m p) := Finset.sum_congr rfl fun p _ => by
        rw [← integral_add_right_eq_self _ (way A m p), ← integral_indicator mB]
        exact integral_congr_ae (ae_of_all _ fun e => m2 p e)
    _ = ∫ e in B, ∑ p ∈ reach m, g (e + way A m p) := (integral_finsetSum _ fun p _ => (ig p).integrableOn).symm
    _ = _ := setIntegral_congr_set aB

/-- a smooth weight, nothing outside the boxes next to the middle, whose copies add up to 1 -/
lemma weight {A : ℝ} (hA : 0 < A) : ∃ w : Event → ℝ, ContDiff ℝ 1 w ∧ (∀ e (i : Fin 3), e i.succ ∉ Icc (-A) A → w e = 0) ∧
    ∀ (m : ℕ) (e : Event), (∀ i : Fin 3, |e i.succ| ≤ m * A) → ∑ p ∈ reach m, w (e + way A m p) = 1 := by
  have S0 : ∀ z ≤ 0, Real.smoothTransition z = 0 := fun z hz => Real.smoothTransition.zero_of_nonpos hz
  have S1 : ∀ z, 1 ≤ z → Real.smoothTransition z = 1 := fun z hz => Real.smoothTransition.one_of_one_le hz
  have cS : ContDiff ℝ 1 Real.smoothTransition := Real.smoothTransition.contDiff (n := 1)
  refine ⟨fun e => share Real.smoothTransition A (-e), ?_, fun e i hi => ?_, fun m e he => ?_⟩
  · have l : ∀ i : Fin 3, ContDiff ℝ 1 fun e : Event => (-e) i.succ / A := fun i => ((contDiff_apply ℝ ℝ i.succ).comp contDiff_neg).div_const A
    exact contDiff_prod fun i _ => (cS.comp ((l i).add contDiff_const)).sub (cS.comp (l i))
  · refine Finset.prod_eq_zero (Finset.mem_univ i) ?_
    simp only [Pi.neg_apply]
    rcases lt_or_ge (e i.succ) (-A) with h | h
    · have : 1 ≤ -e i.succ / A := by rw [le_div_iff₀ hA]; linarith
      rw [S1 _ this, S1 _ (by linarith), sub_self]
    · have h' : A < e i.succ := by by_contra k; exact hi ⟨h, not_lt.1 k⟩
      have : -e i.succ / A ≤ -1 := by rw [div_le_iff₀ hA]; linarith
      rw [S0 _ (by linarith), S0 _ (by linarith), sub_self]
  · rw [← shares S0 S1 hA (e := -e) (m := m) (by simpa using he)]
    exact Finset.sum_congr rfl fun p _ => congrArg _ (by abel)

section
variable {k : ℕ} {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {J : Set ℝ} {A : ℝ}
  {a : Event → E →L[ℝ] ℝ} {b : Fin 4 → Event → E →L[ℝ] ℝ} {c : Fin k → Event → E →L[ℝ] ℝ} {v : Fin k → Event → Space}

/-- the slopes of the copies add up to the slope of the sum -/
lemma slopes_add {F G : Event → E} (hG : ContDiff ℝ 1 G) {m : ℕ} (h : ∀ e : Event, (∀ i : Fin 3, |e i.succ| ≤ m * A) → ∑ p ∈ reach m, G (e + way A m p) = F e)
    {e : Event} (he : ∀ i : Fin 3, |e i.succ| < m * A) : ∑ p ∈ reach m, fderiv ℝ G (e + way A m p) = fderiv ℝ F e := by
  have o : F =ᶠ[𝓝 e] fun z => ∑ p ∈ reach m, G (z + way A m p) := by
    have : ∀ᶠ z : Event in 𝓝 e, ∀ i : Fin 3, |z i.succ| < m * A := eventually_all.2 fun i => (continuous_apply i.succ).abs.continuousAt.eventually_lt continuousAt_const (he i)
    filter_upwards [this] with z hz using (h z fun i => (hz i).le).symm
  have d : ∀ p ∈ reach m, HasFDerivAt (fun z => G (z + way A m p)) (fderiv ℝ G (e + way A m p)) e := fun p _ =>
    ((hasFDerivAt_comp_add_right (way A m p)).2 (hG.differentiable (by simp) _).hasFDerivAt)
  rw [o.fderiv_eq, (HasFDerivAt.fun_sum d).fderiv]

/-- what is asked at e goes on with e -/
lemma part_at {e : Event} (ca : ContinuousAt a e) (cb : ∀ i, ContinuousAt (b i) e) {F : Event → E} (h : ContDiffAt ℝ 1 F e) : ContinuousAt (part a b F) e :=
  (ca.clm_apply h.continuousAt).add (tendsto_finsetSum _ fun i _ => (cb i).clm_apply ((h.fderiv_right (m := 0) (by simp)).continuousAt.clm_apply continuousAt_const))

/-- a box further on, matter's place is a box further on -/
lemma spot_way {v : Event → Space} (gv : Glued A v) (m : ℕ) (p : Fin 3 → ℕ) (e : Event) : spot v (e + way A m p) = spot v e + way A m p := by
  funext c; refine Fin.cases ?_ (fun i => ?_) c
  · simp [spot]
  · simp only [spot, Fin.cons_succ, stay gv, Pi.add_apply]; ring

/-- THE ACTION ON THE BOX: it says the same with changes that fit the box and are there for a while only, when it is summed over the box -/
lemma wrap [CompleteSpace E] (hJ : IsOpen J) (hA : 0 < A)
    (ca : ∀ e, e 0 ∈ J → ContinuousAt a e) (cb : ∀ i e, e 0 ∈ J → ContinuousAt (b i) e) (cc : ∀ j e, e 0 ∈ J → ContinuousAt (c j) e) (cv : ∀ j e, e 0 ∈ J → ContinuousAt (v j) e)
    (ga : Glued A a) (gb : ∀ i, Glued A (b i)) (gc : ∀ j, Glued A (c j)) (gv : ∀ j, Glued A (v j))
    (W : ∀ f : Event → E, Bump J f → (∫ e, part a b f e) - ∑ j, ∫ e, c j e (f (spot (v j) e)) = 0)
    {F : Event → E} (hF : ContDiff ℝ 1 F) (gF : Glued A F) {α β : ℝ} (hab : Icc α β ⊆ J) (h0 : ∀ e, e 0 ∉ Icc α β → F e = 0) :
    (∫ e in LCC9.slab A, part a b F e) - ∑ j, ∫ e in LCC9.slab A, c j e (F (spot (v j) e)) = 0 := by
  obtain ⟨w, w1, w2, w3⟩ := weight hA
  obtain ⟨G, eG⟩ : ∃ G : Event → E, G = fun e => w e • F e := ⟨_, rfl⟩
  have hG : ContDiff ℝ 1 G := by rw [eG]; exact w1.smul hF
  have Gt : ∀ e, e 0 ∉ Icc α β → G e = 0 := fun e he => by simp only [eG, h0 e he, smul_zero]
  have G0 : ∀ e ∉ tube A α β, G e = 0 := fun e he => by
    by_cases ht : e 0 ∈ Icc α β
    · have : ∃ i : Fin 3, e i.succ ∉ Icc (-A) A := by by_contra k; push Not at k; exact he (mem_tube.2 ⟨ht, k⟩)
      obtain ⟨i, hi⟩ := this
      simp only [eG, w2 e i hi, zero_smul]
    · exact Gt e ht
  have add : ∀ (m : ℕ) (e : Event), (∀ i : Fin 3, |e i.succ| ≤ m * A) → ∑ p ∈ reach m, G (e + way A m p) = F e := fun m e he => by
    simp only [eG, stay gF]
    rw [← Finset.sum_smul, w3 m e he, one_smul]
  have z := once hJ hA ca cb cc cv gv W hG hab G0
  have e1 : ∫ e, part a b G e = ∫ e in LCC9.slab A, part a b F e := by
    have P0 : ∀ e ∉ tube A α β, part a b G e = 0 := fun e he => by simp [part, G0 e he, flat_out tube_compact.isClosed G0 e he]
    have Pt : ∀ e, e 0 ∉ Icc α β → part a b G e = 0 := fun e he => P0 e fun k => he (mem_tube.1 k).1
    have cP : Continuous (part a b G) := LCC9.patch0 hab (fun e he => part_at (ca e he) (fun i => cb i e he) hG.contDiffAt) Pt
    rw [boxes hA (m := 2) (cP.integrable_of_hasCompactSupport (HasCompactSupport.intro tube_compact P0)) fun e he i => ?_]
    · refine setIntegral_congr_fun (LCC9.slab_meas A) fun e he => ?_
      have he' : ∀ i : Fin 3, |e i.succ| < (2 : ℕ) * A := fun i => by have := he i; rw [abs_lt]; push_cast; constructor <;> linarith [this.1, this.2]
      simp only [part, stay ga, fun i => stay (gb i)]
      rw [Finset.sum_add_distrib, ← map_sum, add _ _ fun i => (he' i).le, Finset.sum_comm]
      congr 1
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [← map_sum, ← _root_.sum_apply, slopes_add hG (add 2) he']
    · have : e ∈ tube A α β := by by_contra h; exact he (P0 e h)
      have := (mem_tube.1 this).2 i
      rw [abs_le]; push_cast; constructor <;> linarith [this.1, this.2]
  have e2 : ∀ j, ∫ e, c j e (G (spot (v j) e)) = ∫ e in LCC9.slab A, c j e (F (spot (v j) e)) := fun j => by
    obtain ⟨R, hR⟩ := far hA (cv j) (gv j) hab
    obtain ⟨m, hm⟩ := exists_nat_ge ((A + R) / A)
    rw [div_le_iff₀ hA] at hm
    have Pt : ∀ e, e 0 ∉ Icc α β → c j e (G (spot (v j) e)) = 0 := fun e he => by rw [Gt (spot (v j) e) he, map_zero]
    have P0 : ∀ e, c j e (G (spot (v j) e)) ≠ 0 → e 0 ∈ Icc α β ∧ ∀ i : Fin 3, |e i.succ| ≤ m * A := fun e he => by
      have q : spot (v j) e ∈ tube A α β := by by_contra h; exact he (by rw [G0 _ h, map_zero])
      obtain ⟨q1, q2⟩ := mem_tube.1 q
      refine ⟨q1, fun i => ?_⟩
      have r := abs_le.1 (hR e q1 i); have q := q2 i
      simp only [spot, Fin.cons_succ] at q
      rw [abs_le]; constructor <;> linarith [r.1, r.2, q.1, q.2]
    have cP : Continuous fun e => c j e (G (spot (v j) e)) := LCC9.patch0 hab (fun e he => (cc j e he).clm_apply (hG.continuous.continuousAt.comp (spot_at (cv j e he)))) Pt
    have sP : HasCompactSupport fun e => c j e (G (spot (v j) e)) := HasCompactSupport.intro (tube_compact (M := m * A) (α := α) (β := β)) fun e he => by
      by_contra h; exact he (mem_tube.2 ⟨(P0 e h).1, fun i => abs_le.1 ((P0 e h).2 i)⟩)
    rw [boxes hA (m := m) (cP.integrable_of_hasCompactSupport sP) fun e he => (P0 e he).2]
    refine setIntegral_congr_fun (LCC9.slab_meas A) fun e he => ?_
    simp only [stay (gc j), spot_way (gv j)]
    rw [← map_sum]
    by_cases ht : e 0 ∈ Icc α β
    · rw [add m]
      intro i
      have r := abs_le.1 (hR e ht i); have q := he i
      simp only [spot, Fin.cons_succ]
      rw [abs_le]; constructor <;> linarith [r.1, r.2, q.1, q.2]
    · rw [h0 (spot (v j) e) ht, Finset.sum_eq_zero fun p _ => Gt _ (by simpa [spot, way] using ht)]
  rw [← e1, Finset.sum_congr rfl fun j _ => (e2 j).symm]; exact z
end
end LCC13.Weak
