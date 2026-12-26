import LCC9_Statement
import LCC3_Tools
/-! Sums over the box: no net slope, one moment after the other, what is kept, what is nothing. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC9
open LCC1 LCC2 LCC3

lemma one_le_inf : (1 : WithTop ℕ∞) ≤ ∞ := by simp
lemma two_le_inf : (2 : WithTop ℕ∞) ≤ ∞ := by first | exact WithTop.coe_le_coe.2 (le_top : (2 : ℕ∞) ≤ ⊤) | simp | norm_num
lemma three_le_inf : (3 : WithTop ℕ∞) ≤ ∞ := by first | exact WithTop.coe_le_coe.2 (le_top : (3 : ℕ∞) ≤ ⊤) | simp | norm_num

section glued
variable {L : ℝ} {E : Type*}
lemma Glued.map {E' : Type*} {f : Event → E} (h : Glued L f) (g : E → E') : Glued L fun e => g (f e) := fun e i => congrArg g (h e i)
lemma Glued.pair {E' E'' : Type*} {f : Event → E} {f' : Event → E'} (h : Glued L f) (h' : Glued L f') (g : E → E' → E'') : Glued L fun e => g (f e) (f' e) := fun e i => by simp only [h e i, h' e i]
lemma Glued.time (φ : ℝ → E) : Glued L fun e => φ (e 0) := fun e i => by simp [(Fin.succ_ne_zero i).symm]
lemma Glued.D {f : Event → ℝ} (h : Glued L f) (c : Fin 4) : Glued L (D c f) := fun e i => by
  have : (fun z => f (z + L • Pi.single i.succ 1)) = f := funext fun z => h z i
  unfold LCC2.D; rw [← fderiv_comp_add_right, this]

lemma Glued.int {f : Event → E} (h : Glued L f) (i : Fin 3) (n : ℤ) : ∀ e, f (e + (n * L) • Pi.single i.succ 1) = f e := by
  induction n using Int.induction_on with
  | zero => intro e; simp
  | succ n ih => intro e; rw [← ih e, ← h (e + ((n : ℤ) * L) • Pi.single i.succ 1) i]; congr 1; push_cast; module
  | pred n ih => intro e; rw [← h (e + ((-(n : ℤ) - 1 : ℤ) * L) • Pi.single i.succ 1) i, ← ih e]; congr 1; push_cast; module

/-- what is nothing in the box is nothing everywhere -/
lemma Glued.all [Zero E] {f : Event → E} (h : Glued L f) (hL : 0 < L) {t : ℝ} (z : ∀ e ∈ slab L, e 0 = t → f e = 0) : ∀ e, e 0 = t → f e = 0 := fun e et => by
  let n : Fin 3 → ℤ := fun i => -⌊e i.succ / L⌋
  rw [← h.int 0 (n 0) e, ← h.int 1 (n 1), ← h.int 2 (n 2)]
  refine z _ (fun i => ?_) (by simp [et])
  have k : ∀ i : Fin 3, e i.succ + n i * L ∈ Icc 0 L := fun i => by
    have a := Int.floor_le (e i.succ / L); have b := Int.lt_floor_add_one (e i.succ / L)
    rw [le_div_iff₀ hL] at a; rw [div_lt_iff₀ hL] at b
    simp only [n]; push_cast; constructor <;> nlinarith
  have := k i
  fin_cases i <;> simpa [Pi.single_apply] using this
end glued

section
variable {J : Set ℝ} {L a b : ℝ} {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- smooth at the times J, nothing outside a stretch of them: smooth -/
lemma patch {n : WithTop ℕ∞} {f : Event → E} (hab : Icc a b ⊆ J) (h1 : ∀ e, e 0 ∈ J → ContDiffAt ℝ n f e) (h0 : ∀ e, e 0 ∉ Icc a b → f e = 0) : ContDiff ℝ n f :=
  contDiff_iff_contDiffAt.2 fun e => by
    by_cases h : e 0 ∈ Icc a b
    · exact h1 e (hab h)
    · refine (contDiffAt_const (c := (0 : E))).congr_of_eventuallyEq ?_
      filter_upwards [(isClosed_Icc.isOpen_compl.preimage (continuous_apply (0 : Fin 4))).mem_nhds h] with z hz using h0 z hz

lemma patch0 {f : Event → E} (hab : Icc a b ⊆ J) (h1 : ∀ e, e 0 ∈ J → ContinuousAt f e) (h0 : ∀ e, e 0 ∉ Icc a b → f e = 0) : Continuous f :=
  continuous_iff_continuousAt.2 fun e => by
    by_cases h : e 0 ∈ Icc a b
    · exact h1 e (hab h)
    · refine (continuousAt_const (y := (0 : E))).congr ?_
      filter_upwards [(isClosed_Icc.isOpen_compl.preimage (continuous_apply (0 : Fin 4))).mem_nhds h] with z hz using (h0 z hz).symm

lemma D_out {f : Event → ℝ} (h0 : ∀ e, e 0 ∉ Icc a b → f e = 0) (c : Fin 4) : ∀ e, e 0 ∉ Icc a b → D c f e = 0 := fun e h => by
  have : f =ᶠ[𝓝 e] fun _ => 0 := by filter_upwards [(isClosed_Icc.isOpen_compl.preimage (continuous_apply (0 : Fin 4))).mem_nhds h] with z hz using h0 z hz
  unfold D; rw [this.fderiv_eq]; simp

/-- the box for the times a to b -/
def brick (L a b : ℝ) : Set Event := Icc (Fin.cons a fun _ => 0) (Fin.cons b fun _ => L)
lemma mem_brick {e : Event} : e ∈ brick L a b ↔ e 0 ∈ Icc a b ∧ e ∈ slab L := by
  simp only [brick, mem_Icc, Pi.le_def, Fin.forall_fin_succ (n := 3), Fin.cons_zero, Fin.cons_succ, slab, mem_ofPred_eq, forall_and]; tauto
lemma brick_compact : IsCompact (brick L a b) := isCompact_Icc
lemma slab_closed (L : ℝ) : IsClosed (slab L) := by
  have : slab L = ⋂ i : Fin 3, {e : Event | e i.succ ∈ Icc 0 L} := by ext; simp [slab]
  rw [this]; exact isClosed_iInter fun i => isClosed_Icc.preimage (continuous_apply _)
lemma slab_meas (L : ℝ) : MeasurableSet (slab L) := (slab_closed L).measurableSet

lemma slab_brick {f : Event → E} (h0 : ∀ e, e 0 ∉ Icc a b → f e = 0) : ∫ e in slab L, f e = ∫ e in brick L a b, f e :=
  setIntegral_eq_of_subset_of_forall_sdiff_eq_zero (slab_meas L) (fun e he => (mem_brick.1 he).2) fun e he => h0 e fun k => he.2 (mem_brick.2 ⟨k, he.1⟩)
lemma slab_ok {f : Event → E} (hf : Continuous f) (h0 : ∀ e, e 0 ∉ Icc a b → f e = 0) : IntegrableOn f (slab L) :=
  (hf.continuousOn.integrableOn_compact (brick_compact (L := L) (a := a) (b := b))).of_forall_sdiff_eq_zero (slab_meas L) fun e he => h0 e fun k => he.2 (mem_brick.2 ⟨k, he.1⟩)

/-- NO NET SLOPE: slopes of what fits the box and is there for a while only add up to nothing -/
lemma no_flow (hL : 0 < L) {f : Event → ℝ} (hf : ContDiff ℝ 1 f) (hg : Glued L f) (h0 : ∀ e, e 0 ∉ Icc a b → f e = 0) (c : Fin 4) : ∫ e in slab L, D c f e = 0 := by
  by_cases hab : a ≤ b
  swap
  · have : f = fun _ => 0 := funext fun e => h0 e fun k => hab (k.1.trans k.2)
    rw [this]; unfold D; simp
  have cd : Continuous (D c f) := (hf.continuous_fderiv (by simp)).clm_apply continuous_const
  rw [slab_brick (a := a - 1) (b := b + 1) fun e he => D_out h0 c e fun k => he ⟨by linarith [k.1], by linarith [k.2]⟩]
  have hle : (Fin.cons (a - 1) fun _ => 0 : Event) ≤ Fin.cons (b + 1) fun _ => L := by
    rw [Pi.le_def, Fin.forall_fin_succ]; exact ⟨by simp; linarith, fun i => by simpa using hL.le⟩
  have key := integral_divergence_of_hasFDerivAt_off_countable' _ _ hle (fun i => if i = c then f else fun _ => 0) (fun i x => if i = c then fderiv ℝ f x else 0) ∅ countable_empty
    (fun i => by by_cases h : i = c <;> simp only [h, ite_true, ite_false] <;> [exact hf.continuous.continuousOn; exact continuousOn_const])
    (fun x _ i => by by_cases h : i = c <;> simp only [h, ite_true, ite_false] <;> [exact (hf.differentiable (by simp) x).hasFDerivAt; exact hasFDerivAt_const _ _])
    (by
      have : (fun x : Event => ∑ i, (if i = c then fderiv ℝ f x else 0) (Pi.single i 1)) = D c f := by
        funext x; rw [Finset.sum_eq_single c (fun i _ h => by simp [h]) (by simp)]; simp [D]
      rw [this]; exact cd.continuousOn.integrableOn_compact isCompact_Icc)
  have e1 : (fun x : Event => ∑ i, (if i = c then fderiv ℝ f x else 0) (Pi.single i 1)) = D c f := by
    funext x; rw [Finset.sum_eq_single c (fun i _ h => by simp [h]) (by simp)]; simp [D]
  rw [e1] at key
  unfold brick; rw [key]
  refine Finset.sum_eq_zero fun i _ => ?_
  by_cases h : i = c
  swap
  · simp [h]
  subst h
  simp only [ite_true]
  refine Fin.cases ?_ (fun k => ?_) i
  · have z : ∀ (s : ℝ) (x : Fin 3 → ℝ), s ∉ Icc a b → f ((0 : Fin 4).insertNth s x) = 0 := fun s x hs => h0 _ (by simpa using hs)
    simp only [Fin.cons_zero]
    rw [setIntegral_congr_fun measurableSet_Icc fun x _ => z (b + 1) x (fun k => by linarith [k.2]), setIntegral_congr_fun measurableSet_Icc fun x _ => z (a - 1) x (fun k => by linarith [k.1])]
    simp
  · rw [sub_eq_zero]
    refine setIntegral_congr_fun measurableSet_Icc fun x _ => ?_
    simp only [Fin.cons_succ]
    rw [← hg (k.succ.insertNth 0 x) k]
    congr 1
    funext j
    refine Fin.succAboveCases k.succ ?_ (fun j => ?_) j
    · simp
    · simp [Fin.succAbove_ne]

/-- one moment after the other -/
lemma layers {f : Event → ℝ} (hf : Continuous f) (h0 : ∀ e, e 0 ∉ Icc a b → f e = 0) : ∫ e in slab L, f e = ∫ t : ℝ, ∫ x in cube L, f (Fin.cons t x) := by
  have mp := (volume_preserving_piFinSuccAbove (fun _ : Fin 4 => ℝ) 0).symm
  have ig : Integrable (indicator (slab L) f) := (integrable_indicator_iff (slab_meas L)).2 (slab_ok hf h0)
  have ec : ∀ (t : ℝ) (x : Fin 3 → ℝ), (MeasurableEquiv.piFinSuccAbove (fun _ : Fin 4 => ℝ) 0).symm (t, x) = (Fin.cons t x : Event) := fun t x => by
    funext c; refine Fin.cases ?_ (fun i => ?_) c
    · rfl
    · rfl
  rw [← integral_indicator (slab_meas L), ← mp.integral_comp' (indicator (slab L) f)]
  have i2 := (mp.integrable_comp_emb (MeasurableEquiv.measurableEmbedding _)).2 ig
  rw [Measure.volume_eq_prod] at i2 ⊢
  refine (integral_prod _ i2).trans ?_
  refine integral_congr_ae (ae_of_all _ fun t => ?_)
  show ∫ x, indicator (slab L) f _ = ∫ x in cube L, f (Fin.cons t x)
  have ms : MeasurableSet (cube L) := measurableSet_Icc
  rw [← integral_indicator ms]
  refine integral_congr_ae (ae_of_all _ fun x => ?_)
  show indicator (slab L) f _ = indicator (cube L) (fun x => f (Fin.cons t x)) x
  rw [ec]
  have : (Fin.cons t x : Event) ∈ slab L ↔ x ∈ cube L := by simp only [slab, mem_ofPred_eq, Fin.cons_succ, cube, mem_Icc, Pi.le_def, Pi.zero_apply, forall_and]
  by_cases h : x ∈ cube L
  · rw [indicator_of_mem h, indicator_of_mem (this.2 h)]
  · rw [indicator_of_notMem h, indicator_of_notMem fun k => h (this.1 k)]

lemma cons_cd (n : WithTop ℕ∞) : ContDiff ℝ n fun p : ℝ × (Fin 3 → ℝ) => (Fin.cons p.1 p.2 : Event) := contDiff_pi.2 fun c => by
  refine Fin.cases ?_ (fun i => ?_) c
  · simpa using contDiff_fst
  · simp only [Fin.cons_succ]; exact (contDiff_apply ℝ ℝ i).comp contDiff_snd
lemma cube_compact (L : ℝ) : IsCompact (cube L) := isCompact_Icc

/-- the sum over the places at one moment goes on in time -/
lemma sum_cont (hJ : IsOpen J) {f : Event → ℝ} (hf : ∀ e, e 0 ∈ J → ContinuousAt f e) : ContinuousOn (fun t => ∫ x in cube L, f (Fin.cons t x)) J := by
  rw [continuousOn_iff_continuous_domRestrict]
  have := hJ.locallyCompactSpace
  refine continuous_parametric_integral_of_continuous (f := fun (t : J) (x : Fin 3 → ℝ) => f (Fin.cons (t : ℝ) x)) ?_ (cube_compact L)
  refine continuous_iff_continuousAt.2 fun p => ?_
  exact ContinuousAt.comp (g := f) (f := fun p : J × (Fin 3 → ℝ) => (Fin.cons (p.1 : ℝ) p.2 : Event)) (hf _ (by simp))
    ((cons_cd 0).continuous.comp (continuous_subtype_val.prodMap continuous_id)).continuousAt

/-- and changes at the rate of its parts -/
lemma sum_rate (hJ : IsOpen J) {f : Event → ℝ} (hf : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 f e) {t : ℝ} (ht : t ∈ J) :
    HasDerivAt (fun t => ∫ x in cube L, f (Fin.cons t x)) (∫ x in cube L, D 0 f (Fin.cons t x)) t := by
  classical
  let G : ℝ × (Fin 3 → ℝ) → ℝ := fun p => f (Fin.cons (t + p.1) p.2)
  have cG : ∀ x, ContDiffAt ℝ 1 G (0, x) := fun x => by
    have e : (Fin.cons (t + ((0 : ℝ), x).1) ((0 : ℝ), x).2 : Event) = Fin.cons t x := by simp
    exact ContDiffAt.comp (g := f) (f := fun p : ℝ × (Fin 3 → ℝ) => (Fin.cons (t + p.1) p.2 : Event)) _ (e ▸ hf _ (by simpa using ht))
      ((cons_cd 1).comp ((contDiff_const.add contDiff_fst).prodMk contDiff_snd)).contDiffAt
  have dG : ∀ x, HasDerivAt (fun s : ℝ => G (s, x)) (D 0 f (Fin.cons t x)) 0 := fun x => by
    have a : HasDerivAt (fun s : ℝ => (Fin.cons (t + s) x : Event)) (Pi.single 0 1) 0 := by
      refine hasDerivAt_pi.2 fun c => ?_
      refine Fin.cases ?_ (fun i => ?_) c
      · simpa using (hasDerivAt_id (0 : ℝ)).const_add t
      · simpa [Fin.succ_ne_zero] using hasDerivAt_const (0 : ℝ) (x i)
    have b : HasFDerivAt f (fderiv ℝ f (Fin.cons t x)) (Fin.cons (t + 0) x) := by
      rw [add_zero]; exact ((hf _ (by simpa using ht)).differentiableAt (by simp)).hasFDerivAt
    exact b.comp_hasDerivAt (0 : ℝ) a
  have k := under (μ := volume) (cube_compact L) (q := id) continuousOn_id (G := G) (fun x _ => cG x) (f := fun s x => if x ∈ cube L then G (s, x) - G (0, x) else 0)
    (fun s x hx => by simp [hx]) (fun s x hx => by simp [hx]) (fun x _ => dG x)
  have nb : ∀ᶠ s in 𝓝 (0 : ℝ), t + s ∈ J := by
    have : ContinuousAt (fun s : ℝ => t + s) 0 := by fun_prop
    exact this.eventually (by simpa using hJ.mem_nhds ht)
  have ci : ∀ s, t + s ∈ J → IntegrableOn (fun x => G (s, x)) (cube L) := fun s hs => by
    have k : ContinuousOn (fun x => G (s, x)) (cube L) := fun x _ => ContinuousAt.continuousWithinAt (?_)
    · exact k.integrableOn_compact (cube_compact L)
    exact ContinuousAt.comp (g := f) (f := fun x : Fin 3 → ℝ => (Fin.cons (t + s) x : Event)) (hf _ (by simpa using hs)).continuousAt
      ((cons_cd 0).continuous.comp (continuous_const.prodMk continuous_id)).continuousAt
  have k' : HasDerivAt (fun s => ∫ x in cube L, f (Fin.cons (t + s) x)) (∫ x in cube L, D 0 f (Fin.cons t x)) 0 := by
    refine (k.add_const (∫ x in cube L, G (0, x))).congr_of_eventuallyEq ?_
    filter_upwards [nb] with s hs
    have : ∫ x, (if x ∈ cube L then G (s, x) - G (0, x) else 0) = ∫ x in cube L, (G (s, x) - G (0, x)) := by
      have ms : MeasurableSet (cube L) := measurableSet_Icc
      rw [← integral_indicator ms]; rfl
    rw [this, integral_sub (ci s hs) (ci 0 (by simpa using ht)), sub_add_cancel]
  have := HasDerivAt.comp_sub_const t t (f := fun s => ∫ x in cube L, f (Fin.cons (t + s) x)) (by rw [sub_self]; exact k')
  simpa using this

/-! ### changes that are there for a while -/
/-- a function of time, smooth, there for a while -/
def Fit (J : Set ℝ) (φ : ℝ → ℝ) : Prop := ContDiff ℝ ∞ φ ∧ ∃ a b, Icc a b ⊆ J ∧ ∀ t, t ∉ Icc a b → φ t = 0

lemma Fit.d {φ : ℝ → ℝ} (h : Fit J φ) : Fit J (deriv φ) := by
  obtain ⟨h1, a, b, hab, h0⟩ := h
  refine ⟨(contDiff_infty_iff_deriv.1 h1).2, a, b, hab, fun t ht => ?_⟩
  have : φ =ᶠ[𝓝 t] fun _ => 0 := by filter_upwards [isClosed_Icc.isOpen_compl.mem_nhds ht] with z hz using h0 z hz
  rw [this.deriv_eq]; simp

lemma time_cd' {φ : ℝ → ℝ} {n : WithTop ℕ∞} (h : ContDiff ℝ n φ) : ContDiff ℝ n fun e : Event => φ (e 0) := h.comp (contDiff_apply ℝ ℝ (0 : Fin 4))

/-- a switch times a continuous field can be summed over the box -/
lemma Fit.ok {φ : ℝ → ℝ} (h : Fit J φ) {f : Event → ℝ} (hf : ∀ e, e 0 ∈ J → ContinuousAt f e) : IntegrableOn (fun e => φ (e 0) * f e) (slab L) := by
  obtain ⟨h1, a, b, hab, h0⟩ := h
  exact slab_ok (a := a) (b := b) (patch0 hab (fun e he => (time_cd' h1).continuous.continuousAt.mul (hf e he)) fun e he => by simp only [h0 _ he, zero_mul]) fun e he => by simp only [h0 _ he, zero_mul]

/-- a field of the ripple, switched on for a while, is a change the action may be tried with -/
lemma Fit.cut {φ : ℝ → ℝ} (h : Fit J φ) {f : Event → E} (hf : Fine J f) (hg : Glued L f) : Try J L fun e => φ (e 0) • f e := by
  obtain ⟨h1, a, b, hab, h0⟩ := h
  exact ⟨patch hab (fun e he => (time_cd' h1).contDiffAt.smul (hf e he)) fun e he => by simp only [h0 _ he, zero_smul], (Glued.time φ).pair hg fun r v => r • v, a, b, hab, fun e he => by simp only [h0 _ he, zero_smul]⟩

lemma Try.D {f : Event → ℝ} (h : Try J L f) (c : Fin 4) : Try J L (D c f) := by
  obtain ⟨h1, h2, a, b, hab, h0⟩ := h
  exact ⟨(h1.fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const, h2.D c, a, b, hab, D_out h0 c⟩
lemma Try.neg {f : Event → E} (h : Try J L f) : Try J L fun e => -f e := by
  obtain ⟨h1, h2, a, b, hab, h0⟩ := h
  exact ⟨h1.neg, h2.map _, a, b, hab, fun e he => by simp only [h0 e he, neg_zero]⟩
/-- times a field of the ripple -/
lemma Try.mul {f g : Event → ℝ} (h : Try J L f) (hf : Fine J g) (hg : Glued L g) : Try J L fun e => f e * g e := by
  obtain ⟨h1, h2, a, b, hab, h0⟩ := h
  exact ⟨patch hab (fun e he => h1.contDiffAt.mul (hf e he)) fun e he => by simp only [h0 e he, zero_mul], h2.pair hg _, a, b, hab, fun e he => by simp only [h0 e he, zero_mul]⟩
lemma Try.flow (hL : 0 < L) {f : Event → ℝ} (h : Try J L f) (c : Fin 4) : ∫ e in slab L, LCC2.D c f e = 0 := by
  obtain ⟨h1, h2, a, b, _, h0⟩ := h
  exact no_flow hL (h1.of_le one_le_inf) h2 h0 c
lemma Try.ok {f : Event → E} (h : Try J L f) : IntegrableOn f (slab L) := by
  obtain ⟨h1, _, a, b, _, h0⟩ := h; exact slab_ok h1.continuous h0
/-- by parts -/
lemma Try.parts (hL : 0 < L) {f g : Event → ℝ} (h : Try J L f) (hf : Fine J g) (hg : Glued L g) (c : Fin 4) :
    IntegrableOn (fun e => LCC2.D c f e * g e) (slab L) ∧ IntegrableOn (fun e => f e * LCC2.D c g e) (slab L) ∧ ∫ e in slab L, LCC2.D c f e * g e = -∫ e in slab L, f e * LCC2.D c g e := by
  have hD : Fine J (LCC2.D c g) := fun e he => ((hf e he).fderiv_right (m := ∞) (by simp)).clm_apply contDiffAt_const
  have i1 := ((h.D c).mul hf hg).ok; have i2 := (h.mul hD (hg.D c)).ok
  refine ⟨i1, i2, ?_⟩
  have k := (h.mul hf hg).flow hL c
  have e : ∀ e, LCC2.D c (fun z => f z * g z) e = LCC2.D c f e * g e + f e * LCC2.D c g e := fun e => by
    obtain ⟨h1, _, a, b, hab, h0⟩ := h
    by_cases he : e 0 ∈ J
    · have := D_mul (h1.differentiable (by simp) e) ((hf e he).differentiableAt (by simp)) c; linarith
    · have he' : e 0 ∉ Icc a b := fun k => he (hab k)
      rw [D_out (f := fun z => f z * g z) (fun z hz => by rw [h0 z hz, zero_mul]) c e he', D_out h0 c e he', h0 e he']; ring
  simp only [e] at k
  rw [integral_add i1 i2] at k; linarith

/-- a function of time that gives nothing with any switch is zero -/
lemma found' (hJ : IsOpen J) (hc : J.OrdConnected) {f : ℝ → ℝ} (hf : ContinuousOn f J) (h : ∀ φ, Fit J φ → ∫ t, φ t * f t = 0) : ∀ t ∈ J, f t = 0 := by
  have a := hJ.ae_eq_zero_of_integral_contDiff_smul_eq_zero (hf.locallyIntegrableOn hJ.measurableSet) (μ := volume) fun g g1 g2 g3 => by
    refine h g ⟨g1, ?_⟩
    rcases (tsupport g).eq_empty_or_nonempty with z | z
    · exact ⟨1, 0, by simp, fun t _ => image_eq_zero_of_notMem_tsupport (by rw [z]; exact notMem_empty t)⟩
    · obtain ⟨a, ha⟩ := g2.isCompact.exists_isLeast z
      obtain ⟨b, hb⟩ := g2.isCompact.exists_isGreatest z
      exact ⟨a, b, hc.out (g3 ha.1) (g3 hb.1), fun t ht => image_eq_zero_of_notMem_tsupport fun k => ht ⟨ha.2 k, hb.2 k⟩⟩
  have a' : f =ᵐ[volume.restrict J] fun _ => 0 := (ae_restrict_iff' hJ.measurableSet).2 a
  exact fun t ht => Measure.eqOn_open_of_ae_eq a' hJ hf continuousOn_const ht

/-- KEPT: what gives nothing with every rate of a switch, summed over the box, is the same at all times -/
lemma keep (hL : 0 < L) (hJ : IsOpen J) (hc : J.OrdConnected) {f : Event → ℝ} (hf : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 f e) (hg : Glued L f)
    (h : ∀ φ, Fit J φ → ∫ e in slab L, deriv φ (e 0) * f e = 0) : ∀ t ∈ J, ∀ t' ∈ J, ∫ x in cube L, f (Fin.cons t x) = ∫ x in cube L, f (Fin.cons t' x) := by
  have cD : ∀ e, e 0 ∈ J → ContinuousAt (LCC2.D 0 f) e := fun e he => ((hf e he).fderiv_right (m := 0) (by simp)).continuousAt.clm_apply continuousAt_const
  have z : ∀ t ∈ J, ∫ x in cube L, LCC2.D 0 f (Fin.cons t x) = 0 := by
    refine found' hJ hc (sum_cont hJ cD) fun φ hφ => ?_
    have kφ := h φ hφ
    obtain ⟨p1, a, b, hab, p0⟩ := hφ
    have c1 : ContDiff ℝ 1 fun e : Event => φ (e 0) * f e := patch hab (fun e he => (time_cd' (p1.of_le one_le_inf)).contDiffAt.mul (hf e he)) fun e he => by simp only [p0 _ he, zero_mul]
    have o1 : ∀ e : Event, e 0 ∉ Icc a b → φ (e 0) * f e = 0 := fun e he => by simp only [p0 _ he, zero_mul]
    have k := no_flow hL c1 ((Glued.time φ).pair hg fun r v => r * v) o1 0
    have dφ : ∀ t, t ∉ Icc a b → deriv φ t = 0 := fun t ht => by
      have : φ =ᶠ[𝓝 t] fun _ => 0 := by filter_upwards [isClosed_Icc.isOpen_compl.mem_nhds ht] with z hz using p0 z hz
      rw [this.deriv_eq]; simp
    have e1 : ∀ e : Event, LCC2.D 0 (fun e : Event => φ (e 0) * f e) e = deriv φ (e 0) * f e + φ (e 0) * LCC2.D 0 f e := fun e => by
      by_cases he : e 0 ∈ J
      · have pd := ((p1.differentiable (by simp)) (e 0)).hasDerivAt
        rw [D_mul (time_at pd).differentiableAt ((hf e he).differentiableAt (by simp)), timeD pd]; ring
      · have he' : e 0 ∉ Icc a b := fun k => he (hab k)
        rw [D_out o1 0 e he', dφ _ he', p0 _ he']; ring
    have c2 : Continuous fun e : Event => φ (e 0) * LCC2.D 0 f e := patch0 hab (fun e he => (time_cd' p1).continuous.continuousAt.mul (cD e he)) fun e he => by simp only [p0 _ he, zero_mul]
    have c3 : Continuous fun e : Event => deriv φ (e 0) * f e := patch0 hab (fun e he => (time_cd' (contDiff_infty_iff_deriv.1 p1).2).continuous.continuousAt.mul (hf e he).continuousAt) fun e he => by simp only [dφ _ he, zero_mul]
    simp only [e1] at k
    rw [integral_add (slab_ok (a := a) (b := b) c3 fun e he => by simp only [dφ _ he, zero_mul]) (slab_ok (a := a) (b := b) c2 fun e he => by simp only [p0 _ he, zero_mul]), kφ, zero_add, layers (a := a) (b := b) c2 fun e he => by simp only [p0 _ he, zero_mul]] at k
    rw [← k]
    refine integral_congr_ae (ae_of_all _ fun t => ?_)
    simp only [Fin.cons_zero]; exact (integral_const_mul _ _).symm
  exact fun t ht t' ht' => hJ.is_const_of_deriv_eq_zero hc.isPreconnected (fun t ht => (sum_rate hJ hf ht).differentiableAt.differentiableWithinAt) (fun t ht => by rw [(sum_rate hJ hf ht).deriv, z t ht]; rfl) ht ht'

lemma cube_cont {f : Event → ℝ} (hf : ∀ e, e 0 ∈ J → ContinuousAt f e) {t : ℝ} (ht : t ∈ J) : ContinuousOn (fun x => f (Fin.cons t x)) (cube L) := fun x _ => by
  have c : Continuous fun x : Fin 3 → ℝ => (Fin.cons t x : Event) := (cons_cd 0).continuous.comp (continuous_const.prodMk continuous_id)
  exact (ContinuousAt.comp (f := fun x : Fin 3 → ℝ => (Fin.cons t x : Event)) (hf (Fin.cons t x) ht) c.continuousAt).continuousWithinAt
lemma cube_ok {f : Event → ℝ} (hf : ∀ e, e 0 ∈ J → ContinuousAt f e) {t : ℝ} (ht : t ∈ J) : IntegrableOn (fun x => f (Fin.cons t x)) (cube L) := (cube_cont hf ht).integrableOn_compact (cube_compact L)

/-- nowhere negative, nothing in the sum: nothing anywhere -/
lemma zero_on {n : ℕ} {s : Set (Fin n → ℝ)} (cv : Convex ℝ s) (ne : (interior s).Nonempty) (ms : MeasurableSet s) {f : (Fin n → ℝ) → ℝ} (hf : ContinuousOn f s) (h0 : ∀ x ∈ s, 0 ≤ f x)
    (hi : IntegrableOn f s) (z : ∫ x in s, f x = 0) : ∀ x ∈ s, f x = 0 := by
  have a := (setIntegral_eq_zero_iff_of_nonneg_ae ((ae_restrict_iff' ms).2 (ae_of_all _ h0)) hi).1 z
  exact Measure.eqOn_of_ae_eq a hf continuousOn_const (by rw [cv.closure_interior_eq_closure_of_nonempty_interior ne]; exact subset_closure)

lemma cube_zero (hL : 0 < L) {f : (Fin 3 → ℝ) → ℝ} (hf : ContinuousOn f (cube L)) (h0 : ∀ x ∈ cube L, 0 ≤ f x) (z : ∫ x in cube L, f x = 0) : ∀ x ∈ cube L, f x = 0 := by
  have sub : (Set.pi univ fun _ => Ioo 0 L : Set (Fin 3 → ℝ)) ⊆ cube L := fun x hx => ⟨fun i => (hx i trivial).1.le, fun i => (hx i trivial).2.le⟩
  refine zero_on (s := cube L) (convex_Icc _ _) ⟨fun _ => L / 2, ?_⟩ measurableSet_Icc hf h0 (hf.integrableOn_compact (cube_compact L)) z
  refine interior_mono sub ?_
  rw [(isOpen_set_pi finite_univ fun _ _ => isOpen_Ioo).interior_eq]
  intro i _
  show L / 2 ∈ Ioo 0 L
  exact ⟨by linarith, by linarith⟩

lemma slab_zero (hL : 0 < L) {f : Event → ℝ} (hf : Continuous f) (hi : IntegrableOn f (slab L)) (h0 : ∀ e, 0 ≤ f e) (z : ∫ e in slab L, f e = 0) : ∀ e ∈ slab L, f e = 0 := by
  have cv : Convex ℝ (slab L) := by
    have : slab L = ⋂ i : Fin 3, (ContinuousLinearMap.proj i.succ : Event →L[ℝ] ℝ) ⁻¹' Icc 0 L := by ext; simp [slab]
    rw [this]; exact convex_iInter fun i => (convex_Icc _ _).linear_preimage (ContinuousLinearMap.proj i.succ : Event →L[ℝ] ℝ).toLinearMap
  refine zero_on cv ⟨fun _ => L / 2, ?_⟩ (slab_meas L) hf.continuousOn (fun e _ => h0 e) hi z
  refine interior_mono (s := Set.pi univ fun _ => Ioo 0 L) (fun x hx i => ⟨(hx i.succ trivial).1.le, (hx i.succ trivial).2.le⟩) ?_
  rw [(isOpen_set_pi finite_univ fun _ _ => isOpen_Ioo).interior_eq]
  intro i _
  show L / 2 ∈ Ioo 0 L
  exact ⟨by linarith, by linarith⟩

/-- a switch that is on about the time t -/
lemma switch (hJ : IsOpen J) {t : ℝ} (ht : t ∈ J) : ∃ φ, Fit J φ ∧ (∀ s, 0 ≤ φ s) ∧ 0 < φ t := by
  obtain ⟨r, r0, hr⟩ := Metric.isOpen_iff.1 hJ t ht
  let β : ContDiffBump t := ⟨r / 4, r / 2, by positivity, by linarith⟩
  refine ⟨β, ⟨β.contDiff, t - r / 2, t + r / 2, fun s hs => hr ?_, fun s hs => ?_⟩, fun s => β.nonneg, by rw [β.one_of_mem_closedBall (Metric.mem_closedBall_self (by positivity))]; norm_num⟩
  · rw [Metric.mem_ball, Real.dist_eq, abs_lt]; constructor <;> linarith [hs.1, hs.2]
  · refine β.zero_of_le_dist ?_
    by_contra k
    rw [not_le, Real.dist_eq, abs_lt] at k
    have k : -(r / 2) < s - t ∧ s - t < r / 2 := k
    exact hs ⟨by linarith [k.1], by linarith [k.2]⟩

/-- A FIELD THAT GIVES NOTHING WITH ANY CHANGE IS NOTHING: try it with itself -/
lemma hears (hL : 0 < L) (hJ : IsOpen J) {f : Event → ℝ} (hf : Fine J f) (hg : Glued L f) (h : ∀ φ, Fit J φ → ∫ e in slab L, φ (e 0) * f e * f e = 0) : ∀ e, e 0 ∈ J → f e = 0 := fun e he => by
  obtain ⟨φ, h1, h2, h3⟩ := switch hJ he
  have T := (h1.cut hf hg).mul hf hg
  simp only [smul_eq_mul] at T
  have k := slab_zero hL T.1.continuous T.ok (fun z => by rw [mul_assoc]; exact mul_nonneg (h2 _) (mul_self_nonneg _)) (h φ h1)
  refine hg.all hL (t := e 0) (fun z hz hz0 => ?_) e rfl
  have := k z hz
  rw [hz0, mul_assoc] at this
  exact mul_self_eq_zero.1 ((mul_eq_zero.1 this).resolve_left h3.ne')
end
end LCC9
