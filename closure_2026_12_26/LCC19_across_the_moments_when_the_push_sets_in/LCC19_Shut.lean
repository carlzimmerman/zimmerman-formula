import LCC19_Statement_2
import LCC19_p18NearFacts1
import LCC15_DuoLater1
/-! What closes up at the moments Z and has no jump elsewhere is, near such a moment, bounded and near one function of the height, alike at all heights. Calculus only. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued)
open LCC15 (pt go_round Rd)
namespace Shut

/-- no jumps at the times J, and it goes round the box -/
structure Cont (J : Set ℝ) (A : ℝ) (f : Event → ℝ) : Prop where
  ca : ∀ e, e 0 ∈ J → ContinuousAt f e
  gl : Glued A f
/-- no jumps but at the moments Z, where it closes up; and it goes round the box -/
structure Fine (J Z : Set ℝ) (A : ℝ) (f : Event → ℝ) : Prop where
  ca : ∀ e, e 0 ∈ J \ Z → ContinuousAt f e
  cl : Closes J Z f
  gl : Glued A f

variable {J Z : Set ℝ} {A z : ℝ} {f g : Event → ℝ}
lemma open_off (oJ : IsOpen J) (ap : Apart J Z) : IsOpen (J \ Z) := isOpen_iff_mem_nhds.2 fun s hs => by
  have a := eventually_nhdsWithin_iff.1 (ap s hs.1)
  filter_upwards [oJ.mem_nhds hs.1, a] with u hu hz
  refine ⟨hu, ?_⟩
  by_cases h : u = s
  · rw [h]; exact hs.2
  · exact hz h
/-- near a moment of Z all other times of J are none of them -/
lemma near_off (oJ : IsOpen J) (ap : Apart J Z) (hz : z ∈ J) : ∀ᶠ s in 𝓝[≠] z, s ∈ J \ Z := by
  filter_upwards [ap z hz, nhdsWithin_le_nhds (oJ.mem_nhds hz)] with s a b using ⟨b, a⟩
lemma at_time {p : ℝ → Prop} {e : Event} (h : ∀ᶠ s in 𝓝 (e 0), p s) : ∀ᶠ u in 𝓝 e, p (u 0) := (continuous_apply (0 : Fin 4)).continuousAt.eventually h
/-- every event of J is come near to off the moments Z -/
lemma in_closure (ap : Apart J Z) {e : Event} (he : e 0 ∈ J) : e ∈ closure {u : Event | u 0 ∉ Z} := by
  have c : Tendsto (fun s : ℝ => Function.update e 0 s) (𝓝[≠] (e 0)) (𝓝 e) := by
    have : Continuous fun s : ℝ => Function.update e 0 s := continuous_const.update 0 continuous_id
    have h := this.tendsto (e 0); rw [Function.update_eq_self] at h
    exact h.mono_left nhdsWithin_le_nhds
  exact mem_closure_of_tendsto c ((ap _ he).mono fun s hs => by simpa using hs)

lemma Cont.fine (h : Cont J A f) : Fine J Z A f := ⟨fun e he => h.ca e he.1, fun e he => ⟨f e, (h.ca e he.1).tendsto.mono_left nhdsWithin_le_nhds⟩, h.gl⟩
lemma Cont.const (c : ℝ) : Cont J A fun _ => c := ⟨fun _ _ => continuousAt_const, fun _ _ => rfl⟩
lemma Cont.add (hf : Cont J A f) (hg : Cont J A g) : Cont J A fun e => f e + g e := ⟨fun e he => (hf.ca e he).add (hg.ca e he), hf.gl.pair hg.gl fun a b => a + b⟩
lemma Cont.sub (hf : Cont J A f) (hg : Cont J A g) : Cont J A fun e => f e - g e := ⟨fun e he => (hf.ca e he).sub (hg.ca e he), hf.gl.pair hg.gl fun a b => a - b⟩
lemma Cont.mul (hf : Cont J A f) (hg : Cont J A g) : Cont J A fun e => f e * g e := ⟨fun e he => (hf.ca e he).mul (hg.ca e he), hf.gl.pair hg.gl fun a b => a * b⟩
lemma Cont.pow (hf : Cont J A f) (n : ℕ) : Cont J A fun e => f e ^ n := ⟨fun e he => (hf.ca e he).pow n, hf.gl.map fun a => a ^ n⟩
lemma Cont.div (hf : Cont J A f) (hg : Cont J A g) (h : ∀ e, e 0 ∈ J → g e ≠ 0) : Cont J A fun e => f e / g e := ⟨fun e he => (hf.ca e he).div (hg.ca e he) (h e he), hf.gl.pair hg.gl fun a b => a / b⟩
lemma Cont.sqrt (hf : Cont J A f) : Cont J A fun e => √(f e) := ⟨fun e he => (hf.ca e he).sqrt, hf.gl.map fun a => √a⟩
lemma Cont.log (hf : Cont J A f) (h : ∀ e, e 0 ∈ J → f e ≠ 0) : Cont J A fun e => Real.log (f e) := ⟨fun e he => (hf.ca e he).log (h e he), hf.gl.map Real.log⟩
lemma Cont.congr (hf : Cont J A f) (h : ∀ e, f e = g e) : Cont J A g := by rwa [← funext h]

/-- off the moments Z near an event of J: the times J \ Z -/
lemma off_mem (oJ : IsOpen J) {e : Event} (he : e 0 ∈ J) : ∀ᶠ u in 𝓝[{u : Event | u 0 ∉ Z}] e, u 0 ∈ J \ Z := by
  filter_upwards [self_mem_nhdsWithin, nhdsWithin_le_nhds (at_time (oJ.mem_nhds he))] with u a b using ⟨b, a⟩
lemma Fine.add (hf : Fine J Z A f) (hg : Fine J Z A g) : Fine J Z A fun e => f e + g e :=
  ⟨fun e he => (hf.ca e he).add (hg.ca e he), fun e he => by obtain ⟨x, a⟩ := hf.cl e he; obtain ⟨y, b⟩ := hg.cl e he; exact ⟨x + y, a.add b⟩, hf.gl.pair hg.gl fun a b => a + b⟩
lemma Fine.sub (hf : Fine J Z A f) (hg : Fine J Z A g) : Fine J Z A fun e => f e - g e :=
  ⟨fun e he => (hf.ca e he).sub (hg.ca e he), fun e he => by obtain ⟨x, a⟩ := hf.cl e he; obtain ⟨y, b⟩ := hg.cl e he; exact ⟨x - y, a.sub b⟩, hf.gl.pair hg.gl fun a b => a - b⟩
lemma Fine.mul (hf : Fine J Z A f) (hg : Fine J Z A g) : Fine J Z A fun e => f e * g e :=
  ⟨fun e he => (hf.ca e he).mul (hg.ca e he), fun e he => by obtain ⟨x, a⟩ := hf.cl e he; obtain ⟨y, b⟩ := hg.cl e he; exact ⟨x * y, a.mul b⟩, hf.gl.pair hg.gl fun a b => a * b⟩
lemma Fine.pow (hf : Fine J Z A f) (n : ℕ) : Fine J Z A fun e => f e ^ n :=
  ⟨fun e he => (hf.ca e he).pow n, fun e he => by obtain ⟨x, a⟩ := hf.cl e he; exact ⟨x ^ n, a.pow n⟩, hf.gl.map fun a => a ^ n⟩
lemma Fine.div (hf : Fine J Z A f) (hg : Cont J A g) (h : ∀ e, e 0 ∈ J → g e ≠ 0) : Fine J Z A fun e => f e / g e :=
  ⟨fun e he => (hf.ca e he).div (hg.ca e he.1) (h e he.1), fun e he => by obtain ⟨x, a⟩ := hf.cl e he; exact ⟨x / g e, a.div ((hg.ca e he.1).tendsto.mono_left nhdsWithin_le_nhds) (h e he.1)⟩, hf.gl.pair hg.gl fun a b => a / b⟩
lemma Fine.cmul (c : ℝ) (hf : Fine J Z A f) : Fine J Z A fun e => c * f e := (Cont.const c).fine.mul hf
lemma Fine.sum {ι : Type*} (s : Finset ι) {f : ι → Event → ℝ} (h : ∀ i, Fine J Z A (f i)) : Fine J Z A fun e => ∑ i ∈ s, f i e := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using (Cont.const (J := J) (A := A) 0).fine
  | insert a s n ih => simp only [Finset.sum_insert n]; exact (h a).add ih
/-- what it is at the moments Z does not matter -/
lemma Fine.congr (oJ : IsOpen J) (ap : Apart J Z) (hg : Fine J Z A g) (h : ∀ e, e 0 ∈ J \ Z → f e = g e) (gl : Glued A f) : Fine J Z A f where
  ca e he := (hg.ca e he).congr ((at_time ((open_off oJ ap).mem_nhds he)).mono fun u hu => (h u hu).symm)
  cl e he := by obtain ⟨y, a⟩ := hg.cl e he; exact ⟨y, a.congr' ((off_mem oJ he.1).mono fun u hu => (h u hu).symm)⟩
  gl := gl

/-- filled in at the moments Z it has no jumps at all -/
theorem Fine.fill (oJ : IsOpen J) (ap : Apart J Z) (h : Fine J Z A f) : ∃ g : Event → ℝ, (∀ e, e 0 ∈ J → ContinuousAt g e) ∧ (∀ e, e 0 ∈ J \ Z → g e = f e) ∧ Glued A g := by
  let O : Set Event := {u | u 0 ∉ Z}
  have lim : ∀ e : Event, e 0 ∈ J → ∃ y, Tendsto f (𝓝[O] e) (𝓝 y) := fun e he => by
    by_cases hz : e 0 ∈ Z
    · exact h.cl e ⟨he, hz⟩
    · exact ⟨f e, (h.ca e ⟨he, hz⟩).tendsto.mono_left nhdsWithin_le_nhds⟩
  refine ⟨extendFrom O f, fun e he => ?_, fun e he => ?_, fun e i => ?_⟩
  · have c : ContinuousOn (extendFrom O f) {u : Event | u 0 ∈ J} := continuousOn_extendFrom (fun u hu => in_closure ap hu) fun u hu => lim u hu
    exact c.continuousAt ((oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds he)
  · exact extendFrom_eq (in_closure ap he.1) ((h.ca e he).tendsto.mono_left nhdsWithin_le_nhds)
  · -- the box's sides
    have m : Filter.map f (𝓝[O] (e + A • Pi.single i.succ 1)) = Filter.map f (𝓝[O] e) := by
      let T : Event ≃ₜ Event := Homeomorph.addRight (A • Pi.single i.succ 1)
      have t0 : ∀ u : Event, T u 0 = u 0 := fun u => by show (u + A • (Pi.single i.succ 1 : Event)) 0 = u 0; simp [Pi.single_apply, (Fin.succ_ne_zero i).symm]
      have q : Filter.map T (𝓝[O] e) = 𝓝[O] (T e) := by
        have := T.isEmbedding.map_nhdsWithin_eq O e
        rw [this]; congr 1; ext u; constructor
        · rintro ⟨v, hv, rfl⟩; show T v 0 ∉ Z; rw [t0]; exact hv
        · intro hu; exact ⟨T.symm u, by show (T.symm u) 0 ∉ Z; rw [← t0 (T.symm u), T.apply_symm_apply]; exact hu, T.apply_symm_apply u⟩
      show Filter.map f (𝓝[O] (T e)) = _
      rw [← q, Filter.map_map]; congr 1; exact funext fun u => h.gl u i
    unfold extendFrom limUnder; rw [m]

section near
variable (oJ : IsOpen J) (ap : Apart J Z) (hA : 0 < A) (hz : z ∈ J)
include oJ ap hA hz
/-- near one function of the height -/
theorem Fine.unif (h : Fine J Z A f) : ∃ f0 : ℝ → ℝ, Continuous f0 ∧ ∀ ε : ℝ, 0 < ε → ∀ᶠ s in 𝓝[≠] z, ∀ x, |f (pt s x) - f0 x| ≤ ε := by
  obtain ⟨g, c, q, gg⟩ := h.fill oJ ap
  refine ⟨fun x => g (pt z x), continuous_iff_continuousAt.2 fun x => ContinuousAt.comp (g := g) (f := pt z) (c _ hz) (LCC15.pt_cont z).continuousAt, fun ε hε => ?_⟩
  have u := LCC15.NearF.unif_ev (t := z) hA (fun e he => c e (by rwa [he])) gg ε hε
  filter_upwards [near_off oJ ap hz, nhdsWithin_le_nhds u] with s hs b x
  rw [← q (pt s x) hs]; exact b x
theorem Fine.bdd (h : Fine J Z A f) : ∃ B, 0 ≤ B ∧ ∀ᶠ s in 𝓝[≠] z, ∀ x, |f (pt s x)| ≤ B := by
  obtain ⟨g, c, q, gg⟩ := h.fill oJ ap
  obtain ⟨B, B0, u⟩ := LCC15.NearF.bdd_ev (t := z) hA (fun e he => c e (by rwa [he])) gg
  refine ⟨B, B0, ?_⟩
  filter_upwards [near_off oJ ap hz, nhdsWithin_le_nhds u] with s hs b x
  rw [← q (pt s x) hs]; exact b x
/-- where it is zero again and again it is as small as one likes -/
theorem Fine.small (h : Fine J Z A f) {R : ℝ → Prop} (r : ∃ᶠ s in 𝓝[≠] z, ∀ x, R x → f (pt s x) = 0) {ε : ℝ} (hε : 0 < ε) : ∀ᶠ s in 𝓝[≠] z, ∀ x, R x → |f (pt s x)| ≤ ε := by
  obtain ⟨f0, -, u⟩ := h.unif oJ ap hA hz
  have z0 : ∀ x, R x → f0 x = 0 := fun x hx => by
    by_contra n
    have p : 0 < |f0 x| / 2 := half_pos (abs_pos.2 n)
    obtain ⟨s, a, b⟩ := (r.and_eventually (u _ p)).exists
    have := b x; rw [a x hx, zero_sub, abs_neg] at this; linarith [abs_pos.2 n]
  filter_upwards [u ε hε] with s hs x hx
  have := hs x; rwa [z0 x hx, sub_zero] at this
omit oJ ap in
/-- what has no jump and is above zero is above one number -/
theorem Cont.low (h : Cont J A f) (p : ∀ e, e 0 ∈ J → 0 < f e) : ∃ c > 0, ∀ᶠ s in 𝓝 z, ∀ x, c ≤ f (pt s x) := by
  have c0 : Continuous fun x => f (pt z x) := continuous_iff_continuousAt.2 fun x => ContinuousAt.comp (g := f) (f := pt z) (h.ca _ hz) (LCC15.pt_cont z).continuousAt
  obtain ⟨m, m0, hm⟩ := LCC15.Coer.below hA c0 (go_round h.gl z) fun x => p _ hz
  refine ⟨m / 2, half_pos m0, ?_⟩
  filter_upwards [LCC15.NearF.unif_ev (t := z) hA (fun e he => h.ca e (by rwa [he])) h.gl (m / 2) (half_pos m0)] with s hs x
  have := (abs_le.1 (hs x)).1; have := hm x; linarith
end near

/-! ### the same for the times J \ Z near z -/
/-- the times J \ Z near z -/
def by' (J Z : Set ℝ) (z : ℝ) : Filter ↥(J \ Z) := LCC15.nearJ (J \ Z) z
lemma ev (hz : z ∈ Z) {p : ℝ → Prop} (h : ∀ᶠ s in 𝓝[≠] z, p s) : ∀ᶠ i : ↥(J \ Z) in LCC15.nearJ (J \ Z) z, p i := by
  have a : ∀ᶠ i : ↥(J \ Z) in LCC15.nearJ (J \ Z) z, (i : ℝ) ∈ ({z}ᶜ : Set ℝ) → p i := tendsto_comap.eventually (eventually_nhdsWithin_iff.1 h)
  exact a.mono fun i hi => hi fun q => i.2.2 (by rw [mem_singleton_iff.1 q]; exact hz)
/-- and back -/
lemma back (oJ : IsOpen J) (ap : Apart J Z) (hz : z ∈ J) {p : ↥(J \ Z) → Prop} (h : ∀ᶠ i in LCC15.nearJ (J \ Z) z, p i) : ∀ᶠ s in 𝓝[≠] z, ∃ hs : s ∈ J \ Z, p ⟨s, hs⟩ := by
  filter_upwards [near_off oJ ap hz, nhdsWithin_le_nhds (eventually_comap.1 h)] with s hs a using ⟨hs, a ⟨s, hs⟩ rfl⟩
end Shut
end LCC19
