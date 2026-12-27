import LCC19_Cross
import LCC19_p18Course
import LCC19_Acts
/-! Y1 AND Y2. The times around which two worlds are in one state are open and closed among the times of J: from a time that is no moment of Z one goes on by `later` (X1's own step), from a moment of Z by `cross`. So they are all times of J. At the moments themselves the rest follows because the fields have no jump there. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC1 LCC2 LCC3 LCC13
open LCC10 (mix)
open LCC15 (pt Carried Within Look One)
open LCC18 (Sheets)
open LCC15.Ends (at_self at_cont)
namespace Shut
/-- the same places at the time s -/
local notation "at'" => LCC15.Ends.at_time
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z : Set ℝ} {A B z : ℝ} {S S' : Story k}
/-- what comes to f e and to g e from the times next to e's own, and is there the same again and again -/
lemma meet {E : Type*} [TopologicalSpace E] [T2Space E] {f g : Event → E} {e : Event} (cf : ContinuousAt f e) (cg : ContinuousAt g e) (h : ∃ᶠ s in 𝓝[≠] (e 0), f (at' e s) = g (at' e s)) : f e = g e := by
  have a : Tendsto (at' e) (𝓝[≠] (e 0)) (𝓝 e) := by
    have := (at_cont e).tendsto (e 0); rw [at_self] at this; exact this.mono_left nhdsWithin_le_nhds
  exact tendsto_nhds_unique_of_frequently_eq (cf.tendsto.comp a) (cg.tendsto.comp a) h
namespace Flat
variable (H : Flat w K J Z A S) (H' : Flat w K J Z A S')
include H H'
/-- ONE STATE AT ALL TIMES THAT ARE NO MOMENTS OF Z -/
theorem look_off (cJ : IsPreconnected J) {t : ℝ} (ht : t ∈ J \ Z) (hC : Carried K B) (thr : ∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) (L : Look K t S S') (pc : ∀ s ∈ J \ Z, Pace A s S S')
    (W : ∀ s ∈ J \ Z, Within w K A s S) (I : ∀ s ∈ J ∩ Z, Inside w K A s S) : ∀ s ∈ J \ Z, Look K s S S' := by
  let G : Set ℝ := {s | ∀ᶠ v in 𝓝 s, v ∈ J \ Z → Look K v S S'}
  have oG : IsOpen G := isOpen_iff_mem_nhds.2 fun s hs => eventually_eventually_nhds.2 hs
  have step : ∀ s ∈ J \ Z, Look K s S S' → s ∈ G := fun s hs l => (later H.U hs H.hA H.hK hC (fun e he => thr e he.1) H.M H'.M H.F' H'.F' l pc W).mono fun v h _ => h
  have a : J ⊆ G := by
    refine cJ.subset_of_closure_inter_subset oG ⟨t, ht.1, step t ht L⟩ ?_
    rintro s ⟨c, hs⟩
    by_cases hz : s ∈ Z
    · by_cases sG : s ∈ G
      · exact sG
      have fr : ∃ᶠ v in 𝓝[≠] s, Look K v S S' := fun n => by
        have b := eventually_nhdsWithin_iff.1 (n.and (near_off H.oJ H.ap hs))
        obtain ⟨v, hv, vG⟩ := mem_closure_iff_nhds.1 c _ b
        have ne : v ≠ s := fun q => sG (by rwa [← q])
        obtain ⟨h1, h2⟩ := hv ne
        exact h1 (vG.self_of_nhds h2)
      have x := H.cross H' ⟨hs, hz⟩ hC (thr (pt s 0) hs) fr pc W (I s ⟨hs, hz⟩)
      exact (eventually_nhdsWithin_iff.1 x).mono fun v h hv => h fun q => hv.2 (by rw [q]; exact hz)
    · refine step s ⟨hs, hz⟩ (Ends.look_closed H.M H'.M (T := {v | v ∈ J \ Z ∧ Look K v S S'}) (fun v h => h.2) ⟨hs, hz⟩ ?_)
      refine mem_closure_iff_nhds.2 fun O hO => ?_
      obtain ⟨v, ⟨h1, h2⟩, vG⟩ := mem_closure_iff_nhds.1 c (O ∩ (J \ Z)) (inter_mem hO (H.U.mem_nhds ⟨hs, hz⟩))
      exact ⟨v, h1, h2, vG.self_of_nhds h2⟩
  exact fun s hs => (a hs.1).self_of_nhds hs
omit H H' in
/-- how large the flux is, and where the push sets in, have no jump at a moment of Z -/
lemma acts_ca' (P : Joined w K J Z A S) {e : Event} (he : e 0 ∈ J) (thr : ContDiffAt ℝ 2 w.thr (S.F.mu e)) (h : Acts w S e) : ∀ᶠ s in 𝓝 (e 0), Acts w S (at' e s) := by
  have ck := at_cont e
  have a : Tendsto (at' e) (𝓝 (e 0)) (𝓝 e) := by have := ck.tendsto (e 0); rwa [at_self] at this
  have cp : ContinuousAt S.p e := by
    unfold Story.p
    refine ContinuousAt.sqrt (tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => ?_)
    have q : ∀ i, ContinuousAt (fun z => S.F.P z i) e := fun i => (PiLp.continuous_apply 2 _ i).continuousAt.comp (cPall P he)
    exact (((ch P i j).ca e he).mul (q i)).mul (q j)
  have cd : ContinuousAt (fun z => LCC9.door (w.par (S.F.mu z))) e := by
    have t : ContinuousAt (fun z => w.thr (S.F.mu z)) e := ContinuousAt.comp (g := w.thr) (f := S.F.mu) thr.continuousAt ((cmu P).ca e he)
    exact (continuousAt_const.mul t).div_const _
  have l : ∀ z, len (S.F.g z) (S.F.P z) = S.p z := fun z => len_p P.between
  unfold Acts at h ⊢; simp only [l] at h ⊢
  exact a.eventually (cd.eventually_lt cp h)
omit H H' in
lemma acts_ca (P : Joined w K J Z A S) (thr : ∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) {e : Event} (he : e 0 ∈ J) (h : Acts w S e) : ∀ᶠ s in 𝓝 (e 0), Acts w S (at' e s) := acts_ca' P he (thr e he) h
/-- WHAT IS ONE BETWEEN THE MOMENTS MEETS AT THEM -/
theorem meet_at (hz : z ∈ J ∩ Z) (thr : ∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) (O : ∀ s ∈ J \ Z, One w K s S S') :
    Meet w K z S S' ∧ ∀ e, e 0 = z → (Acts w S e ∨ Acts w S' e → S'.F.P e = S.F.P e) := by
  have near : ∀ᶠ s in 𝓝[≠] z, One w K s S S' := (near_off H.oJ H.ap hz.1).mono O
  have all : ∀ {E : Type} [TopologicalSpace E] [T2Space E] {f g : Event → E} {e : Event}, e 0 = z → ContinuousAt f e → ContinuousAt g e → (∀ s, One w K s S S' → f (at' e s) = g (at' e s)) → f e = g e := fun he cf cg h =>
    meet cf cg (by rw [he]; exact (near.mono h).frequently)
  have mu' : ∀ e, e 0 = z → S'.F.mu e = S.F.mu e := fun e he => all he ((cmu H'.j).ca e (by rw [he]; exact hz.1)) ((cmu H.j).ca e (by rw [he]; exact hz.1)) fun s o => (o.told.even _ rfl).2.2
  have flux : ∀ e, e 0 = z → (Acts w S e ∨ Acts w S' e → S'.F.P e = S.F.P e) := fun e he h => by
    have eJ : e 0 ∈ J := by rw [he]; exact hz.1
    refine meet (cPall H'.j eJ) (cPall H.j eJ) ?_
    rw [he]
    have ac : ∀ᶠ s in 𝓝[≠] z, Acts w S (at' e s) := by
      rcases h with h | h
      · have := acts_ca H.j thr eJ h; rw [he] at this; exact nhdsWithin_le_nhds this
      · have thr' : ContDiffAt ℝ 2 w.thr (S'.F.mu e) := by rw [mu' e he]; exact thr e eJ
        have := acts_ca' H'.j eJ thr' h; rw [he] at this
        filter_upwards [nhdsWithin_le_nhds this, near_off H.oJ H.ap hz.1] with s h hs
        exact (acts_same H.U hs H.hA H.hK H.M H'.M (O s hs) rfl).1 h
    exact ((ac.and near).mono fun s h => h.2.told.flux _ rfl h.1).frequently
  refine ⟨⟨fun e he => ?_, fun j e he m => ?_, fun j e he m => ?_, ⟨fun e he => ?_, fun e he => ?_, fun e he h => flux e he (.inl h), fun e he => ⟨?_, ?_, mu' e he⟩⟩⟩, flux⟩
  all_goals have eJ : e 0 ∈ J := by rw [he]; exact hz.1
  · exact all he (ch_all H'.j eJ) (ch_all H.j eJ) fun s o => o.look.shape _ rfl
  · exact all he (v_c1 H'.j j eJ).continuousAt (v_c1 H.j j eJ).continuousAt fun s o => o.look.spots j _ rfl m
  · exact all he (continuousAt_pi.2 fun i => (cspeed H'.j j i).ca e eJ) (continuousAt_pi.2 fun i => (cspeed H.j j i).ca e eJ) fun s o => o.look.speed j _ rfl m
  · exact all he ((cN H'.j).ca e eJ) ((cN H.j).ca e eJ) fun s o => o.told.clock _ rfl
  · exact all he ((cy H'.j).ca e eJ) ((cy H.j).ca e eJ) fun s o => o.told.push _ rfl
  · exact all he ((cnu H'.j).ca e eJ) ((cnu H.j).ca e eJ) fun s o => (o.told.even _ rfl).1
  · exact all he ((ckap H'.j).ca e eJ) ((ckap H.j).ca e eJ) fun s o => (o.told.even _ rfl).2.1
end Flat
end Shut
open Shut
/-- Y1 and Y2 in one -/
theorem y12 {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z : Set ℝ} {A B t : ℝ} {S S' : Story k} (oJ : IsOpen J) (cJ : IsPreconnected J) (ap : Apart J Z) (ht : t ∈ J \ Z) (hA : 0 < A) (hK : Stuff K A) (hC : Carried K B)
    (thr : ∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) (P : Passes w K J Z A S) (P' : Passes w K J Z A S') (F : Sheets K J S) (F' : Sheets K J S') (L : Look K t S S') (pc : ∀ s ∈ J \ Z, Pace A s S S')
    (W : ∀ s ∈ J \ Z, Within w K A s S) (I : ∀ s ∈ J ∩ Z, Inside w K A s S) : ((∀ s ∈ J \ Z, One w K s S S') ∧ ∀ s ∈ J ∩ Z, Meet w K s S S') ∧ ∀ e, e 0 ∈ J → (Acts w S' e ↔ Acts w S e) := by
  have H : Shut.Flat w K J Z A S := ⟨oJ, ap, hA, hK, P, F⟩
  have H' : Shut.Flat w K J Z A S' := ⟨oJ, ap, hA, hK, P', F'⟩
  have a := H.look_off H' cJ ht hC thr L pc W I
  have O : ∀ s ∈ J \ Z, One w K s S S' := fun s hs => by
    have b := look_told H.U hs hA hK hC H.M H'.M (pc s hs) (W s hs) (a s hs)
    exact ⟨a s hs, b.1, b.2⟩
  refine ⟨⟨O, fun s hs => (H.meet_at H' hs thr O).1⟩, fun e he => ?_⟩
  by_cases hz : e 0 ∈ Z
  · obtain ⟨m, f⟩ := H.meet_at H' ⟨he, hz⟩ thr O
    have q : S'.F.P e = S.F.P e → (Acts w S' e ↔ Acts w S e) := fun p => by
      unfold Acts
      rw [p, (m.told.even e rfl).2.2, H.M.told e, H'.M.told e, m.told.clock e rfl, m.shape e rfl]
    exact ⟨fun h => (q (f e rfl (.inr h))).1 h, fun h => (q (f e rfl (.inl h))).2 h⟩
  · exact acts_same H.U ⟨he, hz⟩ hA hK H.M H'.M (O _ ⟨he, hz⟩) rfl
theorem y1 : Y1 := fun _ _ _ _ _ _ _ _ _ _ oJ cJ ap ht hA hK hC thr P P' F F' L pc W I => (y12 oJ cJ ap ht hA hK hC thr P P' F F' L pc W I).1
theorem y2 : Y2 := fun _ _ _ _ _ _ _ _ _ _ oJ cJ ap ht hA hK hC thr P P' F F' L pc W I => (y12 oJ cJ ap ht hA hK hC thr P P' F F' L pc W I).2
end LCC19
