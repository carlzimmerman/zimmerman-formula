import LCC20_Jump
import LCC20_Statement
import LCC19_Moment
import LCC19_Grow
import LCC19_Shut
/-! ONE SIDE OF A MOMENT. At a moment of Z every field comes to a value from before and to a value from after; at any other time of J it has no jump. Both are told in one way here: along the times O, where O is all times, or the times before z, or those after it. From `Halves` follows that all that the action reads comes to a value along each side of each time of J, and that the density has one continuous slope at that value. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued spread)
open LCC10 (Shape Real3 qi up sD)

/-- the events near e at the times O -/
def At (O : Set ℝ) (e : Event) : Filter Event := 𝓝[{u : Event | u 0 ∈ O}] e
/-- the sides of the time z: before and after, if it is a moment of Z; else all around -/
def Sid (Z : Set ℝ) (z : ℝ) (O : Set ℝ) : Prop := (z ∉ Z ∧ O = univ) ∨ (z ∈ Z ∧ (O = Iio z ∨ O = Ioi z))
/-- at every event of the time z, f comes to a value along the times O -/
def Has (O : Set ℝ) (z : ℝ) {E : Type*} [TopologicalSpace E] (f : Event → E) : Prop := ∀ e : Event, e 0 = z → ∃ a, Tendsto f (At O e) (𝓝 a)

section at_
variable {O : Set ℝ} {z : ℝ} {e : Event} {E E' E'' : Type*} [TopologicalSpace E] [TopologicalSpace E'] [TopologicalSpace E'']
lemma At_le : At O e ≤ 𝓝 e := nhdsWithin_le_nhds
lemma At_univ : At univ e = 𝓝 e := by unfold At; simp
lemma time_cont : Continuous fun u : Event => u 0 := continuous_apply (0 : Fin 4)
lemma At_time : Tendsto (fun u : Event => u 0) (At O e) (𝓝[O] (e 0)) :=
  tendsto_nhdsWithin_iff.2 ⟨(time_cont.tendsto e).mono_left At_le, by unfold At; exact self_mem_nhdsWithin⟩
lemma At_ev {p : ℝ → Prop} (h : ∀ᶠ s in 𝓝[O] (e 0), p s) : ∀ᶠ u in At O e, p (u 0) := At_time.eventually h
lemma At_ne (h : (𝓝[O] (e 0)).NeBot) : (At O e).NeBot := by
  have c : Tendsto (fun s : ℝ => Function.update e 0 s) (𝓝[O] (e 0)) (At O e) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have : Continuous fun s : ℝ => Function.update e 0 s := continuous_const.update 0 continuous_id
      have h := this.tendsto (e 0); rw [Function.update_eq_self] at h
      exact h.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with s hs; show Function.update e 0 s 0 ∈ O; simpa using hs
  exact c.neBot
/-- a map that leaves the time alone and has no jump at e -/
lemma At_map {φ : Event → Event} (hφ : ContinuousAt φ e) (h0 : ∀ u, φ u 0 = u 0) : Tendsto φ (At O e) (At O (φ e)) := by
  refine tendsto_nhdsWithin_iff.2 ⟨hφ.tendsto.mono_left At_le, ?_⟩
  unfold At; filter_upwards [self_mem_nhdsWithin] with u hu; show φ u 0 ∈ O; rw [h0]; exact hu

lemma Has.map {f : Event → E} (h : Has O z f) {g : E → E'} (cg : Continuous g) : Has O z fun u => g (f u) := fun e he => by
  obtain ⟨a, ha⟩ := h e he; exact ⟨g a, (cg.tendsto a).comp ha⟩
lemma Has.prod {f : Event → E} {g : Event → E'} (h : Has O z f) (h' : Has O z g) : Has O z fun u => (f u, g u) := fun e he => by
  obtain ⟨a, ha⟩ := h e he; obtain ⟨b, hb⟩ := h' e he; exact ⟨(a, b), ha.prodMk_nhds hb⟩
lemma Has.pi {ι : Type*} {f : Event → ι → E} (h : ∀ i, Has O z fun u => f u i) : Has O z f := fun e he => by
  choose a ha using fun i => h i e he; exact ⟨a, tendsto_pi_nhds.2 ha⟩
lemma Has.two {f : Event → E} {g : Event → E'} (h : Has O z f) (h' : Has O z g) {q : E → E' → E''} (cq : Continuous fun p : E × E' => q p.1 p.2) : Has O z fun u => q (f u) (g u) := (h.prod h').map cq
lemma Has.const (c : E) : Has O z fun _ => c := fun _ _ => ⟨c, tendsto_const_nhds⟩
lemma Has.of {f : Event → E} (h : ∀ e : Event, e 0 = z → ContinuousAt f e) : Has O z f := fun e he => ⟨f e, (h e he).tendsto.mono_left At_le⟩
lemma Has.add {f g : Event → ℝ} (h : Has O z f) (h' : Has O z g) : Has O z fun u => f u + g u := h.two h' continuous_add
lemma Has.sub {f g : Event → ℝ} (h : Has O z f) (h' : Has O z g) : Has O z fun u => f u - g u := h.two h' continuous_sub
lemma Has.mul {f g : Event → ℝ} (h : Has O z f) (h' : Has O z g) : Has O z fun u => f u * g u := h.two h' continuous_mul
lemma Has.neg {f : Event → ℝ} (h : Has O z f) : Has O z fun u => -f u := h.map continuous_neg
lemma Has.sum {ι : Type*} (s : Finset ι) {f : ι → Event → ℝ} (h : ∀ i, Has O z (f i)) : Has O z fun u => ∑ i ∈ s, f i u := fun e he => by
  choose a ha using fun i => h i e he; exact ⟨_, tendsto_finsetSum s fun i _ => ha i⟩
/-- what it is elsewhere does not matter -/
lemma Has.congr {f g : Event → E} (h : Has O z f) (q : ∀ᶠ s in 𝓝[O] z, ∀ e : Event, e 0 = s → f e = g e) : Has O z g := fun e he => by
  obtain ⟨a, ha⟩ := h e he; subst he
  exact ⟨a, ha.congr' ((At_ev q).mono fun u hu => hu u rfl)⟩
lemma spot_at {v : Event → Space} (hv : ContinuousAt v e) : Tendsto (spot v) (At O e) (At O (spot v e)) := by
  refine At_map ?_ fun u => spot_time v u
  have : spot v = fun e => e + emb (v e) := funext fun e => spot_emb _ _
  rw [this]; exact continuousAt_id.add (emb.continuous.continuousAt.comp hv)
lemma Has.spot {f : Event → E} (h : Has O z f) {v : Event → Space} (hv : ∀ e : Event, e 0 = z → ContinuousAt v e) : Has O z fun u => f (spot v u) := fun e he => by
  obtain ⟨a, ha⟩ := h (LCC3.spot v e) ((spot_time v e).trans he); exact ⟨a, ha.comp (spot_at (hv e he))⟩
lemma Has.vec {f : Event → Space} (h : ∀ i, Has O z fun u => f u i) : Has O z f := (Has.pi (f := fun u i => f u i) h).map (PiLp.continuous_toLp 2 _)
end at_

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z O : Set ℝ} {A z : ℝ} {S : Story k}

/-- ALL THAT COMES TO A VALUE at the time z along the times O, for a world that is a motion at the times J -/
structure Half (w : Law) (J O : Set ℝ) (z : ℝ) (S : Story k) : Prop where
  ne : (𝓝[O] z).NeBot
  near : ∀ᶠ s in 𝓝[O] z, s ∈ J
  N : ∀ e, e 0 = z → ∃ a, 0 < a ∧ Tendsto S.N (At O e) (𝓝 a)
  dN : ∀ c, Has O z (D c S.N)
  h : ∀ e, e 0 = z → ∃ H, Real3 H ∧ Tendsto S.h (At O e) (𝓝 H)
  dh : ∀ c i j, Has O z (D c fun u => S.h u i j)
  ddh : ∀ (c d : Fin 3) i j, Has O z (D c.succ (D d.succ fun u => S.h u i j))
  bend : ∀ i j, Has O z fun u => S.bend u i j
  dbend : ∀ (c : Fin 3) i j, Has O z (D c.succ fun u => S.bend u i j)
  y : Has O z S.F.y ∧ ∀ c : Fin 3, Has O z (D c.succ S.F.y)
  nu : Has O z S.F.nu
  kap : Has O z S.F.kap
  mu : Has O z S.F.mu
  P : Has O z S.F.P
  keep : Has O z S.F.Q ∧ Has O z S.F.Z ∧ Has O z S.F.Xi
  v : ∀ j e, e 0 = z → ContinuousAt (S.F.v j) e
  dv : ∀ j i c, Has O z (D c fun u => S.F.v j u i)
  slow : ∀ j e, e 0 = z → ∃ c < 1, ∀ᶠ u in At O e, LCC13.sq (S.h (spot (S.F.v j) u)) (dash (S.F.v j) u) ≤ c * S.N (spot (S.F.v j) u) ^ 2
  thr : ∀ e, e 0 = z → ∀ m, Tendsto S.F.mu (At O e) (𝓝 m) → ContDiffAt ℝ 1 w.thr m

lemma sid_ne (h : Sid Z z O) : (𝓝[O] z).NeBot := by
  rcases h with ⟨-, rfl⟩ | ⟨-, rfl | rfl⟩
  · rw [nhdsWithin_univ]; infer_instance
  · infer_instance
  · infer_instance
lemma sid_near (oJ : IsOpen J) (ap : LCC19.Apart J Z) (hz : z ∈ J) (h : Sid Z z O) : ∀ᶠ s in 𝓝[O] z, s ∈ J \ Z := by
  rcases h with ⟨q, rfl⟩ | ⟨-, rfl | rfl⟩
  · rw [nhdsWithin_univ]; exact (LCC19.Shut.open_off oJ ap).mem_nhds ⟨hz, q⟩
  · exact nhdsWithin_mono _ (fun s (hs : s < z) => hs.ne) (LCC19.Shut.near_off oJ ap hz)
  · exact nhdsWithin_mono _ (fun s (hs : z < s) => hs.ne') (LCC19.Shut.near_off oJ ap hz)
lemma sid_ne' {p : ℝ → Prop} (h : Sid Z z O) (hz : z ∈ Z) (q : ∀ᶠ s in 𝓝[≠] z, p s) : ∀ᶠ s in 𝓝[O] z, p s := by
  rcases h with ⟨q, rfl⟩ | ⟨-, rfl | rfl⟩
  · exact absurd hz q
  · exact nhdsWithin_mono _ (fun s (hs : s < z) => hs.ne) q
  · exact nhdsWithin_mono _ (fun s (hs : z < s) => hs.ne') q
/-- a value from each side at the moments, and no jump elsewhere: a value along each side of each time -/
lemma sid_has {f : Event → ℝ} (W : Sides J Z f) (hz : z ∈ J) (h : Sid Z z O) (ca : z ∉ Z → ∀ e, e 0 = z → ContinuousAt f e) : Has O z f := by
  rcases h with ⟨q, rfl⟩ | ⟨q, rfl | rfl⟩
  · exact .of (ca q)
  · intro e he; subst he; exact (W e ⟨hz, q⟩).1
  · intro e he; subst he; exact (W e ⟨hz, q⟩).2
/-- a motion's square of the speed, as the action reads it -/
lemma sq_dash (S : Story k) (j : Fin k) (u : Event) : LCC13.sq (S.h (spot (S.F.v j) u)) (dash (S.F.v j) u) = ∑ a, ∑ b, S.h (spot (S.F.v j) u) a b * D 0 (fun z => S.F.v j z a) u * D 0 (fun z => S.F.v j z b) u := rfl

/-- WHAT `Halves` GIVES at each time of J, along each side of it -/
theorem half_of (oJ : IsOpen J) (ap : LCC19.Apart J Z) (hA : 0 < A) (hK : Stuff K A) (W : Halves w K J Z A S) (hz : z ∈ J) (hO : Sid Z z O) : Half w (J \ Z) O z S := by
  have M := W.between
  have oO := LCC19.Shut.open_off oJ ap
  have off : z ∉ Z → ∀ e : Event, e 0 = z → e 0 ∈ J \ Z := fun q e he => by rw [he]; exact ⟨hz, q⟩
  have one : ∀ {f : Event → ℝ}, Sides J Z f → (∀ e, e 0 ∈ J \ Z → ContinuousAt f e) → Has O z f := fun W c => sid_has W hz hO fun q e he => c e (off q e he)
  have sub : ∀ {e : Event}, e 0 = z → z ∈ Z → e 0 ∈ J ∩ Z := fun he q => by rw [he]; exact ⟨hz, q⟩
  have hN : Has O z S.N := one W.clock.1 fun e he => (M.N.1 e he).continuousAt
  have hN' : ∀ e, e 0 = z → ∃ a, 0 < a ∧ Tendsto S.N (At O e) (𝓝 a) := fun e he => by
    obtain ⟨a, ha⟩ := hN e he
    refine ⟨a, ?_, ha⟩
    have nb : (At O e).NeBot := At_ne (by rw [he]; exact sid_ne hO)
    by_cases q : z ∈ Z
    · obtain ⟨c, c0, hc⟩ := W.rate z ⟨hz, q⟩
      have r : ∀ᶠ u in At O e, c ≤ S.N u := (At_ev (p := fun s => ∀ e : Event, e 0 = s → c ≤ S.N e) (by rw [he]; exact sid_ne' hO q hc)).mono fun u hu => hu u rfl
      exact c0.trans_le (ge_of_tendsto ha r)
    · have c : Tendsto S.N (At O e) (𝓝 (S.N e)) := (M.N.1 e (off q e he)).continuousAt.tendsto.mono_left At_le
      rw [tendsto_nhds_unique ha c]; exact M.N.2 e (off q e he)
  have hh : ∀ e, e 0 = z → ContinuousAt S.h e ∧ Real3 (S.h e) := fun e he => by
    by_cases q : z ∈ Z
    · exact W.shape e (sub he q)
    · exact ⟨(M.h.1 e (off q e he)).continuousAt, M.h.2 e (off q e he)⟩
  have hv : ∀ j e, e 0 = z → ContinuousAt (S.F.v j) e := fun j e he => by
    by_cases q : z ∈ Z
    · exact W.places j e (sub he q)
    · exact ((M.v j).1 e (off q e he)).continuousAt
  have hmu : Has O z S.F.mu := one W.even.2.2 fun e he => (M.even.2.2 e he).continuousAt
  exact
    { ne := sid_ne hO
      near := sid_near oJ ap hz hO
      N := hN'
      dN := fun c => one (W.clock.2 c) fun e he => D_ca (M.N.1 e he) c
      h := fun e he => ⟨S.h e, (hh e he).2, (hh e he).1.tendsto.mono_left At_le⟩
      dh := fun c i j => one ((W.lengths i j).1 c) fun e he => D_ca ((M.h2 he i j).of_le (by norm_num)) c
      ddh := fun c d i j => one ((W.lengths i j).2 c d) fun e he => D_ca (LCC19.sD_c1 M he d.succ i j) c.succ
      bend := fun i j => one (W.bend i j).1 fun e he => LCC19.bend_ca M he i j
      dbend := fun c i j => one ((W.bend i j).2 c) fun e he => D_ca (LCC19.bend_c1 M he oO hA hK i j) c.succ
      y := ⟨one W.push.1.1 fun e he => (M.y e he).continuousAt, fun c => one (W.push.1.2 c) fun e he => D_ca (M.y e he) c.succ⟩
      nu := one W.even.1 fun e he => (M.even.1 e he).continuousAt
      kap := one W.even.2.1 fun e he => (M.even.2.1 e he).continuousAt
      mu := hmu
      P := Has.vec fun i => one (W.push.2 i) fun e he => (PiLp.continuous_apply 2 _ i).continuousAt.comp (M.P e he)
      keep := ⟨Has.vec fun i => one (W.keep i).1 fun e he => (PiLp.continuous_apply 2 _ i).continuousAt.comp (M.keep.1 e he).continuousAt,
        Has.vec fun i => one (W.keep i).2.1 fun e he => (PiLp.continuous_apply 2 _ i).continuousAt.comp (M.keep.2.1 e he).continuousAt,
        Has.vec fun i => one (W.keep i).2.2 fun e he => (PiLp.continuous_apply 2 _ i).continuousAt.comp (M.keep.2.2 e he).continuousAt⟩
      v := hv
      dv := fun j i c => one (W.speeds j i c) fun e he => D_ca (M.v1 he j i) c
      slow := fun j e he => by
        by_cases q : z ∈ Z
        · obtain ⟨c, c1, hc⟩ := W.slow z ⟨hz, q⟩
          exact ⟨c, c1, (At_ev (p := fun s => ∀ (j : Fin k) (e : Event), e 0 = s → LCC13.sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e) ≤ c * S.N (spot (S.F.v j) e) ^ 2) (by rw [he]; exact sid_ne' hO q hc)).mono fun u hu => hu j u rfl⟩
        · have eJ := off q e he
          have n := M.N.2 (spot (S.F.v j) e) (by rw [spot_time]; exact eJ)
          have s : LCC13.sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e) < S.N (spot (S.F.v j) e) ^ 2 := M.slow j e eJ
          have n2 := pow_pos n 2
          obtain ⟨c, c0, c1⟩ := exists_between ((div_lt_one n2).2 s)
          refine ⟨c, c1, ?_⟩
          have cs := M.spot_ca eJ j
          have cn : ContinuousAt (fun u => c * S.N (spot (S.F.v j) u) ^ 2) e := continuousAt_const.mul ((ContinuousAt.comp (g := S.N) (f := spot (S.F.v j)) (M.N.1 _ (by rw [spot_time]; exact eJ)).continuousAt cs).pow 2)
          have cq : ContinuousAt (fun u => LCC13.sq (S.h (spot (S.F.v j) u)) (dash (S.F.v j) u)) e := by
            unfold LCC13.sq
            refine tendsto_finsetSum _ fun a _ => tendsto_finsetSum _ fun b _ => ?_
            exact ((ContinuousAt.comp (g := fun z => S.h z a b) (f := spot (S.F.v j)) (M.h2 (by rw [spot_time]; exact eJ) a b).continuousAt cs).mul (M.vd eJ j a).continuousAt).mul (M.vd eJ j b).continuousAt
          exact At_le ((cq.eventually_lt cn (by rwa [div_lt_iff₀ n2] at c0)).mono fun u hu => hu.le)
      thr := fun e he m hm => by
        have nb : (At O e).NeBot := At_ne (by rw [he]; exact sid_ne hO)
        rcases hO with ⟨q, rfl⟩ | ⟨q, rfl | rfl⟩
        · have c : Tendsto S.F.mu (At univ e) (𝓝 (S.F.mu e)) := (M.even.2.2 e (off q e he)).continuousAt.tendsto.mono_left At_le
          rw [tendsto_nhds_unique hm c]; exact M.thr e (off q e he)
        · subst he; exact W.thr e ⟨hz, q⟩ m (Or.inl hm)
        · subst he; exact W.thr e ⟨hz, q⟩ m (Or.inr hm) }

/-! ### from the values along the sides to all of a bounded piece -/
lemma from_sides {Z : Set ℝ} {a : Event} {q : ℝ × Event → Prop} (h : ∀ O, Sid Z (a 0) O → ∀ᶠ p in 𝓝 (0 : ℝ) ×ˢ At O a, q p) : ∀ᶠ p in 𝓝 ((0 : ℝ), a), p.2 0 ∉ Z → q p := by
  have ev : ∀ {O : Set ℝ}, (∀ᶠ p in 𝓝 (0 : ℝ) ×ˢ At O a, q p) → ∀ᶠ p in 𝓝 ((0 : ℝ), a), p.2 0 ∈ O → q p := fun {O} h => by
    have : 𝓝 (0 : ℝ) ×ˢ At O a = 𝓝[univ ×ˢ {u : Event | u 0 ∈ O}] ((0 : ℝ), a) := by unfold At; rw [nhdsWithin_prod_eq, nhdsWithin_univ]
    rw [this, eventually_nhdsWithin_iff] at h
    exact h.mono fun p hp hO => hp ⟨mem_univ _, hO⟩
  by_cases hz : a 0 ∈ Z
  · filter_upwards [ev (h _ (Or.inr ⟨hz, Or.inl rfl⟩)), ev (h _ (Or.inr ⟨hz, Or.inr rfl⟩))] with p h1 h2 pZ
    rcases lt_trichotomy (p.2 0) (a 0) with r | r | r
    · exact h1 r
    · exact absurd (by rw [r]; exact hz) pZ
    · exact h2 r
  · exact (ev (h univ (Or.inl ⟨hz, rfl⟩))).mono fun p hp _ => hp (mem_univ _)
lemma all_near {Z : Set ℝ} {C : Set Event} (hC : IsCompact C) {q : ℝ → Event → Prop} (h : ∀ a ∈ C, ∀ O, Sid Z (a 0) O → ∀ᶠ p in 𝓝 (0 : ℝ) ×ˢ At O a, q p.1 p.2) : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ e ∈ C, e 0 ∉ Z → q s e :=
  hC.eventually_forall_of_forall_eventually (x₀ := (0 : ℝ)) (P := fun s e => e 0 ∉ Z → q s e) fun a ha => from_sides (h a ha)
/-- `varyX`, side by side -/
theorem varyS {Q : Type*} [NormedAddCommGroup Q] [NormedSpace ℝ Q] {Φ : Q → ℝ} {X X' : ℝ → Event → Q} {C : Set Event} {Z : Set ℝ} (hC : IsCompact C) (fZ : Z.Finite)
    (d : ∀ e ∈ C, e 0 ∉ Z → ∀ s, HasDerivAt (fun s => X s e) (X' s e) s) (cX : ∀ s, ∀ e ∈ C, e 0 ∉ Z → ContinuousAt (X s) e) (cX' : ∀ e ∈ C, e 0 ∉ Z → ContinuousAt (X' 0) e)
    (l : ∀ a ∈ C, ∀ O, Sid Z (a 0) O → ∃ x x', ContDiffAt ℝ 1 Φ x ∧ Tendsto (fun p : ℝ × Event => (X p.1 p.2, X' p.1 p.2)) (𝓝 0 ×ˢ At O a) (𝓝 (x, x'))) :
    IntegrableOn (fun e => fderiv ℝ Φ (X 0 e) (X' 0 e)) C ∧ HasDerivAt (fun s => ∫ e in C, (Φ (X s e) - Φ (X 0 e))) (∫ e in C, fderiv ℝ Φ (X 0 e) (X' 0 e)) 0 := by
  refine varyX hC fZ d cX cX' (fun a ha hz => ?_) (fun a ha hz => l a ha (Iio (a 0)) (Or.inr ⟨hz, Or.inl rfl⟩)) fun a ha hz => l a ha (Ioi (a 0)) (Or.inr ⟨hz, Or.inr rfl⟩)
  have := l a ha univ (Or.inl ⟨hz, rfl⟩); rwa [At_univ] at this
/-- in a bounded piece of the times J there are finitely many moments -/
lemma apart_fin (ap : LCC19.Apart J Z) {I : Set ℝ} (cI : IsCompact I) (IJ : I ⊆ J) : (Z ∩ I).Finite := by
  refine cI.induction_on (p := fun I => (Z ∩ I).Finite) (by simp) (fun s t st h => h.subset (inter_subset_inter_right _ st)) (fun s t hs ht => by rw [inter_union_distrib_left]; exact hs.union ht) fun x hx => ?_
  obtain ⟨U, hU, q⟩ := (eventually_nhdsWithin_iff.1 (ap x (IJ hx))).exists_mem
  refine ⟨U, mem_nhdsWithin_of_mem_nhds hU, (finite_singleton x).subset fun u hu => ?_⟩
  by_contra n; exact q u hu.2 n hu.1

end LCC20
