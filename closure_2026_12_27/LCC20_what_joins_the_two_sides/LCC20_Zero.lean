import LCC20_Pass
import LCC19_ShutY0
/-! R0. The class of worlds made of pieces holds the motions of LCC19's first set; to the moments of such a world one may add others; it is such a world on every shorter stretch of times. At an added moment nothing jumps, so there the values from before and from after are the values themselves. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube door)
open LCC10 (Shape Real3 mix qi up sD)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {I J Z Z' O : Set ℝ} {A z : ℝ} {S : Story k}

/-- `Steady` asks for `Firm` -/
lemma firm_of {T : Set ℝ} {F : World k} {L : Event → Space} (st : LCC12.Steady w K T F L) : Firm w K T F L := ⟨fun X sX _ hX => st.metric X sX hX, fun j V hV => st.v j V hV⟩
/-- a value all around is a value from each side -/
lemma more_sides {f : Event → ℝ} (W : Sides J Z f) (H : ∀ z ∈ J \ Z, Has univ z f) : Sides J (Z ∪ Z') f := fun e he => by
  by_cases h : e 0 ∈ Z
  · exact W e ⟨he.1, h⟩
  · obtain ⟨a, ha⟩ := H _ ⟨he.1, h⟩ e rfl
    rw [At_univ] at ha
    exact ⟨⟨a, ha.mono_left nhdsWithin_le_nhds⟩, a, ha.mono_left nhdsWithin_le_nhds⟩
lemma sides_mono (h : I ⊆ J) {f : Event → ℝ} (s : Sides J Z f) : Sides I Z f := fun e he => s e ⟨h he.1, he.2⟩
section add
variable (oJ : IsOpen J) (ap : LCC19.Apart J Z) (hA : 0 < A) (hK : Stuff K A) (W : Halves w K J Z A S)
include oJ ap hA hK W
/-- TO THE MOMENTS OF A WORLD MADE OF PIECES ONE MAY ADD OTHERS -/
theorem add_moments : Halves w K J (Z ∪ Z') A S := by
  have M := W.between
  have H := fun {z : ℝ} (hz : z ∈ J \ Z) => half_of oJ ap hA hK W hz.1 (O := univ) (Or.inl ⟨hz.2, rfl⟩)
  have sm : J \ (Z ∪ Z') ⊆ J \ Z := fun s h => ⟨h.1, fun a => h.2 (.inl a)⟩
  have ne : ∀ {z : ℝ}, 𝓝[≠] z ≤ 𝓝[univ] z := fun {z} => nhdsWithin_mono _ (subset_univ _)
  have pr : ∀ i : Fin 3, Continuous fun x : Space => x i := fun i => PiLp.continuous_apply 2 _ i
  exact
  { between := LCC19.Relabel.motion_mono sm M
    shape := fun e he => by
      by_cases h : e 0 ∈ Z
      · exact W.shape e ⟨he.1, h⟩
      · exact ⟨(M.h.1 e ⟨he.1, h⟩).continuousAt, M.h.2 e ⟨he.1, h⟩⟩
    places := fun j e he => by
      by_cases h : e 0 ∈ Z
      · exact W.places j e ⟨he.1, h⟩
      · exact ((M.v j).1 e ⟨he.1, h⟩).continuousAt
    clock := ⟨more_sides W.clock.1 fun z hz => (H hz).Nh, fun c => more_sides (W.clock.2 c) fun z hz => (H hz).dN c⟩
    lengths := fun i j => ⟨fun c => more_sides ((W.lengths i j).1 c) fun z hz => (H hz).dh c i j, fun c d => more_sides ((W.lengths i j).2 c d) fun z hz => (H hz).ddh c d i j⟩
    bend := fun i j => ⟨more_sides (W.bend i j).1 fun z hz => (H hz).bend i j, fun c => more_sides ((W.bend i j).2 c) fun z hz => (H hz).dbend c i j⟩
    push := ⟨⟨more_sides W.push.1.1 fun z hz => (H hz).y.1, fun c => more_sides (W.push.1.2 c) fun z hz => (H hz).y.2 c⟩, fun i => more_sides (W.push.2 i) fun z hz => (H hz).P.map (pr i)⟩
    even := ⟨more_sides W.even.1 fun z hz => (H hz).nu, more_sides W.even.2.1 fun z hz => (H hz).kap, more_sides W.even.2.2 fun z hz => (H hz).mu⟩
    keep := fun i => ⟨more_sides (W.keep i).1 fun z hz => (H hz).keep.1.map (pr i), more_sides (W.keep i).2.1 fun z hz => (H hz).keep.2.1.map (pr i), more_sides (W.keep i).2.2 fun z hz => (H hz).keep.2.2.map (pr i)⟩
    speeds := fun j i c => more_sides (W.speeds j i c) fun z hz => (H hz).dv j i c
    rate := fun z hz => by
      by_cases h : z ∈ Z
      · exact W.rate z ⟨hz.1, h⟩
      obtain ⟨c, c1, hc⟩ := some_slice hA (z := z) (O := univ) (p := fun c e => 1 - c ≤ S.N e) (fun c c' e l (q : 1 - c ≤ S.N e) => by show 1 - c' ≤ S.N e; linarith) (fun c => M.glued.1.map fun r => (1 - c ≤ r : Prop)) fun e he => by
        obtain ⟨a, a0, ha⟩ := (H ⟨hz.1, h⟩).N e he
        exact ⟨1 - a / 2, by linarith, (ha.eventually (lt_mem_nhds (show a / 2 < a by linarith))).mono fun u hu => by show 1 - (1 - a / 2) ≤ S.N u; linarith⟩
      exact ⟨1 - c, by linarith, ne hc⟩
    slow := fun z hz => by
      by_cases h : z ∈ Z
      · exact W.slow z ⟨hz.1, h⟩
      have key : ∀ j : Fin k, ∃ c < 1, ∀ᶠ s in 𝓝[univ] z, ∀ e : Event, e 0 = s → LCC13.sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e) ≤ c * S.N (spot (S.F.v j) e) ^ 2 := fun j => by
        have gv := M.glue_v j
        have gd : Glued A (dash (S.F.v j)) := fun e i => by ext a; exact ((gv.map fun v => v a).D 0) e i
        refine some_slice hA (p := fun c e => LCC13.sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e) ≤ c * S.N (spot (S.F.v j) e) ^ 2) (fun c c' e l q => le_trans q (mul_le_mul_of_nonneg_right l (sq_nonneg _))) (fun c => ?_) fun e he => (H ⟨hz.1, h⟩).slow j e he
        exact ((LCC13.Glued_spot gv M.glued.2.1).pair gd fun h v => LCC13.sq h v).pair (LCC13.Glued_spot gv M.glued.1) fun s n => (s ≤ c * n ^ 2 : Prop)
      choose c c1 hc using key
      have up : ∀ᶠ b in 𝓝[<] (1 : ℝ), ∀ j, c j ≤ b := eventually_all.2 fun j => mem_of_superset (Ioo_mem_nhdsLT (c1 j)) fun b hb => hb.1.le
      obtain ⟨b, hb, b1⟩ := (up.and self_mem_nhdsWithin).exists
      refine ⟨b, b1, ne (Filter.Eventually.mono (eventually_all.2 hc) fun s hs j e he => (hs j e he).trans (mul_le_mul_of_nonneg_right (hb j) (sq_nonneg _)))⟩
    thr := fun e he m hm => by
      by_cases h : e 0 ∈ Z
      · exact W.thr e ⟨he.1, h⟩ m hm
      have c : ContinuousAt S.F.mu e := (M.even.2.2 e ⟨he.1, h⟩).continuousAt
      have q : m = S.F.mu e := by
        rcases hm with hm | hm
        · have nb : (𝓝[{u : Event | u 0 < e 0}] e).NeBot := At_ne (O := Iio (e 0)) inferInstance
          exact tendsto_nhds_unique hm (c.tendsto.mono_left nhdsWithin_le_nhds)
        · have nb : (𝓝[{u : Event | e 0 < u 0}] e).NeBot := At_ne (O := Ioi (e 0)) inferInstance
          exact tendsto_nhds_unique hm (c.tendsto.mono_left nhdsWithin_le_nhds)
      rw [q]; exact M.thr e ⟨he.1, h⟩ }
/-- the names stay in order -/
theorem add_names (nm : Names w K J Z A S) : Names w K J (Z ∪ Z') A S := by
  have M := W.between
  have H := fun {z : ℝ} (hz : z ∈ J \ Z) => half_of oJ ap hA hK W hz.1 (O := univ) (Or.inl ⟨hz.2, rfl⟩)
  have cP : ∀ {e : Event}, e 0 ∈ J \ Z → ∀ i, ContinuousAt (fun u => S.F.P u i) e := fun he i => (PiLp.continuous_apply 2 _ i).continuousAt.comp (M.P _ he)
  exact
  { now := fun e he => by
      by_cases h : e 0 ∈ Z
      · exact nm.now e ⟨he.1, h⟩
      have hJ : e 0 ∈ J \ Z := ⟨he.1, h⟩
      have le : ∀ {f : Event → ℝ}, ContinuousAt f e → Before f e (f e) := fun c => c.tendsto.mono_left nhdsWithin_le_nhds
      exact ⟨le (M.N.1 e hJ).continuousAt, le (M.y e hJ).continuousAt, fun i => le (cP hJ i), le (M.even.1 e hJ).continuousAt, le (M.even.2.1 e hJ).continuousAt, le (M.even.2.2 e hJ).continuousAt⟩
    paced := fun z hz => by
      by_cases h : z ∈ Z
      · exact nm.paced z ⟨hz.1, h⟩
      have a := pace_lim M (H ⟨hz.1, h⟩)
      rw [nhdsWithin_univ] at a; exact continuousAt_of_tendsto_nhds a
    still := fun e he p hp d d' => by
      by_cases h : e 0 ∈ Z
      · exact nm.still e ⟨he.1, h⟩ p hp d d'
      have nb : (𝓝[{u : Event | e 0 < u 0}] e).NeBot := At_ne (O := Ioi (e 0)) inferInstance
      ext i; exact tendsto_nhds_unique (hp i) ((cP ⟨he.1, h⟩ i).tendsto.mono_left nhdsWithin_le_nhds)
    idle := fun j e he m i => by
      by_cases h : e 0 ∈ Z
      · exact nm.idle j e ⟨he.1, h⟩ m i
      have c := D_ca (M.v1 (e := e) ⟨he.1, h⟩ j i) 0
      exact ⟨_, c.tendsto.mono_left nhdsWithin_le_nhds, c.tendsto.mono_left nhdsWithin_le_nhds⟩ }
end add
/-- a motion is made of one piece -/
lemma none_halves (M : LCC19.Motion w K J A S) : Halves w K J ∅ A S where
  between := LCC19.Relabel.motion_mono sdiff_subset M
  shape _ he := he.2.elim
  places _ _ he := he.2.elim
  clock := ⟨fun _ he => he.2.elim, fun _ _ he => he.2.elim⟩
  lengths _ _ := ⟨fun _ _ he => he.2.elim, fun _ _ _ he => he.2.elim⟩
  bend _ _ := ⟨fun _ he => he.2.elim, fun _ _ he => he.2.elim⟩
  push := ⟨⟨fun _ he => he.2.elim, fun _ _ he => he.2.elim⟩, fun _ _ he => he.2.elim⟩
  even := ⟨fun _ he => he.2.elim, fun _ he => he.2.elim, fun _ he => he.2.elim⟩
  keep _ := ⟨fun _ he => he.2.elim, fun _ he => he.2.elim, fun _ he => he.2.elim⟩
  speeds _ _ _ _ he := he.2.elim
  rate _ hz := hz.2.elim
  slow _ hz := hz.2.elim
  thr _ he := he.2.elim
lemma none_names : Names w K J ∅ A S := ⟨fun _ he => he.2.elim, fun _ hz => hz.2.elim, fun _ he => he.2.elim, fun _ _ he => he.2.elim⟩
/-- on a shorter stretch of times -/
lemma halves_mono (h : I ⊆ J) (W : Halves w K J Z A S) : Halves w K I Z A S where
  between := LCC19.Relabel.motion_mono (sdiff_subset_sdiff_left h) W.between
  shape e he := W.shape e ⟨h he.1, he.2⟩
  places j e he := W.places j e ⟨h he.1, he.2⟩
  clock := ⟨sides_mono h W.clock.1, fun c => sides_mono h (W.clock.2 c)⟩
  lengths i j := ⟨fun c => sides_mono h ((W.lengths i j).1 c), fun c d => sides_mono h ((W.lengths i j).2 c d)⟩
  bend i j := ⟨sides_mono h (W.bend i j).1, fun c => sides_mono h ((W.bend i j).2 c)⟩
  push := ⟨⟨sides_mono h W.push.1.1, fun c => sides_mono h (W.push.1.2 c)⟩, fun i => sides_mono h (W.push.2 i)⟩
  even := ⟨sides_mono h W.even.1, sides_mono h W.even.2.1, sides_mono h W.even.2.2⟩
  keep i := ⟨sides_mono h (W.keep i).1, sides_mono h (W.keep i).2.1, sides_mono h (W.keep i).2.2⟩
  speeds j i c := sides_mono h (W.speeds j i c)
  rate z hz := W.rate z ⟨h hz.1, hz.2⟩
  slow z hz := W.slow z ⟨h hz.1, hz.2⟩
  thr e he := W.thr e ⟨h he.1, he.2⟩
lemma names_mono (h : I ⊆ J) (nm : Names w K J Z A S) : Names w K I Z A S :=
  ⟨fun e he => nm.now e ⟨h he.1, he.2⟩, fun z hz => nm.paced z ⟨h hz.1, hz.2⟩, fun e he => nm.still e ⟨h he.1, he.2⟩, fun j e he => nm.idle j e ⟨h he.1, he.2⟩⟩
lemma firm_mono (h : I ⊆ J) {F : World k} {L : Event → Space} (st : Firm w K J F L) : Firm w K I F L :=
  ⟨fun X sX z hX => st.lengths X sX z fun a b => LCC19.Whole.bump_mono h (hX a b), fun j V hV => st.places j V (LCC19.Whole.bump_mono h hV)⟩
theorem r0 : R0 := ⟨fun k w K J Z A S oJ ap hA hK => ⟨fun M => by
    have a := add_moments (Z' := Z) oJ (Z := ∅) (fun _ _ => .of_forall fun _ => notMem_empty _) hA hK (none_halves M)
    have b := add_names (Z' := Z) oJ (Z := ∅) (fun _ _ => .of_forall fun _ => notMem_empty _) hA hK (none_halves M) none_names
    rw [empty_union] at a b; exact ⟨a, b⟩, fun _ _ W => ⟨add_moments oJ ap hA hK W, add_names oJ ap hA hK W⟩⟩, fun _ _ _ _ _ _ st => firm_of st⟩
end LCC20
#print axioms LCC20.r0
