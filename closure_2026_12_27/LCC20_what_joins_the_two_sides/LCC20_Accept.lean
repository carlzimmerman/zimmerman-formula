import LCC20_Asks
/-! THE WAY BACK (towards R1). If the pairs of the metric and of the places do not jump at the moments, the action that is stationary between them is stationary at all times. The moments in the times of a change are finitely many; they are taken one after another. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC19.Whole LCC19.Cut
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (spread Glued)
open LCC10 (Shape Real3 mix qi up)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z O : Set ℝ} {A z : ℝ} {S : Story k}

/-- THE PAIRS DO NOT JUMP: what the action pairs with a change of the metric that is the same on both sides of a moment, and with a change of places -/
structure Pairs (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (S : Story k) : Prop where
  metric : ∀ z ∈ J ∩ Z, ∀ X : Chg, (∀ a b, X.1 a b = X.1 b a) → ∀ e : Event, e 0 = z → val (Ioi z) (cov w S X) e = val (Iio z) (cov w S X) e
  places : ∀ z ∈ J ∩ Z, ∀ (j : Fin k) (i : Fin 3) (e : Event), e 0 = z → val (Ioi z) (mo K S j i) e = val (Iio z) (mo K S j i) e

section ask
variable (oJ : IsOpen J) (ap : LCC19.Apart J Z) (hA : 0 < A) (hK : Stuff K A) (W : Halves w K J Z A S)
include ap in
/-- the moments in the times of a change -/
lemma few {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {g : Event → E} (hg : LCC3.Bump J g) : ∃ T : Set ℝ, T.Finite ∧ T ⊆ J ∩ Z ∧ ∀ e ∈ tsupport g, e 0 ∈ Z → e 0 ∈ T := by
  let I : Set ℝ := (fun e : Event => e 0) '' tsupport g
  have cI : IsCompact I := hg.2.1.isCompact.image (continuous_apply 0)
  have IJ : I ⊆ J := by rintro _ ⟨e, h, rfl⟩; exact hg.2.2 e h
  exact ⟨Z ∩ I, apart_fin ap cI IJ, fun t ht => ⟨IJ ht.2, ht.1⟩, fun e he hZ => ⟨hZ, e, he, rfl⟩⟩
include oJ ap hA hK W
/-- ALL MOMENTS, for changes of one kind -/
theorem kind_all {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {p : E → Chg} (cp : ContDiff ℝ ∞ p) (sp : ∀ (r : ℝ) x, p (r • x) = r • p x)
    {F : (Event → E) → ℝ → World k} {L : (Event → E) → ℝ → Event → Space} (hF : ∀ g s, F g s = chF S.F (fun e => p (g e)) s) (hL : ∀ g s, L g s = chL S.l (fun e => p (g e)) s)
    {G : (Event → E) → Prop} (Gc : ∀ g z n, G g → G fun e => chi z n e • g e)
    (st : ∀ g, G g → LCC3.Bump (J \ Z) g → HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l (F g s) (L g s)) 0 0)
    (q : ∀ g, G g → ∀ z ∈ J ∩ Z, ∀ e : Event, e 0 = z → val (Ioi z) (cov w S (p (g e))) e = val (Iio z) (cov w S (p (g e))) e)
    {g : Event → E} (Gg : G g) (hg : LCC3.Bump J g) : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l (F g s) (L g s)) 0 0 := by
  have p0 : p 0 = 0 := by have := sp 0 0; rwa [zero_smul, zero_smul] at this
  have fst : ∀ g, LCC3.Bump J g → HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l (F g s) (L g s)) (∫ e, Ia w K S (fun e => p (g e)) e) 0 := fun g hg => by
    have a := (first_all' oJ ap hA hK W (bump_map cp p0 hg)).2
    simp only [hF, hL]; exact a
  have key : ∀ T : Set ℝ, T.Finite → T ⊆ J ∩ Z → ∀ g, G g → LCC3.Bump J g → (∀ e ∈ tsupport g, e 0 ∈ Z → e 0 ∈ T) → ∫ e, Ia w K S (fun e => p (g e)) e = 0 := by
    intro T fT
    induction T, fT using Set.Finite.induction_on with
    | empty =>
      intro _ g Gg hg h
      have b : LCC3.Bump (J \ Z) g := ⟨hg.1, hg.2.1, fun e he => ⟨hg.2.2 e he, fun q => (h e he q).elim⟩⟩
      exact (fst g hg).unique (st g Gg b)
    | @insert a T _ fT ih =>
      intro sT g Gg hg h
      have ha := sT (mem_insert a T)
      have cutz : ∀ n : ℕ, ∫ e, Ia w K S (fun e => chi a n e • p (g e)) e = 0 := fun n => by
        have c := cut_bump hg a n
        have r := ih (fun t ht => sT (mem_insert_of_mem a ht)) _ (Gc g a n Gg) (bump_mono sdiff_subset c) fun e he hZ => by
          have i := h e (tsupport_smul_subset_right (chi a n) g he) hZ
          exact i.resolve_left fun q => (c.2.2 e he).2 q
        simp only [sp] at r; exact r
      exact back_all oJ ap hA hK W (bump_map cp p0 hg) ha cutz (q g Gg a ha)
  obtain ⟨T, fT, sT, hT⟩ := few ap hg
  have a := fst g hg
  rwa [key T fT sT g Gg hg hT] at a
/-- the same for the places of one kind of matter -/
theorem kind_v (j : Fin k) (q : ∀ z ∈ J ∩ Z, ∀ i, ∀ e : Event, e 0 = z → val (Ioi z) (mo K S j i) e = val (Iio z) (mo K S j i) e)
    (st : ∀ V : Event → Space, LCC3.Bump (J \ Z) V → HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l { S.F with v := Function.update S.F.v j fun e => S.F.v j e + s • V e } S.l) 0 0)
    {V : Event → Space} (hV : LCC3.Bump J V) : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l { S.F with v := Function.update S.F.v j fun e => S.F.v j e + s • V e } S.l) 0 0 := by
  have key : ∀ T : Set ℝ, T.Finite → T ⊆ J ∩ Z → ∀ V : Event → Space, LCC3.Bump J V → (∀ e ∈ tsupport V, e 0 ∈ Z → e 0 ∈ T) → ∫ e, Iv K S j V e = 0 := by
    intro T fT
    induction T, fT using Set.Finite.induction_on with
    | empty =>
      intro _ V hV h
      have b : LCC3.Bump (J \ Z) V := ⟨hV.1, hV.2.1, fun e he => ⟨hV.2.2 e he, fun q => (h e he q).elim⟩⟩
      exact neg_eq_zero.1 (((first_v' oJ ap hA hK W hV j).2).unique (st V b))
    | @insert a T _ fT ih =>
      intro sT V hV h
      have ha := sT (mem_insert a T)
      have cutz : ∀ n : ℕ, ∫ e, Iv K S j (fun e => chi a n e • V e) e = 0 := fun n => by
        have c := cut_bump hV a n
        exact ih (fun t ht => sT (mem_insert_of_mem a ht)) _ (bump_mono sdiff_subset c) fun e he hZ => by
          have i := h e (tsupport_smul_subset_right (chi a n) V he) hZ
          exact i.resolve_left fun q => (c.2.2 e he).2 q
      exact back_v oJ ap hA hK W hV j ha cutz (q a ha)
  obtain ⟨T, fT, sT, hT⟩ := few ap hV
  have a := (first_v' oJ ap hA hK W hV j).2
  rwa [key T fT sT V hV hT, neg_zero] at a

/-- IF THE PAIRS DO NOT JUMP, THE ACTION ALLOWS IT AT ALL TIMES -/
theorem accept (P : Pairs w K J Z S) : LCC12.Steady w K J S.F S.l := by
  have st := W.between.obeys
  refine ⟨fun H hs hb => ?_, fun g hg => ?_, fun g hg => ?_, fun g hg => ?_, fun g hg => ?_, fun g hg => ?_, fun g hg => ?_, fun g hg => ?_, fun g hg => ?_, fun j V hV => kind_v oJ ap hA hK W j (fun z hz i e he => P.places z hz j i e he) (fun V hV => st.v j V hV) hV, fun g hg => ?_⟩
  · refine kind_all (g := fun e => ((fun a b => H e a b) : TT)) oJ ap hA hK W (p := fun x : TT => ((x, 0, 0, 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with g := fun e => S.F.g e + s • Matrix.of (g e) }) (L := fun _ _ => S.l)
      (fun g s => by one_field) (fun g s => by funext e; simp [chL]) (G := fun g => ∀ e a b, g e a b = g e b a) (fun g z n h e a b => by show chi z n e * g e a b = chi z n e * g e b a; rw [h])
      (fun g h hg => st.metric (fun e => Matrix.of (g e)) (fun e => by ext a b; exact h e b a) fun a b => ⟨contDiff_pi.1 (contDiff_pi.1 hg.1 a) b, hg.2.1.comp_left (g := fun x : TT => x a b) rfl, fun e he => hg.2.2 e (closure_mono (show (Function.support fun e => g e a b) ⊆ Function.support g from fun u hu q => hu (by show g u a b = 0; rw [q]; rfl)) he)⟩)
      (fun g h z hz e he => P.metric z hz _ (h e) e he) (fun e a b => ?_) (tab_bump hb)
    have := congrFun (congrFun (hs e) a) b; exact this.symm
  · exact kind_all oJ ap hA hK W (p := fun x : ℝ => ((0, (x, 0, 0, 0), 0, 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with y := fun e => S.F.y e + s * g e }) (L := fun _ _ => S.l)
      (fun g s => by one_field) (fun g s => by funext e; simp [chL]) (G := fun _ => True) (fun _ _ _ _ => trivial) (fun g _ hg => st.y g hg) (fun g _ z hz e he => P.metric z hz _ (fun _ _ => rfl) e he) trivial hg
  · exact kind_all oJ ap hA hK W (p := fun x : ℝ => ((0, (0, x, 0, 0), 0, 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with nu := fun e => S.F.nu e + s * g e }) (L := fun _ _ => S.l)
      (fun g s => by one_field) (fun g s => by funext e; simp [chL]) (G := fun _ => True) (fun _ _ _ _ => trivial) (fun g _ hg => st.nu g hg) (fun g _ z hz e he => P.metric z hz _ (fun _ _ => rfl) e he) trivial hg
  · exact kind_all oJ ap hA hK W (p := fun x : ℝ => ((0, (0, 0, x, 0), 0, 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with kap := fun e => S.F.kap e + s * g e }) (L := fun _ _ => S.l)
      (fun g s => by one_field) (fun g s => by funext e; simp [chL]) (G := fun _ => True) (fun _ _ _ _ => trivial) (fun g _ hg => st.kap g hg) (fun g _ z hz e he => P.metric z hz _ (fun _ _ => rfl) e he) trivial hg
  · exact kind_all oJ ap hA hK W (p := fun x : ℝ => ((0, (0, 0, 0, x), 0, 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with mu := fun e => S.F.mu e + s * g e }) (L := fun _ _ => S.l)
      (fun g s => by one_field) (fun g s => by funext e; simp [chL]) (G := fun _ => True) (fun _ _ _ _ => trivial) (fun g _ hg => st.mu g hg) (fun g _ z hz e he => P.metric z hz _ (fun _ _ => rfl) e he) trivial hg
  · exact kind_all oJ ap hA hK W (p := fun x : Space => ((0, 0, (x, 0, 0, 0), 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with P := fun e => S.F.P e + s • g e }) (L := fun _ _ => S.l)
      (fun g s => by one_field) (fun g s => by funext e; simp [chL]) (G := fun _ => True) (fun _ _ _ _ => trivial) (fun g _ hg => st.P g hg) (fun g _ z hz e he => P.metric z hz _ (fun _ _ => rfl) e he) trivial hg
  · exact kind_all oJ ap hA hK W (p := fun x : Space => ((0, 0, (0, x, 0, 0), 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with Q := fun e => S.F.Q e + s • g e }) (L := fun _ _ => S.l)
      (fun g s => by one_field) (fun g s => by funext e; simp [chL]) (G := fun _ => True) (fun _ _ _ _ => trivial) (fun g _ hg => st.Q g hg) (fun g _ z hz e he => P.metric z hz _ (fun _ _ => rfl) e he) trivial hg
  · exact kind_all oJ ap hA hK W (p := fun x : Space => ((0, 0, (0, 0, x, 0), 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with Z := fun e => S.F.Z e + s • g e }) (L := fun _ _ => S.l)
      (fun g s => by one_field) (fun g s => by funext e; simp [chL]) (G := fun _ => True) (fun _ _ _ _ => trivial) (fun g _ hg => st.Z g hg) (fun g _ z hz e he => P.metric z hz _ (fun _ _ => rfl) e he) trivial hg
  · exact kind_all oJ ap hA hK W (p := fun x : Space => ((0, 0, (0, 0, 0, x), 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with Xi := fun e => S.F.Xi e + s • g e }) (L := fun _ _ => S.l)
      (fun g s => by one_field) (fun g s => by funext e; simp [chL]) (G := fun _ => True) (fun _ _ _ _ => trivial) (fun g _ hg => st.Xi g hg) (fun g _ z hz e he => P.metric z hz _ (fun _ _ => rfl) e he) trivial hg
  · exact kind_all oJ ap hA hK W (p := fun x : Space => ((0, 0, 0, x) : Chg)) (by fun_prop) (by one_line) (F := fun _ _ => S.F) (L := fun g s e => S.l e + s • g e)
      (fun g s => by one_field) (fun g s => rfl) (G := fun _ => True) (fun _ _ _ _ => trivial) (fun g _ hg => st.helper g hg) (fun g _ z hz e he => P.metric z hz _ (fun _ _ => rfl) e he) trivial hg
end ask
end LCC20
