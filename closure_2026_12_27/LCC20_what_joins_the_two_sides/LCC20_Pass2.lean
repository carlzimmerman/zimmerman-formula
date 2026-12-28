import LCC20_Pass
/-! R2 IS PROVED HERE: the action asks for it. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube door)
open LCC10 (Shape Real3 mix qi up sD)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z O : Set ℝ} {A z : ℝ} {S : Story k}

/-- the same from both sides: it closes -/
lemma closes_of {f : Event → ℝ} (h1 : ∀ z ∈ J ∩ Z, Has (Iio z) z f) (h2 : ∀ z ∈ J ∩ Z, Has (Ioi z) z f) (q : ∀ z ∈ J ∩ Z, ∀ e : Event, e 0 = z → val (Ioi z) f e = val (Iio z) f e) : LCC19.Closes J Z f := fun e he => by
  refine ⟨val (Iio (e 0)) f e, joins he ((h1 _ he).val inferInstance rfl) ?_⟩
  have a := (h2 _ he).val inferInstance (e := e) rfl
  rw [q _ he e rfl] at a; exact a

section ask
variable (oJ : IsOpen J) (ap : LCC19.Apart J Z) (hA : 0 < A) (hK : Stuff K A) (W : Halves w K J Z A S)
include oJ ap hA hK W
/-- both sides of a moment -/
lemma halves (hz : z ∈ J ∩ Z) : Half w (J \ Z) (Iio z) z S ∧ Half w (J \ Z) (Ioi z) z S :=
  ⟨half_of oJ ap hA hK W hz.1 (O := Iio z) (Or.inr ⟨hz.2, Or.inl rfl⟩), half_of oJ ap hA hK W hz.1 (O := Ioi z) (Or.inr ⟨hz.2, Or.inr rfl⟩)⟩
/-- what the two sides come to, field by field -/
theorem no_jump (st : Firm w K J S.F S.l) (nm : Names w K J Z A S) (hz : z ∈ J ∩ Z) (T : Told w z (ice (Iio z) z S) (ice (Ioi z) z S)) :
    (∀ e, e 0 = z → (ice (Ioi z) z S).N e = S.N e ∧ (ice (Ioi z) z S).F.y e = S.F.y e ∧ (∀ i, (ice (Ioi z) z S).F.P e i = S.F.P e i) ∧ (ice (Ioi z) z S).F.nu e = S.F.nu e ∧ (ice (Ioi z) z S).F.kap e = S.F.kap e ∧ (ice (Ioi z) z S).F.mu e = S.F.mu e) := by
  intro e he
  have oO := LCC19.Shut.open_off oJ ap
  have M := W.between
  obtain ⟨H1, H2⟩ := halves oJ ap hA hK W hz
  have b := before_is oJ ap hA hK W nm.now hz he
  have L1 := H1.leaf oO hA hK M; have L2 := H2.leaf oO hA hK M
  have s := one_state oJ ap hA hK W st hz
  refine ⟨(T.clock e he).trans b.1, (T.push e he).trans b.2.1, fun i => ?_, (T.even e he).1.trans b.2.2.2.1, (T.even e he).2.1.trans b.2.2.2.2.1, (T.even e he).2.2.trans b.2.2.2.2.2.1⟩
  -- the flux: told where the push acts before; where it does not, it acts not after either, and `Still` names it
  have eJ : e 0 ∈ J ∩ Z := by rw [he]; exact hz
  have g : ∀ p : Space, len (S.F.g e) p = √(LCC13.sq (S.h e) p) := fun p => by
    unfold len LCC13.sq; simp only [M.gss]
  have pe : (ice (Iio z) z S).p e = len (S.F.g e) (S.F.P e) := by
    rw [g]; unfold Story.p; rw [b.2.2.2.2.2.2]; congr 1; unfold LCC13.sq; simp only [b.2.2.1]
  have sh : (ice (Ioi z) z S).h e = S.h e := (s.shape e he).trans b.2.2.2.2.2.2
  have pe' : (ice (Ioi z) z S).p e = len (S.F.g e) ((ice (Ioi z) z S).F.P e) := by rw [g]; unfold Story.p; rw [sh]
  by_cases d : door (w.par (S.F.mu e)) < len (S.F.g e) (S.F.P e)
  · have := T.flux e he (by rw [L.len_p L1, b.2.2.2.2.2.1, pe]; exact d)
    rw [this]; exact b.2.2.1 i
  · have d := not_lt.1 d
    have d' : len (S.F.g e) ((ice (Ioi z) z S).F.P e) ≤ door (w.par (S.F.mu e)) := by
      rcases L.s_p hA hK L1 L2 s he with h | h
      · rw [← pe', h, pe]; exact d
      · rw [← pe', ← b.2.2.2.2.2.1]; exact h.1
    have := nm.still e eJ ((ice (Ioi z) z S).F.P e) (fun i => by
      have a := H2.lP i he; unfold After; rw [he]; exact a) d d'
    rw [this]
/-- how fast each place moves, from both sides -/
theorem dash_same (st : Firm w K J S.F S.l) (nm : Names w K J Z A S) (hz : z ∈ J ∩ Z) (T : Told w z (ice (Iio z) z S) (ice (Ioi z) z S)) (j : Fin k) (i : Fin 3) {e : Event} (he : e 0 = z) :
    val (Ioi z) (D 0 fun u => S.F.v j u i) e = val (Iio z) (D 0 fun u => S.F.v j u i) e := by
  have M := W.between
  obtain ⟨H1, H2⟩ := halves oJ ap hA hK W hz
  by_cases m0 : (K j).M (place e) = 0
  · obtain ⟨u, a, b⟩ := nm.idle j e (by rw [he]; exact hz) m0 i
    unfold Before at a; unfold After at b; rw [he] at a b
    rw [val_eq H1.ne he a, val_eq H2.ne he b]
  · have es : (spot (S.F.v j) e) 0 = z := (spot_time _ e).trans he
    have key : ∀ {O : Set ℝ}, (H : Half w (J \ Z) O z S) → (ice O z S).N (spot (S.F.v j) e) = S.N (spot (S.F.v j) e) → val O (D 0 fun u => S.F.v j u i) e = val O (fun u => S.speed j u i) e * S.N (spot (S.F.v j) e) := fun {O} H q => by
      have a := H.idash M j i he
      have b := val_eq H.ne he (H.lspeed M j i he)
      have c : LCC13.dash ((ice O z S).F.v j) e i = val O (D 0 fun u => S.F.v j u i) e := by rw [a]; unfold fz; rw [tl_of he]
      rw [b, ← c, ← q]
      show _ = LCC13.dash ((ice O z S).F.v j) e i / (ice O z S).N (spot ((ice O z S).F.v j) e) * _
      rw [H.ispot j he, div_mul_cancel₀ _ (H.pN es).ne']
    rw [key H2 (no_jump oJ ap hA hK W st nm hz T _ es).1, key H1 (before_is oJ ap hA hK W nm.now hz es).1, speed_same oJ ap hA hK W st hz j i he m0]
/-- once the two sides are told to be the same, the world passes -/
theorem pass_of (st : Firm w K J S.F S.l) (nm : Names w K J Z A S) (TT : ∀ z ∈ J ∩ Z, Told w z (ice (Iio z) z S) (ice (Ioi z) z S)) : LCC19.Passes w K J Z A S := by
  have oO := LCC19.Shut.open_off oJ ap
  have M := W.between
  have HH := fun {z : ℝ} (hz : z ∈ J ∩ Z) => halves oJ ap hA hK W hz
  have nj := fun {z : ℝ} (hz : z ∈ J ∩ Z) => no_jump oJ ap hA hK W st nm hz (TT z hz)
  have bi := fun {z : ℝ} (hz : z ∈ J ∩ Z) {e : Event} (he : e 0 = z) => before_is oJ ap hA hK W nm.now hz he
  -- a field that comes from both sides to what stands at the moment has no jump
  have ca : ∀ {z : ℝ} {f : Event → ℝ} {g : Set ℝ → Event → ℝ}, z ∈ J ∩ Z → (∀ e : Event, e 0 = z → Tendsto f (At (Iio z) e) (𝓝 (g (Iio z) e))) → (∀ e : Event, e 0 = z → Tendsto f (At (Ioi z) e) (𝓝 (g (Ioi z) e))) →
      (∀ e : Event, e 0 = z → g (Iio z) e = f e) → (∀ e : Event, e 0 = z → g (Ioi z) e = f e) → ∀ e : Event, e 0 = z → ContinuousAt f e := fun {z f g} hz h1 h2 q1 q2 e he =>
    cont_of (z := z) (fun e he => by rw [← q1 e he]; exact h1 e he) (fun e he => by rw [← q2 e he]; exact h2 e he) he
  have near : ∀ {z : ℝ} {O : Set ℝ} {p : Event → Prop}, Half w (J \ Z) O z S → (∀ e : Event, e 0 ∈ J \ Z → p e) → ∀ᶠ s in 𝓝[O] z, ∀ e : Event, e 0 = s → p e := fun H h => H.near.mono fun s hs e he => h e (by rw [he]; exact hs)
  have cN : ∀ {z : ℝ}, z ∈ J ∩ Z → ∀ e : Event, e 0 = z → ContinuousAt S.N e := fun {z} hz => ca (g := fun O => (ice O z S).N) hz (fun e he => (HH hz).1.lN he) (fun e he => (HH hz).2.lN he) (fun e he => (bi hz he).1) fun e he => (nj hz e he).1
  have ch : ∀ {z : ℝ}, z ∈ J ∩ Z → ∀ e : Event, e 0 = z → ∀ i j, ContinuousAt (fun u => S.h u i j) e := fun {z} hz e he i j => (by fun_prop : Continuous fun h : Shape => h i j).continuousAt.comp (W.shape e (by rw [he]; exact hz)).1
  -- values from both sides where there is no jump
  have vs : ∀ {z : ℝ} {f : Event → ℝ}, z ∈ J ∩ Z → (∀ e : Event, e 0 = z → ContinuousAt f e) → ∀ e : Event, e 0 = z → val (Ioi z) f e = val (Iio z) f e := fun {z f} hz c e he => by
    rw [val_eq (HH hz).1.ne he ((c e he).tendsto.mono_left At_le), val_eq (HH hz).2.ne he ((c e he).tendsto.mono_left At_le)]
  have dh1 : ∀ {z : ℝ}, z ∈ J ∩ Z → ∀ (i j c : Fin 3) (e : Event), e 0 = z → val (Ioi z) (D c.succ fun u => S.h u i j) e = val (Iio z) (D c.succ fun u => S.h u i j) e := fun {z} hz i j c e he =>
    slopes_same (HH hz).2.ne (HH hz).1.ne c (near (HH hz).2 fun e he => (M.h2 he i j).differentiableAt (by simp)) (near (HH hz).1 fun e he => (M.h2 he i j).differentiableAt (by simp)) ((HH hz).2.hij i j) ((HH hz).1.hij i j) ((HH hz).2.dh c.succ i j) ((HH hz).1.dh c.succ i j)
      (vs hz fun e he => ch hz e he i j) he
  -- the places
  have dv : ∀ {z : ℝ}, z ∈ J ∩ Z → ∀ (j : Fin k) (i : Fin 3), (∀ e : Event, e 0 = z → ContDiffAt ℝ 1 (fun u => S.F.v j u i) e) ∧ ∀ (c : Fin 4) (e : Event), e 0 = z → D c (fun u => S.F.v j u i) e = val (Iio z) (D c fun u => S.F.v j u i) e := fun {z} hz j i => by
    have cv : ∀ e : Event, e 0 = z → ContinuousAt (fun u => S.F.v j u i) e := fun e he => (PiLp.continuous_apply 2 _ i).continuousAt.comp ((HH hz).1.v j e he)
    refine cd_across cv ?_ (fun c => (HH hz).1.dv j i c) (fun c => (HH hz).2.dv j i c) fun c e he => ?_
    · exact (LCC19.Shut.near_off oJ ap hz.1).mono fun s hs e he => M.v1 (by rw [he]; exact hs) j i
    · revert e; refine Fin.cases ?_ (fun c => ?_) c
      · intro e he; exact dash_same oJ ap hA hK W st nm hz (TT z hz) j i he
      · intro e he
        exact slopes_same (HH hz).2.ne (HH hz).1.ne c (near (HH hz).2 fun e he => (M.v1 he j i).differentiableAt (by simp)) (near (HH hz).1 fun e he => (M.v1 he j i).differentiableAt (by simp)) (.of cv) (.of cv) ((HH hz).2.dv j i c.succ) ((HH hz).1.dv j i c.succ) (vs hz cv) he
  exact
    { between := M
      N := fun e he => ⟨cN he e rfl, by rw [← (bi he (e := e) rfl).1]; exact (HH he).1.pN rfl⟩
      slope := fun c => closes_of (fun z hz => (HH hz).1.dN c.succ) (fun z hz => (HH hz).2.dN c.succ) fun z hz e he =>
        slopes_same (HH hz).2.ne (HH hz).1.ne c (near (HH hz).2 fun e he => (M.N.1 e he).differentiableAt (by simp)) (near (HH hz).1 fun e he => (M.N.1 e he).differentiableAt (by simp)) (HH hz).2.Nh (HH hz).1.Nh ((HH hz).2.dN c.succ) ((HH hz).1.dN c.succ) (vs hz (cN hz)) he
      h := W.shape
      bent := fun i j c => ⟨closes_of (fun z hz => (HH hz).1.dh c.succ i j) (fun z hz => (HH hz).2.dh c.succ i j) fun z hz e he => dh1 hz i j c e he,
        fun d => closes_of (fun z hz => (HH hz).1.ddh c d i j) (fun z hz => (HH hz).2.ddh c d i j) fun z hz e he =>
          slopes_same (HH hz).2.ne (HH hz).1.ne c (near (HH hz).2 fun e he => (LCC19.sD_c1 M he d.succ i j).differentiableAt (by simp)) (near (HH hz).1 fun e he => (LCC19.sD_c1 M he d.succ i j).differentiableAt (by simp)) ((HH hz).2.dh d.succ i j) ((HH hz).1.dh d.succ i j)
            ((HH hz).2.ddh c d i j) ((HH hz).1.ddh c d i j) (fun e he => dh1 hz i j d e he) he⟩
      rate := fun z hz => by
        have g : ∀ i j, Glued A (D 0 fun u => S.h u i j) := fun i j => (M.glued.2.1.map fun h => h i j).D 0
        have key : ∀ {O : Set ℝ}, Half w (J \ Z) O z S → ∃ B : ℝ, ∀ᶠ s in 𝓝[O] z, ∀ e : Event, e 0 = s → ∀ i j, |D 0 (fun u => S.h u i j) e| ≤ B := fun {O} H => by
          choose B hB using fun i j => bound_slice hA H.ne (g i j) (H.dh 0 i j)
          refine ⟨∑ i, ∑ j, |B i j|, ?_⟩
          have a : ∀ᶠ s in 𝓝[O] z, ∀ i j, ∀ e : Event, e 0 = s → |D 0 (fun u => S.h u i j) e| ≤ B i j := eventually_all.2 fun i => eventually_all.2 fun j => hB i j
          refine a.mono fun s hs e he i j => (hs i j e he).trans ((le_abs_self _).trans ?_)
          exact (Finset.single_le_sum (f := fun j => |B i j|) (fun _ _ => abs_nonneg _) (Finset.mem_univ j)).trans (Finset.single_le_sum (f := fun i => ∑ j, |B i j|) (fun _ _ => Finset.sum_nonneg fun _ _ => abs_nonneg _) (Finset.mem_univ i))
        obtain ⟨B, hB⟩ := key (HH hz).1; obtain ⟨B', hB'⟩ := key (HH hz).2
        refine ⟨max B B', ?_⟩
        rw [← nhdsLT_sup_nhdsGT]
        exact eventually_sup.2 ⟨hB.mono fun s q e he i j => (q e he i j).trans (le_max_left _ _), hB'.mono fun s q e he i j => (q e he i j).trans (le_max_right _ _)⟩
      push := fun e he => ⟨ca (g := fun O => (ice O (e 0) S).F.y) he (fun u hu => (HH he).1.ly hu) (fun u hu => (HH he).2.ly hu) (fun u hu => (bi he hu).2.1) (fun u hu => (nj he u hu).2.1) e rfl, by
        have c : ∀ i, ContinuousAt (fun u => S.F.P u i) e := fun i => ca (g := fun O u => (ice O (e 0) S).F.P u i) he (fun u hu => (HH he).1.lP i hu) (fun u hu => (HH he).2.lP i hu) (fun u hu => (bi he hu).2.2.1 i) (fun u hu => (nj he u hu).2.2.1 i) e rfl
        have t : ContinuousAt (fun u => fun i : Fin 3 => S.F.P u i) e := tendsto_pi_nhds.2 c
        exact ContinuousAt.comp (g := fun x : Fin 3 → ℝ => (WithLp.toLp 2 x : Space)) (f := fun u => fun i : Fin 3 => S.F.P u i) (PiLp.continuous_toLp 2 fun _ : Fin 3 => ℝ).continuousAt t⟩
      even := fun e he => ⟨ca (g := fun O => (ice O (e 0) S).F.nu) he (fun u hu => (HH he).1.lnu hu) (fun u hu => (HH he).2.lnu hu) (fun u hu => (bi he hu).2.2.2.1) (fun u hu => (nj he u hu).2.2.2.1) e rfl,
        ca (g := fun O => (ice O (e 0) S).F.kap) he (fun u hu => (HH he).1.lkap hu) (fun u hu => (HH he).2.lkap hu) (fun u hu => (bi he hu).2.2.2.2.1) (fun u hu => (nj he u hu).2.2.2.2.1) e rfl,
        ca (g := fun O => (ice O (e 0) S).F.mu) he (fun u hu => (HH he).1.lmu hu) (fun u hu => (HH he).2.lmu hu) (fun u hu => (bi he hu).2.2.2.2.2.1) (fun u hu => (nj he u hu).2.2.2.2.2) e rfl⟩
      v := fun j e he => (contDiffAt_piLp 2).2 fun i => (dv he j i).1 e rfl
      slow := fun j e he => by
        have a := (HH he).1.slow' M j (e := e) rfl
        have es : (spot (S.F.v j) e) 0 = e 0 := spot_time _ e
        rw [(HH he).1.ispot j rfl, (bi he es).1, (bi he es).2.2.2.2.2.2] at a
        have d : ∀ i, LCC13.dash ((ice (Iio (e 0)) (e 0) S).F.v j) e i = D 0 (fun u => S.F.v j u i) e := fun i => by
          rw [(HH he).1.idash M j i rfl, (dv he j i).2 0 e rfl]; unfold fz; rw [tl_of rfl]
        unfold LCC13.sq at a; simp only [d] at a; exact a
      bend := (r2a oJ ap hA hK W st).1 }
/-- R2 (b) -/
theorem r2b (st : Firm w K J S.F S.l) (nm : Names w K J Z A S) (wi : ∀ s ∈ J \ Z, LCC15.Within w K A s S) (ins : ∀ s ∈ J ∩ Z, LCC19.Inside w K A s S) : LCC19.Passes w K J Z A S :=
  pass_of oJ ap hA hK W st nm fun z hz => told_z oJ ap hA hK W st nm.now nm.paced hz wi (ins z hz)
end ask
theorem r2 : R2 := fun _ _ _ _ _ _ _ oJ ap hA hK W st => ⟨r2a oJ ap hA hK W st, fun nm wi ins => r2b oJ ap hA hK W st nm wi ins⟩
end LCC20
#print axioms LCC20.r2
