import LCC20_Reads
import LCC20_Matter
/-! WHAT THE ACTION ASKS AT A MOMENT, for changes of lengths and of places: the pair of each has no jump. And the way back. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC19.Whole LCC19.Cut
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (spread Glued)
open LCC10 (Shape Real3 mix)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z O : Set ℝ} {A z : ℝ} {S : Story k}

/-! ### test functions -/
/-- a smooth bounded function of place, carried over a short time around z -/
lemma make_test (oJ : IsOpen J) (hz : z ∈ J) {φ : (Fin 3 → ℝ) → ℝ} (c : ContDiff ℝ ∞ φ) (s : HasCompactSupport φ) : ∃ θ : Event → ℝ, LCC3.Bump J θ ∧ ∀ x, θ (Fin.cons z x) = φ x := by
  obtain ⟨ψ, sψ, kψ, cψ, -, ψz⟩ := exists_contDiff_tsupport_subset (n := (⊤ : ℕ∞)) (oJ.mem_nhds hz)
  have ct : Continuous fun e : Event => fun i : Fin 3 => e i.succ := by fun_prop
  let C : Set Event := (fun p : ℝ × (Fin 3 → ℝ) => (Fin.cons p.1 p.2 : Event)) '' (tsupport ψ ×ˢ tsupport φ)
  have cc : Continuous fun p : ℝ × (Fin 3 → ℝ) => (Fin.cons p.1 p.2 : Event) := continuous_pi fun i => by
    refine Fin.cases ?_ (fun j => ?_) i
    · simp only [Fin.cons_zero]; exact continuous_fst
    · simp only [Fin.cons_succ]; exact (continuous_apply j).comp continuous_snd
  have cC : IsCompact C := (kψ.isCompact.prod s.isCompact).image cc
  have z0 : ∀ e : Event, e ∉ C → ψ (e 0) * φ (fun i => e i.succ) = 0 := fun e he => by
    by_contra h
    have h1 := left_ne_zero_of_mul h; have h2 := right_ne_zero_of_mul h
    refine he ⟨(e 0, fun i => e i.succ), ⟨subset_tsupport _ h1, subset_tsupport _ h2⟩, ?_⟩
    funext i; refine Fin.cases ?_ (fun j => ?_) i <;> simp
  refine ⟨fun e => ψ (e 0) * φ fun i => e i.succ, ⟨?_, HasCompactSupport.intro cC z0, fun e he => ?_⟩, fun x => by simp [ψz]⟩
  · have c1 : ContDiff ℝ ∞ fun e : Event => e 0 := contDiff_apply ℝ ℝ (0 : Fin 4)
    have c2 : ContDiff ℝ ∞ fun e : Event => fun i : Fin 3 => e i.succ := contDiff_pi.2 fun i => contDiff_apply ℝ ℝ i.succ
    exact (cψ.comp c1).mul (c.comp c2)
  · have : e ∈ C := closure_minimal (fun u hu => by by_contra q; exact hu (z0 u q)) cC.isClosed he
    obtain ⟨p, hp, rfl⟩ := this
    exact sψ hp.1
lemma bump_smul {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {θ : Event → ℝ} (h : LCC3.Bump J θ) (x : E) : LCC3.Bump J fun e => θ e • x :=
  ⟨h.1.smul contDiff_const, h.2.1.smul_right, fun e he => h.2.2 e (tsupport_smul_subset_left θ (fun _ => x) he)⟩
lemma bump_cut {θ : Event → ℝ} (h : LCC3.Bump J θ) (z : ℝ) (n : ℕ) : LCC3.Bump J fun e => chi z n e * θ e := by
  have := bump_mono sdiff_subset (cut_bump h z n); simpa only [smul_eq_mul] using this

section ask
variable (oJ : IsOpen J) (ap : LCC19.Apart J Z) (hA : 0 < A) (hK : Stuff K A) (W : Halves w K J Z A S)
include oJ ap hA hK W

/-- THE WAY BACK: if the pair has no jump at z, being stationary under all that is left of a change is enough -/
theorem back_all {f : Event → Chg} (hf : LCC3.Bump J f) (hz : z ∈ J ∩ Z) (h : ∀ n : ℕ, ∫ e, Ia w K S (fun e => chi z n e • f e) e = 0)
    (q : ∀ e : Event, e 0 = z → val (Ioi z) (cov w S (f e)) e = val (Iio z) (cov w S (f e)) e) : ∫ e, Ia w K S f e = 0 := by
  have a := jump_all oJ ap hA hK W hf hz
  simp only [h] at a
  have b := tendsto_nhds_unique a tendsto_const_nhds
  have c : ∫ x : Fin 3 → ℝ, (val (Ioi z) (cov w S (f (Fin.cons z x))) (Fin.cons z x) - val (Iio z) (cov w S (f (Fin.cons z x))) (Fin.cons z x)) = 0 := by
    refine (integral_congr_ae (ae_of_all _ fun x => ?_)).trans (integral_zero _ _)
    show _ - _ = (0 : ℝ); rw [q (Fin.cons z x) (by simp), sub_self]
  rw [c, add_zero] at b; exact b

/-! ### the lengths -/
/-- the action's word for a change of the lengths, as a sum over space-time -/
lemma firm_sum (st : Firm w K J S.F S.l) {θ : Event → ℝ} (hθ : LCC3.Bump J θ) {X : TT} (sX : ∀ a b, X a b = X b a) (X0 : ∀ a, X 0 a = 0) : ∫ e, Ia w K S (fun e => θ e • ((X, 0, 0, 0) : Chg)) e = 0 := by
  have a := (first_all' oJ ap hA hK W (bump_smul hθ ((X, 0, 0, 0) : Chg))).2
  have b := st.lengths (fun e => θ e • Matrix.of X) (fun e => by ext i j; show θ e * X j i = θ e * X i j; rw [sX]) (fun e i => by show θ e * X 0 i = 0; rw [X0, mul_zero]) fun i j => by
    have := bump_smul hθ (X i j); simp only [smul_eq_mul] at this; exact this
  refine a.unique (b.congr_of_eventuallyEq (Eventually.of_forall fun s => ?_))
  show LCC12.change w K S.F S.l (chF S.F (fun e => θ e • ((X, 0, 0, 0) : Chg)) s) (chL S.l (fun e => θ e • ((X, 0, 0, 0) : Chg)) s) = LCC12.change w K S.F S.l { S.F with g := fun e => S.F.g e + s • (θ e • Matrix.of X) } S.l
  have e1 : chF S.F (fun e => θ e • ((X, 0, 0, 0) : Chg)) s = { S.F with g := fun e => S.F.g e + s • (θ e • Matrix.of X) } := by
    refine world_ext ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ <;> first | rfl | (funext e; simp [chF]; done)
  have e2 : chL S.l (fun e => θ e • ((X, 0, 0, 0) : Chg)) s = S.l := by funext e; simp [chL]
  rw [e1, e2]
lemma val_cov_smul (H : Half w (J \ Z) O z S) (r : ℝ) (X : Chg) {e : Event} (he : e 0 = z) : val O (cov w S (r • X)) e = r * val O (cov w S X) e := by
  have h := (H.cov (LCC19.Shut.open_off oJ ap) hA hK W.between X).val H.ne he
  refine val_eq H.ne he ((h.const_mul r).congr fun u => (cov_smul r X u).symm)
/-- WHAT IS ASKED OF THE LENGTHS -/
theorem firm_lengths (st : Firm w K J S.F S.l) (hz : z ∈ J ∩ Z) {X : TT} (sX : ∀ a b, X a b = X b a) (X0 : ∀ a, X 0 a = 0) {e : Event} (he : e 0 = z) :
    val (Ioi z) (cov w S (X, 0, 0, 0)) e = val (Iio z) (cov w S (X, 0, 0, 0)) e := by
  have oO := LCC19.Shut.open_off oJ ap
  have H1 := half_of oJ ap hA hK W hz.1 (O := Iio z) (Or.inr ⟨hz.2, Or.inl rfl⟩)
  have H2 := half_of oJ ap hA hK W hz.1 (O := Ioi z) (Or.inr ⟨hz.2, Or.inr rfl⟩)
  have h1 := H1.cov oO hA hK W.between ((X, 0, 0, 0) : Chg); have h2 := H2.cov oO hA hK W.between ((X, 0, 0, 0) : Chg)
  have n := none_of (g := fun x => val (Ioi z) (cov w S (X, 0, 0, 0)) (Fin.cons z x) - val (Iio z) (cov w S (X, 0, 0, 0)) (Fin.cons z x)) ((h2.val_slice H2.ne).sub (h1.val_slice H1.ne)) (fun φ c s => ?_) (fun i => e i.succ)
  · have q : (Fin.cons z fun i : Fin 3 => e i.succ : Event) = e := by rw [← he]; exact Fin.cons_self_tail e
    simp only [q] at n; exact sub_eq_zero.1 n
  · obtain ⟨θ, hθ, tθ⟩ := make_test oJ hz.1 c s
    have a := jump_all oJ ap hA hK W (bump_smul hθ ((X, 0, 0, 0) : Chg)) hz
    have cut : ∀ n : ℕ, ∫ e, Ia w K S (fun e => chi z n e • (θ e • ((X, 0, 0, 0) : Chg))) e = 0 := fun n => by
      simp only [smul_smul]; exact firm_sum oJ ap hA hK W st (bump_cut hθ z n) sX X0
    simp only [cut, firm_sum oJ ap hA hK W st hθ sX X0, zero_add] at a
    have b := tendsto_nhds_unique tendsto_const_nhds a
    rw [b]; refine integral_congr_ae (ae_of_all _ fun x => ?_)
    show φ x * (_ - _) = _ - _
    rw [val_cov_smul oJ ap hA hK W H2 _ _ (e := Fin.cons z x) (by simp), val_cov_smul oJ ap hA hK W H1 _ _ (e := Fin.cons z x) (by simp), tθ]; ring

/-! ### the places -/
/-- a bit's momentum -/
noncomputable def mo (K : Fin k → Kind) (S : Story k) (j : Fin k) (i : Fin 3) (e : Event) : ℝ := (K j).M (place e) * S.mom j e i
omit oJ ap hA hK W in
lemma Bv_is (M : LCC19.Motion w K J A S) {V : Event → Space} {e : Event} (he : e 0 ∈ J) (j : Fin k) : Bv K S j V e = -∑ i, mo K S j i e * V e i := by
  have a := LCC19.Bit_speed M he j (V e)
  show fderiv ℝ (Bit S (K j).f) (qv K S j e) ((0, 0, V e), 0) = _
  rw [a, Finset.mul_sum]; congr 1; exact Finset.sum_congr rfl fun i _ => by unfold mo; ring
omit oJ ap hA W in
lemma Half.mo (H : Half w J O z S) (j : Fin k) (i : Fin 3) : Has O z (LCC20.mo K S j i) := (Has.of fun e _ => ((hK.smooth j).1.comp place_cont).continuousAt).mul (H.mom j i)
/-- the cut-off and the places of one kind of matter -/
theorem jump_v {V : Event → Space} (hV : LCC3.Bump J V) (j : Fin k) (hz : z ∈ J ∩ Z) :
    Tendsto (fun n : ℕ => ∫ e, Iv K S j (fun e => chi z n e • V e) e) atTop (𝓝 ((∫ e, Iv K S j V e) + ∫ x : Fin 3 → ℝ, (-∑ i, val (Ioi z) (LCC20.mo K S j i) (Fin.cons z x) * V (Fin.cons z x) i - -∑ i, val (Iio z) (LCC20.mo K S j i) (Fin.cons z x) * V (Fin.cons z x) i))) := by
  have M := W.between
  have oO := LCC19.Shut.open_off oJ ap
  let C := tsupport V
  have cC : IsCompact C := hV.2.1.isCompact
  let I : Set ℝ := (fun e : Event => e 0) '' C
  have cI : IsCompact I := cC.image (continuous_apply 0)
  have IJ : I ⊆ J := by rintro _ ⟨e, h, rfl⟩; exact hV.2.2 e h
  have fZ := apart_fin ap cI IJ
  have H1 := half_of oJ ap hA hK W hz.1 (O := Iio z) (Or.inr ⟨hz.2, Or.inl rfl⟩)
  have H2 := half_of oJ ap hA hK W hz.1 (O := Ioi z) (Or.inr ⟨hz.2, Or.inr rfl⟩)
  have cV := hV.1.continuous
  have B0 : ∀ e, e ∉ C → Bv K S j V e = 0 := fun e he => by
    show fderiv ℝ (Bit S (K j).f) (qv K S j e) ((0, 0, V e), 0) = 0
    rw [image_eq_zero_of_notMem_tsupport he]; exact map_zero _
  have lim : ∀ {O : Set ℝ}, Half w (J \ Z) O z S → ∀ e : Event, e 0 = z → Tendsto (Bv K S j V) (At O e) (𝓝 (-∑ i, val O (LCC20.mo K S j i) e * V e i)) := fun {O} H e he => by
    have a : Tendsto (fun u => -∑ i, LCC20.mo K S j i u * V u i) (At O e) (𝓝 (-∑ i, val O (LCC20.mo K S j i) e * V e i)) :=
      (tendsto_finsetSum _ fun i _ => ((H.mo hK j i).val H.ne he).mul (((PiLp.continuous_apply 2 _ i).tendsto _).comp ((cV.tendsto e).mono_left At_le))).neg
    refine a.congr' ?_
    have nr := At_ev (e := e) (p := fun s => ∀ u : Event, u 0 = s → u 0 ∈ J \ Z) (by rw [he]; exact H.near.mono fun s hs u hu => by rw [hu]; exact hs)
    exact nr.mono fun u hu => (Bv_is M (hu u rfl) j).symm
  have has : ∀ {O : Set ℝ}, Half w (J \ Z) O z S → Has O z (Bv K S j V) := fun H e he => ⟨_, lim H e he⟩
  have r := read_jump (z := z) (I := Iv K S j V) (B := Bv K S j V) (F := fun n => Iv K S j (fun e => chi z n e • V e)) cC fZ (first_v' oJ ap hA hK W hV j).1
    (fun n => (first_v' oJ ap hA hK W (bump_mono sdiff_subset (cut_bump hV z n)) j).1) (fun n e => by rw [Iv_cut z n hV.1 j e]; rfl) (fun e he => ?_) B0 (has H1) (has H2)
  · have q : ∀ x : Fin 3 → ℝ, (-∑ i, val (Ioi z) (LCC20.mo K S j i) (Fin.cons z x) * V (Fin.cons z x) i - -∑ i, val (Iio z) (LCC20.mo K S j i) (Fin.cons z x) * V (Fin.cons z x) i) = val (Ioi z) (Bv K S j V) (Fin.cons z x) - val (Iio z) (Bv K S j V) (Fin.cons z x) := fun x => by
      rw [val_eq H1.ne (e := Fin.cons z x) (by simp) (lim H1 _ (by simp)), val_eq H2.ne (e := Fin.cons z x) (by simp) (lim H2 _ (by simp))]
    simp only [q]; exact r
  · by_cases h : e ∈ C
    · have eJ : e 0 ∈ J \ Z := ⟨hV.2.2 e h, fun q => he ⟨q, e, h, rfl⟩⟩
      have a : ContinuousAt (fun u => -∑ i, LCC20.mo K S j i u * V u i) e := by
        refine ContinuousAt.neg (tendsto_finsetSum _ fun i _ => ?_)
        exact ((((hK.smooth j).1.comp place_cont).continuousAt).mul (LCC19.mom_c1 M eJ j i).continuousAt).mul ((PiLp.continuous_apply 2 _ i).continuousAt.comp cV.continuousAt)
      refine a.congr ?_
      filter_upwards [(oO.preimage (continuous_apply (0 : Fin 4))).mem_nhds eJ] with u hu using (Bv_is M hu j).symm
    · exact continuousAt_const.congr (by filter_upwards [(isClosed_tsupport V).isOpen_compl.mem_nhds h] with y hy using (B0 y hy).symm)
/-- the way back, for the places -/
theorem back_v {V : Event → Space} (hV : LCC3.Bump J V) (j : Fin k) (hz : z ∈ J ∩ Z) (h : ∀ n : ℕ, ∫ e, Iv K S j (fun e => chi z n e • V e) e = 0)
    (q : ∀ i, ∀ e : Event, e 0 = z → val (Ioi z) (LCC20.mo K S j i) e = val (Iio z) (LCC20.mo K S j i) e) : ∫ e, Iv K S j V e = 0 := by
  have a := jump_v oJ ap hA hK W hV j hz
  simp only [h] at a
  have b := tendsto_nhds_unique a tendsto_const_nhds
  have c : ∫ x : Fin 3 → ℝ, (-∑ i, val (Ioi z) (LCC20.mo K S j i) (Fin.cons z x) * V (Fin.cons z x) i - -∑ i, val (Iio z) (LCC20.mo K S j i) (Fin.cons z x) * V (Fin.cons z x) i) = 0 := by
    refine (integral_congr_ae (ae_of_all _ fun x => ?_)).trans (integral_zero _ _)
    show _ - _ = (0 : ℝ)
    rw [Finset.sum_congr rfl fun i _ => by rw [q i (Fin.cons z x) (by simp)], sub_self]
  rw [c, add_zero] at b; exact b
/-- WHAT IS ASKED OF THE PLACES: no jump of a bit's momentum -/
theorem firm_places (st : Firm w K J S.F S.l) (hz : z ∈ J ∩ Z) (j : Fin k) (i : Fin 3) {e : Event} (he : e 0 = z) : val (Ioi z) (LCC20.mo K S j i) e = val (Iio z) (LCC20.mo K S j i) e := by
  have H1 := half_of oJ ap hA hK W hz.1 (O := Iio z) (Or.inr ⟨hz.2, Or.inl rfl⟩)
  have H2 := half_of oJ ap hA hK W hz.1 (O := Ioi z) (Or.inr ⟨hz.2, Or.inr rfl⟩)
  let u : Space := EuclideanSpace.single i 1
  have sum : ∀ {θ : Event → ℝ}, LCC3.Bump J θ → ∫ e, Iv K S j (fun e => θ e • u) e = 0 := fun {θ} hθ => by
    have a := (first_v' oJ ap hA hK W (bump_smul hθ u) j).2
    have b := a.unique (st.places j _ (bump_smul hθ u))
    linarith
  have n := none_of (g := fun x => val (Ioi z) (LCC20.mo K S j i) (Fin.cons z x) - val (Iio z) (LCC20.mo K S j i) (Fin.cons z x)) (((H2.mo hK j i).val_slice H2.ne).sub ((H1.mo hK j i).val_slice H1.ne)) (fun φ c s => ?_) (fun i => e i.succ)
  · have q : (Fin.cons z fun i : Fin 3 => e i.succ : Event) = e := by rw [← he]; exact Fin.cons_self_tail e
    simp only [q] at n; exact sub_eq_zero.1 n
  · obtain ⟨θ, hθ, tθ⟩ := make_test oJ hz.1 c s
    have a := jump_v oJ ap hA hK W (bump_smul hθ u) j hz
    have cut : ∀ n : ℕ, ∫ e, Iv K S j (fun e => chi z n e • (θ e • u)) e = 0 := fun n => by
      simp only [smul_smul]; exact sum (bump_cut hθ z n)
    simp only [cut, sum hθ, zero_add] at a
    have b := tendsto_nhds_unique tendsto_const_nhds a
    have c : ∫ x, φ x * (val (Ioi z) (LCC20.mo K S j i) (Fin.cons z x) - val (Iio z) (LCC20.mo K S j i) (Fin.cons z x)) = -∫ x : Fin 3 → ℝ, (-∑ l, val (Ioi z) (LCC20.mo K S j l) (Fin.cons z x) * (θ (Fin.cons z x) • u) l - -∑ l, val (Iio z) (LCC20.mo K S j l) (Fin.cons z x) * (θ (Fin.cons z x) • u) l) := by
      rw [← integral_neg]; refine integral_congr_ae (ae_of_all _ fun x => ?_)
      have s1 : ∀ f : Fin 3 → ℝ, ∑ l, f l * (θ (Fin.cons z x) • u) l = f i * φ x := fun f => by
        rw [Finset.sum_eq_single i (fun l _ hl => by simp [u, hl]) (fun h => absurd (Finset.mem_univ i) h)]; simp [u, tθ]
      show φ x * _ = -(-∑ l, _ - -∑ l, _)
      rw [s1, s1]; ring
    rw [c, ← b, neg_zero]
end ask
end LCC20
