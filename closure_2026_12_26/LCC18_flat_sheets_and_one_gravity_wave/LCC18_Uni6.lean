import LCC18_Uni5
import LCC15_World2
/-! F1 to F7 are false, H6, and H5 from H1 and H2. The examples: one kind of matter, mass 1, no charge, G = Lam = 1, box of side 1, the moment 1; the universe that parts with beat p and lean q there. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC18.Uni
open LCC1 LCC2 LCC3 LCC13 LCC15 LCC18
open LCC9 (Glued cube)
open LCC10 (Real3)
open LCC13.World (w0 M0 m0 M0p)

variable {k : ℕ}

/-- every world of LCC15 is one of these -/
lemma flat_sheets {K : Fin k → Kind} {J : Set ℝ} {S : Story k} (h : Flat K J S) : Sheets K J S :=
  ⟨h.stuff, h.clock, h.shape, fun e he => (h.round e he).2, h.push, h.places⟩

/-- where two lengths are alike at all times of J they grow alike -/
lemma stretch_same {J : Set ℝ} (oJ : IsOpen J) {S : Story k} (h : ∀ e, e 0 ∈ J → S.h e 1 1 = S.h e 2 2) {e : Event} (he : e 0 ∈ J) : stretch S e 1 = stretch S e 2 := by
  have o : (fun z => S.h z 1 1) =ᶠ[𝓝 e] fun z => S.h z 2 2 := by filter_upwards [(slab oJ).mem_nhds he] with z hz using h z hz
  have d : D 0 (fun z => S.h z 1 1) e = D 0 (fun z => S.h z 2 2) e := by unfold D; rw [o.fderiv_eq]
  unfold stretch Story.usual; rw [d, h e he]

/-! ### H6 -/
lemma flat_side {S : Story k} {e : Event} (hr : Real3 (S.h e)) (h : S.h e 1 1 = S.h e 2 2) : 0 < S.h e 1 1 ∧ side S e = √(S.h e 1 1) := by
  have p : 0 < S.h e 1 1 := hr.diag_pos (i := 1)
  refine ⟨p, ?_⟩
  unfold side; rw [← h, Real.sqrt_mul_self p.le]

theorem _root_.LCC18.h6 : H6 := by
  intro k w K J A t S S' oJ tJ M M' F F'
  have rS := fun e (he : e 0 = t) => flat_side (M.h.2 e (by rw [he]; exact tJ)) (F.round e (by rw [he]; exact tJ)).1
  have rS' := fun e (he : e 0 = t) => flat_side (M'.h.2 e (by rw [he]; exact tJ)) (F'.round e (by rw [he]; exact tJ)).1
  have g := fun e (he : e 0 = t) => stretch_same oJ (fun e he => (F.round e he).1) (e := e) (by rw [he]; exact tJ)
  have g' := fun e (he : e 0 = t) => stretch_same oJ (fun e he => (F'.round e he).1) (e := e) (by rw [he]; exact tJ)
  have s : ∀ {S : Story k}, (∀ e : Event, e 0 = t → 0 < S.h e 1 1 ∧ side S e = √(S.h e 1 1)) → (∀ e : Event, e 0 = t → stretch S e 1 = stretch S e 2) → LCC18.skew A t S = LCC15.skew A t S := fun {S} r g => by
    unfold LCC18.skew LCC15.skew
    congr 1; funext x
    rw [(r _ rfl).2, ← g _ rfl, add_self_div_two]; rfl
  refine ⟨flat_sheets F, flat_sheets F', ⟨fun e he => ?_, fun e he => ?_⟩, ?_⟩
  · rw [(F.round e (by rw [he]; exact tJ)).1, (F'.round e (by rw [he]; exact tJ)).1]; ring
  · rw [g e he, g' e he]; ring
  · have n : ∀ e, e 0 = t → side S e ^ 2 = S.h e 1 1 ∧ side S' e ^ 2 = S'.h e 1 1 := fun e he =>
      ⟨by rw [(rS e he).2, Real.sq_sqrt (rS e he).1.le], by rw [(rS' e he).2, Real.sq_sqrt (rS' e he).1.le]⟩
    constructor
    · intro b
      exact ⟨fun e he => by have := b.names e he; rwa [(n e he).1, (n e he).2] at this, b.size, b.grow, by rw [← s rS g, ← s rS' g']; exact b.skew⟩
    · intro b
      exact ⟨fun e he => by rw [(n e he).1, (n e he).2]; exact b.names e he, b.size, b.grow, by rw [s rS g, s rS' g']; exact b.skew⟩

/-! ### F5 and F6: LCC15's examples -/
theorem _root_.LCC18.f5_false : ¬ F5 := fun F => LCC15.f1_false fun k w K J A B t S S' oJ pJ tJ hA hK hB ht M M' G G' L P W =>
  F k w K J A B t S S' oJ pJ tJ hA hK hB ht M M' (flat_sheets G) (flat_sheets G') L P W
theorem _root_.LCC18.f6_false : ¬ F6 := fun F => LCC15.f2_false fun k w K J A B t S S' oJ pJ tJ hA hK hB ht M M' G G' L P W =>
  F k w K J A B t S S' oJ pJ tJ hA hK hB ht M M' (flat_sheets G) (flat_sheets G') L P W

/-! ### the examples -/
/-- the universe with beat p, lean q at the moment 1 -/
noncomputable def U (p q : ℝ) : Story 1 := parting w0 M0 m0 m0 p q 1
abbrev K0 : Fin 1 → Kind := LCC3.spread M0 m0 m0
noncomputable abbrev rm (p t : ℝ) : ℝ := room w0 (∑ j, M0 j) p t
lemma Lp : 0 < w0.Lam := one_pos
lemma one_in : (1 : ℝ) ∈ Ioi (0 : ℝ) := mem_Ioi.2 one_pos

lemma U_in (p q : ℝ) : Stuff K0 1 ∧ Carried K0 0 ∧ Motion w0 K0 (Ioi 0) 1 (U p q) ∧ Sheets K0 (Ioi 0) (U p q) ∧ (∀ t : ℝ, 0 < t → Within w0 K0 1 t (U p q)) ∧
    ∀ e, 0 < e 0 → stretch (U p q) e 1 - stretch (U p q) e 2 = 2 * p / rm p (e 0) ∧ 0 < rm p (e 0) :=
  parting_in w0 M0 m0 m0 1 0 p q 1 rfl Lp le_rfl contDiff_const (fun _ => by simp [M0, m0]) M0p one_pos one_pos

section
variable {p p' q q' : ℝ}

lemma rm_abs (h : |p'| = |p|) (t : ℝ) : rm p' t = rm p t := by unfold rm room; rw [h]
lemma vd_abs (h : |p'| = |p|) (t : ℝ) : vd w0 (∑ j, M0 j) p' t = vd w0 (∑ j, M0 j) p t := by unfold vd; rw [h]

lemma U_h (e : Event) (i j : Fin 3) : (U p q).h e i j = if i = j then XX w0 (∑ j, M0 j) p q 1 i (e 0) else 0 := par_h _ _ _ _ _ _ _ _ _ _
lemma U_stretch {e : Event} (he : 0 < e 0) (i : Fin 3) : stretch (U p q) e i = KK w0 (∑ j, M0 j) p i (e 0) := par_stretch p q Lp M0p one_pos he i
/-- at the moment 1 -/
lemma X_one (i : Fin 3) : XX w0 (∑ j, M0 j) p q 1 i 1 = rm p 1 ^ (2 / 3 : ℝ) * Real.exp (2 * (sg i * q)) := by
  have : lean w0 (∑ j, M0 j) p q 1 1 = q := by unfold lean; rw [intervalIntegral.integral_same, mul_zero, add_zero]
  unfold XX; rw [this]
/-- across the sheets nothing is seen of the lean -/
lemma X_across (h : |p'| = |p|) (t : ℝ) : XX w0 (∑ j, M0 j) p' q' 1 0 t = XX w0 (∑ j, M0 j) p q 1 0 t := by
  have r : room w0 (∑ j, M0 j) p' t = room w0 (∑ j, M0 j) p t := rm_abs h t
  unfold XX; rw [r]; simp [sg]
lemma U_side (h : |p'| = |p|) (e : Event) : side (U p' q') e = side (U p q) e := by
  have r := rm_abs h (e 0)
  have m : ∀ p q, (U p q).h e 1 1 * (U p q).h e 2 2 = (rm p (e 0) ^ (2 / 3 : ℝ)) ^ 2 := fun p q => by
    rw [U_h, U_h, ite_eq_left rfl, ite_eq_left rfl]
    have b : Real.exp (2 * (sg 1 * lean w0 (∑ j, M0 j) p q 1 (e 0))) * Real.exp (2 * (sg 2 * lean w0 (∑ j, M0 j) p q 1 (e 0))) = 1 := by
      rw [← Real.exp_add, ← Real.exp_zero]; congr 1; simp [sg]
    unfold XX; linear_combination (rm p (e 0) ^ (2 / 3 : ℝ)) ^ 2 * b
  unfold side; rw [m, m, r]

/-- the mean of the two rates along the sheets, and the rate across, do not tell which way the lengths part -/
lemma KK_abs (h : |p'| = |p|) {t : ℝ} : KK w0 (∑ j, M0 j) p' 0 t = KK w0 (∑ j, M0 j) p 0 t ∧
    KK w0 (∑ j, M0 j) p' 1 t + KK w0 (∑ j, M0 j) p' 2 t = KK w0 (∑ j, M0 j) p 1 t + KK w0 (∑ j, M0 j) p 2 t := by
  have r : room w0 (∑ j, M0 j) p' t = room w0 (∑ j, M0 j) p t := rm_abs h t
  have v := vd_abs h t
  unfold KK; rw [r, v]; simp [sg]; ring

lemma U_root {t : ℝ} (ht : 0 < t) (x : Fin 3 → ℝ) : (U p q).root (Fin.cons t x) = rm p t := by
  have a := par_root (m := m0) (f := m0) (t0 := 1) p q Lp M0p (e := Fin.cons t x) (by rw [Fin.cons_zero]; exact ht)
  rw [Fin.cons_zero] at a; exact a
lemma U_bulk (h : |p'| = |p|) {t : ℝ} (ht : 0 < t) : bulk 1 t (U p' q') = bulk 1 t (U p q) := by
  unfold bulk; simp only [U_root ht, rm_abs h]
lemma U_pace (h : |p'| = |p|) {t : ℝ} (ht : 0 < t) : Pace 1 t (U p q) (U p' q') := by
  have n : ∀ p q e, (U p q).N e = 1 := fun _ _ _ => rfl
  unfold Pace; simp only [U_root ht, rm_abs h, n]
lemma U_box (h : |p'| = |p|) {t : ℝ} (ht : 0 < t) : Box 1 t (U p q) (U p' q') where
  names e _ := by rw [U_side (q := q) h e, U_h, U_h, ite_eq_left rfl, ite_eq_left rfl, X_across (q := q) h]
  size := U_bulk h ht
  grow := by
    refine Filter.EventuallyEq.deriv_eq ?_
    filter_upwards [isOpen_Ioi.mem_nhds ht] with s hs using U_bulk h hs
  skew := by
    refine setIntegral_congr_fun measurableSet_Icc fun x _ => ?_
    have t0 : (0 : ℝ) < (Fin.cons t x : Event) 0 := ht
    have a := KK_abs h (t := (Fin.cons t x : Event) 0)
    simp only [U_side (q := q) h, U_stretch t0]
    rw [a.1, a.2]
lemma U_matter (t : ℝ) : Matter K0 t (U p q) (U p' q') := by
  have c : ∀ p q j e, carry (U p q) j e = 0 := fun p q j e => by
    funext i; unfold carry; rw [show (U p q).speed j e = 0 from par_speed _ _ _ _ _ _ _ _ _]; simp
  exact ⟨fun _ _ _ _ => rfl, fun j e _ _ => by rw [c, c]⟩
/-- nothing has a slope along the height; so two of them are near when their shapes are -/
lemma U_close {eta : ℝ} (e0 : 0 < eta) (h : ∀ i, |XX w0 (∑ j, M0 j) p' q' 1 i 1 - XX w0 (∑ j, M0 j) p q 1 i 1| ≤ eta) : Close eta 1 (U p q) (U p' q') := by
  have n : ∀ p q e, D 1 (U p q).N e = 0 := fun p q e => timeline (fun _ => 1) 0 e
  have s : ∀ p q i j e, D 1 (fun z => (U p q).h z i j) e = 0 := fun p q i j e => timeline (fun t => cut w0 (∑ j, M0 j) p q 1 t i j) 0 e
  have y : ∀ p q e, D 1 (U p q).Y e = 0 := fun p q e => timeline (fun _ => 1 * 0) 0 e
  have y0 : ∀ p q e, (U p q).Y e = 0 := fun p q e => mul_zero 1
  refine ⟨fun e _ => ⟨?_, by rw [n, n]; simpa using e0.le⟩, fun e he i j => ⟨?_, by rw [s, s]; simpa using e0.le⟩, fun e _ => ⟨by rw [y0, y0]; simpa using e0.le, by rw [y, y]; simpa using e0.le⟩⟩
  · change |(1 : ℝ) - 1| ≤ eta; simpa using e0.le
  · rw [U_h, U_h, he]
    by_cases g : i = j
    · simpa only [g, ite_true] using h j
    · simpa [g] using e0.le
/-- run with the beat turned round, the shape at the moment 1 is the same -/
lemma U_turn (h : |p'| = |p|) {e : Event} (he : e 0 = 1) : (U p' q).h e = (U p q).h e := by
  funext i j; rw [U_h, U_h, he, X_one, X_one, rm_abs h]
/-- in the same state the beat is the same -/
lemma beat_of {t : ℝ} (h : |p'| = |p|) (ht : 0 < t) (L : Look K0 t (U p q) (U p' q')) : p' = p := by
  let e : Event := Fin.cons t 0
  have he : 0 < e 0 := ht
  have s : ∀ i, stretch (U p' q') e i = stretch (U p q) e i := fun i => by unfold stretch; rw [L.usual e rfl, L.shape e rfl]
  have a := ((U_in p' q').2.2.2.2.2 e he)
  have b := ((U_in p q).2.2.2.2.2 e he)
  rw [s, s, b.1, rm_abs h, div_left_inj' b.2.ne'] at a
  linarith [a.1]
end

lemma ab1 : |(-1 : ℝ)| = |1| := by norm_num

/-- F1: the beat turned round -/
theorem _root_.LCC18.f1_false : ¬ F1 := fun F => by
  obtain ⟨a, b, c, d, i, -⟩ := U_in 1 0
  obtain ⟨-, -, c', d', -, -⟩ := U_in (-1) 0
  obtain ⟨eta, e0, H⟩ := F 1 w0 K0 (Ioi 0) 1 0 1 (U 1 0) isOpen_Ioi one_in one_pos a b (fun _ _ => contDiffAt_const) c d (i 1 one_pos)
  have o := H (Ioi 0) (U (-1) 0) isOpen_Ioi one_in subset_rfl c' d' (U_matter 1) (U_box ab1 one_pos) (fun e he => by rw [U_turn ab1 he]) (U_pace ab1 one_pos)
    (U_close e0 fun i => by rw [X_one, X_one, rm_abs ab1]; simpa using e0.le)
  exact absurd (beat_of ab1 one_pos o.look) (by norm_num)

/-- F3: the same two -/
theorem _root_.LCC18.f3_false : ¬ F3 := fun F => by
  obtain ⟨a, b, c, d, i, -⟩ := U_in 1 0
  obtain ⟨-, -, c', d', -, -⟩ := U_in (-1) 0
  have o := F 1 w0 K0 (Ioi 0) 1 0 1 (U 1 0) (U (-1) 0) isOpen_Ioi isPreconnected_Ioi one_in one_pos a b (fun _ _ => contDiffAt_const) c c' d d' (fun e he => U_turn ab1 he)
    (fun e he => by
      have h : 0 < e 0 := by rw [he]; exact one_pos
      simp only [U_stretch h]; exact KK_abs ab1)
    (fun _ _ _ _ => rfl) (fun j e _ _ => by rw [show (U 1 0).speed j e = 0 from par_speed _ _ _ _ _ _ _ _ _, show (U (-1) 0).speed j e = 0 from par_speed _ _ _ _ _ _ _ _ _])
    (fun s hs => U_pace ab1 hs) (fun s hs => i s hs) 1 one_in
  exact absurd (beat_of ab1 one_pos o.look) (by norm_num)

/-- F2: a little longer along e 2, as much shorter along e 3 -/
theorem _root_.LCC18.f2_false : ¬ F2 := fun F => by
  obtain ⟨a, b, c, d, i, -⟩ := U_in 1 0
  obtain ⟨eta, e0, H⟩ := F 1 w0 K0 (Ioi 0) 1 0 1 (U 1 0) isOpen_Ioi one_in one_pos a b (fun _ _ => contDiffAt_const) c d (i 1 one_pos)
  have r : 0 < rm 1 1 ^ (2 / 3 : ℝ) := Real.rpow_pos_of_pos (room_pos 1 Lp M0p one_pos) _
  have n : ∀ᶠ q in 𝓝 (0 : ℝ), ∀ i, |rm 1 1 ^ (2 / 3 : ℝ) * Real.exp (2 * (sg i * q)) - rm 1 1 ^ (2 / 3 : ℝ) * Real.exp (2 * (sg i * 0))| < eta := by
    refine eventually_all.2 fun i => ?_
    have : Continuous fun q : ℝ => |rm 1 1 ^ (2 / 3 : ℝ) * Real.exp (2 * (sg i * q)) - rm 1 1 ^ (2 / 3 : ℝ) * Real.exp (2 * (sg i * 0))| := by fun_prop
    exact this.continuousAt.eventually_lt continuousAt_const (by simpa using e0)
  obtain ⟨q, q0, hq⟩ := ((eventually_mem_nhdsWithin : ∀ᶠ q in 𝓝[≠] (0 : ℝ), q ∈ ({0}ᶜ : Set ℝ)).and (n.filter_mono nhdsWithin_le_nhds)).exists
  obtain ⟨-, -, c', d', -, -⟩ := U_in 1 q
  have o := H (Ioi 0) (U 1 q) isOpen_Ioi one_in subset_rfl c' d' (U_matter 1) (U_box rfl one_pos)
    (fun e he => by
      have h : 0 < e 0 := by rw [he]; exact one_pos
      rw [U_side (q := 0) rfl, U_stretch h, U_stretch h, U_stretch h, U_stretch h]) (U_pace rfl one_pos)
    (U_close e0 fun i => by rw [X_one, X_one]; exact (hq i).le)
  have s := congrFun (congrFun (o.look.shape (Fin.cons 1 0) rfl) 1) 1
  rw [U_h, U_h, ite_eq_left rfl, ite_eq_left rfl, show (Fin.cons 1 0 : Event) 0 = 1 from rfl, X_one, X_one] at s
  have := Real.exp_injective (mul_left_cancel₀ r.ne' s)
  simp [sg] at this
  exact q0 this

/-- F4: a universe that leans -/
theorem _root_.LCC18.f4_false : ¬ F4 := fun F => by
  obtain ⟨a, b, c, d, -, -⟩ := U_in 1 1
  have r : 0 < rm 1 1 ^ (2 / 3 : ℝ) := Real.rpow_pos_of_pos (room_pos 1 Lp M0p one_pos) _
  have s := ((F 1 w0 K0 (Ioi 0) 1 (U 1 1) isOpen_Ioi one_pos a c d).round (Fin.cons 1 0) one_in).1
  rw [U_h, U_h, ite_eq_left rfl, ite_eq_left rfl, show (Fin.cons 1 0 : Event) 0 = 1 from rfl, X_one, X_one] at s
  have := Real.exp_injective (mul_left_cancel₀ r.ne' s)
  have two : sg 1 = 1 ∧ sg 2 = -1 := ⟨by simp [sg], by simp [sg]⟩
  rw [two.1, two.2] at this; norm_num at this

/-- F7: both lengths the same at the moment 1, and parting -/
theorem _root_.LCC18.f7_false : ¬ F7 := fun F => by
  obtain ⟨a, b, c, d, -, g⟩ := U_in 1 0
  have s := F 1 w0 K0 (Ioi 0) 1 1 1 (U 1 0) isOpen_Ioi isPreconnected_Ioi one_in one_pos a c d fun e he => by
    rw [U_h, U_h, ite_eq_left rfl, ite_eq_left rfl, he, X_one, X_one]; simp
  have e := stretch_same isOpen_Ioi (fun e he => (s e he).trans (one_mul _)) (e := Fin.cons 1 0) one_in
  have h := g (Fin.cons 1 0) one_pos
  rw [e, sub_self] at h
  have : 0 < 2 * 1 / rm 1 ((Fin.cons 1 0 : Event) 0) := div_pos (by norm_num) h.2
  linarith [h.1]

/-! ### H5 from H1 and H2 -/
/-- what `One` says beside the universe that parts -/
lemma read_off {w : Law} {M m f : Fin k → ℝ} {p q t0 : ℝ} {J : Set ℝ} {S : Story k} (h : ∀ s ∈ J, One w (LCC3.spread M m f) s (parting w M m f p q t0) S) :
    ∀ e, e 0 ∈ J → S.N e = 1 ∧ S.F.y e = 0 ∧ LCC9.spread S.l e = 0 := fun e he =>
  ⟨(h _ he).told.clock e rfl, (h _ he).told.push e rfl, ((h _ he).helper e rfl).trans (LCC13.World.space_div 0 e)⟩

theorem _root_.LCC18.h5_of (h1 : H1) (h2 : H2) : H5 := by
  intro k w M m f A B p q t0 hl hL he ht hK hM hA h0 K U
  have c := parting_in w M m f A B p q t0 hl hL he ht hK hM hA h0
  obtain ⟨cs, cc, cm, cf, cw, -⟩ := id c
  refine ⟨c, fun J t S oJ pJ hJ tJ MS FS L P => ?_, fun t t0' => ?_⟩
  · have o := h1 k w K J A B t U S oJ pJ tJ hA cs cc (fun _ _ => ht.contDiffAt) (par_motion p q hL hM h0 hl ht oJ hJ) MS (par_sheets w M m f p q t0 _) FS L P fun s hs => cw s (hJ hs)
    exact ⟨o, read_off o⟩
  · obtain ⟨eta, e0, H⟩ := h2 k w K (Ioi 0) A B t U isOpen_Ioi t0' hA cs cc (fun _ _ => ht.contDiffAt) cm cf (cw t t0')
    refine ⟨eta, e0, fun I S oI pI tI hI MS FS Ma Bo Wa Cl P => ?_⟩
    have o := (H I S oI tI hI MS FS Ma Bo Wa (P t tI) Cl).2 pI P fun s hs => cw s (hI hs)
    exact ⟨o, read_off o⟩
end LCC18.Uni

#print axioms LCC18.parting_in
#print axioms LCC18.f1_false
#print axioms LCC18.f2_false
#print axioms LCC18.f3_false
#print axioms LCC18.f4_false
#print axioms LCC18.f5_false
#print axioms LCC18.f6_false
#print axioms LCC18.f7_false
#print axioms LCC18.h6
#print axioms LCC18.h5_of
