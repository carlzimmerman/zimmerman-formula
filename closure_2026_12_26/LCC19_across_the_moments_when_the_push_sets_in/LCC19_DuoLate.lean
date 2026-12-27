import LCC19_p18DuoLater
import LCC19_p18Beside1
import LCC19_Scale
/-! TWO MOTIONS WITH THE SAME MATTER, LENGTHS, CLOCK AND PUSH AT ONE MOMENT; nothing is asked of the pace of the slices at other moments. The slices of the second near that moment, their clock read at the pace of the first, are a family beside that of the first, in the sense of LCC18's `Duo`. -/
open MeasureTheory Set Filter Topology
namespace LCC19
open LCC18
open LCC15 hiding Fm LB LV Lb Lr Lw LQ Mov duo_later flat_mu flat_nu mov_of_look ofJ pace_flat
open LCC1 LCC2 LCC3
open LCC13
open LCC15.DuoL (Sm gather Od.sm ev lim on_num over_vol through both)
open LCC15.Later (tw_rd)
open LCC19.DuoL
open LCC18.DuoL hiding VJ bJ bwJ c_k densJ eqsJ exNr forms lowV sm_q
open LCC19.Scale (sc eqs nr)

section pace
variable {ι : Type*} {k : ℕ} {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {F : LCC18.Fm ι k}
lemma pc_pos (E : F.Eqs A c m h) (hA : 0 < A) (i : ι) : 0 < Rd A fun x => F.v i x * F.N i x :=
  intervalIntegral.intervalIntegral_pos_of_pos (((E.cv i).mul (E.cN i)).intervalIntegrable _ _) (fun x => mul_pos (E.v0 i x) (E.N0 i x)) hA
lemma pc_to {l : Filter ι} {o : ι → ℝ} {t : ι} (D : Nr A c m h l o F t) : Tendsto (fun i => Rd A fun x => F.v i x * F.N i x) l (𝓝 (Rd A fun x => F.v t x * F.N t x)) := by
  have a := (tw_rd D.hA.le (D.tv.mul D.tN) (fun _ => (D.E.cv t).mul (D.E.cN t)) fun i => (D.E.cv i).mul (D.E.cN i)).d
  refine Metric.tendsto_nhds.2 fun ε hε => (Od.sm a D.ol (ε / 2) (half_pos hε)).mono fun i hi => ?_
  rw [Real.dist_eq]; exact (hi 0).trans_lt (by linarith)
end pace

/-- TWO MOTIONS, ONE SLICE AT t: at the times near t they are two families in the sense of `Duo`, the clock of the second read at the pace of the first -/
theorem duo_late {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S S' : Story k} (oJ : IsOpen J) (ht : t ∈ J) (hA : 0 < A) (hK : Stuff K A) (hC : Carried K B)
    (M : Motion w K J A S) (M' : Motion w K J A S') (F : Sheets K J S) (F' : Sheets K J S') (W : Within w K A t S)
    (mv : Mov K A t S S') (eB : ∀ x, LB S' t x = LB S t x) (eN : ∀ x, LN S' t x = LN S t x) (eY : ∀ x, LY S' t x = LY S t x)
    {e : J → ℝ} (e0 : ∀ i, 0 ≤ e i) (et : Tendsto e (nearJ J t) (𝓝 0)) (hr : Od (nearJ J t) e fun i x => (ofJ w J S').r i x - (ofJ w J S).r i x)
    (hX : Od (nearJ J t) e fun i (p : Bit (Km K)) => (ofJ w J S').X i p.1.1 p.1.2 - (ofJ w J S).X i p.1.1 p.1.2)
    (hw : Od (nearJ J t) e fun i (p : Bit (Km K)) => (ofJ w J S').w i p.1.1 p.1.2 - (ofJ w J S).w i p.1.1 p.1.2)
    (hk : On (nearJ J t) e fun i => Lk S' i - Lk S i) (hV : On (nearJ J t) e fun i => LV S' A i - LV S A i) (hQ : Od (nearJ J t) e fun i x => (ofJ w J S').Q i x - (ofJ w J S).Q i x) (hU : Od (nearJ J t) e fun i x => (ofJ w J S').U i x - (ofJ w J S).U i x) :
    ∃ s : J → ℝ, s ⟨t, ht⟩ = 1 ∧ ∃ o : J → ℝ, LCC18.Fm.Duo A w.c (Km K) (Kh K) (nearJ J t) e o (ofJ w J S) (sc s (ofJ w J S')) := by
  obtain ⟨o1, p1, D1⟩ := exNr oJ hA hK M F ht
  obtain ⟨o2', p2', D2'⟩ := exNr oJ hA hK M' F' ht
  -- one state at t: lengths and the pull agree
  have eB' : ∀ x, deriv (LB S' t) x = deriv (LB S t) x := fun x => by rw [show LB S' t = LB S t from funext eB]
  have eN' : ∀ x, deriv (LN S' t) x = deriv (LN S t) x := fun x => by rw [show LN S' t = LN S t from funext eN]
  have eb : ∀ x, (ofJ w J S').b ⟨t, ht⟩ x = (ofJ w J S).b ⟨t, ht⟩ x := fun x => congrArg Real.exp (eB x)
  -- the number between the two paces
  have q1 := pc_pos D1.E hA; have q2 := pc_pos D2'.E hA
  have v12 : (Rd A fun x => (ofJ w J S').v ⟨t, ht⟩ x * (ofJ w J S').N ⟨t, ht⟩ x) = Rd A fun x => (ofJ w J S).v ⟨t, ht⟩ x * (ofJ w J S).N ⟨t, ht⟩ x := Rd_congr fun x => by
    unfold LCC18.Fm.v; rw [eb]; show Lr S' t x * _ * LN S' t x = Lr S t x * _ * LN S t x; rw [mv.r, eN]
  let s : J → ℝ := fun i => (Rd A fun x => (ofJ w J S).v i x * (ofJ w J S).N i x) / Rd A fun x => (ofJ w J S').v i x * (ofJ w J S').N i x
  have st : s ⟨t, ht⟩ = 1 := by show _ / _ = _; rw [v12, div_self (q1 _).ne']
  have sl : Tendsto s (nearJ J t) (𝓝 1) := by
    have := (pc_to D1).div (pc_to D2') (q2 _).ne'; rwa [v12, div_self (q1 _).ne'] at this
  have s0 : ∀ i, 0 < s i := fun i => div_pos (q1 i) (q2 i)
  have D2 := nr D2' p2' s0 st sl
  have one : ∀ y : ℝ, s ⟨t, ht⟩ * y = y := fun y => by rw [st, one_mul]
  have eg : ∀ x, (sc s (ofJ w J S')).g w.c ⟨t, ht⟩ x = (ofJ w J S).g w.c ⟨t, ht⟩ x := fun x => by
    show (ofJ w J S').g w.c ⟨t, ht⟩ x = _
    have a := (D1.E.tY ⟨t, ht⟩).d x
    have b := (D2'.E.tY ⟨t, ht⟩).d x
    rw [show (ofJ w J S').Y ⟨t, ht⟩ = (ofJ w J S).Y ⟨t, ht⟩ from funext eY] at b
    have q := b.unique a
    rw [eb, show (ofJ w J S').N ⟨t, ht⟩ x = (ofJ w J S).N ⟨t, ht⟩ x from eN x, show (ofJ w J S').r ⟨t, ht⟩ x = (ofJ w J S).r ⟨t, ht⟩ x from mv.r x] at q
    exact mul_left_cancel₀ (mul_pos (mul_pos (D1.E.N0 _ x) (D1.E.r0 _ x)) (LCC18.Fm.b0 _ _ x)).ne' q
  have emu : S'.F.mu (pt t 0) = S.F.mu (pt t 0) := (Beside.even_same hA hK oJ ht M M' F F' mv).1
  -- the common scale
  let o2 : J → ℝ := fun i => o2' i + |s i - 1|
  have p2 : ∀ i, 0 ≤ o2 i := fun i => add_nonneg (p2' i) (abs_nonneg _)
  let o : J → ℝ := fun i => o1 i + o2 i + e i
  have h1 : On (nearJ J t) o o1 := .le fun i => by rw [abs_of_nonneg (p1 i), abs_of_nonneg (add_nonneg (add_nonneg (p1 i) (p2 i)) (e0 i))]; show _ ≤ o1 i + o2 i + e i; linarith [p2 i, e0 i]
  have h2 : On (nearJ J t) o o2 := .le fun i => by rw [abs_of_nonneg (p2 i), abs_of_nonneg (add_nonneg (add_nonneg (p1 i) (p2 i)) (e0 i))]; show _ ≤ o1 i + o2 i + e i; linarith [p1 i, e0 i]
  have h3 : On (nearJ J t) o e := .le fun i => by rw [abs_of_nonneg (e0 i), abs_of_nonneg (add_nonneg (add_nonneg (p1 i) (p2 i)) (e0 i))]; show _ ≤ o1 i + o2 i + e i; linarith [p1 i, p2 i]
  have ol : Tendsto o (nearJ J t) (𝓝 0) := by simpa using (D1.ol.add D2.ol).add et
  -- numbers
  have low := lowV oJ hA hK M F ht
  have dmu : On (nearJ J t) e fun i : J => S'.F.mu (pt i 0) - S.F.mu (pt i 0) :=
    over_vol (V := fun i : J => LV S A i) (V' := fun i : J => LV S' A i) (fun i => flat_mu oJ hA hK M F i.2) (fun i => flat_mu oJ hA hK M' F' i.2) (on_num (lim (c_mu M' ht))) low hV
  have dnu : On (nearJ J t) e fun i : J => S'.F.nu (pt i 0) - S.F.nu (pt i 0) :=
    over_vol (V := fun i : J => LV S A i) (V' := fun i : J => LV S' A i) (fun i => flat_nu oJ hA hK M F i.2) (fun i => flat_nu oJ hA hK M' F' i.2) (on_num (lim (c_nu M' ht))) low hV
  have dth : On (nearJ J t) e fun i : J => w.thr (S'.F.mu (pt i 0)) - w.thr (S.F.mu (pt i 0)) :=
    through (M.thr (pt t 0) ht) (lim (c_mu M ht)) (by rw [← emu]; exact lim (c_mu M' ht)) dmu
  have dka : On (nearJ J t) e fun i : J => (Lk S' i ^ 2 / 3 - w.Lam) - (Lk S i ^ 2 / 3 - w.Lam) :=
    (On.bd_mul (((on_num (lim (c_k M' ht oJ hA hK))).add (on_num (lim (c_k M ht oJ hA hK)))).cmul (1 / 3)) hk).congr fun i => by ring
  have stf := fun j => stuff_flat hK j
  obtain ⟨cN, cB⟩ := forms oJ hA hK M F ht W
  exact ⟨s, st, o, {
    hA := hA
    E1 := D1.E
    E2 := D2.E
    m0 := fun j => (stf j).2.2.1
    mc := fun j => (stf j).1
    hc := fun j => (stf j).2.2.2.1.mul continuous_const
    hm := ⟨∑ j, |B| * |(K j).f|, Finset.sum_nonneg fun j _ => by positivity, fun j q => by
      have a : |Kc K j q| ≤ B * Km K j q := hC j _
      have m0 := (stf j).2.2.1 q
      have b : |Kc K j q| ≤ |B| * Km K j q := a.trans (mul_le_mul_of_nonneg_right (le_abs_self B) m0)
      have s := Finset.single_le_sum (f := fun j => |B| * |(K j).f|) (fun j _ => by positivity) (Finset.mem_univ j)
      unfold Kh; rw [abs_mul]
      calc |Kc K j q| * |(K j).f| ≤ |B| * Km K j q * |(K j).f| := mul_le_mul_of_nonneg_right b (abs_nonneg _)
        _ = |B| * |(K j).f| * Km K j q := by ring
        _ ≤ _ := mul_le_mul_of_nonneg_right s m0⟩
    e0 := e0
    o0 := fun i => add_nonneg (add_nonneg (p1 i) (p2 i)) (e0 i)
    ol := ol
    eo := h3
    r := hr
    X := hX
    w := hw
    ka := dka
    th := dth
    nu := dnu
    V := hV.congr fun i => by
      show _ = Rd A ((ofJ w J S').v i) - Rd A ((ofJ w J S).v i)
      rw [VJ oJ hA hK M F, VJ oJ hA hK M' F']
    Q := hQ
    U := hU
    pace := On.zero.congr fun i => by
      show 0 = (Rd A fun x => (ofJ w J S').v i x * (s i * (ofJ w J S').N i x)) - _
      rw [Rd_congr (g := fun x => s i * ((ofJ w J S').v i x * (ofJ w J S').N i x)) fun x => by ring, Rd_mul]
      show 0 = _ / _ * _ - _
      rw [div_mul_cancel₀ _ (q2 i).ne', sub_self]
    nB := both h1 h2 D1.B D2.B eB
    nB' := both h1 h2 D1.B' D2.B' eB'
    nN := both h1 h2 D1.N D2.N fun x => (one _).trans (eN x)
    nN' := both h1 h2 D1.N' D2.N' fun x => (one _).trans (eN' x)
    nY := both h1 h2 D1.Y D2.Y fun x => (one _).trans (eY x)
    ng := both h1 h2 D1.tg.d D2.tg.d eg
    br := D1.tr.bl
    lr := D1.lr
    bB := D1.tB.bl
    bB' := D1.tB'.bl
    bN := D1.tN.bl
    lN := D1.lN
    bN' := D1.tN'.bl
    bQ := D1.tQ.bl
    bU := D1.tU.bl
    bY := D1.tY.bl
    bg := D1.tg.bl
    bw := bwJ oJ hA hK M F ht
    bka := D1.tka.bl
    bth := D1.tth.bl
    bnu := D1.tnu.bl
    bc := D1.tc.bl
    d1 := densJ oJ hA hK M F ht
    d2 := densJ oJ hA hK M' F' ht
    kN := D1.kN cN
    kB := D1.kB cB }⟩
end LCC19
