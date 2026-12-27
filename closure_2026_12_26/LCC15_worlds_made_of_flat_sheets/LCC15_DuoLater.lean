import LCC15_DuoLater4
/-! TWO MOTIONS IN ONE STATE AT t are, at the times near t, two families in the sense of `Duo`. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
namespace DuoL
variable {ι : Type*} {l : Filter ι} {e : ι → ℝ}
/-- a number that is a fixed one over the volume moves no more than the volume -/
lemma over_vol {x x' V V' : ι → ℝ} {C : ℝ} (h : ∀ i, x i * V i = C) (h' : ∀ i, x' i * V' i = C) (b : On l (fun _ => 1) x') (low : ∃ c > 0, ∀ᶠ i in l, c ≤ V i) (d : On l e fun i => V' i - V i) : On l e fun i => x' i - x i := by
  obtain ⟨c, c0, low⟩ := low; obtain ⟨B, B0, b⟩ := b; obtain ⟨R, R0, d⟩ := d
  refine ⟨B * R / c, by positivity, ?_⟩
  filter_upwards [low, b, d] with i h1 h2 h3
  rw [abs_one, mul_one] at h2
  have eq : (x' i - x i) * V i = -(x' i * (V' i - V i)) := by linear_combination h' i - h i
  have V0 : 0 < V i := c0.trans_le h1
  have a : |x' i - x i| * V i ≤ B * (R * |e i|) := by
    have q : |x' i - x i| * V i = |(x' i - x i) * V i| := by rw [abs_mul, abs_of_pos V0]
    rw [q, eq, abs_neg, abs_mul]; exact mul_le_mul h2 h3 (abs_nonneg _) B0
  have a2 := (mul_le_mul_of_nonneg_left h1 (abs_nonneg (x' i - x i))).trans a
  rw [div_mul_eq_mul_div, le_div_iff₀ c0]; linarith
/-- through a function with one continuous slope where both go -/
lemma through {f : ℝ → ℝ} {a : ℝ} (hf : ContDiffAt ℝ 1 f a) {x x' : ι → ℝ} (h : Tendsto x l (𝓝 a)) (h' : Tendsto x' l (𝓝 a)) (d : On l e fun i => x' i - x i) : On l e fun i => f (x' i) - f (x i) := by
  obtain ⟨L, s, hs, H⟩ := hf.exists_lipschitzOnWith
  obtain ⟨C, C0, d⟩ := d
  refine ⟨L * C, by positivity, ?_⟩
  filter_upwards [h.eventually hs, h'.eventually hs, d] with i h1 h2 h3
  have a := H.dist_le_mul _ h2 _ h1
  rw [Real.dist_eq, Real.dist_eq] at a
  exact a.trans ((mul_le_mul_of_nonneg_left h3 L.coe_nonneg).trans_eq (mul_assoc _ _ _).symm)
/-- both near one function: near each other -/
lemma both {o o1 o2 : ι → ℝ} {f f' : ι → ℝ → ℝ} {g g' : ℝ → ℝ} (h1 : On l o o1) (h2 : On l o o2) (a : Od l o1 fun i x => f i x - g x) (b : Od l o2 fun i x => f' i x - g' x) (q : ∀ x, g' x = g x) : Od l o fun i x => f' i x - f i x :=
  ((b.trans h2).sub (a.trans h1)).congr fun i x => by rw [q x]; ring
end DuoL
open DuoL
set_option linter.unusedVariables false in
/-- TWO MOTIONS IN ONE STATE AT t: at the times near t they are two families in the sense of `Duo`, whatever number e bounds the differences of their moving data -/
theorem duo_later {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S S' : Story k} (oJ : IsOpen J) (ht : t ∈ J) (hA : 0 < A) (hK : Stuff K A) (hC : Carried K B)
    (hthr : ∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) (M : Motion w K J A S) (M' : Motion w K J A S') (F : Flat K J S) (F' : Flat K J S')
    (L : Look K t S S') (pc : ∀ s ∈ J, Pace A s S S') (W : ∀ s ∈ J, Within w K A s S)
    {e : J → ℝ} (e0 : ∀ i, 0 ≤ e i) (et : Tendsto e (nearJ J t) (𝓝 0)) (hr : Od (nearJ J t) e fun i x => (ofJ w J S').r i x - (ofJ w J S).r i x)
    (hX : Od (nearJ J t) e fun i (p : Bit (Km K)) => (ofJ w J S').X i p.1.1 p.1.2 - (ofJ w J S).X i p.1.1 p.1.2)
    (hw : Od (nearJ J t) e fun i (p : Bit (Km K)) => (ofJ w J S').w i p.1.1 p.1.2 - (ofJ w J S).w i p.1.1 p.1.2)
    (hk : On (nearJ J t) e fun i => Lk S' i - Lk S i) (hV : On (nearJ J t) e fun i => LV S' A i - LV S A i) (hQ : On (nearJ J t) e fun i => Rd A (LQ S' i) - Rd A (LQ S i)) :
    ∃ o : J → ℝ, Fm.Duo A w.c (Km K) (Kh K) (nearJ J t) e o (ofJ w J S) (ofJ w J S') := by
  obtain ⟨o1, p1, D1⟩ := exNr oJ hA hK M F ht
  obtain ⟨o2, p2, D2⟩ := exNr oJ hA hK M' F' ht
  -- one state at t: clock, push, lengths and the pull agree
  obtain ⟨T, -⟩ := look_told oJ ht hA hK hC M M' (pc t ht) (W t ht) L
  obtain ⟨mv, eB⟩ := mov_of_look oJ hA hK hC M M' F F' ht (pc t ht) (W t ht) L
  have eN : ∀ x, LN S' t x = LN S t x := fun x => T.clock (pt t x) rfl
  have eY : ∀ x, LY S' t x = LY S t x := fun x => by unfold LY Story.Y; rw [T.clock (pt t x) rfl, T.push (pt t x) rfl]
  have eB' : ∀ x, deriv (LB S' t) x = deriv (LB S t) x := fun x => by rw [show LB S' t = LB S t from funext eB]
  have eN' : ∀ x, deriv (LN S' t) x = deriv (LN S t) x := fun x => by rw [show LN S' t = LN S t from funext eN]
  have eb : ∀ x, (ofJ w J S').b ⟨t, ht⟩ x = (ofJ w J S).b ⟨t, ht⟩ x := fun x => congrArg Real.exp (eB x)
  have eg : ∀ x, (ofJ w J S').g w.c ⟨t, ht⟩ x = (ofJ w J S).g w.c ⟨t, ht⟩ x := fun x => by
    have a := (D1.E.tY ⟨t, ht⟩).d x
    have b := (D2.E.tY ⟨t, ht⟩).d x
    rw [show (ofJ w J S').Y ⟨t, ht⟩ = (ofJ w J S).Y ⟨t, ht⟩ from funext eY] at b
    have q := b.unique a
    rw [eb, show (ofJ w J S').N ⟨t, ht⟩ x = (ofJ w J S).N ⟨t, ht⟩ x from eN x, show (ofJ w J S').r ⟨t, ht⟩ x = (ofJ w J S).r ⟨t, ht⟩ x from mv.r x] at q
    exact mul_left_cancel₀ (mul_pos (mul_pos (D1.E.N0 _ x) (D1.E.r0 _ x)) (Fm.b0 _ _ x)).ne' q
  have emu : S'.F.mu (pt t 0) = S.F.mu (pt t 0) := (T.even (pt t 0) rfl).2.2
  -- the common scale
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
    (On.bd_mul (((on_num (lim (c_k M' ht))).add (on_num (lim (c_k M ht)))).cmul (1 / 3)) hk).congr fun i => by ring
  have st := fun j => stuff_flat hK j
  obtain ⟨cN, cB⟩ := forms oJ hA hK M F ht (W t ht)
  exact ⟨o, {
    hA := hA
    E1 := D1.E
    E2 := D2.E
    m0 := fun j => (st j).2.2.1
    mc := fun j => (st j).1
    hc := fun j => (st j).2.2.2.1.mul continuous_const
    hm := ⟨∑ j, |B| * |(K j).f|, Finset.sum_nonneg fun j _ => by positivity, fun j q => by
      have a : |Kc K j q| ≤ B * Km K j q := hC j _
      have m0 := (st j).2.2.1 q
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
    V := hV.congr fun i => by rw [VJ oJ hA hK M F, VJ oJ hA hK M' F']
    Q := hQ
    pace := On.zero.congr fun i => by
      have a := pace_flat oJ hA hK hC M M' F F' i.2 (pc i i.2)
      have v : ∀ {S : Story k}, Motion w K J A S → Flat K J S → Rd A (fun x => (ofJ w J S).v i x * (ofJ w J S).N i x) = Rd A fun x => Lr S i x * Lb S i x ^ 3 * LN S i x := fun M F =>
        Rd_congr fun x => by unfold Fm.v; rw [bJ oJ hA hK M F]; rfl
      rw [v M F, v M' F', a, sub_self]
    nB := both h1 h2 D1.B D2.B eB
    nB' := both h1 h2 D1.B' D2.B' eB'
    nN := both h1 h2 D1.N D2.N eN
    nN' := both h1 h2 D1.N' D2.N' eN'
    nY := both h1 h2 D1.Y D2.Y eY
    ng := both h1 h2 D1.tg.d D2.tg.d eg
    br := D1.tr.bl
    lr := D1.lr
    bB := D1.tB.bl
    bB' := D1.tB'.bl
    bN := D1.tN.bl
    lN := D1.lN
    bN' := D1.tN'.bl
    bQ := D1.tQ.bl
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
end LCC15
