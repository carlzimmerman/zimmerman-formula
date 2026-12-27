import LCC19_ShutBd
import LCC19_p18DuoLater
/-! TWO WORLDS NEAR A MOMENT OF Z AT WHICH THEY ARE IN ONE STATE AGAIN AND AGAIN are, at the other times near it, two families in the sense of `Duo`. What for an ordinary moment is told by the state at that moment itself (LCC19_p18DuoLater) is here told by the times at which they are in one state. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC1 LCC2 LCC3 LCC13
open LCC15 (pt Rd Rd_congr Tst Bd Lo Od On Bit nearJ gs gs_lip Km Kc Kh Within LX LN LY Lk stuff_flat Carried Look)
open LCC18 (Sheets Lb Lr LB LP Lw LV)
open LCC18.Rate (bb)
open LCC18.NearF (rr lb uf pp)
open LCC15.DuoL (Sm gather lim on_num over_vol through)
open LCC19.DuoL (bJ VJ)
namespace Shut
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z : Set ℝ} {A B z : ℝ} {S S' : Story k}
/-- what comes near two functions of the height, and is the same again and again, is as near as one likes -/
lemma small_of {F1 F2 : ℝ → ℝ → ℝ} {a b : ℝ → ℝ} (h1 : ∀ ε : ℝ, 0 < ε → ∀ᶠ s in 𝓝[≠] z, ∀ x, |F1 s x - a x| ≤ ε) (h2 : ∀ ε : ℝ, 0 < ε → ∀ᶠ s in 𝓝[≠] z, ∀ x, |F2 s x - b x| ≤ ε)
    (fr : ∃ᶠ s in 𝓝[≠] z, ∀ x, F2 s x = F1 s x) {ε : ℝ} (hε : 0 < ε) : ∀ᶠ s in 𝓝[≠] z, ∀ x, |F2 s x - F1 s x| ≤ ε := by
  have q : ∀ x, b x = a x := fun x => by
    by_contra n
    have p : 0 < |b x - a x| := abs_pos.2 (sub_ne_zero.2 n)
    obtain ⟨s, h, c, d⟩ := (fr.and_eventually ((h1 _ (by linarith : 0 < |b x - a x| / 4)).and (h2 _ (by linarith : 0 < |b x - a x| / 4)))).exists
    have c := c x; have d := d x; rw [h x] at d
    have t := abs_sub_le (b x) (F1 s x) (a x)
    rw [abs_sub_comm (b x) (F1 s x)] at t; linarith
  filter_upwards [h1 _ (half_pos hε), h2 _ (half_pos hε)] with s c d x
  have c := abs_le.1 (c x); have d := abs_le.1 (d x); rw [q x] at d
  rw [abs_le]; constructor <;> linarith [c.1, c.2, d.1, d.2]
/-- a field without jumps, read at one height -/
lemma to_z {f : Event → ℝ} (h : Cont J A f) (hz : z ∈ J) (x : ℝ) : ContinuousAt (fun s => f (pt s x)) z :=
  ContinuousAt.comp (f := fun s => pt s x) (h.ca (pt z x) hz) (LCC15.pt_cd.continuous.comp (by fun_prop : Continuous fun s : ℝ => (s, x))).continuousAt
namespace Flat
variable (H : Flat w K J Z A S) (H' : Flat w K J Z A S')
include H
/-- the pull comes near one function of the height -/
lemma g_unif (hz : z ∈ J ∩ Z) {m : ℝ} (hm : S.F.mu (pt z 0) = m) (th : ContinuousAt w.thr m) (ε : ℝ) (hε : 0 < ε) :
    ∀ᶠ s in 𝓝[≠] z, ∀ x, |gs w.c (w.thr (S.F.mu (pt s 0))) (pp S (pt s x) / bb S (pt s x) ^ 2) - gs w.c (w.thr m) (pp S (pt z x) / bb S (pt z x) ^ 2)| ≤ ε := by
  have G0 := w.c.hG; have pi := Real.pi_pos; have he := w.c.he; have a0 := w.c.ha
  have c1 : ContinuousAt (fun s => w.thr (S.F.mu (pt s 0))) z := ContinuousAt.comp (f := fun s => S.F.mu (pt s 0)) (by rw [hm]; exact th) (to_z (cmu H.j) hz.1 0)
  have e1 : 0 < ε * w.c.eps / (2 * w.c.a0) := by positivity
  have e2 : 0 < ε * w.c.eps / (2 * (4 * Real.pi * w.c.G)) := by positivity
  filter_upwards [nhdsWithin_le_nhds (Metric.continuousAt_iff'.1 c1 _ e1), nhdsWithin_le_nhds (H.close H.cflux hz.1 e2)] with s h1 h2 x
  rw [Real.dist_eq, hm] at h1
  refine (gs_lip w.c (w.pos _) (w.pos _) _ _).trans ?_
  rw [div_le_iff₀ he]
  have k1 := mul_le_mul_of_nonneg_left h1.le a0.le
  have k2 := mul_le_mul_of_nonneg_left (h2 x) (by positivity : 0 ≤ 4 * Real.pi * w.c.G)
  have q1 : w.c.a0 * (ε * w.c.eps / (2 * w.c.a0)) = ε * w.c.eps / 2 := by field_simp
  have q2 : 4 * Real.pi * w.c.G * (ε * w.c.eps / (2 * (4 * Real.pi * w.c.G))) = ε * w.c.eps / 2 := by field_simp
  rw [q1] at k1; rw [q2] at k2; linarith
include H'
/-- at the times of one state: clock, push, lengths, their slopes and the pull are the same -/
theorem same_at (hC : Carried K B) {s : ℝ} (hs : s ∈ J \ Z) (L : Look K s S S') (pc : Pace A s S S') (W : Within w K A s S) :
    (∀ x, lb S' (pt s x) = lb S (pt s x)) ∧ (∀ x, D 1 (lb S') (pt s x) = D 1 (lb S) (pt s x)) ∧ (∀ x, S'.N (pt s x) = S.N (pt s x)) ∧ (∀ x, D 1 S'.N (pt s x) = D 1 S.N (pt s x)) ∧ (∀ x, S'.Y (pt s x) = S.Y (pt s x)) ∧
      (∀ x, gs w.c (w.thr (S'.F.mu (pt s 0))) (pp S' (pt s x) / bb S' (pt s x) ^ 2) = gs w.c (w.thr (S.F.mu (pt s 0))) (pp S (pt s x) / bb S (pt s x) ^ 2)) ∧ S'.F.mu (pt s 0) = S.F.mu (pt s 0) := by
  obtain ⟨T, -⟩ := look_told H.U hs H.hA H.hK hC H.M H'.M pc W L
  obtain ⟨mv, eB⟩ := mov_of_look H.U H.hA H.hK hC H.M H'.M H.F' H'.F' hs pc W L
  have eN : ∀ x, LN S' s x = LN S s x := fun x => T.clock (pt s x) rfl
  have eY : ∀ x, LY S' s x = LY S s x := fun x => by unfold LCC15.LY Story.Y; rw [T.clock (pt s x) rfl, T.push (pt s x) rfl]
  refine ⟨eB, fun x => ?_, eN, fun x => ?_, eY, fun x => ?_, (T.even (pt s 0) rfl).2.2⟩
  · rw [← NearF.dB H.M hs x, ← NearF.dB H'.M hs x, show LB S' s = LB S s from funext eB]
  · rw [← NearF.dN H.M hs x, ← NearF.dN H'.M hs x, show LN S' s = LN S s from funext eN]
  · have a := ((H.E (w := w)).tY ⟨s, hs⟩).d x
    have b := ((H'.E (w := w)).tY ⟨s, hs⟩).d x
    rw [show (LCC18.ofJ w (J \ Z) S').Y ⟨s, hs⟩ = (LCC18.ofJ w (J \ Z) S).Y ⟨s, hs⟩ from funext eY] at b
    have q := b.unique a
    have eb : bb S' (pt s x) = bb S (pt s x) := by
      rw [← H'.b_eq (w := w) ⟨s, hs⟩ x, ← H.b_eq (w := w) ⟨s, hs⟩ x]; exact congrArg Real.exp (eB x)
    rw [H.b_eq, H'.b_eq, eb, show (LCC18.ofJ w (J \ Z) S').N ⟨s, hs⟩ x = (LCC18.ofJ w (J \ Z) S).N ⟨s, hs⟩ x from eN x, show (LCC18.ofJ w (J \ Z) S').r ⟨s, hs⟩ x = (LCC18.ofJ w (J \ Z) S).r ⟨s, hs⟩ x from mv.r x] at q
    have r := mul_left_cancel₀ (mul_pos (mul_pos ((H.E (w := w)).N0 _ x) ((H.E (w := w)).r0 _ x)) (b_pos H.j (e := pt s x) hs.1)).ne' q
    unfold LCC18.Fm.g at r; rw [H.p_eq, H'.p_eq] at r; exact r
/-- TWO WORLDS NEAR z, IN ONE STATE AGAIN AND AGAIN THERE -/
theorem duo (hz : z ∈ J ∩ Z) (hC : Carried K B) (hthr : ContDiffAt ℝ 1 w.thr (S.F.mu (pt z 0))) (fr : ∃ᶠ s in 𝓝[≠] z, Look K s S S')
    (pc : ∀ s ∈ J \ Z, Pace A s S S') (W : ∀ s ∈ J \ Z, Within w K A s S) (I : Inside w K A z S)
    {e : ↥(J \ Z) → ℝ} (e0 : ∀ i, 0 ≤ e i) (et : Tendsto e (nearJ (J \ Z) z) (𝓝 0)) (hr : Od (nearJ (J \ Z) z) e fun i x => (LCC18.ofJ w (J \ Z) S').r i x - (LCC18.ofJ w (J \ Z) S).r i x)
    (hX : Od (nearJ (J \ Z) z) e fun i (p : Bit (Km K)) => (LCC18.ofJ w (J \ Z) S').X i p.1.1 p.1.2 - (LCC18.ofJ w (J \ Z) S).X i p.1.1 p.1.2)
    (hw : Od (nearJ (J \ Z) z) e fun i (p : Bit (Km K)) => (LCC18.ofJ w (J \ Z) S').w i p.1.1 p.1.2 - (LCC18.ofJ w (J \ Z) S).w i p.1.1 p.1.2)
    (hk : On (nearJ (J \ Z) z) e fun i => Lk S' i - Lk S i) (hV : On (nearJ (J \ Z) z) e fun i => LV S' A i - LV S A i) (hQ : Od (nearJ (J \ Z) z) e fun i x => (LCC18.ofJ w (J \ Z) S').Q i x - (LCC18.ofJ w (J \ Z) S).Q i x) (hU : Od (nearJ (J \ Z) z) e fun i x => (LCC18.ofJ w (J \ Z) S').U i x - (LCC18.ofJ w (J \ Z) S).U i x) :
    ∃ o : ↥(J \ Z) → ℝ, LCC18.Fm.Duo A w.c (Km K) (Kh K) (nearJ (J \ Z) z) e o (LCC18.ofJ w (J \ Z) S) (LCC18.ofJ w (J \ Z) S') := by
  have hA := H.hA; have hK := H.hK
  -- the times of one state
  have f1 : ∃ᶠ s in 𝓝[≠] z, (∀ x, lb S' (pt s x) = lb S (pt s x)) ∧ (∀ x, D 1 (lb S') (pt s x) = D 1 (lb S) (pt s x)) ∧ (∀ x, S'.N (pt s x) = S.N (pt s x)) ∧ (∀ x, D 1 S'.N (pt s x) = D 1 S.N (pt s x)) ∧ (∀ x, S'.Y (pt s x) = S.Y (pt s x)) ∧
      (∀ x, gs w.c (w.thr (S'.F.mu (pt s 0))) (pp S' (pt s x) / bb S' (pt s x) ^ 2) = gs w.c (w.thr (S.F.mu (pt s 0))) (pp S (pt s x) / bb S (pt s x) ^ 2)) ∧ S'.F.mu (pt s 0) = S.F.mu (pt s 0) :=
    (fr.and_eventually (near_off H.oJ H.ap hz.1)).mono fun s h => H.same_at H' hC h.2 h.1 (pc s h.2) (W s h.2)
  -- the mean charges are the same at z
  have cm := to_z (cmu H.j) hz.1 0
  have cm' := to_z (cmu H'.j) hz.1 0
  have emu : S'.F.mu (pt z 0) = S.F.mu (pt z 0) := by
    by_contra n
    have a := nhdsWithin_le_nhds (s := {z}ᶜ) ((cm'.sub cm).eventually_ne (sub_ne_zero.2 n))
    obtain ⟨s, h, k⟩ := (f1.and_eventually a).exists
    exact k (sub_eq_zero.2 h.2.2.2.2.2.2)
  have small : ∀ {f f' : Event → ℝ}, Fine J Z A f → Fine J Z A f' → (∃ᶠ s in 𝓝[≠] z, ∀ x, f' (pt s x) = f (pt s x)) → Sm (nearJ (J \ Z) z) fun (i : ↥(J \ Z)) x => f' (pt i x) - f (pt i x) := fun {f f'} h h' q ε hε => by
    obtain ⟨a, -, ha⟩ := h.unif H.oJ H.ap hA hz.1
    obtain ⟨b, -, hb⟩ := h'.unif H.oJ H.ap hA hz.1
    exact ev hz.2 (small_of ha hb q hε)
  obtain ⟨o1, p1, l1, a⟩ := gather (l := nearJ (J \ Z) z) (f := ![fun (i : ↥(J \ Z)) x => lb S' (pt i x) - lb S (pt i x), fun (i : ↥(J \ Z)) x => D 1 (lb S') (pt i x) - D 1 (lb S) (pt i x), fun (i : ↥(J \ Z)) x => S'.N (pt i x) - S.N (pt i x),
      fun (i : ↥(J \ Z)) x => D 1 S'.N (pt i x) - D 1 S.N (pt i x), fun (i : ↥(J \ Z)) x => S'.Y (pt i x) - S.Y (pt i x),
      fun (i : ↥(J \ Z)) x => gs w.c (w.thr (S'.F.mu (pt i 0))) (pp S' (pt i x) / bb S' (pt i x) ^ 2) - gs w.c (w.thr (S.F.mu (pt i 0))) (pp S (pt i x) / bb S (pt i x) ^ 2)]) (by
    intro j; fin_cases j
    · exact small (clb H.j).fine (clb H'.j).fine (f1.mono fun s h => h.1)
    · exact small H.s_dlb.o H'.s_dlb.o (f1.mono fun s h => h.2.1)
    · exact small (cN H.j).fine (cN H'.j).fine (f1.mono fun s h => h.2.2.1)
    · exact small H.s_N.s H'.s_N.s (f1.mono fun s h => h.2.2.2.1)
    · exact small (cY H.j).fine (cY H'.j).fine (f1.mono fun s h => h.2.2.2.2.1)
    · exact fun ε hε => ev hz.2 (small_of (H.g_unif hz rfl hthr.continuousAt) (H'.g_unif hz emu hthr.continuousAt) (f1.mono fun s h => h.2.2.2.2.2.1) hε))
  -- the common scale
  let o : ↥(J \ Z) → ℝ := fun i => o1 i + e i
  have h1 : On (nearJ (J \ Z) z) o o1 := .le fun i => by rw [abs_of_nonneg (p1 i), abs_of_nonneg (add_nonneg (p1 i) (e0 i))]; show _ ≤ o1 i + e i; linarith [e0 i]
  have h3 : On (nearJ (J \ Z) z) o e := .le fun i => by rw [abs_of_nonneg (e0 i), abs_of_nonneg (add_nonneg (p1 i) (e0 i))]; show _ ≤ o1 i + e i; linarith [p1 i]
  have ol : Tendsto o (nearJ (J \ Z) z) (𝓝 0) := by simpa using l1.add et
  -- numbers
  have low : ∃ c > 0, ∀ᶠ i : ↥(J \ Z) in nearJ (J \ Z) z, c ≤ LV S A i := by
    obtain ⟨c, c0, h⟩ := H.lv (w := w) hz
    refine ⟨A * c, by positivity, h.mono fun i hi => ?_⟩
    rw [← VJ (w := w) H.U hA hK H.M H.F']
    have := LCC15.Rd_mono hA.le (continuous_const (y := c)) ((H.E (w := w)).cv i) hi
    rwa [LCC15.Rd_const] at this
  have lm : Tendsto (fun i : ↥(J \ Z) => S.F.mu (pt i 0)) (nearJ (J \ Z) z) (𝓝 (S.F.mu (pt z 0))) := lim cm
  have lm' : Tendsto (fun i : ↥(J \ Z) => S'.F.mu (pt i 0)) (nearJ (J \ Z) z) (𝓝 (S'.F.mu (pt z 0))) := lim cm'
  have dmu : On (nearJ (J \ Z) z) e fun i : ↥(J \ Z) => S'.F.mu (pt i 0) - S.F.mu (pt i 0) :=
    over_vol (V := fun i : ↥(J \ Z) => LV S A i) (V' := fun i : ↥(J \ Z) => LV S' A i) (fun i => flat_mu H.U hA hK H.M H.F' i.2) (fun i => flat_mu H.U hA hK H'.M H'.F' i.2) (on_num lm') low hV
  have dnu : On (nearJ (J \ Z) z) e fun i : ↥(J \ Z) => S'.F.nu (pt i 0) - S.F.nu (pt i 0) :=
    over_vol (V := fun i : ↥(J \ Z) => LV S A i) (V' := fun i : ↥(J \ Z) => LV S' A i) (fun i => flat_nu H.U hA hK H.M H.F' i.2) (fun i => flat_nu H.U hA hK H'.M H'.F' i.2) (on_num (lim (to_z (cnu H'.j) hz.1 0))) low hV
  have dth : On (nearJ (J \ Z) z) e fun i : ↥(J \ Z) => w.thr (S'.F.mu (pt i 0)) - w.thr (S.F.mu (pt i 0)) := through hthr lm (by rw [← emu]; exact lm') dmu
  have num : ∀ {f : ↥(J \ Z) → ℝ}, (Bd (nearJ (J \ Z) z) fun i (_ : ℝ) => f i) → On (nearJ (J \ Z) z) (fun _ => 1) f := fun h => h.od1.num
  have dka : On (nearJ (J \ Z) z) e fun i : ↥(J \ Z) => (Lk S' i ^ 2 / 3 - w.Lam) - (Lk S i ^ 2 / 3 - w.Lam) :=
    (On.bd_mul (((num (H'.bk hz)).add (num (H.bk hz))).cmul (1 / 3)) hk).congr fun i => by ring
  have st := fun j => stuff_flat hK j
  have bv : ∀ i : ↥(J \ Z), (LCC18.ofJ w (J \ Z) S).b i = Lb S i := fun i => funext (bJ H.U hA hK H.M H.F' i)
  exact ⟨o, {
    hA := hA
    E1 := H.E
    E2 := H'.E
    m0 := fun j => (st j).2.2.1
    mc := fun j => (st j).1
    hc := fun j => (st j).2.2.2.1.mul continuous_const
    hm := ⟨∑ j, |B| * |(K j).f|, Finset.sum_nonneg fun j _ => by positivity, fun j q => by
      have a : |Kc K j q| ≤ B * Km K j q := hC j _
      have m0 := (st j).2.2.1 q
      have b : |Kc K j q| ≤ |B| * Km K j q := a.trans (mul_le_mul_of_nonneg_right (le_abs_self B) m0)
      have s := Finset.single_le_sum (f := fun j => |B| * |(K j).f|) (fun j _ => by positivity) (Finset.mem_univ j)
      unfold LCC15.Kh; rw [abs_mul]
      calc |Kc K j q| * |(K j).f| ≤ |B| * Km K j q * |(K j).f| := mul_le_mul_of_nonneg_right b (abs_nonneg _)
        _ = |B| * |(K j).f| * Km K j q := by ring
        _ ≤ _ := mul_le_mul_of_nonneg_right s m0⟩
    e0 := e0
    o0 := fun i => add_nonneg (p1 i) (e0 i)
    ol := ol
    eo := h3
    r := hr
    X := hX
    w := hw
    ka := dka
    th := dth
    nu := dnu
    V := hV.congr fun i => by rw [VJ H.U hA hK H.M H.F', VJ H.U hA hK H'.M H'.F']
    Q := hQ
    U := hU
    pace := On.zero.congr fun i => by
      have a := pace_flat H.U hA hK hC H.M H'.M H.F' H'.F' i.2 (pc i i.2)
      have v : ∀ {S : Story k}, Motion w K (J \ Z) A S → Sheets K (J \ Z) S → Rd A (fun x => (LCC18.ofJ w (J \ Z) S).v i x * (LCC18.ofJ w (J \ Z) S).N i x) = Rd A fun x => Lr S i x * Lb S i x ^ 3 * LN S i x := fun M F =>
        Rd_congr fun x => by unfold LCC18.Fm.v; rw [bJ H.U hA hK M F]; rfl
      rw [v H.M H.F', v H'.M H'.F', a, sub_self]
    nB := (a 0).trans h1
    nB' := ((a 1).trans h1).congr fun i x => by
      show _ = deriv (LB S' i) x - deriv (LB S i) x
      rw [NearF.dB H.M i.2 x, NearF.dB H'.M i.2 x]; rfl
    nN := (a 2).trans h1
    nN' := ((a 3).trans h1).congr fun i x => by
      show _ = deriv (LN S' i) x - deriv (LN S i) x
      rw [NearF.dN H.M i.2 x, NearF.dN H'.M i.2 x]; rfl
    nY := (a 4).trans h1
    ng := ((a 5).trans h1).congr fun i x => by
      unfold LCC18.Fm.dg LCC18.Fm.g; rw [H.p_eq, H'.p_eq]; rfl
    br := H.br hz
    lr := H.lr hz
    bB := H.bB hz
    bB' := H.bB' hz
    bN := H.bN hz
    lN := H.lN hz
    bN' := H.bN' hz
    bQ := H.bQ hz
    bU := H.bU hz
    bY := H.bY hz
    bg := H.bg hz
    bw := (H.bw hz).at fun _ (p : Bit (Km K)) => p.1
    bka := H.bka hz
    bth := (on_num (lim (ContinuousAt.comp (f := fun s => S.F.mu (pt s 0)) (g := w.thr) hthr.continuousAt cm))).fn.bd1
    bnu := H.bnu hz
    bc := H.bc hz
    d1 := H.dens hz
    d2 := H'.dens hz
    kN := by
      obtain ⟨c0, c00, C0, C00, h⟩ := H.kN_near hz.1 W I
      refine ⟨c0, c00, C0, C00, (ev hz.2 h).mono fun i h => ?_⟩
      unfold LCC18.Fm.v; rw [bv i]; exact h
    kB := by
      obtain ⟨c0, c00, h⟩ := H.kB_near hz.1 hthr.continuousAt W I
      refine ⟨c0, c00, (ev hz.2 h).mono fun i h => ?_⟩
      unfold LCC18.Fm.v LCC18.Fm.H LCC18.Fm.p; rw [bv i]; exact h }⟩
end Flat
end Shut
end LCC19
