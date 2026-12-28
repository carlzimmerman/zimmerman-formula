import LCC20_All
/-! BESIDE THE FROZEN TEXT, proved after it. Two readers wrote these in the main, as tests of what the statements say. They correct the words of the frozen text in some places.
`names_and_firm`: WHAT LCC19'S RULE AMOUNTS TO. For a world made of pieces, within the limits, `Passes` holds if and only if the four names are in order and the action is stationary at the moments, too, under changes of lengths and places.
`firm_iff`: for a world made of pieces, that the action is stationary at the moments under changes of lengths and places says that k_ij and the speed of matter with rest mass (by the clock's own time) do not jump there, AND NOTHING ELSE. No names, no limits, any shape.
`even_told`: two of the three even numbers, nu and mu, CANNOT jump in a world made of pieces. Each is a total charge over the slice's volume, and the volume does not jump where the lengths do not. The action at the moments, the names and the limits have no part in it.
`quiet_side`: from a side on which the push acts nowhere its potential and the third even number, kap, come to zero, with nothing asked at the moment.
`silent`: in a world that the action allows, where clock's rate and potential are alike at every place of each slice, the push acts nowhere. All worlds written out in LCC20_ShutA to ShutD are of this kind.
`met`: some world, taken as both worlds of R3, meets all that R3 asks, and all that R5 asks, and is no motion of LCC19's first set: the one of F5, whose numbering has a corner. No push acts in it. Two different worlds are not shown.
`pace_needed`: R3 IS FALSE IF THE TWO WORLDS ARE NUMBERED ALIKE AT THE ONE TIME t ONLY.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC15 (Carried Within Look)
open LCC18 (Sheets)
open LCC19 (Apart Inside Acts)
open LCC19.Whole LCC19.Cut
open LCC10 (Shape Real3 mix qi up)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z : Set ℝ} {A : ℝ} {S : Story k}

/-! ### Two of the three even numbers -/
/-- the volume of the slices has no jump at a moment where the lengths have none -/
lemma bulk_lim (M : LCC19.Motion w K (J \ Z) A S) {z : ℝ} (c : ∀ e : Event, e 0 = z → ContinuousAt S.h e) {O : Set ℝ} (nr : ∀ᶠ s in 𝓝[O] z, s ∈ J \ Z) :
    Tendsto (fun s => bulk A s S) (𝓝[O] z) (𝓝 (bulk A z S)) := by
  refine sum_lim (G := S.root) (G0 := S.root) (nr.mono fun s hs => (LCC19.troot M hs).cs) fun e he => ?_
  exact lim_root ((c e he).tendsto.mono_left At_le)
/-- on such a slice the volume is not zero -/
lemma bulk_ne (hA : 0 < A) (M : LCC19.Motion w K (J \ Z) A S) {z : ℝ} (c : ∀ e : Event, e 0 = z → ContinuousAt S.h e ∧ Real3 (S.h e)) : bulk A z S ≠ 0 := by
  have rc : Cs z S.root := fun e he => by
    have := lim_root (S := S) (l := 𝓝 e) (h := S.h e) (c e he).1; exact this
  exact (Sum_pos hA rc (LCC19.glue_root M) fun e he => Real.sqrt_pos.2 (LCC10.real_det (c e he).2)).ne'

/-- NU AND MU CANNOT JUMP at a moment of Z: from before and from after nu comes to the calm charge over the volume of the slice, mu to the charge over the volume. Used are two lines of `Halves` alone, the motion between the moments and lengths that do not jump -/
theorem even_told (oJ : IsOpen J) (ap : Apart J Z) (hA : 0 < A) (hK : Stuff K A) (between : LCC19.Motion w K (J \ Z) A S)
    (shape : ∀ e, e 0 ∈ J ∩ Z → ContinuousAt S.h e ∧ Real3 (S.h e)) :
    ∀ e, e 0 ∈ J ∩ Z → (Before S.F.nu e (calm K A (e 0) S) ∧ After S.F.nu e (calm K A (e 0) S)) ∧ Before S.F.mu e (charge K A (e 0) S) ∧ After S.F.mu e (charge K A (e 0) S) := by
  intro e he
  have oO := LCC19.Shut.open_off oJ ap
  have c : ∀ u : Event, u 0 = e 0 → ContinuousAt S.h u ∧ Real3 (S.h u) := fun u hu => shape u (by rw [hu]; exact he)
  have side : ∀ {O : Set ℝ}, O ⊆ {e 0}ᶜ → Tendsto S.F.nu (At O e) (𝓝 (calm K A (e 0) S)) ∧ Tendsto S.F.mu (At O e) (𝓝 (charge K A (e 0) S)) := fun {O} sO => by
    have nr : ∀ᶠ s in 𝓝[O] (e 0), s ∈ J \ Z := (LCC19.Shut.near_off oJ ap he.1).filter_mono (nhdsWithin_mono _ sO)
    have b := bulk_lim between (fun u hu => (c u hu).1) nr
    have b0 := bulk_ne hA between c
    have n1 : Tendsto (fun s => calm K A s S) (𝓝[O] (e 0)) (𝓝 (calm K A (e 0) S)) := tendsto_const_nhds.div b b0
    have n2 : Tendsto (fun s => charge K A s S) (𝓝[O] (e 0)) (𝓝 (charge K A (e 0) S)) := tendsto_const_nhds.div b b0
    have ev := At_ev (e := e) nr
    exact ⟨(n1.comp At_time).congr' (ev.mono fun u hu => (LCC19.nu_num oO hA hK between hu rfl).symm),
      (n2.comp At_time).congr' (ev.mono fun u hu => (LCC19.mu_num oO hA hK between hu rfl).symm)⟩
  have a1 := side (O := Iio (e 0)) fun s hs => ne_of_lt hs
  have a2 := side (O := Ioi (e 0)) fun s hs => ne_of_gt hs
  exact ⟨⟨a1.1, a2.1⟩, a1.2, a2.2⟩

/-! ### What the action's word at the moments is worth -/
/-- the speed by the clock's own time tells the momentum per rest mass -/
lemma mom_of_speed {h : Shape} {a a' : ℝ} {u u' : Space} (a0 : 0 < a) (a0' : 0 < a') (q : ∀ i, u i / a = u' i / a') (i : Fin 3) :
    (∑ l, h i l * u l) / √(a ^ 2 - LCC13.sq h u) = (∑ l, h i l * u' l) / √(a' ^ 2 - LCC13.sq h u') := by
  have key : ∀ {b : ℝ} {v : Space}, 0 < b → (∑ l, h i l * v l) / √(b ^ 2 - LCC13.sq h v) = (∑ l, h i l * (v l / b)) / √(1 - ∑ i, ∑ j, h i j * (v i / b) * (v j / b)) := fun {b v} b0 => by
    have n1 : ∑ l, h i l * v l = b * ∑ l, h i l * (v l / b) := by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun l _ => by field_simp
    have n2 : b ^ 2 - LCC13.sq h v = b ^ 2 * (1 - ∑ i, ∑ j, h i j * (v i / b) * (v j / b)) := by
      unfold LCC13.sq; rw [mul_sub, mul_one, Finset.mul_sum]; congr 1
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => by field_simp
    rw [n1, n2, Real.sqrt_mul (sq_nonneg b), Real.sqrt_sq b0.le, mul_div_mul_left _ _ b0.ne']
  rw [key a0, key a0']; simp only [q]
/-- THE WAY BACK: a world made of pieces in which k_ij and the speed of matter with rest mass do not jump is stationary at all times under changes of lengths and places -/
theorem firm_back (oJ : IsOpen J) (ap : Apart J Z) (hA : 0 < A) (hK : Stuff K A) (W : Halves w K J Z A S)
    (B : ∀ i j, ∀ e, e 0 ∈ J ∩ Z → ∃ a, Before (fun z => S.bend z i j) e a ∧ After (fun z => S.bend z i j) e a)
    (V : ∀ j e, e 0 ∈ J ∩ Z → (K j).M (place e) ≠ 0 → ∀ i, ∃ u, Before (fun z => S.speed j z i) e u ∧ After (fun z => S.speed j z i) e u) : Firm w K J S.F S.l := by
  have oO := LCC19.Shut.open_off oJ ap
  have M := W.between
  have st := M.obeys
  have h1 : ∀ z (_ : z ∈ J ∩ Z), Half w (J \ Z) (Iio z) z S := fun z hz => half_of oJ ap hA hK W hz.1 (Or.inr ⟨hz.2, Or.inl rfl⟩)
  have h2 : ∀ z (_ : z ∈ J ∩ Z), Half w (J \ Z) (Ioi z) z S := fun z hz => half_of oJ ap hA hK W hz.1 (Or.inr ⟨hz.2, Or.inr rfl⟩)
  have vb : ∀ z (_ : z ∈ J ∩ Z) (e : Event), e 0 = z → ∀ i j, val (Ioi z) (fun u => S.bend u i j) e = val (Iio z) (fun u => S.bend u i j) e := fun z hz e he i j => by
    subst he
    obtain ⟨a, b, c⟩ := B i j e hz
    rw [val_eq (h1 _ hz).ne rfl b, val_eq (h2 _ hz).ne rfl c]
  refine ⟨fun H hs h0 hb => ?_, fun j V' hV => ?_⟩
  · refine kind_all (g := fun e => ((fun a b => H e a b) : TT)) oJ ap hA hK W (p := fun x : TT => ((x, 0, 0, 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with g := fun e => S.F.g e + s • Matrix.of (g e) }) (L := fun _ _ => S.l)
      (fun g s => by one_field) (fun g s => by funext e; simp [chL]) (G := fun g => (∀ e a b, g e a b = g e b a) ∧ ∀ e a, g e 0 a = 0)
      (fun g z n h => ⟨fun e a b => by show chi z n e * g e a b = chi z n e * g e b a; rw [h.1], fun e a => by show chi z n e * g e 0 a = 0; rw [h.2, mul_zero]⟩)
      (fun g h hg => st.metric (fun e => Matrix.of (g e)) (fun e => by ext a b; exact h.1 e b a) fun a b => ⟨contDiff_pi.1 (contDiff_pi.1 hg.1 a) b, hg.2.1.comp_left (g := fun x : TT => x a b) rfl, fun e he => hg.2.2 e (closure_mono (show (Function.support fun e => g e a b) ⊆ Function.support g from fun u hu q => hu (by show g u a b = 0; rw [q]; rfl)) he)⟩)
      (fun g h z hz e he => ?_) ⟨fun e a b => ?_, fun e a => h0 e a⟩ (tab_bump hb)
    · obtain ⟨ch, rh⟩ := W.shape e (by rw [he]; exact hz)
      have l1 : ∀ O, Tendsto S.h (At O e) (𝓝 (S.h e)) := fun O => ch.tendsto.mono_left At_le
      let X : Shape := fun i j => g e i.succ j.succ
      have sX : ∀ i j, X i j = X j i := fun i j => h.1 e i.succ j.succ
      have gX : g e = fun a b => mix 0 0 X a b := by
        funext a b
        refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
        · rw [h.2 e 0]; simp
        · rw [h.2 e j.succ]; simp
        · rw [h.1 e i.succ 0, h.2 e i.succ]; simp
        · simp [X]
      rw [gX, (h2 z hz).val_shape oO M sX he (l1 _) rh, (h1 z hz).val_shape oO M sX he (l1 _) rh]
      simp only [vb z hz e he]
    · have := congrFun (congrFun (hs e) a) b; exact this.symm
  · refine kind_v oJ ap hA hK W j (fun z hz i e he => ?_) (fun V hV => st.v j V hV) hV
    have key : ∀ {O : Set ℝ}, Half w (J \ Z) O z S → ∃ (a : ℝ) (u : Space), 0 < a ∧ (val O (mo K S j i) e = (K j).M (place e) * ((∑ l, S.h (spot (S.F.v j) e) i l * u l) / √(a ^ 2 - LCC13.sq (S.h (spot (S.F.v j) e)) u))) ∧ ∀ i, Tendsto (fun u => S.speed j u i) (At O e) (𝓝 (u i / a)) := fun {O} H => by
      have nb : (At O e).NeBot := At_ne (by rw [he]; exact H.ne)
      obtain ⟨a, h, u, a0, rh, s, ha, hh, hu⟩ := H.bit j he
      have es : (spot (S.F.v j) e) 0 = z := (spot_time _ e).trans he
      have ch : Tendsto (fun e => S.h (spot (S.F.v j) e)) (At O e) (𝓝 (S.h (spot (S.F.v j) e))) := ((W.shape _ (by rw [es]; exact hz)).1.tendsto.mono_left At_le).comp (spot_at (H.v j e he))
      have hq : h = S.h (spot (S.F.v j) e) := tendsto_nhds_unique hh ch
      subst hq
      refine ⟨a, u, a0, ?_, fun i => ?_⟩
      · refine val_eq H.ne he ((((hK.smooth j).1.comp place_cont).tendsto e |>.mono_left At_le).mul (Tendsto.div (tendsto_finsetSum _ fun l _ => ?_) ?_ (Real.sqrt_pos.2 (sub_pos.2 s)).ne'))
        · exact (((by fun_prop : Continuous fun h : Shape => h i l).tendsto _).comp hh).mul (((PiLp.continuous_apply 2 _ l).tendsto u).comp hu)
        · have c := (sq_cont.tendsto (S.h (spot (S.F.v j) e), u)).comp (hh.prodMk_nhds hu)
          have t1 : Tendsto (fun e => LCC13.sq (S.h (spot (S.F.v j) e)) (LCC13.dash (S.F.v j) e)) (At O e) (𝓝 (LCC13.sq (S.h (spot (S.F.v j) e)) u)) := c
          exact Tendsto.sqrt ((ha.pow 2).sub t1)
      · exact (((PiLp.continuous_apply 2 _ i).tendsto u).comp hu).div ha a0.ne'
    obtain ⟨a1, u1, p1, m1, s1⟩ := key (h1 z hz)
    obtain ⟨a2, u2, p2, m2, s2⟩ := key (h2 z hz)
    rw [m1, m2]
    by_cases m0 : (K j).M (place e) = 0
    · rw [m0, zero_mul, zero_mul]
    · congr 1
      refine mom_of_speed p2 p1 (fun i => ?_) i
      subst he
      obtain ⟨y, b, c⟩ := V j e hz m0 i
      have nb1 : (At (Iio (e 0)) e).NeBot := At_ne (h1 _ hz).ne
      have nb2 : (At (Ioi (e 0)) e).NeBot := At_ne (h2 _ hz).ne
      exact (tendsto_nhds_unique (s2 i) c).trans (tendsto_nhds_unique (s1 i) b).symm
/-- SO `Firm` SAYS THIS AND NO MORE of a world made of pieces: k_ij comes to one value from before and after, and so does the speed of matter with rest mass -/
theorem firm_iff (oJ : IsOpen J) (ap : Apart J Z) (hA : 0 < A) (hK : Stuff K A) (W : Halves w K J Z A S) : Firm w K J S.F S.l ↔
    (∀ i j, ∀ e, e 0 ∈ J ∩ Z → ∃ a, Before (fun z => S.bend z i j) e a ∧ After (fun z => S.bend z i j) e a) ∧
    ∀ j e, e 0 ∈ J ∩ Z → (K j).M (place e) ≠ 0 → ∀ i, ∃ u, Before (fun z => S.speed j z i) e u ∧ After (fun z => S.speed j z i) e u := by
  refine ⟨fun st => ?_, fun h => firm_back oJ ap hA hK W h.1 h.2⟩
  have r := r2a oJ ap hA hK W st
  refine ⟨fun i j e he => ?_, r.2⟩
  obtain ⟨a, h⟩ := (r.1 i j).1 e he
  have low : ∀ {O : Set ℝ}, O ⊆ {e 0}ᶜ → At O e ≤ 𝓝[{u | u 0 ∉ Z}] e := fun sO =>
    le_inf nhdsWithin_le_nhds (le_principal_iff.2 (At_ev ((ap (e 0) he.1).filter_mono (nhdsWithin_mono _ sO))))
  exact ⟨a, h.mono_left (low (O := Iio (e 0)) fun s hs => ne_of_lt hs), h.mono_left (low (O := Ioi (e 0)) fun s hs => ne_of_gt hs)⟩

/-! ### Where nothing depends on the place the push is silent -/
/-- A WORLD THAT THE ACTION ALLOWS AND WHOSE CLOCK'S RATE AND POTENTIAL ARE FUNCTIONS OF TIME ALONE has no acting push, at no event. So no world alike everywhere shows what an acting push does -/
theorem silent (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : LCC19.Motion w K J A S) {n y : ℝ → ℝ} (hn : ∀ e, S.N e = n (e 0)) (hy : ∀ e, S.F.y e = y (e 0)) {e : Event} (he : e 0 ∈ J) : ¬ Acts w S e := by
  intro a
  have Y : ∀ u : Event, S.Y u = n (u 0) * y (u 0) := fun u => by unfold Story.Y; rw [hn, hy]
  have z : ∀ i : Fin 3, D i.succ S.Y e = 0 := fun i => by
    have dY : DifferentiableAt ℝ S.Y e := (LCC19.Y_c1 M he).differentiableAt one_ne_zero
    have h := (LCC13.D_line dY i.succ)
    have c : (fun r : ℝ => S.Y (e + r • (Pi.single i.succ 1 : Event))) = fun _ => S.Y e := by
      funext r; rw [Y, Y]; simp
    rw [c] at h
    simpa using h.unique (hasDerivAt_const (0 : ℝ) (S.Y e))
  have f := LCC19.flux_slope oJ hA hK M he (t := e 0) (e := e) rfl
  simp only [z, mul_zero, Finset.sum_const_zero] at f
  have a' : LCC9.door (w.par (S.F.mu e)) < S.p e := by have := a; unfold Acts at this; rwa [LCC19.len_p M] at this
  have p0 : 0 < S.p e := (LCC9.door_pos _).trans a'
  have pl : 0 < S.pull w e := LCC13.Lim.slope_pos _ a'
  exact (mul_pos (mul_pos (M.N.2 e he) p0) pl).ne f

/-! ### All that R3 and R5 ask can be met -/
namespace Shut
open LCC13.World
open LCC19.Shut.Corner (nn pp nn_ca)
/-- F5's world is made of flat sheets -/
lemma corner_sheets : Sheets K1 (Ioi 0) (ren nn pp) where
  stuff _ _ := ⟨rfl, rfl⟩
  clock _ _ := rfl
  shape _ _ := rfl
  straight e _ i j hij := by show (if i = j then sz (pp (e 0)) ^ 2 else 0) = 0; rw [ite_eq_right hij]
  push _ _ := ⟨rfl, rfl, rfl, rfl⟩
  places _ _ _ := ⟨rfl, rfl, rfl⟩
/-- the worlds written out hold no calm charge: K1 in F1, F2 and F5, K2 in F3, LCC18's K0 in F4 -/
lemma bare : (∀ j x, (K1 j).m x = 0) ∧ (∀ j x, (K2 j).m x = 0) ∧ ∀ j x, (LCC18.Uni.K0 j).m x = 0 := ⟨fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl⟩
end Shut
open Shut LCC13.World LCC19.Shut.Corner in
/-- SOME WORLD MEETS ALL THAT R3 AND R5 ASK, with a moment in Z at which something happens: it is no motion of LCC19's first set. (R3's second world is the first here; two different worlds are not shown.) What happens is a corner in how the slices are numbered. No push acts in it, and it holds no calm charge -/
theorem met : ∃ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A B t : ℝ) (S : Story k), (J ∩ Z).Nonempty ∧ ¬ LCC19.Motion w K J A S ∧
    IsOpen J ∧ IsPreconnected J ∧ Apart J Z ∧ t ∈ J \ Z ∧ 0 < A ∧ Stuff K A ∧ Carried K B ∧ (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) ∧
    Halves w K J Z A S ∧ Names w K J Z A S ∧ LCC12.Steady w K J S.F S.l ∧ Firm w K J S.F S.l ∧ Sheets K J S ∧ Look K t S S ∧ (∀ s, Pace A s S S) ∧
    (∀ s ∈ J \ Z, Within w K A s S) ∧ ∀ s ∈ J ∩ Z, Inside w K A s S := by
  have t2 : Two 1 nn := .of nn_ca.continuousAt
  have n1 : nn 1 = 1 := by unfold nn; norm_num
  have st := corner.steady t2 nn'_two
  refine ⟨1, w0, K1, Ioi 0, {1}, 1, 0, 2, ren nn pp, ⟨1, mem_Ioi.2 one_pos, rfl⟩, fun M => ?_, isOpen_Ioi, isPreconnected_Ioi, one_apart _ _, ⟨mem_Ioi.2 two_pos, by simp⟩, one_pos, st0 1,
    fun j x => by show |(0 : ℝ)| ≤ 0 * _; simp, fun _ _ => contDiffAt_const, corner.halves t2 nn'_two,
    ⟨corner.now (nn_ca.continuousAt.tendsto.mono_left nhdsWithin_le_nhds), corner.alone.paced nn_ca.continuousAt corner.cx, corner.still, corner.idle⟩, st, r0.2 _ _ _ _ _ _ st, corner_sheets,
    ⟨fun _ _ => rfl, fun _ _ => rfl, fun _ _ _ _ => rfl, fun _ _ _ _ => rfl⟩, fun _ => rfl, corner.within, corner.inside n1⟩
  have h : ContDiffAt ℝ 1 (fun e : Event => nn (e 0)) (Fin.cons 1 0) := M.N.1 (Fin.cons 1 0) (show (0 : ℝ) < 1 from one_pos)
  have g : ContDiffAt ℝ 1 (fun t : ℝ => (Fin.cons t 0 : Event)) 1 := contDiffAt_pi.2 fun c => by
    refine Fin.cases ?_ (fun i => ?_) c
    · exact contDiffAt_id
    · exact contDiffAt_const
  exact no_slope ((ContDiffAt.comp (1 : ℝ) (f := fun t : ℝ => (Fin.cons t 0 : Event)) (g := fun e : Event => nn (e 0)) h g).differentiableAt (by norm_num))
end LCC20

/-! ### What LCC19's rule amounts to; the numbering at all times -/
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC9 (cube)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z : Set ℝ} {A : ℝ} {S : Story k}
/-- ALL FOUR names follow from LCC19's `Passes`, for a world made of pieces -/
theorem names_of (oJ : IsOpen J) (ap : LCC19.Apart J Z) (hA : 0 < A) (hK : Stuff K A) (W : Halves w K J Z A S) (P : LCC19.Passes w K J Z A S) : Names w K J Z A S where
  now e he := by
    have le : ∀ {f : Event → ℝ}, ContinuousAt f e → Before f e (f e) := fun c => c.tendsto.mono_left nhdsWithin_le_nhds
    exact ⟨le (P.N e he).1, le (P.push e he).1, fun i => le ((PiLp.continuous_apply 2 _ i).continuousAt.comp (P.push e he).2), le (P.even e he).1, le (P.even e he).2.1, le (P.even e he).2.2⟩
  paced z hz := by
    obtain ⟨H1, H2⟩ := halves oJ ap hA hK W hz
    have M := W.between
    have key : ∀ {O : Set ℝ}, Half w (J \ Z) O z S → Tendsto (fun s : ℝ => ∫ x in cube A, S.root (Fin.cons s x) * S.N (Fin.cons s x)) (𝓝[O] z) (𝓝 (∫ x in cube A, S.root (Fin.cons z x) * S.N (Fin.cons z x))) := fun {O} H => by
      have a := pace_lim (A := A) M H
      have q : (Sum A z fun e => (ice O z S).root e * (ice O z S).N e) = ∫ x in cube A, S.root (Fin.cons z x) * S.N (Fin.cons z x) :=
        Sum_congr (A := A) (t := z) (f := fun e => (ice O z S).root e * (ice O z S).N e) (g := fun e => S.root e * S.N e) fun e he => by
          have nb : (At O e).NeBot := At_ne (by rw [he]; exact H.ne)
          have eZ : e 0 ∈ J ∩ Z := by rw [he]; exact hz
          have n : (ice O z S).N e = S.N e := tendsto_nhds_unique (H.lN he) ((P.N e eZ).1.tendsto.mono_left At_le)
          have h : (ice O z S).h e = S.h e := tendsto_nhds_unique (H.lh' he) ((W.shape e eZ).1.tendsto.mono_left At_le)
          have r : (ice O z S).root e = S.root e := by unfold Story.root; rw [h]
          rw [n, r]
      rwa [q] at a
    refine continuousAt_iff_punctured_nhds.2 ?_
    rw [← nhdsLT_sup_nhdsGT]; exact (key H1).sup (key H2)
  still e he p hp d d' := by
    have nb : (𝓝[{u : Event | e 0 < u 0}] e).NeBot := At_ne (O := Ioi (e 0)) inferInstance
    ext i; exact tendsto_nhds_unique (hp i) (((PiLp.continuous_apply 2 _ i).continuousAt.comp (P.push e he).2).tendsto.mono_left nhdsWithin_le_nhds)
  idle j e he m i := by
    have c := D_ca ((contDiffAt_piLp 2).1 (P.v j e he) i) 0
    exact ⟨_, c.tendsto.mono_left nhdsWithin_le_nhds, c.tendsto.mono_left nhdsWithin_le_nhds⟩

/-- SO LCC19'S RULE IS THE NAMES AND THE ACTION'S WORD AT THE MOMENTS, no more and no less, for a world made of pieces and within the limits -/
theorem names_and_firm (oJ : IsOpen J) (ap : LCC19.Apart J Z) (hA : 0 < A) (hK : Stuff K A) (W : Halves w K J Z A S)
    (wi : ∀ s ∈ J \ Z, LCC15.Within w K A s S) (ins : ∀ s ∈ J ∩ Z, LCC19.Inside w K A s S) :
    LCC19.Passes w K J Z A S ↔ Names w K J Z A S ∧ Firm w K J S.F S.l :=
  ⟨fun P => ⟨names_of oJ ap hA hK W P, firm_of (r1 _ _ _ _ _ _ _ oJ ap hA hK W P)⟩, fun h => r2b oJ ap hA hK W h.2 h.1 wi ins⟩

/-- R3 with the slices numbered alike at the one time t only -/
def R3pace : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → LCC19.Apart J Z → t ∈ J \ Z → 0 < A → Stuff K A → LCC15.Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Halves w K J Z A S → Halves w K J Z A S' → Names w K J Z A S → Names w K J Z A S' → Firm w K J S.F S.l → Firm w K J S'.F S'.l → LCC18.Sheets K J S → LCC18.Sheets K J S' →
  LCC15.Look K t S S' → Pace A t S S' → (∀ s ∈ J \ Z, LCC15.Within w K A s S) → (∀ s ∈ J ∩ Z, LCC19.Inside w K A s S) →
  ∀ s ∈ J \ Z, LCC15.One w K s S S'
/-- that is false, by LCC19's F5 (LCC13's universe, numbered in two ways) -/
theorem pace_needed : ¬ R3pace := fun R => LCC19.f5_false fun k w K J A B t S S' oJ pJ tJ hA hK cK th M M' sh sh' lk pc wi s hs => by
  have ap : LCC19.Apart J ∅ := fun _ _ => Eventually.of_forall fun _ h => h
  have d : J \ ∅ = J := sdiff_empty
  have a := ((r0.1 k w K J ∅ A S oJ ap hA hK).1 M)
  have a' := ((r0.1 k w K J ∅ A S' oJ ap hA hK).1 M')
  have f : ∀ {T : Story k}, LCC19.Motion w K J A T → LCC19.Passes w K J ∅ A T := fun {T} M => (LCC19.y0 k w K J ∅ A T oJ ap hA hK).1 M
  have g := firm_of (r1 _ _ _ _ _ _ _ oJ ap hA hK a.1 (f M))
  have g' := firm_of (r1 _ _ _ _ _ _ _ oJ ap hA hK a'.1 (f M'))
  exact R k w K J ∅ A B t S S' oJ pJ ap (by rw [d]; exact tJ) hA hK cK th a.1 a'.1 a.2 a'.2 g g' sh sh' lk pc (by rw [d]; exact wi) (fun s hs => absurd hs.2 (notMem_empty s)) s (by rw [d]; exact hs)
end LCC20

/-! ### A side on which the push is silent -/
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z O : Set ℝ} {A t z : ℝ} {S : Story k}
/-- WHERE THE PUSH ACTS NOWHERE ON A SLICE its potential and kap are zero on it -/
theorem quiet (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : LCC19.Motion w K J A S) (ht : t ∈ J) (q : ∀ e, e 0 = t → ¬ LCC19.Acts w S e) :
    ∀ e, e 0 = t → S.F.y e = 0 ∧ S.F.kap e = 0 := by
  intro e he
  have low : ∀ e, e 0 = t → S.p e ≤ LCC9.door (w.par (S.F.mu e)) := fun e he => by
    have a := q e he; unfold LCC19.Acts at a; rw [LCC19.len_p M] at a; exact not_lt.1 a
  have n0 : ∀ e, e 0 = t → 0 < S.N e := fun e he => M.N.2 e (by rw [he]; exact ht)
  have b := LCC19.bulk_pos hA M ht
  -- the potential
  have sl : ∀ e, e 0 = t → ∀ i : Fin 3, D i.succ S.Y e = 0 := fun e he i => LCC19.no_pull oJ hA hK M ht he (LCC9.slope_under _ (low e he)) i
  have one : ∀ u, u 0 = t → S.Y u = S.Y e := fun u hu => LCC13.one_number (fun e he => (LCC19.Y_c1 M (by rw [he]; exact ht)).differentiableAt one_ne_zero) sl hu he
  have m := LCC19.Y_mean oJ hA hK M ht
  rw [Sum_congr (g := fun u => S.Y e * S.root u) fun u hu => by rw [one u hu]; ring, Sum_mul] at m
  have Y0 : S.Y e = 0 := (mul_eq_zero.1 m).resolve_right b.ne'
  have kp := LCC19.kp_is oJ hA hK M ht
  rw [Sum_congr (g := fun _ => (0 : ℝ)) fun u hu => by rw [LCC13.deriv_low w (M.thr u (by rw [hu]; exact ht)) (low u hu), mul_zero]] at kp
  have z0 : Sum A t (fun _ => (0 : ℝ)) = 0 := by unfold LCC13.Sum; simp
  rw [z0] at kp
  have k0 : S.kp e = 0 := (LCC19.kp_num oJ hA hK M ht he).trans ((mul_eq_zero.1 kp).resolve_right b.ne')
  exact ⟨(mul_eq_zero.1 (show S.N e * S.F.y e = 0 from Y0)).resolve_left (n0 e he).ne', (mul_eq_zero.1 (show S.N e * S.F.kap e = 0 from k0)).resolve_left (n0 e he).ne'⟩

/-- from a side on which the push is silent potential and kap come to zero -/
theorem quiet_side (oJ : IsOpen J) (ap : LCC19.Apart J Z) (hA : 0 < A) (hK : Stuff K A) (W : Halves w K J Z A S) (hz : z ∈ J ∩ Z) (hO : O = Iio z ∨ O = Ioi z)
    (q : ∀ᶠ s in 𝓝[O] z, ∀ e, e 0 = s → ¬ LCC19.Acts w S e) : ∀ e, e 0 = z → Tendsto S.F.y (At O e) (𝓝 0) ∧ Tendsto S.F.kap (At O e) (𝓝 0) := by
  intro e he
  have oO := LCC19.Shut.open_off oJ ap
  have nr : ∀ᶠ s in 𝓝[O] z, s ∈ J \ Z := (LCC19.Shut.near_off oJ ap hz.1).filter_mono (nhdsWithin_mono _ (by rcases hO with h | h <;> rw [h] <;> intro s hs; exacts [ne_of_lt hs, ne_of_gt hs]))
  have ev := At_ev (O := O) (e := e) (p := fun s => ∀ u : Event, u 0 = s → S.F.y u = 0 ∧ S.F.kap u = 0) (by rw [he]; filter_upwards [q, nr] with s a b; exact quiet oO hA hK W.between b a)
  exact ⟨tendsto_const_nhds.congr' (ev.mono fun u hu => (hu u rfl).1.symm), tendsto_const_nhds.congr' (ev.mono fun u hu => (hu u rfl).2.symm)⟩
end LCC20
#print axioms LCC20.even_told
#print axioms LCC20.firm_iff
#print axioms LCC20.silent
#print axioms LCC20.met
#print axioms LCC20.names_and_firm
#print axioms LCC20.pace_needed
#print axioms LCC20.quiet_side
