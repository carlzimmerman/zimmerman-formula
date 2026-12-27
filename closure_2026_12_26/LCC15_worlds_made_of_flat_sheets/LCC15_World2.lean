import LCC15_World1
import LCC13_False2
/-! F1, F2, F4, F5 are false: the universe of LCC13's examples (one kind, mass 1, no charge, Lam = 1), told by other times, with an even helper, run backward, or a moment later. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC15.Uni
open LCC1 LCC2 LCC3 LCC13 LCC15
open LCC9 (cube Glued)
open LCC13.World

lemma flat_tale (b c : ℝ) (l : Space) (J : Set ℝ) : Flat (LCC3.spread M0 m0 m0) J (tale b c l) := flat_uni _ _ _ _ _ _ _ _ _
lemma cc0 : Carried (LCC3.spread M0 m0 m0) 0 := carried fun _ => by simp [m0]
lemma one_pos' : ∀ t ∈ Ioi (0 : ℝ), 0 < (1 : ℝ) * t + 0 := fun t ht => by simpa using ht
lemma tale_within {t : ℝ} (ht : 0 < t) : Within w0 (LCC3.spread M0 m0 m0) 1 t (tale 1 0 0) := ⟨1, 1, 0, _, tale_reach g3 0 isOpen_Ioi one_pos' ht⟩
lemma one_mem : (1 : ℝ) ∈ Ioi (0 : ℝ) := mem_Ioi.2 one_pos
lemma tale_h (b c : ℝ) (l : Space) (e : Event) (i j : Fin 3) : (tale b c l).h e i j = if i = j then sz (b * e 0 + c) ^ 2 else 0 := rfl
lemma tale_usual {b c : ℝ} (hb : b ≠ 0) (l : Space) {e : Event} (h : 0 < b * e 0 + c) :
    (tale b c l).usual e = fun i j => if i = j then b / |b| * (sz (b * e 0 + c) * deriv sz (b * e 0 + c)) else 0 := by
  rw [usual_bend (space_div l e), tale_bend hb l h]

/-- slices of the same shape and the same clock run at one pace -/
lemma pace_of {k : ℕ} {A t : ℝ} {S S' : Story k} (h : ∀ e, e 0 = t → S'.h e = S.h e) (n : ∀ e, e 0 = t → S'.N e = S.N e) : Pace A t S S' := by
  refine setIntegral_congr_fun measurableSet_Icc fun x _ => ?_
  have a : S'.root (Fin.cons t x) = S.root (Fin.cons t x) := by unfold Story.root; rw [h _ rfl]
  simp only [a, n _ (show (Fin.cons t x : Event) 0 = t from rfl)]

/-- F2: the helper carried evenly along -/
theorem _root_.LCC15.f2_false : ¬ F2 := fun F => by
  have := F 1 w0 (LCC3.spread M0 m0 m0) (Ioi 0) 1 0 1 (tale 1 0 0) (tale 1 0 (EuclideanSpace.single 0 1)) isOpen_Ioi isPreconnected_Ioi one_mem one_pos (st0 1) cc0 (fun _ _ => contDiffAt_const)
    (tale_motion one_ne_zero 0 isOpen_Ioi one_pos') (tale_motion one_ne_zero _ isOpen_Ioi one_pos') (flat_tale _ _ _ _) (flat_tale _ _ _ _)
    ⟨fun _ _ => rfl, fun _ _ => rfl, fun _ _ _ _ => rfl, fun j e _ _ => by rw [tale_speed, tale_speed]⟩ (fun _ _ => rfl) (fun s hs => tale_within hs) 1 one_mem (Fin.cons 1 0) rfl
  change (EuclideanSpace.single 0 1 : Space) = 0 at this
  have := congrArg (fun v : Space => v 0) this; simp at this

/-- F1: from the moment 1 on the slices are numbered otherwise -/
theorem _root_.LCC15.f1_false : ¬ F1 := fun F => by
  have p1 : ph 1 = 1 := by norm_num [ph]
  have hh : ∀ e : Event, e 0 = 1 → slow.h e = (tale 1 0 0).h e := fun e he => by
    funext i j; change (if i = j then sz (ph (e 0)) ^ 2 else 0) = if i = j then sz (1 * e 0 + 0) ^ 2 else 0; rw [he, p1]; norm_num
  have := (F 1 w0 (LCC3.spread M0 m0 m0) (Ioi 0) 1 0 1 (tale 1 0 0) slow isOpen_Ioi isPreconnected_Ioi one_mem one_pos (st0 1) cc0 (fun _ _ => contDiffAt_const)
    (tale_motion one_ne_zero 0 isOpen_Ioi one_pos') slow_motion (flat_tale _ _ _ _) (flat_uni _ _ _ _ _ _ _ _ _)
    ⟨hh, fun e he => ?_, fun _ _ _ _ => rfl, fun j e _ _ => ?_⟩ (pace_of hh fun e he => ?_) (fun s hs => tale_within hs) 2 (by norm_num [mem_Ioi])).told.clock (Fin.cons 2 0) rfl
  · change (2 : ℝ) = |1| at this; norm_num at this
  · rw [tale_usual one_ne_zero 0 (by rw [he]; norm_num), usual_bend (space_div 0 e)]
    have := bend_uni (k := 1) (N := fun t => t) (a := fun t => sz (ph t)) (nu := fun t => (∑ j, m0 j * m0 j) / sz (ph t) ^ 3) (mu := fun t => (∑ j, m0 j) / sz (ph t) ^ 3) (l := fun _ => 0) (e := e)
      (da _).differentiableAt (space_div 0 e) (by rw [he]; norm_num)
    unfold LCC13.World.slow; rw [this, (da _).deriv, he, p1]; norm_num
  · rw [tale_speed]; funext i
    change D 0 (fun z => slow.F.v j z i) e / _ = 0
    rw [show D 0 (fun z => slow.F.v j z i) e = 0 from dD_const 0 (fun _ _ => rfl) e, zero_div]
  · change e 0 = |1|; rw [he, abs_one]

/-! ### near worlds -/
lemma tale_carry (b c : ℝ) (l : Space) (j : Fin 1) (e : Event) : carry (tale b c l) j e = 0 := by
  funext i; unfold carry; rw [tale_speed]; simp
lemma tale_matter (b c b' c' t : ℝ) : Matter (LCC3.spread M0 m0 m0) t (tale b c 0) (tale b' c' 0) :=
  ⟨fun _ _ _ _ => rfl, fun j e _ _ => by rw [tale_carry, tale_carry]⟩
lemma tale_skew (b c A t : ℝ) (l : Space) : skew A t (tale b c l) = 0 := by
  have : ∀ e, (tale b c l).usual e 0 0 = (tale b c l).usual e 1 1 := fun _ => rfl
  have h : ∀ e, (tale b c l).h e 0 0 = (tale b c l).h e 1 1 := fun _ => rfl
  unfold skew; simp [this, h]
lemma tale_names (b c b' c' : ℝ) (e : Event) : (tale b' c' 0).h e 0 0 * (tale b c 0).h e 1 1 = (tale b c 0).h e 0 0 * (tale b' c' 0).h e 1 1 := by
  rw [tale_h, tale_h, tale_h, tale_h]; simp only [ite_true]; ring
/-- no slope along the height; so two of them are near when clock and size are -/
lemma tale_close {b c b' c' t eta : ℝ} (e0 : 0 ≤ eta) (hN : |(|b'| - |b|)| ≤ eta) (hh : |sz (b' * t + c') ^ 2 - sz (b * t + c) ^ 2| ≤ eta) : Close eta t (tale b c 0) (tale b' c' 0) := by
  have n : ∀ b c e, D 1 (tale b c 0).N e = 0 := fun b c e => timeline (fun _ => |b|) 0 e
  have s : ∀ b c i j e, D 1 (fun z => (tale b c 0).h z i j) e = 0 := fun b c i j e => timeline (fun t => if i = j then sz (b * t + c) ^ 2 else 0) 0 e
  have y : ∀ b c e, D 1 (tale b c 0).Y e = 0 := fun b c e => timeline (fun _ => |b| * 0) 0 e
  have y0 : ∀ b c e, (tale b c 0).Y e = 0 := fun b c e => mul_zero |b|
  refine ⟨fun e _ => ⟨hN, by rw [n, n]; simpa using e0⟩, fun e he i j => ⟨?_, by rw [s, s]; simpa using e0⟩, fun e _ => ⟨by rw [y0, y0]; simpa using e0, by rw [y, y]; simpa using e0⟩⟩
  rw [tale_h, tale_h, he]
  by_cases h : i = j
  · simpa only [h, ite_true] using hh
  · simpa [h] using e0

/-- F4: the same universe run backward -/
theorem _root_.LCC15.f4_false : ¬ F4 := fun F => by
  obtain ⟨eta, e0, H⟩ := F 1 w0 (LCC3.spread M0 m0 m0) (Ioi 0) 1 0 1 (tale 1 0 0) isOpen_Ioi one_mem one_pos (st0 1) cc0 (fun _ _ => contDiffAt_const)
    (tale_motion one_ne_zero 0 isOpen_Ioi one_pos') (flat_tale _ _ _ _) (tale_within one_pos)
  have hJ' : ∀ t ∈ Ioo (0 : ℝ) 2, 0 < (-1 : ℝ) * t + 2 := fun t ht => by have := ht.2; linarith
  have hs : ∀ e : Event, e 0 = 1 → (tale (-1) 2 0).h e = (tale 1 0 0).h e := fun e he => by
    funext i j; rw [tale_h, tale_h, he]; norm_num
  have := (H (Ioo 0 2) (tale (-1) 2 0) isOpen_Ioo (by norm_num) (fun _ h => h.1) (tale_motion (by norm_num) 0 isOpen_Ioo hJ') (flat_tale _ _ _ _) (tale_matter _ _ _ _ _) (fun e _ => tale_names _ _ _ _ e)
    (setIntegral_congr_fun measurableSet_Icc fun x _ => by unfold Story.root; simp only [hs (Fin.cons 1 x) rfl]) (by rw [tale_skew, tale_skew])
    (pace_of hs fun e _ => by change |(-1 : ℝ)| = |1|; norm_num) (tale_close e0.le (by norm_num; exact e0.le) (by norm_num; exact e0.le))).look.usual (Fin.cons 1 0) rfl
  rw [tale_usual (by norm_num) 0 (by change (0 : ℝ) < -1 * 1 + 2; norm_num), tale_usual one_ne_zero 0 (by change (0 : ℝ) < 1 * 1 + 0; norm_num)] at this
  have q := congrFun (congrFun this 0) 0
  change (if (0 : Fin 3) = 0 then (-1 : ℝ) / |-1| * (sz (-1 * 1 + 2) * deriv sz (-1 * 1 + 2)) else 0) = if (0 : Fin 3) = 0 then (1 : ℝ) / |1| * (sz (1 * 1 + 0) * deriv sz (1 * 1 + 0)) else 0 at q
  norm_num at q
  have u := up
  exact (mul_ne_zero u.1.ne' u.2) (by linarith)

/-- F5: the same universe a moment later, numbered so that the paces agree -/
theorem _root_.LCC15.f5_false : ¬ F5 := fun F => by
  obtain ⟨eta, e0, H⟩ := F 1 w0 (LCC3.spread M0 m0 m0) (Ioi 0) 1 0 1 (tale 1 0 0) isOpen_Ioi one_mem one_pos (st0 1) cc0 (fun _ _ => contDiffAt_const)
    (tale_motion one_ne_zero 0 isOpen_Ioi one_pos') (flat_tale _ _ _ _) (tale_within one_pos)
  have u := up
  have dz : HasDerivAt sz (deriv sz 1) 1 := fine0.da one_mem
  have cz : ContinuousAt sz 1 := dz.continuousAt
  -- near 1 and not 1: another size, clock and size within eta
  have n1 : ∀ᶠ x in 𝓝[≠] (1 : ℝ), sz x ≠ sz 1 := dz.eventually_ne u.2
  have n2 : ∀ᶠ x in 𝓝 (1 : ℝ), |(sz 1 / sz x) ^ 3 - 1| < eta := by
    have : ContinuousAt (fun x => |(sz 1 / sz x) ^ 3 - 1|) 1 := (((continuousAt_const.div cz u.1.ne').pow 3).sub continuousAt_const).abs
    exact this.eventually_lt continuousAt_const (by simp [div_self u.1.ne', e0])
  have n3 : ∀ᶠ x in 𝓝 (1 : ℝ), |sz x ^ 2 - sz 1 ^ 2| < eta := by
    have : ContinuousAt (fun x => |sz x ^ 2 - sz 1 ^ 2|) 1 := ((cz.pow 2).sub continuousAt_const).abs
    exact this.eventually_lt continuousAt_const (by simp [e0])
  have n4 : ∀ᶠ x in 𝓝 (1 : ℝ), 0 < x := eventually_gt_nhds one_pos
  obtain ⟨x, x1, x2, x3, x4⟩ := (n1.and ((n2.and (n3.and n4)).filter_mono nhdsWithin_le_nhds)).exists
  have zx : 0 < sz x := fine0.a0 x x4
  obtain ⟨b, hb⟩ : ∃ b, b = (sz 1 / sz x) ^ 3 := ⟨_, rfl⟩
  have b0 : 0 < b := by rw [hb]; have := u.1; positivity
  have bx : b * 1 + (x - b) = x := by ring
  have hh := H {s | 0 < s ∧ 0 < b * s + (x - b)} (tale b (x - b) 0) ((isOpen_lt continuous_const continuous_id).inter (isOpen_lt continuous_const ((continuous_const.mul continuous_id).add continuous_const))) ⟨one_pos, by rw [bx]; exact x4⟩
    (fun _ h => h.1) (tale_motion b0.ne' 0 ((isOpen_lt continuous_const continuous_id).inter (isOpen_lt continuous_const ((continuous_const.mul continuous_id).add continuous_const))) fun _ h => h.2) (flat_tale _ _ _ _) (tale_matter _ _ _ _ _)
    (fun e _ => tale_names _ _ _ _ e) (by rw [tale_skew, tale_skew]) ?_ (tale_close e0.le (by rw [abs_one, abs_of_pos b0, hb]; exact x2.le) (by rw [bx, one_mul, add_zero]; exact x3.le))
  · have q := congrFun (congrFun (hh.look.shape (Fin.cons 1 0) rfl) 0) 0
    rw [tale_h, tale_h] at q
    change (if (0 : Fin 3) = 0 then sz (b * 1 + (x - b)) ^ 2 else 0) = if (0 : Fin 3) = 0 then sz (1 * 1 + 0) ^ 2 else 0 at q
    rw [bx, one_mul, add_zero, ite_eq_left rfl, ite_eq_left rfl] at q
    exact x1 ((pow_left_inj₀ zx.le u.1.le two_ne_zero).1 q)
  · refine setIntegral_congr_fun measurableSet_Icc fun y _ => ?_
    have r : (tale b (x - b) 0).root (Fin.cons 1 y) = sz x ^ 3 := by
      have := root_uni (k := 1) (fun _ => |b|) (fun t => sz (b * t + (x - b))) (fun t => (∑ j, m0 j * m0 j) / sz (b * t + (x - b)) ^ 3) (fun t => (∑ j, m0 j) / sz (b * t + (x - b)) ^ 3) (fun _ => 0) (Fin.cons 1 y)
        (by change 0 < sz (b * 1 + (x - b)); rw [bx]; exact zx)
      refine this.trans ?_
      change sz (b * 1 + (x - b)) ^ 3 = _; rw [bx]
    have r' : (tale 1 0 0).root (Fin.cons 1 y) = sz 1 ^ 3 := by
      have := root_uni (k := 1) (fun _ => |1|) (fun t => sz (1 * t + 0)) (fun t => (∑ j, m0 j * m0 j) / sz (1 * t + 0) ^ 3) (fun t => (∑ j, m0 j) / sz (1 * t + 0) ^ 3) (fun _ => 0) (Fin.cons 1 y)
        (by change 0 < sz (1 * 1 + 0); norm_num; exact u.1)
      refine this.trans ?_
      change sz (1 * 1 + 0) ^ 3 = _; norm_num
    have N : (tale b (x - b) 0).N (Fin.cons 1 y) = b := abs_of_pos b0
    have N' : (tale 1 0 0).N (Fin.cons 1 y) = 1 := abs_one
    simp only [r, r', N, N']
    rw [hb]; field_simp

end LCC15.Uni
