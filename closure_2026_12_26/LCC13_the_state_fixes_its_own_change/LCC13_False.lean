import LCC13_World
import LCC13_Long
/-! F1, F2, F3 are false. The length of the slice comes from G3 (a), proved in LCC13_Long. One kind of matter, mass 1, no charge; G = a0 = D0 = eps = Lam = 1; box of side 1; time 1. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13.World
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued cube door)
open LCC10 (Shape mix Real3)

variable {k : ℕ}

def w0 : Law := ⟨⟨1, 1, 1, 1, one_pos, one_pos, one_pos, one_pos⟩, fun _ => 1, fun _ => one_pos, 0, 1⟩
def M0 : Fin 1 → ℝ := fun _ => 1
def m0 : Fin 1 → ℝ := fun _ => 0
noncomputable def sz : ℝ → ℝ := size w0 (∑ j, M0 j)
lemma M0p : 0 < ∑ j, M0 j := by simp [M0]
lemma fine0 : Fine (Ioi 0) (fun _ => 1) sz := size_fine (w := w0) (by norm_num [w0]) (by norm_num [w0]) M0p
lemma ex0 : Expands w0 M0 m0 m0 (Ioi 0) (fun _ => 1) sz (fun _ => 0) (fun t => (∑ j, m0 j * m0 j) / sz t ^ 3) (fun _ => 0) fun t => (∑ j, m0 j) / sz t ^ 3 :=
  ((LCC12.e7 1 w0 M0 m0 m0 (Ioi 0) (fun _ => 1) sz _ _ _ _ (fun _ => 0) rfl isOpen_Ioi fine0 continuousOn_const (by simpa [m0] using continuousOn_const) continuousOn_const (by simpa [m0] using continuousOn_const)
    (LCC12.held_zero _)).1 (LCC12.e8 1 w0 M0 m0 m0 rfl (by norm_num [w0]) M0p).2.1).1
lemma st0 (A : ℝ) : Stuff (LCC3.spread M0 m0 m0) A := stuff (fun _ => by simp [M0, m0]) A

/-- the story: clock |b|, size sz (b t + c), helper even -/
noncomputable def tale (b c : ℝ) (l : Space) : Story 1 :=
  uni 1 (fun _ => |b|) (fun t => sz (b * t + c)) (fun t => (∑ j, m0 j * m0 j) / sz (b * t + c) ^ 3) (fun t => (∑ j, m0 j) / sz (b * t + c) ^ 3) fun _ => l

lemma tale_motion {b c : ℝ} (hb : b ≠ 0) (l : Space) {T : Set ℝ} (hT : IsOpen T) (hTc : ∀ t ∈ T, 0 < b * t + c) : Motion w0 (LCC3.spread M0 m0 m0) T 1 (tale b c l) := by
  obtain ⟨F, X, -⟩ := retold (M := M0) (m := m0) (f := m0) fine0 ex0 hb hT hTc
  exact motion l rfl contDiff_const hT (abs_pos.2 hb) F X

lemma tale_reach (h3 : G3) {c : ℝ} (l : Space) {T : Set ℝ} (hT : IsOpen T) (hTc : ∀ t ∈ T, 0 < (1 : ℝ) * t + c) {t : ℝ} (ht : t ∈ T) :
    Reach w0 (LCC3.spread M0 m0 m0) 1 t (tale 1 c l) 1 1 0 √(3 / 2 * (sz (1 * t + c) * 1) ^ 2) ∧ Shallow w0 (LCC3.spread M0 m0 m0) 1 t (tale 1 c l) 1 1 0 := by
  obtain ⟨F, X, -⟩ := retold (M := M0) (m := m0) (f := m0) fine0 ex0 one_ne_zero hT hTc
  have e : tale 1 c l = uni 1 (fun _ => 1) (fun t => sz (1 * t + c)) (fun t => (∑ j, m0 j * m0 j) / sz (1 * t + c) ^ 3) (fun t => (∑ j, m0 j) / sz (1 * t + c) ^ 3) fun _ => l := by
    unfold tale; rw [abs_one]
  rw [abs_one] at F X
  rw [e]
  exact reaches h3 F l rfl le_rfl X M0p one_pos ht

lemma tale_bend {b c : ℝ} (hb : b ≠ 0) (l : Space) {e : Event} (h : 0 < b * e 0 + c) :
    (tale b c l).bend e = fun i j => if i = j then b / |b| * (sz (b * e 0 + c) * deriv sz (b * e 0 + c)) else 0 := by
  have li : HasDerivAt (fun t : ℝ => b * t + c) b (e 0) := by simpa using ((hasDerivAt_id (e 0)).const_mul b).add_const c
  have d : HasDerivAt (fun t => sz (b * t + c)) (deriv sz (b * e 0 + c) * b) (e 0) := (fine0.da (show b * e 0 + c ∈ Ioi 0 from h)).comp (e 0) li
  have := bend_uni (k := 1) (N := fun _ => |b|) (a := fun t => sz (b * t + c)) (nu := fun t => (∑ j, m0 j * m0 j) / sz (b * t + c) ^ 3) (mu := fun t => (∑ j, m0 j) / sz (b * t + c) ^ 3) (l := fun _ => l) (e := e)
    d.differentiableAt (space_div l e) (abs_ne_zero.2 hb)
  unfold tale; rw [this, d.deriv]
  funext i j; by_cases hij : i = j
  · simp only [hij, ite_true]; ring
  · simp [hij]

lemma tale_speed (b c : ℝ) (l : Space) (j : Fin 1) (e : Event) : (tale b c l).speed j e = 0 := by
  funext i
  have : D 0 (fun z => (tale b c l).F.v j z i) e = 0 := dD_const 0 (fun _ _ => rfl) e
  change D 0 (fun z => (tale b c l).F.v j z i) e / _ = 0
  rw [this, zero_div]

lemma up : 0 < sz 1 ∧ deriv sz 1 ≠ 0 := by
  refine ⟨fine0.a0 1 (by simp), fun h => ?_⟩
  have := ex0.first 1 (by simp)
  have p : 0 < sz 1 := fine0.a0 1 (by simp)
  unfold rate at this; rw [h] at this
  have q : 0 < 8 * Real.pi * w0.c.G * ((∑ j, M0 j) / sz 1 ^ 3) := mul_pos (by norm_num [w0]; positivity) (div_pos M0p (by positivity))
  have r : w0.Lam = 1 := rfl
  have s : (1 + 3 * w0.lam / 2) * (0 / (sz 1 * 1)) ^ 2 = 0 := by rw [zero_div]; ring
  rw [s, r] at this; linarith

lemma tale_grows {b c : ℝ} (l : Space) {e : Event} (h : 0 < b * e 0 + c) : D 0 (fun z => (tale b c l).h z 0 0) e = 2 * sz (b * e 0 + c) * (deriv sz (b * e 0 + c) * b) := by
  have li : HasDerivAt (fun t : ℝ => b * t + c) b (e 0) := by simpa using ((hasDerivAt_id (e 0)).const_mul b).add_const c
  have d : HasDerivAt (fun t => sz (b * t + c)) (deriv sz (b * e 0 + c) * b) (e 0) := (fine0.da (show b * e 0 + c ∈ Ioi 0 from h)).comp (e 0) li
  have q := d.pow 2
  change D 0 (fun z : Event => if (0 : Fin 3) = 0 then sz (b * z 0 + c) ^ 2 else 0) e = _
  simp only [ite_true]
  rw [timeD (φ := fun t => sz (b * t + c) ^ 2) q]; norm_num

theorem f1_of (h3 : G3) : ¬ F1 := by
  intro F
  have hJ : ∀ t ∈ Ioi (1 / 2 : ℝ), 0 < (1 : ℝ) * t + 0 := fun t ht => by have : (1 / 2 : ℝ) < t := ht; linarith
  have hJ' : ∀ t ∈ Ioi (1 / 2 : ℝ), 0 < (2 : ℝ) * t + -1 := fun t ht => by have : (1 / 2 : ℝ) < t := ht; linarith
  have m1 : (1 : ℝ) ∈ Ioi (1 / 2 : ℝ) := by norm_num [mem_Ioi]
  have R := tale_reach h3 0 isOpen_Ioi hJ m1
  have := (F 1 w0 (LCC3.spread M0 m0 m0) (Ioi (1 / 2)) 1 1 1 1 0 _ (tale 1 0 0) (tale 2 (-1) 0) isOpen_Ioi m1 one_pos (st0 1) (tale_motion one_ne_zero 0 isOpen_Ioi hJ) (tale_motion two_ne_zero 0 isOpen_Ioi hJ')
    ⟨fun e he => ?_, fun e he => ?_, fun _ _ _ => rfl, fun j e _ => by rw [tale_speed, tale_speed]⟩ R.1 R.2).1.clock (Fin.cons 1 0) rfl
  · change |(2 : ℝ)| = |1| at this; norm_num at this
  · funext i j; change (if i = j then sz (2 * e 0 + -1) ^ 2 else 0) = if i = j then sz (1 * e 0 + 0) ^ 2 else 0; rw [he]; norm_num
  · rw [tale_bend two_ne_zero 0 (by rw [he]; norm_num), tale_bend one_ne_zero 0 (by rw [he]; norm_num), he]; norm_num

theorem f2_of (h3 : G3) : ¬ F2 := by
  intro F
  have hJ : ∀ t ∈ Ioi (0 : ℝ), 0 < (1 : ℝ) * t + 0 := fun t ht => by simpa using ht
  have m1 : (1 : ℝ) ∈ Ioi (0 : ℝ) := by simp
  have R := tale_reach h3 0 isOpen_Ioi hJ m1
  have := F 1 w0 (LCC3.spread M0 m0 m0) (Ioi 0) 1 1 1 1 0 _ (tale 1 0 0) (tale 1 0 (EuclideanSpace.single 0 1)) isOpen_Ioi m1 one_pos (st0 1) (tale_motion one_ne_zero 0 isOpen_Ioi hJ) (tale_motion one_ne_zero _ isOpen_Ioi hJ)
    ⟨fun e he => rfl, fun e he => by rw [tale_bend one_ne_zero _ (by rw [he]; norm_num), tale_bend one_ne_zero 0 (by rw [he]; norm_num)], fun _ _ _ => rfl, fun j e _ => by rw [tale_speed, tale_speed]⟩ rfl R.1 R.2 (Fin.cons 1 0) rfl
  change (EuclideanSpace.single 0 1 : Space) = 0 at this
  have := congrArg (fun v : Space => v 0) this; simp at this

theorem f3_of (h3 : G3) : ¬ F3 := by
  intro F
  have hJ : ∀ t ∈ Ioo (0 : ℝ) 2, 0 < (1 : ℝ) * t + 0 := fun t ht => by simpa using ht.1
  have hJ' : ∀ t ∈ Ioo (0 : ℝ) 2, 0 < (-1 : ℝ) * t + 2 := fun t ht => by have := ht.2; linarith
  have m1 : (1 : ℝ) ∈ Ioo (0 : ℝ) 2 := by norm_num
  have R := tale_reach h3 0 isOpen_Ioo hJ m1
  have hs : ∀ e : Event, e 0 = 1 → (tale (-1) 2 0).h e = (tale 1 0 0).h e := fun e he => by
    funext i j; change (if i = j then sz (-1 * e 0 + 2) ^ 2 else 0) = if i = j then sz (1 * e 0 + 0) ^ 2 else 0; rw [he]; norm_num
  have := (F 1 w0 (LCC3.spread M0 m0 m0) (Ioo 0 2) 1 1 1 1 0 _ (tale 1 0 0) (tale (-1) 2 0) isOpen_Ioo m1 one_pos (st0 1) (tale_motion one_ne_zero 0 isOpen_Ioo hJ) (tale_motion (by norm_num) 0 isOpen_Ioo hJ')
    hs (fun _ _ _ => rfl) (fun j e _ => by rw [tale_speed, tale_speed]) ?_ R.1 R.2).2.shape (Fin.cons 1 0) rfl 0 0
  · rw [tale_grows 0 (by change (0 : ℝ) < -1 * 1 + 2; norm_num), tale_grows 0 (by change (0 : ℝ) < 1 * 1 + 0; norm_num)] at this
    change 2 * sz (-1 * 1 + 2) * (deriv sz (-1 * 1 + 2) * -1) = 2 * sz (1 * 1 + 0) * (deriv sz (1 * 1 + 0) * 1) at this
    norm_num at this
    have u := up
    have : sz 1 * deriv sz 1 = 0 := by linarith
    exact (mul_ne_zero u.1.ne' u.2) this
  · refine setIntegral_congr_fun measurableSet_Icc fun x _ => ?_
    have a : (tale (-1) 2 0).root (Fin.cons 1 x) = (tale 1 0 0).root (Fin.cons 1 x) := by unfold Story.root; rw [hs _ rfl]
    have b : (tale (-1) 2 0).N (Fin.cons 1 x) = (tale 1 0 0).N (Fin.cons 1 x) := by change |(-1 : ℝ)| = |1|; norm_num
    simp only [a, b]

end LCC13.World

namespace LCC13
theorem f1_false : ¬ F1 := World.f1_of g3
theorem f2_false : ¬ F2 := World.f2_of g3
theorem f3_false : ¬ F3 := World.f3_of g3
end LCC13
