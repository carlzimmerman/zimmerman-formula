import LCC12_Even
import LCC8_Exact
import LCC9_Flat
/-! E1 to E3: the action on record for a body at rest, at any strength of gravity. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC12
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6

theorem e1 : E1 := by
  intro w n m rb rc u l F e hL hh hy hl hd h0
  have q := LCC9.q1 { w with lam := 0 } { n with lam := 0 } m rb rc u F e rfl hL hh hy hd h0
  have s : slopes (LCC9.rest F n m).g e = still F.h (place e) := LCC2.u2.2 F.h e (fun a b => (hh a b).differentiableAt (by norm_num))
  have p : LCC9.spread (fun e => l (place e)) e = vent l (place e) := by
    unfold LCC9.spread vent
    refine Finset.sum_congr rfl fun i _ => ?_
    have hli : DifferentiableAt ℝ (fun z => l z i) (place e) := (differentiableAt_piLp 2).1 hl i
    have hs := LCC2.u2.2 (fun x => Matrix.of fun _ _ => l x i) e (fun a b => hli)
    have := congrFun (congrFun (congrFun hs i.succ) 0) 0
    simpa [slopes, still] using this
  have q' : LCC9.dens { w with lam := 0 } ![⟨rb, fun _ => 0, 0⟩, ⟨fun x => rc x * (1 + u x), rc, 1⟩] (LCC9.rest F n m) e = LCC8.act (w.par m) { n with lam := 0 } m rb rc u F (place e) := q
  unfold LCC11.dens act aid LCC11.lift
  rw [q', s, p]
  rfl

/-- LCC11's square root of the determinant of the slices is LCC8's -/
lemma root_room (g : Tab) : LCC11.root g = LCC8.room g := rfl
lemma root_lapse {g : Tab} (hd : g.det < 0) (hi : g⁻¹ 0 0 < 0) : LCC11.root g * lapse g = vol g := by rw [root_room, LCC8.vol_room hd hi, mul_comm]
lemma vol_pos {g : Tab} (hd : g.det < 0) : 0 < vol g := Real.sqrt_pos.2 (by linarith)

/-- where the metric is a metric the helper's part takes this form -/
lemma aid_eq (G : ℝ) {h : Space → Tab} {x : Space} (hd : (h x).det < 0) (hi : (h x)⁻¹ 0 0 < 0) (l : Space → Space) :
    aid G h l x = (4 * Theta (h x) (still h x) * vent l x - 6 * vent l x ^ 2 / vol (h x)) / (16 * Real.pi * G) := by
  have v := (vol_pos hd).ne'
  unfold aid; rw [root_lapse hd hi]; field_simp

theorem e2a (c : Par) (n : LCC2.Num) (mu : ℝ) (rb rc u : Space → ℝ) (l : Space → Space) (h : ∀ x, vent l x = 0) : act c n mu rb rc u l = LCC8.act c { n with lam := 0 } mu rb rc u := by
  funext F x
  simp [act, aid, h x]

theorem e3 : E3 := by
  intro mu l
  refine ⟨fun c n rb rc u F a1 a2 a3 a4 a5 a6 a7 a8 => ?_, fun c n rb rc u F x b1 b2 b3 b4 b5 b6 b7 b8 b9 b10 b11 hP hX => ?_⟩
  · have v := LCC8.v7 mu c { n with lam := 0 } rb rc u F a1 a2 a3 a4 a5 a6 a7 a8
    simpa [act] using v
  · refine LCC8.v8 mu c { n with lam := 0 } rb rc u F x b1 b2 b3 b4 b5 b6 b7 b8 b9 b10 b11 (fun Q => ?_) (fun v => ?_)
    · have h := (hP Q).sub_const (aid c.G F.h l x)
      simpa [act] using h
    · have h := (hX v).sub_const (aid c.G F.h l x)
      simpa [act] using h
end LCC12
