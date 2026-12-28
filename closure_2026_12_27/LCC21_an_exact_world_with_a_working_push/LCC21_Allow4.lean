import LCC21_Allow3
import LCC21_Cont
import LCC19_Moment
/-! IF THE EQUATIONS HOLD AT EVERY HEIGHT, the action does not change to first order when any field but the places of matter is changed. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3 LCC13
open LCC4 (emb spot_emb)
open LCC19.Whole

variable {s : Sheet} {r A : ℝ} {w : Law} {M0 m0 Ms ms : ℝ → ℝ} {tau : ℝ}

section
variable (g : Good s r A) (hw : ContDiff ℝ 1 w.thr) (h : Heap A M0 m0 Ms ms) (E : Eqs w s r tau M0 m0 Ms ms) {J : Set ℝ} {f : Event → Chg} (hf : LCC3.Bump J f) (fs : ∀ e i j, (f e).1 i j = (f e).1 j i)
include g h hf
omit hf in
/-- one kind against the same kind at rest -/
lemma mv_null (hf : LCC3.Bump J f) (j : Fin 5) : Null fun e => mv (s.n (e 1)) (s.y (e 1)) (s.κ (e 1)) (s.rj r j (e 1)) (if j = 0 then M0 (e 1) else Ms (e 1)) (if j = 0 then m0 (e 1) else ms (e 1)) (run r j) (f e)
    - mv (s.n (e 1)) (s.y (e 1)) (s.κ (e 1)) (s.rj r j (e 1)) (if j = 0 then M0 (e 1) else Ms (e 1)) (if j = 0 then m0 (e 1) else ms (e 1)) (run r j) (f (spot (fun z : Event => z 0 • run r j) e)) := by
  have n := c_n g; have y := g.y1.continuous; have k := g.k1.continuous
  have cM : Continuous fun x => if j = 0 then M0 x else Ms x := by split_ifs; exacts [h.cont.1, h.cont.2.2.1]
  have cm : Continuous fun x => if j = 0 then m0 x else ms x := by split_ifs; exacts [h.cont.2.1, h.cont.2.2.2]
  have cr : Continuous (s.rj r j) := by
    have := c_Z g; unfold Sheet.rj; split_ifs <;> fun_prop
  have r0 : ∀ x, 2 * s.rj r j x ≠ 0 := fun x => mul_ne_zero two_ne_zero (rj_pos g j x).ne'
  have n0 : ∀ x, 2 * s.n x ≠ 0 := fun x => mul_ne_zero two_ne_zero (g.pos x).1.ne'
  have b1 : Continuous fun x => -((if j = 0 then M0 x else Ms x) / (2 * s.rj r j x)) := (cM.div (continuous_const.mul cr) r0).neg
  have b2 : Continuous fun x => (if j = 0 then m0 x else ms x) * s.n x := cm.mul n
  have b3 : Continuous fun x => -((if j = 0 then m0 x else ms x) * (s.y x + s.κ x) / (2 * s.n x)) := ((cm.mul (y.add k)).div (continuous_const.mul n) n0).neg
  refine (((null_shift hf (lV (run r j)) r j b1).add (null_shift hf (ly + lk) r j b2)).add (null_shift hf (lH 0 0) r j b3)).of fun e => ?_
  simp only [lV_at, add_apply, ly_at, lk_at, lH_at]
  unfold mv; ring
include hw E fs
/-- THE FIRST CHANGE IS NOTHING -/
theorem Ia_null : Null (Ia w (heap M0 m0 Ms ms) (s.story r) f) := by
  obtain ⟨c1, c2, c3, c4, c5, c6⟩ := c_right (w := w) g E.first h.cont
  obtain ⟨d1, d2⟩ := c_side (w := w) g
  have a := (((((((((null_high hf (lH 0 0) E.e00 c1).add (null_high hf (lH 2 2 + lH 3 3) E.e22 c2)).add (null_high hf ly E.ey c3)).add (null_high hf lk E.ek c4)).add (null_high hf lν E.en c5)).add (null_high hf lm E.em c6)).add
    (null_side hf (lH 0 1) d1 (c := 0) (by decide))).add (null_side hf (lH 1 2) d2 (c := 2) (by decide))).add (null_side hf (lH 1 3) d2 (c := 3) (by decide))).add (Null.sum (t := Finset.univ) fun j _ => mv_null g h hf j)
  exact a.of fun e => Ia_pieces g hw E (hf.1.differentiable (by simp)) fs e
end

section
variable (hA : 0 < A) (g : Good s r A) (hw : ContDiff ℝ 1 w.thr) (h : Heap A M0 m0 Ms ms) (E : Eqs w s r tau M0 m0 Ms ms) {J : Set ℝ}
include hA g hw h E
/-- so the action does not change to first order -/
lemma kind_none {f : Event → Chg} (hf : LCC3.Bump J f) (fs : ∀ e i j, (f e).1 i j = (f e).1 j i) {F : ℝ → World 5} {L : ℝ → Event → Space} (hF : ∀ t, F t = chF (s.story r).F f t) (hL : ∀ t, L t = chL (s.story r).l f t) :
    HasDerivAt (fun t : ℝ => LCC12.change w (heap M0 m0 Ms ms) (s.story r).F (s.story r).l (F t) (L t)) 0 0 := by
  have a := first_all (w := w) hA (heap_stuff h) (sheet_fits g w hw J) hf
  rw [(Ia_null g hw h E hf fs).2] at a
  simp only [hF, hL]; exact a

/-- all fields but the places -/
theorem fields_none :
    (∀ H : Event → Tab, (∀ e, (H e).IsSymm) → (∀ a b, LCC3.Bump J fun e => H e a b) → HasDerivAt (fun t : ℝ => LCC12.change w (heap M0 m0 Ms ms) (s.story r).F (s.story r).l { (s.story r).F with g := fun e => (s.story r).F.g e + t • H e } (s.story r).l) 0 0) ∧
    (∀ f : Event → ℝ, LCC3.Bump J f → HasDerivAt (fun t : ℝ => LCC12.change w (heap M0 m0 Ms ms) (s.story r).F (s.story r).l { (s.story r).F with y := fun e => (s.story r).F.y e + t * f e } (s.story r).l) 0 0) ∧
    (∀ f : Event → ℝ, LCC3.Bump J f → HasDerivAt (fun t : ℝ => LCC12.change w (heap M0 m0 Ms ms) (s.story r).F (s.story r).l { (s.story r).F with nu := fun e => (s.story r).F.nu e + t * f e } (s.story r).l) 0 0) ∧
    (∀ f : Event → ℝ, LCC3.Bump J f → HasDerivAt (fun t : ℝ => LCC12.change w (heap M0 m0 Ms ms) (s.story r).F (s.story r).l { (s.story r).F with kap := fun e => (s.story r).F.kap e + t * f e } (s.story r).l) 0 0) ∧
    (∀ f : Event → ℝ, LCC3.Bump J f → HasDerivAt (fun t : ℝ => LCC12.change w (heap M0 m0 Ms ms) (s.story r).F (s.story r).l { (s.story r).F with mu := fun e => (s.story r).F.mu e + t * f e } (s.story r).l) 0 0) ∧
    (∀ V : Event → Space, LCC3.Bump J V → HasDerivAt (fun t : ℝ => LCC12.change w (heap M0 m0 Ms ms) (s.story r).F (s.story r).l { (s.story r).F with P := fun e => (s.story r).F.P e + t • V e } (s.story r).l) 0 0) ∧
    (∀ V : Event → Space, LCC3.Bump J V → HasDerivAt (fun t : ℝ => LCC12.change w (heap M0 m0 Ms ms) (s.story r).F (s.story r).l { (s.story r).F with Q := fun e => (s.story r).F.Q e + t • V e } (s.story r).l) 0 0) ∧
    (∀ V : Event → Space, LCC3.Bump J V → HasDerivAt (fun t : ℝ => LCC12.change w (heap M0 m0 Ms ms) (s.story r).F (s.story r).l { (s.story r).F with Z := fun e => (s.story r).F.Z e + t • V e } (s.story r).l) 0 0) ∧
    (∀ V : Event → Space, LCC3.Bump J V → HasDerivAt (fun t : ℝ => LCC12.change w (heap M0 m0 Ms ms) (s.story r).F (s.story r).l { (s.story r).F with Xi := fun e => (s.story r).F.Xi e + t • V e } (s.story r).l) 0 0) ∧
    ∀ V : Event → Space, LCC3.Bump J V → HasDerivAt (fun t : ℝ => LCC12.change w (heap M0 m0 Ms ms) (s.story r).F (s.story r).l (s.story r).F fun e => (s.story r).l e + t • V e) 0 0 := by
  refine ⟨fun H hs hb => ?_, fun f hf => ?_, fun f hf => ?_, fun f hf => ?_, fun f hf => ?_, fun V hV => ?_, fun V hV => ?_, fun V hV => ?_, fun V hV => ?_, fun V hV => ?_⟩
  · refine kind_none hA g hw h E (f := fun e => (((fun a b => H e a b) : TT), 0, 0, 0)) (bump_map (p := fun x : TT => ((x, 0, 0, 0) : Chg)) (by fun_prop) rfl (tab_bump hb)) (fun e i j => ?_) (fun t => by one_field) fun t => by funext e; simp [chL]
    have := congrFun (congrFun (hs e) i) j; exact this.symm
  · exact kind_none hA g hw h E (f := fun e => (0, (f e, 0, 0, 0), 0, 0)) (bump_map (p := fun x : ℝ => ((0, (x, 0, 0, 0), 0, 0) : Chg)) (by fun_prop) rfl hf) (fun _ _ _ => rfl) (fun t => by one_field) fun t => by funext e; simp [chL]
  · exact kind_none hA g hw h E (f := fun e => (0, (0, f e, 0, 0), 0, 0)) (bump_map (p := fun x : ℝ => ((0, (0, x, 0, 0), 0, 0) : Chg)) (by fun_prop) rfl hf) (fun _ _ _ => rfl) (fun t => by one_field) fun t => by funext e; simp [chL]
  · exact kind_none hA g hw h E (f := fun e => (0, (0, 0, f e, 0), 0, 0)) (bump_map (p := fun x : ℝ => ((0, (0, 0, x, 0), 0, 0) : Chg)) (by fun_prop) rfl hf) (fun _ _ _ => rfl) (fun t => by one_field) fun t => by funext e; simp [chL]
  · exact kind_none hA g hw h E (f := fun e => (0, (0, 0, 0, f e), 0, 0)) (bump_map (p := fun x : ℝ => ((0, (0, 0, 0, x), 0, 0) : Chg)) (by fun_prop) rfl hf) (fun _ _ _ => rfl) (fun t => by one_field) fun t => by funext e; simp [chL]
  · exact kind_none hA g hw h E (f := fun e => (0, 0, (V e, 0, 0, 0), 0)) (bump_map (p := fun x : Space => ((0, 0, (x, 0, 0, 0), 0) : Chg)) (by fun_prop) rfl hV) (fun _ _ _ => rfl) (fun t => by one_field) fun t => by funext e; simp [chL]
  · exact kind_none hA g hw h E (f := fun e => (0, 0, (0, V e, 0, 0), 0)) (bump_map (p := fun x : Space => ((0, 0, (0, x, 0, 0), 0) : Chg)) (by fun_prop) rfl hV) (fun _ _ _ => rfl) (fun t => by one_field) fun t => by funext e; simp [chL]
  · exact kind_none hA g hw h E (f := fun e => (0, 0, (0, 0, V e, 0), 0)) (bump_map (p := fun x : Space => ((0, 0, (0, 0, x, 0), 0) : Chg)) (by fun_prop) rfl hV) (fun _ _ _ => rfl) (fun t => by one_field) fun t => by funext e; simp [chL]
  · exact kind_none hA g hw h E (f := fun e => (0, 0, (0, 0, 0, V e), 0)) (bump_map (p := fun x : Space => ((0, 0, (0, 0, 0, x), 0) : Chg)) (by fun_prop) rfl hV) (fun _ _ _ => rfl) (fun t => by one_field) fun t => by funext e; simp [chL]
  · exact kind_none hA g hw h E (f := fun e => (0, 0, 0, V e)) (bump_map (p := fun x : Space => ((0, 0, 0, x) : Chg)) (by fun_prop) rfl hV) (fun _ _ _ => rfl) (fun t => by one_field) fun t => rfl
end
end LCC21
