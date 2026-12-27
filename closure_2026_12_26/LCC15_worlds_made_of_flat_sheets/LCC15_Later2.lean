import LCC15_First
import LCC15_NearFacts3
/-! TWO FAMILIES WHOSE MOVING DATA AND ALL THE REST ARE e APART: all that the rates are made of is e apart, also where the bits of matter stand. -/
open MeasureTheory Set Filter Topology
namespace LCC15.Later
open LCC1 LCC2 LCC3 LCC13 LCC15.Fm
section general
variable {ι α : Type*} {l : Filter ι} {e : ι → ℝ}
lemma od_abs {f : ι → α → ℝ} (h : Od l e f) : Od l e fun i x => |f i x| := h.le fun i x => by rw [abs_abs]
/-- read at places near each other, one of the two nowhere steep -/
lemma tw_move {f1 f2 : ι → ℝ → ℝ} {X1 X2 : ι → α → ℝ} (h : Tw l e f2 f1) (lp : Lp l f1) (hX : Od l e fun i q => X2 i q - X1 i q) : Tw l e (fun i q => f2 i (X2 i q)) fun i q => f1 i (X1 i q) := by
  refine ⟨h.bl.at X2, h.br.at X1, ((h.d.at X2).add (g := fun i q => f1 i (X2 i q) - f1 i (X1 i q)) ?_).congr fun i q => by ring⟩
  obtain ⟨L, L0, lp⟩ := lp
  obtain ⟨C, C0, hX⟩ := hX
  refine ⟨L * C, by positivity, ?_⟩
  filter_upwards [lp, hX] with i a b q
  exact (a _ _).trans ((mul_le_mul_of_nonneg_left (b q) L0).trans_eq (by ring))
/-- the root of what is at least one -/
lemma tw_root {f1 f2 : ι → α → ℝ} (h : Tw l e f2 f1) (h1 : ∀ i x, 1 ≤ f1 i x) (h2 : ∀ i x, 1 ≤ f2 i x) : Tw l e (fun i x => √(f2 i x)) fun i x => √(f1 i x) := by
  have low : ∀ u : ℝ, 1 ≤ u → 1 ≤ √u := fun u hu => Real.one_le_sqrt.2 hu
  have up : ∀ u : ℝ, 1 ≤ u → |√u| ≤ |u| := fun u hu => by
    rw [abs_of_nonneg (Real.sqrt_nonneg _), abs_of_nonneg (by linarith)]
    nlinarith [low u hu, Real.sq_sqrt (show 0 ≤ u by linarith)]
  refine ⟨h.bl.le fun i x => up _ (h2 i x), h.br.le fun i x => up _ (h1 i x), h.d.le fun i x => ?_⟩
  have a := low _ (h1 i x); have b := low _ (h2 i x)
  have e : f2 i x - f1 i x = (√(f2 i x) - √(f1 i x)) * (√(f2 i x) + √(f1 i x)) := by
    have := Real.sq_sqrt (show 0 ≤ f1 i x by linarith [h1 i x]); have := Real.sq_sqrt (show 0 ≤ f2 i x by linarith [h2 i x]); nlinarith
  rw [e, abs_mul]
  exact le_mul_of_one_le_right (abs_nonneg _) (by rw [abs_of_nonneg (by linarith)]; linarith)
/-- sums round the circle -/
lemma tw_rd {A : ℝ} (hA : 0 ≤ A) {f1 f2 : ι → ℝ → ℝ} (h : Tw l e f2 f1) (c1 : ∀ i, Continuous (f1 i)) (c2 : ∀ i, Continuous (f2 i)) : Tw l e (fun i (_ : ℝ) => Rd A (f2 i)) fun i _ => Rd A (f1 i) :=
  ⟨(Bd.lin h.bl hA).fn.bd1, (Bd.lin h.br hA).fn.bd1, (((h.d.o1 hA).on hA).congr fun i => Rd_sub (c2 i) (c1 i)).fn⟩
lemma lo_rd {A : ℝ} (hA : 0 < A) {f : ι → ℝ → ℝ} (h : Lo l f) (c : ∀ i, Continuous (f i)) : Lo l fun i (_ : ℝ) => Rd A (f i) := by
  obtain ⟨a, a0, h⟩ := h
  refine ⟨A * a, by positivity, h.mono fun i hi _ => ?_⟩
  rw [← Rd_const a]; exact Rd_mono hA.le continuous_const (c i) hi
end general

variable {ι : Type*} {k : ℕ}
/-- all the rest is e apart: what `Fm.Duo.close` says -/
def Cl (c : Par) (l : Filter ι) (e : ι → ℝ) (F1 F2 : Fm ι k) : Prop :=
  (Od l e (be F1 F2) ∧ Od l e (be' F1 F2)) ∧ (Od l e (nn F1 F2) ∧ Od l e (nn' F1 F2)) ∧ (Od l e (dY F1 F2) ∧ Od l e (dY' c F1 F2)) ∧ Od l e (dg c F1 F2) ∧
      (Od l e fun i x => F2.Q i x - F1.Q i x) ∧ On l e fun i => F2.c1 i - F1.c1 i
/-- the first family is nowhere steep -/
structure Stp (l : Filter ι) (F : Fm ι k) : Prop where
  r : Lp l F.r
  Q : Lp l F.Q
  B' : Lp l F.B'
  N' : Lp l F.N'
/-- the slope in the threshold -/
noncomputable def TT (c : Par) (F : Fm ι k) (i : ι) (x : ℝ) : ℝ := Ts c (F.th i) (F.p i x)
/-- the slope of the push's potential -/
noncomputable def Y' (c : Par) (F : Fm ι k) (i : ι) (x : ℝ) : ℝ := F.N i x * F.r i x * F.b i x * F.g c i x

set_option linter.unusedSectionVars false
section two
variable {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {l : Filter ι} {e o : ι → ℝ} {F1 F2 : Fm ι k} (D : Duo A c m h l e o F1 F2) (H : Cl c l e F1 F2) (P : Stp l F1)
include D
lemma tw : Tw l e (fun i (p : Bit m) => F2.w i p.1.1 p.1.2) fun i p => F1.w i p.1.1 p.1.2 := .of D.bw D.w D.e1
include H
lemma tB : Tw l e F2.B F1.B := .of D.bB H.1.1 D.e1
lemma tb : Tw l e F2.b F1.b := (tB D H).exp
lemma tB' : Tw l e F2.B' F1.B' := .of D.bB' H.1.2 D.e1
lemma tN : Tw l e F2.N F1.N := .of D.bN H.2.1.1 D.e1
lemma tN' : Tw l e F2.N' F1.N' := .of D.bN' H.2.1.2 D.e1
lemma tY : Tw l e F2.Y F1.Y := .of D.bY H.2.2.1.1 D.e1
lemma tg : Tw l e (F2.g c) (F1.g c) := .of D.bg H.2.2.2.1 D.e1
lemma tQ : Tw l e F2.Q F1.Q := .of D.bQ H.2.2.2.2.1 D.e1
lemma tc1 : Tw l e (fun i (_ : ℝ) => F2.c1 i) fun i _ => F1.c1 i := .of D.bc H.2.2.2.2.2.fn D.e1
lemma tY' : Tw l e (Y' c F2) (Y' c F1) := by
  have := tN D H; have := D.twr; have := tb D H; have := tg D H
  show Tw l e (fun i x => F2.N i x * F2.r i x * F2.b i x * F2.g c i x) fun i x => F1.N i x * F1.r i x * F1.b i x * F1.g c i x
  sz
lemma tv : Tw l e F2.v F1.v := by
  have := D.twr; have := tb D H
  show Tw l e (fun i x => F2.r i x * F2.b i x ^ 3) fun i x => F1.r i x * F1.b i x ^ 3
  sz
/-- the slope of the push's energy in the threshold -/
lemma tTs : Tw l e (TT c F2) (TT c F1) := by
  have a := tg D H; have G := c.hG; have a0 := c.ha; have pi := Real.pi_pos
  have bT : ∀ {F : Fm ι k}, F.Eqs A c m h → Bd l (F.g c) → Bd l (TT c F) := fun {F} E b =>
    ((Bd.const (c.a0 / (4 * Real.pi * c.G))).mul b).le fun i x => by
      rw [abs_mul, abs_of_nonneg (show 0 ≤ c.a0 / (4 * Real.pi * c.G) by positivity)]; exact Ts_le c (E.th0 i) _
  refine ⟨bT D.E2 a.bl, bT D.E1 a.br, ?_⟩
  have g1 := a.br.abs; have g2 := a.bl.abs
  have b : Bd l fun i x => c.a0 ^ 2 / (4 * Real.pi * c.G) * (1 + |F1.g c i x| * c.a0⁻¹) * (1 + |F2.g c i x| * c.a0⁻¹) := by sz
  have d : Od l e fun i x => |F2.th i - F1.th i| + |F2.g c i x - F1.g c i x| * c.a0⁻¹ := (od_abs D.th.fn).add ((od_abs a.d).mul_bd (.const _))
  refine (Od.bd_mul b d).le fun i x => ?_
  refine (Ts_by c (D.E1.th0 i) (D.E2.th0 i) (F1.p i x) (F2.p i x)).trans (le_of_eq_of_le ?_ (le_abs_self _))
  simp only [div_eq_mul_inv]; rfl
/-- the push's energy -/
lemma tW : Tw l e (F2.W c) (F1.W c) := by
  have a := tg D H; have G := c.hG; have a0 := c.ha; have ee := c.he; have pi := Real.pi_pos
  have th := D.tth
  have p1 := D.E1.bp a.br th.br; have p2 := D.E2.bp a.bl th.bl
  have bW : ∀ {F : Fm ι k}, F.Eqs A c m h → Bd l (F.g c) → Bd l F.p → Bd l (F.W c) := fun {F} E b b' => (b.mul b').le fun i x => by
    have u := Hs_nonneg c (E.th0 i) (F.p i x)
    have v := NearF.Ws_nonneg c (E.th0 i) (F.p i x)
    unfold Hs at u
    show |Ws c (F.th i) (F.p i x)| ≤ |gs c (F.th i) (F.p i x) * F.p i x|
    rw [abs_of_nonneg v]; exact (by linarith : _ ≤ gs c (F.th i) (F.p i x) * F.p i x).trans (le_abs_self _)
  refine ⟨bW D.E2 a.bl p2, bW D.E1 a.br p1, ?_⟩
  -- the second flux read with the first threshold
  have s : Od l e fun i x => gs c (F1.th i) (F2.p i x) - F2.g c i x := ((Od.bd_mul (.const (c.a0 / c.eps)) (D.th.fn (α := ℝ)))).le fun i x => by
    rw [abs_mul, abs_of_nonneg (show 0 ≤ c.a0 / c.eps by positivity), abs_sub_comm (F2.th i)]
    exact Aux.gs_thr c (D.E2.th0 i) (D.E1.th0 i) _
  have s1 : Od l e fun i x => gs c (F1.th i) (F2.p i x) - F1.g c i x := (s.add a.d).congr fun i x => by ring
  have m1 := (Tw.of a.br s1 D.e1).bl.abs; have m2 := a.br.abs; have q2 := p2.abs
  have b : Bd l fun i x => (1 + c.eps) / (4 * Real.pi * c.G) * (|F1.g c i x| + |gs c (F1.th i) (F2.p i x)|) := by sz
  have b' : Bd l fun i x => c.a0 / c.eps * |F2.p i x| := by sz
  refine ((Od.bd_mul b' (od_abs (D.th.fn (α := ℝ)))).add (Od.bd_mul b (od_abs s1))).le fun i x => le_trans ?_ (le_abs_self _)
  have u := Ws_thr c (D.E1.th0 i) (D.E2.th0 i) (F2.p i x)
  have v := Ws_by c (D.E1.th0 i) (F1.p i x) (F2.p i x)
  refine (abs_sub_le _ (Ws c (F1.th i) (F2.p i x)) _).trans (add_le_add (u.trans_eq (by ring)) v)
/-! ### where the bits stand -/
include P
omit P in
lemma lpg : Lp l (F1.g c) := by
  have p1 := D.E1.bp D.bg D.bth
  have bP := bP D.bb p1
  exact D.E1.lpg D.bB D.bB' bP (D.E1.lpP D.hA D.m0 D.mc D.hc D.hm (tv D H).br D.bnu D.d1)
lemma xr : Tw l e (fun i (p : Bit m) => F2.r i (F2.X i p.1.1 p.1.2)) fun i p => F1.r i (F1.X i p.1.1 p.1.2) := tw_move D.twr P.r D.X
lemma xQ : Tw l e (fun i (p : Bit m) => F2.Q i (F2.X i p.1.1 p.1.2)) fun i p => F1.Q i (F1.X i p.1.1 p.1.2) := tw_move (tQ D H) P.Q D.X
lemma xB' : Tw l e (fun i (p : Bit m) => F2.B' i (F2.X i p.1.1 p.1.2)) fun i p => F1.B' i (F1.X i p.1.1 p.1.2) := tw_move (tB' D H) P.B' D.X
lemma xN' : Tw l e (fun i (p : Bit m) => F2.N' i (F2.X i p.1.1 p.1.2)) fun i p => F1.N' i (F1.X i p.1.1 p.1.2) := tw_move (tN' D H) P.N' D.X
omit P in
lemma xN : Tw l e (fun i (p : Bit m) => F2.N i (F2.X i p.1.1 p.1.2)) fun i p => F1.N i (F1.X i p.1.1 p.1.2) := tw_move (tN D H) (.slope (fun i => (D.E1.tN i).d) D.bN') D.X
omit P in
lemma xb : Tw l e (fun i (p : Bit m) => F2.b i (F2.X i p.1.1 p.1.2)) fun i p => F1.b i (F1.X i p.1.1 p.1.2) :=
  (tw_move (tB D H) (.slope (fun i => (D.E1.tB i).d) D.bB') D.X).exp
lemma xg : Tw l e (fun i (p : Bit m) => F2.g c i (F2.X i p.1.1 p.1.2)) fun i p => F1.g c i (F1.X i p.1.1 p.1.2) := tw_move (tg D H) (lpg D H) D.X
lemma xY' : Tw l e (fun i (p : Bit m) => Y' c F2 i (F2.X i p.1.1 p.1.2)) fun i p => Y' c F1 i (F1.X i p.1.1 p.1.2) := by
  have := xN D H; have := xr D H P; have := xb D H; have := xg D H P
  show Tw l e (fun i (p : Bit m) => F2.N i (F2.X i p.1.1 p.1.2) * F2.r i (F2.X i p.1.1 p.1.2) * F2.b i (F2.X i p.1.1 p.1.2) * F2.g c i (F2.X i p.1.1 p.1.2))
    fun i p => F1.N i (F1.X i p.1.1 p.1.2) * F1.r i (F1.X i p.1.1 p.1.2) * F1.b i (F1.X i p.1.1 p.1.2) * F1.g c i (F1.X i p.1.1 p.1.2)
  sz
omit P in
lemma xga : Tw l e (fun i (p : Bit m) => F2.ga i p.1.1 p.1.2) fun i p => F1.ga i p.1.1 p.1.2 := by
  have := xb D H; have := tw D
  have := D.lb.at fun i (p : Bit m) => F1.X i p.1.1 p.1.2; have := D.lb2.at fun i (p : Bit m) => F2.X i p.1.1 p.1.2
  refine tw_root (f2 := fun i (p : Bit m) => 1 + F2.w i p.1.1 p.1.2 ^ 2 / F2.b i (F2.X i p.1.1 p.1.2) ^ 2) (f1 := fun i p => 1 + F1.w i p.1.1 p.1.2 ^ 2 / F1.b i (F1.X i p.1.1 p.1.2) ^ 2) (by sz)
    (fun i p => le_add_of_nonneg_right (by positivity)) fun i _ => le_add_of_nonneg_right (by positivity)
omit D H P in
lemma lga (F : Fm ι k) : Lo l fun i (p : Bit m) => F.ga i p.1.1 p.1.2 := ⟨1, one_pos, .of_forall fun i p => ga1 F i _ _⟩
end two
end LCC15.Later
