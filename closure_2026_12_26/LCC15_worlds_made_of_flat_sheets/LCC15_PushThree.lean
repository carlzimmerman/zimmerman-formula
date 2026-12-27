import LCC15_PushTwo
/-! THE PUSH, second part: the flux is left out where nothing is pulled; then flux, pull and potential of two families are at most as far apart as everything else. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
/-- where nothing is pulled the energy is that of no flux -/
lemma still (c : Par) {d p : ℝ} (hd : 0 < d) (h : gs c d p = 0) : Ws c d p = Ws c d 0 ∧ Hs c d p = Hs c d 0 := by
  have a := Ws_by c hd 0 p
  rw [h, gs_zero c, sub_self, abs_zero, mul_zero] at a
  have b := sub_eq_zero.1 (abs_nonpos_iff.1 a)
  exact ⟨b, by unfold Hs; rw [h, gs_zero c, b]; ring⟩
lemma Ws_none (c : Par) {d d' : ℝ} (hd : 0 < d) (hd' : 0 < d') : Ws c d' 0 = Ws c d 0 := by
  have a := Ws_thr c hd hd' 0
  rw [abs_zero, mul_zero] at a; exact sub_eq_zero.1 (abs_nonpos_iff.1 a)
lemma Hs_none (c : Par) {d d' : ℝ} (hd : 0 < d) (hd' : 0 < d') : Hs c d' 0 = Hs c d 0 := by unfold Hs; rw [Ws_none c hd hd', gs_zero c, gs_zero c]
namespace Fm
variable {ι : Type*} {k : ℕ}
/-- nothing is pulled on either -/
def dead (c : Par) (F1 F2 : Fm ι k) (i : ι) : Prop := ∀ x, F1.g c i x = 0 ∧ F2.g c i x = 0
open Classical in
/-- the first family, its flux left out where nothing is pulled -/
noncomputable def low (c : Par) (F1 F2 : Fm ι k) : Fm ι k := { F1 with P := fun i x => if dead c F1 F2 i then 0 else F1.P i x }
open Classical in
/-- the second family with the moving data of the first -/
noncomputable def mid (c : Par) (F1 F2 : Fm ι k) : Fm ι k := { F2 with r := F1.r, Q := F1.Q, X := F1.X, w := F1.w, ka := F1.ka, th := F1.th, nu := F1.nu, P := fun i x => if dead c F1 F2 i then 0 else F2.P i x }
section pt
variable (c : Par) (F1 F2 : Fm ι k)
open Classical in
lemma low_p {i : ι} (x : ℝ) : (dead c F1 F2 i → (low c F1 F2).p i x = 0) ∧ (¬dead c F1 F2 i → (low c F1 F2).p i x = F1.p i x) := by
  constructor <;> intro h
  · show (if dead c F1 F2 i then (0 : ℝ) else F1.P i x) / F1.b i x ^ 2 = 0
    rw [ite_eq_left h, zero_div]
  · show (if dead c F1 F2 i then (0 : ℝ) else F1.P i x) / F1.b i x ^ 2 = _
    rw [ite_eq_right h]; rfl
open Classical in
lemma mid_p {i : ι} (x : ℝ) : (dead c F1 F2 i → (mid c F1 F2).p i x = 0) ∧ (¬dead c F1 F2 i → (mid c F1 F2).p i x = F2.p i x) := by
  constructor <;> intro h
  · show (if dead c F1 F2 i then (0 : ℝ) else F2.P i x) / F2.b i x ^ 2 = 0
    rw [ite_eq_left h, zero_div]
  · show (if dead c F1 F2 i then (0 : ℝ) else F2.P i x) / F2.b i x ^ 2 = _
    rw [ite_eq_right h]; rfl
lemma low_all (h0 : ∀ i, 0 < F1.th i) (i : ι) (x : ℝ) : (low c F1 F2).g c i x = F1.g c i x ∧ (low c F1 F2).W c i x = F1.W c i x ∧ (low c F1 F2).H c i x = F1.H c i x := by
  by_cases h : dead c F1 F2 i
  · have a := (low_p c F1 F2 x).1 h
    have b := still c (h0 i) (h x).1
    refine ⟨?_, ?_, ?_⟩
    · show gs c (F1.th i) ((low c F1 F2).p i x) = _; rw [a, gs_zero c, (h x).1]
    · show Ws c (F1.th i) ((low c F1 F2).p i x) = _; rw [a, ← b.1]; rfl
    · show Hs c (F1.th i) ((low c F1 F2).p i x) = _; rw [a, ← b.2]; rfl
  · have a := (low_p c F1 F2 x).2 h
    refine ⟨?_, ?_, ?_⟩
    · show gs c (F1.th i) ((low c F1 F2).p i x) = _; rw [a]; rfl
    · show Ws c (F1.th i) ((low c F1 F2).p i x) = _; rw [a]; rfl
    · show Hs c (F1.th i) ((low c F1 F2).p i x) = _; rw [a]; rfl
end pt
namespace Duo
variable {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {l : Filter ι} {e o : ι → ℝ} {F1 F2 : Fm ι k} (D : Duo A c m h l e o F1 F2)
include D
lemma cmP (i : ι) : Continuous ((mid c F1 F2).P i) := by
  by_cases h : dead c F1 F2 i
  · exact continuous_const.congr fun x => (ite_eq_left h).symm
  · exact (D.E2.cP i).congr fun x => (ite_eq_right h).symm
lemma clP (i : ι) : Continuous ((low c F1 F2).P i) := by
  by_cases h : dead c F1 F2 i
  · exact continuous_const.congr fun x => (ite_eq_left h).symm
  · exact (D.E1.cP i).congr fun x => (ite_eq_right h).symm
/-- flux per area, left out where nothing is pulled: at most t apart -/
lemma tp : Tw l (t A e F1 F2) (mid c F1 F2).p (low c F1 F2).p where
  bl := D.bp2.le fun i x => by by_cases h : dead c F1 F2 i <;> simp [(mid_p c F1 F2 x).1, (mid_p c F1 F2 x).2, h]
  br := D.bp1.le fun i x => by by_cases h : dead c F1 F2 i <;> simp [(low_p c F1 F2 x).1, (low_p c F1 F2 x).2, h]
  d := by
    obtain ⟨C, C0, a⟩ := D.even_part
    obtain ⟨C1, C10, b⟩ := (D.dp).trans D.ts
    obtain ⟨C2, C20, q⟩ := (D.lb2.pow 2).inv
    refine ⟨C1 + C * C2, by positivity, ?_⟩
    filter_upwards [a, b, q] with i a b q x
    have t0 := D.t0 i
    rw [abs_of_nonneg t0] at b ⊢
    by_cases hd : dead c F1 F2 i
    · rw [(mid_p c F1 F2 x).1 hd, (low_p c F1 F2 x).1 hd, sub_zero, abs_zero]; positivity
    · rw [(mid_p c F1 F2 x).2 hd, (low_p c F1 F2 x).2 hd]
      have a := a.resolve_right hd
      have e : F2.p i x - F1.p i x = (F2.p i x - F1.p i x - (F2.P i 0 - F1.P i 0) / F2.b i x ^ 2) + (F2.P i 0 - F1.P i 0) * (F2.b i x ^ 2)⁻¹ := by rw [div_eq_mul_inv]; ring
      rw [e]
      refine (abs_add_le _ _).trans ?_
      rw [abs_mul]
      have := mul_le_mul a (q x) (abs_nonneg _) (by positivity)
      have := b x
      linarith
/-- the second's pull, energy and so on do not mind the first's threshold much -/
lemma mg : Od l e fun i x => (mid c F1 F2).g c i x - F2.g c i x := by
  obtain ⟨C, C0, h⟩ := D.th
  have ee := c.he; have a0 := c.ha
  refine ⟨c.a0 / c.eps * C, by positivity, h.mono fun i hi x => ?_⟩
  change |F2.th i - F1.th i| ≤ _ at hi
  show |(mid c F1 F2).g c i x - F2.g c i x| ≤ _
  by_cases hd : dead c F1 F2 i
  · have : (mid c F1 F2).g c i x = 0 := by show gs c _ _ = 0; rw [(mid_p c F1 F2 x).1 hd, gs_zero c]
    rw [this, (hd x).2, sub_zero, abs_zero]; positivity
  · have : (mid c F1 F2).g c i x = gs c (F1.th i) (F2.p i x) := by show gs c _ _ = _; rw [(mid_p c F1 F2 x).2 hd]; rfl
    rw [this]
    refine (Aux.gs_thr c (D.E2.th0 i) (D.E1.th0 i) _).trans ?_
    rw [abs_sub_comm, mul_assoc]; exact mul_le_mul_of_nonneg_left hi (by positivity)
lemma mW : Od l e fun i x => F2.W c i x - (mid c F1 F2).W c i x := by
  have ee := c.he; have a0 := c.ha
  refine ((Od.bd_mul (.const (c.a0 / c.eps)) (D.th.fn.mul_bd D.bp2))).le fun i x => ?_
  by_cases hd : dead c F1 F2 i
  · have : (mid c F1 F2).W c i x = Ws c (F1.th i) 0 := by show Ws c _ _ = _; rw [(mid_p c F1 F2 x).1 hd]; rfl
    have b : F2.W c i x = Ws c (F2.th i) 0 := (still c (D.E2.th0 i) (hd x).2).1
    rw [this, b, Ws_none c (D.E1.th0 i) (D.E2.th0 i), sub_self, abs_zero]; positivity
  · have : (mid c F1 F2).W c i x = Ws c (F1.th i) (F2.p i x) := by show Ws c _ _ = _; rw [(mid_p c F1 F2 x).2 hd]; rfl
    rw [this, abs_mul, abs_mul, abs_of_pos (show 0 < c.a0 / c.eps by positivity), ← mul_assoc]
    exact Ws_thr c (D.E1.th0 i) (D.E2.th0 i) _
lemma mH : Od l e fun i x => F2.H c i x - (mid c F1 F2).H c i x := by
  have ee := c.he; have a0 := c.ha
  refine ((Od.bd_mul (.const (8 * (c.a0 / c.eps))) (D.th.fn.mul_bd D.bp2))).le fun i x => ?_
  by_cases hd : dead c F1 F2 i
  · have : (mid c F1 F2).H c i x = Hs c (F1.th i) 0 := by show Hs c _ _ = _; rw [(mid_p c F1 F2 x).1 hd]; rfl
    have b : F2.H c i x = Hs c (F2.th i) 0 := (still c (D.E2.th0 i) (hd x).2).2
    rw [this, b, Hs_none c (D.E1.th0 i) (D.E2.th0 i), sub_self, abs_zero]; positivity
  · have : (mid c F1 F2).H c i x = Hs c (F1.th i) (F2.p i x) := by show Hs c _ _ = _; rw [(mid_p c F1 F2 x).2 hd]; rfl
    rw [this, abs_mul (8 * (c.a0 / c.eps)), abs_mul (F2.th i - F1.th i), abs_of_pos (show 0 < 8 * (c.a0 / c.eps) by positivity)]
    refine (Hs_by c (D.E1.th0 i) (D.E2.th0 i) _ _).trans ?_
    have g := Aux.gs_thr c (D.E1.th0 i) (D.E2.th0 i) (F2.p i x)
    have q : 3 * c.a0 / c.eps * |F2.th i - F1.th i| = 3 * (c.a0 / c.eps * |F2.th i - F1.th i|) := by ring
    rw [q]
    have := mul_le_mul_of_nonneg_left (add_le_add_left g (3 * (c.a0 / c.eps * |F2.th i - F1.th i|))) (show 0 ≤ |F2.p i x| + |F2.p i x| by positivity)
    refine this.trans_eq (by ring)
/-- THE PULLS are at most t apart -/
lemma gt : Od l (t A e F1 F2) (dg c F1 F2) := by
  have ee := c.he; have a0 := c.ha; have G := c.hG; have pi := Real.pi_pos
  have a := ((D.th.trans D.se).trans D.ts).fn (α := ℝ)
  have b := D.tp.d
  obtain ⟨C, C0, a⟩ := a; obtain ⟨C', C0', b⟩ := b
  refine ⟨(c.a0 * C + 4 * Real.pi * c.G * C') / c.eps, by positivity, ?_⟩
  filter_upwards [a, b] with i a b x
  by_cases hd : dead c F1 F2 i
  · unfold dg; rw [(hd x).1, (hd x).2, sub_zero, abs_zero]; positivity
  · have b := b x
    rw [(mid_p c F1 F2 x).2 hd, (low_p c F1 F2 x).2 hd] at b
    refine (gs_lip c (D.E1.th0 i) (D.E2.th0 i) _ _).trans ?_
    rw [div_mul_eq_mul_div]
    refine div_le_div_of_nonneg_right ?_ ee.le
    have := mul_le_mul_of_nonneg_left (a x) a0.le
    have := mul_le_mul_of_nonneg_left b (show 0 ≤ 4 * Real.pi * c.G by positivity)
    linarith
/-- the pull at one threshold -/
lemma mlg : Tw l (t A e F1 F2) ((mid c F1 F2).g c) ((low c F1 F2).g c) := by
  have a : Od l (t A e F1 F2) fun i x => (mid c F1 F2).g c i x - (low c F1 F2).g c i x := (((D.mg.trans D.se).trans D.ts).add D.gt).congr fun i x => by rw [(low_all c F1 F2 D.E1.th0 i x).1]; unfold dg; ring
  have b : Bd l ((low c F1 F2).g c) := D.bg.congr fun i x => (low_all c F1 F2 D.E1.th0 i x).1.symm
  exact .of b a ((D.e1.add D.z1).add D.y1)
/-- in squares it is told by j and e -/
lemma mlg2 : O2 A l (σ A c e F1 F2) fun i x => (mid c F1 F2).g c i x - (low c F1 F2).g c i x := by
  have hc : ∀ i, Continuous fun x => (mid c F1 F2).g c i x - F2.g c i x := fun i => by
    refine (((gs_cont c (D.E1.th0 i)).comp ?_)).sub (D.E2.cg i)
    exact (D.cmP i).div₀ ((D.E2.cb i).pow 2) fun x => (pow_pos (F2.b0 i x) 2).ne'
  refine (O2.add D.hA.le hc D.cdg (((D.mg.trans D.se).trans D.σs).o2 D.hA.le) ((rt_o2 D.hA.le (dg c F1 F2)).trans D.σj)).congr fun i x => ?_
  rw [(low_all c F1 F2 D.E1.th0 i x).1]; unfold dg; ring
/-! ### energies at one threshold -/
lemma mlW : Dq l (fun _ => 1) (fun i x => |(mid c F1 F2).g c i x - (low c F1 F2).g c i x|) fun i x => (mid c F1 F2).W c i x - (low c F1 F2).W c i x := by
  obtain ⟨C, C0, a⟩ := D.mlg.bl; obtain ⟨C', C0', b⟩ := D.mlg.br
  have ee := c.he; have G := c.hG; have pi := Real.pi_pos
  refine ⟨(1 + c.eps) / (4 * Real.pi * c.G) * (C' + C), by positivity, ?_⟩
  filter_upwards [a, b] with i a b x
  rw [abs_one, mul_one]
  refine (Ws_by c (D.E1.th0 i) _ _).trans ?_
  have := a x; have := b x
  exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (add_le_add (b x) (a x)) (by positivity)) (abs_nonneg _)
lemma mlH : Dq l (fun _ => 1) (fun i x => |(mid c F1 F2).g c i x - (low c F1 F2).g c i x|) fun i x => (mid c F1 F2).H c i x - (low c F1 F2).H c i x := by
  obtain ⟨C, C0, a⟩ := D.tp.bl; obtain ⟨C', C0', b⟩ := D.tp.br
  refine ⟨C' + C, by positivity, ?_⟩
  filter_upwards [a, b] with i a b x
  rw [abs_one, mul_one]
  refine (Hs_by c (D.E1.th0 i) (D.E1.th0 i) _ _).trans ?_
  rw [sub_self, abs_zero, mul_zero, add_zero]
  exact mul_le_mul_of_nonneg_right (add_le_add (b x) (a x)) (abs_nonneg _)
end Duo
end Fm
end LCC15
