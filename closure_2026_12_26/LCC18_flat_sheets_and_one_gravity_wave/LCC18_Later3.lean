import LCC18_Later2
import LCC15_Later3
/-! TWO FAMILIES e APART, a wave let in: their rates are at most a fixed number times e apart. -/
open MeasureTheory Set Filter Topology
set_option linter.unusedSectionVars false
namespace LCC18.Later
open LCC1 LCC2 LCC3 LCC13 LCC15 LCC18 LCC18.Fm
open LCC15.Later (od_abs tw_move tw_root tw_rd lo_rd)
variable {ι : Type*} {k : ℕ}
/-! ### the rates, as the theorems rate_... give them -/
section rates
/-! g: the uneven growth, z: the beat of the wave. (The family's own Q holds both as one) -/
variable (A : ℝ) (c : Par) (m h : Fin k → ℝ → ℝ) (F : Fm ι k) (g z : ι → ℝ → ℝ)
noncomputable def Rr (i : ι) (x : ℝ) : ℝ := 3 * F.N i x * (g i x / F.b i x ^ 3) * F.r i x
/-- psi -/
noncomputable def Rz (i : ι) (x : ℝ) : ℝ := F.N i x * (z i x / F.b i x ^ 3)
/-- N kap by the threshold's slope T; then the bending's trace, the mean charge being M -/
noncomputable def kap (T : ι → ℝ) (i : ι) : ℝ := Rd A (fun x => F.r i x * F.b i x ^ 3 * F.N i x * (T i * TT c F i x)) / Rd A (F.v i)
noncomputable def Rk (T M : ι → ℝ) (i : ι) : ℝ := -(F.c1 i) / 2 - 12 * Real.pi * c.G * kap A c F T i * M i
noncomputable def RV (q : ι → ℝ) (i : ι) : ℝ := q i * Rd A fun x => F.r i x * F.b i x ^ 3 * F.N i x
noncomputable def RX (i : ι) (j : Fin k) (q : ℝ) : ℝ := F.N i (F.X i j q) * F.w i j q / (F.b i (F.X i j q) ^ 2 * F.r i (F.X i j q) * F.ga i j q)
noncomputable def Rw (i : ι) (j : Fin k) (q : ℝ) : ℝ := -(F.ga i j q / F.r i (F.X i j q)) * F.N' i (F.X i j q) - h j q / m j q * Y' c F i (F.X i j q) / F.r i (F.X i j q)
  - 3 * F.N i (F.X i j q) * g i (F.X i j q) * F.w i j q / F.b i (F.X i j q) ^ 3 + F.N i (F.X i j q) * F.w i j q ^ 2 * F.B' i (F.X i j q) / (F.r i (F.X i j q) * F.b i (F.X i j q) ^ 2 * F.ga i j q)
noncomputable def Q1 (i : ι) (x : ℝ) : ℝ := -(F.c1 i) / 6 * F.b i x ^ 3 + F.ka i / 2 * F.N i x * F.b i x ^ 3 - 3 / 2 * F.N i x * g i x ^ 2 / F.b i x ^ 3
  - F.b i x / (2 * F.r i x ^ 2) * (F.N i x * F.B' i x ^ 2 + 2 * F.N' i x * F.B' i x) + 4 * Real.pi * c.G * F.b i x ^ 3 * (F.nu i * F.Y i x - F.N i x * F.W c i x)
  + F.N i x / 2 * (z i x ^ 2 / F.b i x ^ 3 + F.b i x * F.U i x ^ 2)
noncomputable def Q2 (i : ι) (j : Fin k) (q : ℝ) : ℝ := F.N i (F.X i j q) / F.r i (F.X i j q) * (F.ga i j q - 1 / F.ga i j q)
noncomputable def RQ (i : ι) : ℝ := Rd A (Q1 c F g z i) + 4 * Real.pi * c.G * ∑ j, Rd A fun q => m j q * Q2 F i j q
end rates

section smooth
variable {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {F : Fm ι k} (E : F.Eqs A c m h)
include E
lemma cTT (i : ι) : Continuous (TT c F i) := by
  refine continuous_iff_continuousAt.2 fun x => tendsto_iff_norm_sub_tendsto_zero.2 ?_
  have cg : Continuous fun y => gs c (F.th i) (F.p i y) := E.cg i
  have b : Continuous fun y => c.a0 ^ 2 / (4 * Real.pi * c.G) * (1 + |gs c (F.th i) (F.p i x)| / c.a0) * (1 + |gs c (F.th i) (F.p i y)| / c.a0) * (|F.th i - F.th i| + |gs c (F.th i) (F.p i y) - gs c (F.th i) (F.p i x)| / c.a0) := by
    simp only [div_eq_mul_inv]; fun_prop
  have b' := b.tendsto x
  simp only [sub_self, abs_zero, zero_div, add_zero, mul_zero] at b'
  exact squeeze_zero (fun y => norm_nonneg _) (fun y => by
    have := Ts_by c (E.th0 i) (E.th0 i) (F.p i x) (F.p i y); simp only [sub_self, abs_zero] at this; exact this) b'
lemma cQ1 {g z : ι → ℝ → ℝ} (i : ι) (cg : Continuous (g i)) (cz : Continuous (z i)) : Continuous (Q1 c F g z i) := by
  have := E.cU i
  have := E.cb i; have := E.cN i; have := E.cN' i; have := E.cB' i; have := E.cQ i; have := E.cr i; have := E.cY i; have := E.cW i
  unfold Q1
  have hb : ∀ x, F.b i x ^ 3 ≠ 0 := fun x => pow_ne_zero _ (b0 F i x).ne'
  have hr : ∀ x, 2 * F.r i x ^ 2 ≠ 0 := fun x => mul_ne_zero two_ne_zero (pow_ne_zero _ (E.r0 i x).ne')
  fun_prop (disch := assumption)
lemma cQ2 (i : ι) (j : Fin k) : Continuous (Q2 F i j) := by
  have := E.cN i; have := E.cr i; have := E.cX i j; have := E.cga i j
  unfold Q2
  have hg : ∀ q, F.ga i j q ≠ 0 := fun q => (one_pos.trans_le (ga1 F i j q)).ne'
  have hr : ∀ q, F.r i (F.X i j q) ≠ 0 := fun q => (E.r0 i _).ne'
  fun_prop (disch := assumption)
end smooth

section two
variable {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {l : Filter ι} {e o : ι → ℝ} {F1 F2 : Fm ι k} (D : Duo A c m h l e o F1 F2) (H : Cl c l e F1 F2) {g1 g2 z1 z2 : ι → ℝ → ℝ} (tq : Tw l e g2 g1) (tz : Tw l e z2 z1) (P : Stp l F1 g1)
include D H
include tq in
theorem dRr : Od l e fun i x => Rr F2 g2 i x - Rr F1 g1 i x := by
  have := tN D H; have := tb D H; have := D.twr; have := D.lb; have := D.lb2
  have t : Tw l e (Rr F2 g2) (Rr F1 g1) := by
    show Tw l e (fun i x => 3 * F2.N i x * (g2 i x / F2.b i x ^ 3) * F2.r i x) fun i x => 3 * F1.N i x * (g1 i x / F1.b i x ^ 3) * F1.r i x
    sz
  exact t.d
include tz in
theorem dRz : Od l e fun i x => Rz F2 z2 i x - Rz F1 z1 i x := by
  have := tN D H; have := tb D H; have := D.lb; have := D.lb2
  have t : Tw l e (Rz F2 z2) (Rz F1 z1) := by
    show Tw l e (fun i x => F2.N i x * (z2 i x / F2.b i x ^ 3)) fun i x => F1.N i x * (z1 i x / F1.b i x ^ 3)
    sz
  exact t.d
lemma tvN : Tw l e (fun i (_ : ℝ) => Rd A fun x => F2.r i x * F2.b i x ^ 3 * F2.N i x) fun i _ => Rd A fun x => F1.r i x * F1.b i x ^ 3 * F1.N i x := by
  have := tN D H; have := tb D H; have := D.twr
  refine tw_rd D.hA.le (f2 := fun i x => F2.r i x * F2.b i x ^ 3 * F2.N i x) (f1 := fun i x => F1.r i x * F1.b i x ^ 3 * F1.N i x) (by sz) (fun i => ?_) fun i => ?_
  · exact ((D.E1.cr i).mul ((D.E1.cb i).pow 3)).mul (D.E1.cN i)
  · exact ((D.E2.cr i).mul ((D.E2.cb i).pow 3)).mul (D.E2.cN i)
theorem dRV {q1 q2 : ι → ℝ} (hq : Tw l e (fun i (_ : ℝ) => q2 i) fun i _ => q1 i) : On l e fun i => RV A F2 q2 i - RV A F1 q1 i := (hq.mul (tvN D H)).d.num
theorem dRk {T1 T2 M1 M2 : ι → ℝ} (hT : Tw l e (fun i (_ : ℝ) => T2 i) fun i _ => T1 i) (hM : Tw l e (fun i (_ : ℝ) => M2 i) fun i _ => M1 i) : On l e fun i => Rk A c F2 T2 M2 i - Rk A c F1 T1 M1 i := by
  have := tN D H; have := tb D H; have := D.twr; have := tTs D H; have := tc1 D H
  have a := tw_rd D.hA.le (e := e) (l := l) (f2 := fun i x => F2.r i x * F2.b i x ^ 3 * F2.N i x * (T2 i * TT c F2 i x)) (f1 := fun i x => F1.r i x * F1.b i x ^ 3 * F1.N i x * (T1 i * TT c F1 i x)) (by sz)
    (fun i => (((D.E1.cr i).mul ((D.E1.cb i).pow 3)).mul (D.E1.cN i)).mul (continuous_const.mul (cTT D.E1 i)))
    (fun i => (((D.E2.cr i).mul ((D.E2.cb i).pow 3)).mul (D.E2.cN i)).mul (continuous_const.mul (cTT D.E2 i)))
  have b := tw_rd D.hA.le (tv D H) D.E1.cv D.E2.cv
  have K : Tw l e (fun i (_ : ℝ) => kap A c F2 T2 i) fun i _ => kap A c F1 T1 i := a.div b (lo_rd D.hA D.lv2 D.E2.cv) (lo_rd D.hA D.lv D.E1.cv)
  have t : Tw l e (fun i (_ : ℝ) => -(F2.c1 i) / 2 - 12 * Real.pi * c.G * kap A c F2 T2 i * M2 i) fun i _ => -(F1.c1 i) / 2 - 12 * Real.pi * c.G * kap A c F1 T1 i * M1 i := by sz
  exact t.d.num
include P
theorem dRX : Od l e fun i (p : Bit m) => RX F2 i p.1.1 p.1.2 - RX F1 i p.1.1 p.1.2 := by
  have := xN D H; have := xr D H P; have := xb D H; have := xga D H; have := tw D
  have := lga (m := m) (l := l) F1; have := lga (m := m) (l := l) F2
  have := D.lb.at fun i (p : Bit m) => F1.X i p.1.1 p.1.2; have := D.lb2.at fun i (p : Bit m) => F2.X i p.1.1 p.1.2
  have := D.lr.at fun i (p : Bit m) => F1.X i p.1.1 p.1.2; have := D.lr2.at fun i (p : Bit m) => F2.X i p.1.1 p.1.2
  have t : Tw l e (fun i (p : Bit m) => RX F2 i p.1.1 p.1.2) fun i p => RX F1 i p.1.1 p.1.2 := by unfold RX; sz
  exact t.d
include tq in
theorem dRw : Od l e fun i (p : Bit m) => Rw c m h F2 g2 i p.1.1 p.1.2 - Rw c m h F1 g1 i p.1.1 p.1.2 := by
  have := xN D H; have := xr D H P; have := xb D H; have := xga D H; have := tw D; have := xN' D H P; have := xB' D H P; have := xQ D tq P; have := xY' D H P
  have := lga (m := m) (l := l) F1; have := lga (m := m) (l := l) F2
  have := D.lb.at fun i (p : Bit m) => F1.X i p.1.1 p.1.2; have := D.lb2.at fun i (p : Bit m) => F2.X i p.1.1 p.1.2
  have := D.lr.at fun i (p : Bit m) => F1.X i p.1.1 p.1.2; have := D.lr2.at fun i (p : Bit m) => F2.X i p.1.1 p.1.2
  -- charge per rest mass is bounded where there is rest mass
  have hm : Bd l fun (_ : ι) (p : Bit m) => h p.1.1 p.1.2 / m p.1.1 p.1.2 := by
    obtain ⟨B, B0, hm⟩ := D.hm
    refine ⟨B, B0, .of_forall fun _ p => ?_⟩
    have mp : 0 < m p.1.1 p.1.2 := lt_of_le_of_ne (D.m0 _ _) (Ne.symm p.2)
    rw [abs_div, abs_of_pos mp, div_le_iff₀ mp]; exact hm _ _
  have hm := Tw.self (e := e) hm
  have t : Tw l e (fun i (p : Bit m) => Rw c m h F2 g2 i p.1.1 p.1.2) fun i p => Rw c m h F1 g1 i p.1.1 p.1.2 := by unfold Rw; sz
  exact t.d
include tq tz in
theorem dRQ (cg1 : ∀ i, Continuous (g1 i)) (cg2 : ∀ i, Continuous (g2 i)) (cz1 : ∀ i, Continuous (z1 i)) (cz2 : ∀ i, Continuous (z2 i)) : On l e fun i => RQ A c m F2 g2 z2 i - RQ A c m F1 g1 z1 i := by
  have a : Tw l e (Q1 c F2 g2 z2) (Q1 c F1 g1 z1) := by
    have := tN D H; have := tb D H; have := D.twr; have := tc1 D H; have := D.tka; have := D.tnu; have := D.twU; have := tN' D H; have := tB' D H; have := tY D H; have := tW D H
    have := D.lb; have := D.lb2; have := D.lr; have := D.lr2
    unfold Q1; sz
  have a' := (tw_rd D.hA.le a (fun i => cQ1 D.E1 i (cg1 i) (cz1 i)) fun i => cQ1 D.E2 i (cg2 i) (cz2 i)).d.num
  have b : Od l e fun i (p : Bit m) => Q2 F2 i p.1.1 p.1.2 - Q2 F1 i p.1.1 p.1.2 := by
    have := xN D H; have := xr D H P; have := xga D H
    have := lga (m := m) (l := l) F1; have := lga (m := m) (l := l) F2
    have := D.lr.at fun i (p : Bit m) => F1.X i p.1.1 p.1.2; have := D.lr2.at fun i (p : Bit m) => F2.X i p.1.1 p.1.2
    have t : Tw l e (fun i (p : Bit m) => Q2 F2 i p.1.1 p.1.2) fun i p => Q2 F1 i p.1.1 p.1.2 := by unfold Q2; sz
    exact t.d
  have b' : On l e fun i => (∑ j, Rd A fun q => m j q * Q2 F2 i j q) - ∑ j, Rd A fun q => m j q * Q2 F1 i j q := by
    obtain ⟨C, C0, b⟩ := b
    refine ⟨(∑ j, Rd A (m j)) * C, mul_nonneg (Finset.sum_nonneg fun j _ => Rd_nonneg D.hA.le (D.m0 j)) C0, b.mono fun i hi => ?_⟩
    have s := Mat_le D.hA.le D.m0 D.mc (R := fun j q => Q2 F2 i j q - Q2 F1 i j q) (X := F1.X i) (φ := fun _ => 1) (M := 1) hi (by positivity) (fun _ => by simp)
    refine (le_of_eq ?_).trans (s.trans_eq (by ring))
    unfold Mat; beta_reduce; rw [← Finset.sum_sub_distrib]; congr 1
    refine Finset.sum_congr rfl fun j _ => ?_
    refine (Rd_sub (f := fun q => m j q * Q2 F2 i j q) (g := fun q => m j q * Q2 F1 i j q) ((D.mc j).mul (cQ2 D.E2 i j)) ((D.mc j).mul (cQ2 D.E1 i j))).symm.trans ?_; exact Rd_congr fun q => by ring
  exact (a'.add (b'.cmul (4 * Real.pi * c.G))).congr fun i => by unfold RQ; ring
end two
end LCC18.Later
