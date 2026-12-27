import LCC19_ShutForm2
import LCC19_p18Later5
import LCC19_ShutDens
/-! WHAT IS BOUNDED NEAR A MOMENT OF Z, in the names of a family of slices: all fields, their slopes, the momenta, the clock's number; and matter is nowhere crowded there. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued)
open LCC15 (pt go_round Rd Rd_congr Rd_mul Rd_add Rd_sub Rd_mono Rd_neg Rd_nonneg Tst Bd Lo Od On Bit Mat Mat_le nearJ carry gs gs_lip gs_zero Km Kh Within Ws Hs LX LN LY Lk)
open LCC15.Rate (aa)
open LCC18 (Sheets wave side Lb Lr LB LP LQ LZ LU Lw Lg Lz)
open LCC18.Rate (bb)
open LCC18.NearF (rr lb qq zz uf pp ww bend1 pull1)
open LCC19.DuoL (eqsJ bJ)
namespace Shut
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z : Set ℝ} {A z : ℝ} {S : Story k}
namespace Flat
variable (H : Flat w K J Z A S)
include H
lemma bd {f : Event → ℝ} (h : Fine J Z A f) (hz : z ∈ J ∩ Z) : Bd (nearJ (J \ Z) z) fun (i : ↥(J \ Z)) x => f (pt i x) := by
  obtain ⟨B, B0, b⟩ := h.bdd H.oJ H.ap H.hA hz.1
  exact ⟨B, B0, ev hz.2 b⟩
lemma lo {f : Event → ℝ} (h : Cont J A f) (p : ∀ e, e 0 ∈ J → 0 < f e) (hz : z ∈ J ∩ Z) : Lo (nearJ (J \ Z) z) fun (i : ↥(J \ Z)) x => f (pt i x) := by
  obtain ⟨c, c0, b⟩ := h.low H.hA hz.1 p
  exact ⟨c, c0, LCC15.DuoL.ev b⟩
/-- the slices at the times J \ Z -/
lemma E : (LCC18.ofJ w (J \ Z) S).Eqs A w.c (Km K) (Kh K) := eqsJ H.U H.hA H.hK H.M H.F'
lemma b_eq (i : ↥(J \ Z)) (x : ℝ) : (LCC18.ofJ w (J \ Z) S).b i x = bb S (pt i x) := bJ H.U H.hA H.hK H.M H.F' i x
/-- flux per area -/
lemma cflux : Cont J A fun e => pp S e / bb S e ^ 2 := H.c_pp.div ((cb H.j).pow 2) fun e he => pow_ne_zero 2 (H.b0 e he)
lemma p_eq (i : ↥(J \ Z)) (x : ℝ) : (LCC18.ofJ w (J \ Z) S).p i x = pp S (pt i x) / bb S (pt i x) ^ 2 := by unfold LCC18.Fm.p; rw [H.b_eq]; rfl
/-- momentum along the height -/
lemma cw' (j : Fin k) : Cont J A fun e => carry S j e 0 / rr S (spot (S.F.v j) e) := (ccarry H.j j 0).div (at_bit H.j j (cr H.j)) fun e he => (r_pos' H.j (e := spot (S.F.v j) e) he).ne'
lemma w_eq (i : ↥(J \ Z)) (j : Fin k) (q : ℝ) : (LCC18.ofJ w (J \ Z) S).w i j q = carry S j (pt i q) 0 / rr S (spot (S.F.v j) (pt i q)) := by
  show Lw S j i q = _
  rw [LCC18.NearF.w_is H.F' i.2 j q]; unfold ww; rw [LCC19.State.mom_carry H.M j i.2]
variable (hz : z ∈ J ∩ Z)
include hz
lemma br : Bd (nearJ (J \ Z) z) (LCC18.ofJ w (J \ Z) S).r := H.bd (cr H.j).fine hz
lemma lr : Lo (nearJ (J \ Z) z) (LCC18.ofJ w (J \ Z) S).r := H.lo (cr H.j) (fun _ he => r_pos' H.j he) hz
lemma bB : Bd (nearJ (J \ Z) z) (LCC18.ofJ w (J \ Z) S).B := H.bd (clb H.j).fine hz
lemma bB' : Bd (nearJ (J \ Z) z) (LCC18.ofJ w (J \ Z) S).B' := (H.bd H.s_dlb.o hz).congr fun i x => (NearF.dB H.M i.2 x).symm
lemma bN : Bd (nearJ (J \ Z) z) (LCC18.ofJ w (J \ Z) S).N := H.bd (cN H.j).fine hz
lemma lN : Lo (nearJ (J \ Z) z) (LCC18.ofJ w (J \ Z) S).N := H.lo (cN H.j) (fun _ he => N0 H.j he) hz
lemma bN' : Bd (nearJ (J \ Z) z) (LCC18.ofJ w (J \ Z) S).N' := (H.bd H.s_N.s hz).congr fun i x => (NearF.dN H.M i.2 x).symm
lemma bqq : Bd (nearJ (J \ Z) z) fun (i : ↥(J \ Z)) x => LQ S i x := H.bd H.s_qq.o hz
lemma bzz : Bd (nearJ (J \ Z) z) fun (i : ↥(J \ Z)) x => LZ S i x := H.bd H.s_zz.o hz
lemma bQ : Bd (nearJ (J \ Z) z) (LCC18.ofJ w (J \ Z) S).Q :=
  ((H.bqq hz).abs.add (H.bzz hz).abs).le fun i x => by
    have := LCC18.eff_le (LQ S i x) 0 (LZ S i x) 0
    simp only [sub_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, zero_div, add_zero, Real.sqrt_zero] at this
    exact this.trans (le_abs_self _)
lemma bU : Bd (nearJ (J \ Z) z) (LCC18.ofJ w (J \ Z) S).U := (H.bd H.s_uf.o hz).congr fun i x => (LCC19.Later.U_is (w := w) H.U H.hA H.hK H.M H.F' i x).symm
lemma bY : Bd (nearJ (J \ Z) z) (LCC18.ofJ w (J \ Z) S).Y := H.bd (cY H.j).fine hz
lemma bb' : Bd (nearJ (J \ Z) z) (LCC18.ofJ w (J \ Z) S).b := (H.bd (cb H.j).fine hz).congr fun i x => (H.b_eq i x).symm
lemma lb' : Lo (nearJ (J \ Z) z) (LCC18.ofJ w (J \ Z) S).b := by
  obtain ⟨c, c0, h⟩ := H.lo (cb H.j) (fun _ he => b_pos H.j he) hz
  exact ⟨c, c0, h.mono fun i hi x => by rw [H.b_eq]; exact hi x⟩
lemma bp : Bd (nearJ (J \ Z) z) (LCC18.ofJ w (J \ Z) S).p := (H.bd H.cflux.fine hz).congr fun i x => (H.p_eq i x).symm
/-- a pull is at most in proportion to the flux -/
lemma bg : Bd (nearJ (J \ Z) z) ((LCC18.ofJ w (J \ Z) S).g w.c) := by
  have G0 := w.c.hG; have pi := Real.pi_pos; have he := w.c.he
  refine ((Bd.const (4 * Real.pi * w.c.G / w.c.eps)).mul (H.bp hz)).le fun i x => ?_
  have a := gs_lip w.c (H.E.th0 i) (H.E.th0 i) 0 ((LCC18.ofJ w (J \ Z) S).p i x)
  rw [gs_zero, sub_self, abs_zero, mul_zero, zero_add, sub_zero, sub_zero] at a
  rw [abs_mul, abs_of_nonneg (by positivity : 0 ≤ 4 * Real.pi * w.c.G / w.c.eps)]
  exact a.trans_eq (by ring)
lemma bw : Bd (nearJ (J \ Z) z) fun (i : ↥(J \ Z)) (p : Fin k × ℝ) => (LCC18.ofJ w (J \ Z) S).w i p.1 p.2 := by
  choose B B0 h using fun j => H.bd (H.cw' j).fine hz
  refine ⟨∑ j, B j, Finset.sum_nonneg fun j _ => B0 j, (eventually_all.2 h).mono fun i hi p => ?_⟩
  show |(LCC18.ofJ w (J \ Z) S).w i p.1 p.2| ≤ _
  rw [H.w_eq]; exact (hi p.1 p.2).trans (Finset.single_le_sum (fun j _ => B0 j) (Finset.mem_univ p.1))
lemma bk : Bd (nearJ (J \ Z) z) fun (i : ↥(J \ Z)) (_ : ℝ) => LCC15.Lk S i := by
  obtain ⟨C, C0, h⟩ := H.bd H.s_grow.o hz
  exact ⟨C, C0, h.mono fun i hi _ => hi 0⟩
lemma bka : Bd (nearJ (J \ Z) z) fun (i : ↥(J \ Z)) (_ : ℝ) => (LCC18.ofJ w (J \ Z) S).ka i := by
  have := H.bk hz
  show Bd _ fun (i : ↥(J \ Z)) (_ : ℝ) => LCC15.Lk S i ^ 2 / 3 - w.Lam
  exact ((this.pow 2).div (Lo.const three_pos)).sub (.const _)
lemma bnu : Bd (nearJ (J \ Z) z) fun (i : ↥(J \ Z)) (_ : ℝ) => (LCC18.ofJ w (J \ Z) S).nu i := by
  obtain ⟨C, C0, h⟩ := H.bd (cnu H.j).fine hz
  exact ⟨C, C0, h.mono fun i hi _ => hi 0⟩
/-- energies per rest mass, upside down too -/
lemma bga : Bd (nearJ (J \ Z) z) fun (i : ↥(J \ Z)) (p : Fin k × ℝ) => 2 * (LCC18.ofJ w (J \ Z) S).ga i p.1 p.2 - 1 / (LCC18.ofJ w (J \ Z) S).ga i p.1 p.2 := by
  have a : Bd (nearJ (J \ Z) z) fun (i : ↥(J \ Z)) (p : Fin k × ℝ) => (LCC18.ofJ w (J \ Z) S).w i p.1 p.2 ^ 2 / (LCC18.ofJ w (J \ Z) S).b i ((LCC18.ofJ w (J \ Z) S).X i p.1 p.2) ^ 2 :=
    ((H.bw hz).pow 2).div (((H.lb' hz).at fun i (p : Fin k × ℝ) => (LCC18.ofJ w (J \ Z) S).X i p.1 p.2).pow 2)
  refine ((Bd.const 4).add (a.mul (.const 2))).le fun i p => ?_
  have y0 : 0 ≤ (LCC18.ofJ w (J \ Z) S).w i p.1 p.2 ^ 2 / (LCC18.ofJ w (J \ Z) S).b i ((LCC18.ofJ w (J \ Z) S).X i p.1 p.2) ^ 2 := by positivity
  set y := (LCC18.ofJ w (J \ Z) S).w i p.1 p.2 ^ 2 / (LCC18.ofJ w (J \ Z) S).b i ((LCC18.ofJ w (J \ Z) S).X i p.1 p.2) ^ 2
  have g : (LCC18.ofJ w (J \ Z) S).ga i p.1 p.2 = √(1 + y) := rfl
  have g1 : 1 ≤ √(1 + y) := Real.one_le_sqrt.2 (by linarith)
  have g2 : √(1 + y) ≤ 1 + y := by rw [Real.sqrt_le_left (by linarith)]; nlinarith
  have g3 : 1 / √(1 + y) ≤ 1 := by rw [div_le_one (by linarith)]; exact g1
  have g4 : 0 ≤ 1 / √(1 + y) := by positivity
  rw [g, abs_of_nonneg (by linarith), abs_of_nonneg (by linarith)]; linarith
/-- the weight of the push -/
lemma bH : Bd (nearJ (J \ Z) z) ((LCC18.ofJ w (J \ Z) S).H w.c) := by
  refine ((H.bg hz).mul (H.bp hz)).le fun i x => ?_
  have u := LCC15.Hs_nonneg w.c (H.E.th0 i) ((LCC18.ofJ w (J \ Z) S).p i x)
  have v := LCC15.NearF.Ws_nonneg w.c (H.E.th0 i) ((LCC18.ofJ w (J \ Z) S).p i x)
  have e : (LCC18.ofJ w (J \ Z) S).H w.c i x = (LCC18.ofJ w (J \ Z) S).g w.c i x * (LCC18.ofJ w (J \ Z) S).p i x - (LCC18.ofJ w (J \ Z) S).W w.c i x := rfl
  have u' : 0 ≤ (LCC18.ofJ w (J \ Z) S).H w.c i x := u
  have v' : 0 ≤ (LCC18.ofJ w (J \ Z) S).W w.c i x := v
  rw [abs_of_nonneg u', e]; exact (by linarith : _ ≤ (LCC18.ofJ w (J \ Z) S).g w.c i x * (LCC18.ofJ w (J \ Z) S).p i x).trans (le_abs_self _)
lemma bv : Bd (nearJ (J \ Z) z) (LCC18.ofJ w (J \ Z) S).v := by
  have := H.br hz; have := H.bb' hz
  show Bd _ fun i x => (LCC18.ofJ w (J \ Z) S).r i x * (LCC18.ofJ w (J \ Z) S).b i x ^ 3
  sz
lemma lv : Lo (nearJ (J \ Z) z) (LCC18.ofJ w (J \ Z) S).v := (H.lr hz).mul ((H.lb' hz).pow 3)
/-- the clock's number is bounded: its equation, tried against one -/
theorem bc : Bd (nearJ (J \ Z) z) fun (i : ↥(J \ Z)) (_ : ℝ) => (LCC18.ofJ w (J \ Z) S).c1 i := by
  have G0 := w.c.hG; have pi := Real.pi_pos
  have b1 := H.bN hz; have b2 := H.bka hz; have b3 := H.bQ hz; have b4 := H.bnu hz; have b5 := H.bY hz; have b6 := H.bH hz; have b7 := H.bv hz; have b8 := H.lb' hz
  have B1 : Bd (nearJ (J \ Z) z) fun i x => (LCC18.ofJ w (J \ Z) S).v i x * (2 * (LCC18.ofJ w (J \ Z) S).N i x * ((LCC18.ofJ w (J \ Z) S).ka i + 6 * (LCC18.ofJ w (J \ Z) S).Q i x ^ 2 / (LCC18.ofJ w (J \ Z) S).b i x ^ 6)
      + 24 * Real.pi * w.c.G * (LCC18.ofJ w (J \ Z) S).nu i * (LCC18.ofJ w (J \ Z) S).Y i x + 16 * Real.pi * w.c.G * (LCC18.ofJ w (J \ Z) S).N i x * (LCC18.ofJ w (J \ Z) S).H w.c i x) := by
    have b9 := b8.pow 6
    sz
  have B2 : Bd (nearJ (J \ Z) z) fun (i : ↥(J \ Z)) (p : Fin k × ℝ) => (2 * (LCC18.ofJ w (J \ Z) S).ga i p.1 p.2 - 1 / (LCC18.ofJ w (J \ Z) S).ga i p.1 p.2) * (LCC18.ofJ w (J \ Z) S).N i ((LCC18.ofJ w (J \ Z) S).X i p.1 p.2) :=
    (H.bga hz).mul (b1.at fun i (p : Fin k × ℝ) => (LCC18.ofJ w (J \ Z) S).X i p.1 p.2)
  obtain ⟨C1, p1, h1⟩ := B1; obtain ⟨C2, p2, h2⟩ := B2; obtain ⟨v1, v0, h3⟩ := H.lv hz
  have hA := H.hA
  refine ⟨(A * C1 + 8 * Real.pi * w.c.G * ((∑ j, Rd A (Km K j)) * (C2 * 1))) / (A * v1), by
    have : 0 ≤ ∑ j, Rd A (Km K j) := Finset.sum_nonneg fun j _ => Rd_nonneg hA.le (LCC15.stuff_flat H.hK j).2.2.1
    positivity, ?_⟩
  filter_upwards [h1, h2, h3] with i h1 h2 h3 _
  have E := H.E (w := w)
  have q := E.clock i (fun _ => 1) (fun _ => 0) (.const 1)
  have cv := E.cv i; have cN := E.cN i; have cQ := E.cQ i; have cY := E.cY i; have cH := E.cH i; have cb := E.cb i
  have b0 := fun x => (LCC18.Fm.b0 (LCC18.ofJ w (J \ Z) S) i x).ne'
  have cq : Continuous fun x => (LCC18.ofJ w (J \ Z) S).Q i x ^ 2 / (LCC18.ofJ w (J \ Z) S).b i x ^ 6 := (cQ.pow 2).div (cb.pow 6) fun x => pow_ne_zero 6 (b0 x)
  -- the clock's number apart
  have s : Rd A (fun x => (LCC18.ofJ w (J \ Z) S).v i x * 1 * (2 * (LCC18.ofJ w (J \ Z) S).N i x * ((LCC18.ofJ w (J \ Z) S).ka i + 6 * (LCC18.ofJ w (J \ Z) S).Q i x ^ 2 / (LCC18.ofJ w (J \ Z) S).b i x ^ 6) - (LCC18.ofJ w (J \ Z) S).c1 i
        + 24 * Real.pi * w.c.G * (LCC18.ofJ w (J \ Z) S).nu i * (LCC18.ofJ w (J \ Z) S).Y i x + 16 * Real.pi * w.c.G * (LCC18.ofJ w (J \ Z) S).N i x * (LCC18.ofJ w (J \ Z) S).H w.c i x))
      = Rd A (fun x => (LCC18.ofJ w (J \ Z) S).v i x * (2 * (LCC18.ofJ w (J \ Z) S).N i x * ((LCC18.ofJ w (J \ Z) S).ka i + 6 * ((LCC18.ofJ w (J \ Z) S).Q i x ^ 2 / (LCC18.ofJ w (J \ Z) S).b i x ^ 6))
        + 24 * Real.pi * w.c.G * (LCC18.ofJ w (J \ Z) S).nu i * (LCC18.ofJ w (J \ Z) S).Y i x + 16 * Real.pi * w.c.G * (LCC18.ofJ w (J \ Z) S).N i x * (LCC18.ofJ w (J \ Z) S).H w.c i x)) - (LCC18.ofJ w (J \ Z) S).c1 i * Rd A ((LCC18.ofJ w (J \ Z) S).v i) := by
    rw [← Rd_mul, ← Rd_sub (by fun_prop) (by fun_prop)]; exact Rd_congr fun x => by ring
  have z0 : Rd A (fun x => (LCC18.ofJ w (J \ Z) S).b i x / (LCC18.ofJ w (J \ Z) S).r i x * (LCC18.ofJ w (J \ Z) S).N' i x * 0) = 0 := by simp [Rd]
  rw [z0, mul_zero, s] at q
  have m : |∑ j, Rd A fun q => Km K j q * (2 * (LCC18.ofJ w (J \ Z) S).ga i j q - 1 / (LCC18.ofJ w (J \ Z) S).ga i j q) * (LCC18.ofJ w (J \ Z) S).N i ((LCC18.ofJ w (J \ Z) S).X i j q) * 1| ≤ (∑ j, Rd A (Km K j)) * (C2 * 1) := by
    have := Mat_le (A := A) (m := Km K) (R := fun j q => (2 * (LCC18.ofJ w (J \ Z) S).ga i j q - 1 / (LCC18.ofJ w (J \ Z) S).ga i j q) * (LCC18.ofJ w (J \ Z) S).N i ((LCC18.ofJ w (J \ Z) S).X i j q)) (X := fun j q => (LCC18.ofJ w (J \ Z) S).X i j q) (φ := fun _ => 1) (C := C2) (M := 1)
      hA.le (fun j => (LCC15.stuff_flat H.hK j).2.2.1) (fun j => (LCC15.stuff_flat H.hK j).1) (fun p => h2 (p.1.1, p.1.2)) p2 fun _ => by simp
    refine le_of_eq_of_le (congrArg _ ?_) this
    unfold Mat; exact Finset.sum_congr rfl fun j _ => Rd_congr fun q => by ring
  have abs_le' : ∀ {f : ℝ → ℝ} {C : ℝ}, Continuous f → (∀ x, |f x| ≤ C) → |Rd A f| ≤ A * C := fun {f C} c h => (LCC15.Rd_abs hA.le f).trans (by
    have := Rd_mono hA.le c.abs (continuous_const (y := C)) h; rwa [LCC15.Rd_const] at this)
  have n := abs_le' (f := fun x => (LCC18.ofJ w (J \ Z) S).v i x * (2 * (LCC18.ofJ w (J \ Z) S).N i x * ((LCC18.ofJ w (J \ Z) S).ka i + 6 * ((LCC18.ofJ w (J \ Z) S).Q i x ^ 2 / (LCC18.ofJ w (J \ Z) S).b i x ^ 6))
        + 24 * Real.pi * w.c.G * (LCC18.ofJ w (J \ Z) S).nu i * (LCC18.ofJ w (J \ Z) S).Y i x + 16 * Real.pi * w.c.G * (LCC18.ofJ w (J \ Z) S).N i x * (LCC18.ofJ w (J \ Z) S).H w.c i x)) (C := C1) (by fun_prop) (fun x => by have := h1 x; rwa [mul_div_assoc] at this)
  have V : A * v1 ≤ Rd A ((LCC18.ofJ w (J \ Z) S).v i) := by
    have := Rd_mono hA.le (continuous_const (y := v1)) cv h3
    rwa [LCC15.Rd_const] at this
  have V0 : 0 < A * v1 := by positivity
  rw [le_div_iff₀ V0]
  have k1 : |(LCC18.ofJ w (J \ Z) S).c1 i| * (A * v1) ≤ |(LCC18.ofJ w (J \ Z) S).c1 i| * Rd A ((LCC18.ofJ w (J \ Z) S).v i) := mul_le_mul_of_nonneg_left V (abs_nonneg _)
  refine k1.trans ?_
  rw [← abs_of_pos (V0.trans_le V), ← abs_mul]
  have c8 : 0 ≤ 8 * Real.pi * w.c.G := by positivity
  have k2 : |8 * Real.pi * w.c.G * ∑ j, Rd A fun q => Km K j q * (2 * (LCC18.ofJ w (J \ Z) S).ga i j q - 1 / (LCC18.ofJ w (J \ Z) S).ga i j q) * (LCC18.ofJ w (J \ Z) S).N i ((LCC18.ofJ w (J \ Z) S).X i j q) * 1| ≤ 8 * Real.pi * w.c.G * ((∑ j, Rd A (Km K j)) * (C2 * 1)) := by
    rw [abs_mul, abs_of_nonneg c8]; exact mul_le_mul_of_nonneg_left m c8
  have k3 := abs_le.1 k2; have k4 := abs_le.1 n
  rw [abs_le]; constructor <;> linarith [k3.1, k3.2, k4.1, k4.2]
/-- matter is nowhere crowded near z -/
theorem dens : ∃ R, 0 ≤ R ∧ ∀ᶠ i in nearJ (J \ Z) z, ∀ φ φ', Tst A φ φ' → (∀ x, 0 ≤ φ x) → ∑ j, Rd A (fun q => Km K j q * φ ((LCC18.ofJ w (J \ Z) S).X i j q)) ≤ R * Rd A φ := by
  obtain ⟨B1, p1, h1⟩ := H.bd H.s_bend1.s hz
  obtain ⟨B2, p2, h2⟩ := H.bd (H.s_bend1.o.mul H.s_dlb.o) hz
  obtain ⟨B3, p3, h3⟩ := H.bd (H.f_pull1 (w := w)) hz
  have G := w.c.hG; have pi := Real.pi_pos
  refine ⟨(4 * B1 + 2 * B2 + 2 * B3) / (16 * Real.pi * w.c.G), by positivity, ?_⟩
  filter_upwards [h1, h2, h3] with i h1 h2 h3 φ φ' h pos
  exact dens_at H.U H.hA H.hK H.M H.F' i.2 h1 h2 h3 h pos
end Flat
end Shut
end LCC19
