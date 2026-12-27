import LCC15_Duo
import LCC15_PushOne
/-! First sizes: unequal growth by the moving data; the push: its flux cannot differ by a number that is the same at every height, unless nothing is pulled. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13

section lip
variable {ι : Type*} {l : Filter ι} {f g f' : ι → ℝ → ℝ} {A : ℝ}
/-- nowhere steeper than one number -/
def Lp (l : Filter ι) (f : ι → ℝ → ℝ) : Prop := ∃ L, 0 ≤ L ∧ ∀ᶠ i in l, ∀ x y, |f i x - f i y| ≤ L * |x - y|
lemma Lp.mul (bf : Bd l f) (bg : Bd l g) (h : Lp l f) (h' : Lp l g) : Lp l fun i x => f i x * g i x := by
  obtain ⟨C, C0, bf⟩ := bf; obtain ⟨C', C0', bg⟩ := bg; obtain ⟨L, L0, h⟩ := h; obtain ⟨L', L0', h'⟩ := h'
  refine ⟨C * L' + C' * L, by positivity, ?_⟩
  filter_upwards [bf, bg, h, h'] with i a b u v x y
  have e : f i x * g i x - f i y * g i y = f i x * (g i x - g i y) + (f i x - f i y) * g i y := by ring
  rw [e]
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_mul]
  have := mul_le_mul (a x) (v x y) (abs_nonneg _) C0
  have := mul_le_mul (u x y) (b y) (abs_nonneg _) (by positivity)
  linarith
lemma Lp.slope (T : ∀ i x, HasDerivAt (f i) (f' i x) x) (b : Bd l f') : Lp l f := by
  obtain ⟨C, C0, b⟩ := b
  refine ⟨C, C0, b.mono fun i hi x y => ?_⟩
  have := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (f := f i) (f' := f' i) (C := C) (s := univ) (x := y) (y := x) (fun z _ => (T i z).hasDerivWithinAt) (fun z _ => hi z) convex_univ (mem_univ _) (mem_univ _)
  simpa only [Real.norm_eq_abs] using this
end lip

namespace Fm
variable {ι : Type*} {k : ℕ}
section scales
variable (A : ℝ) (c : Par) (e : ι → ℝ) (F1 F2 : Fm ι k)
/-- moving data and shape; with the clock; with the pull; all -/
noncomputable def s (i : ι) : ℝ := e i + z A F1 F2 i
noncomputable def t (i : ι) : ℝ := s A e F1 F2 i + y A F1 F2 i
noncomputable def σ (i : ι) : ℝ := s A e F1 F2 i + j A c F1 F2 i
noncomputable def ω (i : ι) : ℝ := σ A c e F1 F2 i + y A F1 F2 i
end scales

section one
variable {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {l : Filter ι} {F : Fm ι k} (E : F.Eqs A c m h)
include E
lemma Eqs.bp (bg : Bd l (F.g c)) (bth : Bd l fun i (_ : ℝ) => F.th i) : Bd l F.p := by
  obtain ⟨C, C0, bg⟩ := bg; obtain ⟨C', C0', bth⟩ := bth
  have G := c.hG; have ee := c.he; have pi := Real.pi_pos; have a0 := c.ha
  refine ⟨(c.a0 * C' + (1 + c.eps) * C) / (4 * Real.pi * c.G), by positivity, ?_⟩
  filter_upwards [bg, bth] with i a b x
  rw [le_div_iff₀ (by positivity), mul_comm]
  have k := p_by c (E.th0 i) (F.p i x)
  have := mul_le_mul_of_nonneg_left (a x) (show 0 ≤ 1 + c.eps by linarith)
  have := mul_le_mul_of_nonneg_left ((le_abs_self _).trans (b x)) a0.le
  unfold g at *; linarith
omit E in
lemma bP (bb : Bd l F.b) (bp : Bd l F.p) : Bd l F.P := (bp.mul (bb.pow 2)).congr fun i x => div_mul_cancel₀ _ (pow_pos (F.b0 i x) 2).ne'
/-- the flux is nowhere steep where matter is nowhere crowded -/
lemma Eqs.lpP (hA : 0 < A) (m0 : ∀ j q, 0 ≤ m j q) (mc : ∀ j, Continuous (m j)) (hc : ∀ j, Continuous (h j)) (hm : ∃ B, 0 ≤ B ∧ ∀ j q, |h j q| ≤ B * m j q) (bv : Bd l F.v) (bnu : Bd l fun i (_ : ℝ) => F.nu i)
    (d : ∃ R, 0 ≤ R ∧ ∀ᶠ i in l, ∀ φ φ', Tst A φ φ' → (∀ x, 0 ≤ φ x) → ∑ j, Rd A (fun q => m j q * φ (F.X i j q)) ≤ R * Rd A φ) : Lp l F.P := by
  obtain ⟨B, B0, hm⟩ := hm; obtain ⟨R, R0, d⟩ := d; obtain ⟨C, C0, bv⟩ := bnu.mul bv
  refine ⟨C + B * R, by positivity, ?_⟩
  filter_upwards [bv, d] with i a d
  refine lip_weak hA (E.cP i) (E.pP i) fun φ φ' T => ?_
  have cφ := T.cont; have c' := T.c; have c1 := E.cP i; have c2 := E.cv i
  have eq := E.charge i φ φ' T
  rw [Rd_add (by fun_prop) (by fun_prop)] at eq
  have e2 : Rd A (fun x => F.P i x * φ' x) = (∑ j, Rd A fun q => h j q * φ (F.X i j q)) - Rd A fun x => F.nu i * F.v i x * φ x := by linarith
  have b1 : |∑ j, Rd A fun q => h j q * φ (F.X i j q)| ≤ B * (R * Rd A fun x => |φ x|) := by
    refine le_trans ?_ (mul_le_mul_of_nonneg_left (dens_abs hA.le m0 mc (E.cX i) R0 d T) B0)
    rw [Finset.mul_sum]
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j _ => ?_)
    have := mc j; have := hc j; have := E.cX i j
    rw [← Rd_mul]
    refine Rd_le hA.le (by fun_prop) (by fun_prop) fun q => ?_
    rw [abs_mul]; have := mul_le_mul_of_nonneg_right (hm j q) (abs_nonneg (φ (F.X i j q))); linarith
  have b2 : |Rd A fun x => F.nu i * F.v i x * φ x| ≤ C * Rd A fun x => |φ x| := by
    rw [← Rd_mul]
    refine Rd_le hA.le (by fun_prop) (by fun_prop) fun x => ?_
    rw [abs_mul]; exact mul_le_mul_of_nonneg_right (a x) (abs_nonneg _)
  rw [e2]
  refine (abs_sub _ _).trans ((add_le_add b1 b2).trans_eq (by ring))
/-- nor is the pull -/
lemma Eqs.lpg (bB : Bd l F.B) (bB' : Bd l F.B') (bP : Bd l F.P) (lP : Lp l F.P) : Lp l (F.g c) := by
  have T : ∀ i x, HasDerivAt (fun x => Real.exp (-2 * F.B i x)) (Real.exp (-2 * F.B i x) * (-2 * F.B' i x)) x := fun i x => (((E.tB i).d x).const_mul (-2)).exp
  have b2 : Bd l fun i x => Real.exp (-2 * F.B i x) := by sz
  have lp : Lp l fun i x => F.P i x * Real.exp (-2 * F.B i x) := lP.mul bP b2 (.slope T (by sz))
  obtain ⟨L, L0, lp⟩ := lp
  have G := c.hG; have ee := c.he; have pi := Real.pi_pos
  refine ⟨4 * Real.pi * c.G / c.eps * L, by positivity, lp.mono fun i hi x y => ?_⟩
  have e : ∀ x, F.p i x = F.P i x * Real.exp (-2 * F.B i x) := fun x => by
    unfold p b; rw [div_eq_mul_inv, ← Real.exp_nat_mul, ← Real.exp_neg]; congr 2; push_cast; ring
  have k := gs_lip c (E.th0 i) (E.th0 i) (F.p i y) (F.p i x)
  rw [sub_self, abs_zero, mul_zero, zero_add, e x, e y] at k
  unfold g; rw [e x, e y]
  refine k.trans ?_
  rw [div_le_iff₀ ee]
  have := mul_le_mul_of_nonneg_left (hi x y) (show 0 ≤ 4 * Real.pi * c.G by positivity)
  refine this.trans_eq ?_
  field_simp
end one

namespace Duo
variable {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {l : Filter ι} {e o : ι → ℝ} {F1 F2 : Fm ι k} (D : Duo A c m h l e o F1 F2)
include D
/-! ### scales -/
lemma s0 (i : ι) : 0 ≤ s A e F1 F2 i := add_nonneg (D.e0 i) (z0 A F1 F2 i)
lemma t0 (i : ι) : 0 ≤ t A e F1 F2 i := add_nonneg (D.s0 i) (y0 A F1 F2 i)
lemma σ0 (i : ι) : 0 ≤ σ A c e F1 F2 i := add_nonneg (D.s0 i) (j0 A c F1 F2 i)
lemma ω0 (i : ι) : 0 ≤ ω A c e F1 F2 i := add_nonneg (D.σ0 i) (y0 A F1 F2 i)
lemma se : On l (s A e F1 F2) e := .left D.e0 (z0 A F1 F2)
lemma sz' : On l (s A e F1 F2) (z A F1 F2) := .right D.e0 (z0 A F1 F2)
lemma ts : On l (t A e F1 F2) (s A e F1 F2) := .left D.s0 (y0 A F1 F2)
lemma ty : On l (t A e F1 F2) (y A F1 F2) := .right D.s0 (y0 A F1 F2)
lemma σs : On l (σ A c e F1 F2) (s A e F1 F2) := .left D.s0 (j0 A c F1 F2)
lemma σj : On l (σ A c e F1 F2) (j A c F1 F2) := .right D.s0 (j0 A c F1 F2)
lemma ωσ : On l (ω A c e F1 F2) (σ A c e F1 F2) := .left D.σ0 (y0 A F1 F2)
lemma ωy : On l (ω A c e F1 F2) (y A F1 F2) := .right D.σ0 (y0 A F1 F2)
lemma ωs : On l (ω A c e F1 F2) (s A e F1 F2) := D.σs.trans D.ωσ
lemma ωt : On l (ω A c e F1 F2) (t A e F1 F2) := D.ωs.add D.ωy
lemma ωe : On l (ω A c e F1 F2) e := D.se.trans D.ωs
lemma so : On l o (s A e F1 F2) := D.eo.add D.zo
lemma ωo : On l o (ω A c e F1 F2) := (D.so.add D.jo).add D.yo
lemma s1 : On l (fun _ => 1) (s A e F1 F2) := .one D.ol D.so

/-! ### near each other -/
lemma twv : Tw l (s A e F1 F2) F2.v F1.v := by
  have a := D.twr.trans D.se; have b := D.twb.trans D.sz'
  show Tw l _ (fun i x => F2.r i x * F2.b i x ^ 3) fun i x => F1.r i x * F1.b i x ^ 3
  sz
lemma lv : Lo l F1.v := D.lr.mul (D.lb.pow 3)
lemma lv2 : Lo l F2.v := D.lr2.mul (D.lb2.pow 3)
/-- unequal growth is told by the moving data -/
lemma twQ : Tw l e F2.Q F1.Q := by
  refine .of D.bQ ?_ D.e1
  have w1 : Wk A l e fun i φ _ => Mat A m (fun j q => F2.w i j q - F1.w i j q) (F2.X i) φ := .mat D.hA.le D.m0 D.mc D.w
  have w2 := Wk.move D.hA.le D.m0 D.mc (R := F1.w) D.E1.cw D.E1.cX D.E2.cX D.bw D.X D.d1
  have w3 : Wk A l e fun i φ φ' => 4 * Real.pi * c.G * (Mat A m (fun j q => F2.w i j q - F1.w i j q) (F2.X i) φ + (Mat A m (F1.w i) (F2.X i) φ - Mat A m (F1.w i) (F1.X i) φ)) := by
    obtain ⟨C, C0, h⟩ := w1.add w2
    refine ⟨|4 * Real.pi * c.G| * C, by positivity, h.mono fun i hi φ φ' M T S => ?_⟩
    rw [abs_mul]; exact (mul_le_mul_of_nonneg_left (hi φ φ' M T S) (abs_nonneg _)).trans_eq (by ring)
  have w4 : Wk A l e fun i _ φ' => Rd A fun x => (F2.Q i x - F1.Q i x) * φ' x := w3.congr fun i φ φ' T => by
    have c1 := D.E1.cQ i; have c2 := D.E2.cQ i; have c' := T.c; have cφ := T.cont
    rw [show (fun x => (F2.Q i x - F1.Q i x) * φ' x) = fun x => F2.Q i x * φ' x - F1.Q i x * φ' x from funext fun x => by ring, Rd_sub (by fun_prop) (by fun_prop), D.E2.drift i φ φ' T, D.E1.drift i φ φ' T, ← mul_sub]
    congr 1
    unfold Mat
    have : ∀ j, Rd A (fun q => m j q * (F2.w i j q - F1.w i j q) * φ (F2.X i j q)) = Rd A (fun q => m j q * F2.w i j q * φ (F2.X i j q)) - Rd A fun q => m j q * F1.w i j q * φ (F2.X i j q) := fun j => by
      have := D.mc j; have := D.E1.cw i j; have := D.E2.cw i j; have := D.E2.cX i j
      rw [← Rd_sub (by fun_prop) (by fun_prop)]; exact Rd_congr fun q => by ring
    simp only [this, Finset.sum_sub_distrib]; ring
  have os := w4.osc D.hA (ρ := fun i x => F2.Q i x - F1.Q i x) (fun i => (D.E2.cQ i).sub (D.E1.cQ i)) (fun i x => by simp only [D.E2.pQ i x, D.E1.pQ i x])
  refine Od.of_osc D.hA (a := fun _ _ => 1) (fun i => (D.E2.cQ i).sub (D.E1.cQ i)) (fun _ => continuous_const) os (.const one_pos) (D.Q.congr fun i => ?_)
  show _ = Rd A fun x => (1 : ℝ) * (F2.Q i x - F1.Q i x)
  simp only [one_mul]; rw [Rd_sub (D.E2.cQ i) (D.E1.cQ i)]
end Duo
end Fm
end LCC15
