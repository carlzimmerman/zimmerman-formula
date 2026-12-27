import LCC15_Fam
/-! What is asked of two families of flat slices, and what follows at once: which differences are small everywhere. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13

section general
variable {ι α : Type*} {l : Filter ι} {e o z : ι → ℝ} {A : ℝ} {f1 f2 : ι → α → ℝ}
lemma Tw.of (h : Bd l f1) (d : Od l e fun i x => f2 i x - f1 i x) (k : On l (fun _ => 1) e) : Tw l e f2 f1 := ⟨((d.bd k).add h).congr fun i x => by ring, h, d⟩
lemma Lo.near (h : Lo l f1) (d : Od l o fun i x => f2 i x - f1 i x) (ho : Tendsto o l (𝓝 0)) : Lo l f2 := by
  obtain ⟨c, c0, h⟩ := h; obtain ⟨C, C0, d⟩ := d
  have t : Tendsto (fun i => C * |o i|) l (𝓝 0) := by simpa using (ho.abs).const_mul C
  refine ⟨c / 2, by positivity, ?_⟩
  filter_upwards [h, d, t.eventually (gt_mem_nhds (show 0 < c / 2 by positivity))] with i a b s x
  have := abs_le.1 (b x); linarith [a x, this.1]
lemma On.one (ho : Tendsto o l (𝓝 0)) (h : On l o e) : On l (fun _ => 1) e := h.trans ⟨1, zero_le_one, by
  have t : Tendsto (fun i => |o i|) l (𝓝 0) := by simpa using ho.abs
  filter_upwards [t.eventually (gt_mem_nhds one_pos)] with i a
  rw [abs_one, mul_one]; exact a.le⟩
lemma Bd.lin {f : ι → ℝ → ℝ} (h : Bd l f) (hA : 0 ≤ A) : On l (fun _ => 1) fun i => Rd A (f i) := (h.od1.o1 hA).on hA
/-- small differences and one small weighted mean: small everywhere -/
lemma Od.of_osc (hA : 0 < A) {ρ a : ι → ℝ → ℝ} (cρ : ∀ i, Continuous (ρ i)) (ca : ∀ i, Continuous (a i)) (h : Od l e fun i (p : ℝ × ℝ) => ρ i p.1 - ρ i p.2) (ha : Lo l a) (m : On l e fun i => Rd A fun x => a i x * ρ i x) : Od l e ρ := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨a0, a00, ha⟩ := ha; obtain ⟨C', C0', m⟩ := m
  refine ⟨C + C' / (A * a0), by positivity, ?_⟩
  filter_upwards [h, ha, m] with i h ha m x
  have c1 := cρ i; have c2 := ca i
  have I : A * a0 ≤ Rd A (a i) := by rw [← Rd_const]; exact Rd_mono hA.le continuous_const (ca i) ha
  have I0 : 0 < Rd A (a i) := lt_of_lt_of_le (by positivity) I
  have eq : Rd A (a i) * ρ i x = Rd A (fun y => a i y * (ρ i x - ρ i y)) + Rd A fun y => a i y * ρ i y := by
    rw [← Rd_add (by fun_prop) (by fun_prop), mul_comm, ← Rd_mul]; exact Rd_congr fun y => by ring
  have b1 : |Rd A fun y => a i y * (ρ i x - ρ i y)| ≤ Rd A (a i) * (C * |e i|) := by
    refine (Rd_le hA.le (by fun_prop) (g := fun y => C * |e i| * a i y) (by fun_prop) fun y => ?_).trans_eq (by rw [Rd_mul]; ring)
    rw [abs_mul, abs_of_nonneg (a00.le.trans (ha y)), mul_comm]; exact mul_le_mul_of_nonneg_right (h (x, y)) (a00.le.trans (ha y))
  have b2 : Rd A (a i) * |ρ i x| ≤ Rd A (a i) * (C * |e i|) + C' * |e i| := by
    rw [← abs_of_pos I0, ← abs_mul, abs_of_pos I0, eq]; exact (abs_add_le _ _).trans (add_le_add b1 m)
  have b3 : C' * |e i| ≤ Rd A (a i) * (C' / (A * a0) * |e i|) := by
    have : C' * |e i| = A * a0 * (C' / (A * a0) * |e i|) := by field_simp
    rw [this]; exact mul_le_mul_of_nonneg_right I (by positivity)
  have : Rd A (a i) * |ρ i x| ≤ Rd A (a i) * ((C + C' / (A * a0)) * |e i|) := by linarith
  exact le_of_mul_le_mul_left this I0
lemma hn_on (hA : 0 ≤ A) {φ φ' : ι → ℝ → ℝ} (T : ∀ i, Tst A (φ i) (φ' i)) (h : Od l o φ) (h' : Od l o φ') : On l o fun i => hn A (φ i) (φ' i) := by
  obtain ⟨C, C0, h⟩ := h.o2 hA; obtain ⟨C', C0', h'⟩ := h'.o2 hA
  refine ⟨C + C', by positivity, ?_⟩
  filter_upwards [h, h'] with i a b
  have c1 := (T i).cont; have c2 := (T i).c
  rw [abs_of_nonneg hn_nonneg]
  refine Real.sqrt_le_iff.2 ⟨by positivity, ?_⟩
  rw [Rd_add (by fun_prop) (by fun_prop)]
  nlinarith [mul_nonneg (mul_nonneg C0 (abs_nonneg (o i))) (mul_nonneg C0' (abs_nonneg (o i)))]
/-- places near each other, charge for weight -/
lemma Wk.moveh {k : ℕ} {m h : Fin k → ℝ → ℝ} (hA : 0 ≤ A) (m0 : ∀ j q, 0 ≤ m j q) (mc : ∀ j, Continuous (m j)) (hc : ∀ j, Continuous (h j)) (hm : ∃ B, 0 ≤ B ∧ ∀ j q, |h j q| ≤ B * m j q) {X1 X2 : ι → Fin k → ℝ → ℝ} (c1 : ∀ i j, Continuous (X1 i j)) (c2 : ∀ i j, Continuous (X2 i j))
    (hX : Od l e fun i (p : Bit m) => X2 i p.1.1 p.1.2 - X1 i p.1.1 p.1.2) (dens : ∃ C, 0 ≤ C ∧ ∀ᶠ i in l, ∀ φ φ', Tst A φ φ' → (∀ x, 0 ≤ φ x) → ∑ j, Rd A (fun q => m j q * φ (X1 i j q)) ≤ C * Rd A φ) :
    Wk A l e fun i φ _ => (∑ j, Rd A fun q => h j q * φ (X2 i j q)) - ∑ j, Rd A fun q => h j q * φ (X1 i j q) := by
  obtain ⟨B, B0, hm⟩ := hm; obtain ⟨C', C0', hX⟩ := hX; obtain ⟨D, D0, dens⟩ := dens
  refine ⟨B * (2 * C' * D), by positivity, ?_⟩
  filter_upwards [hX, dens] with i b d φ φ' M T S
  have cφ := T.cont
  have t := transport hA m0 mc (c1 i) (c2 i) (s := C' * |e i|) (by positivity) (fun j q h => b ⟨(j, q), h⟩) d T
  have s : |(∑ j, Rd A fun q => h j q * φ (X2 i j q)) - ∑ j, Rd A fun q => h j q * φ (X1 i j q)| ≤ B * ∑ j, Rd A fun q => m j q * |φ (X2 i j q) - φ (X1 i j q)| := by
    rw [← Finset.sum_sub_distrib, Finset.mul_sum]
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j _ => ?_)
    have := mc j; have := hc j; have := c1 i j; have := c2 i j
    rw [← Rd_sub (by fun_prop) (by fun_prop), ← Rd_mul]
    refine Rd_le hA (by fun_prop) (by fun_prop) fun q => ?_
    rw [← mul_sub, abs_mul]
    have := mul_le_mul_of_nonneg_right (hm j q) (abs_nonneg (φ (X2 i j q) - φ (X1 i j q)))
    linarith
  calc _ ≤ B * (2 * (C' * |e i|) * D * Rd A fun x => |φ' x|) := s.trans (mul_le_mul_of_nonneg_left t B0)
    _ ≤ B * (2 * (C' * |e i|) * D * M) := by have := S.2; gcongr
    _ = B * (2 * C' * D) * |e i| * M := by ring
end general

namespace Fm
variable {ι : Type*} {k : ℕ}
section diff
variable (A : ℝ) (c : Par) (F1 F2 : Fm ι k)
/-- changes of log b, of the clock's rate, of that over the rate, of the pull; with slopes -/
noncomputable def be (i : ι) (x : ℝ) : ℝ := F2.B i x - F1.B i x
noncomputable def be' (i : ι) (x : ℝ) : ℝ := F2.B' i x - F1.B' i x
noncomputable def nn (i : ι) (x : ℝ) : ℝ := F2.N i x - F1.N i x
noncomputable def nn' (i : ι) (x : ℝ) : ℝ := F2.N' i x - F1.N' i x
noncomputable def uu (i : ι) (x : ℝ) : ℝ := nn F1 F2 i x / F1.N i x
noncomputable def uu' (i : ι) (x : ℝ) : ℝ := (nn' F1 F2 i x * F1.N i x - nn F1 F2 i x * F1.N' i x) / F1.N i x ^ 2
noncomputable def dg (i : ι) (x : ℝ) : ℝ := F2.g c i x - F1.g c i x
noncomputable def dY (i : ι) (x : ℝ) : ℝ := F2.Y i x - F1.Y i x
noncomputable def dY' (i : ι) (x : ℝ) : ℝ := F2.N i x * F2.r i x * F2.b i x * F2.g c i x - F1.N i x * F1.r i x * F1.b i x * F1.g c i x
/-- their sizes -/
noncomputable def z (i : ι) : ℝ := hn A (be F1 F2 i) (be' F1 F2 i)
noncomputable def y (i : ι) : ℝ := hn A (uu F1 F2 i) (uu' F1 F2 i)
noncomputable def j (i : ι) : ℝ := √(Rd A fun x => dg c F1 F2 i x ^ 2)
lemma z0 (i : ι) : 0 ≤ z A F1 F2 i := hn_nonneg
lemma y0 (i : ι) : 0 ≤ y A F1 F2 i := hn_nonneg
lemma j0 (i : ι) : 0 ≤ j A c F1 F2 i := Real.sqrt_nonneg _
end diff

/-- TWO FAMILIES: their moving data are at most a fixed number times e apart, all the rest at most a fixed number times o, which goes to zero; the first is bounded; matter is nowhere crowded; and the two equations of the first have one sign -/
structure Duo (A : ℝ) (c : Par) (m h : Fin k → ℝ → ℝ) (l : Filter ι) (e o : ι → ℝ) (F1 F2 : Fm ι k) : Prop where
  hA : 0 < A
  E1 : F1.Eqs A c m h
  E2 : F2.Eqs A c m h
  m0 : ∀ j q, 0 ≤ m j q
  mc : ∀ j, Continuous (m j)
  hc : ∀ j, Continuous (h j)
  hm : ∃ B, 0 ≤ B ∧ ∀ j q, |h j q| ≤ B * m j q
  e0 : ∀ i, 0 ≤ e i
  o0 : ∀ i, 0 ≤ o i
  ol : Tendsto o l (𝓝 0)
  eo : On l o e
  r : Od l e fun i x => F2.r i x - F1.r i x
  X : Od l e fun i (p : Bit m) => F2.X i p.1.1 p.1.2 - F1.X i p.1.1 p.1.2
  w : Od l e fun i (p : Bit m) => F2.w i p.1.1 p.1.2 - F1.w i p.1.1 p.1.2
  ka : On l e fun i => F2.ka i - F1.ka i
  th : On l e fun i => F2.th i - F1.th i
  nu : On l e fun i => F2.nu i - F1.nu i
  V : On l e fun i => Rd A (F2.v i) - Rd A (F1.v i)
  Q : On l e fun i => Rd A (F2.Q i) - Rd A (F1.Q i)
  pace : On l e fun i => Rd A (fun x => F2.v i x * F2.N i x) - Rd A fun x => F1.v i x * F1.N i x
  nB : Od l o (be F1 F2)
  nB' : Od l o (be' F1 F2)
  nN : Od l o (nn F1 F2)
  nN' : Od l o (nn' F1 F2)
  nY : Od l o (dY F1 F2)
  ng : Od l o (dg c F1 F2)
  br : Bd l F1.r
  lr : Lo l F1.r
  bB : Bd l F1.B
  bB' : Bd l F1.B'
  bN : Bd l F1.N
  lN : Lo l F1.N
  bN' : Bd l F1.N'
  bQ : Bd l F1.Q
  bY : Bd l F1.Y
  bg : Bd l (F1.g c)
  bw : Bd l fun i (p : Bit m) => F1.w i p.1.1 p.1.2
  bka : Bd l fun i (_ : ℝ) => F1.ka i
  bth : Bd l fun i (_ : ℝ) => F1.th i
  bnu : Bd l fun i (_ : ℝ) => F1.nu i
  bc : Bd l fun i (_ : ℝ) => F1.c1 i
  d1 : ∃ R, 0 ≤ R ∧ ∀ᶠ i in l, ∀ φ φ', Tst A φ φ' → (∀ x, 0 ≤ φ x) → ∑ j, Rd A (fun q => m j q * φ (F1.X i j q)) ≤ R * Rd A φ
  d2 : ∃ R, 0 ≤ R ∧ ∀ᶠ i in l, ∀ φ φ', Tst A φ φ' → (∀ x, 0 ≤ φ x) → ∑ j, Rd A (fun q => m j q * φ (F2.X i j q)) ≤ R * Rd A φ
  kN : ∃ c0 > 0, ∃ C0, 0 ≤ C0 ∧ ∀ᶠ i in l, ∀ u u' f f' : ℝ → ℝ, Tst A u u' → Tst A f f' → Rd A (fun x => F1.v i x * f x) = 0 →
    c0 * Rd A (fun x => u x ^ 2 + u' x ^ 2) ≤ 2 * Rd A (fun x => F1.b i x / F1.r i x * F1.N i x ^ 2 * u' x ^ 2) + F1.c1 i * Rd A (fun x => F1.v i x * F1.N i x * u x ^ 2)
      - 24 * Real.pi * c.G * F1.nu i * Rd A (fun x => F1.v i x * F1.N i x * u x * f x) + C0 * Rd A fun x => (f' x - F1.Y i x * u' x) ^ 2
  kB : ∃ c0 > 0, ∀ᶠ i in l, ∀ τ τ' : ℝ → ℝ, Tst A τ τ' → c0 * Rd A (fun x => τ x ^ 2 + τ' x ^ 2) ≤ 4 * Rd A (fun x => F1.b i x * F1.N i x / F1.r i x * τ' x ^ 2)
    + Rd A fun x => F1.v i x * τ x ^ 2 * (-8 * F1.ka i * F1.N i x - 64 * Real.pi * c.G * F1.N i x * F1.H c i x + 6 * F1.c1 i - 144 * Real.pi * c.G * F1.nu i * F1.Y i x)

namespace Duo
variable {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {l : Filter ι} {e o : ι → ℝ} {F1 F2 : Fm ι k} (D : Duo A c m h l e o F1 F2)
include D
/-! ### tests -/
lemma tbe (i : ι) : Tst A (be F1 F2 i) (be' F1 F2 i) := (D.E2.tB i).sub (D.E1.tB i)
lemma tnn (i : ι) : Tst A (nn F1 F2 i) (nn' F1 F2 i) := (D.E2.tN i).sub (D.E1.tN i)
lemma tuu (i : ι) : Tst A (uu F1 F2 i) (uu' F1 F2 i) := (D.tnn i).div (D.E1.tN i) fun x => (D.E1.N0 i x).ne'
lemma tdY (i : ι) : Tst A (dY F1 F2 i) (dY' c F1 F2 i) := (D.E2.tY i).sub (D.E1.tY i)
lemma cdg (i : ι) : Continuous (dg c F1 F2 i) := (D.E2.cg i).sub (D.E1.cg i)
/-! ### scales -/
lemma e1 : On l (fun _ => 1) e := .one D.ol D.eo
lemma zo : On l o (z A F1 F2) := hn_on D.hA.le D.tbe D.nB D.nB'
lemma jo : On l o (j A c F1 F2) := by
  obtain ⟨C, C0, h⟩ := D.ng.o2 D.hA.le
  exact ⟨C, C0, h.mono fun i hi => by rw [abs_of_nonneg (j0 A c F1 F2 i)]; exact Real.sqrt_le_iff.2 ⟨by positivity, hi⟩⟩
lemma uuo : Od l o (uu F1 F2) := (Od.mul_bd D.nN D.lN.inv).congr fun i x => (div_eq_mul_inv _ _).symm
lemma uuo' : Od l o (uu' F1 F2) := by
  have := D.bN; have := D.bN'; have := D.lN
  have a := ((Od.mul_bd D.nN' D.bN).sub (Od.mul_bd D.nN D.bN')).mul_bd (D.lN.pow 2).inv
  exact a.congr fun i x => (div_eq_mul_inv _ _).symm
lemma yo : On l o (y A F1 F2) := hn_on D.hA.le D.tuu D.uuo D.uuo'
lemma z1 : On l (fun _ => 1) (z A F1 F2) := .one D.ol D.zo
lemma y1 : On l (fun _ => 1) (y A F1 F2) := .one D.ol D.yo
/-! ### bounds -/
lemma bb : Bd l F1.b := D.bB.exp
lemma lb : Lo l F1.b := .exp D.bB
lemma twB : Tw l (z A F1 F2) F2.B F1.B := .of D.bB (hn_od D.hA D.tbe) D.z1
lemma twb : Tw l (z A F1 F2) F2.b F1.b := D.twB.exp
lemma lb2 : Lo l F2.b := .exp D.twB.bl
lemma twr : Tw l e F2.r F1.r := .of D.br D.r D.e1
lemma lr2 : Lo l F2.r := D.lr.near (D.r.trans D.eo) D.ol
lemma yN : Od l (y A F1 F2) (nn F1 F2) := (Od.mul_bd (hn_od D.hA D.tuu) D.bN).congr fun i x => div_mul_cancel₀ _ (D.E1.N0 i x).ne'
lemma twN : Tw l (y A F1 F2) F2.N F1.N := .of D.bN D.yN D.y1
lemma lN2 : Lo l F2.N := D.lN.near D.nN D.ol
lemma twB' : Tw l o F2.B' F1.B' := .of D.bB' D.nB' (.one D.ol (.self o))
lemma twN' : Tw l o F2.N' F1.N' := .of D.bN' D.nN' (.one D.ol (.self o))
lemma twg : Tw l o (F2.g c) (F1.g c) := .of D.bg D.ng (.one D.ol (.self o))
lemma twY : Tw l o F2.Y F1.Y := .of D.bY D.nY (.one D.ol (.self o))
lemma tka : Tw l e (fun i (_ : ℝ) => F2.ka i) fun i _ => F1.ka i := .of D.bka D.ka.fn D.e1
lemma tth : Tw l e (fun i (_ : ℝ) => F2.th i) fun i _ => F1.th i := .of D.bth D.th.fn D.e1
lemma tnu : Tw l e (fun i (_ : ℝ) => F2.nu i) fun i _ => F1.nu i := .of D.bnu D.nu.fn D.e1
end Duo
end Fm
end LCC15
