import LCC15_DuoLater2
/-! A family of slices near one of its own: pull, energy and the two forms are near those of that slice. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
namespace DuoL
variable {ι : Type*} {k : ℕ}
/-- the family F is near its own slice t -/
structure Nr (A : ℝ) (c : Par) (m h : Fin k → ℝ → ℝ) (l : Filter ι) (o : ι → ℝ) (F : Fm ι k) (t : ι) : Prop where
  hA : 0 < A
  E : F.Eqs A c m h
  ol : Tendsto o l (𝓝 0)
  r : Od l o fun i x => F.r i x - F.r t x
  B : Od l o fun i x => F.B i x - F.B t x
  B' : Od l o fun i x => F.B' i x - F.B' t x
  N : Od l o fun i x => F.N i x - F.N t x
  N' : Od l o fun i x => F.N' i x - F.N' t x
  Q : Od l o fun i x => F.Q i x - F.Q t x
  P : Od l o fun i x => F.P i x - F.P t x
  Y : Od l o fun i x => F.Y i x - F.Y t x
  th : Od l o fun i (_ : ℝ) => F.th i - F.th t
  nu : Od l o fun i (_ : ℝ) => F.nu i - F.nu t
  c1 : Od l o fun i (_ : ℝ) => F.c1 i - F.c1 t
  ka : Od l o fun i (_ : ℝ) => F.ka i - F.ka t
/-- near a bounded one -/
lemma twof {α : Type*} {l : Filter ι} {o : ι → ℝ} {f : ι → α → ℝ} {f0 : α → ℝ} (b : Bd l fun _ : ι => f0) (ol : Tendsto o l (𝓝 0)) (d : Od l o fun i x => f i x - f0 x) : Tw l o f fun _ => f0 :=
  .of b d (.one ol (.self o))
lemma Od.abs {α : Type*} {l : Filter ι} {o : ι → ℝ} {f : ι → α → ℝ} (h : Od l o f) : Od l o fun i x => |f i x| := h.le fun _ _ => (abs_abs _).le
namespace Nr
variable {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {l : Filter ι} {o : ι → ℝ} {F : Fm ι k} {t : ι} (D : Nr A c m h l o F t)
include D
lemma tr : Tw l o F.r fun _ => F.r t := twof (bd_const D.hA (D.E.cr t) (D.E.pr t)) D.ol D.r
lemma tB : Tw l o F.B fun _ => F.B t := twof (bd_const D.hA (D.E.cB t) (D.E.tB t).p) D.ol D.B
lemma tB' : Tw l o F.B' fun _ => F.B' t := twof (bd_const D.hA (D.E.cB' t) (D.E.tB t).p') D.ol D.B'
lemma tN : Tw l o F.N fun _ => F.N t := twof (bd_const D.hA (D.E.cN t) (D.E.tN t).p) D.ol D.N
lemma tN' : Tw l o F.N' fun _ => F.N' t := twof (bd_const D.hA (D.E.cN' t) (D.E.tN t).p') D.ol D.N'
lemma tQ : Tw l o F.Q fun _ => F.Q t := twof (bd_const D.hA (D.E.cQ t) (D.E.pQ t)) D.ol D.Q
lemma tP : Tw l o F.P fun _ => F.P t := twof (bd_const D.hA (D.E.cP t) (D.E.pP t)) D.ol D.P
lemma tY : Tw l o F.Y fun _ => F.Y t := twof (bd_const D.hA (D.E.cY t) (D.E.tY t).p) D.ol D.Y
lemma tth : Tw l o (fun i (_ : ℝ) => F.th i) fun _ _ => F.th t := twof (.const _) D.ol D.th
lemma tnu : Tw l o (fun i (_ : ℝ) => F.nu i) fun _ _ => F.nu t := twof (.const _) D.ol D.nu
lemma tc : Tw l o (fun i (_ : ℝ) => F.c1 i) fun _ _ => F.c1 t := twof (.const _) D.ol D.c1
lemma tka : Tw l o (fun i (_ : ℝ) => F.ka i) fun _ _ => F.ka t := twof (.const _) D.ol D.ka
lemma lr0 : Lo l fun _ : ι => F.r t := lo_const D.hA (D.E.cr t) (D.E.pr t) (D.E.r0 t)
lemma lN0 : Lo l fun _ : ι => F.N t := lo_const D.hA (D.E.cN t) (D.E.tN t).p (D.E.N0 t)
lemma lr : Lo l F.r := D.lr0.near D.r D.ol
lemma lN : Lo l F.N := D.lN0.near D.N D.ol
lemma lb : Lo l F.b := .exp D.tB.bl
lemma lb0 : Lo l fun _ : ι => F.b t := .exp D.tB.br
lemma tb : Tw l o F.b fun _ => F.b t := D.tB.exp
lemma tv : Tw l o F.v fun _ => F.v t := by
  have := D.tr; have := D.tb
  show Tw l o (fun i x => F.r i x * F.b i x ^ 3) fun _ x => F.r t x * F.b t x ^ 3
  sz
lemma tp : Tw l o F.p fun _ => F.p t := by
  have := D.tP; have := D.tb; have := D.lb; have := D.lb0
  show Tw l o (fun i x => F.P i x / F.b i x ^ 2) fun _ x => F.P t x / F.b t x ^ 2
  sz
lemma tg : Tw l o (F.g c) fun _ => F.g c t := by
  refine twof (bd_const D.hA (D.E.cg t) (D.E.pg t)) D.ol ?_
  have a : Od l o fun i x => (c.a0 * |F.th i - F.th t| + 4 * Real.pi * c.G * |F.p i x - F.p t x|) * c.eps⁻¹ :=
    ((Od.bd_mul (.const c.a0) (Od.abs D.th)).add (Od.bd_mul (.const (4 * Real.pi * c.G)) (Od.abs D.tp.d))).mul_bd (.const c.eps⁻¹)
  exact a.le fun i x => (gs_lip c (D.E.th0 t) (D.E.th0 i) (F.p t x) (F.p i x)).trans ((div_eq_mul_inv _ _).le.trans (le_abs_self _))
lemma tH : Tw l o (F.H c) fun _ => F.H c t := by
  refine twof (bd_const D.hA (D.E.cH t) fun x => by unfold Fm.H; rw [D.E.pp t x]) D.ol ?_
  have a : Od l o fun i x => (|F.p t x| + |F.p i x|) * (|F.g c i x - F.g c t x| + 3 * c.a0 / c.eps * |F.th i - F.th t|) :=
    Od.bd_mul (D.tp.br.abs.add D.tp.bl.abs) ((Od.abs D.tg.d).add (Od.bd_mul (.const (3 * c.a0 / c.eps)) (Od.abs D.th)))
  exact a.le fun i x => (Hs_by c (D.E.th0 t) (D.E.th0 i) (F.p t x) (F.p i x)).trans (le_abs_self _)
/-- the shape's form -/
theorem kB (H : CoerB A c.G (F.r t) (F.b t) (F.N t) (F.Y t) (F.H c t) (F.ka t) (F.c1 t) (F.nu t)) :
    ∃ c0 > 0, ∀ᶠ i in l, ∀ τ τ' : ℝ → ℝ, Tst A τ τ' → c0 * Rd A (fun x => τ x ^ 2 + τ' x ^ 2) ≤ 4 * Rd A (fun x => F.b i x * F.N i x / F.r i x * τ' x ^ 2)
      + Rd A fun x => F.v i x * τ x ^ 2 * (-8 * F.ka i * F.N i x - 64 * Real.pi * c.G * F.N i x * F.H c i x + 6 * F.c1 i - 144 * Real.pi * c.G * F.nu i * F.Y i x) := by
  obtain ⟨c0, c00, H⟩ := H
  have := D.tr; have := D.tb; have := D.lr; have := D.lr0; have := D.tN; have := D.tv; have := D.tH; have := D.tka; have := D.tc; have := D.tnu; have := D.tY
  have a : Tw l o (fun i x => F.b i x * F.N i x / F.r i x) fun _ x => F.b t x * F.N t x / F.r t x := by sz
  have b : Tw l o (fun i x => F.v i x * (-8 * F.ka i * F.N i x - 64 * Real.pi * c.G * F.N i x * F.H c i x + 6 * F.c1 i - 144 * Real.pi * c.G * F.nu i * F.Y i x))
    fun _ x => F.v t x * (-8 * F.ka t * F.N t x - 64 * Real.pi * c.G * F.N t x * F.H c t x + 6 * F.c1 t - 144 * Real.pi * c.G * F.nu t * F.Y t x) := by sz
  refine ⟨c0 / 2, half_pos c00, ?_⟩
  have cc : ∀ i, Continuous (fun x => F.b i x * F.N i x / F.r i x) := fun i => ((D.E.cb i).mul (D.E.cN i)).div (D.E.cr i) fun x => (D.E.r0 i x).ne'
  have cd : ∀ i, Continuous fun x => F.v i x * (-8 * F.ka i * F.N i x - 64 * Real.pi * c.G * F.N i x * F.H c i x + 6 * F.c1 i - 144 * Real.pi * c.G * F.nu i * F.Y i x) := fun i => by
    have := D.E.cv i; have := D.E.cN i; have := D.E.cH i; have := D.E.cY i; fun_prop
  filter_upwards [Od.sm a.d D.ol (c0 / 8) (by positivity), Od.sm b.d D.ol (c0 / 2) (by positivity)] with i ha hb τ τ' T
  have h0 := H τ τ' T
  refine (formB D.hA (cc i) (cd i) (cc t) (cd t) ha hb T (h0.trans_eq ?_)).trans_eq ?_
  · congr 1; exact Rd_congr fun x => by unfold Fm.v; ring
  · congr 1; exact Rd_congr fun x => by ring
/-- the clock's form -/
theorem kN (H : CoerN A c.G (F.r t) (F.b t) (F.N t) (F.Y t) (F.c1 t) (F.nu t)) :
    ∃ c0 > 0, ∃ C0, 0 ≤ C0 ∧ ∀ᶠ i in l, ∀ u u' f f' : ℝ → ℝ, Tst A u u' → Tst A f f' → Rd A (fun x => F.v i x * f x) = 0 →
    c0 * Rd A (fun x => u x ^ 2 + u' x ^ 2) ≤ 2 * Rd A (fun x => F.b i x / F.r i x * F.N i x ^ 2 * u' x ^ 2) + F.c1 i * Rd A (fun x => F.v i x * F.N i x * u x ^ 2)
      - 24 * Real.pi * c.G * F.nu i * Rd A (fun x => F.v i x * F.N i x * u x * f x) + C0 * Rd A fun x => (f' x - F.Y i x * u' x) ^ 2 := by
  obtain ⟨c0, c00, C0, C00, H⟩ := H
  have := D.tr; have := D.tb; have := D.lr; have := D.lr0; have := D.tN; have := D.tv; have := D.tc; have := D.tnu
  have a : Tw l o (fun i x => F.b i x / F.r i x * F.N i x ^ 2) fun _ x => F.b t x / F.r t x * F.N t x ^ 2 := by sz
  have b : Tw l o (fun i x => F.c1 i * (F.v i x * F.N i x)) fun _ x => F.c1 t * (F.v t x * F.N t x) := by sz
  have d : Tw l o (fun i x => 24 * Real.pi * c.G * F.nu i * (F.v i x * F.N i x)) fun _ x => 24 * Real.pi * c.G * F.nu t * (F.v t x * F.N t x) := by sz
  have cc : ∀ i, Continuous (fun x => F.b i x / F.r i x * F.N i x ^ 2) := fun i => ((D.E.cb i).div (D.E.cr i) fun x => (D.E.r0 i x).ne').mul ((D.E.cN i).pow 2)
  have cd : ∀ (e : ℝ) i, Continuous fun x => e * (F.v i x * F.N i x) := fun e i => by have := D.E.cv i; have := D.E.cN i; fun_prop
  obtain ⟨BY, BY0, hBY⟩ := D.tY.bl
  obtain ⟨BL, BL0, hBL⟩ := Coer.above D.hA (cd (24 * Real.pi * c.G * F.nu t) t) fun x => by rw [D.E.pv t x, (D.E.tN t).p x]
  obtain ⟨low, low0, hlow⟩ := Coer.below D.hA (D.E.cv t) (D.E.pv t) (D.E.v0 t)
  set R := (3 + BL * low⁻¹ + 2 * C0) + (1 + BL * low⁻¹) * (2 * A ^ 2 * (1 + BY ^ 2)) with hR
  have R0 : 0 < R := by positivity
  have e0 : 0 < min 1 (c0 / 2 / R) := lt_min one_pos (by positivity)
  have eR : min 1 (c0 / 2 / R) * R ≤ c0 / 2 := (mul_le_mul_of_nonneg_right (min_le_right _ _) R0.le).trans_eq (div_mul_cancel₀ _ R0.ne')
  have big : ∀ i (u u' f f' : ℝ → ℝ), 2 * Rd A (fun x => F.b i x / F.r i x * F.N i x ^ 2 * u' x ^ 2) + F.c1 i * Rd A (fun x => F.v i x * F.N i x * u x ^ 2) - 24 * Real.pi * c.G * F.nu i * Rd A (fun x => F.v i x * F.N i x * u x * f x)
      = 2 * Rd A (fun x => F.b i x / F.r i x * F.N i x ^ 2 * u' x ^ 2) + Rd A (fun x => F.c1 i * (F.v i x * F.N i x) * u x ^ 2) - Rd A (fun x => 24 * Real.pi * c.G * F.nu i * (F.v i x * F.N i x) * u x * f x) := fun i u u' f f' => by
    rw [← Rd_mul (F.c1 i), ← Rd_mul (24 * Real.pi * c.G * F.nu i)]
    congr 2
    · congr 1; exact funext fun x => by ring
    · exact funext fun x => by ring
  refine ⟨c0 / 2, half_pos c00, 2 * C0 + c0 / 2, by positivity, ?_⟩
  filter_upwards [Od.sm a.d D.ol _ e0, Od.sm b.d D.ol _ e0, Od.sm d.d D.ol _ e0, Od.sm D.tv.d D.ol _ e0, Od.sm D.Y D.ol _ e0, hBY] with i h1 h2 h3 h4 h5 h6 u u' f f' U T z
  have key := formN D.hA (cc i) (cd _ i) (cd _ i) (D.E.cv i) (D.E.cY i) (cc t) (cd _ t) (cd _ t) (D.E.cv t) (D.E.cY t) e0.le (min_le_left _ _) C00 low0 BL0 (D.E.v0 i) hlow hBL h6 h1 h2 h3 h4 h5
    (c0 := c0) (fun u u' f f' U T z => by rw [← big t u u' f f']; exact H u u' f f' U T z) U T z
  rw [← hR] at key
  rw [big i u u' f f']
  set X := Rd A fun x => u x ^ 2 + u' x ^ 2
  set W := Rd A fun x => (f' x - F.Y i x * u' x) ^ 2
  have X0 : 0 ≤ X := Rd_nonneg D.hA.le fun x => by positivity
  have W0 : 0 ≤ W := Rd_nonneg D.hA.le fun x => by positivity
  have := mul_le_mul_of_nonneg_right eR (add_nonneg X0 W0)
  linarith
end Nr
end DuoL
end LCC15
