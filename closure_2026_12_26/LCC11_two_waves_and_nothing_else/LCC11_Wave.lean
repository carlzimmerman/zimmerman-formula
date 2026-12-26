import LCC11_Box
import LCC10_S6
/-! S6: there are two waves for each direction and length, and they are there. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC11
open LCC1 LCC3
open LCC2 hiding one
open LCC4 (HasD D_near D_comm)
open LCC9 (dir stiff carry calm phase spread grad lap Glued Fine cube cw cw_t cw_x cw_lap cw_lap3 sumsq find tone tone_cd tone_d tone_dd tone_le)
open LCC10
variable {k : ℕ} {c : Par} {o f L : ℝ} {b : Space} {k0 : Shape} {m : Fin k → ℝ} {v : Fin k → Space}

/-! ### two shapes -/
/-- the two: from any two directions that make a right-angled frame with q -/
noncomputable def plusS (x y : Fin 3 → ℝ) : Shape := fun i j => x i * x j - y i * y j
noncomputable def crossS (x y : Fin 3 → ℝ) : Shape := fun i j => x i * y j + y i * x j

lemma mem_shapes {q : Space} {A : Shape} : A ∈ shapes q ↔ (∀ i j, A i j = A j i) ∧ ∑ i, A i i = 0 ∧ ∀ j, ∑ i, q i * A i j = 0 := Iff.rfl

/-- six numbers, four conditions of which none follows from the others -/
theorem two_shapes (q : Space) (hq : q ≠ 0) : Module.finrank ℝ (shapes q) = 2 := by
  -- a direction in which q is not nothing
  have ex : ∃ i, q i ≠ 0 := by by_contra h; push Not at h; exact hq (by ext i; simpa using h i)
  have n2 : 0 < q 0 ^ 2 + q 1 ^ 2 + q 2 ^ 2 := by
    obtain ⟨i, hi⟩ := ex; have := sq_pos_of_ne_zero hi
    fin_cases i <;> simp at this <;> nlinarith [sq_nonneg (q 0), sq_nonneg (q 1), sq_nonneg (q 2)]
  -- a frame
  obtain ⟨x, y, hx, hy, xy, xx, yy⟩ : ∃ x y : Fin 3 → ℝ, (∑ i, q i * x i = 0) ∧ (∑ i, q i * y i = 0) ∧ (∑ i, x i * y i = 0) ∧ (∑ i, x i * x i = 1) ∧ (∑ i, y i * y i = 1) := by
    have fr : Module.finrank ℝ (Submodule.span ℝ {q})ᗮ = 2 := by
      have := Submodule.finrank_add_finrank_orthogonal (Submodule.span ℝ {q})
      rw [finrank_span_singleton hq, finrank_euclideanSpace_fin] at this; omega
    let B := (stdOrthonormalBasis ℝ (Submodule.span ℝ {q})ᗮ).reindex (finCongr fr)
    have io : ∀ i j, ⟪(B i : Space), (B j : Space)⟫ = if i = j then 1 else 0 := fun i j => by
      have := orthonormal_iff_ite.1 B.orthonormal i j; rwa [Submodule.coe_inner] at this
    have oq : ∀ i, ⟪q, (B i : Space)⟫ = 0 := fun i => (Submodule.mem_orthogonal_singleton_iff_inner_right).1 (B i).2
    refine ⟨fun i => (B 0 : Space) i, fun i => (B 1 : Space) i, ?_, ?_, ?_, ?_, ?_⟩
    · rw [← dot3]; exact oq 0
    · rw [← dot3]; exact oq 1
    · rw [← dot3 (B 0 : Space) (B 1 : Space), io]; simp
    · rw [← dot3 (B 0 : Space) (B 0 : Space), io]; simp
    · rw [← dot3 (B 1 : Space) (B 1 : Space), io]; simp
  simp only [Fin.sum_univ_three] at hx hy xy xx yy
  have mP : plusS x y ∈ shapes q := mem_shapes.2 ⟨fun i j => by unfold plusS; ring, by simp only [plusS, Fin.sum_univ_three]; linarith, fun j => by simp only [plusS, Fin.sum_univ_three]; linear_combination (exp := 1) x j * hx - y j * hy⟩
  have mC : crossS x y ∈ shapes q := mem_shapes.2 ⟨fun i j => by unfold crossS; ring, by simp only [crossS, Fin.sum_univ_three]; linear_combination (exp := 1) 2 * xy, fun j => by simp only [crossS, Fin.sum_univ_three]; linear_combination (exp := 1) y j * hx + x j * hy⟩
  -- the frame fills space
  have full : ∀ z : Fin 3 → ℝ, (q 0 * z 0 + q 1 * z 1 + q 2 * z 2 = 0) → ∀ i, z i = (x 0 * z 0 + x 1 * z 1 + x 2 * z 2) * x i + (y 0 * z 0 + y 1 * z 1 + y 2 * z 2) * y i := fun z hz => by
    have fr : Module.finrank ℝ (Submodule.span ℝ {q})ᗮ = 2 := by
      have := Submodule.finrank_add_finrank_orthogonal (Submodule.span ℝ {q})
      rw [finrank_span_singleton hq, finrank_euclideanSpace_fin] at this; omega
    let X : Space := WithLp.toLp 2 x; let Y : Space := WithLp.toLp 2 y; let Z : Space := WithLp.toLp 2 z
    have mm : ∀ {w : Space}, q 0 * w 0 + q 1 * w 1 + q 2 * w 2 = 0 → w ∈ (Submodule.span ℝ {q})ᗮ := fun {w} h => (Submodule.mem_orthogonal_singleton_iff_inner_right).2 (by rw [dot3, Fin.sum_univ_three]; exact h)
    let e : Fin 2 → (Submodule.span ℝ {q})ᗮ := ![⟨X, mm hx⟩, ⟨Y, mm hy⟩]
    have on : Orthonormal ℝ e := by
      rw [orthonormal_iff_ite]
      intro i j; rw [Submodule.coe_inner, dot3, Fin.sum_univ_three]
      fin_cases i <;> fin_cases j <;> simp [e, X, Y] <;> linarith
    have cd : Fintype.card (Fin 2) = Module.finrank ℝ (Submodule.span ℝ {q})ᗮ := by rw [fr]; rfl
    let B := OrthonormalBasis.mk on (by rw [← coe_basisOfOrthonormalOfCardEqFinrank on cd]; exact (basisOfOrthonormalOfCardEqFinrank on cd).span_eq.ge)
    have s := B.sum_repr' ⟨Z, mm hz⟩
    have be : ⇑B = e := OrthonormalBasis.coe_mk _ _
    rw [be, Fin.sum_univ_two] at s
    intro i
    have s' := congrArg (fun w : (Submodule.span ℝ {q})ᗮ => (w : Space) i) s
    simp only [Submodule.coe_add, Submodule.coe_smul, Submodule.coe_inner, PiLp.add_apply, PiLp.smul_apply, smul_eq_mul] at s'
    simp only [e, Matrix.cons_val_zero, Matrix.cons_val_one, dot3, Fin.sum_univ_three, X, Y, Z] at s'
    exact s'.symm
  -- a basis
  let e : Fin 2 → shapes q := ![⟨plusS x y, mP⟩, ⟨crossS x y, mC⟩]
  have li : LinearIndependent ℝ e := by
    rw [LinearIndependent.pair_iff]
    intro s t h
    have h' : ∀ i j, s * plusS x y i j + t * crossS x y i j = 0 := fun i j => by
      have := congrArg (fun w : shapes q => (w : Shape) i j) h; simpa [e] using this
    have p : ∑ i, ∑ j, x i * x j * (s * plusS x y i j + t * crossS x y i j) = 0 := by simp [h']
    have r : ∑ i, ∑ j, x i * y j * (s * plusS x y i j + t * crossS x y i j) = 0 := by simp [h']
    simp only [Fin.sum_univ_three, plusS, crossS] at p r
    set a := x 0 * x 0 + x 1 * x 1 + x 2 * x 2 with ha
    set b := x 0 * y 0 + x 1 * y 1 + x 2 * y 2 with hb
    set d := y 0 * y 0 + y 1 * y 1 + y 2 * y 2 with hd
    have p' : s * (a * a - b * b) + t * (2 * a * b) = 0 := by rw [ha, hb]; linear_combination (exp := 1) p
    have r' : s * (a * b - b * d) + t * (a * d + b * b) = 0 := by rw [ha, hb, hd]; linear_combination (exp := 1) r
    rw [xx, xy] at p'; rw [xx, xy, yy] at r'
    exact ⟨by linarith, by linarith⟩
  have sp : ⊤ ≤ Submodule.span ℝ (Set.range e) := by
    rintro ⟨A, hA⟩ _
    obtain ⟨sy, tr, dv⟩ := mem_shapes.1 hA
    simp only [Fin.sum_univ_three] at tr dv
    set α := ∑ i, ∑ j, x i * A i j * x j with hα
    set β := ∑ i, ∑ j, x i * A i j * y j with hβ
    set γ := ∑ i, ∑ j, y i * A i j * y j with hγ
    have r1 : ∀ i j, A i j = (x 0 * A 0 j + x 1 * A 1 j + x 2 * A 2 j) * x i + (y 0 * A 0 j + y 1 * A 1 j + y 2 * A 2 j) * y i := fun i j => full (fun i => A i j) (dv j) i
    have col : ∀ w : Fin 3 → ℝ, q 0 * (w 0 * A 0 0 + w 1 * A 1 0 + w 2 * A 2 0) + q 1 * (w 0 * A 0 1 + w 1 * A 1 1 + w 2 * A 2 1) + q 2 * (w 0 * A 0 2 + w 1 * A 1 2 + w 2 * A 2 2) = 0 := fun w => by
      have d0 := dv 0; have d1 := dv 1; have d2 := dv 2
      rw [sy 0 1, sy 0 2, sy 1 2] at *
      linear_combination (exp := 1) w 0 * d0 + w 1 * d1 + w 2 * d2
    have r2 := fun j => full (fun j => x 0 * A 0 j + x 1 * A 1 j + x 2 * A 2 j) (col x) j
    have r3 := fun j => full (fun j => y 0 * A 0 j + y 1 * A 1 j + y 2 * A 2 j) (col y) j
    have w1 : ∀ i j, A i j = α * (x i * x j) + β * (x i * y j + y i * x j) + γ * (y i * y j) := fun i j => by
      rw [r1 i j, r2 j, r3 j, hα, hβ, hγ]; simp only [Fin.sum_univ_three]
      rw [sy 1 0, sy 2 0, sy 2 1]; ring
    have g : γ = -α := by
      have := tr; rw [w1 0 0, w1 1 1, w1 2 2] at this
      linear_combination (exp := 1) this - α * xx - 2 * β * xy - γ * yy
    have : (⟨A, hA⟩ : shapes q) = α • e 0 + β • e 1 := by
      ext i j
      show A i j = α * plusS x y i j + β * crossS x y i j
      rw [w1 i j, g]; unfold plusS crossS; ring
    rw [this]
    exact Submodule.add_mem _ (Submodule.smul_mem _ _ (Submodule.subset_span ⟨0, rfl⟩)) (Submodule.smul_mem _ _ (Submodule.subset_span ⟨1, rfl⟩))
  rw [Module.finrank_eq_card_basis (Module.Basis.mk li sp)]; rfl

/-! ### no others -/
lemma only (hof : o * f = 0) (hL : 0 < L) {J : Set ℝ} {G : Rip k} (oJ : IsOpen J) (hc : J.OrdConnected) (hD : c.D0 < 1) (S : Smooth J G) (F : Fits L J G) (O : Obeys c o f b k0 m v J G) {q : Space} {d : ℝ} {A : ℝ → Shape} (hq : q ≠ 0)
    (h : ∀ e, e 0 ∈ J → rate G e = Real.cos (phase q e + d) • A (e 0)) : ∀ t ∈ J, A t ∈ shapes q := fun t ht => by
  obtain ⟨e0, h0, p0⟩ := find hq d 0 t
  obtain ⟨e1, h1, p1⟩ := find hq d (Real.pi / 2) t
  have j0 : e0 0 ∈ J := h0 ▸ ht
  have j1 : e1 0 ∈ J := h1 ▸ ht
  have v0 : ∀ i j, rate G e0 i j = A t i j := fun i j => by rw [h e0 j0, p0, h0]; simp
  -- slopes along the slice
  have sl : ∀ i j n : Fin 3, D n.succ (fun z => rate G z i j) e1 = -(q n * A t i j) := fun i j n => by
    have n1 : HasD n.succ (fun z : Event => Real.cos (phase q z + d)) (-(q n)) e1 := by
      have := cw_x (q := q) (d := d) (φ := fun _ => 1) (e := e1) (by fun_prop) n
      have e : cw q d (fun _ => 1) = fun z : Event => Real.cos (phase q z + d) := funext fun z => by simp [LCC9.cw]
      rw [e] at this; simpa [LCC9.sw, p1] using this
    -- on the slice through e1 the amplitude does not change
    have hh : HasD n.succ (fun z => rate G z i j) (D n.succ (fun z => rate G z i j) e1) e1 := HasD.of (cr S j1 i j)
    have l : HasDerivAt (fun s : ℝ => e1 + s • (Pi.single n.succ 1 : Event)) (Pi.single n.succ 1) 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (Pi.single n.succ 1 : Event)).const_add e1
    have k1 := HasFDerivAt.comp_hasDerivAt (0 : ℝ) (f := fun s : ℝ => e1 + s • (Pi.single n.succ 1 : Event)) (by simpa using hh.d.hasFDerivAt) l
    have k2 := (HasFDerivAt.comp_hasDerivAt (0 : ℝ) (f := fun s : ℝ => e1 + s • (Pi.single n.succ 1 : Event)) (by simpa using n1.d.hasFDerivAt) l).mul_const (A t i j)
    have ee : ((fun z => rate G z i j) ∘ fun s : ℝ => e1 + s • (Pi.single n.succ 1 : Event)) = fun s : ℝ => ((fun z : Event => Real.cos (phase q z + d)) ∘ fun s : ℝ => e1 + s • (Pi.single n.succ 1 : Event)) s * A t i j := funext fun s => by
      have t0 : (e1 + s • (Pi.single n.succ 1 : Event)) 0 = t := by simp [h1, (Fin.succ_ne_zero n).symm]
      simp only [Function.comp_apply]; rw [h _ (by rw [t0]; exact ht), t0]; rfl
    rw [ee] at k1
    have := k1.unique k2
    have a1 : fderiv ℝ (fun z => rate G z i j) e1 (Pi.single n.succ 1) = D n.succ (fun z => rate G z i j) e1 := rfl
    have a2 : fderiv ℝ (fun z : Event => Real.cos (phase q z + d)) e1 (Pi.single n.succ 1) = -(q n) := n1.v
    rw [← a1, this, a2]; ring
  have d0 := fun j => rate_div hof hL oJ hc S F O hD j1 j
  have t0 := fun n : Fin 3 => rate_tr hof hL oJ hc S F O hD j1 n.succ
  refine mem_shapes.2 ⟨fun i j => by rw [← v0, ← v0]; exact rate_sym S e0 i j, ?_, fun j => ?_⟩
  · have tr : ∀ n : Fin 3, q n * ∑ i, A t i i = 0 := fun n => by
      have := t0 n; rw [(HasD.sum Finset.univ fun i => HasD.of (cr S j1 i i)).v] at this
      simp only [sl, Finset.sum_neg_distrib, ← Finset.mul_sum] at this; linarith
    by_contra hA
    exact hq (by ext n; simpa using (mul_eq_zero.1 (tr n)).resolve_right hA)
  · have := d0 j; simp only [sl, Finset.sum_neg_distrib] at this; linarith

/-! ### they are there -/
/-- the gravity wave with the shape's heights X -/
noncomputable def gw (k : ℕ) (q : Space) (d : ℝ) (X : ℝ → Shape) : Rip k where
  a _ := 0
  b _ := 0
  s e := (2 * Real.cos (phase q e + d)) • X (e 0)
  l _ := 0
  u _ := 0
  p _ := 0
  x _ _ := 0
variable {q : Space} {d : ℝ} {X : ℝ → Shape}
section wave
variable (hX : ∀ i j, ContDiff ℝ ∞ fun t => X t i j) (hm : ∀ t, X t ∈ shapes q)
lemma gw_s (i j : Fin 3) : (fun z => (gw k q d X).s z i j) = fun z => 2 * cw q d (fun t => X t i j) z := by funext z; show 2 * Real.cos (phase q z + d) * X (z 0) i j = _; unfold LCC9.cw; ring
include hX
lemma dX (i j : Fin 3) (t : ℝ) : HasDerivAt (fun t => X t i j) (deriv (fun t => X t i j) t) t := sm_d (hX i j) t
lemma gw_cd (i j : Fin 3) : ContDiff ℝ ∞ fun z => (gw k q d X).s z i j := by
  have M := LCC9.mk_smooth (q := q) (d := d) (hX i j) (contDiff_const (c := (0 : ℝ))) (contDiff_const (c := (0 : Space)))
  rw [gw_s]; exact contDiff_const.mul M.T
lemma gw_rate (e : Event) (i j : Fin 3) : rate (gw k q d X) e i j = cw q d (deriv fun t => X t i j) e := by
  have b : ∀ (l : Fin 4) (n : Fin 3), D l (fun z => (gw k q d X).b z n) e = 0 := fun l n => (HasD.const 0).v
  unfold rate; rw [b, b, gw_s, ((cw_t (dX hX i j _)).cmul 2).v]; ring
lemma gw_DD (e : Event) (i j a l : Fin 3) : D a.succ (D l.succ fun z => (gw k q d X).s z i j) e = -(q a * q l) * (2 * cw q d (fun t => X t i j) e) := by
  rw [cw_lap isOpen_univ (φ := fun t => 2 * X t i j) (fun t _ => ((hX i j).differentiable (by simp) t).const_mul 2) (fun z _ => (congrFun (gw_s i j) z).trans (by unfold LCC9.cw; ring)) a l e trivial]; unfold LCC9.cw; ring
include hm
lemma gw_smooth : Smooth univ (gw k q d X) where
  a _ _ := contDiffAt_const
  b _ _ := contDiffAt_const
  s _ _ := contDiffAt_pi.2 fun i => contDiffAt_pi.2 fun j => (gw_cd hX i j).contDiffAt
  l _ _ := contDiffAt_const
  u _ _ := contDiffAt_const
  p _ _ := contDiffAt_const
  x _ _ _ := contDiffAt_const
  sym e i j := by show _ * X (e 0) i j = _ * X (e 0) j i; rw [(hm _).1 i j]
  near j t t' _ := ⟨0, fun e _ => by simp [gw]⟩
lemma gw_bent (e : Event) : bent (gw k q d X) e = 0 := by
  obtain ⟨sy, tr, dv⟩ := mem_shapes.1 (hm (e 0))
  unfold bent; simp only [gw_DD hX, LCC9.cw, Fin.sum_univ_three] at tr dv ⊢
  have d0 := dv 0; have d1 := dv 1; have d2 := dv 2
  linear_combination (exp := 1) (-2 * Real.cos (phase q e + d)) * (q 0 * d0 + q 1 * d1 + q 2 * d2) + 2 * Real.cos (phase q e + d) * (q 0 ^ 2 + q 1 ^ 2 + q 2 ^ 2) * tr
lemma gw_ricci (e : Event) (i j : Fin 3) : ricci (gw k q d X) e i j = ‖q‖ ^ 2 * cw q d (fun t => X t i j) e := by
  obtain ⟨sy, tr, dv⟩ := mem_shapes.1 (hm (e 0))
  unfold ricci; simp only [gw_DD hX, LCC9.cw, Fin.sum_univ_three] at tr dv ⊢
  have di := dv i; have dj := dv j
  rw [sy i 0, sy i 1, sy i 2, sy j 0, sy j 1, sy j 2, ← sumsq q, Fin.sum_univ_three]
  linear_combination (exp := 1) (-(q i) * Real.cos (phase q e + d)) * dj - q j * Real.cos (phase q e + d) * di + q i * q j * Real.cos (phase q e + d) * tr
/-- the slices' bending has the shapes of a wave as well -/
lemma dm (t : ℝ) : (∑ i, deriv (fun t => X t i i) t = 0) ∧ ∀ j, ∑ i, q i * deriv (fun t => X t i j) t = 0 := by
  constructor
  · have h := HasDerivAt.fun_sum (u := Finset.univ) fun i _ => dX hX i i t
    have e : (fun t => ∑ i, X t i i) = fun _ => 0 := funext fun t => (hm t).2.1
    rw [e] at h; exact h.unique (hasDerivAt_const _ _)
  · intro j
    have h := HasDerivAt.fun_sum (u := Finset.univ) fun i _ => (dX hX i j t).const_mul (q i)
    have e : (fun t => ∑ i, q i * X t i j) = fun _ => 0 := funext fun t => (hm t).2.2 j
    rw [e] at h; exact h.unique (hasDerivAt_const _ _)
lemma gw_tr (e : Event) : ∑ n, tied 0 k0 (gw k q d X) e n n = 0 := by
  have z : spread (gw k q d X).l e = 0 := Finset.sum_eq_zero fun i _ => (HasD.const 0).v
  have : ∀ n, tied 0 k0 (gw k q d X) e n n = Real.cos (phase q e + d) * deriv (fun t => X t n n) (e 0) := fun n => by
    simp only [tied, z, gw_rate hX, one, zero_mul]; unfold LCC9.cw; simp; ring
  simp only [this, ← Finset.mul_sum, (dm hX hm (e 0)).1, mul_zero]
lemma gw_firm (e : Event) (i j : Fin 3) : firm 0 k0 (gw k q d X) e i j = cw q d (deriv fun t => X t i j) e := by
  have z : spread (gw k q d X).l e = 0 := Finset.sum_eq_zero fun i _ => (HasD.const 0).v
  unfold firm; rw [gw_tr hX hm]; simp only [tied, z, gw_rate hX, one, zero_mul]; simp
lemma gw_obeys (H : ∀ t i j, deriv (deriv fun t => X t i j) t = -((o * ‖q‖) ^ 2 * X t i j)) : Obeys c o 0 b k0 m v univ (gw k q d X) where
  even e _ i := by
    rw [show (fun z => ∑ n, tied 0 k0 (gw k q d X) z n n) = fun _ => 0 from funext fun z => gw_tr hX hm z]; exact (HasD.const 0).v
  clock e _ := by rw [gw_bent hX hm, zero_mul]
  drift e _ j := by
    have p : ∀ i : Fin 3, D i.succ (fun z => firm 0 k0 (gw k q d X) z i j) e = -(q i) * deriv (fun t => X t i j) (e 0) * Real.sin (phase q e + d) := fun i => by
      rw [show (fun z => firm 0 k0 (gw k q d X) z i j) = cw q d (deriv fun t => X t i j) from funext fun z => gw_firm hX hm z i j, (cw_x ((sm' (hX i j)).differentiable (by simp) _) i).v]; unfold LCC9.sw; ring
    simp only [p, ← Finset.sum_mul, neg_mul, Finset.sum_neg_distrib, (dm hX hm (e 0)).2 j]; ring
  shape e _ i j := by
    have a0 : ∀ i j : Fin 4, D i (D j (gw k q d X).a) e = 0 := fun i j => by
      have : D j (gw k q d X).a = fun _ => 0 := funext fun z => (HasD.const 0).v
      rw [this]; exact (HasD.const 0).v
    have l0 : lap (gw k q d X).a e = 0 := Finset.sum_eq_zero fun i _ => a0 _ _
    rw [show (fun z => firm 0 k0 (gw k q d X) z i j) = cw q d (deriv fun t => X t i j) from funext fun z => gw_firm hX hm z i j, (cw_t (sm_d (sm' (hX i j)) _)).v, a0, l0, gw_bent hX hm, gw_ricci hX hm]
    unfold LCC9.cw one; rw [H]; split_ifs <;> ring
  charge e _ := Finset.sum_eq_zero fun i _ => (HasD.const 0).v
  push e _ := by
    have g : grad (gw k q d X).u e = 0 := by ext i; exact (HasD.const 0).v
    rw [g]; simp [gw]
  matter e _ j i := by
    have t : (fun z => thrust (v j) (drag 0 v (gw k q d X) j z) i) = fun _ => 0 := funext fun z => by
      have : drag 0 v (gw k q d X) j z = 0 := by
        have h0 : ∀ i, D 0 (fun z => (gw k q d X).x j z i) z = 0 := fun i => (HasD.const 0).v
        unfold drag; ext i; simp [h0]
      rw [this]; simp [thrust]
    rw [t, (HasD.const 0).v, mul_zero]
end wave

/-! ### sums of ripples -/
section
variable {n : ℕ} {G : Fin n → Rip k}
noncomputable def heap (G : Fin n → Rip k) : Rip k where
  a e := ∑ j, (G j).a e
  b e := ∑ j, (G j).b e
  s e := ∑ j, (G j).s e
  l e := ∑ j, (G j).l e
  u e := ∑ j, (G j).u e
  p e := ∑ j, (G j).p e
  x i e := ∑ j, (G j).x i e
lemma heap_smooth (h : ∀ j, Smooth univ (G j)) : Smooth univ (heap G) where
  a e _ := ContDiffAt.sum (s := Finset.univ) fun j _ => (h j).a e trivial
  b e _ := ContDiffAt.sum (s := Finset.univ) fun j _ => (h j).b e trivial
  s e _ := ContDiffAt.sum (s := Finset.univ) fun j _ => (h j).s e trivial
  l e _ := ContDiffAt.sum (s := Finset.univ) fun j _ => (h j).l e trivial
  u e _ := ContDiffAt.sum (s := Finset.univ) fun j _ => (h j).u e trivial
  p e _ := ContDiffAt.sum (s := Finset.univ) fun j _ => (h j).p e trivial
  x i e _ := ContDiffAt.sum (s := Finset.univ) fun j _ => (h j).x i e trivial
  sym e i j := by simp only [heap, Finset.sum_apply]; exact Finset.sum_congr rfl fun l _ => (h l).sym e i j
  near i t t' ht := by
    choose B hB using fun j => (h j).near i t t' ht
    exact ⟨∑ j, B j, fun e he => (norm_sum_le _ _).trans (Finset.sum_le_sum fun j _ => hB j e he)⟩
variable (h : ∀ j, Smooth univ (G j))
include h
lemma heap_rate (e : Event) (i j : Fin 3) : rate (heap G) e i j = ∑ l, rate (G l) e i j := by
  have a : D 0 (fun z => (heap G).s z i j) e = ∑ l, D 0 (fun z => (G l).s z i j) e := by
    rw [show (fun z => (heap G).s z i j) = fun z => ∑ l, (G l).s z i j by funext z; simp only [heap, Finset.sum_apply]]
    exact congrFun (DS (fun l e => cS (h l) trivial i j) 0) e
  have b : ∀ i j : Fin 3, D i.succ (fun z => (heap G).b z j) e = ∑ l, D i.succ (fun z => (G l).b z j) e := fun i j => by
    rw [show (fun z => (heap G).b z j) = fun z => ∑ l, (G l).b z j by funext z; simp [heap]]
    exact congrFun (DS (fun l e => cB (h l) trivial j) i.succ) e
  unfold rate; rw [a, b, b, ← Finset.sum_div, Finset.sum_sub_distrib, Finset.sum_sub_distrib]
lemma heap_spread (e : Event) : spread (heap G).l e = ∑ l, spread (G l).l e := by
  have p : ∀ i : Fin 3, D i.succ (fun z => (heap G).l z i) e = ∑ j, D i.succ (fun z => (G j).l z i) e := fun i => by
    rw [show (fun z => (heap G).l z i) = fun z => ∑ j, (G j).l z i by funext z; simp [heap]]
    exact congrFun (DS (fun j e => cL (h j) trivial i) i.succ) e
  unfold LCC9.spread; simp only [p]; exact Finset.sum_comm
lemma heap_tied (e : Event) (i j : Fin 3) : tied f k0 (heap G) e i j = ∑ l, tied f k0 (G l) e i j := by
  simp only [tied, heap_rate h, heap_spread h, one_sum, Finset.sum_sub_distrib]; simp only [heap, Finset.mul_sum, Finset.sum_mul]
lemma heap_tr (e : Event) : ∑ n, tied f k0 (heap G) e n n = ∑ l, ∑ n, tied f k0 (G l) e n n := by simp only [heap_tied h]; exact Finset.sum_comm
lemma heap_firm (e : Event) (i j : Fin 3) : firm f k0 (heap G) e i j = ∑ l, firm f k0 (G l) e i j := by
  unfold firm; rw [heap_tied h, heap_tr h, one_sum, Finset.sum_sub_distrib]
lemma heap_DD (e : Event) (i j a l : Fin 3) : D a.succ (D l.succ fun z => (heap G).s z i j) e = ∑ n, D a.succ (D l.succ fun z => (G n).s z i j) e := by
  rw [show (fun z => (heap G).s z i j) = fun z => ∑ l, (G l).s z i j by funext z; simp only [heap, Finset.sum_apply], DS (fun l e => cS (h l) trivial i j)]
  exact congrFun (DS (fun n e => D_cd' (cS (h n) trivial i j) l.succ (by simp)) a.succ) e
lemma heap_bent (e : Event) : bent (heap G) e = ∑ l, bent (G l) e := by
  unfold bent; simp only [heap_DD h, ← Finset.sum_sub_distrib]
  exact (Finset.sum_congr rfl fun i _ => Finset.sum_comm).trans Finset.sum_comm
lemma heap_ricci (e : Event) (i j : Fin 3) : ricci (heap G) e i j = ∑ l, ricci (G l) e i j := by
  unfold ricci; simp only [heap_DD h, ← Finset.sum_div, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
  rw [Finset.sum_comm]
omit h in
lemma heap_D (H : Rip k → Event → ℝ) (hH : ∀ l e, ContDiffAt ℝ ∞ (H (G l)) e) (hs : ∀ e, H (heap G) e = ∑ l, H (G l) e) (d : Fin 4) (e : Event) : D d (H (heap G)) e = ∑ l, D d (H (G l)) e := by
  rw [show H (heap G) = fun z => ∑ l, H (G l) z from funext hs]; exact congrFun (DS (fun l e => hH l e) d) e
lemma heap_grad (e : Event) : grad (heap G).u e = ∑ j, grad (G j).u e := by
  ext i; simp only [LCC9.grad, WithLp.ofLp_sum, Finset.sum_apply]
  exact congrFun (DS (fun j e => (h j).u e trivial) i.succ) e
lemma heap_drag (j : Fin k) (e : Event) : drag f v (heap G) j e = ∑ l, drag f v (G l) j e := by
  have s : ∀ i, D 0 (fun z => (heap G).x j z i) e = ∑ l, D 0 (fun z => (G l).x j z i) e := fun i => by
    rw [show (fun z => (heap G).x j z i) = fun z => ∑ l, (G l).x j z i by funext z; simp [heap]]
    exact congrFun (DS (fun l e => cX (h l) trivial j i) 0) e
  ext i; simp only [drag, s, PiLp.sub_apply, PiLp.smul_apply, smul_eq_mul, WithLp.ofLp_sum, Finset.sum_apply, Finset.sum_sub_distrib]
  simp only [heap, Finset.mul_sum, Finset.sum_mul]
omit h in
lemma thrust_sum {N : ℕ} (v : Space) (u : Fin N → Space) : thrust v (∑ l, u l) = ∑ l, thrust v (u l) := by
  unfold thrust; rw [← Finset.smul_sum, Finset.sum_add_distrib, inner_sum, Finset.smul_sum, Finset.sum_smul]
omit h in
lemma bar_sum {N : ℕ} (k0 : Shape) (A : Fin N → Shape) : bar k0 (fun i j => ∑ l, A l i j) = ∑ l, bar k0 (A l) := by
  unfold bar; simp only [Finset.sum_sub_distrib, Finset.mul_sum]
  congr 1
  · exact (Finset.sum_congr rfl fun i _ => Finset.sum_comm).trans Finset.sum_comm
  · exact Finset.sum_comm
lemma heap_obeys (O : ∀ j, Obeys c o f b k0 m v univ (G j)) : Obeys c o f b k0 m v univ (heap G) where
  even e _ i := by
    rw [heap_D (fun G z => ∑ n, tied f k0 G z n n) (fun l e => ctt (h l) trivial) (heap_tr h) i.succ e]
    exact Finset.sum_eq_zero fun l _ => (O l).even e trivial i
  clock e _ := by
    have bb : bar k0 (tied f k0 (heap G) e) = ∑ l, bar k0 (tied f k0 (G l) e) := by rw [show tied f k0 (heap G) e = fun i j => ∑ l, tied f k0 (G l) e i j from funext fun i => funext fun j => heap_tied h e i j]; exact bar_sum _ _
    have mm : ∑ j, m j * ⟪v j, thrust (v j) (drag f v (heap G) j e)⟫ = ∑ l, ∑ j, m j * ⟪v j, thrust (v j) (drag f v (G l) j e)⟫ := by
      rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun j _ => by rw [heap_drag h, thrust_sum, inner_sum, Finset.mul_sum]
    have pp : ⟪(heap G).p e, b⟫ = ∑ l, ⟪(G l).p e, b⟫ := by simp only [heap, sum_inner]
    rw [heap_bent h, bb, mm, pp, Finset.sum_congr rfl fun l _ => (O l).clock e trivial, ← Finset.mul_sum, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, Finset.sum_add_distrib]
  drift e _ j := by
    simp only [fun i : Fin 3 => heap_D (fun G z => firm f k0 G z i j) (fun l e => cf (h l) trivial i j) (fun e => heap_firm h e i j) i.succ e]
    rw [Finset.sum_comm]; exact Finset.sum_eq_zero fun l _ => (O l).drift e trivial j
  shape e _ i j := by
    have a1 : ∀ i j : Fin 3, D i.succ (D j.succ (heap G).a) e = ∑ l, D i.succ (D j.succ (G l).a) e := fun i j => by
      show D i.succ (D j.succ fun z => ∑ l, (G l).a z) e = _
      rw [DS fun l e => (h l).a e trivial]; exact congrFun (DS (fun l e => D_cd' ((h l).a e trivial) j.succ (by simp)) i.succ) e
    have a2 : lap (heap G).a e = ∑ l, lap (G l).a e := by
      have : ∀ g : Event → ℝ, lap g e = ∑ i : Fin 3, D i.succ (D i.succ g) e := fun _ => rfl
      simp only [this, a1]; exact Finset.sum_comm
    rw [heap_D (fun G z => firm f k0 G z i j) (fun l e => cf (h l) trivial i j) (fun e => heap_firm h e i j) 0 e, a1, a2, heap_ricci h, heap_bent h, Finset.sum_div, one_sum, one_sum, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib, Finset.mul_sum, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun l _ => (O l).shape e trivial i j
  charge e _ := by
    have p : ∀ i : Fin 3, D i.succ (fun z => (heap G).p z i) e = ∑ j, D i.succ (fun z => (G j).p z i) e := fun i => by
      rw [show (fun z => (heap G).p z i) = fun z => ∑ j, (G j).p z i by funext z; simp [heap]]
      exact congrFun (DS (fun j e => cP (h j) trivial i) i.succ) e
    unfold LCC9.spread; simp only [p]; rw [Finset.sum_comm]; exact Finset.sum_eq_zero fun j _ => (O j).charge e trivial
  push e _ := by
    rw [heap_grad h, Finset.sum_congr rfl fun j _ => (O j).push e trivial]
    simp only [heap, sum_inner, Finset.sum_add_distrib, ← Finset.sum_smul, ← Finset.smul_sum, Finset.sum_sub_distrib, Finset.mul_sum]
  matter e _ j i := by
    have cth : ∀ l e, ContDiffAt ℝ ∞ (fun z => thrust (v j) (drag f v (G l) j z) i) e := fun l e => by
      have dg : ∀ n, ContDiffAt ℝ ∞ (fun z => drag f v (G l) j z n) e := fun n => (D_cd' (cX (h l) trivial j n) 0 (by simp)).sub ((contDiffAt_const.mul ((h l).a e trivial)).mul contDiffAt_const)
      simp only [thrust_i]
      exact contDiffAt_const.mul ((contDiffAt_const.mul (dg i)).add ((ContDiffAt.sum fun n _ => contDiffAt_const.mul (dg n)).mul contDiffAt_const))
    rw [heap_D (fun G z => thrust (v j) (drag f v G j z) i) cth (fun e => by rw [heap_drag h, thrust_sum]; simp) 0 e, Finset.mul_sum]
    exact Finset.sum_eq_zero fun l _ => (O l).matter e trivial j i
end

lemma gw_glue (hX : ∃ n : Fin 3 → ℤ, ∀ i, q i * L = 2 * Real.pi * n i) : Glued L fun e : Event => Real.cos (phase q e + d) := fun e i => by
  obtain ⟨n, hn⟩ := hX
  have p : phase q (e + L • Pi.single i.succ 1) = phase q e + n i * (2 * Real.pi) := by
    have : phase q (e + L • Pi.single i.succ 1) = phase q e + q i * L := by
      unfold LCC9.phase; simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, Fin.sum_univ_three]
      fin_cases i <;> simp <;> ring
    rw [this, hn]; ring
  simp only [p]; rw [add_right_comm]; exact Real.cos_add_int_mul_two_pi _ _

/-- the heights: a start A and a speed B of the slices' bending -/
noncomputable def hts (w : ℝ) (A B : Shape) (t : ℝ) : Shape := fun i j => tone w (-(B i j / w ^ 2)) (A i j) t
lemma hts_cd (w : ℝ) (A B : Shape) (i j : Fin 3) : ContDiff ℝ ∞ fun t => hts w A B t i j := tone_cd _ _ _
lemma hts_mem {w : ℝ} {A B : Shape} (hA : A ∈ shapes q) (hB : B ∈ shapes q) (t : ℝ) : hts w A B t ∈ shapes q := by
  have : hts w A B t = (-(Real.cos (w * t) / w ^ 2)) • B + (Real.sin (w * t) / w) • A := by funext i j; simp only [hts, LCC9.tone, Pi.add_apply, Pi.smul_apply, smul_eq_mul]; ring
  rw [this]; exact Submodule.add_mem _ (Submodule.smul_mem _ _ hB) (Submodule.smul_mem _ _ hA)

theorem s6 : S6 := by
  refine ⟨two_shapes, fun k c o f L b k0 m v J G q d A hD _ _ hof hL _ oJ hc S F O hq h => only hof hL oJ hc hD S F O hq h, fun k c o L b k0 m v n q d A B ho hs => ?_⟩
  let w : Fin n → ℝ := fun j => o * ‖q j‖
  have w0 : ∀ j, 0 < w j := fun j => mul_pos ho (norm_pos_iff.2 (hs j).1)
  let G : Fin n → Rip k := fun j => gw k (q j) (d j) (hts (w j) (A j) (B j))
  have hX := fun (j : Fin n) => hts_cd (w j) (A j) (B j)
  have hm := fun (j : Fin n) => hts_mem (w := w j) (hs j).2.1 (hs j).2.2
  have s : ∀ j, Smooth univ (G j) := fun j => gw_smooth (hX j) (hm j)
  have O : ∀ j, Obeys c o 0 b k0 m v univ (G j) := fun j => gw_obeys (hX j) (hm j) fun t i l => tone_dd (w0 j).ne' _ _ _
  have d1 : ∀ j i l t, deriv (fun t => hts (w j) (A j) (B j) t i l) t = tone (w j) (A j i l) (B j i l) t := fun j i l t => by
    show deriv (tone (w j) (-(B j i l / w j ^ 2)) (A j i l)) t = _
    rw [tone_d (w0 j).ne']; congr 1; have := (w0 j).ne'; field_simp
  have rt : ∀ j i l, (fun z => rate (G j) z i l) = cw (q j) (d j) (tone (w j) (A j i l) (B j i l)) := fun j i l => funext fun z => by rw [gw_rate (hX j)]; unfold LCC9.cw; rw [d1]
  refine ⟨heap G, heap_smooth s, heap_obeys s O, fun e e0 => ⟨?_, fun i i' => ?_⟩, fun hp => ?_, ?_⟩
  · funext i l
    rw [heap_rate s]; simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul]
    exact Finset.sum_congr rfl fun j _ => by rw [congrFun (rt j i l) e]; simp [LCC9.cw, LCC9.tone, e0, mul_comm]
  · rw [heap_D (fun G z => rate G z i i') (fun l e => cr (s l) trivial i i') (fun e => heap_rate s e i i') 0 e]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [rt j i i', (cw_t (sm_d (tone_cd _ _ _) _)).v, LCC9.cw, tone_d (w0 j).ne', e0]; simp [LCC9.tone, mul_comm]
  · have g : ∀ j, Glued L fun e : Event => Real.cos (phase (q j) e + d j) := fun j => gw_glue ⟨fun i => (hp j i).choose, fun i => (hp j i).choose_spec⟩
    have z0 : ∀ {E : Type} [AddCommMonoid E], Glued L fun _ : Event => (∑ _j : Fin n, (0 : E)) := fun {E} _ _ _ => rfl
    refine ⟨z0, z0, fun e i => ?_, z0, z0, z0, fun t _ => ?_⟩
    · show ∑ j, (2 * Real.cos (phase (q j) (e + L • Pi.single i.succ 1) + d j)) • hts (w j) (A j) (B j) ((e + L • Pi.single i.succ 1 : Event) 0) = ∑ j, (2 * Real.cos (phase (q j) e + d j)) • hts (w j) (A j) (B j) (e 0)
      refine Finset.sum_congr rfl fun j _ => ?_
      have := g j e i; simp only at this; rw [this]; simp [(Fin.succ_ne_zero i).symm]
    · show ∫ x in cube L, ∑ _j : Fin n, (0 : ℝ) = 0; simp
  · let T : Fin n → ℝ := fun j => 2 * ∑ i, ∑ l, √((-(B j i l / w j ^ 2)) ^ 2 + (A j i l / w j) ^ 2)
    have T0 : ∀ j, 0 ≤ T j := fun j => by positivity
    have ST : 0 ≤ ∑ j, T j := Finset.sum_nonneg fun j _ => T0 j
    refine ⟨∑ j, T j, fun e => ⟨?_, ?_, ?_, ?_, ?_, ?_, fun j => ?_⟩⟩
    · show |∑ _j : Fin n, (0 : ℝ)| ≤ _; simpa using ST
    · show ‖∑ _j : Fin n, (0 : Space)‖ ≤ _; simpa using ST
    · show ‖∑ j, (G j).s e‖ ≤ _
      refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun j _ => ?_)
      refine (pi_norm_le_iff_of_nonneg (T0 j)).2 fun i => (pi_norm_le_iff_of_nonneg (T0 j)).2 fun l => ?_
      show |2 * Real.cos (phase (q j) e + d j) * tone (w j) (-(B j i l / w j ^ 2)) (A j i l) (e 0)| ≤ _
      have t1 := tone_le (w j) (-(B j i l / w j ^ 2)) (A j i l) (e 0)
      have c1 := Real.abs_cos_le_one (phase (q j) e + d j)
      have t2 : √((-(B j i l / w j ^ 2)) ^ 2 + (A j i l / w j) ^ 2) ≤ ∑ i, ∑ l, √((-(B j i l / w j ^ 2)) ^ 2 + (A j i l / w j) ^ 2) :=
        (Finset.single_le_sum (f := fun l => √((-(B j i l / w j ^ 2)) ^ 2 + (A j i l / w j) ^ 2)) (fun _ _ => Real.sqrt_nonneg _) (Finset.mem_univ l)).trans
          (Finset.single_le_sum (f := fun i => ∑ l, √((-(B j i l / w j ^ 2)) ^ 2 + (A j i l / w j) ^ 2)) (fun _ _ => Finset.sum_nonneg fun _ _ => Real.sqrt_nonneg _) (Finset.mem_univ i))
      rw [abs_mul, abs_mul, abs_two]
      have p := mul_le_mul c1 (t1.trans t2) (abs_nonneg _) zero_le_one
      show _ ≤ 2 * _; rw [mul_assoc]; linarith
    · show ‖∑ _j : Fin n, (0 : Space)‖ ≤ _; simpa using ST
    · show |∑ _j : Fin n, (0 : ℝ)| ≤ _; simpa using ST
    · show ‖∑ _j : Fin n, (0 : Space)‖ ≤ _; simpa using ST
    · show ‖∑ _j : Fin n, (0 : Space)‖ ≤ _; simpa using ST
end LCC11
