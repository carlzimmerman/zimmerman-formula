import LCC15_First
/-! DEFECTS: by how much a family fails the energy's and the clock's equation. Two families near each other fail them nearly alike. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13

section tu
variable {ι α : Type*} {l : Filter ι} {e e' : ι → ℝ} {A : ℝ} {f g f' g' : ι → ℝ → ℝ}
/-- bounded, and near each other in the sum round the circle -/
structure Tu (A : ℝ) (l : Filter ι) (e : ι → ℝ) (f g : ι → ℝ → ℝ) : Prop where
  bl : Bd l f
  br : Bd l g
  cf : ∀ i, Continuous (f i)
  cg : ∀ i, Continuous (g i)
  d : O1 A l e fun i x => f i x - g i x
lemma Tu.of (hA : 0 ≤ A) (h : Tw l e f g) (cf : ∀ i, Continuous (f i)) (cg : ∀ i, Continuous (g i)) : Tu A l e f g := ⟨h.bl, h.br, cf, cg, h.d.o1 hA⟩
lemma Tu.trans (h : Tu A l e f g) (k : On l e' e) : Tu A l e' f g := ⟨h.bl, h.br, h.cf, h.cg, h.d.trans k⟩
lemma Tu.mul (hA : 0 ≤ A) (h : Tu A l e f g) (h' : Tu A l e f' g') : Tu A l e (fun i x => f i x * f' i x) fun i x => g i x * g' i x where
  bl := h.bl.mul h'.bl
  br := h.br.mul h'.br
  cf i := (h.cf i).mul (h'.cf i)
  cg i := (h.cg i).mul (h'.cg i)
  d := by
    have a := O1.bd_mul hA h.cf (fun i => (h'.cf i).sub (h'.cg i)) h.bl h'.d
    have b := O1.bd_mul hA h'.cg (fun i => (h.cf i).sub (h.cg i)) h'.br h.d
    exact (O1.add hA (fun i => (h.cf i).mul ((h'.cf i).sub (h'.cg i))) (fun i => (h'.cg i).mul ((h.cf i).sub (h.cg i))) a b).congr fun i x => by simp only [Pi.mul_apply, Pi.sub_apply]; ring
lemma Tu.add (hA : 0 ≤ A) (h : Tu A l e f g) (h' : Tu A l e f' g') : Tu A l e (fun i x => f i x + f' i x) fun i x => g i x + g' i x where
  bl := h.bl.add h'.bl
  br := h.br.add h'.br
  cf i := (h.cf i).add (h'.cf i)
  cg i := (h.cg i).add (h'.cg i)
  d := (O1.add hA (fun i => (h.cf i).sub (h.cg i)) (fun i => (h'.cf i).sub (h'.cg i)) h.d h'.d).congr fun i x => by simp only [Pi.sub_apply]; ring
lemma Tu.sub (hA : 0 ≤ A) (h : Tu A l e f g) (h' : Tu A l e f' g') : Tu A l e (fun i x => f i x - f' i x) fun i x => g i x - g' i x where
  bl := h.bl.sub h'.bl
  br := h.br.sub h'.br
  cf i := (h.cf i).sub (h'.cf i)
  cg i := (h.cg i).sub (h'.cg i)
  d := (O1.add hA (fun i => (h.cf i).sub (h.cg i)) (fun i => ((h'.cf i).sub (h'.cg i)).neg) h.d h'.d.neg).congr fun i x => by simp only [Pi.sub_apply, Pi.neg_apply]; ring
/-- places that move a little -/
lemma Tw.at2 {X1 X2 : ι → α → ℝ} (h : Tw l e f g) (L : Lp l g) (hX : Od l e fun i q => X2 i q - X1 i q) : Tw l e (fun i q => f i (X2 i q)) fun i q => g i (X1 i q) where
  bl := h.bl.at X2
  br := h.br.at X1
  d := by
    have a : Od l e fun i q => g i (X2 i q) - g i (X1 i q) := by
      obtain ⟨C, C0, hX⟩ := hX; obtain ⟨K, K0, L⟩ := L
      refine ⟨K * C, by positivity, ?_⟩
      filter_upwards [hX, L] with i a b q
      exact (b _ _).trans ((mul_le_mul_of_nonneg_left (a q) K0).trans_eq (by ring))
    exact ((h.d.at X2).add a).congr fun i q => by ring
lemma Tw.rt {f g : ι → α → ℝ} (h : Tw l e f g) : Tw l e (fun i x => √(1 + f i x ^ 2)) fun i x => √(1 + g i x ^ 2) := h.map (F := fun x => √(1 + x ^ 2)) fun R => ⟨1, zero_le_one, fun x y _ _ => by
  have a : 0 < √(1 + x ^ 2) := by positivity
  have b : 0 < √(1 + y ^ 2) := by positivity
  have a2 : √(1 + x ^ 2) ^ 2 = 1 + x ^ 2 := Real.sq_sqrt (by positivity)
  have b2 : √(1 + y ^ 2) ^ 2 = 1 + y ^ 2 := Real.sq_sqrt (by positivity)
  have ax : |x| ≤ √(1 + x ^ 2) := Real.abs_le_sqrt (by linarith)
  have by' : |y| ≤ √(1 + y ^ 2) := Real.abs_le_sqrt (by linarith)
  have e : (√(1 + x ^ 2) - √(1 + y ^ 2)) * (√(1 + x ^ 2) + √(1 + y ^ 2)) = (x - y) * (x + y) := by linear_combination a2 - b2
  have s : 0 < √(1 + x ^ 2) + √(1 + y ^ 2) := by positivity
  have := congrArg abs e
  rw [abs_mul, abs_mul, abs_of_pos s] at this
  have t : |x + y| ≤ √(1 + x ^ 2) + √(1 + y ^ 2) := (abs_add_le _ _).trans (add_le_add ax by')
  rw [one_mul]
  refine le_of_mul_le_mul_right (this.le.trans (mul_le_mul_of_nonneg_left t (abs_nonneg _))) s⟩
end tu

section mat
variable {ι : Type*} {l : Filter ι} {e : ι → ℝ} {A : ℝ} {k : ℕ} {m : Fin k → ℝ → ℝ}
lemma Mat_sub (mc : ∀ j, Continuous (m j)) {R1 R2 X : Fin k → ℝ → ℝ} (c1 : ∀ j, Continuous (R1 j)) (c2 : ∀ j, Continuous (R2 j)) (cX : ∀ j, Continuous (X j)) {φ : ℝ → ℝ} (cφ : Continuous φ) :
    Mat A m (fun j q => R2 j q - R1 j q) X φ = Mat A m R2 X φ - Mat A m R1 X φ := by
  unfold Mat
  rw [← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun j _ => ?_
  have := mc j; have := c1 j; have := c2 j; have := cX j
  rw [← Rd_sub (by fun_prop) (by fun_prop)]; exact Rd_congr fun q => by ring
/-- weights and places near each other -/
lemma Wk.mat2 (hA : 0 ≤ A) (m0 : ∀ j q, 0 ≤ m j q) (mc : ∀ j, Continuous (m j)) {R1 R2 X1 X2 : ι → Fin k → ℝ → ℝ} (r1 : ∀ i j, Continuous (R1 i j)) (r2 : ∀ i j, Continuous (R2 i j)) (c1 : ∀ i j, Continuous (X1 i j)) (c2 : ∀ i j, Continuous (X2 i j))
    (hR : Tw l e (fun i (p : Bit m) => R2 i p.1.1 p.1.2) fun i p => R1 i p.1.1 p.1.2) (hX : Od l e fun i (p : Bit m) => X2 i p.1.1 p.1.2 - X1 i p.1.1 p.1.2)
    (dens : ∃ C, 0 ≤ C ∧ ∀ᶠ i in l, ∀ φ φ', Tst A φ φ' → (∀ x, 0 ≤ φ x) → ∑ j, Rd A (fun q => m j q * φ (X1 i j q)) ≤ C * Rd A φ) :
    Wk A l e fun i φ _ => Mat A m (R2 i) (X2 i) φ - Mat A m (R1 i) (X1 i) φ :=
  ((Wk.mat hA m0 mc (R := fun i j q => R2 i j q - R1 i j q) (X := X2) hR.d).add (.move hA m0 mc r1 c1 c2 hR.br hX dens)).congr fun i φ φ' T => by
    rw [Mat_sub mc (r1 i) (r2 i) (c2 i) T.cont]; ring
end mat

namespace Fm
variable {ι : Type*} {k : ℕ}
/-- the families are smooth enough to be summed -/
structure Cts (F : Fm ι k) : Prop where
  r : ∀ i, Continuous (F.r i)
  r0 : ∀ i x, 0 < F.r i x
  B : ∀ i, Continuous (F.B i)
  B' : ∀ i, Continuous (F.B' i)
  N : ∀ i, Continuous (F.N i)
  N' : ∀ i, Continuous (F.N' i)
  Q : ∀ i, Continuous (F.Q i)
  P : ∀ i, Continuous (F.P i)
  Y : ∀ i, Continuous (F.Y i)
  th0 : ∀ i, 0 < F.th i
  X : ∀ i j, Continuous (F.X i j)
  w : ∀ i j, Continuous (F.w i j)
lemma Eqs.cts {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {F : Fm ι k} (E : F.Eqs A c m h) : F.Cts := ⟨E.cr, E.r0, E.cB, E.cB', E.cN, E.cN', E.cQ, E.cP, E.cY, E.th0, E.cX, E.cw⟩
namespace Cts
variable {F : Fm ι k} (E : F.Cts) (c : Par)
include E
lemma b (i : ι) : Continuous (F.b i) := (E.B i).rexp
lemma v (i : ι) : Continuous (F.v i) := (E.r i).mul ((E.b i).pow 3)
lemma v0 (i : ι) (x : ℝ) : 0 < F.v i x := mul_pos (E.r0 i x) (pow_pos (F.b0 i x) 3)
lemma p (i : ι) : Continuous (F.p i) := (E.P i).div₀ ((E.b i).pow 2) fun x => (pow_pos (F.b0 i x) 2).ne'
lemma g (i : ι) : Continuous (F.g c i) := (gs_cont c (E.th0 i)).comp (E.p i)
lemma W (i : ι) : Continuous (F.W c i) := (Ws_cont c (E.th0 i)).comp (E.p i)
lemma H (i : ι) : Continuous (F.H c i) := ((E.g c i).mul (E.p i)).sub (E.W c i)
lemma ga (i : ι) (j : Fin k) : Continuous (F.ga i j) := (continuous_const.add (((E.w i j).pow 2).div₀ (((E.b i).comp (E.X i j)).pow 2) fun _ => (pow_pos (F.b0 i _) 2).ne')).sqrt
lemma br (i : ι) : Continuous fun x => F.b i x / F.r i x := (E.b i).div₀ (E.r i) fun x => (E.r0 i x).ne'
end Cts
/-! ### defects -/
/-- the energy's equation, left less right -/
noncomputable def en (A : ℝ) (c : Par) (m : Fin k → ℝ → ℝ) (F : Fm ι k) (i : ι) (φ φ' : ℝ → ℝ) : ℝ :=
  Rd A (fun x => F.b i x / F.r i x * (4 * φ' x * F.B' i x + 2 * φ x * F.B' i x ^ 2))
    - Rd A (fun x => F.r i x * φ x * (6 * F.Q i x ^ 2 / F.b i x ^ 3 - 2 * F.ka i * F.b i x ^ 3 + 16 * Real.pi * c.G * F.b i x ^ 3 * F.W c i x)) - 16 * Real.pi * c.G * Mat A m (F.ga i) (F.X i) φ
/-- the clock's equation, left less right -/
noncomputable def cl (A : ℝ) (c : Par) (m : Fin k → ℝ → ℝ) (F : Fm ι k) (i : ι) (φ φ' : ℝ → ℝ) : ℝ :=
  -2 * Rd A (fun x => F.b i x / F.r i x * F.N' i x * φ' x)
    - Rd A (fun x => F.v i x * φ x * (2 * F.N i x * (F.ka i + 6 * F.Q i x ^ 2 / F.b i x ^ 6) - F.c1 i + 24 * Real.pi * c.G * F.nu i * F.Y i x + 16 * Real.pi * c.G * F.N i x * F.H c i x))
    - 8 * Real.pi * c.G * Mat A m (fun j q => (2 * F.ga i j q - 1 / F.ga i j q) * F.N i (F.X i j q)) (F.X i) φ
/-- what the energy's equation asks of a test itself -/
noncomputable def den (c : Par) (F : Fm ι k) (i : ι) (x : ℝ) : ℝ := 2 * (F.b i x / F.r i x * (F.B' i x * F.B' i x)) - F.r i x * ((6 * F.Q i x ^ 2 / F.b i x ^ 3 - 2 * F.ka i * F.b i x ^ 3) + 16 * Real.pi * c.G * (F.b i x ^ 3 * F.W c i x))
/-- what the clock's equation asks of a test itself, the rate, the potential and c1 those of F -/
noncomputable def dec (c : Par) (F G : Fm ι k) (i : ι) (x : ℝ) : ℝ := G.v i x * ((2 * F.N i x * (G.ka i + 6 * G.Q i x ^ 2 / G.b i x ^ 6) - F.c1 i + 24 * Real.pi * c.G * G.nu i * F.Y i x) + 16 * Real.pi * c.G * F.N i x * G.H c i x)
section zero
variable {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {F : Fm ι k} (E : F.Eqs A c m h)
include E
lemma Eqs.en0 (i : ι) {φ φ' : ℝ → ℝ} (T : Tst A φ φ') : F.en A c m i φ φ' = 0 := by unfold en Mat; rw [E.energy i φ φ' T]; ring
lemma Eqs.cl0 (i : ι) {φ φ' : ℝ → ℝ} (T : Tst A φ φ') : F.cl A c m i φ φ' = 0 := by unfold cl Mat; rw [E.clock i φ φ' T]; simp only [mul_assoc]; ring
end zero

variable {l : Filter ι} {e : ι → ℝ} {A : ℝ} {c : Par} {m : Fin k → ℝ → ℝ} {F G : Fm ι k}
/-- two families near each other in what the two equations take as given -/
structure Nr (A : ℝ) (m : Fin k → ℝ → ℝ) (l : Filter ι) (e : ι → ℝ) (F G : Fm ι k) : Prop where
  cF : F.Cts
  cG : G.Cts
  r : Tw l e F.r G.r
  b : Tw l e F.b G.b
  Q : Tw l e F.Q G.Q
  ka : Tw l e (fun i (_ : ℝ) => F.ka i) fun i _ => G.ka i
  lr : Lo l F.r
  lr' : Lo l G.r
  lb : Lo l F.b
  lb' : Lo l G.b
  X : Od l e fun i (p : Bit m) => F.X i p.1.1 p.1.2 - G.X i p.1.1 p.1.2
  w : Tw l e (fun i (p : Bit m) => F.w i p.1.1 p.1.2) fun i p => G.w i p.1.1 p.1.2
  lpb : Lp l G.b
  dens : ∃ R, 0 ≤ R ∧ ∀ᶠ i in l, ∀ φ φ', Tst A φ φ' → (∀ x, 0 ≤ φ x) → ∑ j, Rd A (fun q => m j q * φ (G.X i j q)) ≤ R * Rd A φ
section near
variable (hA : 0 ≤ A) (m0 : ∀ j q, 0 ≤ m j q) (mc : ∀ j, Continuous (m j)) (h : Nr A m l e F G)
include h in
lemma Nr.ga : Tw l e (fun i (p : Bit m) => F.ga i p.1.1 p.1.2) fun i p => G.ga i p.1.1 p.1.2 := by
  have a := h.b.at2 h.lpb h.X
  have b := (h.w.div a (h.lb.at _) (h.lb'.at _)).rt
  simp only [div_pow] at b; exact b
lemma ga_lo (F : Fm ι k) : Lo l fun i (p : Bit m) => F.ga i p.1.1 p.1.2 := ⟨1, one_pos, .of_forall fun i _ => F.ga1 i _ _⟩
include hA m0 mc h
/-- ENERGY -/
theorem en_near (hB : Tu A l e F.B' G.B') (hW : Tu A l e (F.W c) (G.W c)) :
    Wk A l e fun i φ φ' => F.en A c m i φ φ' - G.en A c m i φ φ' - Rd A fun x => (4 * (F.b i x / F.r i x * F.B' i x) - 4 * (G.b i x / G.r i x * G.B' i x)) * φ' x := by
  have cF := h.cF; have cG := h.cG
  have M := Wk.mat2 hA m0 mc (R1 := G.ga) (R2 := F.ga) cG.ga cF.ga cG.X cF.X h.ga h.X h.dens
  have br : Tw l e (fun i x => F.b i x / F.r i x) fun i x => G.b i x / G.r i x := h.b.div h.r h.lr h.lr'
  have t1 : Tu A l e (fun i x => F.b i x / F.r i x * (F.B' i x * F.B' i x)) fun i x => G.b i x / G.r i x * (G.B' i x * G.B' i x) := .mul hA (.of hA br cF.br cG.br) (hB.mul hA hB)
  have tr := Tu.of hA h.r cF.r cG.r
  have tq : Tw l e (fun i x => 6 * F.Q i x ^ 2 / F.b i x ^ 3 - 2 * F.ka i * F.b i x ^ 3) fun i x => 6 * G.Q i x ^ 2 / G.b i x ^ 3 - 2 * G.ka i * G.b i x ^ 3 :=
    (((Tw.const 6).mul (h.Q.pow 2)).div (h.b.pow 3) (h.lb.pow 3) (h.lb'.pow 3)).sub (((Tw.const 2).mul h.ka).mul (h.b.pow 3))
  have cq : ∀ {F : Fm ι k}, F.Cts → ∀ i, Continuous fun x => 6 * F.Q i x ^ 2 / F.b i x ^ 3 - 2 * F.ka i * F.b i x ^ 3 := fun {F} cF i => by
    have := cF.b i; have := cF.Q i
    exact ((continuous_const.mul (this.pow 2)).div₀ ((cF.b i).pow 3) fun x => (pow_pos (F.b0 i x) 3).ne').sub (continuous_const.mul ((cF.b i).pow 3))
  have tb3 := Tu.of hA (h.b.pow 3) (fun i => (cF.b i).pow 3) fun i => (cG.b i).pow 3
  have t2 := tr.mul hA ((Tu.of hA tq (cq cF) (cq cG)).add hA ((Tu.of hA (Tw.const (16 * Real.pi * c.G)) (fun _ => continuous_const) fun _ => continuous_const).mul hA (tb3.mul hA hW)))
  have t3 : Tu A l e (F.den c) (G.den c) := ((Tu.of hA (Tw.const 2) (fun _ => continuous_const) fun _ => continuous_const).mul hA t1).sub hA t2
  have L := Wk.lin (A := A) hA (G := fun _ _ => 0) (fun i => (t3.cf i).sub (t3.cg i)) (fun _ => continuous_const) t3.d .zero
  obtain ⟨C, C0, M⟩ := M
  have M' : Wk A l e fun i φ _ => 16 * Real.pi * c.G * (Mat A m (F.ga i) (F.X i) φ - Mat A m (G.ga i) (G.X i) φ) := ⟨|16 * Real.pi * c.G| * C, by positivity, M.mono fun i hi φ φ' M T S => by
    rw [abs_mul]; exact (mul_le_mul_of_nonneg_left (hi φ φ' M T S) (abs_nonneg _)).trans_eq (by ring)⟩
  refine (L.sub M').congr fun i φ φ' T => ?_
  have cφ := T.cont; have c' := T.c
  have e1 : ∀ {F : Fm ι k}, F.Cts → Continuous (F.den c i) → F.en A c m i φ φ' = Rd A (fun x => F.den c i x * φ x) + Rd A (fun x => 4 * (F.b i x / F.r i x * F.B' i x) * φ' x) - 16 * Real.pi * c.G * Mat A m (F.ga i) (F.X i) φ := fun {F} cF cd => by
    have a1 := cF.br i; have a3 := cF.B' i; have a5 := cF.r i; have a7 := cq cF i; have a9 := cF.b i; have a11 := cF.W c i
    have k1 : Continuous fun x => F.r i x * φ x * (6 * F.Q i x ^ 2 / F.b i x ^ 3 - 2 * F.ka i * F.b i x ^ 3 + 16 * Real.pi * c.G * F.b i x ^ 3 * F.W c i x) := (a5.mul cφ).mul (a7.add (by fun_prop))
    unfold en
    rw [← Rd_sub (by fun_prop) k1, ← Rd_add (by fun_prop) (by fun_prop)]
    congr 1
    exact Rd_congr fun x => by unfold den; ring
  have a1 := cF.br i; have a2 := cG.br i; have a3 := cF.B' i; have a4 := cG.B' i; have a5 := t3.cf i; have a6 := t3.cg i
  have s1 : Rd A (fun x => (4 * (F.b i x / F.r i x * F.B' i x) - 4 * (G.b i x / G.r i x * G.B' i x)) * φ' x) = Rd A (fun x => 4 * (F.b i x / F.r i x * F.B' i x) * φ' x) - Rd A fun x => 4 * (G.b i x / G.r i x * G.B' i x) * φ' x := by
    rw [← Rd_sub (by fun_prop) (by fun_prop)]; exact Rd_congr fun x => by ring
  have s2 : Lin A (F.den c i - G.den c i) (fun _ => 0) φ φ' = Rd A (fun x => F.den c i x * φ x) - Rd A fun x => G.den c i x * φ x := by
    rw [← Rd_sub (by fun_prop) (by fun_prop)]; exact Rd_congr fun x => by simp only [Pi.sub_apply]; ring
  rw [e1 cF a5, e1 cG a6, s1, s2]; ring
/-- CLOCK: the same rate, the same potential, the same c1 -/
theorem cl_near (hn : Tw l e (fun i (_ : ℝ) => F.nu i) fun i _ => G.nu i) (hH : Tu A l e (F.H c) (G.H c)) (bN : Bd l F.N) (bN' : Bd l F.N') (lN : Lp l F.N) (bY : Bd l F.Y) (bc : Bd l fun i (_ : ℝ) => F.c1 i)
    (eN : G.N = F.N) (eN' : G.N' = F.N') (eY : G.Y = F.Y) (ec : G.c1 = F.c1) : Wk A l e fun i φ φ' => F.cl A c m i φ φ' - G.cl A c m i φ φ' := by
  have cF := h.cF; have cG := h.cG
  have gg := h.ga (m := m)
  have qq : Tw l e (fun i (p : Bit m) => (2 * F.ga i p.1.1 p.1.2 - 1 / F.ga i p.1.1 p.1.2) * F.N i (F.X i p.1.1 p.1.2)) fun i p => (2 * G.ga i p.1.1 p.1.2 - 1 / G.ga i p.1.1 p.1.2) * F.N i (G.X i p.1.1 p.1.2) :=
    (((Tw.const 2).mul gg).sub ((Tw.const 1).div gg (ga_lo F) (ga_lo G))).mul ((Tw.self bN).at2 lN h.X)
  have cQ : ∀ {F : Fm ι k}, F.Cts → ∀ {f : ι → ℝ → ℝ}, (∀ i, Continuous (f i)) → ∀ i j, Continuous fun q => (2 * F.ga i j q - 1 / F.ga i j q) * f i (F.X i j q) := fun {F} cF f cf i j => by
    have := cF.ga i j; have := cF.X i j; have := cf i
    exact ((continuous_const.mul (cF.ga i j)).sub (continuous_const.div₀ (cF.ga i j) fun q => (lt_of_lt_of_le one_pos (F.ga1 i j q)).ne')).mul (this.comp (cF.X i j))
  have M := Wk.mat2 hA m0 mc (R1 := fun i j q => (2 * G.ga i j q - 1 / G.ga i j q) * F.N i (G.X i j q)) (R2 := fun i j q => (2 * F.ga i j q - 1 / F.ga i j q) * F.N i (F.X i j q)) (cQ cG cF.N) (cQ cF cF.N) cG.X cF.X qq h.X h.dens
  have br : Tw l e (fun i x => F.b i x / F.r i x) fun i x => G.b i x / G.r i x := h.b.div h.r h.lr h.lr'
  have tq : Tw l e (fun i x => 2 * F.N i x * (F.ka i + 6 * F.Q i x ^ 2 / F.b i x ^ 6) - F.c1 i + 24 * Real.pi * c.G * F.nu i * F.Y i x) fun i x => 2 * F.N i x * (G.ka i + 6 * G.Q i x ^ 2 / G.b i x ^ 6) - F.c1 i + 24 * Real.pi * c.G * G.nu i * F.Y i x :=
    ((((Tw.const 2).mul (.self bN)).mul (h.ka.add (((Tw.const 6).mul (h.Q.pow 2)).div (h.b.pow 6) (h.lb.pow 6) (h.lb'.pow 6)))).sub (.self bc)).add (((Tw.const (24 * Real.pi * c.G)).mul hn).mul (.self bY))
  have cq : ∀ {G : Fm ι k}, G.Cts → ∀ i, Continuous fun x => 2 * F.N i x * (G.ka i + 6 * G.Q i x ^ 2 / G.b i x ^ 6) - F.c1 i + 24 * Real.pi * c.G * G.nu i * F.Y i x := fun {G} cG i => by
    have a1 := cG.b i; have a2 := cG.Q i; have a3 := cF.N i; have a4 := cF.Y i
    have a5 : Continuous fun x => 6 * G.Q i x ^ 2 / G.b i x ^ 6 := (continuous_const.mul (a2.pow 2)).div₀ (a1.pow 6) fun x => (pow_pos (G.b0 i x) 6).ne'
    fun_prop
  have tv : Tw l e F.v G.v := h.r.mul (h.b.pow 3)
  have t2 : Tu A l e (dec c F F) (dec c F G) := (Tu.of hA tv cF.v cG.v).mul hA ((Tu.of hA tq (cq cF) (cq cG)).add hA (((Tu.of hA (Tw.const (16 * Real.pi * c.G)) (fun _ => continuous_const) fun _ => continuous_const).mul hA (Tu.of hA (.self bN) cF.N cF.N)).mul hA hH))
  have L := Wk.lin (A := A) hA (F := fun i x => -(dec c F F i x - dec c F G i x)) (G := fun i x => -2 * ((F.b i x / F.r i x - G.b i x / G.r i x) * F.N' i x)) (fun i => ((t2.cf i).sub (t2.cg i)).neg) (fun i => continuous_const.mul (((cF.br i).sub (cG.br i)).mul (cF.N' i))) t2.d.neg (Od.bd_mul (.const (-2)) (br.d.mul_bd bN'))
  obtain ⟨C, C0, M⟩ := M
  have M' : Wk A l e fun i φ _ => 8 * Real.pi * c.G * (Mat A m (fun j q => (2 * F.ga i j q - 1 / F.ga i j q) * F.N i (F.X i j q)) (F.X i) φ - Mat A m (fun j q => (2 * G.ga i j q - 1 / G.ga i j q) * F.N i (G.X i j q)) (G.X i) φ) :=
    ⟨|8 * Real.pi * c.G| * C, by positivity, M.mono fun i hi φ φ' M T S => by
      rw [abs_mul]; exact (mul_le_mul_of_nonneg_left (hi φ φ' M T S) (abs_nonneg _)).trans_eq (by ring)⟩
  refine (L.sub M').congr fun i φ φ' T => ?_
  have cφ := T.cont; have c' := T.c
  have u1 := t2.cf i; have u2 := t2.cg i; have u3 := cF.br i; have u4 := cG.br i; have u5 := cF.N' i
  have eF : F.cl A c m i φ φ' = -2 * Rd A (fun x => F.b i x / F.r i x * F.N' i x * φ' x) - Rd A (fun x => dec c F F i x * φ x) - 8 * Real.pi * c.G * Mat A m (fun j q => (2 * F.ga i j q - 1 / F.ga i j q) * F.N i (F.X i j q)) (F.X i) φ := by
    unfold cl; congr 2; exact Rd_congr fun x => by unfold dec; ring
  have eG : G.cl A c m i φ φ' = -2 * Rd A (fun x => G.b i x / G.r i x * F.N' i x * φ' x) - Rd A (fun x => dec c F G i x * φ x) - 8 * Real.pi * c.G * Mat A m (fun j q => (2 * G.ga i j q - 1 / G.ga i j q) * F.N i (G.X i j q)) (G.X i) φ := by
    unfold cl; rw [eN, eN', eY, ec]; congr 2; exact Rd_congr fun x => by unfold dec; ring
  have s3 : Lin A (fun x => -(dec c F F i x - dec c F G i x)) (fun x => -2 * ((F.b i x / F.r i x - G.b i x / G.r i x) * F.N' i x)) φ φ'
      = (Rd A (fun x => dec c F G i x * φ x) - Rd A fun x => dec c F F i x * φ x) + (-2 * Rd A (fun x => F.b i x / F.r i x * F.N' i x * φ' x) - -2 * Rd A fun x => G.b i x / G.r i x * F.N' i x * φ' x) := by
    rw [← Rd_mul, ← Rd_mul, ← Rd_sub (by fun_prop) (by fun_prop), ← Rd_sub (by fun_prop) (by fun_prop), ← Rd_add (by fun_prop) (by fun_prop)]
    exact Rd_congr fun x => by ring
  rw [eF, eG, s3]; ring
end near
end Fm
end LCC15
