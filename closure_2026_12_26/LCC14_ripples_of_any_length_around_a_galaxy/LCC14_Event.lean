import LCC14_Reg
import LCC14_Kin
import LCC14_Strain
/-! The whole action at one event, for r times a ripple on the galaxy: bending and helper, curvature, push, matter, and a sum of slopes. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb spot_emb)
open LCC9 (spread grad)
open LCC10
open LCC11 (help dens_at)
variable {k : ℕ} (w : Law) (K : Fin k → Kind) (S : Rest) {Z : Set Space} {J : Set ℝ} (G : Rip k) (r : ℝ) (e : Event)

/-- what the bending reads at e, and what the curvature reads -/
noncomputable def kjet : KJ := ((S.n (place e), G.a e, S.f (place e), G.d e), (D 0 G.d e, spread G.l e), (fun i => G.b e i, fun i => D i.succ (fun z => S.f (place z)) e, fun i => D i.succ G.d e),
  (G.s e, fun i j => D 0 (fun z => G.s z i j) e, fun i j => D i.succ (fun z => G.b z j) e), fun m i j => D m.succ (fun z => G.s z i j) e)
noncomputable def cjet : Jet := ⟨S.n (place e), G.a e, S.f (place e), G.d e, fun i => D i.succ (fun z => S.n (place z)) e, fun i => D i.succ G.a e, fun i => D i.succ (fun z => S.f (place z)) e, fun i => D i.succ G.d e,
  G.s e, fun m i j => D m.succ (fun z => G.s z i j) e⟩
/-- flux times slope -/
noncomputable def flow (r : ℝ) (e : Event) : ℝ := ∑ i, (S.P (place e) i + r * G.p e i) * (D i.succ (fun z => S.Y (place z)) e + r * D i.succ G.u e)
/-- matter of kind j -/
noncomputable def clod (j : Fin k) (r : ℝ) (e : Event) : ℝ := lump ((K j).M (place e)) ((K j).m (place e)) (K j).f 0 (tick S G r (spot (fun z => r • G.x j z) e)) (shape S G r (spot (fun z => r • G.x j z) e))
  (S.Y (place (spot (fun z => r • G.x j z) e)) + r * G.u (spot (fun z => r • G.x j z) e)) fun i => D 0 (fun z => (r • G.x j z) i) e + (r • G.b (spot (fun z => r • G.x j z) e)) i
/-- the action less the sum of slopes -/
noncomputable def core (r : ℝ) (e : Event) : ℝ := (r ^ 2 * kin (kjet S G e, r) + curved (cjet S G e) r) / (16 * Real.pi * w.c.G) + flow S G r e
  - bowed (w.par S.mu) (S.n (place e)) (G.a e) (S.f (place e)) (G.d e) (G.s e) (S.P (place e)) (G.p e) r - ∑ j, clod K S G j r e

lemma shape_det (S : Rest) (G : Rip k) (r : ℝ) (e : Event) : (Matrix.of (shape S G r e)).det = size S G r e ^ 12 * (Matrix.of (sheet (G.s e) r)).det := by
  simp only [Matrix.det_fin_three, Matrix.of_apply, shape, sheet]; ring
lemma shape_root {S : Rest} {G : Rip k} {r : ℝ} {e : Event} (h : 0 ≤ size S G r e) : √(Matrix.of (shape S G r e)).det = size S G r e ^ 6 * √(Matrix.of (sheet (G.s e) r)).det := by
  rw [shape_det, show size S G r e ^ 12 = (size S G r e ^ 6) ^ 2 by ring, Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (pow_nonneg h 6)]
lemma shape_qi {S : Rest} {G : Rip k} {r : ℝ} {e : Event} (h : 0 < size S G r e) : qi (shape S G r e) = fun i j => (size S G r e ^ 4)⁻¹ * qi (sheet (G.s e) r) i j := by
  have x4 : size S G r e ^ 4 ≠ 0 := pow_ne_zero 4 h.ne'
  have k : Matrix.of (shape S G r e) = (Units.mk0 _ x4) • Matrix.of (sheet (G.s e) r) := by
    ext i j; show size S G r e ^ 4 * ((if i = j then 1 else 0) + r * G.s e i j) = size S G r e ^ 4 * ((if i = j then 1 else 0) + r * G.s e i j); rfl
  by_cases d : IsUnit (Matrix.of (sheet (G.s e) r)).det
  · funext i j; unfold qi; rw [k, Matrix.inv_smul' _ _ d]; simp [Units.smul_def]
  · have d2 : (Matrix.of (sheet (G.s e) r)).det = 0 := by simpa [isUnit_iff_ne_zero] using d
    have d3 : (Matrix.of (shape S G r e)).det = 0 := by rw [shape_det, d2, mul_zero]
    funext i j; unfold qi; rw [Matrix.nonsing_inv_apply_not_isUnit _ (by simp [d3]), Matrix.nonsing_inv_apply_not_isUnit _ d]; simp

/-- r is small enough for G at e -/
structure Fit (S : Rest) (G : Rip k) (r : ℝ) (e : Event) : Prop where
  x : 0 < size S G r e
  m : 0 < S.n (place e) + r * G.a e
  d : 0 < (Matrix.of (sheet (G.s e) r)).det
lemma Fit.tick {S : Rest} {G : Rip k} {r : ℝ} {e : Event} (h : Fit S G r e) : 0 < tick S G r e := div_pos h.m h.x
lemma Fit.det {S : Rest} {G : Rip k} {r : ℝ} {e : Event} (h : Fit S G r e) : 0 < (Matrix.of (shape S G r e)).det := by rw [shape_det]; exact mul_pos (pow_pos h.x 12) h.d

lemma D4 {F : Event → ℝ} {v : ℝ} {c : Fin 4} (h : HasD c F v e) : HasD c (fun z => F z ^ 4) (4 * F e ^ 3 * v) e := by
  have k := hmul (hmul h h) (hmul h h)
  refine ⟨h.1.fun_pow 4, ?_⟩
  rw [show (fun z => F z ^ 4) = fun z => F z * F z * (F z * F z) by funext z; ring, k.v]; ring

variable {w K S G r e} (hS : Home (w.par S.mu) K S Z) (oJ : IsOpen J) (hG : Fair Z J G) (he : e 0 ∈ J) (hz : place e ∉ Z)
include hS oJ hG he hz
lemma smooth_at : (ContDiffAt ℝ ∞ (fun e => S.n (place e)) e ∧ ContDiffAt ℝ ∞ (fun e => S.f (place e)) e ∧ ContDiffAt ℝ ∞ (fun e => S.Y (place e)) e ∧ ContDiffAt ℝ ∞ (fun e => S.P (place e)) e) ∧
    ContDiffAt ℝ ∞ G.a e ∧ ContDiffAt ℝ ∞ G.d e ∧ (∀ i j, ContDiffAt ℝ ∞ (fun z => G.s z i j) e) ∧ (∀ i, ContDiffAt ℝ ∞ (fun z => G.b z i) e) ∧ (∀ i, ContDiffAt ℝ ∞ (fun z => G.l z i) e) ∧ ContDiffAt ℝ ∞ G.u e ∧ ContDiffAt ℝ ∞ G.p e ∧ ∀ j i, ContDiffAt ℝ ∞ (fun z => G.x j z i) e :=
  ⟨⟨hS.n.1 e trivial hz, hS.f.1 e trivial hz, hS.Y.1 e trivial hz, hS.P.1 e trivial hz⟩, hG.a.1 e he hz, hG.d.1 e he hz, fun i j => (hG.s.ij oJ i j).1 e he hz, fun i => (hG.b.i oJ i).1 e he hz, fun i => (hG.l.i oJ i).1 e he hz, hG.u.1 e he hz, hG.p.1 e he hz, fun j i => ((hG.x j).i i).1 e he hz⟩
lemma size_cd : ContDiffAt ℝ ∞ (size S G r) e := by
  obtain ⟨⟨_, f, _⟩, _, d, _⟩ := smooth_at hS oJ hG he hz
  exact f.add (contDiffAt_const.mul d)
lemma tick_cd (h : 0 < size S G r e) : ContDiffAt ℝ ∞ (tick S G r) e := by
  obtain ⟨⟨n, _⟩, a, _⟩ := smooth_at hS oJ hG he hz
  exact (n.add (contDiffAt_const.mul a)).div (size_cd hS oJ hG he hz) h.ne'
lemma shape_cd (i j : Fin 3) : ContDiffAt ℝ ∞ (fun z => shape S G r z i j) e := by
  obtain ⟨_, _, _, s, _⟩ := smooth_at hS oJ hG he hz
  exact ((size_cd hS oJ hG he hz).pow 4).mul (contDiffAt_const.add (contDiffAt_const.mul (s i j)))

lemma size_D (i : Fin 3) : HasD i.succ (size S G r) (D i.succ (fun z => S.f (place z)) e + r * D i.succ G.d e) e := by
  obtain ⟨⟨_, f, _⟩, _, d, _⟩ := smooth_at hS oJ hG he hz
  exact (HasD.of f).add ((HasD.of d).cmul r)
lemma size_D0 : HasD 0 (size S G r) (r * D 0 G.d e) e := by
  obtain ⟨⟨_, f, _⟩, _, d, _⟩ := smooth_at hS oJ hG he hz
  have k := (HasD.of (c := 0) f).add ((HasD.of (c := 0) d).cmul r)
  rwa [D_place' _ _ (f.differentiableAt (by simp)), zero_add] at k
lemma sheet_D (c : Fin 4) (i j : Fin 3) : HasD c (fun z => sheet (G.s z) r i j) (r * D c (fun z => G.s z i j) e) e := by
  obtain ⟨_, _, _, s, _⟩ := smooth_at hS oJ hG he hz
  have k := (HasD.const (c := c) (e := e) (if i = j then (1 : ℝ) else 0)).add ((HasD.of (c := c) (s i j)).cmul r)
  rwa [zero_add] at k
lemma shape_D (i a b : Fin 3) : sD (shape S G r) e i.succ a b = 4 * size S G r e ^ 3 * (D i.succ (fun z => S.f (place z)) e + r * D i.succ G.d e) * sheet (G.s e) r a b + size S G r e ^ 4 * (r * D i.succ (fun z => G.s z a b) e) :=
  (hmul (D4 _ (size_D (r := r) hS oJ hG he hz i)) (sheet_D (r := r) hS oJ hG he hz i.succ a b)).v.trans (by ring)
lemma shape_D0 (a b : Fin 3) : sD (shape S G r) e 0 a b = 4 * size S G r e ^ 3 * (r * D 0 G.d e) * sheet (G.s e) r a b + size S G r e ^ 4 * (r * D 0 (fun z => G.s z a b) e) :=
  (hmul (D4 _ (size_D0 (r := r) hS oJ hG he hz)) (sheet_D (r := r) hS oJ hG he hz 0 a b)).v.trans (by ring)
lemma tick_D (h : 0 < size S G r e) (i : Fin 3) : D i.succ (tick S G r) e = (D i.succ (fun z => S.n (place z)) e + r * D i.succ G.a e) / size S G r e - (S.n (place e) + r * G.a e) * (D i.succ (fun z => S.f (place z)) e + r * D i.succ G.d e) / size S G r e ^ 2 := by
  obtain ⟨⟨n, _⟩, a, _⟩ := smooth_at hS oJ hG he hz
  have x := size_D (r := r) hS oJ hG he hz i
  have m := (HasD.of (c := i.succ) n).add ((HasD.of (c := i.succ) a).cmul r)
  have t := (hmul (HasD.of (c := i.succ) (tick_cd (r := r) hS oJ hG he hz h)) x).v
  have near : ∀ᶠ z in 𝓝 e, tick S G r z * size S G r z = S.n (place z) + r * G.a z := by
    filter_upwards [(size_cd (r := r) hS oJ hG he hz).continuousAt.eventually (lt_mem_nhds h)] with z hz
    exact div_mul_cancel₀ _ (ne_of_gt hz)
  rw [D_near near, m.v] at t
  have ti : tick S G r e = (S.n (place e) + r * G.a e) / size S G r e := rfl
  rw [ti] at t
  have := h.ne'
  have t2 : D i.succ (tick S G r) e = ((D i.succ (fun z => S.n (place z)) e + r * D i.succ G.a e) - (S.n (place e) + r * G.a e) / size S G r e * (D i.succ (fun z => S.f (place z)) e + r * D i.succ G.d e)) / size S G r e := by
    rw [eq_div_iff this, t]; ring
  rw [t2]; field_simp
lemma bend_eq (i j : Fin 3) : Ee (fun z => r • G.b z) (shape S G r) e i j = r * kE (kjet S G e, r) i j := by
  obtain ⟨_, _, _, _, b, _⟩ := smooth_at hS oJ hG he hz
  have v : ∀ (a b : Fin 3), vD (fun z => r • G.b z) e a.succ b = r * D a.succ (fun z => G.b z b) e := fun a c => ((HasD.of (c := a.succ) (b c)).cmul r).v
  unfold Ee Eb kE
  simp only [v, shape_D hS oJ hG he hz, shape_D0 hS oJ hG he hz]
  simp only [kjet, kx, Fin.sum_univ_three, PiLp.smul_apply, smul_eq_mul, shape, sheet, size]; ring

omit hS oJ hG he hz in
lemma bend_alg {x d T σ r : ℝ} {W : Fin 3 → Fin 3 → ℝ} (hx : x ≠ 0) (hd : d ≠ 0) (hT : T ≠ 0) :
    x ^ 6 * d / T * (∑ i, ∑ j, r * W i j * (r * W j i) - (1 + 0) * (∑ i, r * W i i) ^ 2) + (4 * (∑ i, r * W i i) * (r * σ) / T - 6 * (r * σ) ^ 2 / (x ^ 6 * d * T))
      = r ^ 2 * (x ^ 6 * d / T * (∑ i, ∑ j, W i j * W j i - (∑ i, W i i) ^ 2) + 4 * (∑ i, W i i) * σ / T - 6 * σ ^ 2 / (x ^ 6 * d * T)) := by
  simp only [Fin.sum_univ_three]; field_simp; ring
lemma k1_eq (h : Fit S G r e) : √(Matrix.of (shape S G r e)).det / tick S G r e * (∑ i, ∑ j, up (qi (shape S G r e)) (Ee (fun z => r • G.b z) (shape S G r) e) i j * up (qi (shape S G r e)) (Ee (fun z => r • G.b z) (shape S G r) e) j i - (1 + 0) * (∑ i, up (qi (shape S G r e)) (Ee (fun z => r • G.b z) (shape S G r) e) i i) ^ 2)
      + help (tick S G r e) (shape S G r e) (Ee (fun z => r • G.b z) (shape S G r) e) (spread (fun z => r • G.l z) e) = r ^ 2 * kin (kjet S G e, r) := by
  obtain ⟨⟨n, f, Y, P⟩, a, d, s, b, l, u, p, x⟩ := smooth_at hS oJ hG he hz
  have x0 := h.x
  have sl : spread (fun z => r • G.l z) e = r * spread G.l e := by
    unfold LCC9.spread; rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => ((HasD.of (c := i.succ) (l i)).cmul r).v
  have be : Ee (fun z => r • G.b z) (shape S G r) e = fun i j => r * kE (kjet S G e, r) i j := by funext i j; exact bend_eq hS oJ hG he hz i j
  have R := shape_root x0.le (e := e)
  have R0 : 0 < √(Matrix.of (sheet (G.s e) r)).det := Real.sqrt_pos.2 h.d
  have Q := shape_qi x0 (e := e)
  have U : ∀ i j, up (qi (shape S G r e)) (fun i j => r * kE (kjet S G e, r) i j) i j = r * ∑ l, (size S G r e ^ 4)⁻¹ * qi (sheet (G.s e) r) i l * kE (kjet S G e, r) l j := fun i j => by
    unfold up; rw [Q, Finset.mul_sum]; exact Finset.sum_congr rfl fun l _ => by ring
  have k := bend_alg (x := size S G r e) (d := √(Matrix.of (sheet (G.s e) r)).det) (T := tick S G r e) (W := fun i j => ∑ l, (size S G r e ^ 4)⁻¹ * qi (sheet (G.s e) r) i l * kE (kjet S G e, r) l j) (σ := spread G.l e) (r := r) x0.ne' R0.ne' h.tick.ne'
  unfold help
  rw [be, sl]; simp only [U]; rw [R]
  exact k
lemma k2_eq (h : Fit S G r e) : √(Matrix.of (shape S G r e)).det * (tick S G r e * L3 (qi (shape S G r e)) (Fin.cons 0 fun i => sD (shape S G r) e i.succ) - ∑ i : Fin 3, D i.succ (tick S G r) e * Fl (qi (shape S G r e)) (Fin.cons 0 fun i => sD (shape S G r) e i.succ) i) = curved (cjet S G e) r := by
  obtain ⟨⟨n, f, Y, P⟩, a, d, s, b, l, u, p, x⟩ := smooth_at hS oJ hG he hz
  have x0 := h.x
  have R := shape_root x0.le (e := e)
  have R0 : 0 < √(Matrix.of (sheet (G.s e) r)).det := Real.sqrt_pos.2 h.d
  have Q := shape_qi x0 (e := e)
  have ti : tick S G r e = (S.n (place e) + r * G.a e) / size S G r e := rfl
  have m0 := h.m
  have H := qi_inv h.d
  have ss : ∀ i j, sheet (G.s e) r i j = sheet (G.s e) r j i := fun i j => sheet_symm (hG.sym e he) i j
  have qs := qi_symm ss
  have c := conf (m := S.n (place e) + r * G.a e) (x := size S G r e) (p := fun i => D i.succ (fun z => S.f (place z)) e + r * D i.succ G.d e) (dm := fun i => D i.succ (fun z => S.n (place z)) e + r * D i.succ G.a e) (s := Fin.cons 0 fun m => r • (cjet S G e).ds m) H ss qs
    (fun c i j => by
      refine Fin.cases (by simp) (fun m => ?_) c
      simp only [Fin.cons_succ, Pi.smul_apply, smul_eq_mul, cjet]; congr 1
      exact D_near (by filter_upwards [(isOpen_time oJ).mem_nhds he] with z hz; exact hG.sym z hz i j) _) x0.ne' (Fin.cons 0 fun i => sD (shape S G r) e i.succ) fun i a b => by
      simp only [Fin.cons_succ]; rw [shape_D hS oJ hG he hz]; simp only [cjet, Pi.smul_apply, smul_eq_mul]
  rw [R, Q, ti]
  simp only [tick_D hS oJ hG he hz x0]
  unfold curved
  have c' := congrArg (fun y => √(Matrix.of (sheet (G.s e) r)).det * y) c
  refine Eq.trans ?_ (c'.trans ?_)
  · ring
  · simp only [cjet, size]
lemma k3_eq (h : Fit S G r e) : √(Matrix.of (shape S G r e)).det * (∑ i, ((√(Matrix.of (shape S G r e)).det)⁻¹ • (S.P (place e) + r • G.p e)) i * D i.succ (fun z => S.Y (place z) + r * G.u z) e - tick S G r e * (w.par S.mu).W √(∑ i, ∑ j, shape S G r e i j * ((√(Matrix.of (shape S G r e)).det)⁻¹ • (S.P (place e) + r • G.p e)) i * ((√(Matrix.of (shape S G r e)).det)⁻¹ • (S.P (place e) + r • G.p e)) j) + (S.Y (place e) + r * G.u e) * 0 + 0 * S.mu)
      = flow S G r e - bowed (w.par S.mu) (S.n (place e)) (G.a e) (S.f (place e)) (G.d e) (G.s e) (S.P (place e)) (G.p e) r := by
  obtain ⟨⟨n, f, Y, P⟩, a, d, s, b, l, u, p, x⟩ := smooth_at hS oJ hG he hz
  have x0 := h.x
  have R := shape_root x0.le (e := e)
  have R0 : 0 < √(Matrix.of (sheet (G.s e) r)).det := Real.sqrt_pos.2 h.d
  have Q := shape_qi x0 (e := e)
  have ti : tick S G r e = (S.n (place e) + r * G.a e) / size S G r e := rfl
  have m0 := h.m
  have H := qi_inv h.d
  have ss : ∀ i j, sheet (G.s e) r i j = sheet (G.s e) r j i := fun i j => sheet_symm (hG.sym e he) i j
  have qs := qi_symm ss
  have dy : ∀ i : Fin 3, D i.succ (fun z => S.Y (place z) + r * G.u z) e = D i.succ (fun z => S.Y (place z)) e + r * D i.succ G.u e := fun i => ((HasD.of Y).add ((HasD.of u).cmul r)).v
  have r0 : 0 < √(Matrix.of (shape S G r e)).det := Real.sqrt_pos.2 h.det
  have q1 : √(∑ i, ∑ j, shape S G r e i j * ((√(Matrix.of (shape S G r e)).det)⁻¹ • (S.P (place e) + r • G.p e)) i * ((√(Matrix.of (shape S G r e)).det)⁻¹ • (S.P (place e) + r • G.p e)) j) = √(fs (G.s e) (S.P (place e)) (G.p e) r) / (size S G r e ^ 4 * √(Matrix.of (sheet (G.s e) r)).det) := by
    have : ∑ i, ∑ j, shape S G r e i j * ((√(Matrix.of (shape S G r e)).det)⁻¹ • (S.P (place e) + r • G.p e)) i * ((√(Matrix.of (shape S G r e)).det)⁻¹ • (S.P (place e) + r • G.p e)) j = fs (G.s e) (S.P (place e)) (G.p e) r * ((size S G r e ^ 4 * √(Matrix.of (sheet (G.s e) r)).det)⁻¹) ^ 2 := by
      rw [R]; unfold fs; rw [Finset.sum_mul]; refine Finset.sum_congr rfl fun i _ => ?_; rw [Finset.sum_mul]; refine Finset.sum_congr rfl fun j _ => ?_
      simp only [PiLp.smul_apply, PiLp.add_apply, smul_eq_mul, shape, sheet]; field_simp
    rw [this, Real.sqrt_mul' _ (sq_nonneg _), Real.sqrt_sq (inv_nonneg.2 (mul_nonneg (pow_nonneg x0.le 4) (Real.sqrt_nonneg _))), div_eq_mul_inv]
  rw [q1]
  have e1 : flow S G r e = √(Matrix.of (shape S G r e)).det * ∑ i, ((√(Matrix.of (shape S G r e)).det)⁻¹ • (S.P (place e) + r • G.p e)) i * D i.succ (fun z => S.Y (place z) + r * G.u z) e := by
    unfold flow; rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun i _ => ?_
    rw [dy]; simp only [PiLp.smul_apply, PiLp.add_apply, smul_eq_mul]; field_simp
  have e2 : bowed (w.par S.mu) (S.n (place e)) (G.a e) (S.f (place e)) (G.d e) (G.s e) (S.P (place e)) (G.p e) r = √(Matrix.of (shape S G r e)).det * (tick S G r e * (w.par S.mu).W (√(fs (G.s e) (S.P (place e)) (G.p e) r) / (size S G r e ^ 4 * √(Matrix.of (sheet (G.s e) r)).det))) := by
    rw [R, ti]; unfold bowed; rw [show S.f (place e) + r * G.d e = size S G r e from rfl]; field_simp
  rw [e1, e2]; ring

/-- THE ACTION AT ONE EVENT -/
theorem dens_form (hL : w.Lam = 0) (h : Fit S G r e) (hs : ∀ j, Fit S G r (spot (fun z => r • G.x j z) e)) :
    LCC11.dens w K (world S G r) (fun z => r • G.l z) e = core w K S G r e + curl (tick S G r) (fun z => r • G.b z) (shape S G r) e / (16 * Real.pi * w.c.G) := by
  obtain ⟨⟨n, f, Y, P⟩, a, d, s, b, l, u, p, x⟩ := smooth_at hS oJ hG he hz
  have x0 := h.x
  have sy : ∀ᶠ z in 𝓝 e, ∀ i j, shape S G r z i j = shape S G r z j i := by
    filter_upwards [(isOpen_time oJ).mem_nhds he] with z hz i j
    simp only [shape, hG.sym z hz i j, eq_comm (a := i)]
  have wd : world S G r = ⟨fun z => mix (tick S G r z) (r • G.b z) (shape S G r z), fun z => (S.Y (place z) + r * G.u z) / tick S G r z, fun z => (fun _ : ℝ => (0 : ℝ)) (z 0), fun z => (fun _ : ℝ => (0 : ℝ)) (z 0) / tick S G r z, fun z => (fun _ : ℝ => S.mu) (z 0),
      fun e => (√(Matrix.of (shape S G r e)).det)⁻¹ • (S.P (place e) + r • G.p e), fun _ => 0, fun _ => 0, fun _ => 0, fun j e => r • G.x j e⟩ := by unfold world; simp only [zero_div]
  have hY := (Y.differentiableAt (by simp)).add ((u.differentiableAt (by simp)).const_mul r)
  rw [wd, dens_at w K (N := tick S G r) (V := fun z => r • G.b z) (h := shape S G r) (Y := fun z => S.Y (place z) + r * G.u z) (nu := fun _ => 0) (kp := fun _ => 0) (mu := fun _ => S.mu) h.tick h.det sy (tick_cd hS oJ hG he hz x0) (fun i => contDiffAt_const.mul (b i)) (shape_cd hS oJ hG he hz) hY
    (differentiableAt_const _) (differentiableAt_const _) (differentiableAt_const _) fun j => ⟨(hs j).tick, (hs j).det⟩]
  -- matter
  have mt : ∑ j, lump ((K j).M (place e)) ((K j).m (place e)) (K j).f 0 (tick S G r (spot (fun z => r • G.x j z) e)) (shape S G r (spot (fun z => r • G.x j z) e)) (S.Y (place (spot (fun z => r • G.x j z) e)) + r * G.u (spot (fun z => r • G.x j z) e)) (fun i => D 0 (fun z => (r • G.x j z) i) e + (r • G.b (spot (fun z => r • G.x j z) e)) i) = ∑ j, clod K S G j r e := rfl
  rw [mt]
  have k1 := k1_eq (r := r) hS oJ hG he hz h
  have k2 := k2_eq (r := r) hS oJ hG he hz h
  have k3 := k3_eq (r := r) hS oJ hG he hz h
  unfold body xx core
  simp only
  rw [show (({ w with lam := 0 } : Law).par S.mu) = w.par S.mu from rfl, k3, hL, ← k1, ← k2]
  ring
end LCC14
