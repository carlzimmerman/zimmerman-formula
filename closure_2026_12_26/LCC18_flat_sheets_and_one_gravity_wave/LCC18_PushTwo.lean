import LCC18_First
/-! THE PUSH OF TWO FAMILIES, as in LCC15: either nothing is pulled at all, or the fluxes differ by no more than everything else does -/
open MeasureTheory Set Filter Topology
namespace LCC18
open LCC1 LCC2 LCC3 LCC13 LCC15
namespace Fm.Duo
variable {ι : Type*} {k : ℕ} {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {l : Filter ι} {e o : ι → ℝ} {F1 F2 : Fm ι k} (D : Duo A c m h l e o F1 F2)
include D
lemma bp1 : Bd l F1.p := D.E1.bp D.bg D.bth
lemma bp2 : Bd l F2.p := D.E2.bp D.twg.bl D.tth.bl
lemma bP1 : Bd l F1.P := bP D.bb D.bp1
lemma bP2 : Bd l F2.P := bP D.twb.bl D.bp2
lemma lg1 : Lp l (F1.g c) := D.E1.lpg D.bB D.bB' D.bP1 (D.E1.lpP D.hA D.m0 D.mc D.hc D.hm D.twv.br D.bnu D.d1)
lemma lg2 : Lp l (F2.g c) := D.E2.lpg D.twB.bl D.twB'.bl D.bP2 (D.E2.lpP D.hA D.m0 D.mc D.hc D.hm D.twv.bl D.tnu.bl D.d2)
lemma tnv : Tw l (s A e F1 F2) (fun i x => F2.nu i * F2.v i x) fun i x => F1.nu i * F1.v i x := (D.tnu.trans D.se).mul D.twv
/-- charge meets a test alike on both -/
lemma wC : Wk A l e fun i φ _ => (∑ j, Rd A fun q => h j q * φ (F2.X i j q)) - ∑ j, Rd A fun q => h j q * φ (F1.X i j q) := .moveh D.hA.le D.m0 D.mc D.hc D.hm D.E1.cX D.E2.cX D.X D.d1
/-- the fluxes, met with the slope of a test -/
lemma wP_eq (i : ι) {φ φ' : ℝ → ℝ} (T : Tst A φ φ') : Rd A (fun x => (F2.P i x - F1.P i x) * φ' x)
    = ((∑ j, Rd A fun q => h j q * φ (F2.X i j q)) - ∑ j, Rd A fun q => h j q * φ (F1.X i j q)) - Rd A fun x => (F2.nu i * F2.v i x - F1.nu i * F1.v i x) * φ x := by
  have c1 := D.E1.cP i; have c2 := D.E2.cP i; have v1 := D.E1.cv i; have v2 := D.E2.cv i; have c' := T.c; have cφ := T.cont
  have a := D.E1.charge i φ φ' T; have b := D.E2.charge i φ φ' T
  rw [Rd_add (by fun_prop) (by fun_prop)] at a b
  rw [show (fun x => (F2.P i x - F1.P i x) * φ' x) = fun x => F2.P i x * φ' x - F1.P i x * φ' x from funext fun x => by ring, show (fun x => (F2.nu i * F2.v i x - F1.nu i * F1.v i x) * φ x) = fun x => F2.nu i * F2.v i x * φ x - F1.nu i * F1.v i x * φ x from funext fun x => by ring,
    Rd_sub (by fun_prop) (by fun_prop), Rd_sub (by fun_prop) (by fun_prop)]
  linarith
lemma osP : Od l (s A e F1 F2) fun i (p : ℝ × ℝ) => (F2.P i p.1 - F1.P i p.1) - (F2.P i p.2 - F1.P i p.2) := by
  have w2 : Wk A l (s A e F1 F2) fun i φ φ' => Lin A (fun x => F2.nu i * F2.v i x - F1.nu i * F1.v i x) (fun _ => 0) φ φ' :=
    .lin D.hA.le (fun i => ((D.E2.cv i).const_mul _).sub ((D.E1.cv i).const_mul _)) (fun _ => continuous_const) (D.tnv.d.o1 D.hA.le) .zero
  have w3 : Wk A l (s A e F1 F2) fun i _ φ' => Rd A fun x => (F2.P i x - F1.P i x) * φ' x := ((D.wC.trans D.se).sub w2).congr fun i φ φ' T => by
    rw [D.wP_eq i T]; unfold Lin; simp only [zero_mul, add_zero]
  exact w3.osc D.hA (ρ := fun i x => F2.P i x - F1.P i x) (fun i => (D.E2.cP i).sub (D.E1.cP i)) fun i x => by simp only [D.E2.pP i x, D.E1.pP i x]
/-- flux per area: the difference, less its even part -/
lemma dp : Od l (s A e F1 F2) fun i x => F2.p i x - F1.p i x - (F2.P i 0 - F1.P i 0) / F2.b i x ^ 2 := by
  have b2 := D.lb2; have b1 := D.lb
  have a := (D.osP.at (fun i (x : ℝ) => (x, (0 : ℝ)))).mul_bd (b2.pow 2).inv
  have tb := D.twb.trans D.sz'
  have q : Tw l (s A e F1 F2) (fun i x => 1 / F2.b i x ^ 2) fun i x => 1 / F1.b i x ^ 2 := (Tw.const 1).div (tb.pow 2) (b2.pow 2) (b1.pow 2)
  refine (a.add (Od.bd_mul D.bP1 q.d)).congr fun i x => ?_
  have := (F2.b0 i x).ne'; have := (F1.b0 i x).ne'
  unfold p; field_simp; ring
/-- THE EVEN PART OF THE FLUX'S DIFFERENCE is no larger than everything else, or nothing is pulled on either -/
theorem even_part : ∃ C, 0 ≤ C ∧ ∀ᶠ i in l, |F2.P i 0 - F1.P i 0| ≤ C * t A e F1 F2 i ∨ ∀ x, F1.g c i x = 0 ∧ F2.g c i x = 0 := by
  have tb := (D.twb.trans D.sz').trans D.ts; have tr := (D.twr.trans D.se).trans D.ts; have tN := D.twN.trans D.ty
  have tw : Tw l (t A e F1 F2) (fun i x => F2.N i x * F2.r i x * F2.b i x) fun i x => F1.N i x * F1.r i x * F1.b i x := (tN.mul tr).mul tb
  have lw1 : Lo l fun i x => F1.N i x * F1.r i x * F1.b i x := (D.lN.mul D.lr).mul D.lb
  have lw2 : Lo l fun i x => F2.N i x * F2.r i x * F2.b i x := (D.lN2.mul D.lr2).mul D.lb2
  obtain ⟨a1, p1, lw1⟩ := lw1; obtain ⟨a2, p2, lw2⟩ := lw2
  obtain ⟨Cw, w0, hw⟩ := tw.d
  obtain ⟨L1, L10, lg1⟩ := D.lg1; obtain ⟨L2, L20, lg2⟩ := D.lg2
  obtain ⟨T1, T10, bg1⟩ := D.bg; obtain ⟨T2, T20, bg2⟩ := D.twg.bl
  obtain ⟨Cb, b0', hb⟩ := D.twb.bl.pow 2
  obtain ⟨Cd, d0, hd⟩ := (D.dp).trans D.ts
  obtain ⟨Ct, ct0, ht⟩ := (D.th.trans D.se).trans D.ts
  have G := c.hG; have ee := c.he; have pi := Real.pi_pos; have a0 := c.ha; have hA := D.hA
  set L := L1 + L2 + 1; set T := T1 + T2; set m0 := min a1 a2; set Bb := Cb + 1
  have hm0 : 0 < m0 := lt_min p1 p2
  have L0 : 0 < L := by positivity
  have T0 : 0 ≤ T := by positivity
  have Bb0 : 0 < Bb := by positivity
  set C := 2 * Bb * Cd + Bb / (Real.pi * c.G) * (c.a0 * Ct) + 2 * (L + T / A) * A * (1 + c.eps) * Bb / (Real.pi * c.G * m0) * Cw
  have C0 : 0 ≤ C := by positivity
  refine ⟨C, C0, ?_⟩
  filter_upwards [lw1, lw2, hw, lg1, lg2, bg1, bg2, hb, hd, ht] with i lw1 lw2 hw lg1 lg2 bg1 bg2 hb hd ht
  have t0 := D.t0 i
  rw [abs_of_nonneg t0] at hw hd ht
  have mm : ∀ {a b : ℝ → ℝ} {L' : ℝ}, L' ≤ L → (∀ x y, |a x - a y| ≤ L' * |x - y|) → ∀ x y, |a x - a y| ≤ L * |x - y| := fun {a b L'} h k x y => (k x y).trans (mul_le_mul_of_nonneg_right h (abs_nonneg _))
  have c1 := D.E1.cN i; have c2 := D.E2.cN i; have c3 := D.E1.cr i; have c4 := D.E2.cr i; have c5 := D.E1.cb i; have c6 := D.E2.cb i
  have per1 : Function.Periodic (fun x => F1.N i x * F1.r i x * F1.b i x) A := fun x => by simp only [(D.E1.tN i).p x, D.E1.pr i x, D.E1.pb i x]
  have per2 : Function.Periodic (fun x => F2.N i x * F2.r i x * F2.b i x) A := fun x => by simp only [(D.E2.tN i).p x, D.E2.pr i x, D.E2.pb i x]
  have z1 := Rd_slope (D.E1.tY i); have z2 := Rd_slope (D.E2.tY i)
  have bsq : ∀ x, F2.b i x ^ 2 ≤ Bb := fun x => by have := (le_abs_self _).trans (hb x); linarith
  have low : ∀ {τ : ℝ}, 0 < τ → ∀ x, τ / Bb ≤ τ / F2.b i x ^ 2 := fun {τ} h x => div_le_div_of_nonneg_left h.le (pow_pos (F2.b0 i x) 2) (bsq x)
  have r1 := push_one hA c (D.E1.th0 i) (D.E2.th0 i) (T0 := F2.P i 0 - F1.P i 0) (D := Cd * t A e F1 F2 i) (D' := c.a0 * (Ct * t A e F1 F2 i)) (D.E1.cp i) (D.E2.cp i) (by fun_prop) (by fun_prop) (D.E1.pp i) (D.E2.pp i) per1 per2 L0
    (mm (b := id) (by simp only [L]; linarith) lg1) (mm (b := id) (by simp only [L]; linarith) lg2) hm0 (fun x => (min_le_left _ _).trans (lw1 x)) (fun x => (min_le_right _ _).trans (lw2 x)) hw z1 z2 T0 (fun x => (bg1 x).trans (by simp only [T]; linarith)) (fun x => (bg2 x).trans (by simp only [T]; linarith)) Bb0 (by positivity)
    (fun h x => by have := low h x; have := abs_le.1 (hd x); linarith [this.1]) (mul_le_mul_of_nonneg_left ht a0.le)
  have r2 := push_one hA c (D.E2.th0 i) (D.E1.th0 i) (T0 := -(F2.P i 0 - F1.P i 0)) (D := Cd * t A e F1 F2 i) (D' := c.a0 * (Ct * t A e F1 F2 i)) (D.E2.cp i) (D.E1.cp i) (by fun_prop) (by fun_prop) (D.E2.pp i) (D.E1.pp i) per2 per1 L0
    (mm (b := id) (by simp only [L]; linarith) lg2) (mm (b := id) (by simp only [L]; linarith) lg1) hm0 (fun x => (min_le_right _ _).trans (lw2 x)) (fun x => (min_le_left _ _).trans (lw1 x)) (fun x => by rw [abs_sub_comm]; exact hw x) z2 z1 T0 (fun x => (bg2 x).trans (by simp only [T]; linarith)) (fun x => (bg1 x).trans (by simp only [T]; linarith)) Bb0 (by positivity)
    (fun h x => by have a := low h x; have := abs_le.1 (hd x); rw [neg_div (F2.b i x ^ 2)] at a; linarith [this.2]) (by rw [abs_sub_comm]; exact mul_le_mul_of_nonneg_left ht a0.le)
  rcases r1 with r1 | r1
  · exact .inr r1
  rcases r2 with r2 | r2
  · exact .inr fun x => (r2 x).symm
  · refine .inl (abs_le.2 ?_)
    have : C * t A e F1 F2 i = 2 * Bb * (Cd * t A e F1 F2 i) + Bb / (Real.pi * c.G) * (c.a0 * (Ct * t A e F1 F2 i)) + 2 * (L + T / A) * A * (1 + c.eps) * Bb / (Real.pi * c.G * m0) * (Cw * t A e F1 F2 i) := by simp only [C]; ring
    rw [this]; constructor <;> linarith
end Fm.Duo
end LCC18
