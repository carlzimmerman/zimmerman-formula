import LCC18_Flat2
import LCC15_Flat3
/-! A world made of flat sheets with straight axes on one slice: its bending and own curvature by a, b, B, psi; energy, clock, matter's energy. The wave stands in the energy by its beat and its slope, in the clock's equation by its beat alone. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC18
open LCC1 LCC2 LCC3 LCC13 LCC15
open LCC9 (Glued cube spread)
open LCC10 (Shape Real3 qi up ga L3 Fl sD)

/-! ### Christoffel's symbols of a shape that slopes in one direction only, its two lengths along the sheets unlike -/
section gamma
variable {p r1 r2 : ℝ} {q : Shape} {s : Fin 4 → Shape}
  (hq : q = fun i j => if i = j then ![p, r1, r2] i else 0) (h0 : ∀ c i j, i ≠ j → s c i j = 0) (h1 : ∀ i : Fin 3, i ≠ 0 → s i.succ = 0)
include hq h0 h1
lemma ga_flat (k i j : Fin 3) : ga q s k i j = ![![![p * s 1 0 0 / 2, 0, 0], ![0, -(p * s 1 1 1) / 2, 0], ![0, 0, -(p * s 1 2 2) / 2]], ![![0, r1 * s 1 1 1 / 2, 0], ![r1 * s 1 1 1 / 2, 0, 0], ![0, 0, 0]],
    ![![0, 0, r2 * s 1 2 2 / 2], ![0, 0, 0], ![r2 * s 1 2 2 / 2, 0, 0]]] k i j := by
  have s1 : s 2 = 0 := h1 1 (by decide)
  have s2 : s 3 = 0 := h1 2 (by decide)
  have o1 := h0 1 0 1 (by decide); have o2 := h0 1 0 2 (by decide); have o3 := h0 1 1 2 (by decide)
  have o4 := h0 1 1 0 (by decide); have o5 := h0 1 2 0 (by decide); have o6 := h0 1 2 1 (by decide)
  unfold LCC10.ga; rw [hq, Fin.sum_univ_three]
  fin_cases k <;> fin_cases i <;> fin_cases j <;> simp [s1, s2, o1, o2, o3, o4, o5, o6] <;> ring
lemma L3_flat : L3 q s = p * r1 * r2 * s 1 1 1 * s 1 2 2 / 2 := by
  unfold LCC10.L3; simp only [ga_flat hq h0 h1]; rw [hq]
  simp [Fin.sum_univ_three]; ring
lemma Fl_flat : Fl q s 0 = -(p * r1 * s 1 1 1 + p * r2 * s 1 2 2) := by
  unfold LCC10.Fl; simp only [ga_flat hq h0 h1]; rw [hq]
  simp [Fin.sum_univ_three]; ring
end gamma

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J)

/-! ### the bending -/
section bending
include oJ M F
/-- k^i_j is diagonal -/
lemma mb_flat {e : Event} (he : e 0 ∈ J) : (∀ i j, i ≠ j → S.mb e i j = 0) ∧ ∀ i, S.mb e i i = sD S.h e 0 i i / (2 * S.N e * S.h e i i) - spread S.l e / S.root e / S.N e := by
  obtain ⟨a, _⟩ := sD_flat oJ F he
  have m : ∀ i j, S.mb e i j = ![1 / S.h e 0 0, 1 / S.h e 1 1, 1 / S.h e 2 2] i * S.bend e i j := fun i j => by
    unfold Story.mb LCC10.up; rw [q_diag M F he]; simp
  have g : ∀ i, ![1 / S.h e 0 0, 1 / S.h e 1 1, 1 / S.h e 2 2] i = 1 / S.h e i i := fun i => by fin_cases i <;> rfl
  refine ⟨fun i j n => ?_, fun i => ?_⟩
  · rw [m, bend_told, a 0 i j n, F.straight e he i j n]; ring
  · have p := (h_pos M he i).ne'
    rw [m, bend_told, g]; field_simp
/-- uneven growth: the helper's part drops out -/
lemma mb_diff {e : Event} (he : e 0 ∈ J) (i j : Fin 3) : S.mb e i i - S.mb e j j = sD S.h e 0 i i / (2 * S.N e * S.h e i i) - sD S.h e 0 j j / (2 * S.N e * S.h e j j) := by
  obtain ⟨_, a⟩ := mb_flat oJ M F he; rw [a, a]; ring
lemma mb_lane {e : Event} (he : e 0 ∈ J) (i j : Fin 3) : S.mb e i i - S.mb e j j = S.mb (lane e) i i - S.mb (lane e) j j := by
  rw [mb_diff oJ M F he, mb_diff oJ M F (e := lane e) he, th_sD F oJ e he, th_N F e he, F.shape e he]
lemma kk_flat {e : Event} (he : e 0 ∈ J) : S.kk e = S.grow e ^ 2 / 3 + 6 * (((S.mb e 0 0 - S.mb e 1 1) + (S.mb e 0 0 - S.mb e 2 2)) / 6) ^ 2 + 2 * ((S.mb e 1 1 - S.mb e 2 2) / 2) ^ 2 := by
  obtain ⟨a, _⟩ := mb_flat oJ M F he
  rw [grow_tr]; unfold Story.kk; simp only [Fin.sum_univ_three]
  rw [a 0 1 (by decide), a 0 2 (by decide), a 1 2 (by decide)]; ring
include ht in
lemma kk_pt (x : ℝ) : S.kk (pt t x) = S.grow (pt t x) ^ 2 / 3 + (6 * LQ S t x ^ 2 + 2 * LZ S t x ^ 2) / Lb S t x ^ 6 := by
  have b := Lb_pos M ht x
  rw [kk_flat oJ M F (e := pt t x) ht]; unfold LQ LZ; field_simp; ring
include hA hK ht in
lemma kk_lane {e : Event} (he : e 0 = t) : S.kk e = S.kk (lane e) := by
  have j : e 0 ∈ J := by rwa [he]
  rw [kk_flat oJ M F j, kk_flat oJ M F (e := lane e) j, mb_lane oJ M F j, mb_lane oJ M F j, mb_lane oJ M F j, grow_one oJ hA hK M ht he, grow_one oJ hA hK M ht (e := lane e) he]
end bending

/-! ### the slice's own curvature -/
section curve
include oJ M F ht
lemma L3_pt (x : ℝ) : L3 (S.q (pt t x)) (sD S.h (pt t x)) = 2 * (deriv (LB S t) x ^ 2 - deriv (Lz S t) x ^ 2) / (Lr S t x * Lb S t x) ^ 2 := by
  obtain ⟨a, b⟩ := sD_flat oJ F (e := pt t x) ht
  obtain ⟨c, d⟩ := sD_B oJ M ht x
  have r0 := La_pos M ht x; have p1 := (h_pos M (e := pt t x) ht 1).ne'; have p2 := (h_pos M (e := pt t x) ht 2).ne'
  rw [L3_flat (q_diag M F (e := pt t x) ht) a b, c, d, ← La_sq M ht, ← La_r M ht]; field_simp; ring
lemma Fl_pt (x : ℝ) : Fl (S.q (pt t x)) (sD S.h (pt t x)) 0 = -(4 * deriv (LB S t) x / (Lr S t x * Lb S t x) ^ 2) := by
  obtain ⟨a, b⟩ := sD_flat oJ F (e := pt t x) ht
  obtain ⟨c, d⟩ := sD_B oJ M ht x
  have r0 := La_pos M ht x; have p1 := (h_pos M (e := pt t x) ht 1).ne'; have p2 := (h_pos M (e := pt t x) ht 2).ne'
  rw [Fl_flat (q_diag M F (e := pt t x) ht) a b, c, d, ← La_sq M ht, ← La_r M ht]; field_simp; ring
end curve

/-! ### matter's energy -/
section matter
include oJ F in
lemma dash_lane (j : Fin k) {e : Event} (he : e 0 ∈ J) (i : Fin 3) : dash (S.F.v j) e i = dash (S.F.v j) (lane e) i :=
  Thru.D (f := fun z => S.F.v j z i) oJ (fun z hz => congrArg (fun p : Space => p i) (F.places j z hz).1) 0 e he
include oJ F in
lemma gam_lane (j : Fin k) {e : Event} (he : e 0 ∈ J) : S.gam j e = S.gam j (lane e) := by
  have s : spot (S.F.v j) e 0 ∈ J := he
  have d : dash (S.F.v j) e = dash (S.F.v j) (lane e) := by ext i; exact dash_lane oJ F j he i
  unfold Story.gam Story.own
  rw [th_N F _ s, F.shape _ s, spot_lane F j he, d]
include oJ F ht in
/-- no speed along the sheets -/
lemma dash_side (j : Fin k) (q : ℝ) : dash (S.F.v j) (pt t q) 1 = 0 ∧ dash (S.F.v j) (pt t q) 2 = 0 := by
  have z : ∀ i : Fin 3, (∀ e, e 0 ∈ J → S.F.v j e i = 0) → dash (S.F.v j) (pt t q) i = 0 := fun i h => by
    have a : (fun z => S.F.v j z i) =ᶠ[𝓝 (pt t q)] fun _ => 0 := by filter_upwards [Thru.nearJ oJ (e := pt t q) ht] with z hz using h z hz
    change D 0 (fun z => S.F.v j z i) (pt t q) = 0
    unfold LCC2.D; rw [a.fderiv_eq, fderiv_const_apply]; rfl
  exact ⟨z 1 fun e he => (F.places j e he).2.1, z 2 fun e he => (F.places j e he).2.2⟩
include oJ hA hK M F ht
omit hA hK M in
lemma mom_side (j : Fin k) (q : ℝ) : S.mom j (pt t q) 1 = 0 ∧ S.mom j (pt t q) 2 = 0 := by
  obtain ⟨a, b⟩ := dash_side oJ F ht j q
  have s : spot (S.F.v j) (pt t q) 0 ∈ J := ht
  have r := F.straight _ s
  unfold Story.mom
  simp only [Fin.sum_univ_three, a, b, r 1 0 (by decide), r 2 0 (by decide)]
  constructor <;> simp
set_option linter.unusedSectionVars false in
theorem flat_gam (j : Fin k) (q : ℝ) : S.gam j (pt t q) = Lg S j t q := by
  have a := gam_mom M (e := pt t q) ht j
  obtain ⟨m1, m2⟩ := mom_side oJ F ht j q
  have b0 := Lb_pos M ht (LX S j t q); have r0 := Lr_pos M ht (LX S j t q)
  have g : 0 ≤ S.gam j (pt t q) := le_trans zero_le_one (gam_one M (e := pt t q) ht j)
  rw [spot_pt F ht, q_diag M F (e := pt t (LX S j t q)) ht, ← La_sq M ht, La_r M ht] at a
  simp only [Fin.sum_univ_three, m1, m2, mul_zero, add_zero, ite_true, Matrix.cons_val_zero] at a
  rw [← Real.sqrt_sq g, a]; unfold Lg Lw; congr 1; field_simp; ring
end matter

/-! ### energy and clock -/
include oJ M ht in
lemma twave : Test A t (wave S) := ⟨fun e he => (log_c2 oJ M (he ▸ ht)).2.of_le (by norm_num), fun e i => by unfold wave; rw [M.glued.2.1 e i]⟩
include oJ M ht in
lemma tlogb : Test A t fun e => Real.log (side S e) := ⟨fun e he => (log_c2 oJ M (he ▸ ht)).1.of_le (by norm_num), fun e i => by unfold side; rw [M.glued.2.1 e i]⟩
include oJ hA hK M F ht
/-- (E) the clock's rate changed -/
theorem flat_energy {φ φ' : ℝ → ℝ} (h : Tst A φ φ') :
    Rd A (fun x => Lb S t x / Lr S t x * (4 * φ' x * deriv (LB S t) x + 2 * φ x * deriv (LB S t) x ^ 2))
      = Rd A (fun x => Lr S t x * φ x * ((6 * LQ S t x ^ 2 + 2 * LZ S t x ^ 2) / Lb S t x ^ 3 + 2 * Lb S t x * LU S t x ^ 2 - 2 * (Lk S t ^ 2 / 3 - w.Lam) * Lb S t x ^ 3 + 16 * Real.pi * w.c.G * Lb S t x ^ 3 * Ws w.c (w.thr (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2)))
        + 16 * Real.pi * w.c.G * ∑ j, Rd A fun q => Km K j q * Lg S j t q * φ (LX S j t q) := by
  obtain ⟨h1, h2, h3⟩ := lift_test (t := t) h
  have a := energy_eq oJ hA hK M ht h1
  have cφ' : Fn A t fun e : Event => φ' (e 1) := by have := h1.dfn 1; rwa [funext h2] at this
  have cL : Fn A t fun e => L3 (S.q e) (sD S.h e) := ⟨fun e he => (L3_c1 M (he ▸ ht)).continuousAt, glue_L3 M⟩
  have cF : Fn A t fun e => Fl (S.q e) (sD S.h e) 0 := ⟨fun e he => (Fl_c1 M (he ▸ ht) 0).continuousAt, glue_Fl M 0⟩
  have b : ∀ j, LCC13.Sum A t (fun e => (K j).M (place e) * S.gam j e * φ (spot (S.F.v j) e 1)) = A ^ 2 * Rd A (fun q => Km K j q * Lg S j t q * φ (LX S j t q)) := fun j => by
    rw [sum_spot hA M F ht h.cont h.p j ((fM hK t j).mul (fgam M ht j)) fun e he => by rw [(F.stuff j e).1, gam_lane oJ F j (he ▸ ht)]]
    congr 1; exact Rd_congr fun q => by rw [flat_gam oJ hA hK M F ht]; rfl
  rw [Finset.sum_congr rfl fun j _ => b j, ← Finset.mul_sum,
    Sum_congr (f := fun e => S.root e * (φ (e 1) * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ (fun e => φ (e 1)) e * Fl (S.q e) (sD S.h e) i)) (g := fun e => S.root e * (φ (e 1) * L3 (S.q e) (sD S.h e) - φ' (e 1) * Fl (S.q e) (sD S.h e) 0)) fun e he => by
      rw [Fin.sum_univ_three, h3 1 (by decide), h3 2 (by decide), ← h2 e]; simp,
    Sum_flat hA (fun e he => by
      have q : S.q e = S.q (lane e) := by unfold Story.q; rw [← F.shape e (he ▸ ht)]
      rw [th_root F e (he ▸ ht), th_sD F oJ e (he ▸ ht), q]; rfl) ((troot M ht).fn.mul ((h1.fn.mul cL).sub (cφ'.mul cF))).c,
    Sum_flat hA (fun e he => by
      rw [th_root F e (he ▸ ht), kk_lane oJ hA hK M F ht he, grow_one oJ hA hK M ht he, ← grow_one oJ hA hK M ht (e := lane e) he, W_lane oJ hA hK M F ht he]; rfl)
      (((troot M ht).fn.mul h1.fn).mul ((((tkk M ht).fn.sub ((tgrow M ht).fn.pow 2)).add (Fn.const _)).add ((Fn.const _).mul (fW M ht)))).c] at a
  have c1 := Fn_rd ((troot M ht).fn.mul ((h1.fn.mul cL).sub (cφ'.mul cF)))
  have c2 := Fn_rd (((troot M ht).fn.mul h1.fn).mul ((((tkk M ht).fn.sub ((tgrow M ht).fn.pow 2)).add (Fn.const (2 * w.Lam))).add ((Fn.const (16 * Real.pi * w.c.G)).mul (fW (w := w) M ht))))
  have c3 := Fn_rd ((troot M ht).fn.mul (h1.fn.mul ((tq M ht 0 0).fn.mul (((twave oJ M ht).dfn 1).pow 2))))
  simp only [pt1] at c1 c2 c3
  have c4 : Continuous fun x => 2 * (S.root (pt t x) * (φ x * (S.q (pt t x) 0 0 * D 1 (wave S) (pt t x) ^ 2))) := continuous_const.mul c3
  have a' := mul_left_cancel₀ (by positivity : A ^ 2 ≠ 0) (a.trans (show _ = A ^ 2 * (_ + 16 * Real.pi * w.c.G * ∑ j, Rd A fun q => Km K j q * Lg S j t q * φ (LX S j t q)) by rw [mul_add]; congr 1; ring))
  simp only [pt1] at a'
  have e1 : Rd A (fun x => S.root (pt t x) * (φ x * L3 (S.q (pt t x)) (sD S.h (pt t x)) - φ' x * Fl (S.q (pt t x)) (sD S.h (pt t x)) 0) + 2 * (S.root (pt t x) * (φ x * (S.q (pt t x) 0 0 * D 1 (wave S) (pt t x) ^ 2)))) = Rd A fun x => Lb S t x / Lr S t x * (4 * φ' x * deriv (LB S t) x + 2 * φ x * deriv (LB S t) x ^ 2) := Rd_congr fun x => by
    have b0 := Lb_pos M ht x; have r0 := Lr_pos M ht x
    rw [root_flat M F ht, L3_pt oJ M F ht, Fl_pt oJ M F ht, ← (Lz_der oJ M ht x).deriv, q_diag M F (e := pt t x) ht, ← La_sq M ht, La_r M ht]; simp only [ite_true, Matrix.cons_val_zero]; field_simp; ring
  rw [← e1, Rd_add c1 c4, show Rd A (fun x => S.root (pt t x) * (φ x * L3 (S.q (pt t x)) (sD S.h (pt t x)) - φ' x * Fl (S.q (pt t x)) (sD S.h (pt t x)) 0)) = _ from a', add_right_comm]
  congr 1
  rw [← Rd_add c2 c4]
  refine Rd_congr fun x => ?_
  have b0 := Lb_pos M ht x; have r0 := Lr_pos M ht x
  rw [root_flat M F ht, kk_pt oJ M F ht, grow_one oJ hA hK M ht (e := pt t x) rfl, flat_W oJ hA hK M F ht, ← (Lz_der oJ M ht x).deriv, q_diag M F (e := pt t x) ht, ← La_sq M ht, La_r M ht]; simp only [ite_true, Matrix.cons_val_zero]; unfold LU; field_simp; ring
/-- (C) all lengths changed by one factor -/
theorem flat_clock {φ φ' : ℝ → ℝ} (h : Tst A φ φ') :
    -2 * Rd A (fun x => Lb S t x / Lr S t x * deriv (LN S t) x * φ' x)
      = Rd A (fun x => Lr S t x * Lb S t x ^ 3 * φ x * (2 * LN S t x * (Lk S t ^ 2 / 3 - w.Lam + (6 * LQ S t x ^ 2 + 2 * LZ S t x ^ 2) / Lb S t x ^ 6) - S.c1 w t + 24 * Real.pi * w.c.G * S.F.nu (pt t 0) * LY S t x
            + 16 * Real.pi * w.c.G * LN S t x * Hs w.c (w.thr (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2)))
        + 8 * Real.pi * w.c.G * ∑ j, Rd A fun q => Km K j q * (2 * Lg S j t q - 1 / Lg S j t q) * LN S t (LX S j t q) * φ (LX S j t q) := by
  obtain ⟨h1, h2, h3⟩ := lift_test (t := t) h
  have a := clock_eq oJ hA hK M ht h1
  have cφ' : Fn A t fun e : Event => φ' (e 1) := by have := h1.dfn 1; rwa [funext h2] at this
  have g0 : ∀ j e, e 0 = t → S.gam j e ≠ 0 := fun j e he => (lt_of_lt_of_le one_pos (gam_one M (he ▸ ht) j)).ne'
  have b : ∀ j, LCC13.Sum A t (fun e => (K j).M (place e) * (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * φ (spot (S.F.v j) e 1))) = A ^ 2 * Rd A (fun q => Km K j q * (2 * Lg S j t q - 1 / Lg S j t q) * LN S t (LX S j t q) * φ (LX S j t q)) := fun j => by
    have c := sum_spot hA M F ht h.cont h.p j (((fM hK t j).mul (((Fn.const 2).mul (fgam M ht j)).sub ((Fn.const 1).div (fgam M ht j) (g0 j)))).mul (fspot M ht j (tN M ht).fn)) fun e he => by
      rw [(F.stuff j e).1, gam_lane oJ F j (he ▸ ht), th_N F (spot (S.F.v j) e) (show e 0 ∈ J by rwa [he]), spot_lane F j (he ▸ ht)]
    refine (Sum_congr fun e _ => ?_).trans (c.trans ?_)
    · ring
    · congr 1; exact Rd_congr fun q => by rw [flat_gam oJ hA hK M F ht, spot_pt F ht]; rfl
  have e1 : LCC13.Sum A t (fun e => S.root e * φ (e 1)) = A ^ 2 * Rd A fun x => S.root (pt t x) * φ x :=
    Sum_flat hA (fun e he => by rw [th_root F e (he ▸ ht)]; rfl) ((troot M ht).fn.mul h1.fn).c
  have e2 : LCC13.Sum A t (fun e => S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ (fun e => φ (e 1)) e) = A ^ 2 * Rd A fun x => Lb S t x / Lr S t x * deriv (LN S t) x * φ' x := by
    rw [Sum_congr (g := fun e => S.root e * (S.q e 0 0 * D 1 S.N e * φ' (e 1))) fun e he => by
        have n1 := (th_N F).side (i := 1) (by decide) (e := e) (he ▸ ht); have n2 := (th_N F).side (i := 2) (by decide) (e := e) (he ▸ ht)
        simp only [Fin.sum_univ_three, h3 1 (by decide), h3 2 (by decide), n1, n2, ← h2 e]; simp,
      Sum_flat hA (fun e he => by rw [th_root F e (he ▸ ht), show S.q e 0 0 = S.q (lane e) 0 0 from th_q F 0 0 e (he ▸ ht), (th_N F).D oJ 1 e (he ▸ ht)]; rfl) ((troot M ht).fn.mul (((tq M ht 0 0).fn.mul ((tN M ht).dfn 1)).mul cφ')).c]
    congr 1; refine Rd_congr fun x => ?_
    have b0 := Lb_pos M ht x; have r0 := Lr_pos M ht x
    rw [root_flat M F ht, q_diag M F (e := pt t x) ht, (LN_der M ht x).deriv, ← La_sq M ht, La_r M ht]
    simp only [ite_true, Matrix.cons_val_zero, pt1]; field_simp
  have e3 : LCC13.Sum A t (fun e => S.root e * S.N e * φ (e 1) * (S.kk e - w.Lam)) = A ^ 2 * Rd A fun x => S.root (pt t x) * LN S t x * φ x * (S.kk (pt t x) - w.Lam) :=
    Sum_flat hA (fun e he => by
      rw [th_root F e (he ▸ ht), th_N F e (he ▸ ht), kk_lane oJ hA hK M F ht he]; rfl)
      ((((troot M ht).fn.mul (tN M ht).fn).mul h1.fn).mul ((tkk M ht).fn.sub (Fn.const _))).c
  have e4 : LCC13.Sum A t (fun e => S.root e * S.F.nu e * S.Y e * φ (e 1)) = A ^ 2 * Rd A fun x => S.root (pt t x) * S.F.nu (pt t 0) * LY S t x * φ x := by
    rw [Sum_congr (g := fun e => S.root e * S.F.nu (pt t 0) * S.Y e * φ (e 1)) fun e he => by rw [nu_one oJ hA hK M ht he]]
    exact Sum_flat hA (fun e he => by rw [th_root F e (he ▸ ht), th_Y F e (he ▸ ht)]; rfl) ((((troot M ht).fn.mul (Fn.const _)).mul (tY M ht).fn).mul h1.fn).c
  have e5 : LCC13.Sum A t (fun e => S.root e * S.N e * S.H w e * φ (e 1)) = A ^ 2 * Rd A fun x => S.root (pt t x) * LN S t x * S.H w (pt t x) * φ x :=
    Sum_flat hA (fun e he => by rw [th_root F e (he ▸ ht), th_N F e (he ▸ ht), H_lane oJ hA hK M F ht he]; rfl) ((((troot M ht).fn.mul (tN M ht).fn).mul (fH M ht)).mul h1.fn).c
  rw [Finset.sum_congr rfl fun j _ => b j, ← Finset.mul_sum, e1, e2, e3, e4, e5] at a
  have c0 := Fn_rd (((troot M ht).fn.mul h1.fn))
  have c3 := Fn_rd (((((troot M ht).fn.mul (tN M ht).fn).mul h1.fn).mul ((tkk M ht).fn.sub (Fn.const w.Lam))))
  have c4 := Fn_rd (((((troot M ht).fn.mul (Fn.const (S.F.nu (pt t 0)))).mul (tY M ht).fn).mul h1.fn))
  have c5 := Fn_rd (((((troot M ht).fn.mul (tN M ht).fn).mul (fH (w := w) M ht)).mul h1.fn))
  simp only [pt1] at c0 c3 c4 c5
  have r : Rd A (fun x => Lr S t x * Lb S t x ^ 3 * φ x * (2 * LN S t x * (Lk S t ^ 2 / 3 - w.Lam + (6 * LQ S t x ^ 2 + 2 * LZ S t x ^ 2) / Lb S t x ^ 6) - S.c1 w t + 24 * Real.pi * w.c.G * S.F.nu (pt t 0) * LY S t x
            + 16 * Real.pi * w.c.G * LN S t x * Hs w.c (w.thr (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2)))
      = 2 * Rd A (fun x => S.root (pt t x) * LN S t x * φ x * (S.kk (pt t x) - w.Lam)) - S.c1 w t * Rd A (fun x => S.root (pt t x) * φ x)
        + 24 * Real.pi * w.c.G * Rd A (fun x => S.root (pt t x) * S.F.nu (pt t 0) * LY S t x * φ x) + 16 * Real.pi * w.c.G * Rd A (fun x => S.root (pt t x) * LN S t x * S.H w (pt t x) * φ x) := by
    refine Eq.trans (Rd_congr fun x => ?_) (Rd_four c3 c0 c4 c5 2 (S.c1 w t) (24 * Real.pi * w.c.G) (16 * Real.pi * w.c.G))
    change _ = 2 * (S.root (pt t x) * LN S t x * φ x * (S.kk (pt t x) - w.Lam)) - S.c1 w t * (S.root (pt t x) * φ x) + 24 * Real.pi * w.c.G * (S.root (pt t x) * S.F.nu (pt t 0) * LY S t x * φ x) + 16 * Real.pi * w.c.G * (S.root (pt t x) * LN S t x * S.H w (pt t x) * φ x)
    rw [root_flat M F ht, kk_pt oJ M F ht, grow_one oJ hA hK M ht (e := pt t x) rfl, flat_H oJ hA hK M F ht]; ring
  rw [r]
  exact mul_left_cancel₀ (by positivity : A ^ 2 ≠ 0) (by linear_combination a)
end eqs
end LCC18
