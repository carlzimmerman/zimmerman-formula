import LCC15_Near
import LCC15_Flat3
import LCC15_Rate2
import LCC15_Relabel2
/-! The state of a slice of a world made of flat sheets, told by its moving data: tools, the clocks' mean pace, and what is near what. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued cube spread)
open LCC10 (Shape Real3 qi up sD)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S S' : Story k}
namespace State
/-- equal at every height, equal on the slice -/
lemma spread_out {E : Type*} {f g : Event → E} (hf : Thru J f) (hg : Thru J g) (ht : t ∈ J) (h : ∀ x, f (pt t x) = g (pt t x)) {e : Event} (he : e 0 = t) : f e = g e := by
  rw [hf e (he ▸ ht), hg e (he ▸ ht), lane_pt, he, h]
/-- rest mass is told by the height -/
lemma Km_at (F : Flat K J S) (j : Fin k) (e : Event) : (K j).M (place e) = Km K j (e 1) := by
  rw [(F.stuff j e).1, lane_pt, place_pt (e 0) 0]; rfl
/-- the momentum of LCC13 is that of the statement -/
lemma mom_carry (M : Motion w K J A S) (j : Fin k) {e : Event} (he : e 0 ∈ J) : S.mom j e = carry S j e := by
  have n : 0 < S.N (spot (S.F.v j) e) := M.N.2 _ he
  have s := Real.sqrt_pos.2 (slow_is M he j)
  funext i
  show (∑ l, S.h (spot (S.F.v j) e) i l * dash (S.F.v j) e l) / S.own j e = (∑ l, S.h (spot (S.F.v j) e) i l * S.speed j e l) / √(1 - bil (S.h (spot (S.F.v j) e)) (S.speed j e) (S.speed j e))
  rw [own_is M he j, show (∑ l, S.h (spot (S.F.v j) e) i l * dash (S.F.v j) e l) = S.N (spot (S.F.v j) e) * ∑ l, S.h (spot (S.F.v j) e) i l * S.speed j e l by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun l _ => by rw [dash_speed n.ne']; ring]
  field_simp
/-- the speed is told by the height -/
lemma speed_lane (oJ : IsOpen J) (F : Flat K J S) (j : Fin k) {e : Event} (he : e 0 ∈ J) : S.speed j e = S.speed j (lane e) := by
  funext i
  show dash (S.F.v j) e i / S.N (spot (S.F.v j) e) = dash (S.F.v j) (lane e) i / S.N (spot (S.F.v j) (lane e))
  rw [dash_lane oJ F j he i, F.clock (spot (S.F.v j) e) he, spot_lane F j he]
/-- no speed along the sheets; the momentum by the speed -/
lemma mom_speed (oJ : IsOpen J) (M : Motion w K J A S) (F : Flat K J S) (ht : t ∈ J) (j : Fin k) (q : ℝ) :
    S.speed j (pt t q) 1 = 0 ∧ S.speed j (pt t q) 2 = 0 ∧ 0 < 1 - La S t (LX S j t q) ^ 2 * S.speed j (pt t q) 0 ^ 2 ∧
      S.mom j (pt t q) 0 = La S t (LX S j t q) ^ 2 * S.speed j (pt t q) 0 / √(1 - La S t (LX S j t q) ^ 2 * S.speed j (pt t q) 0 ^ 2) := by
  obtain ⟨d1, d2⟩ := dash_side oJ F ht j q
  have s1 : S.speed j (pt t q) 1 = 0 := by show dash (S.F.v j) (pt t q) 1 / _ = 0; rw [d1, zero_div]
  have s2 : S.speed j (pt t q) 2 = 0 := by show dash (S.F.v j) (pt t q) 2 / _ = 0; rw [d2, zero_div]
  have b : bil (S.h (spot (S.F.v j) (pt t q))) (S.speed j (pt t q)) (S.speed j (pt t q)) = La S t (LX S j t q) ^ 2 * S.speed j (pt t q) 0 ^ 2 := by
    rw [spot_pt F ht, La_sq M ht]; unfold bil; simp only [Fin.sum_univ_three, s1, s2]; ring
  refine ⟨s1, s2, b ▸ slow_is M (e := pt t q) ht j, ?_⟩
  rw [mom_carry M j (e := pt t q) ht]
  show (∑ l, _) / √(1 - bil (S.h (spot (S.F.v j) (pt t q))) (S.speed j (pt t q)) (S.speed j (pt t q))) = _
  rw [b, spot_pt F ht, La_sq M ht]; simp only [Fin.sum_univ_three, s1, s2, mul_zero, add_zero]
/-- the momentum tells the speed -/
lemma speed_back {c u v : ℝ} (hc : 0 < c) (hu : 0 < 1 - c * u ^ 2) (hv : 0 < 1 - c * v ^ 2) (h : c * u / √(1 - c * u ^ 2) = c * v / √(1 - c * v ^ 2)) : u = v := by
  have key : ∀ z : ℝ, 0 < 1 - c * z ^ 2 → ∃ g, 0 < g ∧ g ^ 2 * ((c * z / √(1 - c * z ^ 2)) ^ 2 + c) = c ∧ z = (c * z / √(1 - c * z ^ 2)) * g / c := fun z hz => by
    have g := Real.sqrt_pos.2 hz
    have g2 := Real.sq_sqrt hz.le
    refine ⟨_, g, ?_, ?_⟩
    · field_simp; rw [g2]; ring
    · rw [div_mul_cancel₀ _ g.ne', mul_div_cancel_left₀ _ hc.ne']
  obtain ⟨g, g0, g1, g2⟩ := key u hu
  obtain ⟨f, f0, f1, f2⟩ := key v hv
  rw [h] at g1 g2
  set m := c * v / √(1 - c * v ^ 2)
  have : g ^ 2 = f ^ 2 := mul_right_cancel₀ (by positivity : m ^ 2 + c ≠ 0) (g1.trans f1.symm)
  have : g = f := (sq_eq_sq₀ g0.le f0.le).1 this
  rw [g2, this, ← f2]
/-- the mean pace of the clock, as a sum along the height -/
lemma pace_sum (hA : 0 < A) (M : Motion w K J A S) (F : Flat K J S) (ht : t ∈ J) : LCC13.Sum A t (fun e => S.root e * S.N e) = A ^ 2 * Rd A fun x => Lr S t x * Lb S t x ^ 3 * LN S t x := by
  rw [Sum_flat hA (fun e he => by rw [th_root F e (he ▸ ht), th_N F e (he ▸ ht)]) ((troot M ht).fn.mul (tN M ht).fn).c]
  congr 1; exact Rd_congr fun x => by rw [root_flat M F ht]; rfl
/-- it is above zero -/
lemma pace_pos (hA : 0 < A) (M : Motion w K J A S) (F : Flat K J S) (ht : t ∈ J) : 0 < Rd A fun x => Lr S t x * Lb S t x ^ 3 * LN S t x := by
  have a : 0 < LCC13.Sum A t (fun e => S.root e * S.N e) := Sum_pos hA ((troot M ht).fn.mul (tN M ht).fn).c ((troot M ht).fn.mul (tN M ht).fn).g fun e he => mul_pos (root_pos M (he ▸ ht)) (M.N.2 e (he ▸ ht))
  rw [pace_sum hA M F ht] at a
  exact (pos_iff_pos_of_mul_pos a).1 (by positivity)
end State
open State
section two
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (hC : Carried K B) (M : Motion w K J A S) (M' : Motion w K J A S') (F : Flat K J S) (F' : Flat K J S') (ht : t ∈ J) (pc : Pace A t S S')
include oJ hA hK hC M M' F F' ht pc
set_option linter.unusedSectionVars false in
/-- the clocks run at one mean pace -/
theorem pace_flat : Rd A (fun x => Lr S' t x * Lb S' t x ^ 3 * LN S' t x) = Rd A fun x => Lr S t x * Lb S t x ^ 3 * LN S t x := by
  have a : LCC13.Sum A t (fun e => S'.root e * S'.N e) = LCC13.Sum A t (fun e => S.root e * S.N e) := pc
  rw [pace_sum hA M F ht, pace_sum hA M' F' ht] at a
  exact mul_left_cancel₀ (by positivity : A ^ 2 ≠ 0) a
end two
section close
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Flat K J S) (ht : t ∈ J)
include oJ hA hK M F ht
omit oJ hK F in
/-- the length along the sheets: from below, and its slope from above -/
lemma State.low : ∃ m R : ℝ, 0 < m ∧ 0 ≤ R ∧ ∀ x, m ≤ S.h (pt t x) 1 1 ∧ |D 1 (fun z => S.h z 1 1) (pt t x)| ≤ R := by
  have T := th M ht 1 1
  have p : ∀ e : Event, e 0 = t → 0 < S.h e 1 1 := fun e he => h_pos M (he ▸ ht) 1
  obtain ⟨b, b0, hb⟩ := glued_bdd hA isCompact_singleton (subset_refl {t}) (f := fun e => (S.h e 1 1)⁻¹) (fun e he => (T.cs e he).inv₀ (p e he).ne') (T.glue.map fun y => y⁻¹)
  obtain ⟨R, R0, hR⟩ := glued_bdd hA isCompact_singleton (subset_refl {t}) (f := D 1 fun e => S.h e 1 1) (fun e he => T.ds 1 e he) (T.glue.D 1)
  refine ⟨(b + 1)⁻¹, R, by positivity, R0, fun x => ⟨?_, hR (pt t x) rfl⟩⟩
  have q := hb (pt t x) rfl
  have r := p (pt t x) rfl
  rw [Real.norm_of_nonneg (by positivity)] at q
  exact inv_le_of_inv_le₀ r (by linarith)
omit oJ hA hK M F ht in
/-- logs of near numbers are near, and so are their slopes -/
lemma State.log_near {m R eta ε H H' D D' : ℝ} (hm : 0 < m) (he : 0 ≤ eta) (h1 : eta ≤ m / 2) (h2 : eta * (m + R) ≤ ε * m ^ 2) (hR : 0 ≤ R)
    (a : m ≤ H) (b : |D| ≤ R) (c : |H' - H| ≤ eta) (d : |D' - D| ≤ eta) : |Real.log √H' - Real.log √H| ≤ ε ∧ |D' / (2 * H') - D / (2 * H)| ≤ ε := by
  obtain ⟨c1, c2⟩ := abs_le.1 c
  have p : 0 < H := by linarith
  have l' : m / 2 ≤ H' := by linarith
  have p' : 0 < H' := by linarith
  have e1 : eta * m ≤ ε * m ^ 2 := le_trans (by nlinarith [mul_nonneg he hR]) h2
  have e2 : eta ≤ ε * m := le_of_mul_le_mul_right (by linarith [show ε * m * m = ε * m ^ 2 by ring]) hm
  have ε0 : 0 ≤ ε := by
    by_contra n; nlinarith
  constructor
  · rw [Real.log_sqrt p.le, Real.log_sqrt p'.le]
    have u := Real.log_le_sub_one_of_pos (div_pos p' p)
    have v := Real.log_le_sub_one_of_pos (div_pos p p')
    rw [Real.log_div p'.ne' p.ne'] at u
    rw [Real.log_div p.ne' p'.ne'] at v
    have u' : H' / H - 1 ≤ 2 * ε := by rw [sub_le_iff_le_add, div_le_iff₀ p]; nlinarith
    have v' : H / H' - 1 ≤ 2 * ε := by rw [sub_le_iff_le_add, div_le_iff₀ p']; nlinarith
    rw [abs_le]; constructor <;> linarith
  · have q : D' / (2 * H') - D / (2 * H) = ((D' - D) * H - D * (H' - H)) / (2 * H' * H) := by field_simp; ring
    rw [q, abs_div, abs_of_pos (by positivity : 0 < 2 * H' * H), div_le_iff₀ (by positivity)]
    have s : |(D' - D) * H - D * (H' - H)| ≤ eta * H + R * eta := by
      refine (abs_sub _ _).trans (add_le_add ?_ ?_)
      · rw [abs_mul, abs_of_pos p]; exact mul_le_mul_of_nonneg_right d p.le
      · rw [abs_mul]; exact mul_le_mul b c (abs_nonneg _) hR
    refine s.trans ?_
    have t1 : m * H * ε ≤ ε * (2 * H' * H) := by nlinarith [mul_nonneg ε0 p.le]
    refine le_trans ?_ t1
    -- (eta H + R eta) m <= eta (m + R) H <= eps m^2 H
    have t2 : (eta * H + R * eta) * m ≤ (m * H * ε) * m := by
      have : R * eta * m ≤ R * eta * H := mul_le_mul_of_nonneg_left a (by positivity)
      nlinarith [mul_le_mul_of_nonneg_right h2 p.le]
    exact le_of_mul_le_mul_right t2 hm
set_option linter.unusedSectionVars false in
/-- `Close` with a small enough eta makes lengths, clock's rate, the push's potential and their slopes as near as one likes -/
theorem near_of_close {ε : ℝ} (hε : 0 < ε) : ∃ eta > 0, ∀ (I : Set ℝ) (S' : Story k), IsOpen I → t ∈ I → Motion w K I A S' → Flat K I S' → Close eta t S S' → ∀ x,
    |LB S' t x - LB S t x| ≤ ε ∧ |deriv (LB S' t) x - deriv (LB S t) x| ≤ ε ∧ |LN S' t x - LN S t x| ≤ ε ∧ |deriv (LN S' t) x - deriv (LN S t) x| ≤ ε ∧ |LY S' t x - LY S t x| ≤ ε ∧ |deriv (LY S' t) x - deriv (LY S t) x| ≤ ε := by
  obtain ⟨m, R, m0, R0, h⟩ := State.low hA M ht
  refine ⟨min (m / 2) (min ε (ε * m ^ 2 / (m + R))), by positivity, fun I S' oI hI M' F' C x => ?_⟩
  set eta := min (m / 2) (min ε (ε * m ^ 2 / (m + R)))
  have e0 : 0 < eta := by positivity
  have e1 : eta ≤ m / 2 := min_le_left _ _
  have e2 : eta ≤ ε := (min_le_right _ _).trans (min_le_left _ _)
  have e3 : eta * (m + R) ≤ ε * m ^ 2 := (le_div_iff₀ (by positivity)).1 ((min_le_right _ _).trans (min_le_right _ _))
  obtain ⟨n1, n2⟩ := C.clock (pt t x) rfl
  obtain ⟨y1, y2⟩ := C.push (pt t x) rfl
  obtain ⟨s1, s2⟩ := C.shape (pt t x) rfl 1 1
  obtain ⟨l1, l2⟩ := State.log_near m0 e0.le e1 e3 R0 (h x).1 (h x).2 s1 s2
  refine ⟨l1, ?_, n1.trans e2, ?_, y1.trans e2, ?_⟩
  · rw [(LB_der M ht x).deriv, (LB_der M' hI x).deriv, Lb_sq M ht, Lb_sq M' hI]; exact l2
  · rw [(LN_der M ht x).deriv, (LN_der M' hI x).deriv]; exact n2.trans e2
  · have a : deriv (LY S t) x = D 1 S.Y (pt t x) := (der_x ((tY M ht).d (e := pt t x) rfl)).deriv
    have b : deriv (LY S' t) x = D 1 S'.Y (pt t x) := (der_x ((tY M' hI).d (e := pt t x) rfl)).deriv
    rw [a, b]; exact y2.trans e2
end close
end LCC15
