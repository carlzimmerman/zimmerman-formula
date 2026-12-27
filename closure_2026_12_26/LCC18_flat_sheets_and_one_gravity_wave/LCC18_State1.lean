import LCC18_NearFacts2
import LCC18_Flat3
import LCC18_Rate2
import LCC15_State
/-! The state of a slice of a world made of flat sheets with straight axes, told by its moving data: tools, the clocks' mean pace, and what is near what. -/
open MeasureTheory Set Filter Topology
namespace LCC18
open LCC1 LCC2 LCC3 LCC13 LCC15
open LCC9 (Glued cube spread)
open LCC10 (Shape Real3 qi up sD)
open LCC15.State (spread_out mom_carry speed_back)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S S' : Story k}
namespace State
/-- rest mass is told by the height -/
lemma Km_at (F : Sheets K J S) (j : Fin k) (e : Event) : (K j).M (place e) = Km K j (e 1) := by
  rw [(F.stuff j e).1, lane_pt, place_pt (e 0) 0]; rfl
/-- the speed is told by the height -/
lemma speed_lane (oJ : IsOpen J) (F : Sheets K J S) (j : Fin k) {e : Event} (he : e 0 ∈ J) : S.speed j e = S.speed j (lane e) := by
  funext i
  show dash (S.F.v j) e i / S.N (spot (S.F.v j) e) = dash (S.F.v j) (lane e) i / S.N (spot (S.F.v j) (lane e))
  rw [dash_lane oJ F j he i, F.clock (spot (S.F.v j) e) he, spot_lane F j he]
/-- no speed along the sheets; the momentum by the speed -/
lemma mom_speed (oJ : IsOpen J) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J) (j : Fin k) (q : ℝ) :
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
/-- the mean pace of the clock, as a sum along the height -/
lemma pace_sum (hA : 0 < A) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J) : LCC13.Sum A t (fun e => S.root e * S.N e) = A ^ 2 * Rd A fun x => Lr S t x * Lb S t x ^ 3 * LN S t x := by
  rw [Sum_flat hA (fun e he => by rw [th_root F e (he ▸ ht), th_N F e (he ▸ ht)]) ((troot M ht).fn.mul (tN M ht).fn).c]
  congr 1; exact Rd_congr fun x => by rw [root_flat M F ht]; rfl
/-- it is above zero -/
lemma pace_pos (hA : 0 < A) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J) : 0 < Rd A fun x => Lr S t x * Lb S t x ^ 3 * LN S t x := by
  have a : 0 < LCC13.Sum A t (fun e => S.root e * S.N e) := Sum_pos hA ((troot M ht).fn.mul (tN M ht).fn).c ((troot M ht).fn.mul (tN M ht).fn).g fun e he => mul_pos (root_pos M (he ▸ ht)) (M.N.2 e (he ▸ ht))
  rw [pace_sum hA M F ht] at a
  exact (pos_iff_pos_of_mul_pos a).1 (by positivity)
end State
open LCC18.State
section two
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (hC : Carried K B) (M : Motion w K J A S) (M' : Motion w K J A S') (F : Sheets K J S) (F' : Sheets K J S') (ht : t ∈ J) (pc : Pace A t S S')
include oJ hA hK hC M M' F F' ht pc
set_option linter.unusedSectionVars false in
/-- the clocks run at one mean pace -/
theorem pace_flat : Rd A (fun x => Lr S' t x * Lb S' t x ^ 3 * LN S' t x) = Rd A fun x => Lr S t x * Lb S t x ^ 3 * LN S t x := by
  have a : LCC13.Sum A t (fun e => S'.root e * S'.N e) = LCC13.Sum A t (fun e => S.root e * S.N e) := pc
  rw [pace_sum hA M F ht, pace_sum hA M' F' ht] at a
  exact mul_left_cancel₀ (by positivity : A ^ 2 ≠ 0) a
end two
section close
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J)
include oJ hA hK M F ht
omit oJ hK F in
/-- a length along the sheets: from below, and its slope from above -/
lemma State.low (i : Fin 3) : ∃ m R : ℝ, 0 < m ∧ 0 ≤ R ∧ ∀ x, m ≤ S.h (pt t x) i i ∧ |D 1 (fun z => S.h z i i) (pt t x)| ≤ R := by
  have T := th M ht i i
  have p : ∀ e : Event, e 0 = t → 0 < S.h e i i := fun e he => h_pos M (he ▸ ht) i
  obtain ⟨b, b0, hb⟩ := glued_bdd hA isCompact_singleton (subset_refl {t}) (f := fun e => (S.h e i i)⁻¹) (fun e he => (T.cs e he).inv₀ (p e he).ne') (T.glue.map fun y => y⁻¹)
  obtain ⟨R, R0, hR⟩ := glued_bdd hA isCompact_singleton (subset_refl {t}) (f := D 1 fun e => S.h e i i) (fun e he => T.ds 1 e he) (T.glue.D 1)
  refine ⟨(b + 1)⁻¹, R, by positivity, R0, fun x => ⟨?_, hR (pt t x) rfl⟩⟩
  have q := hb (pt t x) rfl
  have r := p (pt t x) rfl
  rw [Real.norm_of_nonneg (by positivity)] at q
  exact inv_le_of_inv_le₀ r (by linarith)
omit hA hK F in
/-- log b and its slope by the two lengths along the sheets -/
lemma State.logs (x : ℝ) : LB S t x = (Real.log √(S.h (pt t x) 1 1) + Real.log √(S.h (pt t x) 2 2)) / 2 ∧
    deriv (LB S t) x = (D 1 (fun z => S.h z 1 1) (pt t x) / (2 * S.h (pt t x) 1 1) + D 1 (fun z => S.h z 2 2) (pt t x) / (2 * S.h (pt t x) 2 2)) / 2 := by
  have p1 := h_pos M (e := pt t x) ht 1; have p2 := h_pos M (e := pt t x) ht 2
  constructor
  · rw [Real.log_sqrt p1.le, Real.log_sqrt p2.le]
    have a := (LCC18.log_near oJ M (e := pt t x) ht).1.self_of_nhds
    exact a.trans (by ring)
  · obtain ⟨a, b⟩ := sD_B oJ M ht x
    rw [show D 1 (fun z => S.h z 1 1) (pt t x) = _ from a, show D 1 (fun z => S.h z 2 2) (pt t x) = _ from b]
    field_simp; ring
set_option linter.unusedSectionVars false in
/-- `Close` with a small enough eta makes lengths, clock's rate, the push's potential and their slopes as near as one likes -/
theorem near_of_close {ε : ℝ} (hε : 0 < ε) : ∃ eta > 0, ∀ (I : Set ℝ) (S' : Story k), IsOpen I → t ∈ I → Motion w K I A S' → Sheets K I S' → Close eta t S S' → ∀ x,
    |LB S' t x - LB S t x| ≤ ε ∧ |deriv (LB S' t) x - deriv (LB S t) x| ≤ ε ∧ |LN S' t x - LN S t x| ≤ ε ∧ |deriv (LN S' t) x - deriv (LN S t) x| ≤ ε ∧ |LY S' t x - LY S t x| ≤ ε ∧ |deriv (LY S' t) x - deriv (LY S t) x| ≤ ε := by
  obtain ⟨m1, R1, p1, q1, h1⟩ := State.low hA M ht 1
  obtain ⟨m2, R2, p2, q2, h2⟩ := State.low hA M ht 2
  refine ⟨min ε (min (min (m1 / 2) (ε * m1 ^ 2 / (m1 + R1))) (min (m2 / 2) (ε * m2 ^ 2 / (m2 + R2)))), by positivity, fun I S' oI hI M' F' C x => ?_⟩
  set eta := min ε (min (min (m1 / 2) (ε * m1 ^ 2 / (m1 + R1))) (min (m2 / 2) (ε * m2 ^ 2 / (m2 + R2))))
  have e0 : 0 < eta := by positivity
  have e2 : eta ≤ ε := min_le_left _ _
  have a1 : eta ≤ m1 / 2 := (min_le_right _ _).trans ((min_le_left _ _).trans (min_le_left _ _))
  have a2 : eta ≤ m2 / 2 := (min_le_right _ _).trans ((min_le_right _ _).trans (min_le_left _ _))
  have b1 : eta * (m1 + R1) ≤ ε * m1 ^ 2 := (le_div_iff₀ (by positivity)).1 ((min_le_right _ _).trans ((min_le_left _ _).trans (min_le_right _ _)))
  have b2 : eta * (m2 + R2) ≤ ε * m2 ^ 2 := (le_div_iff₀ (by positivity)).1 ((min_le_right _ _).trans ((min_le_right _ _).trans (min_le_right _ _)))
  obtain ⟨n1, n2⟩ := C.clock (pt t x) rfl
  obtain ⟨y1, y2⟩ := C.push (pt t x) rfl
  obtain ⟨s1, s1'⟩ := C.shape (pt t x) rfl 1 1
  obtain ⟨s2, s2'⟩ := C.shape (pt t x) rfl 2 2
  obtain ⟨l1, l1'⟩ := LCC15.State.log_near p1 e0.le a1 b1 q1 (h1 x).1 (h1 x).2 s1 s1'
  obtain ⟨l2, l2'⟩ := LCC15.State.log_near p2 e0.le a2 b2 q2 (h2 x).1 (h2 x).2 s2 s2'
  obtain ⟨g1, g2⟩ := State.logs oJ M ht x
  obtain ⟨g1', g2'⟩ := State.logs oI M' hI x
  refine ⟨?_, ?_, n1.trans e2, ?_, y1.trans e2, ?_⟩
  · rw [g1, g1']; rw [abs_le] at l1 l2 ⊢; constructor <;> linarith
  · rw [g2, g2']; rw [abs_le] at l1' l2' ⊢; constructor <;> linarith
  · rw [(LN_der M ht x).deriv, (LN_der M' hI x).deriv]; exact n2.trans e2
  · have a : deriv (LY S t) x = D 1 S.Y (pt t x) := (der_x ((tY M ht).d (e := pt t x) rfl)).deriv
    have b : deriv (LY S' t) x = D 1 S'.Y (pt t x) := (der_x ((tY M' hI).d (e := pt t x) rfl)).deriv
    rw [a, b]; exact y2.trans e2
end close
end LCC18
