import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
FDP1 MUTATE twin: the lock's sign flipped (rho = +(m/K) S) in `relative_accel`; the same proof must FAIL.
FDP1 certificate (criteria d8fe4b59a8). Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* FITTED. Standard axioms only, no unfinished proof. Lean checks the algebra and the word
arithmetic, not the data; the data enter as per-mille integers copied from fdp1.json / fdp1_g11a.json.

(B) the budget: field share, its sign, the x_ta redshift scaling, the budget words.
(T) the transfer under action (A) (1+1 weak field; hypotheses are the record's proved equations, DJN1 / CTS1):
    cold (clock) acceleration a_c with d_x a_c = -K (rho_b + rho) + (W'' - K) P_x; baryon acceleration g_b with
    d_x g_b = -K (rho_b + N), N = rho + P_x; lock rho = -(m/K) S; S_x = W'(P); linear response W'(P) = K P.
(W) the words.
-/

namespace FDP1
open Finset

-- ===== (B) budget
/-- regions (mass fraction F) hold f times the mean charge, the field g times: F f + (1 - F) g = 1 fixes g. -/
theorem field_share (F f g : ℝ) (hF1 : F < 1) (h : F * f + (1 - F) * g = 1) :
    g = (1 - f * F) / (1 - F) := by
  have hp : (1 - F) ≠ 0 := by linarith
  rw [eq_div_iff hp]; linear_combination h

/-- the field's charge is negative exactly when the regions take more than all of it: f F > 1. -/
theorem field_negative_iff (F f : ℝ) (hF1 : F < 1) :
    (1 - f * F) / (1 - F) < 0 ↔ 1 < f * F := by
  have hp : 0 < 1 - F := by linarith
  constructor
  · intro h; by_contra hc0; have hc : f * F ≤ 1 := not_lt.mp hc0
    have : 0 ≤ (1 - f * F) / (1 - F) := div_nonneg (by linarith) hp.le
    linarith
  · intro h; exact div_neg_of_neg_of_pos (by linarith) hp

/-- deficit form: with E = F (f - 1) taken from a field of mass fraction A = 1 - F, the field keeps 1 - E/A of its share. -/
theorem field_keeps (F f : ℝ) (hF1 : F < 1) :
    (1 - f * F) / (1 - F) = 1 - (F * (f - 1)) / (1 - F) := by
  have hp : (1 - F) ≠ 0 := by linarith
  field_simp; ring

/-- x_ta = r_ta / r_M with r_ta = a r_com (comoving radius fixed) and r_M fixed: x_ta scales as a = 1/(1+z). -/
theorem xta_scaling (a0 a1 rc rM : ℝ) (h0 : 0 < a0) (hc : 0 < rc) (hM : 0 < rM) :
    (a1 * rc / rM) / (a0 * rc / rM) = a1 / a0 := by
  field_simp

-- ===== (T) transfer
/-- the two source equations differ by the phantom term: d_x (a_c - g_b) = K P_x + (W'' - K) P_x. -/
theorem source_difference (K ρb ρ Px W2 dac dgb : ℝ)
    (hc : dac = -K * (ρb + ρ) + (W2 - K) * Px) (hb : dgb = -K * (ρb + (ρ + Px))) :
    dac - dgb = K * Px + (W2 - K) * Px := by
  rw [hc, hb]; ring

/-- linear response (W'' = K): the difference's gradient is K P_x, twice the phantom's own share. -/
theorem source_difference_linear (K ρb ρ Px dac dgb : ℝ)
    (hc : dac = -K * (ρb + ρ) + (K - K) * Px) (hb : dgb = -K * (ρb + (ρ + Px))) :
    dac - dgb = K * Px := by
  rw [hc, hb]; ring

/-- integrated (symmetric region, so the constant is 0): a_c - g_b = K P = S_x = -(K/m) rho_x, any stiffness m > 0. -/
theorem relative_accel (K m P Sx ρx acg : ℝ) (hK : 0 < K) (hm : 0 < m)
    (hS : Sx = K * P) (hlock : ρx = (m / K) * Sx) (hrel : acg = K * P) :
    acg = -(K / m) * ρx := by
  rw [hlock, hrel, hS]
  field_simp

/-- cold density falling outward at the edge => the cold is pushed outward relative to the baryons. -/
theorem relative_outward (K m ρx acg : ℝ) (hK : 0 < K) (hm : 0 < m)
    (h : acg = -(K / m) * ρx) (hρ : ρx ≤ 0) : 0 ≤ acg := by
  have : 0 < K / m := div_pos hK hm
  rw [h]; nlinarith

/-- discrete time: comoving start, relative acceleration >= 0 at every step, charge density >= 0 at the edge =>
    the outflow is >= 0 and the charge inside the baryons' edge never exceeds its start. -/
theorem flux_bound (a N : ℕ → ℝ) (dt Nin0 : ℝ) (hdt : 0 ≤ dt) (ha : ∀ i, 0 ≤ a i) (hN : ∀ i, 0 ≤ N i) (n : ℕ) :
    Nin0 - ∑ i ∈ range n, N i * (∑ j ∈ range i, a j * dt) * dt ≤ Nin0 := by
  have : 0 ≤ ∑ i ∈ range n, N i * (∑ j ∈ range i, a j * dt) * dt := by
    apply sum_nonneg; intro i _
    have hw : 0 ≤ ∑ j ∈ range i, a j * dt := sum_nonneg (fun j _ => mul_nonneg (ha j) hdt)
    exact mul_nonneg (mul_nonneg (hN i) hw) hdt
  linarith

/-- so the charge factor f = N_in(n) / N_in(0) is at most 1. -/
theorem factor_le_one (Nn Nin0 : ℝ) (h0 : 0 < Nin0) (h : Nn ≤ Nin0) : Nn / Nin0 ≤ 1 := by
  rw [div_le_one h0]; exact h

/-- U needs f > 1 in every KiDS bin; a factor <= 1 cannot reach the smallest need (1.608 canonical, 1.77 alt). -/
theorem u_unreachable (f : ℝ) (h : f ≤ 1) : f < 1608 / 1000 := by linarith

/-- free branch (S_x = 0): no relative acceleration, so no relative flux. -/
theorem free_fall_zero (K P Sx acg : ℝ) (hS : Sx = K * P) (h0 : Sx = 0) (hrel : acg = K * P) : acg = 0 := by
  rw [hrel, ← hS, h0]

/-- a held zone: no flux through its edge, its charge does not change. -/
theorem held_frozen (N0 outflow : ℝ) (h : outflow = 0) : N0 - outflow = N0 := by rw [h]; ring

/-- beyond linear response (W'' ≠ K) the extra term (W'' - K) P_x takes either sign: NOT DECIDED there. -/
theorem beyond_linear_witness :
    (∃ W2 K Px : ℝ, 0 < (W2 - K) * Px) ∧ (∃ W2 K Px : ℝ, (W2 - K) * Px < 0) :=
  ⟨⟨2, 1, 1, by norm_num⟩, ⟨0, 1, 1, by norm_num⟩⟩

-- ===== (W) words (per-mille integers)
/-- U's need f (per mille), canonical bins and alt bins (A1 / A2): every one above 1000. -/
def needC : List Nat := [2319, 1876, 1737, 1608]
def needA : List Nat := [2550, 2060, 1910, 1770]
theorem need_gt_one : needC.all (fun x => decide (1000 < x)) = true ∧ needA.all (fun x => decide (1000 < x)) = true := by decide

/-- transfer word: 0 = FORBIDDEN (every theorem above compiles in this file). -/
def transferWord : Nat := 0
theorem transfer_forbidden : transferWord = 0 := rfl

/-- budget at z 0 on the consistent rule: E (per mille, floor) against A (ceil): canonical 481 > 344, alt 594 > 344:
    the field would need negative charge (INFEASIBLE AT z = 0). FXG11's own cell: 217 / 305 < 343 (feasible). -/
def infeasible (E A : Nat) : Bool := decide (A < E)
theorem budget_z0 : infeasible 481 344 = true ∧ infeasible 594 344 = true := by decide
theorem budget_fxg11_cell : infeasible 217 343 = false ∧ infeasible 305 343 = false := by decide
/-- z 0.3 (the lens epoch): E 234 / 313 < A 438 (feasible there); z_x (per mille) 1121 / 1430 < 1089000: LATE. -/
theorem budget_z03 : infeasible 234 438 = false ∧ infeasible 313 438 = false := by decide
theorem late : 1121 < 1089000 ∧ 1430 < 1089000 := by decide

/-- graded rows, primary layout (per mille): G-H5c dchi2 380 / 269 <= 4000; G-H5a |amp| (1e-4) 120 / 70 <= 723;
    G-H6 T^2 1386 / 1571 >= 835 and sigma8 rises (loss <= 0). -/
def rowsPass (dchi2 amp t2 : Nat) : Bool := decide (dchi2 ≤ 4000) && decide (amp ≤ 723) && decide (835 ≤ t2)
theorem rows_canonical : rowsPass 380 120 1386 = true := by decide
theorem rows_alt : rowsPass 269 70 1571 = true := by decide

/-- G11a, registered KRR W1 with the depleted field (chi2 x 100; line 7368; G1M inside 2 sigma?):
    canonical 12934, G1M +5.6 s; alt 9736, G1M +3.9 s. Without the depletion (FXG11 A2): 12890 / 9625, also failing. -/
def g11aPass (chi2c : Nat) (g1mInside : Bool) : Bool := decide (chi2c ≤ 7368) && g1mInside
theorem g11a_depleted : g11aPass 12934 false = false ∧ g11aPass 9736 false = false := by decide
theorem g11a_without : g11aPass 12890 false = false ∧ g11aPass 9625 false = false := by decide
/-- budget word: 0 = PAYABLE iff feasible at every z and every graded row passes; here infeasible at z 0 and G11a fails. -/
def budgetWord (feasibleAllZ rows : Bool) : Nat := if feasibleAllZ && rows then 0 else 1
theorem budget_unpayable : budgetWord (!infeasible 481 344) (rowsPass 380 120 1386 && g11aPass 12934 false) = 1 ∧
    budgetWord (!infeasible 594 344) (rowsPass 269 70 1571 && g11aPass 9736 false) = 1 := by decide

end FDP1
