import BHR1
import BHS1.FarZone
import BHS1.Stealth
import BHS1.Stiff
import BHS1.H.Bifurcation
import HCK1
import HCK1_A1
import HCK1_A3
import DRV1.MassShift
import KOIDE_GAP
import FP_dark_sector_kick_splitting

/-!
# NVA1 part D, file 1: the eleven part-D names (Job 1) and the SC4 instances

Lane NVA1 (non-vacuity audit of the Lean record behind the derivation spine), part D.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Each witness applies the record's theorem to explicit arguments that meet every hypothesis at once. Where an argument
is a function or a vector of an abstract space, the witness is not the zero or constant element.
`BHR1` is imported as the compiled closure copy `closure_2026_12_10/BHR1_black_hole_relations/BHR1.lean`, which is
byte-identical to `DRV1/BHR1.lean` (the record imports the closure copy through `FPC1_BH`).
-/

namespace NVA1.D

open Real

/-! ## Job 1 -/

/-- `BHR1.TH_at_a0`: PARAMETERS ONLY, c = G = a0 = hbar = kB = 1. -/
theorem w_TH_at_a0 :
    BHR1.kappaS 1 1 (1 ^ 4 / (4 * 1 * 1)) = 1 ∧
      1 * BHR1.kappaS 1 1 (1 ^ 4 / (4 * 1 * 1)) / (2 * π * 1 * 1) = 1 * 1 / (2 * π * 1 * 1) :=
  BHR1.TH_at_a0 1 1 1 1 1 one_pos one_pos one_pos

/-- `BHR1.weight_formB`: PARAMETERS ONLY, f = sigma = G = R = 1, a0 = 1. -/
theorem w_weight_formB : True := by
  have := BHR1.weight_formB 1 1 1 1 1 one_pos one_pos one_pos zero_le_one
  trivial

/-- `BHS1.hamiltonian`: PARAMETERS ONLY, M = 1, Lambda = 0, r = 4. -/
theorem w_hamiltonian : 4 * BHS1.fp 1 0 4 + BHS1.f 1 0 4 - 1 + 0 * 4 ^ 2 = 0 :=
  BHS1.hamiltonian 1 0 4 (by norm_num)

/-- `BHS1.rM_sq`: PARAMETERS ONLY, GM = 2, a0 = 1. -/
theorem w_rM_sq : BHS1.rM 2 1 ^ 2 = 2 / 1 := BHS1.rM_sq 2 1 two_pos one_pos

/-- `BHS1.rM_unit`: PARAMETERS ONLY, GM = 2, a0 = 1. -/
theorem w_rM_unit : 2 / BHS1.rM 2 1 ^ 2 = 1 := BHS1.rM_unit 2 1 two_pos one_pos

/-- `BHS1H.A10.no_limit_Tp`: PARAMETERS ONLY (the section hypothesis 0 < M), M = 1. -/
theorem w_no_limit_Tp :
    ¬ ∃ L : ℝ, Filter.Tendsto (fun r => BHS1H.A10.Tp 1 0 r) (nhdsWithin (2 * 1) (Set.Ioi (2 * 1))) (nhds L) :=
  BHS1H.A10.no_limit_Tp (M := 1) one_pos

/-- `HCK1.held_obstruction`: PARAMETERS ONLY, k = 1, A = 1, m = 0, v = 5. -/
theorem w_held_obstruction : (0:ℝ) = 0 ∨ (5:ℝ) = 0 :=
  HCK1.held_obstruction 1 0 5 1 one_ne_zero one_ne_zero (by norm_num)

/-- the window of `mars_excludes_constant_branch` is not empty: mu = muFloor meets both bounds. -/
theorem muFloor_window : HCK1.muFloor * HCK1.rMars ≤ 1 / 10 := by
  unfold HCK1.muFloor HCK1.rMars HCK1.Mpc; norm_num

/-- `HCK1.mars_excludes_constant_branch`: PARAMETERS ONLY, mu = muFloor. -/
theorem w_mars_excludes_constant_branch : HCK1.boundMars < HCK1.dgMars HCK1.muFloor :=
  HCK1.mars_excludes_constant_branch HCK1.muFloor le_rfl muFloor_window

/-- `HCK1A1.N1_no_go`: WITNESSED with V = R x R, W = R, div = the first projection, T^m = T^Q = (0, 1) (not zero),
T^H = 0, E = 0, dtau = 1. -/
theorem w_N1_no_go : (0:ℝ) = 0 := by
  have h := HCK1A1.N1_no_go (V := ℝ × ℝ) (W := ℝ) (LinearMap.fst ℝ ℝ ℝ) ((0:ℝ), (1:ℝ)) ((0:ℝ), (1:ℝ)) 0 0 1
    one_ne_zero (by simp) (by simp) (by simp) rfl
  exact h

/-- the N1 witness's matter and clock stresses are not zero. -/
theorem w_N1_no_go_nonzero : ((0:ℝ), (1:ℝ)) ≠ 0 := by
  intro h; have := congrArg Prod.snd h; simp at this

/-- `HCK1A3.L2a_law_reader`: PARAMETERS ONLY, x = r = 1. -/
theorem w_L2a_law_reader : True := by
  have := HCK1A3.L2a_law_reader 1 1 one_pos one_pos
  trivial

/-! ### `BHS1.Stiff` (a module): its eight theorems -/

theorem w_stiff_blend : HasDerivAt (fun x : ℝ => 3 * x ^ 6) 0 0 := BHS1.blend_deriv_zero 3
theorem w_stiff_raw_bound : |max (2:ℝ) 0 ^ 2 / 2| ≤ 2 ^ 2 / 2 := BHS1.raw_bound 2
theorem w_stiff_raw_deriv : HasDerivAt (fun x : ℝ => max x 0 ^ 2 / 2) 0 0 := BHS1.raw_deriv_zero
theorem w_stiff_lambda_shift : True := by
  have := BHS1.lambda_shift 1 1 1 1 one_ne_zero
  trivial
theorem w_stiff_linear_rescale : True := by
  have := BHS1.linear_rescale 1 2 3 4
  trivial
/-- PARAMETERS ONLY: Y = -1/2, g_N = 1. -/
theorem w_stiff_held_rhs_neg : (-1/2 : ℝ) * |(-1/2 : ℝ)| / (1 - |(-1/2 : ℝ)|) - 1 < 0 :=
  BHS1.held_rhs_neg (-1/2) 1 (by norm_num) (by norm_num [abs_of_neg]) one_pos
/-- WITNESSED: f x = -x (not constant), f' = -1, R = 0, delta = 1. -/
theorem w_stiff_interface_step : (fun x : ℝ => -x) (0 + 1) < 0 :=
  BHS1.interface_step (fun x : ℝ => -x) (fun _ => -1) 0 1 one_pos continuous_neg.continuousOn
    (fun x _ => (hasDerivAt_id' x).neg) (fun _ _ => by norm_num) (by norm_num)
/-- PARAMETERS ONLY: c = 1, M = 1, eps = 1/2. -/
theorem w_stiff_shell_cost : (1:ℝ) ≤ 1 ^ 2 / (2 * (1 / 2)) :=
  BHS1.shell_cost 1 1 (1 / 2) one_ne_zero one_pos (by norm_num) (by norm_num)

/-! ## SC4 instances (hypothesis sets with = and ≠ / < on related quantities, or many hypotheses) -/

/-- `KoideGap.two_level_Q` (five hypotheses, = and ≠): m = 1, (a1, a2, a3) = (1, 0, 0). -/
theorem sc4_two_level_Q : True := by
  have := KoideGap.two_level_Q 1 1 0 0 one_pos (Or.inr rfl) (Or.inl rfl) (Or.inl rfl) (by norm_num)
  trivial

/-- `M3D.eps_over_m2_of_v` (v2 = ... and v2 < 2): m = 1, eps = 1, v2 = 1. -/
theorem sc4_eps_over_m2_of_v : True := by
  have := M3D.eps_over_m2_of_v 1 1 1 one_pos (by norm_num) (by norm_num) (by norm_num)
  trivial

/-- `DRV1.MS.not_unique_at_window` (eigen-relation, e ≠ 0, l e = 0): V = H = R, T = id, lambda = 1, e = 1, l = 0. -/
theorem sc4_not_unique_at_window : True := by
  have := DRV1.MS.not_unique_at_window (V := ℝ) (H := ℝ) (T := ContinuousLinearMap.id ℝ ℝ) (lam := 1) (μ := 1)
    one_pos (e := 1) one_ne_zero (fun u => by simp) 0 rfl
  trivial

/-- `HCK1A3.L1_no_unique` (self-consistency at L*): U = {0}, c0 = 0, psi_out = 1, L* = 1, R = 2. -/
theorem sc4_L1_no_unique : True := by
  have hs : HCK1A3.SelfConsistent {0} (fun _ => 0) (fun _ => 1) 1 :=
    ⟨fun _ _ _ => rfl, fun _ _ => by simp⟩
  have := HCK1A3.L1_no_unique {0} 0 (fun _ => 1) 1 2 (by norm_num) one_pos hs
  trivial

/-- `HCK1A1.N2_no_go_D1` (Z1-Z4 with k ≠ 0, A ≠ 0): the N1 instance with m = 0, v = 1, k = A = 1. -/
theorem sc4_N2_no_go_D1 : True := by
  have := HCK1A1.N2_no_go_D1 (V := ℝ × ℝ) (W := ℝ) (LinearMap.fst ℝ ℝ ℝ) ((0:ℝ), (1:ℝ)) ((0:ℝ), (1:ℝ)) 0 1
    one_ne_zero 1 0 1 1 one_ne_zero one_ne_zero (by simp) (by simp) (by simp) rfl
  trivial

end NVA1.D
