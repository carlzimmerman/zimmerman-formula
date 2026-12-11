import NVA1_D_HIL
import BHS1.Motion
import BHS1.H.Interior
import HCK1_A4
import HIL1_Alg

/-!
# NVA1 part D, file 5: SC4 instances for the black-hole and held-clock lanes (theorems with five or more hypotheses)

Lane NVA1, part D. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.

Each theorem is applied to explicit arguments meeting all its hypotheses at once (no contradiction among them).
The horizon point (r = 2, M = 1, Lambda = 0) and an interior point (r = 1) show the sets `fS = 0` and `fS < 0` asked by
`BHS1H.A9.stealth_at_horizon` and `stealth_inside` are not empty.
-/

noncomputable section
namespace NVA1.D

/-- `BHS1.junction_sign` (six hypotheses). -/
theorem sc4_junction_sign : True := by
  have := BHS1.junction_sign 2 1 2 1 2 1 1 1 1 one_ne_zero (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num)
  trivial

/-- the point of `D (US 1 0)` (BHS1 A5's chart, sin ≠ 0). -/
theorem x0_mem_D : x0 ∈ BHS1.A5.D (BHS1.A5.US 1 0) := ⟨x0_mem.1, x0_mem.2.ne'⟩
theorem x0_mem_DUall : x0 ∈ BHS1.A5.D GRAVCERT.Horizon.Uall := ⟨x0_mem_Uall.1, x0_mem.2.ne'⟩

/-- `BHS1.A5.stealth_covariant` (five hypotheses), W = F = dW = x^2, dF = id, e = coordinate functions. -/
theorem sc4_stealth_covariant : True := by
  have := BHS1.A5.stealth_covariant (s := 1) (M := 1) (Lam := 0) (by norm_num) 1 1 1 one_ne_zero
    (fun x => x ^ 2) (fun x => x ^ 2) (fun x => x) (fun x => x ^ 2) (by norm_num) (by norm_num) (by norm_num)
    (fun i y => y i) x0_mem_D
  trivial

/-- `BHS1.A5.stealth_solves_A_covariant`: the named premise `CovariantELForm` is met with SolvesA := True. -/
theorem sc4_stealth_solves_A_covariant : True := by
  have := BHS1.A5.stealth_solves_A_covariant (s := 1) (M := 1) (Lam := 0) (by norm_num) 1 1 1 one_ne_zero
    (fun x => x ^ 2) (fun x => x ^ 2) (fun x => x) (fun x => x ^ 2) (by norm_num) (by norm_num) (by norm_num)
    (fun i y => y i) (SolvesA := True) (fun _ => trivial)
  trivial

/-- the horizon point: r = 2 with M = 1, Lambda = 0. -/
def xh : BHS1H.A5.X := ![0, 2, 1, 0]
def xi : BHS1H.A5.X := ![0, 1, 1, 0]
theorem sin1_ne : Real.sin 1 ≠ 0 :=
  (Real.sin_pos_of_pos_of_lt_pi one_pos (by linarith [Real.pi_gt_three])).ne'

/-- `BHS1H.A9.stealth_at_horizon` (eight hypotheses, among them fS = 0). -/
theorem sc4_stealth_at_horizon : True := by
  have := BHS1H.A9.stealth_at_horizon (s := 1) (M := 1) (Lam := 0) (by norm_num) 1 1 1 one_ne_zero
    (fun x => x ^ 2) (fun x => x ^ 2) (fun x => x) (fun x => x ^ 2) (by norm_num) (by norm_num) (by norm_num)
    (fun i y => y i) (x := xh) (by show (0:ℝ) < 2; norm_num)
    (by show BHS1H.A5.fS 1 0 2 = 0; norm_num [BHS1H.A5.fS]) (by show Real.sin 1 ≠ 0; exact sin1_ne)
  trivial

/-- `BHS1H.A9.stealth_inside` (eight hypotheses, among them fS < 0). -/
theorem sc4_stealth_inside : True := by
  have := BHS1H.A9.stealth_inside (s := 1) (M := 1) (Lam := 0) (by norm_num) 1 1 1 one_ne_zero
    (fun x => x ^ 2) (fun x => x ^ 2) (fun x => x) (fun x => x ^ 2) (by norm_num) (by norm_num) (by norm_num)
    (fun i y => y i) (x := xi) (by show (0:ℝ) < 1; norm_num)
    (by show BHS1H.A5.fS 1 0 1 < 0; norm_num [BHS1H.A5.fS]) (by show Real.sin 1 ≠ 0; exact sin1_ne)
  trivial

/-- `HCK1A4.N1_Qlt1_Pi_pos` (five hypotheses): b = mu = 1, Q = 1/2, Pi = 1/4. -/
theorem sc4_N1_Qlt1_Pi_pos : (0:ℝ) < 1 / 4 :=
  HCK1A4.N1_Qlt1_Pi_pos 1 1 (1 / 2) (1 / 4) one_pos one_pos (by norm_num) (by norm_num) (by norm_num)

/-- `BHR1.rinfl_over_rM_sq` (five hypotheses) and `BHR1.dS_over_U` (six): all parameters 1. -/
theorem sc4_bhr1 : True := by
  have := BHR1.rinfl_over_rM_sq 1 1 1 1 1 one_pos one_pos one_pos one_pos one_pos
  have := BHR1.dS_over_U 1 1 1 1 1 1 one_pos one_pos one_pos one_pos one_pos one_pos
  trivial

/-! the HIL1 algebra identities (five or six hypotheses), on the Minkowski matrix with non-zero data -/

def eta4 : BHS1.A6.M4 := fun a b => if a = b then (if a = 0 then -1 else 1) else 0
def ones3 : HIL1.T3 := fun _ _ _ => 1
def dgOnes : Fin 4 → BHS1.A6.M4 := fun _ _ _ => 1

theorem eta4_symm : ∀ a b, eta4 a b = eta4 b a := by
  intro a b; unfold eta4; split_ifs <;> simp_all
theorem eta4_inv : ∀ a c, ∑ b, eta4 a b * eta4 b c = if a = c then 1 else 0 := by
  intro a c; fin_cases a <;> fin_cases c <;> simp [eta4, Fin.sum_univ_four]

theorem sc4_jacobi_trace : True := by
  have := HIL1.jacobi_trace eta4 eta4 dgOnes (fun e a b => -∑ m, ∑ n, eta4 a m * dgOnes e m n * eta4 n b)
    eta4_symm eta4_symm eta4_inv (fun _ _ _ => rfl) (fun _ _ _ => rfl) 0
  trivial

theorem sc4_pal_ii : True := by
  have := HIL1.pal_ii eta4 (fun e b c => -∑ d, (ones3 b e d * eta4 d c + ones3 c e d * eta4 b d)) ones3 ones3
    (fun a => ∑ b, ones3 b b a) eta4_symm (fun _ _ _ => rfl) (fun _ _ _ => rfl) (fun _ _ _ => rfl) (fun _ => rfl)
  trivial

theorem sc4_palatini_alg : True := by
  have := HIL1.palatini_alg eta4 (fun e b c => -∑ d, (ones3 b e d * eta4 d c + ones3 c e d * eta4 b d)) ones3 ones3
    (fun _ => ones3) (fun a => ∑ b, ones3 b b a) eta4_symm (fun _ _ _ => rfl) (fun _ _ _ => rfl)
    (fun _ _ _ _ => rfl) (fun _ _ _ => rfl) (fun _ => rfl)
  trivial

/-! GRAVCERT's horizon-chart theorems, with the Einstein expression as `ELgrav` (GCW1 `hilbert_canon`) -/

theorem sc4_stealth_covariant_all : True := by
  have := GRAVCERT.Horizon.stealth_covariant_all (s := 1) (M := 1) (Lam := 0) (by norm_num) one_pos le_rfl 1 1 1
    one_ne_zero (fun x => x ^ 2) (fun x => x ^ 2) (fun x => x) (fun x => x ^ 2) (by norm_num) (by norm_num)
    (by norm_num) (fun i y => y i) x0_mem_DUall
  trivial

theorem sc4_stealth_solves_A_hilbert_all : True := by
  have := GRAVCERT.Horizon.stealth_solves_A_hilbert_all (s := 1) (M := 1) (Lam := 0) (by norm_num) one_pos le_rfl
    1 1 1 (fun x => x ^ 2) (fun x => x) 1 hW2 (by norm_num) hF1 (by norm_num) _ (GCW1.hilbert_canon 1 1 0 1)
  trivial

theorem sc4_s18_chart : True := by
  have := GRAVCERT.Horizon.s18_chart (s := 1) (M := 1) (Lam := 0) (by norm_num) one_pos le_rfl
    1 1 1 (fun x => x ^ 2) (fun x => x) 1 hW2 (by norm_num) hF1 (by norm_num) _ (GCW1.hilbert_canon 1 1 0 1)
  trivial

/-- `GCW1.bh_extension_free` (six hypotheses) over A16's `fullWitness`, with the law on. -/
theorem sc4_bh_extension_free (f : DRV1.Footing) : True := by
  obtain ⟨SP, -⟩ := FPC1FS.static_consistent f
  have := GCW1.bh_extension_free (FPC1Full.fullWitness SP (ρ := 1) (m := 1) (μ := 1) one_pos one_pos one_pos)
    1 one_pos (1 / 10) (by norm_num) 1 (by norm_num) 1 zero_le_one 1 GCW1.lawJ GCW1.lawJ 0 GCW1.lawJ_zero
    GCW1.lawJ_hasDeriv GCW1.lawJ_zero GCW1.lawJ_hasDeriv
  trivial

/-! ## `BHS1H.A9.stationary_on_wide_domain` (BHS1/H/Interior.lean) quantifies over `BHS1H.A7.VarOK`: DEGENERATE -/

def zeroVarH : BHS1H.A7.Var := ⟨fun _ _ _ => 0, fun _ => 0, fun _ _ => 0, fun _ => 0⟩

theorem varOKH_zero_mem (M Lam : ℝ) : BHS1H.A7.VarOK M Lam zeroVarH ∅ where
  cG := fun _ _ => contDiff_const
  cT := contDiff_const
  cP := fun _ => contDiff_const
  cl := contDiff_const
  hK := isCompact_empty
  hKD := Set.empty_subset _
  sG := fun _ _ => by simp [zeroVarH]
  sT := by simp [zeroVarH]
  sP := fun _ => by simp [zeroVarH]
  sl := by simp [zeroVarH]

/-- the copy's cited premise holds for the zero functional. -/
theorem hilbertIntegratedH_zero (s M Lam K : ℝ) : BHS1H.A7.HilbertIntegrated s M Lam K (fun _ => 0) := by
  intro δ Kset hok _
  have hz := (varOKH_trivial hok).1
  simp [hz]

/-- the theorem's hypotheses are met, and (by `varOKH_trivial`) only at the zero variation. -/
theorem d_stationary_on_wide_domain : True := by
  have := BHS1H.A9.stationary_on_wide_domain (s := 1) (M := 1) (Lam := 0) (gam := 1) (dF0 := 1) (K' := 1)
    (by norm_num) 1 (W := fun x => x ^ 2) (F := fun x => x) (continuous_pow 2) continuous_id hW2 (by norm_num) hF1
    (by norm_num) (fun _ => 0) (hilbertIntegratedH_zero 1 1 0 1) (varOKH_zero_mem 1 0) (fun _ _ _ => rfl)
  trivial

end NVA1.D
end
