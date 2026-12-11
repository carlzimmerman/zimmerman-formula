import NVA1_D_Ctrl
import HIL1_Cert
import HIL1_Witness

/-!
# NVA1 part D, file 3: the HIL1 controls and the master theorems (GRAVCERT, FPC1 full chain, HIL1's C5)

Lane NVA1, part D. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.

* `bumpVar`: an explicit `HIL1.A7s.VarOKs` variation on the hole's chart domain `D6 (US 1 0)` (a smooth bump of
  radii 1/8, 1/4 about x0 = (0, 4, 1, 0) in every inverse-metric slot), not zero at x0.
* `w_hilbert_variation`: Carroll (4.66) on the chart applied to the hole's inverse metric and that variation.
* `w_total_action_stationary`: the total first variation vanishes for that variation with W(x) = x^2, F(x) = x
  (neither zero), gamma = mu = K = 1.
* `w_gravity_certified_from_action_lawOn`, `w_gravity_certified_lawOn`: the masters on models whose W = F is the
  record's law function x - log(1 + x) (not zero), with mu_K = gamma = 1; `w_full_chain`: FPC1's master on A16's
  `fullWitness`.
-/

noncomputable section
namespace NVA1.D
open BHS1.A5 BHS1.A6 BHS1.A7 HIL1 HIL1.A7s

/-! ## the chart domains are not empty -/

theorem x0_mem_Uall : x0 ∈ D6 GRAVCERT.Horizon.Uall := by
  refine ⟨?_, x0_mem.2⟩
  rw [x0_1]; show (0:ℝ) < 4; norm_num

theorem D6_Uall_nonempty : (D6 GRAVCERT.Horizon.Uall).Nonempty := ⟨x0, x0_mem_Uall⟩

/-! ## an explicit smooth variation with compact support in the chart -/

def bump0 : ContDiffBump x0 := ⟨1 / 8, 1 / 4, by norm_num, by norm_num⟩

theorem ball_sub : Metric.closedBall x0 (1 / 4) ⊆ D6 (US 1 0) := by
  intro y hy
  rw [Metric.mem_closedBall, dist_eq_norm] at hy
  have c1 : |y 1 - 4| ≤ 1 / 4 := by
    have h := norm_le_pi_norm (y - x0) 1
    rw [Pi.sub_apply, x0_1, Real.norm_eq_abs] at h; linarith
  have c2 : |y 2 - 1| ≤ 1 / 4 := by
    have h := norm_le_pi_norm (y - x0) 2
    rw [Pi.sub_apply, x0_2, Real.norm_eq_abs] at h; linarith
  obtain ⟨a1, b1⟩ := abs_le.mp c1
  obtain ⟨a2, b2⟩ := abs_le.mp c2
  have hy1 : 0 < y 1 := by linarith
  have hd : 2 * 1 / y 1 < 1 := by rw [div_lt_one hy1]; linarith
  have hd0 : 0 < 2 * 1 / y 1 := by positivity
  refine ⟨⟨hy1, ?_, ?_⟩, ?_⟩
  · unfold fS; simp only [zero_mul, zero_div, sub_zero]; linarith
  · unfold fS; simp only [zero_mul, zero_div, sub_zero]; linarith
  · exact Real.sin_pos_of_pos_of_lt_pi (by linarith) (by linarith [Real.pi_gt_three])

/-- the variation: the bump in every inverse-metric slot, zero clock, P and lambda variations. -/
def bumpVar : Var := ⟨fun _ _ => (bump0 : X → ℝ), 0, fun _ => 0, 0⟩

theorem bumpVar_ok : VarOKs 1 0 bumpVar (Metric.closedBall x0 (1 / 4)) := by
  have hsupp : tsupport (bump0 : X → ℝ) ⊆ Metric.closedBall x0 (1 / 4) := by rw [bump0.tsupport_eq]; rfl
  have h0 : ∀ {f : X → ℝ}, f = 0 → tsupport f ⊆ Metric.closedBall x0 (1 / 4) := by
    intro f hf; subst hf; simp
  exact
    { cG := fun _ _ => bump0.contDiff
      cT := contDiff_const
      cP := fun _ => contDiff_const
      cl := contDiff_const
      hK := isCompact_closedBall x0 (1 / 4)
      hKD := ball_sub
      sG := fun _ _ => hsupp
      sT := h0 rfl
      sP := fun _ => h0 rfl
      sl := h0 rfl }

theorem bumpVar_symm : ∀ a b x, bumpVar.G a b x = bumpVar.G b a x := fun _ _ _ => rfl

/-- the variation is not zero: its (0, 0) inverse-metric entry is 1 at x0. -/
theorem bumpVar_ne : bumpVar.G 0 0 x0 ≠ 0 := by
  show bump0 x0 ≠ 0
  rw [bump0.one_of_mem_closedBall (Metric.mem_closedBall_self (by show (0:ℝ) ≤ 1 / 8; norm_num))]
  exact one_ne_zero

/-- the explicit variation as an HIL1 `Variation` of the hole's inverse metric. -/
theorem bumpVar_variation : Variation (D6 (US 1 0)) bumpVar.G (Metric.closedBall x0 (1 / 4)) :=
  variation_of_varOKs bumpVar_ok bumpVar_symm

/-! ## the HIL1 controls -/

/-- `HIL1.hilbert_variation` (H2), all hypotheses met at once: the hole's background on its chart and the explicit
non-zero variation. -/
theorem w_hilbert_variation :
    HasDerivAt (dS 0 1 (giS 1 1 0) bumpVar.G)
      (∫ x, ∑ m, ∑ n, sq (giS 1 1 0) x * EinG (giS 1 1 0) 0 m n x / (4 * 1) * bumpVar.G m n x) 0 :=
  hilbert_variation (sds_background (s := 1) (M := 1) (Lam := 0)) bumpVar_variation 0 1

/-- the same on the flat background with Lambda = 1 (a background that is not a solution). -/
theorem w_hilbert_variation_flat : True := by
  obtain ⟨dG, Kc, hV, -⟩ := variation_nontrivial (U := Set.univ) isOpen_univ (Set.mem_univ x0)
  have := hilbert_variation etaF_background hV 1 1
  trivial

/-- `HIL1.total_action_stationary` (S5), all hypotheses met at once with W(x) = x^2, F(x) = x, gamma = 1, the
explicit non-zero variation. -/
theorem w_total_action_stationary :
    HasDerivAt (fun ε => dS 0 1 (giS 1 1 0) bumpVar.G ε +
      ∫ x, BHS1.A7.Phi 1 1 1 (fun x => x ^ 2) (fun x => x) (vS 1 1 0) bumpVar (ε, x)) 0 0 :=
  total_action_stationary (s := 1) (M := 1) (Lam := 0) (by norm_num) 1 1 1 (W := fun x => x ^ 2) (F := fun x => x)
    (dF0 := 1) (continuous_pow 2) continuous_id hW2 (by norm_num) hF1 (by norm_num) bumpVar_ok bumpVar_symm

theorem W2_ne : (fun x : ℝ => x ^ 2) ≠ fun _ => 0 := fun h => by have := congrFun h 1; norm_num at this
theorem F1_ne : (fun x : ℝ => x) ≠ fun _ => 0 := fun h => by have := congrFun h 1; norm_num at this

/-- `HIL1.varOKs_nontrivial` applied to the explicit non-empty chart domain. -/
theorem w_varOKs_nontrivial : True := by
  have := varOKs_nontrivial (M := 1) (Lam := 0) D6_US_nonempty
  trivial

/-! ## the masters with the law on -/

/-- `HIL1.gravity_certified_from_action` on a `GravPremisesA` whose W and F are the law function (not zero),
mu_K = gamma = 1, over A16's `fullWitness`, on each footing. -/
theorem w_gravity_certified_from_action_lawOn (f : DRV1.Footing) :
    ∃ P : GravPremisesA, P.footing = f ∧ P.W = GCW1.lawJ ∧ P.F = GCW1.lawJ ∧ P.F ≠ (fun _ => 0) ∧
      P.muK = 1 ∧ P.gam = 1 ∧
      (GRAVCERT.PremiseList P.toGrav ∧ GRAVCERT.ClassicalAnchors P.toGrav ∧ GRAVCERT.BHChart P.toGrav ∧
        GRAVCERT.BHObservables P.toGrav ∧ GRAVCERT.WeakFieldLaw P.toGrav ∧ GRAVCERT.HorizonChart P.toGrav ∧
        GRAVCERT.Boundary P.toGrav) := by
  obtain ⟨SP, hf⟩ := FPC1FS.static_consistent f
  let P := mkGravA (FPC1Full.fullWitness SP (ρ := 1) (m := 1) (μ := 1) one_pos one_pos one_pos)
    1 one_pos 0 le_rfl 1 (by norm_num) 1 zero_le_one 1 GCW1.lawJ GCW1.lawJ 0 GCW1.lawJ_zero GCW1.lawJ_hasDeriv
    GCW1.lawJ_zero GCW1.lawJ_hasDeriv
  exact ⟨P, hf, rfl, rfl, fun h => GCW1.lawJ_one_ne (congrFun h 1), rfl, rfl, gravity_certified_from_action P⟩

/-- `GRAVCERT.gravity_certified` on GCW1's `mkGrav` with the law on, Lambda = 1/10, mu_K = gamma = 1. -/
theorem w_gravity_certified_lawOn (f : DRV1.Footing) :
    ∃ P : GRAVCERT.GravPremises, P.footing = f ∧ P.F = GCW1.lawJ ∧ P.F ≠ (fun _ => 0) ∧ P.Lam = 1 / 10 ∧
      (GRAVCERT.PremiseList P ∧ GRAVCERT.ClassicalAnchors P ∧ GRAVCERT.BHChart P ∧ GRAVCERT.BHObservables P ∧
        GRAVCERT.WeakFieldLaw P ∧ GRAVCERT.HorizonChart P ∧ GRAVCERT.Boundary P) := by
  obtain ⟨SP, hf⟩ := FPC1FS.static_consistent f
  let P := GCW1.mkGrav (FPC1Full.fullWitness SP (ρ := 1) (m := 1) (μ := 1) one_pos one_pos one_pos)
    1 one_pos (1 / 10) (by norm_num) 1 (by norm_num) 1 zero_le_one 1 GCW1.lawJ GCW1.lawJ 0 GCW1.lawJ_zero
    GCW1.lawJ_hasDeriv GCW1.lawJ_zero GCW1.lawJ_hasDeriv
  exact ⟨P, hf, rfl, fun h => GCW1.lawJ_one_ne (congrFun h 1), rfl, GRAVCERT.gravity_certified P⟩

/-- GCW1's own models (law off and law on) re-applied. -/
theorem w_gcw1_models (f : DRV1.Footing) : True := by
  have := GCW1.gravity_certified_nonvacuous f
  have := GCW1.gravPremises_law_on f
  have := gravity_certified_from_action_nonvacuous f
  trivial

/-- FPC1's full-chain master `FPC1Full.full_chain` on A16's `fullWitness`, on each footing. -/
theorem w_full_chain (f : DRV1.Footing) :
    ∃ F : FPC1Full.FullPremises, F.footing = f ∧ F.X = 541 / 100 ∧ 0 < F.B0 ∧
      (FPC1Full.BackgroundHolds F ∧ FPC1Full.ClockFRWHolds F ∧ FPC1Full.StaticAll F ∧
        (∀ E0 : FPC1.EinsteinFRW F.G F.H0 F.X, FPC1FS.SeamHolds F.toStaticPremises E0 F.μc) ∧
        FPC1Full.JeansHolds F ∧ FPC1Closed.ScopeHolds) := by
  obtain ⟨SP, hf⟩ := FPC1FS.static_consistent f
  let F := FPC1Full.fullWitness SP (ρ := 1) (m := 1) (μ := 1) one_pos one_pos one_pos
  exact ⟨F, hf, SP.X_measured, one_pos, FPC1Full.full_chain F⟩

end NVA1.D
end
