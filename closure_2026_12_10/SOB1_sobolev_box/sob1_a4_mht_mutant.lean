import SOB1

open Real Filter Topology ContinuousLinearMap

namespace SOB1.Torus

theorem torus_HT_twin (H : Fin 3 → Fin 3 → ℝ) {δ K : ℝ} (hδ : 0 < δ) (hδK : δ ≤ K⁻¹)
    (hH : ∀ v, δ * ∑ i, v i ^ 2 ≤ quadF H v ∧ quadF H v ≤ K⁻¹ * ∑ i, v i ^ 2) :
    0 ≤ (cdiagUnit (tauT H) hδ hδK (fun m => (tau_bounds H hH m).1) (fun m => (tau_bounds H hH m).2)
      : C2 Lam →L[ℂ] C2 Lam) ∧
    (δ : ℂ) • (1 : C2 Lam →L[ℂ] C2 Lam) ≤ (cdiagUnit (tauT H) hδ hδK (fun m => (tau_bounds H hH m).1)
      (fun m => (tau_bounds H hH m).2) : C2 Lam →L[ℂ] C2 Lam) ∧
    (cdiagUnit (tauT H) hδ hδK (fun m => (tau_bounds H hH m).1) (fun m => (tau_bounds H hH m).2)
      : C2 Lam →L[ℂ] C2 Lam) ≤ (δ / 2 : ℂ) • (1 : C2 Lam →L[ℂ] C2 Lam) := by
  exact diag_HT (tauT H) hδ hδK _ _

end SOB1.Torus
