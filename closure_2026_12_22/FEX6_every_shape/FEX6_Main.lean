import FEX6_A
import FEX6_B
import FEX6_H
import FEX6_C
import FEX6_F
import FEX6_D
import FEX6_V

/-! FEX6: the six targets, for every K, with no premise and no cited theorem, and what they say with G and a0 written out. -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
open Astra63.Gap (Space)
namespace FEX6
open FEX1 (Test Potential Solves)
open FEX2 (Isolated law)

theorem fluxHolder_all : FluxHolder := fluxHolder unitDecay campanato
theorem fluxFar_all (K : SOB1.Coef) : FluxFar K := fluxFar fluxHolder_all lowMean K

/-- target 1 -/
theorem edges_all (K : SOB1.Coef) : Edges K := edges unitDecay K
/-- target 2 -/
theorem oneFieldEveryBody_all (K : SOB1.Coef) : OneFieldEveryBody K := oneFieldEveryBody K (bodyField boundedSource K) (edges_all K)
/-- target 3 -/
theorem flatFarAway_all (K : SOB1.Coef) : FlatFarAway K := flatFarAway K (fluxFar_all K)
/-- target 4 -/
theorem noSelfForce_all (K : SOB1.Coef) : NoSelfForce K := noSelfForce K (stress K) (edges_all K) (flatFarAway_all K)
/-- target 5 -/
theorem noSelfTorque_all (K : SOB1.Coef) : NoSelfTorque K := noSelfTorque K (stress K) (edges_all K) (flatFarAway_all K)
/-- target 6 -/
theorem virial_all (K : SOB1.Coef) : Virial K := virial K (stress K) (edges_all K) (flatFarAway_all K)

lemma law_d (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) : d (law G a0 hG ha) = (4 * Real.pi * G)⁻¹ := FEX2.law_d G a0 hG ha

lemma law_flat (G a0 M : ℝ) (hG : 0 < G) (ha : 0 < a0) : flat (law G a0 hG ha) M = √(G * M * a0) := by
  have hp := Real.pi_pos
  unfold flat; rw [law_d]
  congr 1
  change a0 * M / (4 * Real.pi * (4 * Real.pi * G)⁻¹) = _
  field_simp

/-- r times the pull towards the origin tends to sqrt(G M a0): the square of the circular speed far from a body of any shape -/
theorem speed (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) {ρ : Space → ℝ} {g : Space → Space} (h : Body ρ) (h0 : ∀ x, 0 ≤ ρ x) (hi : Isolated (law G a0 hG ha) ρ g) (hc : Continuous g) :
    Tendsto (fun x : Space => inner ℝ (g x) x) (cocompact Space) (𝓝 √(G * (∫ y, ρ y) * a0)) := by
  have h1 := flatFarAway_all _ ρ g h h0 hi hc
  rw [law_flat] at h1
  rw [tendsto_iff_norm_sub_tendsto_zero]
  refine squeeze_zero' (Eventually.of_forall fun x => norm_nonneg _) ?_ (tendsto_zero_iff_norm_tendsto_zero.1 h1)
  have hne : ∀ᶠ x : Space in cocompact Space, x ≠ 0 := by
    have := (isCompact_singleton (x := (0 : Space))).compl_mem_cocompact
    filter_upwards [this] with x hx using hx
  filter_upwards [hne] with x hx
  have hx' : 0 < ‖x‖ := norm_pos_iff.2 hx
  set k := √(G * (∫ y, ρ y) * a0)
  have e : inner ℝ (g x) x - k = inner ℝ (‖x‖ • g x - k • (‖x‖⁻¹ • x)) (‖x‖⁻¹ • x) := by
    rw [inner_sub_left, real_inner_smul_left, real_inner_smul_left, real_inner_smul_right, real_inner_smul_right, real_inner_smul_left, real_inner_self_eq_norm_sq]
    field_simp
  rw [e]
  refine (norm_inner_le_norm _ _).trans (le_of_eq ?_)
  rw [norm_smul ‖x‖⁻¹ x, norm_inv, norm_norm, inv_mul_cancel₀ hx'.ne', mul_one]

/-- V^4 = G M a0 for the circular speed far from a body of any shape (V^2 = r g) -/
theorem tullyFisher (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) {ρ : Space → ℝ} {g : Space → Space} (h : Body ρ) (h0 : ∀ x, 0 ≤ ρ x) (hi : Isolated (law G a0 hG ha) ρ g) (hc : Continuous g) :
    Tendsto (fun x : Space => (inner ℝ (g x) x) ^ 2) (cocompact Space) (𝓝 (G * (∫ y, ρ y) * a0)) := by
  have h1 := (speed G a0 hG ha h h0 hi hc).pow 2
  have hM : 0 ≤ ∫ y, ρ y := integral_nonneg h0
  rwa [Real.sq_sqrt (by positivity)] at h1

/-- two bodies that make up one isolated system push each other equally hard, in opposite directions -/
theorem actionReaction (K : SOB1.Coef) {f1 f2 : Space → ℝ} {g : Space → Space} (h1 : Body f1) (h2 : Body f2) (h : Body fun x => f1 x + f2 x) (h0 : ∀ x, 0 ≤ f1 x + f2 x)
    (hi : Isolated K (fun x => f1 x + f2 x) g) (hc : Continuous g) : (∫ x, f1 x • g x) = - ∫ x, f2 x • g x := by
  have e := noSelfForce_all K _ g h h0 hi hc
  have i : ∀ {f : Space → ℝ}, Body f → Integrable (fun x => f x • g x) volume := fun {f} hf => by
    obtain ⟨m, hm⟩ := hf.2.2
    obtain ⟨R, hR⟩ := hf.2.1.isCompact.isBounded.subset_closedBall (0 : Space)
    have ic : IntegrableOn (fun x => m • ‖g x‖) (closedBall (0 : Space) R) volume := ((hc.norm.const_smul m).continuousOn).integrableOn_compact (isCompact_closedBall _ _)
    have j : IntegrableOn (fun x => f x • g x) (closedBall (0 : Space) R) volume := by
      refine ic.mono' (hf.1.aestronglyMeasurable.smul hc.aestronglyMeasurable).restrict (Eventually.of_forall fun x => ?_)
      rw [norm_smul, Real.norm_eq_abs, smul_eq_mul]
      exact mul_le_mul_of_nonneg_right (hm x) (norm_nonneg _)
    refine (integrableOn_iff_integrable_of_support_subset fun x hx => ?_).1 j
    exact hR (subset_tsupport _ fun h' => hx (by simp only [h', zero_smul]))
  simp only [add_smul] at e
  rw [integral_add (i h1) (i h2)] at e
  exact eq_neg_of_add_eq_zero_left e

/-- the virial of an isolated body is never less than (2/3) M sqrt(G M a0) -/
theorem virialFloor (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) {ρ : Space → ℝ} {g : Space → Space} (h : Body ρ) (h0 : ∀ x, 0 ≤ ρ x) (hi : Isolated (law G a0 hG ha) ρ g) (hc : Continuous g) :
    2 / 3 * (∫ y, ρ y) * √(G * (∫ y, ρ y) * a0) ≤ ∫ x, ρ x * inner ℝ (g x) x := by
  obtain ⟨-, h2, h3⟩ := virial_all _ ρ g h h0 hi hc
  rw [h3, law_flat]
  exact le_add_of_nonneg_right (integral_nonneg h2)

/-- all of it in one statement, G and a0 written out: div ( |g| g / (a0 + |g|) ) = 4 pi G rho -/
theorem physical (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) (ρ : Space → ℝ) (h : Body ρ) (h0 : ∀ x, 0 ≤ ρ x) : ∃ g : Space → Space, Continuous g ∧
    (∃ u : Space → ℝ, ContDiff ℝ 1 u ∧ ∀ x, gradient (𝕜 := ℝ) u x = g x) ∧
    (∀ φ, Test φ → (∫ x, inner ℝ ((‖g x‖ / (a0 + ‖g x‖)) • g x) (gradient φ x)) = - (4 * Real.pi * G) * ∫ x, ρ x * φ x) ∧
    Isolated (law G a0 hG ha) ρ g ∧ (∀ g', Isolated (law G a0 hG ha) ρ g' → Continuous g' → g' = g) ∧
    Tendsto (fun x : Space => (inner ℝ (g x) x) ^ 2) (cocompact Space) (𝓝 (G * (∫ y, ρ y) * a0)) ∧
    (∫ x, ρ x • g x) = 0 ∧ (∀ i j : Fin 3, (∫ x, ρ x * (x i * g x j - x j * g x i)) = 0) ∧
    2 / 3 * (∫ y, ρ y) * √(G * (∫ y, ρ y) * a0) ≤ ∫ x, ρ x * inner ℝ (g x) x := by
  obtain ⟨g, g1, g2, g3, -, g5⟩ := oneFieldEveryBody_all (law G a0 hG ha) ρ h h0
  exact ⟨g, g2, g3, FEX2.equation G a0 hG ha g1.2.1, g1, g5, tullyFisher G a0 hG ha h h0 g1 g2, noSelfForce_all _ ρ g h h0 g1 g2,
    noSelfTorque_all _ ρ g h h0 g1 g2, virialFloor G a0 hG ha h h0 g1 g2⟩
end FEX6

#print axioms FEX6.fluxHolder_all
#print axioms FEX6.edges_all
#print axioms FEX6.oneFieldEveryBody_all
#print axioms FEX6.flatFarAway_all
#print axioms FEX6.noSelfForce_all
#print axioms FEX6.noSelfTorque_all
#print axioms FEX6.virial_all
#print axioms FEX6.tullyFisher
#print axioms FEX6.actionReaction
#print axioms FEX6.virialFloor
#print axioms FEX6.physical
