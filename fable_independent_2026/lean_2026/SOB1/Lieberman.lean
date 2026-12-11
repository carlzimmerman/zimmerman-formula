import SOB1.NirFlux

/-!
# SOB1.Lieberman — A3 N2: R4-H modulo one named classical theorem

* `formB_lieberman_structure` (N2-T1): form B's profile g(t) = t^2/(a0 + t) (= mu(t/a0) t) has g(0) = 0, g > 0 on
  (0, inf), and 1 <= t g'(t)/g(t) <= 2 there: Lieberman's (1991) structure conditions with delta = 1, g0 = 2.
  `formB_Df_radial`: SOB1's flux is (1/(4 pi G)) (g(|w|)/|w|) w.
* `LiebermanC1` (N2-T2): a `Prop`, NOT an axiom. Lieberman, Comm. PDE 16 (1991) 311-361, Thm 1.7, specialised to a box:
  weak solutions with essentially bounded rho have a C^1 representative on every open set whose closure lies in Q.
* `formB_C1_of_lieberman` (N2-T3): given `LiebermanC1` for form B's flux, SOB1's box minimiser (rho essentially
  bounded) has a C^1 representative on every such set; with rho = U r it also satisfies div(mu grad u) = 4 pi G rho
  a.e. on {eta > 1/2} (N1).
-/

open MeasureTheory Real Set Filter Topology

namespace SOB1

/-- form B's scalar profile -/
noncomputable def gL (a0 t : ℝ) : ℝ := t ^ 2 / (a0 + t)

/-- its derivative -/
noncomputable def gL' (a0 t : ℝ) : ℝ := (t ^ 2 + 2 * a0 * t) / (a0 + t) ^ 2

theorem gL_eq {a0 t : ℝ} (ha : 0 < a0) (ht : 0 ≤ t) : gL a0 t = DRV1.muB (t / a0) * t := by
  unfold gL DRV1.muB
  have : 0 < a0 + t := by linarith
  field_simp

theorem gL_hasDeriv {a0 t : ℝ} (ha : 0 < a0) (ht : 0 ≤ t) : HasDerivAt (gL a0) (gL' a0 t) t := by
  have hne : a0 + t ≠ 0 := by linarith
  have h1 : HasDerivAt (fun s : ℝ => s ^ 2) (2 * t) t := by simpa using hasDerivAt_pow 2 t
  have h2 : HasDerivAt (fun s : ℝ => a0 + s) 1 t := (hasDerivAt_id t).const_add a0
  have h := h1.div h2 hne
  unfold gL gL'
  refine h.congr_deriv ?_
  ring

/-- N2-T1 -/
theorem formB_lieberman_structure {a0 : ℝ} (ha : 0 < a0) :
    gL a0 0 = 0 ∧ ∀ t, 0 < t → 0 < gL a0 t ∧ HasDerivAt (gL a0) (gL' a0 t) t ∧
      1 ≤ t * gL' a0 t / gL a0 t ∧ t * gL' a0 t / gL a0 t ≤ 2 := by
  refine ⟨by simp [gL], fun t ht => ?_⟩
  have h1 : 0 < a0 + t := by linarith
  have hg : 0 < gL a0 t := by unfold gL; positivity
  have hr : t * gL' a0 t / gL a0 t = (t + 2 * a0) / (a0 + t) := by
    unfold gL gL'; field_simp
  refine ⟨hg, gL_hasDeriv ha ht.le, ?_, ?_⟩
  · rw [hr, le_div_iff₀ h1]; linarith
  · rw [hr, div_le_iff₀ h1]
    linarith

theorem formB_Df_radial {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {w : Vec n} (hw : w ≠ 0) :
    (Box.formBCoef hG ha).Df w = (1 / (4 * π * G) * (gL a0 ‖w‖ / ‖w‖)) • w := by
  have hκ : 2 * (Box.formBCoef hG ha).c / (Box.formBCoef hG ha).a0 ^ 2 = 1 / (4 * π * G) := by
    simp only [Box.formBCoef]; field_simp; ring
  rw [Df_eq, hκ, gB, smul_smul]
  have hn : 0 < ‖w‖ := norm_pos_iff.2 hw
  congr 2
  rw [gL_eq ha hn.le]; field_simp; rfl

namespace Box

variable {n : ℕ} (B : Box n)

/-- N2-T2: Lieberman (1991) Thm 1.7 for the flux A on the box, stated as a proposition (NOT assumed as an axiom) -/
def LiebermanC1 (A : Vec n → Vec n) : Prop :=
  ∀ (a : V n) (ρ : B.L2Q), (∃ M : ℝ, ∀ᵐ x ∂B.μ, |(ρ : Pt n → ℝ) x| ≤ M) →
    (∀ b : V n, ∫ x, inner ℝ (A ((B.Grad a : Pt n → Vec n) x)) ((B.Grad b : Pt n → Vec n) x) ∂B.μ
      + inner ℝ ρ (B.U b) = 0) →
    ∀ O : Set (Pt n), IsOpen O → closure O ⊆ B.Q →
      ∃ φ : Pt n → ℝ, ContDiffOn ℝ 1 φ O ∧
        ∀ᵐ x ∂B.μ, x ∈ O → φ x = (B.U a : Pt n → ℝ) x ∧ gradVec φ x = (B.Grad a : Pt n → Vec n) x

/-- N2-T3 -/
theorem formB_C1_of_lieberman {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0)
    (hLieb : B.LiebermanC1 (formBCoef hG ha).Df) (ρ : B.L2Q) (hρ : ∃ M : ℝ, ∀ᵐ x ∂B.μ, |(ρ : Pt n → ℝ) x| ≤ M)
    {a : V n} (hmin : ∀ b, B.Saq (formBCoef hG ha) 0 ρ a ≤ B.Saq (formBCoef hG ha) 0 ρ b)
    (O : Set (Pt n)) (hO : IsOpen O) (hOQ : closure O ⊆ B.Q) :
    ∃ φ : Pt n → ℝ, ContDiffOn ℝ 1 φ O ∧
      ∀ᵐ x ∂B.μ, x ∈ O → φ x = (B.U a : Pt n → ℝ) x ∧ gradVec φ x = (B.Grad a : Pt n → Vec n) x :=
  hLieb a ρ hρ (B.formB_weak hG ha ρ hmin) O hO hOQ

/-- N2-T3 with N1: the classical picture modulo Lieberman. For rho essentially bounded and in H^1_0(Q), the box
minimiser has a C^1 representative on O, and div(mu grad u) = 4 pi G rho a.e. on {eta > 1/2}, nulls included -/
theorem formB_classical_modulo_lieberman {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0)
    (hLieb : B.LiebermanC1 (formBCoef hG ha).Df) (F : CutFam B) (ρ : B.L2Q)
    (hρ : ∃ M : ℝ, ∀ᵐ x ∂B.μ, |(ρ : Pt n → ℝ) x| ≤ M) (r : V n) (hr : (B.U r : Pt n → ℝ) =ᵐ[B.μ] ρ)
    {a : V n} (hmin : ∀ b, B.Saq (formBCoef hG ha) 0 ρ a ≤ B.Saq (formBCoef hG ha) 0 ρ b)
    (O : Set (Pt n)) (hO : IsOpen O) (hOQ : closure O ⊆ B.Q) :
    (∃ φ : Pt n → ℝ, ContDiffOn ℝ 1 φ O ∧
      ∀ᵐ x ∂B.μ, x ∈ O → φ x = (B.U a : Pt n → ℝ) x ∧ gradVec φ x = (B.Grad a : Pt n → Vec n) x) ∧
    ∃ H : Fin (n + 1) → Pt n → ℝ, (∀ l, MemLp (H l) 2 volume ∧
      ∀ ψ ∈ TestSp {x | 1 / 2 ≤ F.η x},
        ∫ x, B.Ae (formBCoef hG ha).Df a x l * ELV1.D3.pdi ψ l x = -∫ x, H l x * ψ x) ∧
      ∀ᵐ x ∂volume, 1 / 2 < F.η x → ∑ l, H l x = B.ze ρ x :=
  ⟨B.formB_C1_of_lieberman hG ha hLieb ρ hρ hmin O hO hOQ, B.formB_strong_EL_ae_data hG ha F ρ r hr hmin⟩

end Box

end SOB1
