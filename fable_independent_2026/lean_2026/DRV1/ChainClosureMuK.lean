import DRV1.ChainClosure
import DRV1.MassShift

/-!
# DRV1 A13: the closure theorem carrying mu_K (FROZEN_CRITERIA_A13.md section 1 (d))

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, X = 5.41 and L*
stay FITTED.

`DRV1.CC.chain_closure_muK`: the hypotheses of `chain_closure` (A11) and its whole conclusion, plus the mu_K != 0
static sector with the window as an explicit antecedent:
* any real Hilbert space (continuum boxes or a lattice), any continuous, midpoint strongly convex (modulus mu),
  quadratically bounded gradient energy, any Poincare embedding with constant lambda_1: if 0 <= mu_K^2 < mu lambda_1
  the shifted energy has exactly one minimiser;
* on every SOB1 box, for the constant-mu flux: well posed iff mu_K^2 < mu lambda_min (one minimiser inside; unbounded
  below above; never unique at the edge with rho orthogonal to the first mode).
Form B's own flux (mu(x) = x/(1+x), modulus 0 at field nulls) is NOT covered: its window mu_K^2 < mu_min lambda_1 is
empty on any region containing a null.
-/

namespace DRV1.CC

open Real MeasureTheory Set DRV1.MS

theorem chain_closure_muK
    (P : FormB) (f : Footing)
    (S : StaticSphere P.G (P.a0 f))
    (Bg : Background P.G P.H0 P.X)
    (ρΛ : ℝ → ℝ) (hP8 : ∀ t, HasDerivAt ρΛ 0 t)
    (scr : P14Screen)
    (J : P16Joint) :
    -- A11's closure, its whole conclusion, unchanged
    type_of% (chain_closure P f S Bg ρΛ hP8 scr J) ∧
    -- (a) the window theorem, any real Hilbert space; antecedent: 0 <= mu_K^2 < mu lambda_1
    (∀ (V H : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] [CompleteSpace V]
        [NormedAddCommGroup H] [InnerProductSpace ℝ H]
        (Φ : V → ℝ) (μ c0 lam m2 : ℝ) (T : V →L[ℝ] H) (l : V →L[ℝ] ℝ),
        Continuous Φ → MidSC Φ μ → (∀ a, μ / 2 * ‖a‖ ^ 2 - c0 ≤ Φ a) → 0 < lam →
        (∀ a, ‖T a‖ ^ 2 ≤ lam⁻¹ * ‖a‖ ^ 2) → 0 ≤ m2 → m2 < μ * lam →
        ∃! u, ∀ b, Esh Φ T m2 l u ≤ Esh Φ T m2 l b) ∧
    -- (c) SOB1 boxes, constant mu: one minimiser inside the window ...
    (∀ (n : ℕ) (B : SOB1.Box n) (μ m2 : ℝ) (ρ : B.L2Q), 0 < μ → 0 ≤ m2 → m2 < μ * B.lmin →
        ∃! u, ∀ b, Esh (DRV1.MS.Phi0 (V := SOB1.Box.V n) μ) B.U m2 (load B ρ) u ≤ Esh (DRV1.MS.Phi0 (V := SOB1.Box.V n) μ) B.U m2 (load B ρ) b) ∧
    -- ... none above it ...
    (∀ (n : ℕ) (B : SOB1.Box n) (μ m2 : ℝ) (ρ : B.L2Q) (C : ℝ), μ * B.lmin < m2 →
        ∃ a, Esh (DRV1.MS.Phi0 (V := SOB1.Box.V n) μ) B.U m2 (load B ρ) a < C) ∧
    -- ... and never a unique one at its edge
    (∀ (n : ℕ) (B : SOB1.Box n) (μ : ℝ) (ρ : B.L2Q), inner ℝ ρ (B.U (e1 (n := n))) = 0 →
        ¬ ∃! u, ∀ b, Esh (DRV1.MS.Phi0 (V := SOB1.Box.V n) μ) B.U (μ * B.lmin) (load B ρ) u
          ≤ Esh (DRV1.MS.Phi0 (V := SOB1.Box.V n) μ) B.U (μ * B.lmin) (load B ρ) b) := by
  have hc := chain_closure P f S Bg ρΛ hP8 scr J
  refine ⟨hc, ?_, ?_, ?_, ?_⟩
  · intro V H _ _ _ _ _ Φ μ c0 lam m2 T l hcont hsc hgrow hlam hP hm hwin
    exact shifted_existsUnique hcont hsc hgrow T hlam hP hm hwin l
  · intro n B μ m2 ρ hμ hm hwin
    exact box_existsUnique B hμ hm hwin ρ
  · intro n B μ m2 ρ C hgt
    exact box_unbounded B hgt ρ C
  · intro n B μ ρ hρ
    exact box_not_unique B ρ hρ

end DRV1.CC
