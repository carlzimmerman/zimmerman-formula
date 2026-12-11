import DRV1.Rules
import DRV1.Scale
import DRV1.PPN
import DRV1.Health
import DRV1.Newton
import DRV1.Assemble
import ELV1.Domain3
import SOB1.Functional
import SOB1.H2loc
import SOB1.TestMem
import BHS1.Stealth
import BHS1.Horizons
import BHS1.FarZone
import DRV1.BHR1

/-!
# DRV1 A11: one closure theorem for the chain (FROZEN_CRITERIA_A11.md section 4)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, X = 5.41 and L*
stay FITTED (fields of `DRV1.FormB` fixed by `κ_fitted`, `X_fitted`; L* a field of `FormB` and of `P14Screen`).

`DRV1.CC.chain_closure` has as hypotheses exactly the named postulates, in the record's Lean structures:
* `P : FormB`, `f : Footing` -- P1 (F, through `muB` / `nuB`), P5 (the tie), P6 (kappa, FITTED), P7 (footing),
  P11 (X, FITTED), L* (FITTED), and the data G, c, H0, Omega_L;
* `S : StaticSphere P.G (P.a0 f)` -- P2 (P-EL), P3 (P-matter), P4 (P-regularity) for one static spherical system;
* `Bg : Background P.G P.H0 P.X` -- P9 (P-charge), P10 (P-Friedmann);
* `ρΛ`, `hP8` -- P8 (rho_Lambda constant in time);
* `scr : P14Screen` -- P14 (the screen, L*);
* `J : P16Joint` -- P16 (the joint; v*(0) and the R_3 fraction FITTED).
P12 (no slip) and P13 (the aether map) enter the conjuncts that use them as the stated field equations (`eqN`, `eqZ`
at gamma = 1, PNX1 / KM3); P15 (rule 5) is `DRV1.counted_once`, not needed here.

Named residuals appear as explicit antecedents inside the conjunct they limit, never inside a definition:
* R3-H (SOB1 A2): `δ ≤ ‖grad a‖` a.e. on the cut-off region (conjunct 9);
* R4-H (SOB1 A2): a C^2 representative `φ` of the minimiser (conjunct 10);
* PPN: the KM3 field equations at O(e^2) (`hn`, `hz`, conjunct 13);
* M-sigma: Eddington balance (`hbal`, conjunct 17).
Conclusion: the conjunction of the Lean statements of the PROVED rows and the consequence rows C1-C4.
-/

namespace DRV1.CC

open Real MeasureTheory Set

theorem chain_closure
    (P : FormB) (f : Footing)
    (S : StaticSphere P.G (P.a0 f))
    (Bg : Background P.G P.H0 P.X)
    (ρΛ : ℝ → ℝ) (hP8 : ∀ t, HasDerivAt ρΛ 0 t)
    (scr : P14Screen)
    (J : P16Joint) :
    -- 1. S2-S4: the law, from the action in spherical symmetry
    (∀ r, 0 < r → S.g r = nuB (S.gN r / P.a0 f) * S.gN r) ∧
    -- 2. S5 and C4: the Newtonian limit, 0 <= g - g_N <= a0 (bounds the 7a shift)
    (∀ r, 0 < r → 0 ≤ S.g r - S.gN r ∧ S.g r - S.gN r ≤ P.a0 f) ∧
    -- 3. S8: a0 on each footing
    (P.a0 .alt = P.c * P.H0 / Zfoot ∧ 5.7888 < Zfoot ∧ Zfoot < 5.7889) ∧
    P.a0 .canonical = Real.sqrt P.ΩΛ * (P.c * P.H0 / Zfoot) ∧
    -- 4. S9: a0 constant on FRW (P8)
    (∀ t, a0tie P.κ P.c P.G (ρΛ t) = a0tie P.κ P.c P.G (ρΛ 0)) ∧
    -- 5. S13: the background
    (∀ t, Bg.H t ^ 2 / P.H0 ^ 2
        = (1 + P.X) * (Bg.n 0 / rhoCrit P.G P.H0) / Bg.a t ^ 3 + Bg.ρL / rhoCrit P.G P.H0) ∧
    -- 6. S2b (part): the 3-D EL on any bounded open region (ELV1 A2), C^2 fields
    (∀ (n : ℕ) (U : Set (Fin (n + 1) → ℝ)) (ρ φ : (Fin (n + 1) → ℝ) → ℝ),
      IsOpen U → Bornology.IsBounded U → ContDiff ℝ 2 φ → ContinuousOn ρ (closure U) →
      (ELV1.D3.StationaryU (fun s => P.a0 f ^ 2 / (8 * Real.pi * P.G) * F (s / P.a0 f ^ 2)) ρ U φ ↔
        ∀ x ∈ U, ELV1.D3.divV (fun i y => muB (Real.sqrt (ELV1.D3.gsq φ y) / P.a0 f) * ELV1.D3.pdi φ i y) x
          = 4 * Real.pi * P.G * ρ x)) ∧
    -- 7. S2b (part): continuum AQUAL on every box, existence and uniqueness of the minimiser (SOB1)
    (∀ (n : ℕ) (B : SOB1.Box n) (g : B.Y) (ρ : B.L2Q),
      ∃! a : SOB1.Box.V n, ∀ b, B.Saq (SOB1.Box.formBCoef P.hG (P.a0_pos f)) g ρ a
        ≤ B.Saq (SOB1.Box.formBCoef P.hG (P.a0_pos f)) g ρ b) ∧
    -- 8. S2b (part): the weak EL of the box minimiser (SOB1)
    (∀ (n : ℕ) (B : SOB1.Box n) (g : B.Y) (ρ : B.L2Q) (a : SOB1.Box.V n),
      (∀ b, B.Saq (SOB1.Box.formBCoef P.hG (P.a0_pos f)) g ρ a ≤ B.Saq (SOB1.Box.formBCoef P.hG (P.a0_pos f)) g ρ b) →
      ∀ z, ∫ x, inner ℝ ((SOB1.Box.formBCoef P.hG (P.a0_pos f)).Df ((B.Grad a + g) x)) ((B.Grad z) x) ∂B.μ
        + inner ℝ ρ (B.U z) = 0) ∧
    -- 9. S2b (part): off field nulls, the flux is H^1_loc and the field equation holds a.e.; antecedent R3-H
    (∀ (n : ℕ) (B : SOB1.Box n) (δ : ℝ) (Fm : SOB1.Box.CutFam B) (ρ : B.L2Q) (a : SOB1.Box.V n), 0 < δ →
      (∀ b, B.Saq (SOB1.Box.formBCoef P.hG (P.a0_pos f)) 0 ρ a ≤ B.Saq (SOB1.Box.formBCoef P.hG (P.a0_pos f)) 0 ρ b) →
      (∀ᵐ x ∂B.μ, x ∈ Fm.W → δ ≤ ‖(B.Grad a : SOB1.Pt n → SOB1.Vec n) x‖) →
      ∃ H : Fin (n + 1) → SOB1.Pt n → ℝ, (∀ l, MemLp (H l) 2 volume ∧
        ∀ ψ ∈ SOB1.Box.TestSp {x | 1 / 2 ≤ Fm.η x},
          ∫ x, B.Ae (SOB1.Box.formBCoef P.hG (P.a0_pos f)).Df a x l * ELV1.D3.pdi ψ l x = -∫ x, H l x * ψ x) ∧
        ∀ᵐ x ∂volume, 1 / 2 < Fm.η x → ∑ l, H l x = B.ze ρ x) ∧
    -- 10. S2b (part): with a C^2 representative (antecedent R4-H) the field equation holds at every point
    (∀ (n : ℕ) (B : SOB1.Box n) (ρ φ : SOB1.Pt n → ℝ) (hρ : Continuous ρ) (a : SOB1.Box.V n),
      (∀ b, B.Saq (SOB1.Box.formBCoef P.hG (P.a0_pos f)) 0 ((B.memLp_of_continuous hρ 2).toLp ρ) a
        ≤ B.Saq (SOB1.Box.formBCoef P.hG (P.a0_pos f)) 0 ((B.memLp_of_continuous hρ 2).toLp ρ) b) →
      ContDiff ℝ 2 φ → (B.Grad a : SOB1.Pt n → SOB1.Vec n) =ᵐ[B.μ] SOB1.Box.gradVec φ →
      ∀ x ∈ B.Q, ELV1.D3.divV (fun i y => muB (Real.sqrt (ELV1.D3.gsq φ y) / P.a0 f) * ELV1.D3.pdi φ i y) x
        = 4 * π * P.G * ρ x) ∧
    -- 11. S10c: the Newtonian potential solves Poisson on R^3
    (∀ (rho : E3 → ℝ), ContDiff ℝ 2 rho → HasCompactSupport rho →
      ∀ x, lap3 (newtonPot P.G rho) x = 4 * Real.pi * P.G * rho x) ∧
    -- 12. S10c: the QUMOND second solve (weak form, R^3)
    (∀ (R : ℝ) (rho psi : E3 → ℝ), 0 < R → Continuous rho → tsupport rho ⊆ Metric.closedBall 0 R →
      ∫ y, rho y • y = 0 → 0 < P.G * ∫ y, rho y → ContDiff ℝ 3 psi → HasCompactSupport psi →
      ∫ x, (PhiW (Wr P.G (P.a0 f) R rho) x - PhiS P.G (∫ y, rho y) R (P.a0 f) x) * lap3 psi x
        = -∫ y, fderiv ℝ psi y (phantomV (P.a0 f) (gN P.G rho y))) ∧
    -- 13. S12c: PPN gamma = 1 and beta = 1 content (P12, P13 as the stated KM3 equations)
    (gammaExt = 1 ∧ ∀ ac b d : ℝ, ac ≠ 2 → eqN ac b d gammaExt = 0 → eqZ ac b d gammaExt = 0 →
      b = 0 ∧ d = (ac - 2) / 8) ∧
    -- 14. S14a: khronon health pieces (tensor sector on Minkowski; scalar kinetic term after sigma is eliminated)
    (∀ K k : ℝ, 0 < K → 0 < 1 / (16 * K) ∧ (k ^ 2 / (16 * K)) / (1 / (16 * K)) = k ^ 2) ∧
    (∀ mu a K Nb H k gL : ℝ, 0 < a → 0 < K → 0 < Nb → H ≠ 0 → k ≠ 0 → 0 ≤ gL →
      0 < Nb * k ^ 2 * (K * a ^ 2 + gL * k ^ 2) / (2 * a) ∧
      KQ2 mu * a ^ 3 / (4 * H ^ 2 * K * Nb ^ 3)
          + 4 * (a * k ^ 2 / (4 * H)) ^ 2 / (Nb * k ^ 2 * (K * a ^ 2 + gL * k ^ 2) / (2 * a))
        = kinEff a K Nb H k (KQ2 mu) gL ∧
      0 < kinEff a K Nb H k (KQ2 mu) gL) ∧
    -- 15. S12b: P14 (postulate): Newton inside L*, the law outside
    (∀ r gN : ℝ, r < scr.Lstar → scr.field (P.a0 f) r gN = gN) ∧
    (∀ r gN : ℝ, scr.Lstar ≤ r → scr.field (P.a0 f) r gN = nuB (gN / P.a0 f) * gN) ∧
    -- 16. S16: P16 (postulate): the joint is continuous at R_3
    (∀ (XMb : ℝ) (Mph : ℝ → ℝ), J.outer XMb Mph J.R3 = Mph J.R3) ∧
    -- 17. S18 (Lean content only; its EL reduction is sympy): Schwarzschild-de Sitter's f, horizon, photon sphere
    (∀ M L r : ℝ, r ≠ 0 → r * BHS1.fp M L r + BHS1.f M L r - 1 + L * r ^ 2 = 0) ∧
    (∀ M : ℝ, M ≠ 0 → BHS1.f M 0 (2 * M) = 0) ∧
    (∀ M : ℝ, 0 < M → Real.sqrt (27 * M ^ 2) = 3 * Real.sqrt 3 * M) ∧
    -- 18. C1: r_M
    (∀ GM : ℝ, 0 < GM → BHS1.rM GM (P.a0 f) ^ 2 = GM / P.a0 f ∧ GM / BHS1.rM GM (P.a0 f) ^ 2 = P.a0 f) ∧
    -- 19. C2: King-type M-sigma in form B (antecedent: Eddington balance)
    (∀ fk σ R : ℝ, 0 < σ → 0 < R →
      fk * (R ^ 2 * ((2 * σ ^ 2 / R) ^ 2 / (P.a0 f + 2 * σ ^ 2 / R)) / P.G) * (2 * σ ^ 2 / R)
        = BHR1.WKing fk σ P.G * ((2 * σ ^ 2 / R) / (P.a0 f + 2 * σ ^ 2 / R))) ∧
    (∀ fk k σ M : ℝ, 0 < k → 4 * π * P.G * M / k = BHR1.WKing fk σ P.G →
      M = fk * k * σ ^ 4 / (π * P.G ^ 2)) ∧
    -- 20. C3: T_H at a0
    (∀ hbar kB : ℝ, BHR1.kappaS P.c P.G (P.c ^ 4 / (4 * P.G * P.a0 f)) = P.a0 f ∧
      hbar * BHR1.kappaS P.c P.G (P.c ^ 4 / (4 * P.G * P.a0 f)) / (2 * π * P.c * kB)
        = hbar * P.a0 f / (2 * π * P.c * kB)) := by
  have hG := P.hG
  have ha := P.a0_pos f
  refine ⟨S.law hG ha, fun r hr => S.newton_limit hG ha hr, P.a0_alt_value, P.a0_canonical_value,
    fun t => a0_const hP8 t, fun t => Bg.expansion hG P.hH0 t, ?_, ?_, ?_, ?_, ?_,
    fun rho hr hc x => newton_poisson P.G hr hc x, ?_, ⟨rfl, fun ac b d h hn hz => beta_one ac b d h hn hz⟩,
    fun K k hK => tensor_minkowski K k hK,
    fun mu a K Nb H k gL h1 h2 h3 h4 h5 h6 => sigma_eliminated mu a K Nb H k gL h1 h2 h3 h4 h5 h6,
    fun r gN h => scr.newton_inside h, fun r gN h => scr.law_outside h, fun XMb Mph => J.join XMb Mph,
    fun M L r hr => BHS1.hamiltonian M L r hr, fun M hM => BHS1.killing_horizon M hM,
    fun M hM => BHS1.shadow_b M hM, fun GM hGM => ⟨BHS1.rM_sq GM _ hGM ha, BHS1.rM_unit GM _ hGM ha⟩,
    fun fk σ R hσ hR => BHR1.weight_formB fk σ P.G R (P.a0 f) hσ hG hR ha.le,
    fun fk k σ M hk hbal => BHR1.M_sigma_of_balance fk k σ P.G M hk hG hbal,
    fun hbar kB => BHR1.TH_at_a0 P.c P.G (P.a0 f) hbar kB P.hc hG ha⟩
  · intro n U ρ φ hUo hUb hφ hρ
    exact ELV1.D3.formB_stationaryU_iff hG ha hUo hUb hφ hρ
  · intro n B g ρ
    exact B.aqual_existsUnique _ g ρ
  · intro n B g ρ a hmin z
    exact B.aqual_weak_EL _ g ρ hmin z
  · intro n B δ Fm ρ a hδ hmin hS
    exact B.formB_strong_EL_ae hG ha hδ Fm ρ hmin hS
  · intro n B ρ φ hρ a hmin hφ hrep
    exact B.aqual_strong_ELV1' hG ha hρ hmin hφ hrep
  · intro R rho psi hR hr hsupp hcom hGM hp hc
    exact qumond_weak_solve ha hR hr hsupp hcom hGM hp hc

end DRV1.CC
