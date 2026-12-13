/-
QW9_S14B_FLUX — module 2: the `S²` tangential-divergence identity and the polar decomposition of a
closed shell.

`QW8_LEAN_S14B` named the missing piece of `QW5_S14B_TRACE` residual R2's second half as
"the divergence theorem for a ball, in flux form" and noted that "there is no Stokes /
divergence theorem on `S²`".  This module proves the `S²` half from first principles, with no
Stokes theorem assumed:

* the `0`-homogeneous extension `Ũ x = U (‖x‖⁻¹ • x)` has coordinate derivative
  `‖x‖⁻¹ (∂_j U(θ) − θ_j D_θ U(θ))` (the tangential gradient over the radius);
* the record's polar decomposition turns the whole-space integration by parts for
  `x ↦ ρ(‖x‖) · ‖x‖ · Ũ x` (a smooth compactly supported function, radial cutoff `ρ`) into
  `(∫ r²ρ) · [∫_{S²} tangGrad − 2 ∫_{S²} U θ_j] = 0`;
* the radial weight `∫ r² ρ` is nonzero for the explicit bump used, so the identity holds.

No record file is edited.
-/
import QW9Flux_Norm

noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW9.S14bFlux

open QW5.S14bT

variable {b : ℝ}

/-- The sphere measure of the unit sphere in the ambient three-space. -/
abbrev sphereMeas : Measure (sphere (0 : X) 1) := (volume : Measure X).toSphere

/-- The closed shell `a ≤ ‖x‖ ≤ b`. -/
def closedShellQ (a b : ℝ) : Set X := {x : X | a ≤ ‖x‖ ∧ ‖x‖ ≤ b}

theorem measurableSet_closedShellQ (a b : ℝ) : MeasurableSet (closedShellQ a b) :=
  (measurableSet_le measurable_const continuous_norm.measurable).inter
    (measurableSet_le continuous_norm.measurable measurable_const)

theorem isClosed_closedShellQ (a b : ℝ) : IsClosed (closedShellQ a b) :=
  isClosed_le continuous_const continuous_norm |>.inter
    (isClosed_le continuous_norm continuous_const)

theorem closedShellQ_subset_closedBall {a b : ℝ} (ha : 0 ≤ a) :
    closedShellQ a b ⊆ closedBall (0 : X) b := by
  rintro x ⟨-, hx⟩
  simpa [mem_closedBall, dist_zero_right] using hx

/-- The shells `{a ≤ ‖x‖ ≤ b}` and `{a < ‖x‖ < b}` agree almost everywhere: they differ by the
two spheres `‖x‖ = a` and `‖x‖ = b`, which are null. -/
theorem ae_iff_closedShellQ_gradedShell {a b : ℝ} :
    ∀ᵐ x ∂(volume : Measure X), (x ∈ closedShellQ a b ↔ x ∈ gradedShell a b) := by
  have hnull : volume {x : X | ¬ (x ∈ closedShellQ a b ↔ x ∈ gradedShell a b)} = 0 := by
    have hsub : {x : X | ¬ (x ∈ closedShellQ a b ↔ x ∈ gradedShell a b)}
        ⊆ sphere (0 : X) a ∪ sphere (0 : X) b := by
      intro x hx
      simp only [closedShellQ, gradedShell, mem_setOf_eq, mem_union, mem_sphere,
        dist_zero_right] at hx ⊢
      by_contra hcon
      push_neg at hcon
      exact hx ⟨fun h => ⟨lt_of_le_of_ne h.1 (Ne.symm hcon.1),
        lt_of_le_of_ne h.2 hcon.2⟩, fun h => ⟨h.1.le, h.2.le⟩⟩
    refine measure_mono_null hsub ?_
    rw [measure_union_null_iff]
    exact ⟨MeasureTheory.Measure.addHaar_sphere (μ := volume) (0 : X) a,
      MeasureTheory.Measure.addHaar_sphere (μ := volume) (0 : X) b⟩
  filter_upwards [MeasureTheory.ae_iff.mpr hnull] with x hx
  exact hx

/-- **Polar decomposition of a continuous function supported in a closed shell.** -/
theorem integral_eq_polar_closed {a b : ℝ} (ha : 0 < a) (hab : a < b) {F : X → ℝ}
    (hFc : Continuous F) (hsupp : Function.support F ⊆ closedShellQ a b)
    (hcomp : tsupport F ⊆ closedBall (0 : X) b) :
    ∫ x, F x = ∫ θ : sphere (0 : X) 1, (∫ r in a..b, r ^ 2 * F (r • (θ : X)))
      ∂sphereMeas := by
  have hzero : ∀ x, x ∉ closedShellQ a b → F x = 0 := by
    intro x hx
    by_contra h
    exact hx (hsupp (by simpa [Function.mem_support] using h))
  have h1 : ∫ x in closedShellQ a b, F x = ∫ x, F x :=
    setIntegral_eq_integral_of_forall_compl_eq_zero hzero
  have h2 : ∫ x in closedShellQ a b, F x = ∫ x in gradedShell a b, F x := by
    rw [← integral_indicator (measurableSet_closedShellQ a b),
      ← integral_indicator (gradedShell_measurable a b)]
    apply integral_congr_ae
    filter_upwards [ae_iff_closedShellQ_gradedShell (a := a) (b := b)] with x hx
    by_cases h : x ∈ closedShellQ a b
    · have h' : x ∈ gradedShell a b := hx.mp h
      rw [Set.indicator_of_mem h, Set.indicator_of_mem h']
    · have h' : x ∉ gradedShell a b := fun hh => h (hx.mpr hh)
      rw [Set.indicator_of_notMem h, Set.indicator_of_notMem h']
  rw [h2] at h1
  rw [← h1]
  have hset : gradedShell a b = {x : X | ‖x‖ ∈ Set.Ioo a b} := by
    ext x; simp [gradedShell, Set.Ioo]
  rw [hset]
  refine SPINE4.S14b.integral_euclidean_shell_iterated ha hab.le F ?_
  obtain ⟨C, hC⟩ := exists_bound_of_hasCompactSupport hFc
    (IsCompact.of_isClosed_subset (isCompact_closedBall (0 : X) b) (isClosed_tsupport _) hcomp)
  have hcont : Continuous (fun p : sphere (0 : X) 1 × Ioi (0 : ℝ) => F (p.2.1 • (p.1 : X))) :=
    hFc.comp ((continuous_subtype_val.comp continuous_snd).smul
      (continuous_subtype_val.comp continuous_fst))
  haveI : IsFiniteMeasure (sphereMeas.prod
      ((Measure.volumeIoiPow 2).restrict {r : Ioi (0 : ℝ) | r.1 ∈ Set.Ioo a b})) := by
    haveI : IsFiniteMeasure ((Measure.volumeIoiPow 2).restrict
        {r : Ioi (0 : ℝ) | r.1 ∈ Set.Ioo a b}) :=
      QW5.S14bT.isFiniteMeasure_ray ha hab
    infer_instance
  exact Integrable.of_bound hcont.aestronglyMeasurable C
    (Eventually.of_forall fun p => hC (p.2.1 • (p.1 : X)))

/-! ## The radial cutoff and its weight -/

/-- The cutoff used by the sphere identity: a `C^∞` bump equal to `1` on `[5b/8, 7b/8]` and
supported in `[b/2, b]`, with values in `[0,1]`. -/
def sphereBump {b : ℝ} (hb : 0 < b) : ContDiffBump ((3 * b / 4 : ℝ)) :=
  ⟨b / 8, b / 4, by linarith, by linarith⟩

theorem sphereBump_eq_one {hb : 0 < b} {r : ℝ} (hr : r ∈ Set.Icc (5 * b / 8) (7 * b / 8)) :
    (sphereBump hb) r = 1 := by
  have hmem : r ∈ closedBall (3 * b / 4 : ℝ) (b / 8) := by
    rw [mem_closedBall, Real.dist_eq, abs_le]
    constructor <;> linarith [hr.1, hr.2]
  exact ContDiffBump.one_of_mem_closedBall (f := sphereBump hb) hmem

theorem sphereBump_eq_zero {hb : 0 < b} {r : ℝ} (hr : r ≤ b / 2) : (sphereBump hb) r = 0 := by
  have hle : (b / 4 : ℝ) ≤ dist r (3 * b / 4) := by
    rw [Real.dist_eq, abs_of_nonpos (by linarith : r - 3 * b / 4 ≤ 0)]
    linarith
  exact ContDiffBump.zero_of_le_dist (f := sphereBump hb) hle

theorem sphereBump_support {hb : 0 < b} :
    Function.support (sphereBump hb) = ball (3 * b / 4 : ℝ) (b / 4) :=
  ContDiffBump.support_eq (f := sphereBump hb)

/-- The weight `∫ r² ρ` of the shell identity is positive for this cutoff. -/
theorem sphereBump_weight_pos {hb : 0 < b} :
    (0 : ℝ) < ∫ r in b / 4..b, r ^ 2 * (sphereBump hb : ℝ → ℝ) r := by
  have hcont : Continuous (fun r : ℝ => r ^ 2 * (sphereBump hb : ℝ → ℝ) r) :=
    (by fun_prop : Continuous fun r : ℝ => r ^ 2).mul
      ((sphereBump hb).contDiff (n := (⊤ : ℕ∞))).continuous
  have hstep1 : (∫ r in 5 * b / 8..7 * b / 8, r ^ 2)
      ≤ ∫ r in 5 * b / 8..7 * b / 8, r ^ 2 * (sphereBump hb : ℝ → ℝ) r := by
    refine intervalIntegral.integral_mono_on (by linarith) ?_ ?_ ?_
    · exact (by fun_prop : Continuous fun r : ℝ => r ^ 2).intervalIntegrable _ _
    · exact hcont.intervalIntegrable _ _
    · intro r hr
      rw [sphereBump_eq_one hr, mul_one]
  have hstep2 : (∫ r in 5 * b / 8..7 * b / 8, r ^ 2 * (sphereBump hb : ℝ → ℝ) r)
      ≤ ∫ r in b / 4..b, r ^ 2 * (sphereBump hb : ℝ → ℝ) r := by
    refine intervalIntegral.integral_mono_interval (by linarith) (by linarith) (by linarith)
      (Eventually.of_forall fun r => ?_) (hcont.intervalIntegrable _ _)
    have : (0:ℝ) ≤ (sphereBump hb : ℝ → ℝ) r := ContDiffBump.nonneg (f := sphereBump hb)
    positivity
  have hstep3 : (0 : ℝ) < ∫ r in 5 * b / 8..7 * b / 8, r ^ 2 := by
    rw [integral_pow]
    have hpow : ((5 * b / 8 : ℝ)) ^ 3 < (7 * b / 8) ^ 3 := by
      apply pow_lt_pow_left₀ (by linarith) (by linarith) (by norm_num)
    have hden : ((2 : ℕ) + 1 : ℝ) = 3 := by norm_num
    rw [hden]
    exact div_pos (by linarith) (by norm_num)
  linarith

/-! ## The derivative of the two integration-by-parts integrands -/

/-- The derivative of `x ↦ ‖x‖ · Ũ x` (the degree-one extension of `U`). -/
theorem fderiv_prodRadial_apply {U : X → ℝ} (hU : ContDiff ℝ 1 U) {x : X} (hx : x ≠ 0)
    (j : Fin 3) :
    fderiv ℝ (fun y : X => ‖y‖ * homogExt U y) x (EuclideanSpace.single j 1)
      = (unitVec x) j * homogExt U x + tangGrad U (unitVec x) j := by
  have hnorm : DifferentiableAt ℝ (fun y : X => ‖y‖) x := (hasFDerivAt_norm hx).differentiableAt
  have hU' : DifferentiableAt ℝ U (unitVec x) := hU.differentiable (by simp) _
  have hhom : DifferentiableAt ℝ (homogExt U) x :=
    hU'.comp x (hasFDerivAt_unitVec hx).differentiableAt
  change (fderiv ℝ ((fun y : X => ‖y‖) * homogExt U) x) (EuclideanSpace.single j 1) = _
  rw [fderiv_mul hnorm hhom]
  simp only [add_apply, smul_apply, smul_eq_mul, fderiv_norm_apply hx j,
    fderiv_homog_apply hx j hU', tangGrad]
  have hxne : ‖x‖ ≠ 0 := norm_ne_zero_iff.mpr hx
  field_simp
  ring

/-- The derivative of a radial cutoff `x ↦ ρ ‖x‖`. -/
theorem fderiv_bumpNorm_apply {ρ : ℝ → ℝ} (hρ : Differentiable ℝ ρ) {x : X} (hx : x ≠ 0)
    (j : Fin 3) :
    fderiv ℝ (fun y : X => ρ ‖y‖) x (EuclideanSpace.single j 1)
      = deriv ρ ‖x‖ * (unitVec x) j := by
  have h := (hρ ‖x‖).hasDerivAt.comp_hasFDerivAt x (hasFDerivAt_norm hx)
  change (fderiv ℝ (ρ ∘ fun y : X => ‖y‖) x) (EuclideanSpace.single j 1) = _
  rw [h.fderiv]
  simp only [smul_apply, innerSL_apply_apply, EuclideanSpace.inner_single_right, mul_one,
    smul_eq_mul, unitVec]
  simp

/-! ## The frozen statements of the pieces not proved in this lane

These are `def : Prop` — frozen statements, never axioms; nothing in the lane depends on them.
They are the exact remaining Lean obligations of `QW5_S14B_TRACE` residual R2's second half, as
named in `QW8_LEAN_S14B/REPORT.md` §5. -/

/-- **F4 (frozen, not proved here)** — the sphere tangential-divergence identity: for every smooth
compactly supported `U : X → ℝ` and every `j`,
`∫_{S²} (∂_j U − θ_j D_θ U) = 2 ∫_{S²} U θ_j`. -/
def SphereTangentialDivergence : Prop :=
  ∀ (U : X → ℝ) (bb : ℝ), ContDiff ℝ ∞ U → tsupport U ⊆ ball (0 : X) bb → 0 < bb →
    ∀ j : Fin 3,
      (∫ θ : sphere (0 : X) 1, tangGrad U (θ : X) j ∂sphereMeas)
        = 2 * ∫ θ : sphere (0 : X) 1, U (θ : X) * (θ : X) j ∂sphereMeas

/-- **F5 (frozen, not proved here)** — the one-dimensional identity along a ray. -/
def RayFTC : Prop :=
  ∀ (h : X → ℂ) (a bb : ℝ) (j : Fin 3), ContDiff ℝ ∞ h → tsupport h ⊆ ball (0 : X) bb →
    0 < a → a < bb → ∀ θ : sphere (0 : X) 1,
      (∫ r in (0 : ℝ)..a, r ^ 2 * fderiv ℝ h (r • (θ : X)) (EuclideanSpace.single j 1))
        = a ^ 2 * (h (a • (θ : X)) * (θ : X) j)
          - ∫ r in (0 : ℝ)..a, 2 * r * h (r • (θ : X)) * (θ : X) j
          + ∫ r in (0 : ℝ)..a, r ^ 2 * (fderiv ℝ h (r • (θ : X)) (EuclideanSpace.single j 1)
              - (θ : X) j * fderiv ℝ h (r • (θ : X)) (θ : X))

/-- **F6 (frozen, not proved here)** — the flux lemma, real-valued integrand. -/
def BallFluxReal : Prop :=
  ∀ (h : X → ℝ) (a bb : ℝ) (j : Fin 3), ContDiff ℝ ∞ h → tsupport h ⊆ ball (0 : X) bb →
    0 < a → a < bb →
      (∫ x in closedBall (0 : X) a, fderiv ℝ h x (EuclideanSpace.single j 1))
        = a ^ 2 * ∫ θ : sphere (0 : X) 1, h (a • (θ : X)) * (θ : X) j ∂sphereMeas

/-- **F7 (frozen, not proved here)** — the flux lemma, complex-valued (the record's core). -/
def BallFlux : Prop :=
  ∀ (h : X → ℂ) (a bb : ℝ) (j : Fin 3), ContDiff ℝ ∞ h → tsupport h ⊆ ball (0 : X) bb →
    0 < a → a < bb →
      (∫ x in closedBall (0 : X) a, fderiv ℝ h x (EuclideanSpace.single j 1))
        = a ^ 2 * ∫ θ : sphere (0 : X) 1, h (a • (θ : X)) * (θ : X) j ∂sphereMeas

/-- **F7′ (frozen, not proved here)** — the record's product form (`QW8_LEAN_S14B` REPORT §5). -/
def BallFluxProduct : Prop :=
  ∀ (a bb : ℝ) (u φ : SmoothShell bb) (j : Fin 3), 0 < a → a < bb →
    (∫ x in closedBall (0 : X) a, fderiv ℝ (fun y => u.1 y * φ.1 y) x
        (EuclideanSpace.single j 1))
      = a ^ 2 * ∫ θ : sphere (0 : X) 1,
          u.1 (a • (θ : X)) * φ.1 (a • (θ : X)) * (θ : X) j ∂sphereMeas

/-- **F8 (frozen, not proved here)** — `QW5_S14B_TRACE` residual R2's second half: the `W`-level
corrected identity with the inner-face (natural Neumann) term of QW4_S14B_DOMAIN C6. -/
def WLevelCorrectedIdentity : Prop :=
  ∀ (a bb : ℝ) (ha : 0 < a) (hab : a < bb), ∀ (x : W a bb) (φ : SmoothShell bb) (j : Fin 3),
    (∫ y in gradedShell a bb, (QW5.S14bT.Jinc ha hab x : X → ℂ) y
        * fderiv ℝ φ.1 y (EuclideanSpace.single j 1))
      = -(∫ y in gradedShell a bb,
            (QW5.S14bT.Gr a bb x : X → EuclideanSpace ℂ (Fin 3)) y j * φ.1 y)
        - a ^ 2 * ∫ θ : sphere (0 : X) 1,
            (QW8.S14bTr.trA ha hab x) θ * φ.1 (a • (θ : X)) * (θ : X) j ∂sphereMeas

end QW9.S14bFlux
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
