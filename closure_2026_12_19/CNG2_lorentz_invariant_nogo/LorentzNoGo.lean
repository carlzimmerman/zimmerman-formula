import Mathlib

/-!
# CNG2 — conditional no-go for N-scalar Lorentz-invariant realisations (Lean certificate)

Scope: **mathematics only**, zero unfinished proofs, **no `axiom` declarations**.

Certified:
* `trial_bound` (M2): if one trial polarisation v has vᵀBv > vᵀAv (trial speed² > 1, A-norm
  positive), then not all coupled modes are subluminal (B ≤ A as quadratic forms fails).
  Finite-dimensional, any N; no eigen-theory needed.
* `ray_growth` (M3): any f' = D on (0, Y₁) that is positive, differentiable and tends to 0 at
  0⁺ has a point ξ with D'(ξ) > 0 (mean value theorem). Arbitrary D.
* `trial_speed_identity`, `deep_trial_two`: the trial speed² is 1 + 2Y f''/f', and
  f' = k√Y (the deep law along a fixed ray, derived in the script) gives exactly 2.
* `superluminal_somewhere`: every ray realisation (fields below) has a background where some
  mode is superluminal.
* `conditional_lorentz_nogo`: from the premises **P-AADNR and P-U, both explicit hypotheses**,
  no theory that realises the law has a UV completion with an analytic S-matrix.

NOT certified: P-AADNR (Adams et al. 2006, contested), P-U (fixed field-space direction in the
deep regime; it fails strictly in 5 of 7 tested families, see CNG2_RESULT.md), the trial
dispersion (sympy, `cng2_lorentz_nogo.py`, M1) and f' → 0 from the deep law (sympy, M3), the
Galileon and vector parts (script), or anything about Lorentz-violating, medium, non-local or
bimetric realisations.
-/

namespace LorentzNoGo

open Filter Topology Set Matrix

/-- Quadratic form vᵀ A v. -/
def qf {n : ℕ} (A : Matrix (Fin n) (Fin n) ℝ) (v : Fin n → ℝ) : ℝ := v ⬝ᵥ (A *ᵥ v)

/-- All coupled modes along the propagation direction subluminal: B ≤ A as quadratic forms
(A = time-kinetic matrix, B = gradient matrix; speed² are the eigenvalues of A⁻¹B). -/
def AllSubluminal {n : ℕ} (A B : Matrix (Fin n) (Fin n) ℝ) : Prop := ∀ w, qf B w ≤ qf A w

/-- M2: one superluminal trial polarisation is enough. -/
theorem trial_bound {n : ℕ} (A B : Matrix (Fin n) (Fin n) ℝ) (v : Fin n → ℝ)
    (hA : 0 < qf A v) (h : 1 < qf B v / qf A v) : ¬ AllSubluminal A B := by
  intro H
  have h1 := H v
  have h2 : qf A v < qf B v := by
    rw [lt_div_iff₀ hA] at h
    linarith
  linarith

/-- M3: positive f' tending to 0 at 0⁺ increases somewhere on (0, Y₁). -/
theorem ray_growth {D : ℝ → ℝ} {Y₁ : ℝ} (hY : 0 < Y₁)
    (hpos : ∀ y ∈ Ioo 0 Y₁, 0 < D y)
    (hdiff : DifferentiableOn ℝ D (Ioo 0 Y₁))
    (hlim : Tendsto D (𝓝[>] 0) (𝓝 0)) :
    ∃ ξ ∈ Ioo 0 Y₁, 0 < deriv D ξ := by
  have hY2 : Y₁ / 2 ∈ Ioo 0 Y₁ := ⟨by positivity, by linarith⟩
  have hD2 := hpos (Y₁ / 2) hY2
  have e1 : ∀ᶠ x in 𝓝[>] (0:ℝ), D x < D (Y₁ / 2) := hlim.eventually (gt_mem_nhds hD2)
  have e2 : ∀ᶠ x in 𝓝[>] (0:ℝ), x < Y₁ / 2 := nhdsWithin_le_nhds (gt_mem_nhds hY2.1)
  have e3 : ∀ᶠ x in 𝓝[>] (0:ℝ), 0 < x := self_mem_nhdsWithin
  obtain ⟨x₀, h1, h2, h3⟩ := (e1.and (e2.and e3)).exists
  have hsub : Icc x₀ (Y₁ / 2) ⊆ Ioo 0 Y₁ :=
    fun y hy => ⟨lt_of_lt_of_le h3 hy.1, lt_of_le_of_lt hy.2 hY2.2⟩
  obtain ⟨ξ, hξ, hder⟩ := exists_deriv_eq_slope D h2 ((hdiff.mono hsub).continuousOn)
    (hdiff.mono (Ioo_subset_Icc_self.trans hsub))
  refine ⟨ξ, hsub (Ioo_subset_Icc_self hξ), ?_⟩
  rw [hder]
  apply div_pos <;> linarith

/-- M1 algebra: with nᵀAn = f' and nᵀBn = f' + 2Y f'', the trial speed² is 1 + 2Y f''/f'. -/
theorem trial_speed_identity {fp fpp Y : ℝ} (hfp : fp ≠ 0) :
    (fp + 2 * Y * fpp) / fp = 1 + 2 * Y * fpp / fp := by
  field_simp

/-- M3 deep value: f' = k√Y gives trial speed² exactly 2. -/
theorem deep_trial_two {k Y : ℝ} (hk : 0 < k) (hY : 0 < Y) :
    1 + 2 * Y * deriv (fun y => k * Real.sqrt y) Y / (k * Real.sqrt Y) = 2 := by
  have hd : deriv (fun y => k * Real.sqrt y) Y = k * (1 / (2 * Real.sqrt Y)) :=
    ((Real.hasDerivAt_sqrt hY.ne').const_mul k).deriv
  rw [hd]
  have hs : 0 < Real.sqrt Y := Real.sqrt_pos.mpr hY
  have hss : Real.sqrt Y * Real.sqrt Y = Y := Real.mul_self_sqrt hY.le
  have key : 2 * Y * (k * (1 / (2 * Real.sqrt Y))) / (k * Real.sqrt Y) = 1 := by
    rw [div_eq_one_iff_eq (by positivity)]
    field_simp
    nlinarith [hss]
  linarith [key]

/-- A realisation of the law along a fixed ray in field space (premise P-U supplies it):
D = f' along the ray, healthy (f' > 0), tending to 0 in the deep regime (M3, from the
field equation and the deep law), with the trial quadratic forms of M1. -/
structure RayRealisation (n : ℕ) where
  D : ℝ → ℝ
  Y₁ : ℝ
  hY : 0 < Y₁
  pos : ∀ y ∈ Ioo 0 Y₁, 0 < D y
  diff : DifferentiableOn ℝ D (Ioo 0 Y₁)
  deep : Tendsto D (𝓝[>] 0) (𝓝 0)
  A : ℝ → Matrix (Fin n) (Fin n) ℝ
  B : ℝ → Matrix (Fin n) (Fin n) ℝ
  v : ℝ → Fin n → ℝ
  trialA : ∀ y ∈ Ioo 0 Y₁, qf (A y) (v y) = D y
  trialB : ∀ y ∈ Ioo 0 Y₁, qf (B y) (v y) = D y + 2 * y * deriv D y

/-- Every ray realisation has a background on which some mode is superluminal. -/
theorem superluminal_somewhere {n : ℕ} (R : RayRealisation n) :
    ∃ y ∈ Ioo 0 R.Y₁, ¬ AllSubluminal (R.A y) (R.B y) := by
  obtain ⟨ξ, hξ, hd⟩ := ray_growth R.hY R.pos R.diff R.deep
  refine ⟨ξ, hξ, ?_⟩
  intro H
  have h1 := H (R.v ξ)
  rw [R.trialA ξ hξ, R.trialB ξ hξ] at h1
  have : 0 < 2 * ξ * deriv R.D ξ := mul_pos (mul_pos two_pos hξ.1) hd
  linarith

/-- The conditional no-go.  `Realises T` : theory T (N local Lorentz-invariant scalars) realises
the law; `RayOf T R` : R is T's ray realisation; `UVAnalytic T` : T has a UV completion whose
S-matrix obeys canonical analyticity (local QFT or perturbative string theory, by Adams et al.'s
scope).  P-U and P-AADNR are explicit hypotheses, not axioms. -/
theorem conditional_lorentz_nogo {n : ℕ} {Theory : Type}
    (Realises : Theory → Prop) (RayOf : Theory → RayRealisation n → Prop)
    (UVAnalytic : Theory → Prop)
    (P_U : ∀ T, Realises T → ∃ R, RayOf T R)
    (P_AADNR : ∀ T R, RayOf T R →
      (∃ y ∈ Ioo 0 R.Y₁, ¬ AllSubluminal (R.A y) (R.B y)) → ¬ UVAnalytic T) :
    ∀ T, Realises T → ¬ UVAnalytic T := by
  intro T hT
  obtain ⟨R, hR⟩ := P_U T hT
  exact P_AADNR T R hR (superluminal_somewhere R)

end LorentzNoGo

#print axioms LorentzNoGo.trial_bound
#print axioms LorentzNoGo.ray_growth
#print axioms LorentzNoGo.trial_speed_identity
#print axioms LorentzNoGo.deep_trial_two
#print axioms LorentzNoGo.superluminal_somewhere
#print axioms LorentzNoGo.conditional_lorentz_nogo
