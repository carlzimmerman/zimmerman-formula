import Mathlib

/-!
# CNG2 addendum A1 — drift-free conditional no-go for N-scalar realisations (Lean certificate)

Scope: **mathematics only**, zero unfinished proofs, **no `axiom` declarations**.
No assumption on the field-space direction of the background (premise P-U is not used).

Setting (derived in `cng2_a1_drift.py`, M4a/M4b): on a static spherical background with
radial field-space gradient G at Newtonian strength y = g_N,
* A = time-kinetic matrix, B = radial fluctuation matrix = Hessian of Ψ(G) = ½F(GGᵀ);
* field equation ∇Ψ(G) = A G = y c; differentiated along the solution, B G' = c;
* scalar-carried acceleration a(y) = c·G, a'(y) = c·G'.

Certified:
* `cs_psd`: Cauchy–Schwarz for a symmetric positive-semidefinite form.
* `drift_bound` (M4c): B ≤ λA (every mode speed² ≤ λ) implies a ≤ λ y a'.  So
  c²_max ≥ a/(y a') = 1/(d ln a/d ln y); deep regime (a ∝ √y): ≥ 2 (`deep_bound_two`).
* `every_mond_nu_decreases` (M4d): any a with a/y → ∞ at 0⁺ and a/y → L at ∞ has ξ > 0
  with a(ξ) > ξ a'(ξ).
* `superluminal_somewhere`, `conditional_drift_nogo`: P-AADNR the only premise.

NOT certified: P-AADNR (contested), M4a/M4b (sympy + numerics in the script), Galileon,
vector or bimetric realisations.
-/

namespace DriftNoGo

open Filter Topology Set Matrix

def qf {n : ℕ} (A : Matrix (Fin n) (Fin n) ℝ) (v : Fin n → ℝ) : ℝ := v ⬝ᵥ (A *ᵥ v)

def AllSubluminal {n : ℕ} (A B : Matrix (Fin n) (Fin n) ℝ) : Prop := ∀ w, qf B w ≤ qf A w

/-- Discriminant lemma. -/
lemma disc {p q s : ℝ} (hs : 0 ≤ s) (h : ∀ t : ℝ, 0 ≤ p + 2 * t * q + t ^ 2 * s) :
    q ^ 2 ≤ p * s := by
  rcases hs.lt_or_eq with hs' | hs'
  · have h1 := h (-q / s)
    have e : p + 2 * (-q / s) * q + (-q / s) ^ 2 * s = (p * s - q ^ 2) / s := by
      field_simp; ring
    rw [e, le_div_iff₀ hs', zero_mul] at h1
    linarith
  · subst hs'
    by_contra hq
    push_neg at hq
    have hq0 : q ≠ 0 := by
      intro h0; rw [h0] at hq; simp at hq
    have h1 := h (-(p + 1) / (2 * q))
    have e : p + 2 * (-(p + 1) / (2 * q)) * q + (-(p + 1) / (2 * q)) ^ 2 * 0 = -1 := by
      field_simp; ring
    rw [e] at h1
    linarith

/-- Symmetry of the bilinear form of a symmetric matrix. -/
lemma bf_symm {n : ℕ} {B : Matrix (Fin n) (Fin n) ℝ} (hB : Bᵀ = B) (x y : Fin n → ℝ) :
    x ⬝ᵥ (B *ᵥ y) = y ⬝ᵥ (B *ᵥ x) := by
  rw [dotProduct_mulVec, ← mulVec_transpose, hB, dotProduct_comm]

/-- Expansion of qf B (u + t G). -/
lemma qf_expand {n : ℕ} {B : Matrix (Fin n) (Fin n) ℝ} (hB : Bᵀ = B) (u G : Fin n → ℝ) (t : ℝ) :
    qf B (u + t • G) = qf B u + 2 * t * (G ⬝ᵥ (B *ᵥ u)) + t ^ 2 * qf B G := by
  unfold qf
  have hs := bf_symm hB u G
  simp only [mulVec_add, mulVec_smul, dotProduct_add, add_dotProduct, dotProduct_smul,
    smul_dotProduct, smul_eq_mul]
  rw [hs]
  ring

/-- Cauchy–Schwarz for a symmetric positive-semidefinite form. -/
theorem cs_psd {n : ℕ} {B : Matrix (Fin n) (Fin n) ℝ} (hB : Bᵀ = B) (hpsd : ∀ w, 0 ≤ qf B w)
    (u G : Fin n → ℝ) : (G ⬝ᵥ (B *ᵥ u)) ^ 2 ≤ qf B u * qf B G := by
  apply disc (hpsd G)
  intro t
  have := hpsd (u + t • G)
  rw [qf_expand hB] at this
  linarith

/-- M4c, the drift bound: B ≤ λA forces a ≤ λ y a'. -/
theorem drift_bound {n : ℕ} (A B : Matrix (Fin n) (Fin n) ℝ) (hB : Bᵀ = B)
    (hpsd : ∀ w, 0 ≤ qf B w) {lam y : ℝ} (_hlam : 0 < lam) (_hy : 0 < y)
    (hsub : ∀ w, qf B w ≤ lam * qf A w) (G u c : Fin n → ℝ)
    (hAG : A *ᵥ G = y • c) (hBu : B *ᵥ u = c) (ha : 0 < c ⬝ᵥ G) :
    c ⬝ᵥ G ≤ lam * y * (c ⬝ᵥ u) := by
  have hcG : c ⬝ᵥ G = G ⬝ᵥ (B *ᵥ u) := by rw [hBu, dotProduct_comm]
  have hcu : c ⬝ᵥ u = qf B u := by unfold qf; rw [hBu, dotProduct_comm]
  have hAGq : qf A G = y * (c ⬝ᵥ G) := by
    unfold qf; rw [hAG, dotProduct_smul, smul_eq_mul, dotProduct_comm]
  have cs := cs_psd hB hpsd u G
  rw [← hcG] at cs
  have h1 := hsub G
  rw [hAGq] at h1
  have hu0 : 0 ≤ qf B u := hpsd u
  have key : (c ⬝ᵥ G) ^ 2 ≤ (c ⬝ᵥ G) * (lam * y * (c ⬝ᵥ u)) := by
    rw [hcu]
    calc (c ⬝ᵥ G) ^ 2 ≤ qf B u * qf B G := cs
      _ ≤ qf B u * (lam * (y * (c ⬝ᵥ G))) := mul_le_mul_of_nonneg_left h1 hu0
      _ = (c ⬝ᵥ G) * (lam * y * qf B u) := by ring
  nlinarith [key, ha]

/-- Deep regime: a' = a/(2y) (a ∝ √y) forces λ ≥ 2. -/
theorem deep_bound_two {a a' lam y : ℝ} (ha : 0 < a) (hy : 0 < y) (hd : a' = a / (2 * y))
    (hb : a ≤ lam * y * a') : 2 ≤ lam := by
  rw [hd] at hb
  have e : lam * y * (a / (2 * y)) = lam * a / 2 := by field_simp
  rw [e] at hb
  nlinarith

/-- M4d: ν = a/y runs from ∞ (deep) to L (Newtonian), so it decreases somewhere:
some ξ > 0 has a(ξ) > ξ a'(ξ). -/
theorem every_mond_nu_decreases {a : ℝ → ℝ} {L : ℝ} (hdiff : DifferentiableOn ℝ a (Ioi 0))
    (hdeep : Tendsto (fun y => a y / y) (𝓝[>] 0) atTop)
    (hnewt : Tendsto (fun y => a y / y) atTop (𝓝 L)) :
    ∃ ξ, 0 < ξ ∧ ξ * deriv a ξ < a ξ := by
  set ν : ℝ → ℝ := fun y => a y / y with hν
  have e1 : ∀ᶠ x in 𝓝[>] (0:ℝ), L + 1 < ν x := hdeep.eventually (eventually_gt_atTop (L + 1))
  have e3 : ∀ᶠ x in 𝓝[>] (0:ℝ), 0 < x := self_mem_nhdsWithin
  obtain ⟨y₁, h11, h13⟩ := (e1.and e3).exists
  have f1 : ∀ᶠ x in atTop, ν x < L + 1 := hnewt.eventually (gt_mem_nhds (by linarith))
  have f2 : ∀ᶠ x in atTop, y₁ < x := eventually_gt_atTop y₁
  obtain ⟨y₂, h21, h22⟩ := (f1.and f2).exists
  have hsub : Icc y₁ y₂ ⊆ Ioi 0 := fun z hz => lt_of_lt_of_le h13 hz.1
  have hνdiff : DifferentiableOn ℝ ν (Ioi 0) := by
    intro z hz
    exact ((hdiff z hz).div differentiableWithinAt_id (ne_of_gt hz))
  obtain ⟨ξ, hξ, hder⟩ := exists_deriv_eq_slope ν h22 ((hνdiff.mono hsub).continuousOn)
    (hνdiff.mono (Ioo_subset_Icc_self.trans hsub))
  have hξ0 : 0 < ξ := lt_trans h13 hξ.1
  have hneg : deriv ν ξ < 0 := by
    rw [hder]; apply div_neg_of_neg_of_pos <;> linarith
  have hda : DifferentiableAt ℝ a ξ := hdiff.differentiableAt (Ioi_mem_nhds hξ0)
  have hdν : HasDerivAt ν ((deriv a ξ * ξ - a ξ * 1) / ξ ^ 2) ξ :=
    hda.hasDerivAt.div (hasDerivAt_id ξ) (ne_of_gt hξ0)
  rw [hdν.deriv] at hneg
  have hξ2 : 0 < ξ ^ 2 := by positivity
  have : deriv a ξ * ξ - a ξ * 1 < 0 := by
    by_contra hc; push_neg at hc
    have := div_nonneg hc hξ2.le; linarith
  refine ⟨ξ, hξ0, by linarith⟩

/-- A static spherical realisation of the law by N scalars (no direction assumption). -/
structure DriftRealisation (n : ℕ) where
  a : ℝ → ℝ
  L : ℝ
  diff : DifferentiableOn ℝ a (Ioi 0)
  deep : Tendsto (fun y => a y / y) (𝓝[>] 0) atTop
  newton : Tendsto (fun y => a y / y) atTop (𝓝 L)
  A : ℝ → Matrix (Fin n) (Fin n) ℝ
  B : ℝ → Matrix (Fin n) (Fin n) ℝ
  G : ℝ → Fin n → ℝ
  u : ℝ → Fin n → ℝ
  c : Fin n → ℝ
  symB : ∀ y, (B y)ᵀ = B y
  psdB : ∀ y, 0 < y → ∀ w, 0 ≤ qf (B y) w
  field : ∀ y, 0 < y → A y *ᵥ G y = y • c
  lin : ∀ y, 0 < y → B y *ᵥ u y = c
  acc : ∀ y, 0 < y → c ⬝ᵥ G y = a y
  accd : ∀ y, 0 < y → deriv a y = c ⬝ᵥ u y
  apos : ∀ y, 0 < y → 0 < a y

/-- Every realisation has a background with a superluminal mode, whatever the field-space
direction does. -/
theorem superluminal_somewhere {n : ℕ} (R : DriftRealisation n) :
    ∃ y, 0 < y ∧ ¬ AllSubluminal (R.A y) (R.B y) := by
  obtain ⟨ξ, hξ, hlt⟩ := every_mond_nu_decreases R.diff R.deep R.newton
  refine ⟨ξ, hξ, ?_⟩
  intro H
  have hb := drift_bound (R.A ξ) (R.B ξ) (R.symB ξ) (R.psdB ξ hξ) one_pos hξ
    (fun w => by simpa using H w) (R.G ξ) (R.u ξ) R.c (R.field ξ hξ) (R.lin ξ hξ)
    (by rw [R.acc ξ hξ]; exact R.apos ξ hξ)
  rw [R.acc ξ hξ, ← R.accd ξ hξ, one_mul] at hb
  linarith

/-- The conditional no-go, P-AADNR the only premise. -/
theorem conditional_drift_nogo {n : ℕ} (UVAnalytic : DriftRealisation n → Prop)
    (P_AADNR : ∀ R : DriftRealisation n,
      (∃ y, 0 < y ∧ ¬ AllSubluminal (R.A y) (R.B y)) → ¬ UVAnalytic R) :
    ∀ R : DriftRealisation n, ¬ UVAnalytic R :=
  fun R => P_AADNR R (superluminal_somewhere R)

end DriftNoGo

#print axioms DriftNoGo.cs_psd
#print axioms DriftNoGo.drift_bound
#print axioms DriftNoGo.deep_bound_two
#print axioms DriftNoGo.every_mond_nu_decreases
#print axioms DriftNoGo.superluminal_somewhere
#print axioms DriftNoGo.conditional_drift_nogo
