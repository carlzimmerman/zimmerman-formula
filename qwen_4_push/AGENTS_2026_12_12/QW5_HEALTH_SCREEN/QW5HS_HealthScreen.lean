import DRV1.Scalar
import Mathlib.Tactic

/-!
# QW5HS — the healthy (epsilon, alpha) domain of the record's own reduced scalar
Lane QW5_HEALTH_SCREEN, wave 2026-12-12. Carl's decision wave. Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled (this lane prints no
footing-dependent number).

OBJECT (all from the record, nothing invented here)
* `DRV1.km1M eps k omega r` — KM1's 3x3 coefficient matrix in (phi, s, psi), with the record's own
  convention `lambda = 1 + eps`, `alpha = r * eps` (fable_independent_2026/lean_2026/DRV1/Scalar.lean:7,24-33).
* `DRV1.scalar_healthy` / `DRV1.reduced_scalar` — A = (8+12 eps)/eps, B = 4(2-alpha)/alpha,
  `c_s^2 = eps(2-alpha)/(alpha(2+3 eps))` (DRV1/Scalar.lean:80-97).
* `DRV1.dispersion_is_det` — the Delta factor (DRV1/Scalar.lean:100-110).

THIS FILE PROVES (namespace QW5HS, exactly the standard three axioms, no unfinished proof):
1. the determinant of the kinetic matrix in the (eps, alpha) plane is
   `-16 k^4 (alpha (2+3 eps) omega^2 - eps (2-alpha) k^2)` (L1), so the single-mode zero locus is exactly
   the dispersion relation `omega^2 = c_s^2 k^2` (L2) — the physical surface, not a pathology;
2. the structural degeneracies: `det = 0` for every mode at eps = 0 (L3) with the explicit zero mode
   `(-omega, k, 0)` (L4, QW4's C-F), and a SECOND structural zero mode `(1, 0, 1)` at the isolated point
   (eps, alpha) = (-2/3, 2) (L5) where both A and B vanish;
3. the constraint-elimination coefficients `M00 = 2 alpha k^2`, `M11 = -2 eps k^2` (L6) and hence: the
   elimination is unavailable exactly on `alpha = 0` (L7) and, through `alpha = r eps`, on `eps = 0`;
4. the exact sign laws of A and B (L8-L13) and the ratio identity (L14);
5. THE MAP (L15): the record's health predicate `0 < A and 0 < B and 0 < c_s^2` holds on exactly
   `{0 < alpha < 2} ∩ ({eps > 0} ∪ {eps < -2/3})` — TWO open components, the second of which the record
   never states;
6. the exact sub-luminal criterion (L16-L17): `c_s^2 - 1 = 2(eps - alpha(1+2eps))/(alpha(2+3eps))`, so on
   the healthy domain `c_s^2 <= 1 <=> alpha >= eps/(1+2eps)`;
7. the locus crossings by IVT (L18-L19): A has a zero between eps = -1 and -1/2, at exactly eps = -2/3;
   c_s^2 at eps = 1 crosses 1 between alpha = 1/10 and 1, at exactly alpha = 1/3;
8. the eigenvalue-sign facts at sample points (L20-L23): the full 3x3 form is INDEFINITE at every healthy
   point of the record branch (a negative diagonal entry `M11 = -2 eps k^2` for eps > 0), and at a sample
   point of the second component; exact determinants and coefficient values.

SCOPE. This is the record's own reduced-scalar sign test, in the linear (Minkowski, k != 0) setting. It is
NOT a statement about form B's own scalar sector (the `(Q-1)^2`, `P.A`, `W`, `gamma_L F(Pi)` sector): that
question is OPEN and is not attempted here (QW4_HEALTH_CONST REPORT.md section 9 (ii)). The placement
(eps, alpha) = (0, 0) is the record's computer algebra (KM1 header, PNX1's reading); turning it into Lean is
OPEN and it is NOT a Lean hypothesis anywhere below. No physics is adopted; a green build checks the algebra.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
-/

noncomputable section

namespace QW5HS

open DRV1

/-! ## 0. Definitions (the record's own expressions, renamed only to avoid a clash) -/

/-- The record's reduced KINETIC coefficient (its `A`): `A(eps) = (8 + 12 eps)/eps`. -/
def Akin (eps : ℝ) : ℝ := (8 + 12 * eps) / eps

/-- The record's reduced GRADIENT coefficient (its `B`): `B(alpha) = 4 (2 - alpha)/alpha`. -/
def Bgrad (alpha : ℝ) : ℝ := 4 * (2 - alpha) / alpha

/-- The record's reduced sound speed squared: `eps (2 - alpha)/(alpha (2 + 3 eps))`. -/
def cs2 (eps alpha : ℝ) : ℝ := eps * (2 - alpha) / (alpha * (2 + 3 * eps))

/-- The kinetic matrix in the (eps, alpha) plane: `km1M` at `r = alpha/eps` (defined for eps != 0;
at eps = 0 the record's map sends every r to alpha = 0, the blow-up of the parametrisation). -/
def M2 (eps alpha k om : ℝ) : Fin 3 → Fin 3 → ℝ := km1M eps k om (alpha / eps)

/-- The quadratic form of a 3x3 matrix on a 3-vector. -/
def qform (M : Fin 3 → Fin 3 → ℝ) (v : Fin 3 → ℝ) : ℝ := ∑ i : Fin 3, ∑ j : Fin 3, M i j * v i * v j

/-- QW4's zero-mode vector at eps = 0. -/
def kerVec (om k : ℝ) : Fin 3 → ℝ
  | 0 => -om
  | 1 => k
  | 2 => 0

/-- The second structural zero mode, at (eps, alpha) = (-2/3, 2). -/
def dvec : Fin 3 → ℝ
  | 0 => 1
  | 1 => 0
  | 2 => 1

/-- The standard basis vectors and one mixed witness vector. -/
def e0 : Fin 3 → ℝ := ![1, 0, 0]
def e1 : Fin 3 → ℝ := ![0, 1, 0]
def e2 : Fin 3 → ℝ := ![0, 0, 1]
def v201 : Fin 3 → ℝ := ![2, 0, 1]

/-! ## 1. The determinant in the (eps, alpha) plane -/

/-- L1. For eps != 0 the kinetic determinant is `-16 k^4 (alpha (2+3 eps) omega^2 - eps (2-alpha) k^2)`:
a POLYNOMIAL in (eps, alpha), with no residual division. Verified independently in exact sympy
(qw5hs_paths.py K2: symbolic difference 0 and 8/8 rational spot checks). -/
theorem det_alpha_form (eps alpha k om : ℝ) (he : eps ≠ 0) :
    Matrix.det (Matrix.of (M2 eps alpha k om))
      = -16 * k ^ 4 * (alpha * (2 + 3 * eps) * om ^ 2 - eps * (2 - alpha) * k ^ 2) := by
  rw [Matrix.det_fin_three]
  simp [Matrix.of_apply, M2, km1M]
  field_simp
  ring

/-- L2. On the domain where `c_s^2` is defined (eps, alpha, 2+3 eps all nonzero, k != 0) the determinant
vanishes exactly on the physical dispersion surface `omega^2 = c_s^2 k^2`. So the single-mode zero locus
of the kinetic matrix is the reduced scalar's own massless dispersion relation, not a pathology. -/
theorem det_dispersion_iff (eps alpha k om : ℝ) (he : eps ≠ 0) (ha : alpha ≠ 0)
    (h23 : 2 + 3 * eps ≠ 0) (hk : k ≠ 0) :
    Matrix.det (Matrix.of (M2 eps alpha k om)) = 0 ↔ om ^ 2 = cs2 eps alpha * k ^ 2 := by
  rw [det_alpha_form eps alpha k om he]
  have hk4 : k ^ 4 ≠ 0 := pow_ne_zero 4 hk
  have h16 : (-16 : ℝ) ≠ 0 := by norm_num
  have h16k : (-16 : ℝ) * k ^ 4 ≠ 0 := mul_ne_zero h16 hk4
  have hden : alpha * (2 + 3 * eps) ≠ 0 := mul_ne_zero ha h23
  constructor
  · intro h
    have h2 : alpha * (2 + 3 * eps) * om ^ 2 - eps * (2 - alpha) * k ^ 2 = 0 := by
      rcases mul_eq_zero.mp h with h' | h'
      · exact absurd h' h16k
      · exact h'
    have h3 : alpha * (2 + 3 * eps) * om ^ 2 = eps * (2 - alpha) * k ^ 2 := by linarith
    have hcs : cs2 eps alpha * k ^ 2 = eps * (2 - alpha) * k ^ 2 / (alpha * (2 + 3 * eps)) := by
      unfold cs2; ring
    rw [hcs, eq_div_iff hden]
    rw [mul_comm (alpha * (2 + 3 * eps)) (om ^ 2)] at h3
    linarith
  · intro h
    rw [h]
    unfold cs2
    field_simp
    ring

/-! ## 2. Structural degeneracies: eps = 0 and the isolated point (-2/3, 2) -/

/-- L3. At eps = 0 the determinant vanishes for every (k, omega, r) — QW4 C-D/C-E, restated here as the
eps = 0 slice of the map. -/
theorem det_zero_at_eps_zero (r k om : ℝ) :
    Matrix.det (Matrix.of (fun i j => km1M (0 : ℝ) k om r i j)) = 0 := by
  rw [Matrix.det_fin_three]
  simp [Matrix.of_apply, km1M]

/-- L4. At eps = 0 the vector `(-omega, k, 0)` is annihilated by every row of the kinetic matrix, for every
(r, k, omega): the structural zero mode (QW4 C-F). Nontrivial whenever (omega, k) != (0, 0). -/
theorem zero_mode_eps_zero (r k om : ℝ) :
    (∑ j : Fin 3, km1M (0 : ℝ) k om r 0 j * kerVec om k j = 0) ∧
    (∑ j : Fin 3, km1M (0 : ℝ) k om r 1 j * kerVec om k j = 0) ∧
    (∑ j : Fin 3, km1M (0 : ℝ) k om r 2 j * kerVec om k j = 0) := by
  refine ⟨?_, ?_, ?_⟩ <;> simp [Fin.sum_univ_three, km1M, kerVec] <;> ring

/-- L4'. The same at eps = 0 in the (eps, alpha) reading: `alpha/0 = 0` in total division, so every point
of the line eps = 0 carries the zero mode. -/
theorem zero_mode_alpha_line (alpha k om : ℝ) :
    (∑ j : Fin 3, M2 (0 : ℝ) alpha k om 0 j * kerVec om k j = 0) ∧
    (∑ j : Fin 3, M2 (0 : ℝ) alpha k om 1 j * kerVec om k j = 0) ∧
    (∑ j : Fin 3, M2 (0 : ℝ) alpha k om 2 j * kerVec om k j = 0) := by
  have h := zero_mode_eps_zero (0 : ℝ) k om
  simpa [M2] using h

/-- L5. The SECOND structural degeneracy: at (eps, alpha) = (-2/3, 2) — where A = 0 and B = 0 both hold —
the vector `(1, 0, 1)` is annihilated by every row of the kinetic matrix, for every (k, omega). The matrix
is then rank 2 and its determinant vanishes identically in omega (sympy K4/K5). -/
theorem zero_mode_double (k om : ℝ) :
    (∑ j : Fin 3, km1M (-2/3) k om (-3) 0 j * dvec j = 0) ∧
    (∑ j : Fin 3, km1M (-2/3) k om (-3) 1 j * dvec j = 0) ∧
    (∑ j : Fin 3, km1M (-2/3) k om (-3) 2 j * dvec j = 0) := by
  refine ⟨?_, ?_, ?_⟩ <;> simp [Fin.sum_univ_three, km1M, dvec] <;> norm_num

/-- L5'. The same at (eps, alpha) = (-2/3, 2) in the (eps, alpha) reading: `2/(-2/3) = -3`. -/
theorem zero_mode_double_M2 (k om : ℝ) :
    (∑ j : Fin 3, M2 (-2/3) 2 k om 0 j * dvec j = 0) ∧
    (∑ j : Fin 3, M2 (-2/3) 2 k om 1 j * dvec j = 0) ∧
    (∑ j : Fin 3, M2 (-2/3) 2 k om 2 j * dvec j = 0) := by
  have hr : (2 : ℝ) / (-2/3) = -3 := by norm_num
  have h : (∑ j : Fin 3, km1M (-2/3) k om (-3) 0 j * dvec j = 0) ∧
      (∑ j : Fin 3, km1M (-2/3) k om (-3) 1 j * dvec j = 0) ∧
      (∑ j : Fin 3, km1M (-2/3) k om (-3) 2 j * dvec j = 0) :=
    zero_mode_double k om
  simpa [M2, hr] using h

/-! ## 3. The constraint elimination -/

/-- L6. The two coefficients the elimination divides by: `M00 = 2 alpha k^2` and `M11 = -2 eps k^2`
(eps != 0). Their vanishing is exactly the unavailability of `reduced_scalar`. -/
theorem elim_coeffs (eps alpha k om : ℝ) (he : eps ≠ 0) :
    M2 eps alpha k om 0 0 = 2 * alpha * k ^ 2 ∧ M2 eps alpha k om 1 1 = -2 * eps * k ^ 2 := by
  constructor <;> simp only [M2, km1M] <;> field_simp

/-- L7. With k != 0 and eps != 0 the elimination is unavailable exactly at alpha = 0. (The other
unavailability is eps = 0 itself, where the map alpha = r eps collapses and `M00`, `M11` both vanish.) -/
theorem elim_degenerate_iff (eps alpha k om : ℝ) (he : eps ≠ 0) (hk : k ≠ 0) :
    (M2 eps alpha k om 0 0 = 0 ∨ M2 eps alpha k om 1 1 = 0) ↔ alpha = 0 := by
  obtain ⟨h00, h11⟩ := elim_coeffs eps alpha k om he
  rw [h00, h11]
  have hk2 : k ^ 2 ≠ 0 := pow_ne_zero 2 hk
  constructor
  · rintro (h | h)
    · have h2 : 2 * alpha = 0 := by
        by_contra hc
        exact absurd h (mul_ne_zero hc hk2)
      linarith
    · have hne : -2 * eps * k ^ 2 ≠ 0 := by
        refine mul_ne_zero (mul_ne_zero (by norm_num) he) hk2
      exact absurd h hne
  · intro h
    left
    rw [h]
    ring

/-! ## 4. The exact sign laws of A and B -/

/-- L8. `A > 0` exactly on `eps > 0` or `eps < -2/3` (both factors of `4(2+3 eps)/eps` have the same sign).
The record's `scalar_healthy` only ever states the `eps > 0` half. -/
theorem A_pos_iff (eps : ℝ) (he : eps ≠ 0) : 0 < Akin eps ↔ (0 < eps ∨ eps < -2 / 3) := by
  have hA : Akin eps = 4 * (2 + 3 * eps) / eps := by unfold Akin; ring
  rw [hA, div_pos_iff]
  constructor
  · rintro (⟨h1, h2⟩ | ⟨h1, h2⟩)
    · left; exact h2
    · right; linarith
  · rintro (h | h)
    · exact Or.inl ⟨by linarith, h⟩
    · exact Or.inr ⟨by linarith, by linarith⟩

/-- L9. `A < 0` exactly on the record's ghost band `-2/3 < eps < 0` — the iff closure of
`DRV1.ghost_if_eps_neg` (the record proves only the one direction). -/
theorem A_neg_iff (eps : ℝ) (he : eps ≠ 0) : Akin eps < 0 ↔ (-2 / 3 < eps ∧ eps < 0) := by
  have hA : Akin eps = 4 * (2 + 3 * eps) / eps := by unfold Akin; ring
  rw [hA, div_neg_iff]
  constructor
  · rintro (⟨h1, h2⟩ | ⟨h1, h2⟩)
    · exact ⟨by linarith, h2⟩
    · exfalso; linarith
  · rintro ⟨h1, h2⟩
    exact Or.inl ⟨by linarith, h2⟩

/-- L10. `A = 0` exactly at eps = -2/3 (the zero-kinetic line). -/
theorem A_eq_zero_iff (eps : ℝ) (he : eps ≠ 0) : Akin eps = 0 ↔ eps = -2 / 3 := by
  have hA : Akin eps = 4 * (2 + 3 * eps) / eps := by unfold Akin; ring
  rw [hA, div_eq_zero_iff]
  constructor
  · rintro (h | h)
    · linarith
    · exact absurd h he
  · intro h; left; rw [h]; ring

/-- L11. `B > 0` exactly on `0 < alpha < 2`. -/
theorem B_pos_iff (alpha : ℝ) (ha : alpha ≠ 0) : 0 < Bgrad alpha ↔ (0 < alpha ∧ alpha < 2) := by
  have hB : Bgrad alpha = 4 * (2 - alpha) / alpha := by unfold Bgrad; ring
  rw [hB, div_pos_iff]
  constructor
  · rintro (⟨h1, h2⟩ | ⟨h1, h2⟩)
    · exact ⟨h2, by linarith⟩
    · exfalso; linarith
  · rintro ⟨h1, h2⟩
    exact Or.inl ⟨by linarith, h1⟩

/-- L12. `B < 0` exactly on `alpha < 0` or `2 < alpha`. -/
theorem B_neg_iff (alpha : ℝ) (ha : alpha ≠ 0) : Bgrad alpha < 0 ↔ (alpha < 0 ∨ 2 < alpha) := by
  have hB : Bgrad alpha = 4 * (2 - alpha) / alpha := by unfold Bgrad; ring
  rw [hB, div_neg_iff]
  constructor
  · rintro (⟨h1, h2⟩ | ⟨h1, h2⟩)
    · left; linarith
    · right; linarith
  · rintro (h | h)
    · exact Or.inl ⟨by linarith, h⟩
    · exact Or.inr ⟨by linarith, by linarith⟩

/-- L13. `B = 0` exactly at alpha = 2 (the zero-gradient line). -/
theorem B_eq_zero_iff (alpha : ℝ) (ha : alpha ≠ 0) : Bgrad alpha = 0 ↔ alpha = 2 := by
  have hB : Bgrad alpha = 4 * (2 - alpha) / alpha := by unfold Bgrad; ring
  rw [hB, div_eq_zero_iff]
  constructor
  · rintro (h | h)
    · linarith
    · exact absurd h ha
  · intro h; left; rw [h]; ring

/-- L14. The record's ratio identity: `B/A = c_s^2`. -/
theorem cs2_ratio (eps alpha : ℝ) (he : eps ≠ 0) (ha : alpha ≠ 0) (h23 : 2 + 3 * eps ≠ 0) :
    Bgrad alpha / Akin eps = cs2 eps alpha := by
  have hA : Akin eps = 4 * (2 + 3 * eps) / eps := by unfold Akin; ring
  have hB : Bgrad alpha = 4 * (2 - alpha) / alpha := by unfold Bgrad; ring
  have hden : alpha * (2 + 3 * eps) ≠ 0 := mul_ne_zero ha h23
  rw [hA, hB]
  unfold cs2
  rw [eq_div_iff hden]
  field_simp

/-! ## 5. THE MAP: the health domain in the (eps, alpha) plane -/

/-- L15. THE FROZEN MAP. The record's health predicate `0 < A and 0 < B and 0 < c_s^2` holds on exactly
`{0 < alpha < 2} ∩ ({eps > 0} ∪ {eps < -2/3})` — two open components:
P1 = `{eps > 0, 0 < alpha < 2}` (the record's own stated region), and
P2 = `{eps < -2/3, 0 < alpha < 2}` (which the record never states; on it A > 0 because BOTH factors of
4(2+3 eps)/eps are negative, and c_s^2 = B/A > 0). The third conjunct is implied by the first two through
the ratio identity, so the predicate is the conjunction of the two sign tests. -/
theorem health_iff (eps alpha : ℝ) (he : eps ≠ 0) (ha : alpha ≠ 0) :
    (0 < Akin eps ∧ 0 < Bgrad alpha ∧ 0 < cs2 eps alpha) ↔
      (0 < alpha ∧ alpha < 2 ∧ (0 < eps ∨ eps < -2 / 3)) := by
  constructor
  · rintro ⟨hA, hB, _⟩
    have h2 := (B_pos_iff alpha ha).mp hB
    exact ⟨h2.1, h2.2, (A_pos_iff eps he).mp hA⟩
  · rintro ⟨h1, h2, h3⟩
    have hA : 0 < Akin eps := (A_pos_iff eps he).mpr h3
    have hB : 0 < Bgrad alpha := (B_pos_iff alpha ha).mpr ⟨h1, h2⟩
    have h23 : 2 + 3 * eps ≠ 0 := by
      rcases h3 with h | h
      · have : 0 < 2 + 3 * eps := by linarith
        intro hc; linarith
      · have : 2 + 3 * eps < 0 := by linarith
        intro hc; linarith
    refine ⟨hA, hB, ?_⟩
    rw [← cs2_ratio eps alpha he ha h23]
    exact div_pos hB hA

/-! ## 6. The sub-luminal (physical) branch -/

/-- L16. The exact sub-luminal identity: `c_s^2 - 1 = 2(eps - alpha(1+2 eps))/(alpha(2+3 eps))`.
So `c_s^2 = 1` exactly on the curve `alpha = eps/(1+2 eps)`. -/
theorem cs2_sub_one_identity (eps alpha : ℝ) (ha : alpha ≠ 0) (h23 : 2 + 3 * eps ≠ 0) :
    cs2 eps alpha - 1 = 2 * (eps - alpha * (1 + 2 * eps)) / (alpha * (2 + 3 * eps)) := by
  have hden : alpha * (2 + 3 * eps) ≠ 0 := mul_ne_zero ha h23
  have h2 : cs2 eps alpha * (alpha * (2 + 3 * eps)) = eps * (2 - alpha) := by
    unfold cs2
    exact div_mul_cancel₀ _ hden
  rw [eq_div_iff hden, sub_mul, h2, one_mul]
  ring

/-- L17. On the healthy domain, `c_s^2 <= 1` exactly when `alpha >= eps/(1+2 eps)`: the causal (sub-luminal)
part of each component. Both components obey the SAME criterion, because on P2 the factors `2+3 eps` and
`1+2 eps` are both negative, so the two sign flips cancel. (The record asks only `c_s^2 > 0`; this clause is
the frozen causal reading, L in FROZEN_CRITERIA section 2.) -/
theorem subluminal_iff (eps alpha : ℝ) (h : 0 < alpha ∧ alpha < 2 ∧ (0 < eps ∨ eps < -2 / 3)) :
    cs2 eps alpha ≤ 1 ↔ eps / (1 + 2 * eps) ≤ alpha := by
  obtain ⟨h1, h2, h3⟩ := h
  have ha : alpha ≠ 0 := ne_of_gt h1
  have h23 : 2 + 3 * eps ≠ 0 := by
    rcases h3 with h | h
    · have : 0 < 2 + 3 * eps := by linarith
      intro hc; linarith
    · have : 2 + 3 * eps < 0 := by linarith
      intro hc; linarith
  have h12 : 1 + 2 * eps ≠ 0 := by
    rcases h3 with h | h
    · have : 0 < 1 + 2 * eps := by linarith
      intro hc; linarith
    · have : 1 + 2 * eps < 0 := by linarith
      intro hc; linarith
  have hid := cs2_sub_one_identity eps alpha ha h23
  rw [← sub_nonpos, hid]
  rcases h3 with hpos | hneg
  · have hd : 0 < alpha * (2 + 3 * eps) := mul_pos h1 (by linarith)
    have h12p : 0 < 1 + 2 * eps := by linarith
    rw [div_le_iff₀ hd, div_le_iff₀ h12p]
    constructor <;> intro hx <;> linarith
  · have hd : alpha * (2 + 3 * eps) < 0 := mul_neg_of_pos_of_neg h1 (by linarith)
    have h12n : 1 + 2 * eps < 0 := by linarith
    rw [div_le_iff_of_neg hd]
    rw [div_le_iff_of_neg h12n]
    constructor <;> intro hx <;> linarith

/-! ## 7. The locus crossings, by the intermediate value theorem -/

/-- L18. IVT: A changes sign between eps = -1 (A = 4) and eps = -1/2 (A = -4), so it has a zero strictly
inside; L18b locates that zero exactly at eps = -2/3. This is the crossing of the ghost band's edge. -/
theorem exists_A_zero : ∃ eps ∈ Set.Ioo (-1 : ℝ) (-1/2), Akin eps = 0 := by
  have hcont : ContinuousOn Akin (Set.Icc (-1 : ℝ) (-1/2)) := by
    unfold Akin
    apply ContinuousOn.div
    · fun_prop
    · fun_prop
    · intro x hx
      simp only [Set.mem_Icc] at hx
      linarith [hx.2]
  have hmem : (0 : ℝ) ∈ Set.Ioo (Akin (-1/2)) (Akin (-1)) := by
    have h1 : Akin (-1/2) = -4 := by unfold Akin; norm_num
    have h2 : Akin (-1) = 4 := by unfold Akin; norm_num
    rw [h1, h2]; norm_num
  obtain ⟨c, hc, hfc⟩ :=
    intermediate_value_Ioo' (a := (-1 : ℝ)) (b := (-1/2 : ℝ)) (by norm_num) hcont hmem
  exact ⟨c, hc, hfc⟩

/-- L18b. The crossing is exactly eps = -2/3. -/
theorem A_zero_exact : Akin (-2/3) = 0 := by unfold Akin; norm_num

/-- L19. IVT: at eps = 1, c_s^2 falls from 19/5 at alpha = 1/10 to 1/5 at alpha = 1, so it crosses 1
strictly inside; L19b locates the crossing exactly at alpha = 1/3 = eps/(1+2 eps). -/
theorem exists_cs2_luminal : ∃ alpha ∈ Set.Ioo (1/10 : ℝ) 1, cs2 1 alpha = 1 := by
  have hcont : ContinuousOn (fun alpha => cs2 1 alpha) (Set.Icc (1/10 : ℝ) 1) := by
    unfold cs2
    apply ContinuousOn.div
    · fun_prop
    · fun_prop
    · intro x hx
      simp only [Set.mem_Icc] at hx
      have : (0 : ℝ) < x := by linarith [hx.1]
      positivity
  have hmem : (1 : ℝ) ∈ Set.Ioo (cs2 1 1) (cs2 1 (1/10)) := by
    have h1 : cs2 1 1 = 1/5 := by unfold cs2; norm_num
    have h2 : cs2 1 (1/10) = 19/5 := by unfold cs2; norm_num
    rw [h1, h2]; norm_num
  obtain ⟨c, hc, hfc⟩ :=
    intermediate_value_Ioo' (a := (1/10 : ℝ)) (b := 1) (by norm_num) hcont hmem
  exact ⟨c, hc, hfc⟩

/-- L19b. The crossing is exactly alpha = 1/3, which is eps/(1+2 eps) at eps = 1. -/
theorem cs2_luminal_exact : cs2 1 (1/3) = 1 := by unfold cs2; norm_num

/-! ## 8. Eigenvalue signs at sample points; the full 3x3 is indefinite -/

/-- L20a. The quadratic form on a basis vector is the corresponding diagonal entry. -/
theorem qform_e0 (M : Fin 3 → Fin 3 → ℝ) : qform M e0 = M 0 0 := by
  simp [qform, e0, Fin.sum_univ_three]

/-- L20b. Same for the second basis vector. -/
theorem qform_e1 (M : Fin 3 → Fin 3 → ℝ) : qform M e1 = M 1 1 := by
  simp [qform, e1, Fin.sum_univ_three]

/-- L20c. On the record's branch (eps > 0, alpha > 0) the full 3x3 form is INDEFINITE for every mode:
`Q(e0) = 2 alpha k^2 > 0` but `Q(e1) = -2 eps k^2 < 0`. Hence "positive kinetic eigenvalues of km1M" is
not a well-posed demand: the constraints make the 3x3 indefinite at every healthy point of P1, and the
health content lives entirely in the reduced coefficient A. -/
theorem form_indefinite_branch1 (eps alpha k om : ℝ) (he : 0 < eps) (ha : 0 < alpha) (hk : k ≠ 0) :
    0 < qform (M2 eps alpha k om) e0 ∧ qform (M2 eps alpha k om) e1 < 0 := by
  have h := elim_coeffs eps alpha k om (ne_of_gt he)
  rw [qform_e0, qform_e1, h.1, h.2]
  have hk2 : 0 < k ^ 2 := sq_pos_of_ne_zero hk
  constructor
  · positivity
  · nlinarith

/-- L20d. At the second-component sample (eps, alpha) = (-1, 1/2), k = omega = 1, the form is indefinite
too: `Q(2,0,1) = -2 < 0` while `Q(e1) = 2 > 0`. -/
theorem form_indefinite_branch2_sample :
    qform (M2 (-1) (1/2) 1 1) v201 = -2 ∧ qform (M2 (-1) (1/2) 1 1) e1 = 2 := by
  constructor
  · simp [qform, v201, Fin.sum_univ_three, M2, km1M]
    norm_num
  · simp [qform, e1, Fin.sum_univ_three, M2, km1M]

/-- L20e. The quadratic form on the third basis vector. -/
theorem qform_e2 (M : Fin 3 → Fin 3 → ℝ) : qform M e2 = M 2 2 := by
  simp [qform, e2, Fin.sum_univ_three]

/-- L20f. The third diagonal entry at the healthy sample point (1,1,k=1,omega=1) is `M22 = -26 < 0`
(the witness the frozen L20 names): at that point two diagonal entries are negative and `M00 = 2` positive,
so the 3x3 form is indefinite there as well. -/
theorem qform_e2_sample : qform (M2 1 1 1 1) e2 = -26 := by
  rw [qform_e2]
  norm_num [M2, km1M]

/-- L21. Exact determinants at the two healthy sample points (off the dispersion surface, so nonzero).
The r-slot is `alpha/eps`: at (eps, alpha) = (1/10, 1) that is r = 10. -/
theorem det_sample_11 : Matrix.det (Matrix.of (fun i j => km1M 1 1 1 1 i j)) = -64 := by
  rw [Matrix.det_fin_three]
  simp [Matrix.of_apply, km1M]
  norm_num

theorem det_sample_tenth : Matrix.det (Matrix.of (fun i j => km1M (1/10) 1 1 10 i j)) = -176/5 := by
  rw [Matrix.det_fin_three]
  simp [Matrix.of_apply, km1M]
  norm_num

/-- L22. The determinant is nonzero at those points, so the constraint system has no zero mode there. -/
theorem det_sample_11_ne_zero : Matrix.det (Matrix.of (fun i j => km1M 1 1 1 1 i j)) ≠ 0 := by
  rw [det_sample_11]; norm_num

/-- L23. Exact coefficient values at the frozen witnesses. -/
theorem A_one : Akin 1 = 20 := by unfold Akin; norm_num
theorem A_tenth : Akin (1/10) = 92 := by unfold Akin; norm_num
theorem A_neg_one : Akin (-1) = 4 := by unfold Akin; norm_num
theorem A_neg_third : Akin (-1/3) = -12 := by unfold Akin; norm_num
theorem B_one : Bgrad 1 = 4 := by unfold Bgrad; norm_num
theorem B_tenth : Bgrad (1/10) = 76 := by unfold Bgrad; norm_num
theorem B_neg_one : Bgrad (-1) = -12 := by unfold Bgrad; norm_num

/-- L24. The three-way non-extendability at eps = 1/10: three values of alpha give three different exact
`c_s^2`, so no continuous extension to the origin exists (QW4 C-H, strengthened to three directions). -/
theorem cs2_three_way_at_tenth :
    cs2 (1/10) (1/10) = 19/23 ∧ cs2 (1/10) (1/100) = 199/23 ∧ cs2 (1/10) 1 = 1/23 := by
  refine ⟨?_, ?_, ?_⟩ <;> unfold cs2 <;> norm_num

/-- L25. The record's own `scalar_healthy` is true on its region; instantiated at (1,1) through L8/L11 and
the ratio identity, giving the values of L23. (The record's theorem itself is cited, not re-derived.) -/
theorem record_instance_at_one :
    0 < Akin 1 ∧ 0 < Bgrad 1 ∧ 0 < cs2 1 1 := by
  refine ⟨by rw [A_one]; norm_num, by rw [B_one]; norm_num, ?_⟩
  unfold cs2; norm_num

end QW5HS

end

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
-- adopts nothing; changes no gate word.
