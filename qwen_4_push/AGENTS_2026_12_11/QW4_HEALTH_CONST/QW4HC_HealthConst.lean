import DRV1.Scalar
import Mathlib.Tactic

/-!
# QW4HC — health at the action's own constants (lane QW4_HEALTH_CONST, wave 2026-12-11)

Carl's decision wave. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled (this lane prints no footing-dependent
number; the rule is stated for completeness).

QUESTION (Claude's ranked open question B5, qwen_4_push/instructions_from_claude/
01_OPEN_QUESTIONS.md §B5): DRV1.scalar_healthy (fable_independent_2026/lean_2026/DRV1/
Scalar.lean:90) certifies Minkowski scalar-sector health — no ghost (A > 0), no gradient
instability (B > 0), positive sound speed — only for eps > 0 and 0 < alpha < 2, with
A = (8 + 12 eps)/eps, B = 4(2 - alpha)/alpha. The record's computer algebra places form B's
action (A) OUTSIDE that range: KM1's map sets lambda - 1 = eps = c2 and alpha = c14
(real_research/khronon_momentum_2026/KM1_khronon_carries_phantom.py header lines 11-12), and
PNX1 reads the action's constants as c14 = 0 and c2 = 0 because the action contains no c1, c2,
c3 aether kinetic term and no constant alpha_c a^2 term
(closure_2026_12_10/PNX1_pn_from_action/RESULT.md "The action"; `PNX1.fj_undefined_at_action`).
SPN2 v2 states the same placement and marks it as computer algebra, not Lean
(closure_2026_12_11/SPN2_spine_note_v2/CHANGES_FROM_V1.md row 61).

PLACEMENT PREMISE (cited, NOT re-derived here and NOT a Lean hypothesis): under KM1's map the
action's constants land at (eps, alpha) = (0, 0). Every theorem below is an unconditional
statement about the record's own predicate and matrix AT that point; turning the placement
into Lean is named OPEN in REPORT.md.

WHAT THIS FILE CERTIFIES (namespace QW4HC, frozen in FROZEN_CRITERIA.md §4 as C-A .. C-I):
* C-A `not_healthy_at_action_constants`: the instantiated conclusion of `scalar_healthy` at
  (0, 0) is FALSE under the record's own arithmetic, where division is total (x/0 = 0 in
  Mathlib's fields): A, B and c_s^2 all totalize to 0, so each strict positivity conjunct is
  0 < 0. Word earned: STATEMENT FALSE at the placed point.
* C-B, C-C: the hypotheses of `scalar_healthy` are unsatisfiable at (0,0), and the placed
  point lies in NEITHER the health region NOR the ghost band `-2/3 < eps < 0` of
  `ghost_if_eps_neg`: it is the singular boundary of the parametrisation, not a point where
  the record's sign analysis speaks.
* C-D, C-E: the KM1 coefficient matrix is structurally singular at eps = 0 for EVERY
  (k, omega, r): det factors as -16 eps k^4 (eps k^2 r + 3 eps omega^2 r - 2 k^2 +
  2 omega^2 r), exhibiting the eps prefactor (the second factor is exactly the Delta of
  `dispersion_is_det`), hence det = 0 identically at the action's constants.
* C-F: explicit zero mode at eps = 0: kerVec(omega, k) = (-omega, k, 0) is annihilated by
  every row of km1M at eps = 0. The constraint elimination that produces A and B therefore
  has nothing to eliminate INTO at the placed point: the healthy single-mode structure
  presupposes the very quantities that vanish.
* C-G: the constraint-elimination identity behind A and B (`DRV1.reduced_scalar`, whose
  hypotheses are k != 0, eps != 0, r != 0) COLLAPSES at the placed point: at the witness
  (eps, k, omega, r) = (0, 1, 0, 1) its two sides totalize to 4 and 0, so the identity the
  health coefficients rest on is unavailable exactly where the action sits.
* C-H: c_s^2 = eps(2 - alpha)/(alpha(2 + 3 eps)) has NO continuous extension to the origin
  inside the health region: along the diagonal alpha = eps it cancels to (2 - eps)/(2 +
  3 eps) -> 1 (instance at eps = 1/10: 19/23, by norm_num), while along fixed alpha = 1 it
  is eps/(2 + 3 eps) -> 0 (instance at eps = 1/10: 1/23, by norm_num). The exact approach
  table (eps = 10^-1 .. 10^-6, both paths, rational arithmetic) is printed by
  qw4hc_paths.py; the LIMIT readings are table-reads, the cancellation identities and the two
  instance values are Lean-certified here.
* C-I: non-vacuity witness for the predicate itself: at the family member (eps, alpha) =
  (1, 1) the record's `scalar_healthy` instantiates with A = 20, B = 4, c_s^2 = 1/5, all
  positive. The failure is located exactly at the placed point, not everywhere: the predicate
  is a true statement about family members and a false (totalized) statement at (0, 0).

SCOPE NOTE: a green build machine-checks the mathematics of these statements, never any
physical law. Whether form B's FULL nonlinear theory is healthy at its own constants is a
different question that this predicate cannot answer (named OPEN in REPORT.md, blocked by
the same residual as spine row S12d(a): Mathlib has no Lorentzian curvature calculus of a
general metric; the covariant variation is KM1/PNX1's sympy). The record's own linear-level
evidence at the degenerate corner points the same way: KM1's C2 control reports that at
lambda = 1 (eps = 0) and alpha = 0 the moving phantom has NO solution and does not gravitate
at all (KM1_khronon_carries_phantom.out lines 19-21), and KM1's MUTATE=1 run (eps = 0) makes
C3/C4 fail by design.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
-/

noncomputable section

namespace QW4HC

open DRV1

/-! ## C-A: the instantiated health conclusion is false at the action's constants -/

/-- The conclusion body of `DRV1.scalar_healthy` with eps := 0 and alpha := 0 substituted,
negated. Under Mathlib's total division (x / 0 = 0) the three coefficients totalize to 0, so
each strict conjunct is `0 < 0`. The record's implication stays vacuously true at (0,0)
(its hypotheses fail, C-B); what is FALSE is the instantiated CONCLUSION. -/
theorem not_healthy_at_action_constants :
    ¬ (0 < (8 + 12 * (0:ℝ)) / (0:ℝ) ∧ 0 < 4 * (2 - (0:ℝ)) / (0:ℝ) ∧
       (4 * (2 - (0:ℝ)) / (0:ℝ)) / ((8 + 12 * (0:ℝ)) / (0:ℝ)) =
         (0:ℝ) * (2 - (0:ℝ)) / ((0:ℝ) * (2 + 3 * (0:ℝ))) ∧
       0 < (0:ℝ) * (2 - (0:ℝ)) / ((0:ℝ) * (2 + 3 * (0:ℝ)))) := by
  intro h
  have h1 : (0:ℝ) < 0 := by simpa using h.1
  exact lt_irrefl _ h1

/-! ## C-B, C-C: the placed point is outside every band the record analyzes -/

/-- Neither hypothesis of `scalar_healthy` can hold at (0, 0): the health region
{eps > 0, 0 < alpha < 2} does not contain the action's own constants. -/
theorem healthy_hypotheses_fail_at_action_constants :
    ¬ (0 < (0:ℝ)) ∧ ¬ (0 < (0:ℝ) ∧ (0:ℝ) < 2) := by
  constructor
  · intro h; exact lt_irrefl _ h
  · intro h; exact lt_irrefl _ h.1

/-- The placed point also misses the ghost band `-2/3 < eps < 0` of `ghost_if_eps_neg`:
eps = 0 is neither healthy nor a proved ghost — it is the singular boundary between the two
regimes the record separates. -/
theorem action_not_in_ghost_band : ¬ ((-2/3:ℝ) < (0:ℝ) ∧ (0:ℝ) < (0:ℝ)) := by
  intro h; exact lt_irrefl _ h.2

/-! ## C-D, C-E: structural singularity of the KM1 system at eps = 0 -/

/-- Determinant factorization of KM1's coefficient matrix (entries of `km1M`):
det = -16 eps k^4 (eps k^2 r + 3 eps omega^2 r - 2 k^2 + 2 omega^2 r). The eps prefactor is
the structural vanishing at the action's constants; the second factor is exactly the Delta of
`DRV1.dispersion_is_det`. Verified independently in exact rational/symbolic arithmetic by
qw4hc_paths.py (check K4). -/
theorem det_km1M_factorization (eps k omega r : ℝ) :
    Matrix.det (Matrix.of (fun i j => km1M eps k omega r i j))
      = -16 * eps * k ^ 4 * (eps * k ^ 2 * r + 3 * eps * omega ^ 2 * r - 2 * k ^ 2 + 2 * omega ^ 2 * r) := by
  rw [Matrix.det_fin_three]
  simp [Matrix.of_apply, km1M]
  ring

/-- At the action's constants the coefficient matrix is singular for EVERY (k, omega, r):
there is no mode-selecting dispersion surface to grade health on. -/
theorem det_km1M_vanishes_at_eps_zero (k omega r : ℝ) :
    Matrix.det (Matrix.of (fun i j => km1M (0:ℝ) k omega r i j)) = 0 := by
  rw [det_km1M_factorization]
  ring

/-! ## C-F: explicit zero mode at eps = 0 -/

/-- The zero mode exhibited by the factorization: at eps = 0 the combination
(phi, k*s, psi) = (-omega, k, 0) is annihilated by every equation row of the KM1 system. -/
def kerVec (omega k : ℝ) : Fin 3 → ℝ
  | 0 => -omega
  | 1 => k
  | 2 => 0

/-- All three rows of km1M at eps = 0 annihilate kerVec, for every (k, omega, r). The
constraint elimination underlying A and B has no nondegenerate target at the placed point:
when (omega, k) = (0, 0) the mode is trivially zero, but k = 0 is excluded from the
dispersion setting anyway (`dispersion_is_det`, `reduced_scalar` both assume k ≠ 0). -/
theorem km1M_kernel_at_eps_zero (k omega r : ℝ) :
    (∑ j : Fin 3, km1M (0:ℝ) k omega r 0 j * kerVec omega k j = 0) ∧
    (∑ j : Fin 3, km1M (0:ℝ) k omega r 1 j * kerVec omega k j = 0) ∧
    (∑ j : Fin 3, km1M (0:ℝ) k omega r 2 j * kerVec omega k j = 0) := by
  refine ⟨?_, ?_, ?_⟩ <;> simp [Fin.sum_univ_three, km1M, kerVec] <;> ring

/-! ## C-G: collapse of the elimination identity at the placed point -/

/-- The Schur-complement expression whose elimination produces the health coefficients,
and the A·omega^2 - B·k^2 expression it is supposed to equal (shape of `reduced_scalar`),
evaluated at the witness (eps, k, omega, r) = (0, 1, 0, 1) under total division: 4 versus 0.
`DRV1.reduced_scalar` proves their equality only under k ≠ 0, eps ≠ 0, r ≠ 0; at the
action's constants eps = 0 makes the identity collapse — the exact obstruction: the reduction
divides by the vanishing constants. -/
theorem reduced_scalar_conclusion_false_at_action_constants :
    ¬ (km1M (0:ℝ) (1:ℝ) (0:ℝ) (1:ℝ) 2 2
        - km1M (0:ℝ) (1:ℝ) (0:ℝ) (1:ℝ) 0 2 ^ 2 / km1M (0:ℝ) (1:ℝ) (0:ℝ) (1:ℝ) 0 0
        - km1M (0:ℝ) (1:ℝ) (0:ℝ) (1:ℝ) 1 2 ^ 2 / km1M (0:ℝ) (1:ℝ) (0:ℝ) (1:ℝ) 1 1
      = (8 + 12 * (0:ℝ)) / (0:ℝ) * (0:ℝ) ^ 2
        - 4 * (2 - (1:ℝ) * (0:ℝ)) / ((1:ℝ) * (0:ℝ)) * (1:ℝ) ^ 2) := by
  intro h
  have hL : km1M (0:ℝ) (1:ℝ) (0:ℝ) (1:ℝ) 2 2
        - km1M (0:ℝ) (1:ℝ) (0:ℝ) (1:ℝ) 0 2 ^ 2 / km1M (0:ℝ) (1:ℝ) (0:ℝ) (1:ℝ) 0 0
        - km1M (0:ℝ) (1:ℝ) (0:ℝ) (1:ℝ) 1 2 ^ 2 / km1M (0:ℝ) (1:ℝ) (0:ℝ) (1:ℝ) 1 1 = 4 := by
    simp [km1M]
  have hR : (8 + 12 * (0:ℝ)) / (0:ℝ) * (0:ℝ) ^ 2
        - 4 * (2 - (1:ℝ) * (0:ℝ)) / ((1:ℝ) * (0:ℝ)) * (1:ℝ) ^ 2 = 0 := by
    simp
  rw [hL, hR] at h
  exact (by norm_num : (4:ℝ) ≠ 0) h

/-! ## C-H: path-dependence of c_s^2 approaching the placed point -/

/-- On the diagonal alpha = eps inside the health region (eps > 0):
c_s^2 = eps(2 - eps)/(eps(2 + 3 eps)) = (2 - eps)/(2 + 3 eps), whose value approaches 1 as
eps decreases to 0 (table-read in qw4hc_paths.py). The cancellation is certified here. -/
theorem cs2_diagonal_identity (eps : ℝ) (he : eps ≠ 0) :
    eps * (2 - eps) / (eps * (2 + 3 * eps)) = (2 - eps) / (2 + 3 * eps) :=
  mul_div_mul_left (2 - eps) (2 + 3 * eps) he

/-- Instance at eps = 1/10: the diagonal value is exactly 19/23. -/
theorem cs2_diagonal_at_tenth :
    (1/10:ℝ) * (2 - 1/10) / ((1/10:ℝ) * (2 + 3*(1/10:ℝ))) = 19/23 := by norm_num

/-- Along fixed alpha = 1 (also inside the health region for 0 < eps):
c_s^2 = eps(2 - 1)/(1(2 + 3 eps)) = eps/(2 + 3 eps), whose value approaches 0 as eps
decreases to 0 (table-read in qw4hc_paths.py). Instance at eps = 1/10: exactly 1/23.
Together with the diagonal instance the two approach paths sit 18/23 apart at the SAME
distance from the origin: no limit, hence no continuous extension of health to (0, 0). -/
theorem cs2_fixed_alpha_at_tenth :
    (1/10:ℝ) * (2 - 1) / ((1:ℝ) * (2 + 3*(1/10:ℝ))) = 1/23 := by norm_num

/-! ## C-I: non-vacuity witness — the predicate is true at family members -/

/-- Witness for the hypothesis set of `scalar_healthy`: the family member (eps, alpha) =
(1, 1) satisfies 0 < eps, 0 < alpha < 2, and the three positivity conclusions hold there
with the values 20, 4, 1/5. The failure at (0, 0) is located exactly at the placed point. -/
theorem family_member_witness :
    0 < (8 + 12*(1:ℝ))/(1:ℝ) ∧ 0 < 4*(2-(1:ℝ))/(1:ℝ) ∧
    0 < (1:ℝ)*(2-(1:ℝ))/((1:ℝ)*(2+3*(1:ℝ))) := by
  refine ⟨?_, ?_, ?_⟩ <;> norm_num

/-- The witness values, exactly: A = 20, B = 4, c_s^2 = 1/5 at (1, 1). -/
theorem family_member_values :
    (8 + 12*(1:ℝ))/(1:ℝ) = 20 ∧ 4*(2-(1:ℝ))/(1:ℝ) = 4 ∧
    (1:ℝ)*(2-(1:ℝ))/((1:ℝ)*(2+3*(1:ℝ))) = 1/5 := by
  refine ⟨?_, ?_, ?_⟩ <;> norm_num

/-- The record's theorem itself instantiated at the witness: the full four-conjunct
conclusion of `scalar_healthy` holds at (1, 1). -/
theorem family_member_record_instance :
    0 < (8 + 12*(1:ℝ))/(1:ℝ) ∧ 0 < 4*(2-(1:ℝ))/(1:ℝ) ∧
    (4*(2-(1:ℝ))/(1:ℝ)) / ((8 + 12*(1:ℝ))/(1:ℝ)) =
      (1:ℝ)*(2-(1:ℝ))/((1:ℝ)*(2+3*(1:ℝ))) ∧
    0 < (1:ℝ)*(2-(1:ℝ))/((1:ℝ)*(2+3*(1:ℝ))) :=
  scalar_healthy (1:ℝ) (1:ℝ) (by norm_num) (by norm_num) (by norm_num)

end QW4HC

end

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
-- adopts nothing; changes no gate word.
