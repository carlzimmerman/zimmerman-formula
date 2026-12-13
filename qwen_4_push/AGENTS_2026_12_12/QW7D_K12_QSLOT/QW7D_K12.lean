/-
# QW7D_K12_QSLOT — QW7D_K12.lean : the record member's OWN symmetriser magnitudes, instantiated

Lane `qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT`, qwen_4_push wave 2026-12-12.
**Information only: this module adopts nothing and changes no gate word.**
kappa = 1/2, the share 5.41 and L* are FITTED; footings are never pooled.

Frozen criteria: `FROZEN_CRITERIA.md` in this folder (committed ALONE first, 94b4657039).

What this file is. The Cert V2 audit (`QW7_CERT_V2_AUDIT/REPORT.md` §4) found the (D1) discharge
VACUOUS: `symmetriser_exists_of_pos` was applied at `k1 = k2 = 1`, so the reduced symmetriser was
`H = diag(1,1) = I` and the record's magnitudes `k1 = 2a + e eta^2/(H_l Q0^2)`, `k2 = sigma_E/(8K)`
did not occur in any code. This file fixes exactly that:

  * the record's constants `a, e, eta, H_l, Q0, sigma_E, K` are DEFINED here as rationals, each with
    its source file and line in the docstring (no value is invented; the sources are the record's
    own `QW5_J_FORM/qw5jf_form.py` SSTAR / A4W and `QW5_J_FORM/scripts/QW5_J_Form.lean` kinG);
  * `k1Rec`, `k2Rec` are defined BY THE RECORD'S TWO FORMULAS and their exact values are PROVED
    (`k1Rec = 1`, `k2Rec = 1/8` at the record's S* state; `k1A4 = 4`, `k2Rec = 1/8` at the A4 corner;
    `k1Graded = 133/8` at the graded repair e = 1/5);
  * `SymmetriserExists` — restated VERBATIM from `QW6_MASTER_CERT/MasterGravityCert.lean` (the build
    script diffs the text) — is discharged AT THOSE NUMBERS, so the closed term carries the record's
    `1`, `1/8` and `4`, and `H_red = diag(1, 8) != I` is PROVED, not asserted;
  * `Hred_posDef` and `Hred_mul_Gred` are the record's own `QW5JF.Hred_posDef` /
    `QW5JF.Hred_mul_Gred` at those numbers, so `H_red G_red = -I_2` with H_red positive definite;
  * `k1_class_pos` / `k2_class_pos` prove the positivity for the WHOLE class (a > 0, e >= 0,
    H_l > 0, Q0 != 0, sigma_E > 0, K > 0), not only at the sampled states — the kill condition
    ("if either magnitude <= 0 on the record's member, D1 closes NEGATIVE") is therefore answered
    analytically, not by a scan;
  * `k1_zero_not_posDef` is the kill condition with teeth: at k1 = 0 the reduced symmetriser cannot
    be positive definite, so the instantiation is not available there.

Scope: nothing here says the record's numeric member satisfies `MemberBalance` (it does not; see
QW7D_QSLOT.lean and qw7d_qslot.out). No gate word is touched.
-/
import QW5_J_Form

noncomputable section

open Matrix

set_option linter.unusedVariables false

namespace QW7D

/-! ## The record's constants, defined as rationals with their sources -/

/-- `a` at the record's frozen S\* state. Source: `QW5_J_FORM/qw5jf_form.py` L53
(`SSTAR = dict(a=F(1,2), Hl=F(2), Ht=F(1), gam=F(2), P0=F(7,10), A0=F(0), Q0=F(4,5), theta=1)`). -/
def aRec : ℚ := 1 / 2
/-- `e`, the repair grid parameter. Source: `QW5_J_DERIVE/FROZEN_CRITERIA.md` L171-L173 ("e in
{0, 1.96e-8, 0.05, 0.2}"; e = 0 is the un-repaired action, the record's own printed S3 numbers). -/
def eRec : ℚ := 0
/-- `eta` at the J-form ladder's first rung. Source: `qw5jf_form.py` L63 (`ETAS = (10, 100, 1000, 10000)`). -/
def etaRec : ℚ := 10
/-- `H_l`. Source: `qw5jf_form.py` L53 (`Hl = F(2)`). -/
def HlRec : ℚ := 2
/-- `Q0`. Source: `qw5jf_form.py` L53 (`Q0 = F(4,5)`). -/
def Q0Rec : ℚ := 4 / 5
/-- `sigma_E`. Source: `qw5jf_form.py` L73 (`SYM["sE"]: sp.Integer(1)`). -/
def sERec : ℚ := 1
/-- `K`. Source: `qw5jf_form.py` L73 (`SYM["K"]: sp.Integer(1)`). -/
def KRec : ℚ := 1

/-- **The record's first reduced magnitude, by its own formula** (`QW5_J_FORM/scripts/QW5_J_Form.lean`
`kinG`; docstring L11 and L123): `k1 = 2a + e eta^2/(H_l Q0^2)`. -/
def k1Rec : ℚ := 2 * aRec + eRec * etaRec ^ 2 / (HlRec * Q0Rec ^ 2)

/-- **The record's second reduced magnitude** (`kinG` docstring L11/L123): `k2 = sigma_E/(8K)`. -/
def k2Rec : ℚ := sERec / (8 * KRec)

/-- The record's own printed value at S\*: `QW5_J_FORM/qw5jf_form.json` `S3.numbers["S*"].k1 = "1"`. -/
theorem k1Rec_value : k1Rec = 1 := by
  unfold k1Rec aRec eRec etaRec HlRec Q0Rec
  norm_num

/-- The record's own printed value: `S3.numbers["S*"].k2 = "sigma_E/(8*K)"` at sigma_E = K = 1, i.e. 1/8. -/
theorem k2Rec_value : k2Rec = 1 / 8 := by
  unfold k2Rec sERec KRec
  norm_num

theorem k1Rec_pos : 0 < k1Rec := by rw [k1Rec_value]; norm_num

theorem k2Rec_pos : 0 < k2Rec := by rw [k2Rec_value]; norm_num

/-! ## The record's two named premises, restated verbatim (the build script diffs the text) -/

/-- **Restated verbatim** from `QW6_MASTER_CERT/MasterGravityCert.lean` `TheoryOfGravity.SymmetriserExists`:
two nonzero reduced magnitudes `k1`, `k2` (the `2a + e eta^2/(H_l Q0^2)` and `sigma_E/(8K)` of
QW5_J_FORM L3) and a symmetric 2 x 2 matrix `H` positive on every nonzero reduced state. -/
def SymmetriserExists : Prop :=
  ∃ (k1 k2 : ℚ) (H : Matrix (Fin 2) (Fin 2) ℚ),
    k1 ≠ 0 ∧ k2 ≠ 0 ∧ ∀ x : Fin 2 → ℚ, x ≠ 0 → 0 < ∑ i, x i * (H.mulVec x) i

/-- The draft's `symmetriser_exists_of_pos`, verbatim in statement and proof: the record's own
`QW5JF.Hred_posDef` at any positive magnitude pair. -/
theorem symmetriser_exists_of_pos (k1 k2 : ℚ) (h1 : 0 < k1) (h2 : 0 < k2) :
    SymmetriserExists := by
  refine ⟨k1, k2, Matrix.diagonal ![1 / k1, 1 / k2], ne_of_gt h1, ne_of_gt h2, ?_⟩
  intro x hx
  exact QW5JF.Hred_posDef k1 k2 h1 h2 x hx

/-- **(D1) the discharge at the RECORD's numbers** — not at `1 1`. The witnesses are the record's
`k1 = 1` (S\*, e = 0) and `k2 = 1/8`, so `H_red = diag(1, 8)`. -/
theorem symmetriser_record : SymmetriserExists :=
  symmetriser_exists_of_pos k1Rec k2Rec k1Rec_pos k2Rec_pos

/-! ## The reduced symbol and the symmmetriser at the record's numbers -/

/-- `H_red = diag(1/k1, 1/k2)` at the record's numbers (the record's own `H_red`, QW5_J_FORM S3). -/
def Hrec : Matrix (Fin 2) (Fin 2) ℚ := Matrix.diagonal ![1 / k1Rec, 1 / k2Rec]

/-- `G_red = diag(-k1, -k2)` at the record's numbers. -/
def Grec : Matrix (Fin 2) (Fin 2) ℚ := Matrix.diagonal ![-k1Rec, -k2Rec]

/-- At the record's S\* numbers the symmetriser is `diag(1, 8)`. -/
theorem Hrec_value : Hrec = Matrix.diagonal ![(1 : ℚ), 8] := by
  unfold Hrec
  rw [k1Rec_value, k2Rec_value]
  norm_num

/-- **The audit's finding, answered**: at the record's numbers `H_red != I`. The (D1) discharge is
not the `H = I` dodge. -/
theorem Hrec_ne_one : Hrec ≠ (1 : Matrix (Fin 2) (Fin 2) ℚ) := by
  have h : Hrec 1 1 = (8 : ℚ) := by rw [Hrec_value]; norm_num [Matrix.diagonal]
  intro heq
  have h2 : (1 : Matrix (Fin 2) (Fin 2) ℚ) 1 1 = (8 : ℚ) := by rw [← heq]; exact h
  simp at h2

/-- `H_red * G_red = -I_2` at the record's numbers, from the record's own `QW5JF.Hred_mul_Gred`. -/
theorem Hrec_mul_Grec : Hrec * Grec = -1 := by
  unfold Hrec Grec
  exact QW5JF.Hred_mul_Gred k1Rec k2Rec (ne_of_gt k1Rec_pos) (ne_of_gt k2Rec_pos)

/-- `H_red` is positive definite at the record's numbers, from `QW5JF.Hred_posDef`. -/
theorem Hrec_posDef : ∀ x : Fin 2 → ℚ, x ≠ 0 → 0 < x ⬝ᵥ (Hrec.mulVec x) := by
  intro x hx
  unfold Hrec
  exact QW5JF.Hred_posDef k1Rec k2Rec k1Rec_pos k2Rec_pos x hx

/-! ## The A4 corner and the graded repair state -/

/-- `a` at the record's A4 corner. Source: `qw5jf_form.py` L54
(`A4W = dict(a=F(2), Hl=F(1,2), Ht=F(1), gam=F(1,2), P0=F(7,10), A0=F(3,10), Q0=F(5,4), theta=1)`). -/
def aA4 : ℚ := 2
def HlA4 : ℚ := 1 / 2
def Q0A4 : ℚ := 5 / 4

def k1A4 : ℚ := 2 * aA4 + eRec * etaRec ^ 2 / (HlA4 * Q0A4 ^ 2)

/-- The record's own printed value at the A4 corner: `S3.numbers["A4corner"].k1 = "4"`. -/
theorem k1A4_value : k1A4 = 4 := by
  unfold k1A4 aA4 eRec etaRec HlA4 Q0A4
  norm_num

theorem k1A4_pos : 0 < k1A4 := by rw [k1A4_value]; norm_num

/-- The record's A4-corner discharge, at `k1 = 4`, `k2 = 1/8`. -/
theorem symmetriser_A4 : SymmetriserExists :=
  symmetriser_exists_of_pos k1A4 k2Rec k1A4_pos k2Rec_pos

/-- The graded repair value `e = 1/5` (QW5_J_DERIVE FROZEN_CRITERIA L171-L173: "e in {0, 1.96e-8,
0.05, 0.2}", the last two the graded values). -/
def eGraded : ℚ := 1 / 5

def k1Graded : ℚ := 2 * aRec + eGraded * etaRec ^ 2 / (HlRec * Q0Rec ^ 2)

/-- `k1 = 2a + e eta^2/(H_l Q0^2)` at `e = 1/5`, `eta = 10`, S\*: `1 + (1/5)*100/(2*16/25) = 133/8`. -/
theorem k1Graded_value : k1Graded = 133 / 8 := by
  unfold k1Graded aRec eGraded etaRec HlRec Q0Rec
  norm_num

theorem k1Graded_pos : 0 < k1Graded := by rw [k1Graded_value]; norm_num

theorem symmetriser_record_graded : SymmetriserExists :=
  symmetriser_exists_of_pos k1Graded k2Rec k1Graded_pos k2Rec_pos

/-! ## Positivity on the WHOLE class (the kill condition, answered analytically) -/

/-- **`k1 > 0` for every admissible state**: `a > 0`, `e >= 0`, `H_l > 0`, `Q0 != 0`, any `eta`.
So the frozen kill condition (`k1 <= 0` on the record's member => D1 NEGATIVE) cannot fire. -/
theorem k1_class_pos {a e Hl Q0 eta : ℚ} (ha : 0 < a) (he : 0 ≤ e) (hHl : 0 < Hl)
    (hQ0 : Q0 ≠ 0) : 0 < 2 * a + e * eta ^ 2 / (Hl * Q0 ^ 2) := by
  have hQ2 : (0 : ℚ) < Q0 ^ 2 := by
    rw [sq]
    exact mul_self_pos.mpr hQ0
  have hden : (0 : ℚ) < Hl * Q0 ^ 2 := mul_pos hHl hQ2
  have hnum : (0 : ℚ) ≤ e * eta ^ 2 := mul_nonneg he (sq_nonneg eta)
  have hterm : (0 : ℚ) ≤ e * eta ^ 2 / (Hl * Q0 ^ 2) := div_nonneg hnum (le_of_lt hden)
  linarith

/-- **`k2 > 0` for every admissible state**: `sigma_E > 0`, `K > 0`. -/
theorem k2_class_pos {sE K : ℚ} (hs : 0 < sE) (hK : 0 < K) : 0 < sE / (8 * K) := by
  have : (0 : ℚ) < 8 * K := by linarith
  exact div_pos hs this

/-- The same kill at `k2 = 0`: the second slot vanishes (`1/0 = 0`), so `diag(1/k1, 1/k2)` is not
positive definite. -/
theorem k2_zero_not_posDef :
    ¬ (∀ x : Fin 2 → ℚ, x ≠ 0 →
        0 < x ⬝ᵥ ((Matrix.diagonal ![(1 : ℚ), 1 / 0]).mulVec x)) := by
  intro h
  have h1 := h ![0, 1] (by
    intro hv
    have := congrFun hv 1
    simp at this)
  simp [Matrix.mulVec, dotProduct, Matrix.diagonal, Fin.sum_univ_two] at h1

/-- The kill condition with teeth: at `k1 = 0` the reduced symmetriser `diag(1/k1, 1/k2)` is NOT
positive definite (Lean's `1/0 = 0` makes the first slot vanish), so the construction is unavailable
there. A twin that instantiates at `k1 = 0` must fail. -/
theorem k1_zero_not_posDef :
    ¬ (∀ x : Fin 2 → ℚ, x ≠ 0 →
        0 < x ⬝ᵥ ((Matrix.diagonal ![(0 : ℚ), 1 / 8]).mulVec x)) := by
  intro h
  have h1 := h ![1, 0] (by
    intro hv
    have := congrFun hv 0
    simp at this)
  simp [Matrix.mulVec, dotProduct, Matrix.diagonal, Fin.sum_univ_two] at h1

end QW7D

#print axioms QW7D.k1Rec_value
#print axioms QW7D.k2Rec_value
#print axioms QW7D.k1Rec_pos
#print axioms QW7D.k2Rec_pos
#print axioms QW7D.symmetriser_exists_of_pos
#print axioms QW7D.symmetriser_record
#print axioms QW7D.Hrec_value
#print axioms QW7D.Hrec_ne_one
#print axioms QW7D.Hrec_mul_Grec
#print axioms QW7D.Hrec_posDef
#print axioms QW7D.k1A4_value
#print axioms QW7D.symmetriser_A4
#print axioms QW7D.k1Graded_value
#print axioms QW7D.symmetriser_record_graded
#print axioms QW7D.k1_class_pos
#print axioms QW7D.k2_class_pos
#print axioms QW7D.k1_zero_not_posDef
#print axioms QW7D.k2_zero_not_posDef

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
