/-
# QW7D_K12_QSLOT — QW7D_QSLOT.lean : what W'(p) is, and the exact balance obstruction (D2)

Lane `qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT`, qwen_4_push wave 2026-12-12.
**Information only: this module adopts nothing and changes no gate word.**
kappa = 1/2, the share 5.41 and L* are FITTED; footings are never pooled.

Frozen criteria: `FROZEN_CRITERIA.md` in this folder (committed ALONE first, 94b4657039).
Numeric companion: `qw7d_qslot.py` / `qw7d_qslot.out` (reproduces S7, re-runs S2/S3a/S7).

What this file is. (D2) of the Cert V2 audit is `MemberBalance` — identity 3 of `StationaryMember`,
which `QW7_CERT_V2_AUDIT/QW7CVA_Content.lean` proved EQUIVALENT (`stationary_pointwise`,
`identity3_implies_balance`). The audit's objection is that the record's member violates it and that
S7 reports the member is not stationary under a variation of Q. This file fixes the algebra exactly:

  * `balance_algebra` / `balance_mul` : `MemberBalance` at `u != 0` forces
    `(1 + C) * (1 - |p|) = u^2 * p * |p|`, `p = B/(u^2+|B|)` — i.e. `1 + C = u^2 p|p|/(1-|p|)`.
    Since `u^2 p|p|/(1-|p|) >= 0`, the balance forces `C >= -1` and, where `|p|` is small,
    `C ~ -1`. The record's member has `C = 0` at both faces: the balance demands a DIFFERENT carrier.
  * `no_member_balance` : with the frozen cap `|p| <= 1/2` and `|C(u1)| < 1/2`, `u1 < 1`, the balance
    is FALSE at `u1` — a contradiction, not a premise.
  * `no_balance_near_origin` : continuity at the origin plus `C(0) = 0` gives a `δ > 0` such that NO
    `MemberBalance` member exists on any slab `[u1, u2]` with `0 < u1 < δ`.
  * `qslot_zero_iff` : the Q-slot residual `W'(p) = p/(1-|p|)` vanishes iff `p = 0` iff the charge
    relaxes onto the carrier (`Q = C`).
  * `qslot_and_balance_force_neg_one` : if the Q slot is enforced (`p = 0`) and the balance holds, then
    `C = -1` identically — i.e. `T = 1 + Q = 0`: THE VOID.
  * `void_stationary` (CONTROL) : `C = -1`, `Q = -1` satisfies all three identities of
    `StationaryMember` exactly, so `MemberBalance` is satisfiable and is not `True`.
  * `zero_carrier_not_balance` : the Q-enforced member of the record's Dirichlet class (`C = 0`,
    because `C_uu - 2C_u/u = 0` with `C(0) = C(U) = 0` forces `C = 0`) FAILS the balance: the
    residual is exactly `-1`, i.e. `1e9 x` the frozen `1e-9` line (numerically in qw7d_qslot.out).

The two definitions `Bsym`, `MemberBalance`, `StationaryMember` are restated VERBATIM from
`QW5_CARRIER_STATIONARY`'s / `QW6_MASTER_CERT/MasterGravityCert.lean`'s text; the build script diffs
them. Nothing here certifies any data, any member of the record, or any gate word.
-/
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Tactic

noncomputable section

set_option linter.unusedVariables false

namespace QW7D

/-! ## The definitions, restated verbatim (the build script diffs the text) -/

/-- The draft's `Bsym`, verbatim: `B(u) = (2 C'(u)/u - C''(u))/eta^2`. -/
def Bsym (Cm : ℝ → ℝ) (eta : ℝ) (u : ℝ) : ℝ :=
  (2 * deriv Cm u / u - deriv (deriv Cm) u) / eta ^ 2

/-- The draft's `MemberBalance`, verbatim: identity 3 of `StationaryMember` (the static force
balance), i.e. `B = 1 + C + u^2 B/(u^2+|B|)`. -/
def MemberBalance (Cm : ℝ → ℝ) (eta u1 u2 : ℝ) : Prop :=
  ∀ u ∈ Set.Icc u1 u2,
    Bsym Cm eta u = 1 + Cm u + u ^ 2 * Bsym Cm eta u / (u ^ 2 + |Bsym Cm eta u|)

/-- `StationaryMember`, restated verbatim from `QW6_MASTER_CERT/MasterGravityCert.lean`
(`TheoryOfGravity.StationaryMember`): the carrier equation, the cap `|(Q-C)/u^2| < 1`, and the static
force balance. Used here only for the CONTROL that the void `C = Q = -1` satisfies all three. -/
def StationaryMember (Qm Cm : ℝ → ℝ) (eta u1 u2 : ℝ) : Prop :=
  (∀ u ∈ Set.Icc u1 u2,
      deriv (deriv Cm) u - 2 * deriv Cm u / u
        = -eta ^ 2 * (Qm u - Cm u) / (1 - |(Qm u - Cm u) / u ^ 2|)) ∧
    (∀ u ∈ Set.Icc u1 u2, |(Qm u - Cm u) / u ^ 2| < 1) ∧
    (∀ u ∈ Set.Icc u1 u2,
      (Qm u - Cm u) / u ^ 2 / (1 - |(Qm u - Cm u) / u ^ 2|) = (1 + Qm u) / u ^ 2)

/-! ## (D2) the balance algebra: `MemberBalance` forces `1 + C = u^2 p|p|/(1-|p|)` -/

/-- **The balance, rearranged.** Multiplying `B = 1 + C + u^2 B/(u^2+|B|)` by `u^2+|B|` gives
`B|B| = (1+C)(u^2+|B|)`, hence `1 + C = B|B|/(u^2+|B|)`. -/
theorem balance_algebra {B C u : ℝ} (hu : u ≠ 0)
    (h : B = 1 + C + u ^ 2 * B / (u ^ 2 + |B|)) :
    1 + C = B * |B| / (u ^ 2 + |B|) := by
  have hu2 : (0 : ℝ) < u ^ 2 := by
    rw [sq]
    exact mul_self_pos.mpr hu
  have hden : (0 : ℝ) < u ^ 2 + |B| := add_pos_of_pos_of_nonneg hu2 (abs_nonneg B)
  have hkey : B - u ^ 2 * B / (u ^ 2 + |B|) = B * |B| / (u ^ 2 + |B|) := by
    field_simp
    ring
  linarith

/-- **The balance, multiplied out** (no division): with `p = B/(u^2+|B|)`,
`(1 + C) * (1 - |p|) = u^2 * p * |p|`. Note `|p| < 1` automatically for `u != 0`, and the right side
has the sign of `p`, so `1 + C` has the sign of `p` and `C >= -1`. -/
theorem balance_mul {B C u : ℝ} (hu : u ≠ 0)
    (h : B = 1 + C + u ^ 2 * B / (u ^ 2 + |B|)) :
    (1 + C) * (1 - |B / (u ^ 2 + |B|)|)
      = u ^ 2 * (B / (u ^ 2 + |B|)) * |B / (u ^ 2 + |B|)| := by
  have hu2 : (0 : ℝ) < u ^ 2 := by
    rw [sq]
    exact mul_self_pos.mpr hu
  have hden : (0 : ℝ) < u ^ 2 + |B| := add_pos_of_pos_of_nonneg hu2 (abs_nonneg B)
  have hden0 : u ^ 2 + |B| ≠ 0 := ne_of_gt hden
  have hB : 1 + C = B * |B| / (u ^ 2 + |B|) := balance_algebra hu h
  have hp : |B / (u ^ 2 + |B|)| = |B| / (u ^ 2 + |B|) := by
    rw [abs_div, abs_of_pos hden]
  have hone : 1 - |B| / (u ^ 2 + |B|) = u ^ 2 / (u ^ 2 + |B|) := by
    have h1 : (1 : ℝ) = (u ^ 2 + |B|) / (u ^ 2 + |B|) := by field_simp
    rw [h1, ← sub_div]
    congr 1
    ring
  rw [hB, hp, hone]
  field_simp

/-- **The bound**: under the frozen cap `|p| <= 1/2`, `|1 + C| <= u^2/2` — the balance forces `C` into
a band of width `u^2` around `-1`. -/
theorem balance_bound {B C u : ℝ} (hu : u ≠ 0)
    (h : B = 1 + C + u ^ 2 * B / (u ^ 2 + |B|))
    (hcap : |B / (u ^ 2 + |B|)| ≤ 1 / 2) :
    |1 + C| ≤ u ^ 2 / 2 := by
  have hu2 : (0 : ℝ) < u ^ 2 := by
    rw [sq]
    exact mul_self_pos.mpr hu
  have hden : (0 : ℝ) < u ^ 2 + |B| := add_pos_of_pos_of_nonneg hu2 (abs_nonneg B)
  have hkey := balance_mul hu h
  have hp1 : |B / (u ^ 2 + |B|)| < 1 := by
    rw [abs_div, abs_of_pos hden]
    rw [div_lt_one hden]
    linarith
  have hone : (0 : ℝ) < 1 - |B / (u ^ 2 + |B|)| := by linarith
  -- take absolute values of the multiplied balance
  have habs : |1 + C| * (1 - |B / (u ^ 2 + |B|)|)
      = u ^ 2 * |B / (u ^ 2 + |B|)| ^ 2 := by
    have h1 : |(1 + C) * (1 - |B / (u ^ 2 + |B|)|)|
        = abs (u ^ 2 * (B / (u ^ 2 + |B|)) * |B / (u ^ 2 + |B|)|) := by rw [hkey]
    rw [abs_mul, abs_of_pos hone] at h1
    have h2 : abs (u ^ 2 * (B / (u ^ 2 + |B|)) * |B / (u ^ 2 + |B|)|)
        = u ^ 2 * |B / (u ^ 2 + |B|)| ^ 2 := by
      rw [abs_mul, abs_mul, abs_of_pos hu2, abs_abs]
      ring
    rw [h1, h2]
  -- |p|^2 <= 1/4 and 1 - |p| >= 1/2
  have hp2 : |B / (u ^ 2 + |B|)| ^ 2 ≤ 1 / 4 := by
    nlinarith [hcap, abs_nonneg (B / (u ^ 2 + |B|))]
  have hhalf : (1 / 2 : ℝ) ≤ 1 - |B / (u ^ 2 + |B|)| := by linarith
  have hstep : |1 + C| * (1 / 2) ≤ u ^ 2 * (1 / 4) := by
    calc |1 + C| * (1 / 2) ≤ |1 + C| * (1 - |B / (u ^ 2 + |B|)|) := by
          have h3 : (0 : ℝ) ≤ |1 + C| := abs_nonneg _
          nlinarith
      _ = u ^ 2 * |B / (u ^ 2 + |B|)| ^ 2 := habs
      _ ≤ u ^ 2 * (1 / 4) := by nlinarith
  nlinarith

/-! ## (D2) the no-go: no balance member in the record's class -/

/-- **The balance is FALSE on the record's class.** If `MemberBalance` holds on a slab `[u1,u2]` with
`0 < u1 < 1`, the frozen cap `|p(u1)| <= 1/2`, and `C` within `1/2` of `0` at `u1` (which is what
`C(0) = 0` plus continuity gives), then `|1 + C(u1)| <= u1^2/2 < 1/2` while `|1 + C(u1)| >= 1/2`:
a contradiction. -/
theorem no_member_balance {Cm : ℝ → ℝ} {eta u1 u2 : ℝ}
    (h12 : u1 ≤ u2) (hu1 : 0 < u1) (hu1lt : u1 < 1) (heta : eta ≠ 0)
    (hbal : MemberBalance Cm eta u1 u2)
    (hsmall : |Cm u1| < 1 / 2)
    (hcap : |Bsym Cm eta u1 / (u1 ^ 2 + |Bsym Cm eta u1|)| ≤ 1 / 2) : False := by
  have hu1ne : u1 ≠ 0 := ne_of_gt hu1
  have hb := hbal u1 (Set.mem_Icc.mpr ⟨le_rfl, h12⟩)
  have hbound : |1 + Cm u1| ≤ u1 ^ 2 / 2 := balance_bound hu1ne hb hcap
  have hu1sq : u1 ^ 2 / 2 < 1 / 2 := by nlinarith
  have hlow : (1 / 2 : ℝ) ≤ 1 - |Cm u1| := by linarith [abs_nonneg (Cm u1)]
  have hupper : |1 + Cm u1| < 1 / 2 := lt_of_le_of_lt hbound hu1sq
  have hC1 := (abs_lt.mp hsmall).1
  have hpos : (1 / 2 : ℝ) < 1 + Cm u1 := by linarith
  have hge : (1 / 2 : ℝ) ≤ |1 + Cm u1| := le_trans (le_of_lt hpos) (le_abs_self _)
  linarith

/-- **No balance member near the origin.** Continuity of `C` at `0` with `C(0) = 0` gives a `δ > 0`
such that on every slab `[u1,u2]` with `0 < u1 < δ` the balance fails (with the frozen cap). This is
the Lean form of "the record's Dirichlet origin `C(0) = 0` is incompatible with `MemberBalance`". -/
theorem no_balance_near_origin {Cm : ℝ → ℝ} {eta : ℝ}
    (hcont : ContinuousAt Cm 0) (h0 : Cm 0 = 0) (heta : eta ≠ 0) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ u1 u2 : ℝ, 0 < u1 → u1 < δ → u1 ≤ u2 →
      MemberBalance Cm eta u1 u2 →
      |Bsym Cm eta u1 / (u1 ^ 2 + |Bsym Cm eta u1|)| ≤ 1 / 2 → False := by
  have hε : (0 : ℝ) < 1 / 2 := by norm_num
  obtain ⟨δ, hδpos, hδ⟩ := Metric.continuousAt_iff.mp hcont (1 / 2) hε
  refine ⟨min δ 1, lt_min hδpos one_pos, ?_⟩
  intro u1 u2 hu1 hu1δ h12 hbal hcap
  have hu1lt : u1 < 1 := lt_of_lt_of_le hu1δ (min_le_right _ _)
  have hu1δ' : u1 < δ := lt_of_lt_of_le hu1δ (min_le_left _ _)
  have hsmall : |Cm u1| < 1 / 2 := by
    have hlt : dist u1 0 < δ := by
      rw [Real.dist_eq, sub_zero, abs_of_pos hu1]
      exact hu1δ'
    have hd := hδ hlt
    rw [h0, Real.dist_eq, sub_zero] at hd
    exact hd
  exact no_member_balance h12 hu1 hu1lt heta hbal hsmall hcap

/-! ## The Q slot: `W'(p) = p/(1-|p|)` -/

/-- `W'(p) = p/(1-|p|)` is the Q-slot residual (slot V3: `dL/dQ = +W'(p)`). -/
def Wp (p : ℝ) : ℝ := p / (1 - |p|)

/-- **The Q slot vanishes iff the charge sits on the carrier**: for `|p| < 1`, `W'(p) = 0 ↔ p = 0`. -/
theorem qslot_zero_iff {p : ℝ} (hp : |p| < 1) : Wp p = 0 ↔ p = 0 := by
  have hone : (0 : ℝ) < 1 - |p| := by linarith
  constructor
  · intro h
    unfold Wp at h
    have := (div_eq_zero_iff.mp h)
    rcases this with h1 | h1
    · exact h1
    · exact absurd h1 (ne_of_gt hone)
  · intro h
    unfold Wp
    rw [h]
    simp

/-- **Q slot + balance force the void.** If the Q slot is enforced on the slab (`p = 0`, i.e. `Q = C`)
and `MemberBalance` holds, then `1 + C = 0`, i.e. `C = -1` and `T = 1 + Q = 0`, identically. -/
theorem qslot_and_balance_force_neg_one {Cm : ℝ → ℝ} {eta u1 u2 : ℝ}
    (hu1 : 0 < u1) (hbal : MemberBalance Cm eta u1 u2)
    (hq : ∀ u ∈ Set.Icc u1 u2, Bsym Cm eta u = 0) :
    ∀ u ∈ Set.Icc u1 u2, Cm u = -1 := by
  intro u hu
  have hune : u ≠ 0 := ne_of_gt (lt_of_lt_of_le hu1 hu.1)
  have hbu := hbal u hu
  rw [hq u hu] at hbu
  have hu2 : (0 : ℝ) < u ^ 2 := by
    rw [sq]
    exact mul_self_pos.mpr hune
  have hden : (0 : ℝ) < u ^ 2 + |(0 : ℝ)| := by simpa using hu2
  have : (1 : ℝ) + Cm u = 0 := by
    have := balance_algebra hune hbu
    simpa using this
  linarith

/-! ## Controls: the balance is satisfiable (the void), and the Q-enforced member fails it -/

/-- **CONTROL: the void satisfies the balance.** `C = -1` makes `Bsym = 0` and the balance reads
`0 = 1 + (-1) + 0`. `MemberBalance` is not `True` and not empty. -/
theorem void_balance (eta u1 u2 : ℝ) : MemberBalance (fun _ : ℝ => -1) eta u1 u2 := by
  intro u hu
  simp [Bsym]

/-- **CONTROL: the void satisfies all three identities of `StationaryMember`** with `Q = -1`
(`T = 1 + Q = 0`). The balance-enforced member EXISTS — as the void, which is not the record's member
whose charge is 35.1053778 at `u_m`. -/
theorem void_stationary (eta u1 u2 : ℝ) :
    StationaryMember (fun _ : ℝ => -1) (fun _ : ℝ => -1) eta u1 u2 := by
  refine ⟨?_, ?_, ?_⟩
  · intro u hu
    simp
  · intro u hu
    simp
  · intro u hu
    simp

/-- **The Q-enforced member of the record's Dirichlet class FAILS the balance**, exactly: with
`C = 0` (the solution of `C_uu - 2C_u/u = 0` under `C(0) = C(U) = 0`, which is what `p = 0` leaves of
the carrier equation) the balance reads `0 = 1`, i.e. residual `-1`, `1e9 x` the frozen `1e-9` line. -/
theorem zero_carrier_not_balance {eta u1 u2 : ℝ} (h12 : u1 ≤ u2) :
    ¬ MemberBalance (fun _ : ℝ => 0) eta u1 u2 := by
  intro h
  have h1 := h u1 (Set.mem_Icc.mpr ⟨le_rfl, h12⟩)
  simp [Bsym] at h1

/-- The same residual, as a formula: for the zero carrier the `MemberBalance` residual is `-1`. -/
theorem zero_carrier_residual (eta u : ℝ) :
    Bsym (fun _ : ℝ => 0) eta u
      - (1 + (0 : ℝ) + u ^ 2 * Bsym (fun _ : ℝ => 0) eta u
          / (u ^ 2 + |Bsym (fun _ : ℝ => 0) eta u|)) = -1 := by
  simp [Bsym]

end QW7D

#print axioms QW7D.balance_algebra
#print axioms QW7D.balance_mul
#print axioms QW7D.balance_bound
#print axioms QW7D.no_member_balance
#print axioms QW7D.no_balance_near_origin
#print axioms QW7D.qslot_zero_iff
#print axioms QW7D.qslot_and_balance_force_neg_one
#print axioms QW7D.void_balance
#print axioms QW7D.void_stationary
#print axioms QW7D.zero_carrier_not_balance
#print axioms QW7D.zero_carrier_residual

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
