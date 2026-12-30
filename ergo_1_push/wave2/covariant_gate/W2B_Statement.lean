import Mathlib
/-! W2-B covariant gate: statements for the recorded HFA1 class.

Nothing is proved here. The targets are the extraordinary-cone identity for a
one-invariant constitutive law, the weak-field consequence of NCC1's `Equal`,
HFA1's `Qlaw` cone value, the energy curvature sign on the law branch (and its
mirror control), and the match obstruction.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L*
FITTED; footings never pooled. -/
open Real Set Filter Topology
open scoped Asymptotics

namespace W2B

/-- NCC1/HFA1 `Equal`: at weak field the push is `s^2/a0` more than the weight,
but for smaller terms. -/
def Equal (Q : ℝ → ℝ) (a0 : ℝ) : Prop :=
  Tendsto (fun s => (s - Q s) / s ^ 2) (𝓝[>] 0) (𝓝 (1 / a0))

/-- HFA1's working weight on the law answer. -/
noncomputable def Qlaw (a0 s : ℝ) : ℝ := a0 * s / (a0 + s)

/-- HFA1's weight on the mirror answer. -/
noncomputable def Qmir (a0 s : ℝ) : ℝ := a0 * s / (a0 - s)

/-- HFA1's helper potential. -/
noncomputable def pot (a0 η : ℝ) : ℝ := a0 ^ 2 * (Real.sinh η - η)

/-- HFA1's field energy at fixed own pull `D`, as a function of the helper. -/
noncomputable def enh (a0 D η : ℝ) : ℝ := Real.exp η * D ^ 2 / 2 - pot a0 η

/-- Its first slope in the helper. -/
noncomputable def eslope (a0 D η : ℝ) : ℝ :=
  Real.exp η * D ^ 2 / 2 - a0 ^ 2 * (Real.cosh η - 1)

/-- Its second slope in the helper (the curvature). -/
noncomputable def d2enh (a0 D η : ℝ) : ℝ :=
  Real.exp η * D ^ 2 / 2 - a0 ^ 2 * Real.sinh η

/-- Vector-sector principal-symbol coefficients for a one-invariant Lagrangian
`L` evaluated at field strength `s > 0`, with `F = -2 s^2`:
`L_F = -Q/(4 s)` and `L_FF = (s Q' - Q)/(16 s^3)`. -/
noncomputable def LF (L : ℝ → ℝ) (s : ℝ) : ℝ := -deriv L s / (4 * s)
noncomputable def LFF (L : ℝ → ℝ) (s : ℝ) : ℝ :=
  (s * deriv (deriv L) s - deriv L s) / (16 * s ^ 3)

/-- Extraordinary cone speed squared from the principal symbol. -/
noncomputable def cextra (L : ℝ → ℝ) (s : ℝ) : ℝ :=
  LF L s / (LF L s - 4 * LFF L s * s ^ 2)

/-- The constitutive form `Q/(s Q')`, with `Q = L_E`. -/
noncomputable def cQ (L : ℝ → ℝ) (s : ℝ) : ℝ :=
  deriv L s / (s * deriv (deriv L) s)

/-- T1: extra­ordinary cone identity for a one-invariant constitutive law. -/
def T1_cone : Prop :=
  ∀ (L : ℝ → ℝ) (s : ℝ), s ≠ 0 → deriv (deriv L) s ≠ 0 →
    cextra L s = cQ L s

/-- T2: `Equal` fixes the first three Taylor coefficients at `0+`. -/
def T2_equal_coeffs : Prop :=
  ∀ (Q : ℝ → ℝ) (a0 : ℝ), 0 < a0 → ContDiff ℝ 3 Q → Equal Q a0 →
    Q 0 = 0 ∧ deriv Q 0 = 1 ∧ deriv (deriv Q) 0 = -2 / a0

/-- T3: weak-field consequence of `Equal`: `c^2 = 1 + s/a0 + O(s^2)`. -/
def T3_weak_expansion : Prop :=
  ∀ (Q : ℝ → ℝ) (a0 : ℝ), 0 < a0 → ContDiff ℝ 3 Q → Equal Q a0 →
    Tendsto (fun s => (Q s / (s * deriv Q s) - (1 + s / a0)) / s ^ 2)
      (𝓝[>] 0) (𝓝 (2 / a0 ^ 2 - (deriv (deriv (deriv Q)) 0) / 3))

/-- T4: hence the extraordinary cone is superluminal at weak field. -/
def T4_superluminal : Prop :=
  ∀ (Q : ℝ → ℝ) (a0 : ℝ), 0 < a0 → ContDiff ℝ 3 Q → Equal Q a0 →
    ∀ᶠ s in 𝓝[>] 0, 1 < Q s / (s * deriv Q s)

/-- T5: HFA1's `Qlaw` gives `c^2 = 1 + s/a0`. -/
def T5_Qlaw_cone : Prop :=
  ∀ (a0 s : ℝ), 0 < a0 → 0 < s →
    Qlaw a0 s / (s * deriv (Qlaw a0) s) = 1 + s / a0

/-- T6: the law branch is stationary with negative energy curvature `-a0 D < 0`. -/
def T6_curvature : Prop :=
  ∀ (a0 D : ℝ), 0 < a0 → 0 < D → D < a0 →
    eslope a0 D (Real.log (a0 / (a0 - D))) = 0 ∧
    d2enh a0 D (Real.log (a0 / (a0 - D))) = -a0 * D ∧
    d2enh a0 D (Real.log (a0 / (a0 - D))) < 0

/-- T7: the mirror branch is stationary with positive curvature `+a0 D > 0`
(the detector has teeth). -/
def T7_mirror_curvature : Prop :=
  ∀ (a0 D : ℝ), 0 < a0 → 0 < D → D < a0 →
    eslope a0 D (Real.log (a0 / (a0 + D))) = 0 ∧
    d2enh a0 D (Real.log (a0 / (a0 + D))) = a0 * D ∧
    0 < d2enh a0 D (Real.log (a0 / (a0 + D)))

/-- T8: within the class, `Equal` forces the charge/mass ratio `k = 1`; no
mechanism in the class forces `Equal`'s coefficient, so the match stays inserted. -/
def T8_match : Prop :=
  ∀ (a0 k : ℝ), 0 < a0 → Equal (fun s => k * Qlaw a0 s) a0 → k = 1

/-- T9: `Qlaw` satisfies `Equal` at its own `a0` (the converse reference point). -/
def T9_Qlaw_equal : Prop :=
  ∀ (a0 : ℝ), 0 < a0 → Equal (Qlaw a0) a0

end W2B
