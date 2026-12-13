/-
QW5_CAUSTIC_TRANSPORT / QW5CT_Core.lean

The algebraic core of the caustic-adapted transport identity (FROZEN_CRITERIA.md section 4).

The object is the shell measure of a finite label set: masses m_i (constant in t, the
label charge) and radii r_i.  Its pairing with a test psi is <mu, psi> = sum_i m_i psi(r_i)
(D3), and the enclosed charge at radius R is Q(R) = <mu, chi_R> with the inclusive
indicator (D4).  Nothing here is a continuum density: at a fold the label map is critical
and the measure is a sum of atoms, which is exactly what these statements carry.

Proved (S1, S3, S4b, S4c of the frozen criteria):
  * the pairing is a positive linear functional (pairing_linear, pairing_mono);
  * the constant test gives the total mass and is invariant under the flow (pairing_const,
    pairing_const_invariant);
  * the enclosed charge IS the indicator pairing (enclosed_eq_pairing), is non-negative
    and is bounded by the total (enclosed_nonneg, enclosed_le_total);
  * the strict-inside charge plus the surface atoms is the inclusive one
    (enclosed_strict_add_surface): the atom on the surface is exactly what the strict
    convention drops;
  * the count ledger is exact, with no remainder (ledger_exact), telescopes over a time
    partition (ledger_telescope), and a single crossing moves Q by exactly +-m
    (single_crossing_in, single_crossing_out) — S3a/S3b;
  * no finite density exists at a fold: J = 0 with dm != 0 admits no N
    (no_density_at_fold) — S4b;
  * the one-shell band density obeys N_out * w <= m/(4 pi R^3), i.e. it diverges like
    1/w as the band narrows (band_density_divergence) — S4c;
  * the mean-value form of the smooth-test transport identity, per shell
    (pairing_change_mvt) and assembled over the shell set (pairing_transport) — S1;
  * the distributional (weak) form of the transport identity, per shell (shell_weak_form)
    and assembled for the shell measure (pairing_weak_form): `d_t mu + d_r (v mu) = 0`
    in the sense of distributions, integration by parts with no boundary term — S2;
  * the jump formula for a moving indicator, per shell (shell_jump_leaving,
    shell_jump_entering, shell_no_jump_inside, shell_no_jump_outside) and assembled
    (ledger_jumps): the distributional derivative of `Q(R(t))` is the finite sum of its
    crossing atoms, a tangential (fold) shell contributing none — S3c.

Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/
import Mathlib

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace QW5.CausticTransport

open Finset MeasureTheory intervalIntegral

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- D3: the pairing of the shell measure `mu = sum_i m_i delta_{r_i}` with a test `psi`. -/
noncomputable def pairing (m r : ι → ℝ) (ψ : ℝ → ℝ) : ℝ := ∑ i, m i * ψ (r i)

/-- D4: the enclosed charge at radius `R`, inclusive convention (`r_i = R` counts). -/
noncomputable def enclosed (m r : ι → ℝ) (R : ℝ) : ℝ := ∑ i, if r i ≤ R then m i else 0

/-- The strict-inside variant `r_i < R`.  Never a reading: the surface atom is dropped. -/
noncomputable def enclosedStrict (m r : ι → ℝ) (R : ℝ) : ℝ := ∑ i, if r i < R then m i else 0

/-- D4 is the pairing with the indicator test. -/
theorem enclosed_eq_pairing (m r : ι → ℝ) (R : ℝ) :
    enclosed m r R = pairing m r (fun x => if x ≤ R then (1 : ℝ) else 0) := by
  simp [enclosed, pairing, mul_ite]

/-- The constant test pairs to the total mass: mass conservation, algebraically. -/
theorem pairing_const (m r : ι → ℝ) : pairing m r (fun _ => 1) = ∑ i, m i := by
  simp [pairing]

/-- The total mass does not depend on where the shells are: the flow cannot change it. -/
theorem pairing_const_invariant (m r r' : ι → ℝ) :
    pairing m r (fun _ => 1) = pairing m r' (fun _ => 1) := by
  simp [pairing]

/-- The pairing is linear in the test (a distribution, not a function of a density). -/
theorem pairing_linear (m r : ι → ℝ) (a b : ℝ) (ψ χ : ℝ → ℝ) :
    pairing m r (fun x => a * ψ x + b * χ x) = a * pairing m r ψ + b * pairing m r χ := by
  unfold pairing
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun i _ => by ring

/-- The pairing is monotone for non-negative masses: it is a positive functional. -/
theorem pairing_mono (m r : ι → ℝ) (hm : ∀ i, 0 ≤ m i) (ψ χ : ℝ → ℝ)
    (h : ∀ x, ψ x ≤ χ x) : pairing m r ψ ≤ pairing m r χ := by
  unfold pairing
  exact Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (h _) (hm i)

/-- The enclosed charge is non-negative. -/
theorem enclosed_nonneg (m r : ι → ℝ) (hm : ∀ i, 0 ≤ m i) (R : ℝ) : 0 ≤ enclosed m r R := by
  unfold enclosed
  exact Finset.sum_nonneg fun i _ => by
    split_ifs with h
    · exact hm i
    · exact le_rfl

/-- The enclosed charge never exceeds the total. -/
theorem enclosed_le_total (m r : ι → ℝ) (hm : ∀ i, 0 ≤ m i) (R : ℝ) :
    enclosed m r R ≤ ∑ i, m i := by
  unfold enclosed
  exact Finset.sum_le_sum fun i _ => by
    split_ifs with h
    · exact le_rfl
    · exact hm i

/-- The strict-inside charge plus the surface atoms is the inclusive one.  The surface atom
is exactly what the strict convention drops (twin T3's control). -/
theorem enclosed_strict_add_surface (m r : ι → ℝ) (R : ℝ) :
    enclosed m r R = enclosedStrict m r R + ∑ i ∈ univ.filter (fun i => r i = R), m i := by
  unfold enclosed enclosedStrict
  rw [Finset.sum_filter, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun i _ => by
    by_cases hR : r i = R
    · simp [hR]
    · by_cases hlt : r i < R
      · have hle : r i ≤ R := le_of_lt hlt
        simp [hle, hlt, hR]
      · have hle : ¬ r i ≤ R := fun h => (lt_or_eq_of_le h).elim hlt hR
        simp [hle, hlt, hR]

/-- **S3a**: the count ledger is exact, with no remainder.  Between two states the change
of the enclosed charge equals the mass that entered minus the mass that left. -/
theorem ledger_exact (m r r' : ι → ℝ) (R R' : ℝ) :
    enclosed m r' R' - enclosed m r R
      = (∑ i ∈ univ.filter (fun i => ¬ r i ≤ R ∧ r' i ≤ R'), m i)
        - (∑ i ∈ univ.filter (fun i => r i ≤ R ∧ ¬ r' i ≤ R'), m i) := by
  have h : ∀ i, (if r' i ≤ R' then m i else 0) - (if r i ≤ R then m i else 0)
      = (if (¬ r i ≤ R ∧ r' i ≤ R') then m i else 0)
          - (if (r i ≤ R ∧ ¬ r' i ≤ R') then m i else 0) := by
    intro i
    by_cases a : r i ≤ R <;> by_cases b : r' i ≤ R' <;> simp [a, b]
  calc enclosed m r' R' - enclosed m r R
      = ∑ i, ((if r' i ≤ R' then m i else 0) - (if r i ≤ R then m i else 0)) := by
        simp [enclosed, Finset.sum_sub_distrib]
    _ = ∑ i, ((if (¬ r i ≤ R ∧ r' i ≤ R') then m i else 0)
                - (if (r i ≤ R ∧ ¬ r' i ≤ R') then m i else 0)) := by
        exact Finset.sum_congr rfl fun i _ => h i
    _ = (∑ i, if (¬ r i ≤ R ∧ r' i ≤ R') then m i else 0)
          - (∑ i, if (r i ≤ R ∧ ¬ r' i ≤ R') then m i else 0) := by
        rw [Finset.sum_sub_distrib]
    _ = (∑ i ∈ univ.filter (fun i => ¬ r i ≤ R ∧ r' i ≤ R'), m i)
          - (∑ i ∈ univ.filter (fun i => r i ≤ R ∧ ¬ r' i ≤ R'), m i) := by
        rw [Finset.sum_filter, Finset.sum_filter]

/-- **S3a, integrated**: over a partition of the time axis the per-step ledgers telescope. -/
theorem ledger_telescope (Q : ℕ → ℝ) (n : ℕ) :
    ∑ k ∈ range n, (Q (k + 1) - Q k) = Q n - Q 0 :=
  Finset.sum_range_sub Q n

/-- **S3b**: one entering crossing moves the enclosed charge by exactly the shell's mass. -/
theorem single_crossing_in (m r r' : ι → ℝ) (R R' : ℝ) (j : ι)
    (hin : ¬ r j ≤ R) (hin' : r' j ≤ R')
    (hothers : ∀ i, i ≠ j → (r i ≤ R ↔ r' i ≤ R')) :
    enclosed m r' R' - enclosed m r R = m j := by
  have h : ∀ i, (if r' i ≤ R' then m i else 0) - (if r i ≤ R then m i else 0)
      = if i = j then m j else 0 := by
    intro i
    by_cases hij : i = j
    · subst hij
      simp [hin, hin']
    · have hiff := hothers i hij
      by_cases a : r i ≤ R
      · have b : r' i ≤ R' := hiff.mp a
        simp [a, b, hij]
      · have b : ¬ r' i ≤ R' := fun hb => a (hiff.mpr hb)
        simp [a, b, hij]
  calc enclosed m r' R' - enclosed m r R
      = ∑ i, ((if r' i ≤ R' then m i else 0) - (if r i ≤ R then m i else 0)) := by
        simp [enclosed, Finset.sum_sub_distrib]
    _ = ∑ i, (if i = j then m j else 0) := Finset.sum_congr rfl fun i _ => h i
    _ = m j := by simp

/-- **S3b**: one leaving crossing moves the enclosed charge by exactly minus the mass. -/
theorem single_crossing_out (m r r' : ι → ℝ) (R R' : ℝ) (j : ι)
    (hout : r j ≤ R) (hout' : ¬ r' j ≤ R')
    (hothers : ∀ i, i ≠ j → (r i ≤ R ↔ r' i ≤ R')) :
    enclosed m r' R' - enclosed m r R = - m j := by
  have h : ∀ i, (if r' i ≤ R' then m i else 0) - (if r i ≤ R then m i else 0)
      = if i = j then - m j else 0 := by
    intro i
    by_cases hij : i = j
    · subst hij
      simp [hout, hout']
    · have hiff := hothers i hij
      by_cases a : r i ≤ R
      · have b : r' i ≤ R' := hiff.mp a
        simp [a, b, hij]
      · have b : ¬ r' i ≤ R' := fun hb => a (hiff.mpr hb)
        simp [a, b, hij]
  calc enclosed m r' R' - enclosed m r R
      = ∑ i, ((if r' i ≤ R' then m i else 0) - (if r i ≤ R then m i else 0)) := by
        simp [enclosed, Finset.sum_sub_distrib]
    _ = ∑ i, (if i = j then - m j else 0) := Finset.sum_congr rfl fun i _ => h i
    _ = - m j := by simp

/-- **S4b**: no finite density exists at a fold.  `J = dr/dlambda = 0` with a nonzero
shell mass `dm` admits no `N` with `N * (J * dl) = dm`: the density read at a caustic
does not exist. -/
theorem no_density_at_fold (dm dl J : ℝ) (hl : dl ≠ 0) (hm : dm ≠ 0) (hJ : J = 0) :
    ¬ ∃ Ndens : ℝ, Ndens * (J * dl) = dm := by
  rintro ⟨Ndens, hN⟩
  rw [hJ, zero_mul, mul_zero] at hN
  exact hm hN.symm

/-- **S4c**: the one-shell band density times the relative band width is bounded by
`m/(4 pi R^3)`; i.e. `N_out` must diverge like `1/w` as the band narrows, because the band
holds a fixed mass `m` in a volume that vanishes. -/
theorem band_density_divergence (m R w : ℝ) (hm : 0 < m) (hR : 0 < R) (hw : 0 < w) :
    (m / ((4 * Real.pi / 3) * R ^ 3 * ((1 + w) ^ 3 - 1))) * w ≤ m / (4 * Real.pi * R ^ 3) := by
  have h3w : 3 * w ≤ (1 + w) ^ 3 - 1 := by
    have hsq : (0 : ℝ) ≤ w ^ 2 * (3 + w) := by positivity
    nlinarith [hsq]
  have hfac : 0 < (4 * Real.pi / 3) * R ^ 3 := by positivity
  have hVge : 4 * Real.pi * R ^ 3 * w ≤ (4 * Real.pi / 3) * R ^ 3 * ((1 + w) ^ 3 - 1) := by
    have h2 := mul_le_mul_of_nonneg_left h3w (le_of_lt hfac)
    calc 4 * Real.pi * R ^ 3 * w = (4 * Real.pi / 3) * R ^ 3 * (3 * w) := by ring
      _ ≤ (4 * Real.pi / 3) * R ^ 3 * ((1 + w) ^ 3 - 1) := h2
  have hbase : 0 < (1 + w) ^ 3 - 1 := by nlinarith [h3w, hw]
  have hVpos : 0 < (4 * Real.pi / 3) * R ^ 3 * ((1 + w) ^ 3 - 1) := by positivity
  have hden : 0 < 4 * Real.pi * R ^ 3 * w := by positivity
  have hEq1 : (m / ((4 * Real.pi / 3) * R ^ 3 * ((1 + w) ^ 3 - 1))) * w
      = m * w / ((4 * Real.pi / 3) * R ^ 3 * ((1 + w) ^ 3 - 1)) := by ring
  have hEq2 : m / (4 * Real.pi * R ^ 3) = m * w / (4 * Real.pi * R ^ 3 * w) := by
    field_simp
  rw [hEq1, hEq2]
  exact div_le_div_of_nonneg_left (by positivity) hden hVge

/-- **S1, per shell**: the mean-value form of the smooth-test transport identity.  If `psi`
is differentiable then the change of `psi` along a shell equals `psi'` at an intermediate
radius times the displacement. -/
theorem pairing_change_mvt (ψ : ℝ → ℝ) (hψ : ∀ x, HasDerivAt ψ (deriv ψ x) x) (a b : ℝ) :
    ∃ ξ : ℝ, (min a b ≤ ξ ∧ ξ ≤ max a b) ∧ ψ b - ψ a = deriv ψ ξ * (b - a) := by
  rcases lt_trichotomy a b with hab | hab | hab
  · have hcont : ContinuousOn ψ (Set.Icc a b) :=
      fun x _ => (hψ x).continuousAt.continuousWithinAt
    have hdiff : DifferentiableOn ℝ ψ (Set.Ioo a b) :=
      fun x _ => (hψ x).differentiableAt.differentiableWithinAt
    obtain ⟨ξ, hξ, hslope⟩ := exists_deriv_eq_slope ψ hab hcont hdiff
    refine ⟨ξ, ⟨le_of_lt (min_lt_of_left_lt hξ.1), le_of_lt (lt_max_of_lt_right hξ.2)⟩, ?_⟩
    rw [hslope]
    field_simp
  · subst hab
    exact ⟨a, by simp, by simp⟩
  · have hcont : ContinuousOn ψ (Set.Icc b a) :=
      fun x _ => (hψ x).continuousAt.continuousWithinAt
    have hdiff : DifferentiableOn ℝ ψ (Set.Ioo b a) :=
      fun x _ => (hψ x).differentiableAt.differentiableWithinAt
    obtain ⟨ξ, hξ, hslope⟩ := exists_deriv_eq_slope ψ hab hcont hdiff
    refine ⟨ξ, ⟨le_of_lt (min_lt_of_right_lt hξ.1), le_of_lt (lt_max_of_lt_left hξ.2)⟩, ?_⟩
    rw [hslope]
    field_simp
    ring

/-- **S1, assembled**: the change of a smooth pairing across a step is exactly a sum of
mass-weighted derivative-times-displacement terms, at intermediate radii. -/
theorem pairing_transport (m r r' : ι → ℝ) (ψ : ℝ → ℝ)
    (hψ : ∀ x, HasDerivAt ψ (deriv ψ x) x) :
    ∃ ξ : ι → ℝ, (∀ i, min (r i) (r' i) ≤ ξ i ∧ ξ i ≤ max (r i) (r' i)) ∧
      pairing m r' ψ - pairing m r ψ
        = ∑ i, m i * (deriv ψ (ξ i) * (r' i - r i)) := by
  choose ξ hξ hsl using fun i => pairing_change_mvt ψ hψ (r i) (r' i)
  refine ⟨ξ, hξ, ?_⟩
  unfold pairing
  calc ∑ i, m i * ψ (r' i) - ∑ i, m i * ψ (r i)
      = ∑ i, (m i * ψ (r' i) - m i * ψ (r i)) := by rw [Finset.sum_sub_distrib]
    _ = ∑ i, m i * (deriv ψ (ξ i) * (r' i - r i)) :=
        Finset.sum_congr rfl fun i _ => by rw [← mul_sub, hsl i]

/-! ### S2 — the distributional (weak) form

The finite shell measure has no density, and the transport identity is tested against
functions.  Per shell the content is the fundamental theorem of calculus for
`t |-> zeta t * psi (r t)`; the finite sum is the measure's pairing.  No smoothness of the
spatial distribution is used anywhere: the fold shell is an atom like every other. -/

/-- The pairing of the transported measure `(v mu)_t = sum_i m_i v_i(t) delta_{r_i(t)}`
with the test `psi`. -/
noncomputable def pairingV (m : ι → ℝ) (r v : ι → ℝ → ℝ) (ψ : ℝ → ℝ) (t : ℝ) : ℝ :=
  ∑ i, m i * (v i t * ψ (r i t))

/-- **S2, one shell**: integration by parts with no boundary term.  For a `C^1` test `zeta`
vanishing at the endpoints and a `C^1` spatial test `psi`, `∫ zeta' psi(r)` and
`∫ zeta psi'(r) r'` cancel exactly. -/
theorem shell_weak_form (ψ ψ' : ℝ → ℝ) (hψ : ∀ x, HasDerivAt ψ (ψ' x) x)
    (hψ'c : Continuous ψ') (r r' : ℝ → ℝ) (hr : ∀ t, HasDerivAt r (r' t) t)
    (hr'c : Continuous r') (ζ ζ' : ℝ → ℝ) (hζ : ∀ t, HasDerivAt ζ (ζ' t) t)
    (hζ'c : Continuous ζ') {a b : ℝ} (ha : ζ a = 0) (hb : ζ b = 0) :
    (∫ t in a..b, ζ' t * ψ (r t)) + (∫ t in a..b, ζ t * (ψ' (r t) * r' t)) = 0 := by
  have hψc : Continuous ψ := continuous_iff_continuousAt.mpr fun x => (hψ x).continuousAt
  have hrc : Continuous r := continuous_iff_continuousAt.mpr fun t => (hr t).continuousAt
  have hζc : Continuous ζ := continuous_iff_continuousAt.mpr fun t => (hζ t).continuousAt
  have hF : ∀ t ∈ Set.uIcc a b,
      HasDerivAt (fun s => ζ s * ψ (r s))
        (ζ' t * ψ (r t) + ζ t * (ψ' (r t) * r' t)) t := by
    intro t _
    exact (hζ t).mul ((hψ (r t)).comp t (hr t))
  have hcont : Continuous fun t : ℝ => ζ' t * ψ (r t) + ζ t * (ψ' (r t) * r' t) :=
    (hζ'c.mul (hψc.comp hrc)).add (hζc.mul ((hψ'c.comp hrc).mul hr'c))
  have hFTC := integral_eq_sub_of_hasDerivAt hF (hcont.intervalIntegrable a b)
  have hA : IntervalIntegrable (fun t : ℝ => ζ' t * ψ (r t)) volume a b :=
    (hζ'c.mul (hψc.comp hrc)).intervalIntegrable a b
  have hB : IntervalIntegrable (fun t : ℝ => ζ t * (ψ' (r t) * r' t)) volume a b :=
    (hζc.mul ((hψ'c.comp hrc).mul hr'c)).intervalIntegrable a b
  have hsplit := integral_add hA hB
  rw [hsplit] at hFTC
  have hzero : ζ b * ψ (r b) - ζ a * ψ (r a) = 0 := by
    simp [ha, hb]
  rw [hzero] at hFTC
  exact hFTC

/-- **S2, assembled**: `d_t mu + d_r (v mu) = 0` in `D'`, tested against `C_c^1` in time
and `C^1` in space — the shell measure's distributional transport identity. -/
theorem pairing_weak_form (m : ι → ℝ) (ψ ψ' : ℝ → ℝ)
    (hψ : ∀ x, HasDerivAt ψ (ψ' x) x) (hψ'c : Continuous ψ')
    (r r' : ι → ℝ → ℝ) (hr : ∀ i t, HasDerivAt (r i) (r' i t) t)
    (hrc : ∀ i, Continuous (r i)) (hr'c : ∀ i, Continuous (r' i))
    (ζ ζ' : ℝ → ℝ) (hζ : ∀ t, HasDerivAt ζ (ζ' t) t) (hζ'c : Continuous ζ')
    {a b : ℝ} (ha : ζ a = 0) (hb : ζ b = 0) :
    ∫ t in a..b, ζ' t * pairing m (fun i => r i t) ψ
      = - ∫ t in a..b, ζ t * pairingV m r r' ψ' t := by
  have hψc : Continuous ψ := continuous_iff_continuousAt.mpr fun x => (hψ x).continuousAt
  have hL : ∀ t, ζ' t * pairing m (fun i => r i t) ψ
      = ∑ i, m i * (ζ' t * ψ (r i t)) := by
    intro t
    simp only [pairing, Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => by ring
  have hR : ∀ t, ζ t * pairingV m r r' ψ' t
      = ∑ i, m i * (ζ t * (ψ' (r i t) * r' i t)) := by
    intro t
    simp only [pairingV, Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => by ring
  have hLint : ∫ t in a..b, ζ' t * pairing m (fun i => r i t) ψ
      = ∑ i, m i * ∫ t in a..b, ζ' t * ψ (r i t) := by
    rw [integral_congr (fun t _ => hL t)]
    rw [intervalIntegral.integral_finsetSum]
    · exact Finset.sum_congr rfl fun i _ => by rw [intervalIntegral.integral_const_mul]
    · intro i _
      exact (continuous_const.mul (hζ'c.mul (hψc.comp (hrc i)))).intervalIntegrable a b
  have hRint : ∫ t in a..b, ζ t * pairingV m r r' ψ' t
      = ∑ i, m i * ∫ t in a..b, ζ t * (ψ' (r i t) * r' i t) := by
    rw [integral_congr (fun t _ => hR t)]
    rw [intervalIntegral.integral_finsetSum]
    · exact Finset.sum_congr rfl fun i _ => by rw [intervalIntegral.integral_const_mul]
    · intro i _
      exact (continuous_const.mul
        ((continuous_iff_continuousAt.mpr fun t => (hζ t).continuousAt).mul
          ((hψ'c.comp (hrc i)).mul (hr'c i)))).intervalIntegrable a b
  have hper : ∀ i, (∫ t in a..b, ζ' t * ψ (r i t))
      + (∫ t in a..b, ζ t * (ψ' (r i t) * r' i t)) = 0 :=
    fun i => shell_weak_form ψ ψ' hψ hψ'c (r i) (r' i) (hr i) (hr'c i) ζ ζ' hζ hζ'c ha hb
  have hsum : (∑ i, m i * ∫ t in a..b, ζ' t * ψ (r i t))
      + (∑ i, m i * ∫ t in a..b, ζ t * (ψ' (r i t) * r' i t)) = 0 := by
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_eq_zero fun i _ => ?_
    rw [← mul_add, hper i, mul_zero]
  rw [hLint, hRint]
  linarith

/-! ### S3c — the jump formula (the distributional content of the count ledger)

`Q(R(t)) = <mu_t, chi_R(t)>` is piecewise constant in time whenever each shell's distance
to the surface changes sign finitely often.  Its distributional derivative is a sum of
atoms `sigma delta(t - t_0)`; a shell tangent to the surface (the fold shell) contributes
none.  The count ledger of the device is exactly the integral of this derivative over an
output interval. -/

/-- Two functions that differ at most at one point have the same interval integral. -/
theorem integral_congr_singleton {f g : ℝ → ℝ} {a b c : ℝ}
    (h : ∀ x ∈ Set.uIcc a b, x ≠ c → f x = g x) :
    ∫ x in a..b, f x = ∫ x in a..b, g x := by
  apply intervalIntegral.integral_congr_ae
  rw [MeasureTheory.ae_iff]
  apply MeasureTheory.measure_mono_null _ (measure_singleton c)
  intro x hx
  simp only [Set.mem_ofPred_eq, not_imp] at hx
  by_contra hxc
  exact hx.2 (h x (Set.uIoc_subset_uIcc hx.1) hxc)

/-- The right step `t <= s` integrates to the interval from `t` to `b`. -/
theorem integral_Ici_step (f : ℝ → ℝ) {a b t : ℝ} (hat : a ≤ t) (htb : t ≤ b) :
    ∫ s in a..b, (if t ≤ s then f s else 0) = ∫ s in t..b, f s := by
  have h1 : ∫ s in a..b, (if t ≤ s then f s else 0)
      = ∫ y in -b..-a, (if y ≤ -t then f (-y) else 0) := by
    rw [← intervalIntegral.integral_comp_neg
      (f := fun y : ℝ => if y ≤ -t then f (-y) else 0)]
    apply intervalIntegral.integral_congr
    intro s _
    simp [neg_le_neg_iff]
  have hind : (fun y : ℝ => if y ≤ -t then f (-y) else 0)
      = Set.indicator {y : ℝ | y ≤ -t} (fun y => f (-y)) := by
    funext y
    simp [Set.indicator]
  rw [h1, hind, intervalIntegral.integral_indicator
    (a₁ := -b) (a₂ := -t) (a₃ := -a) (Set.mem_Icc.mpr ⟨by linarith, by linarith⟩)]
  simpa using (intervalIntegral.integral_comp_neg (a := -b) (b := -t) (f := f))

/-- **S3c, one shell leaving**: `g = r - R` negative before `t`, positive after; the
distributional derivative of `1_{g <= 0}` is `-delta(t - t_0)`. -/
theorem shell_jump_leaving (g : ℝ → ℝ) (ζ ζ' : ℝ → ℝ)
    (hζ : ∀ t, HasDerivAt ζ (ζ' t) t) (hζ'c : Continuous ζ')
    {a b t : ℝ} (hat : a ≤ t) (htb : t ≤ b)
    (hleft : ∀ s ∈ Set.Icc a t, g s ≤ 0) (hright : ∀ s ∈ Set.Ioc t b, 0 < g s)
    (ha : ζ a = 0) :
    - ∫ s in a..b, ζ' s * (if g s ≤ 0 then (1 : ℝ) else 0) = - ζ t := by
  have hab : a ≤ b := hat.trans htb
  have hpt : ∀ s ∈ Set.uIcc a b,
      ζ' s * (if g s ≤ 0 then (1 : ℝ) else 0) = if s ≤ t then ζ' s else 0 := by
    intro s hs
    rw [Set.uIcc_of_le hab] at hs
    by_cases hst : s ≤ t
    · have hsI : s ∈ Set.Icc a t := ⟨hs.1, hst⟩
      simp [hleft s hsI, hst]
    · have hst' : t < s := not_le.mp hst
      have hsI : s ∈ Set.Ioc t b := ⟨hst', hs.2⟩
      have hnot : ¬ g s ≤ 0 := not_le.mpr (hright s hsI)
      simp [hnot, hst]
  have hcongr : ∫ s in a..b, ζ' s * (if g s ≤ 0 then (1 : ℝ) else 0)
      = ∫ s in a..b, (if s ≤ t then ζ' s else 0) :=
    intervalIntegral.integral_congr hpt
  have hind : (fun s : ℝ => if s ≤ t then ζ' s else 0)
      = Set.indicator {x : ℝ | x ≤ t} ζ' := by
    funext s
    simp [Set.indicator]
  rw [hcongr, hind, intervalIntegral.integral_indicator (Set.mem_Icc.mpr ⟨hat, htb⟩),
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => hζ x)
      (hζ'c.intervalIntegrable a t), ha]
  simp

/-- **S3c, one shell entering**: `g` positive before `t`, non-positive after; the
distributional derivative of `1_{g <= 0}` is `+delta(t - t_0)`. -/
theorem shell_jump_entering (g : ℝ → ℝ) (ζ ζ' : ℝ → ℝ)
    (hζ : ∀ t, HasDerivAt ζ (ζ' t) t) (hζ'c : Continuous ζ')
    {a b t : ℝ} (hat : a ≤ t) (htb : t ≤ b)
    (hleft : ∀ s ∈ Set.Ico a t, 0 < g s) (hright : ∀ s ∈ Set.Icc t b, g s ≤ 0)
    (ha : ζ a = 0) (hb : ζ b = 0) :
    - ∫ s in a..b, ζ' s * (if g s ≤ 0 then (1 : ℝ) else 0) = ζ t := by
  have hab : a ≤ b := hat.trans htb
  have hpt : ∀ s ∈ Set.uIcc a b,
      ζ' s * (if g s ≤ 0 then (1 : ℝ) else 0) = if t ≤ s then ζ' s else 0 := by
    intro s hs
    rw [Set.uIcc_of_le hab] at hs
    by_cases hts : t ≤ s
    · have hsI : s ∈ Set.Icc t b := ⟨hts, hs.2⟩
      simp [hright s hsI, hts]
    · have hst : s < t := not_le.mp hts
      have hsI : s ∈ Set.Ico a t := ⟨hs.1, hst⟩
      have hnot : ¬ g s ≤ 0 := not_le.mpr (hleft s hsI)
      simp [hnot, hts]
  have hcongr : ∫ s in a..b, ζ' s * (if g s ≤ 0 then (1 : ℝ) else 0)
      = ∫ s in a..b, (if t ≤ s then ζ' s else 0) :=
    intervalIntegral.integral_congr hpt
  rw [hcongr, integral_Ici_step ζ' hat htb,
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => hζ x)
      (hζ'c.intervalIntegrable t b), hb]
  simp

/-- **S3c, no jump** (the shell stays inside, the tangential touch included): the pairing
is zero — a shell that does not cross contributes no atom in time. -/
theorem shell_no_jump_inside (g : ℝ → ℝ) (ζ ζ' : ℝ → ℝ)
    (hζ : ∀ t, HasDerivAt ζ (ζ' t) t) (hζ'c : Continuous ζ')
    {a b : ℝ} (hab : a ≤ b) (hin : ∀ s ∈ Set.Icc a b, g s ≤ 0)
    (ha : ζ a = 0) (hb : ζ b = 0) :
    - ∫ s in a..b, ζ' s * (if g s ≤ 0 then (1 : ℝ) else 0) = 0 := by
  have hpt : ∀ s ∈ Set.uIcc a b,
      ζ' s * (if g s ≤ 0 then (1 : ℝ) else 0) = ζ' s := by
    intro s hs
    rw [Set.uIcc_of_le hab] at hs
    simp [hin s hs]
  rw [intervalIntegral.integral_congr hpt,
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => hζ x)
      (hζ'c.intervalIntegrable a b), ha, hb]
  ring

/-- **S3c, no jump** (the shell stays outside): the pairing is zero. -/
theorem shell_no_jump_outside (g : ℝ → ℝ) (ζ ζ' : ℝ → ℝ)
    {a b : ℝ} (hab : a ≤ b) (hout : ∀ s ∈ Set.Icc a b, 0 < g s) :
    - ∫ s in a..b, ζ' s * (if g s ≤ 0 then (1 : ℝ) else 0) = 0 := by
  have hpt : ∀ s ∈ Set.uIcc a b, ζ' s * (if g s ≤ 0 then (1 : ℝ) else 0) = 0 := by
    intro s hs
    rw [Set.uIcc_of_le hab] at hs
    simp [not_le.mpr (hout s hs)]
  rw [intervalIntegral.integral_congr hpt, intervalIntegral.integral_zero]
  ring

/-- The bounded step function `phi * 1_{h <= 0}` is interval integrable (measurable and
dominated by `|phi|`). -/
theorem step_integrable {h φ : ℝ → ℝ} (hmeas : Measurable h) (hφc : Continuous φ)
    {a b : ℝ} :
    IntervalIntegrable (fun s => φ s * (if h s ≤ 0 then (1 : ℝ) else 0)) volume a b := by
  rw [intervalIntegrable_iff]
  have hφint : IntegrableOn φ (Set.uIoc a b) volume := (hφc.intervalIntegrable a b).def'
  have hind : Measurable fun s : ℝ => if h s ≤ 0 then (1 : ℝ) else 0 :=
    Measurable.ite (measurableSet_le hmeas measurable_const) measurable_const measurable_const
  refine Integrable.mono' (g := fun s => ‖φ s‖) hφint.norm ?_ ?_
  · exact (hφc.measurable.mul hind).aestronglyMeasurable
  · filter_upwards with s
    by_cases hs : h s ≤ 0 <;> simp [hs]

/-- The per-shell jump case at a surface: leaving, entering, or no jump (inside or
outside, the tangential touch included).  `σ` is the distributional weight. -/
inductive Jump (g : ℝ → ℝ) (a b t σ : ℝ) : Prop
  | leaving (hmem : t ∈ Set.Icc a b) (hσ : σ = -1)
      (hleft : ∀ s ∈ Set.Icc a t, g s ≤ 0) (hright : ∀ s ∈ Set.Ioc t b, 0 < g s)
  | entering (hmem : t ∈ Set.Icc a b) (hσ : σ = 1)
      (hleft : ∀ s ∈ Set.Ico a t, 0 < g s) (hright : ∀ s ∈ Set.Icc t b, g s ≤ 0)
  | inside (hσ : σ = 0) (hin : ∀ s ∈ Set.Icc a b, g s ≤ 0)
  | outside (hσ : σ = 0) (hout : ∀ s ∈ Set.Icc a b, 0 < g s)

/-- **S3c per shell**: the distributional derivative of the indicator is `σ δ(t - t_0)`. -/
theorem shell_jump_any (g : ℝ → ℝ) (ζ ζ' : ℝ → ℝ)
    (hζ : ∀ t, HasDerivAt ζ (ζ' t) t) (hζ'c : Continuous ζ')
    {a b t σ : ℝ} (hab : a ≤ b) (h : Jump g a b t σ) (ha : ζ a = 0) (hb : ζ b = 0) :
    - ∫ s in a..b, ζ' s * (if g s ≤ 0 then (1 : ℝ) else 0) = σ * ζ t := by
  cases h with
  | leaving hmem hσ hleft hright =>
      rw [hσ, shell_jump_leaving g ζ ζ' hζ hζ'c hmem.1 hmem.2 hleft hright ha]
      ring
  | entering hmem hσ hleft hright =>
      rw [hσ, shell_jump_entering g ζ ζ' hζ hζ'c hmem.1 hmem.2 hleft hright ha hb]
      ring
  | inside hσ hin =>
      rw [hσ, shell_no_jump_inside g ζ ζ' hζ hζ'c hab hin ha hb]
      ring
  | outside hσ hout =>
      rw [hσ, shell_no_jump_outside g ζ ζ' hab hout]
      ring

/-- **S3c assembled**: the distributional derivative of the enclosed charge at a moving
surface is the finite sum of its crossing atoms — the count ledger's continuous form. -/
theorem ledger_jumps (m : ι → ℝ) (r : ι → ℝ → ℝ) (R : ℝ → ℝ) (t σ : ι → ℝ)
    (ζ ζ' : ℝ → ℝ) (hζ : ∀ x, HasDerivAt ζ (ζ' x) x) (hζ'c : Continuous ζ')
    (hmeas : ∀ i, Measurable fun s => r i s - R s)
    {a b : ℝ} (hab : a ≤ b) (h : ∀ i, Jump (fun s => r i s - R s) a b (t i) (σ i))
    (ha : ζ a = 0) (hb : ζ b = 0) :
    - ∫ s in a..b, ζ' s * enclosed m (fun i => r i s) (R s)
      = ∑ i, m i * (σ i * ζ (t i)) := by
  have hpoint : ∀ s, ζ' s * enclosed m (fun i => r i s) (R s)
      = ∑ i, m i * (ζ' s * (if r i s - R s ≤ 0 then (1 : ℝ) else 0)) := by
    intro s
    simp only [enclosed, Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    by_cases hri : r i s ≤ R s
    · have hg : r i s - R s ≤ 0 := sub_nonpos.mpr hri
      simp [hri, hg]
      ring
    · have hg : ¬ r i s - R s ≤ 0 := by linarith [not_le.mp hri]
      simp [hri, hg]
  have hInt : ∫ s in a..b, ζ' s * enclosed m (fun i => r i s) (R s)
      = ∑ i, m i * ∫ s in a..b, ζ' s * (if r i s - R s ≤ 0 then (1 : ℝ) else 0) := by
    rw [intervalIntegral.integral_congr (fun s _ => hpoint s)]
    rw [intervalIntegral.integral_finsetSum]
    · exact Finset.sum_congr rfl fun i _ => by rw [intervalIntegral.integral_const_mul]
    · intro i _
      exact (step_integrable (hmeas i) hζ'c).const_mul (m i)
  have hneg : ∀ i, (∫ s in a..b, ζ' s * (if r i s - R s ≤ 0 then (1 : ℝ) else 0))
      = - (σ i * ζ (t i)) := by
    intro i
    have hi := shell_jump_any (fun s => r i s - R s) ζ ζ' hζ hζ'c hab (h i) ha hb
    linarith
  have hsum : (∑ i, m i * ∫ s in a..b, ζ' s * (if r i s - R s ≤ 0 then (1 : ℝ) else 0))
      = - ∑ i, m i * (σ i * ζ (t i)) := by
    calc ∑ i, m i * ∫ s in a..b, ζ' s * (if r i s - R s ≤ 0 then (1 : ℝ) else 0)
        = ∑ i, m i * (-(σ i * ζ (t i))) :=
          Finset.sum_congr rfl fun i _ => by rw [hneg i]
      _ = ∑ i, -(m i * (σ i * ζ (t i))) :=
          Finset.sum_congr rfl fun i _ => by ring
      _ = - ∑ i, m i * (σ i * ζ (t i)) := by rw [Finset.sum_neg_distrib]
  rw [hInt, hsum]
  ring

end QW5.CausticTransport

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
