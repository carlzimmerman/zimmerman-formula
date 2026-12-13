/-
QW4_S12D_HELD: the covariant S12d calculation beyond the screened flat sector.

Wave qwen_4_push 2026-12-11. Information only: adopts nothing, changes no gate word,
applies no spine patch. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
The lane produces no dimensional numbers; the two footings enter nowhere.

Contents
  T1  the linearized Einstein symbol from the first-order Christoffel symbol for a
      general symmetric perturbation and a general wave covector; the contracted
      Bianchi identity as a polynomial identity; the reaction-divergence theorem
      with the exact forcing; its specialization to SPINE4's plane-wave covector.
  T2  the held system at general polarization: SPINE4's stress-free obstruction is
      confined to the four-amplitude screened sector.  An explicit one-family
      witness solves the held system with ZERO reaction stress for every velocity,
      hence in particular for slow comoving dust.  The sector restriction is shown
      to be load-bearing by the record's own sector arithmetic, reproved here.
  T3  the witness keeps the clock held (Q^2 = 1 at first order), carries no
      reaction stress, is not pure gauge, and is not in the screened sector.

Conventions are exactly the record's (SPINE4 MovingSource.lean): signature
(-,+,+,+); ricci2 is twice the first-order Ricci tensor with the Fourier
substitution d_i d_j -> -p_i p_j; einstein2 = ricci2 - eta * trace/2 = -2 G^(1).
-/
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace QW4S12D

-- Style linters that fire on tactic-script detail (an unused `simp` argument, a
-- `<;>` where `;` would do, a tactic that closes nothing) are switched off: the
-- module is judged by the kernel, and every declaration's axiom set is printed at
-- the end of the file and re-audited by the build script.  Correctness warnings
-- are not suppressed.
set_option linter.unusedSimpArgs false
set_option linter.unnecessarySeqFocus false
set_option linter.unusedTactic false

abbrev Covector := Fin 4 → ℝ
abbrev Tensor := Fin 4 → Fin 4 → ℝ

/-- Component vector with named slots.  Pattern matching on `Fin 4` (not on
`i.val`) so the equation lemmas reduce on numerals under `simp`. -/
def four {α : Type*} (a b c d : α) : Fin 4 → α
  | 0 => a
  | 1 => b
  | 2 => c
  | 3 => d

noncomputable def etaSign : Covector := four (-1) 1 1 1

noncomputable def eta (i j : Fin 4) : ℝ :=
  if i = j then etaSign i else 0

noncomputable def raised (p : Covector) (i : Fin 4) : ℝ :=
  etaSign i * p i

noncomputable def waveCovector (ω k : ℝ) : Covector := four (-ω) 0 0 k

noncomputable def normSq (p : Covector) : ℝ := ∑ i, raised p i * p i

noncomputable def traceEta (h : Tensor) : ℝ := ∑ i, etaSign i * h i i

/-- A general symmetric perturbation, given by its ten independent components
`h00 h01 h02 h03 h11 h12 h13 h22 h23 h33`. -/
noncomputable def genTensor (h00 h01 h02 h03 h11 h12 h13 h22 h23 h33 : ℝ) : Tensor :=
  four (four h00 h01 h02 h03) (four h01 h11 h12 h13)
    (four h02 h12 h22 h23) (four h03 h13 h23 h33)

/-- Twice the first-order Christoffel symbol after extracting the common Fourier
factor `i` from a single derivative (the record's definition). -/
noncomputable def christoffel2 (p : Covector) (h : Tensor) (a i j : Fin 4) : ℝ :=
  etaSign a * (p i * h a j + p j * h a i - p a * h i j)

/-- Twice the Ricci tensor at first order about Minkowski space. -/
noncomputable def ricci2 (p : Covector) (h : Tensor) (i j : Fin 4) : ℝ :=
  normSq p * h i j + p i * p j * traceEta h
    - p i * (∑ a, raised p a * h a j)
    - p j * (∑ a, raised p a * h a i)

noncomputable def scalarCurvature (p : Covector) (h : Tensor) : ℝ :=
  (∑ i, etaSign i * ricci2 p h i i) / 2

noncomputable def einstein2 (p : Covector) (h : Tensor) (i j : Fin 4) : ℝ :=
  ricci2 p h i j - eta i j * scalarCurvature p h

/-- The doubled dust velocity of the frozen model, `u_i = (-1, vx, 0, vz)`. -/
noncomputable def dustVelocity (vx vz : ℝ) : Covector := four (-1) vx 0 vz

/-- SPINE4's clock sector at quadratic order: `2 m (a/2 + u)^2` in its
normalization.  `a` is the lapse perturbation `h 0 0`, `u` the time derivative of
the clock displacement.  On the held configuration `u = 0`. -/
noncomputable def clockDensity (m a u : ℝ) : ℝ := 2 * m * (a / 2 + u) ^ 2

/-- The held system with an arbitrary reaction stress `R` (the general
polarization form of SPINE4's `HeldEquations`).  The clock charge term is
`2 m (h 0 0)` in the 00 slot, as in the record. -/
def HeldWith (k m ρ vx vz : ℝ) (h R : Tensor) : Prop :=
  ∀ i j, einstein2 (waveCovector (k * vz) k) h i j =
    ρ * dustVelocity vx vz i * dustVelocity vx vz j +
      (if i = 0 ∧ j = 0 then 2 * m * h 0 0 else 0) + R i j

/-- The held system with no reaction stress (the frozen stress-free clause). -/
def Held (k m ρ vx vz : ℝ) (h : Tensor) : Prop :=
  HeldWith k m ρ vx vz h (fun _ _ => 0)

/-! ## T1. The covariant linear calculation -/

set_option maxHeartbeats 800000 in
/-- **T1a.** `ricci2` is built from the first-order Christoffel symbol, for a
general symmetric perturbation (ten components) and a general wave covector. -/
theorem ricci_from_christoffel_general (p : Covector) (h00 h01 h02 h03 h11 h12 h13 h22 h23 h33 : ℝ)
    (ii jj : Fin 4) :
    ricci2 p (genTensor h00 h01 h02 h03 h11 h12 h13 h22 h23 h33) ii jj =
      ∑ s, (-p s * christoffel2 p (genTensor h00 h01 h02 h03 h11 h12 h13 h22 h23 h33) s ii jj
        + p jj * christoffel2 p (genTensor h00 h01 h02 h03 h11 h12 h13 h22 h23 h33) s ii s) := by
  fin_cases ii <;> fin_cases jj <;>
    simp [ricci2, christoffel2, normSq, traceEta, raised, etaSign, genTensor, four,
      Fin.sum_univ_succ] <;> ring

set_option maxHeartbeats 2000000 in
/-- **T1b.** The contracted Bianchi identity at linear order: a polynomial
identity in the ten perturbation components and the four covector components, with
no plane-wave direction restriction and no polarization-sector restriction. -/
theorem bianchi_general (p : Covector) (h00 h01 h02 h03 h11 h12 h13 h22 h23 h33 : ℝ)
    (jj : Fin 4) :
    (∑ s, raised p s * einstein2 p (genTensor h00 h01 h02 h03 h11 h12 h13 h22 h23 h33) s jj) = 0 := by
  fin_cases jj <;>
    simp [einstein2, scalarCurvature, ricci2, normSq, traceEta, raised, eta, etaSign,
      genTensor, four, Fin.sum_univ_succ] <;> ring

set_option maxHeartbeats 800000 in
/-- A linearized diffeomorphism `h_ab = p_a xi_b + p_b xi_a` is in the kernel of the
linearized Einstein symbol: `G^(1)` is gauge invariant. -/
theorem gauge_mode_kernel (p : Covector) (ξ : Covector) (jj kk : Fin 4) :
    einstein2 p (fun i j => p i * ξ j + p j * ξ i) jj kk = 0 := by
  fin_cases jj <;> fin_cases kk <;>
    simp [einstein2, scalarCurvature, ricci2, normSq, traceEta, raised, eta, etaSign,
      Fin.sum_univ_succ] <;> ring

/-- The dust part of the divergence: `p^a (rho u_a u_b) = rho (p.u) u_b`. -/
theorem dust_charge_divergence (p u : Covector) (ρ : ℝ) (jj : Fin 4) :
    (∑ s, raised p s * (ρ * u s * u jj)) = ρ * (∑ s, raised p s * u s) * u jj := by
  have hterm : ∀ s, raised p s * (ρ * u s * u jj) = (ρ * u jj) * (raised p s * u s) :=
    fun s => by ring
  simp only [hterm, ← Finset.mul_sum]
  ring

/-- The clock-charge part of the divergence: the 00 charge term contributes
`2 m h00 (raised p)^0` to the time component and nothing to the space components. -/
theorem clock_charge_divergence (p : Covector) (m h00 : ℝ) (jj : Fin 4) :
    (∑ s, raised p s * (if s = 0 ∧ jj = 0 then 2 * m * h00 else 0)) =
      (if jj = 0 then 2 * m * h00 * raised p 0 else 0) := by
  fin_cases jj <;>
    simp [raised, etaSign, four, Fin.sum_univ_succ] <;> ring

/-- **T1c. The reaction-divergence theorem.**  For any held system whose total
stress is the dust stress plus the held-clock charge term plus an extra reaction
stress `R`, the contracted Bianchi identity forces

  `p^a R_ab = -(rho (p.u) u_b + 2 m h00 (raised p)^0 delta_b0)`.

The exact coefficient is `1` on both terms; the clock charge enters only the time
component.  No restriction on `p`, on the polarization, or on the velocity. -/
theorem reaction_divergence_general (p : Covector) (u : Covector) (ρ m h00 : ℝ)
    (h00' h01 h02 h03 h11 h12 h13 h22 h23 h33 : ℝ) (R : Tensor)
    (hheld : ∀ i j, einstein2 p (genTensor h00' h01 h02 h03 h11 h12 h13 h22 h23 h33) i j =
      ρ * u i * u j + (if i = 0 ∧ j = 0 then 2 * m * h00 else 0) + R i j)
    (jj : Fin 4) :
    (∑ s, raised p s * R s jj) =
      -(ρ * (∑ s, raised p s * u s) * u jj
        + (if jj = 0 then 2 * m * h00 * raised p 0 else 0)) := by
  have hb := bianchi_general p h00' h01 h02 h03 h11 h12 h13 h22 h23 h33 jj
  simp_rw [hheld, mul_add] at hb
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib] at hb
  rw [dust_charge_divergence, clock_charge_divergence] at hb
  linarith

/-- **T1d. The specialization to SPINE4's plane-wave covector `(-k v_z, 0, 0, k)`
and its comoving dust `u = (-1, vx, 0, vz)` reproduces the record's
`required_reaction_divergence` right-hand side exactly:
`-(2 m a (k v_z))` in the time equation and zero in the spatial equations. -/
theorem spine4_forcing (k m ρ vx vz h00 : ℝ)
    (h00' h01 h02 h03 h11 h12 h13 h22 h23 h33 : ℝ) (R : Tensor)
    (hheld : ∀ i j,
      einstein2 (waveCovector (k * vz) k) (genTensor h00' h01 h02 h03 h11 h12 h13 h22 h23 h33) i j =
      ρ * dustVelocity vx vz i * dustVelocity vx vz j +
        (if i = 0 ∧ j = 0 then 2 * m * h00 else 0) + R i j)
    (jj : Fin 4) :
    (∑ s, raised (waveCovector (k * vz) k) s * R s jj) =
      (if jj = 0 then -(2 * m * h00 * (k * vz)) else 0) := by
  have hdiv := reaction_divergence_general (p := waveCovector (k * vz) k)
    (u := dustVelocity vx vz) (ρ := ρ) (m := m) (h00 := h00)
    h00' h01 h02 h03 h11 h12 h13 h22 h23 h33 R hheld jj
  have hpu : (∑ s, raised (waveCovector (k * vz) k) s * dustVelocity vx vz s) = 0 := by
    simp [raised, etaSign, waveCovector, dustVelocity, four, Fin.sum_univ_succ]
  have hr0 : raised (waveCovector (k * vz) k) 0 = k * vz := by
    simp [raised, etaSign, waveCovector, four]
  rw [hpu, hr0] at hdiv
  simp only [mul_zero, zero_mul, add_zero, zero_add] at hdiv
  by_cases hj : jj = 0
  · subst hj
    simp at hdiv ⊢
    linarith
  · simp [hj] at hdiv ⊢
    exact hdiv

/-- **T1e. The zero-reaction (class Z) lapse constraint**, at general polarization:
if the clock charge channel is on (`k m v_z != 0`), the held system with no
reaction stress forces the lapse perturbation to vanish.  This is the exact content
of the contracted Bianchi identity in class Z; it carries no polarization
hypothesis. -/
theorem stress_free_lapse_zero (k m ρ vx vz : ℝ)
    (h00 h01 h02 h03 h11 h12 h13 h22 h23 h33 : ℝ)
    (hk : k ≠ 0) (hm : m ≠ 0) (hvz : vz ≠ 0)
    (h : Held k m ρ vx vz (genTensor h00 h01 h02 h03 h11 h12 h13 h22 h23 h33)) :
    h00 = 0 := by
  have hdiv := spine4_forcing k m ρ vx vz h00 h00 h01 h02 h03 h11 h12 h13 h22 h23 h33
    (fun _ _ => 0) (fun i j => h i j) 0
  simp only [Pi.zero_apply, mul_zero, Finset.sum_const_zero, ite_true] at hdiv
  have hzero : 2 * m * h00 * (k * vz) = 0 := by linarith
  have h1 : 2 * m * h00 = 0 := (mul_eq_zero.mp hzero).resolve_right (mul_ne_zero hk hvz)
  exact (mul_eq_zero.mp h1).resolve_left (mul_ne_zero two_ne_zero hm)

/-! ## T2. The sector arithmetic (the record's own restriction) -/

/-- The sector's 00 Einstein component: `k^2 (h11 + h22)` in the screened
four-amplitude ansatz (`gaugeTensor a b c d`). -/
theorem sector_E00 (ω k a b c d : ℝ) :
    einstein2 (waveCovector ω k) (genTensor a b 0 0 c 0 0 d 0 d) 0 0 = k ^ 2 * (c + d) := by
  simp [einstein2, scalarCurvature, ricci2, normSq, traceEta, raised, eta, etaSign,
    waveCovector, genTensor, four, Fin.sum_univ_succ]
  ring

theorem sector_E11 (ω k a b c d : ℝ) :
    einstein2 (waveCovector ω k) (genTensor a b 0 0 c 0 0 d 0 d) 1 1 =
      k ^ 2 * a + (2 * ω ^ 2 - k ^ 2) * d := by
  simp [einstein2, scalarCurvature, ricci2, normSq, traceEta, raised, eta, etaSign,
    waveCovector, genTensor, four, Fin.sum_univ_succ]
  ring

theorem sector_E22 (ω k a b c d : ℝ) :
    einstein2 (waveCovector ω k) (genTensor a b 0 0 c 0 0 d 0 d) 2 2 =
      k ^ 2 * a - (k ^ 2 - ω ^ 2) * c + ω ^ 2 * d := by
  simp [einstein2, scalarCurvature, ricci2, normSq, traceEta, raised, eta, etaSign,
    waveCovector, genTensor, four, Fin.sum_univ_succ]
  ring

/-- **T2a. The record's sector obstruction, reproved in this namespace.**  In the
screened four-amplitude sector (`gaugeTensor a b c d`) with nonzero clock stiffness
and dust amplitude, the held system forces `vx^2 = (2 vz^2 - 1)(1 - vz^2)`.
This is SPINE4's `held_velocity_compatibility`; it is the arithmetic whose scope
this lane fixes. -/
theorem sector_velocity_relation (k m ρ vx vz a b c d : ℝ)
    (hk : k ≠ 0) (hm : m ≠ 0) (hρ : ρ ≠ 0) (hvz : vz ≠ 0)
    (h : Held k m ρ vx vz (genTensor a b 0 0 c 0 0 d 0 d)) :
    vx ^ 2 = (2 * vz ^ 2 - 1) * (1 - vz ^ 2) := by
  have ha := stress_free_lapse_zero k m ρ vx vz a b 0 0 c 0 0 d 0 d hk hm hvz h
  subst ha
  have h00 := h 0 0
  have h11 := h 1 1
  have h22 := h 2 2
  rw [sector_E00 (k * vz) k 0 b c d] at h00
  rw [sector_E11 (k * vz) k 0 b c d] at h11
  rw [sector_E22 (k * vz) k 0 b c d] at h22
  simp [dustVelocity, four, genTensor] at h00 h11 h22
  have hd : k ^ 4 * d = ρ * (k ^ 2 - (k * vz) ^ 2) := by
    linear_combination (k ^ 2 - (k * vz) ^ 2) * h00 + k ^ 2 * h22
  have hprod : (ρ * k ^ 4) * (vx ^ 2 - (2 * vz ^ 2 - 1) * (1 - vz ^ 2)) = 0 := by
    linear_combination (2 * (k * vz) ^ 2 - k ^ 2) * hd - k ^ 4 * h11
  have hzero := (mul_eq_zero.mp hprod).resolve_left (mul_ne_zero hρ (pow_ne_zero _ hk))
  linarith

/-- **T2b. The sector no-go in the slow window.**  For `2 vz^2 < 1` the relation
has no real root, so the sector has no held solution: SPINE4's theorem. -/
theorem no_sector_slow (k m ρ vx vz a b c d : ℝ)
    (hk : k ≠ 0) (hm : m ≠ 0) (hρ : ρ ≠ 0) (hvz : vz ≠ 0) (hslow : 2 * vz ^ 2 < 1) :
    ¬ Held k m ρ vx vz (genTensor a b 0 0 c 0 0 d 0 d) := by
  intro h
  have hc := sector_velocity_relation k m ρ vx vz a b c d hk hm hρ hvz h
  have hneg : (2 * vz ^ 2 - 1) * (1 - vz ^ 2) < 0 :=
    mul_neg_of_neg_of_pos (by linarith) (by linarith)
  nlinarith [sq_nonneg vx]

/-- The sector relation has no real root at all for `vz^2 > 1`: the superluminal
branch is empty, so it cannot be a legitimate held solution. -/
theorem sector_relation_no_root_superluminal (vx vz : ℝ) (hvz : 1 < vz ^ 2) :
    vx ^ 2 ≠ (2 * vz ^ 2 - 1) * (1 - vz ^ 2) := by
  intro h
  have hneg : (2 * vz ^ 2 - 1) * (1 - vz ^ 2) < 0 :=
    mul_neg_of_pos_of_neg (by linarith) (by linarith)
  nlinarith [sq_nonneg vx]

/-! ## T2c. The general-polarization witness -/

/-- The explicit held solution.  Its lapse perturbation `h 0 0` vanishes, so the
clock charge term vanishes identically, for every clock mass `m` and every dust
amplitude `ρ`.  Three components (`h13`, `h23`, `h33`) are set to zero; they are
free parameters of the general solution. -/
noncomputable def heldWitness (k ρ vx vz : ℝ) : Tensor :=
  genTensor 0 (-ρ * vx / k ^ 2) 0 (ρ * (vx ^ 2 - vz ^ 2 + 1) / (4 * k ^ 2 * vz))
    (ρ * (vz ^ 2 - vx ^ 2 - 1) / (2 * k ^ 2 * (vz ^ 2 - 1))) 0 0
    (ρ * (vx ^ 2 + vz ^ 2 - 1) / (2 * k ^ 2 * (vz ^ 2 - 1))) 0 0

set_option maxHeartbeats 2000000 in
/-- **T2d. The witness theorem.**  For every wave number `k != 0`, every velocity
with `vz != 0` and `vz^2 != 1`, every clock mass `m` and every dust amplitude `ρ`,
the explicit tensor `heldWitness k ρ vx vz` solves the held system with ZERO
reaction stress.  The velocity is unconstrained: in particular the slow window
`2 vz^2 < 1`, where the sector has no solution, is covered. -/
theorem held_witness_general (k m ρ vx vz : ℝ) (hk : k ≠ 0) (hvz : vz ≠ 0)
    (hvz1 : vz ^ 2 ≠ 1) : Held k m ρ vx vz (heldWitness k ρ vx vz) := by
  have hvz1' : vz ^ 2 - 1 ≠ 0 := sub_ne_zero.mpr hvz1
  intro i j
  fin_cases i <;> fin_cases j <;>
    simp [Held, HeldWith, heldWitness, einstein2, scalarCurvature, ricci2, normSq,
      traceEta, raised, eta, etaSign, waveCovector, dustVelocity, genTensor, four,
      Fin.sum_univ_succ] <;>
    field_simp [hk, hvz, hvz1'] <;> ring

/-- **T2e. The slow comoving witness, with exact rationals.**  `vx = 1/2`,
`vz = 1/4`: `2 vz^2 = 1/8 < 1` (the frozen slow-source window) and
`vx^2 + vz^2 = 5/16 < 1` (subluminal).  The lapse vanishes and the clock mass is
`m = 1` — the charge channel is on and still the system is solved with `R = 0`. -/
theorem held_witness_slow_frozen :
    Held 1 1 1 (1 / 2) (1 / 4)
      (genTensor 0 (-(1 / 2)) 0 (19 / 16) (19 / 30) 0 0 (11 / 30) 0 0) ∧
    (2 * (1 / 4 : ℝ) ^ 2 < 1) ∧ ((1 / 2 : ℝ) ^ 2 + (1 / 4 : ℝ) ^ 2 < 1) := by
  refine ⟨?_, by norm_num, by norm_num⟩
  intro i j
  fin_cases i <;> fin_cases j <;>
    simp [Held, HeldWith, einstein2, scalarCurvature, ricci2, normSq, traceEta,
      raised, eta, etaSign, waveCovector, dustVelocity, genTensor, four,
      Fin.sum_univ_succ] <;> norm_num

/-- **T2f. The witness is not pure gauge.**  Its 00 Einstein component is `ρ`, so
it cannot be a linearized diffeomorphism (whose Einstein component vanishes).
The momentum flux is carried by a physical metric mode. -/
theorem witness_E00 (k _m ρ vx vz : ℝ) (hk : k ≠ 0) (hvz : vz ≠ 0) (hvz1 : vz ^ 2 ≠ 1) :
    einstein2 (waveCovector (k * vz) k) (heldWitness k ρ vx vz) 0 0 = ρ := by
  have hvz1' : vz ^ 2 - 1 ≠ 0 := sub_ne_zero.mpr hvz1
  simp [heldWitness, einstein2, scalarCurvature, ricci2, normSq, traceEta, raised,
    eta, etaSign, waveCovector, genTensor, four, Fin.sum_univ_succ]
  field_simp [hk, hvz, hvz1']
  ring

theorem witness_not_pure_gauge (k m ρ vx vz : ℝ) (hk : k ≠ 0) (hvz : vz ≠ 0)
    (hvz1 : vz ^ 2 ≠ 1) (hρ : ρ ≠ 0) :
    ¬ ∃ ξ : Covector, heldWitness k ρ vx vz =
      fun i j => waveCovector (k * vz) k i * ξ j + waveCovector (k * vz) k j * ξ i := by
  rintro ⟨ξ, hξ⟩
  have hE := witness_E00 k m ρ vx vz hk hvz hvz1
  have hker := gauge_mode_kernel (waveCovector (k * vz) k) ξ 0 0
  rw [← hξ] at hker
  rw [hE] at hker
  exact hρ hker

/-- **T2g. The witness lies outside the screened sector.**  Its `h03` component is
nonzero, while every `gaugeTensor a b c d` has `h03 = 0`.  Together with T2b this
locates the record's obstruction exactly: it is the four-amplitude restriction. -/
theorem witness_not_sector (k ρ vx vz : ℝ) (hk : k ≠ 0) (hvz : vz ≠ 0)
    (hρ : ρ ≠ 0) (hnum : vx ^ 2 - vz ^ 2 + 1 ≠ 0) :
    ¬ ∃ a b c d : ℝ, heldWitness k ρ vx vz = genTensor a b 0 0 c 0 0 d 0 d := by
  rintro ⟨a, b, c, d, h⟩
  have hden : (4 : ℝ) * k ^ 2 * vz ≠ 0 :=
    mul_ne_zero (mul_ne_zero (by norm_num) (pow_ne_zero 2 hk)) hvz
  have hcomp : heldWitness k ρ vx vz 0 3 = ρ * (vx ^ 2 - vz ^ 2 + 1) / (4 * k ^ 2 * vz) := by
    simp [heldWitness, genTensor, four]
  have h03 : ρ * (vx ^ 2 - vz ^ 2 + 1) / (4 * k ^ 2 * vz) = 0 := by
    rw [← hcomp]
    exact congrFun (congrFun h 0) 3
  exact (div_ne_zero (mul_ne_zero hρ hnum) hden) h03

/-- **T2h. The clock is held.**  With the witness's lapse perturbation zero and the
clock displacement zero, the first-order jet of `Q^2 = -g^{ij} d_i tau d_j tau` is
exactly `1`: the clock's norm is unchanged at first order, for every value of the
perturbation's other components.  (`Q` is gauge invariant at this order, so the
statement is not a gauge artefact.) -/
theorem held_clock_norm (ε : ℝ) (h01 h02 h03 h11 h12 h13 h22 h23 h33 : ℝ) :
    -(∑ i, ∑ j, (eta i j - ε * etaSign i * etaSign j *
        genTensor 0 h01 h02 h03 h11 h12 h13 h22 h23 h33 i j) *
        (four (1 : ℝ) 0 0 0) i * (four (1 : ℝ) 0 0 0) j) = 1 := by
  simp [eta, etaSign, genTensor, four, Fin.sum_univ_succ]

/-- The clock's own equation at the witness: with the lapse perturbation zero and
the displacement held, the linear variation of the clock density vanishes
identically, so the held configuration solves the free clock equation rather than
being held by a force.  `clockDensity m a u = 2 m (a/2 + u)^2`; at `a = u = 0` the
coefficients of `ε` are zero. -/
theorem witness_clock_equation (m da du ε : ℝ) :
    clockDensity m (ε * da) (ε * du) = ε ^ 2 * clockDensity m da du := by
  unfold clockDensity
  ring

/-! ## Non-vacuity witnesses for every hypothesis set -/

/-- The reaction hypothesis of T1c/T1d is inhabited: define `R` as the residual. -/
theorem reaction_hyp_witness (p : Covector) (u : Covector) (ρ m h00 : ℝ)
    (h00' h01 h02 h03 h11 h12 h13 h22 h23 h33 : ℝ) :
    ∃ R : Tensor, ∀ i j,
      einstein2 p (genTensor h00' h01 h02 h03 h11 h12 h13 h22 h23 h33) i j =
      ρ * u i * u j + (if i = 0 ∧ j = 0 then 2 * m * h00 else 0) + R i j :=
  ⟨fun i j => einstein2 p (genTensor h00' h01 h02 h03 h11 h12 h13 h22 h23 h33) i j -
    (ρ * u i * u j + (if i = 0 ∧ j = 0 then 2 * m * h00 else 0)),
   fun i j => by ring⟩

/-- The hypotheses of T2d are inhabited at `k = 1`, `vz = 1/4`. -/
theorem held_witness_hyp_witness : (1 : ℝ) ≠ 0 ∧ (1 / 4 : ℝ) ≠ 0 ∧ (1 / 4 : ℝ) ^ 2 ≠ 1 :=
  ⟨by norm_num, by norm_num, by norm_num⟩

/-- The hypotheses of T2a are inhabited: at `vz^2 = 1/2`, `vx = 0`, the sector has
the boundary held solution `a = 0`, `b = 0`, `c = d = ρ/(2 k^2)` (SPINE4's
`held_boundary_mode`). -/
theorem sector_hyp_witness (k m ρ vz : ℝ) (hk : k ≠ 0) (hd : vz ^ 2 = 1 / 2) :
    Held k m ρ 0 vz
      (genTensor 0 0 0 0 (ρ / (2 * k ^ 2)) 0 0 (ρ / (2 * k ^ 2)) 0 (ρ / (2 * k ^ 2))) := by
  intro i j
  fin_cases i <;> fin_cases j <;>
    simp [Held, HeldWith, einstein2, scalarCurvature, ricci2, normSq, traceEta,
      raised, eta, etaSign, waveCovector, dustVelocity, genTensor, four,
      Fin.sum_univ_succ, hd] <;>
    field_simp [hk] <;> norm_num [hd] <;> ring

/-- The same witness with the square root made explicit: `vz = sqrt(1/2)` is a
nonzero velocity satisfying `vz^2 = 1/2`, so the T2a hypothesis set is inhabited. -/
theorem sector_hyp_witness_explicit :
    ∃ vz : ℝ, vz ≠ 0 ∧ vz ^ 2 = 1 / 2 ∧
      Held 1 1 1 0 vz
        (genTensor 0 0 0 0 (1 / 2) 0 0 (1 / 2) 0 (1 / 2)) := by
  refine ⟨Real.sqrt (1 / 2), ?_, Real.sq_sqrt (by norm_num), ?_⟩
  · intro h
    have h2 : (Real.sqrt (1 / 2)) ^ 2 = 1 / 2 := Real.sq_sqrt (by norm_num)
    rw [h] at h2
    norm_num at h2
  · have h := sector_hyp_witness 1 1 1 (Real.sqrt (1 / 2)) (by norm_num)
      (Real.sq_sqrt (by norm_num))
    have ht : genTensor 0 0 0 0 ((1 : ℝ) / (2 * (1 : ℝ) ^ 2)) 0 0
        ((1 : ℝ) / (2 * (1 : ℝ) ^ 2)) 0 ((1 : ℝ) / (2 * (1 : ℝ) ^ 2)) =
        genTensor 0 0 0 0 (1 / 2) 0 0 (1 / 2) 0 (1 / 2) := by
      norm_num [genTensor, four]
    rw [ht] at h
    exact h

#print axioms ricci_from_christoffel_general
#print axioms bianchi_general
#print axioms gauge_mode_kernel
#print axioms dust_charge_divergence
#print axioms clock_charge_divergence
#print axioms reaction_divergence_general
#print axioms spine4_forcing
#print axioms stress_free_lapse_zero
#print axioms sector_E00
#print axioms sector_E11
#print axioms sector_E22
#print axioms sector_velocity_relation
#print axioms no_sector_slow
#print axioms sector_relation_no_root_superluminal
#print axioms held_witness_general
#print axioms held_witness_slow_frozen
#print axioms witness_E00
#print axioms witness_not_pure_gauge
#print axioms witness_not_sector
#print axioms held_clock_norm
#print axioms witness_clock_equation
#print axioms reaction_hyp_witness
#print axioms held_witness_hyp_witness
#print axioms sector_hyp_witness
#print axioms sector_hyp_witness_explicit

end QW4S12D
