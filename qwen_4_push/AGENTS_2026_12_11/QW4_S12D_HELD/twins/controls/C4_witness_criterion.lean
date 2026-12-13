/-
C4 — CONTROL for TW4.  The unmutated witness criterion: the holding mechanism
must have its stress-energy from an action member.  The lane's witness satisfies
the held system with ZERO reaction stress (dust plus the clock sector, both from
the action), keeps the clock held, and is not pure gauge.  Must compile.
-/
import S12dCov

namespace QW4S12D

theorem c4_witness_action_sourced (k m ρ vx vz : ℝ) (hk : k ≠ 0) (hvz : vz ≠ 0)
    (hvz1 : vz ^ 2 ≠ 1) :
    Held k m ρ vx vz (heldWitness k ρ vx vz) :=
  held_witness_general k m ρ vx vz hk hvz hvz1

theorem c4_witness_clock_held (ε : ℝ) (h01 h02 h03 h11 h12 h13 h22 h23 h33 : ℝ) :
    -(∑ i, ∑ j, (eta i j - ε * etaSign i * etaSign j *
        genTensor 0 h01 h02 h03 h11 h12 h13 h22 h23 h33 i j) *
        (four (1 : ℝ) 0 0 0) i * (four (1 : ℝ) 0 0 0) j) = 1 :=
  held_clock_norm ε h01 h02 h03 h11 h12 h13 h22 h23 h33

theorem c4_witness_physical (k m ρ vx vz : ℝ) (hk : k ≠ 0) (hvz : vz ≠ 0)
    (hvz1 : vz ^ 2 ≠ 1) (hρ : ρ ≠ 0) :
    einstein2 (waveCovector (k * vz) k) (heldWitness k ρ vx vz) 0 0 = ρ ∧
      (¬ ∃ ξ : Covector, heldWitness k ρ vx vz =
        fun i j => waveCovector (k * vz) k i * ξ j + waveCovector (k * vz) k j * ξ i) :=
  ⟨witness_E00 k m ρ vx vz hk hvz hvz1,
   witness_not_pure_gauge k m ρ vx vz hk hvz hvz1 hρ⟩

end QW4S12D
