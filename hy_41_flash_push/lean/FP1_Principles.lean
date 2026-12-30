-- FP1_Principles.lean : named first principles for a certified conditional theory.
-- Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED.
-- Every principle below is a NEW named law (not a theorem of GR/QFT). No target
-- constant (the galaxy law, kappa = 1/2, or a0) is inserted into the principles.
-- What is certified is the LOGICAL CHAIN from these principles; their physical
-- truth remains open and each carries a falsifier (see FIRST_PRINCIPLES.md).

import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic

namespace FirstPrinciples

/-- P1: the local free energy of the calm charge, as a function of its own pull
    `x = g_c` at fixed ordinary-matter pull `g_N`. One scale `a0 > 0` appears as
    the coefficient of the cubic self-interaction; the galaxy law does NOT appear. -/
noncomputable def cubicFreeEnergy (a0 gN x : ℝ) : ℝ :=
  x ^ 3 / 3 + gN * x ^ 2 / 2 - a0 * gN * x

/-- P1 (stationarity): the calm charge's own pull `g_c` is a nonnegative stationary
    point of `cubicFreeEnergy`. FP2 proves this is the UNIQUE global minimizer on
    the physical half-line and derives the exact galaxy law from it. -/
def CalmStationarity (a0 gN gc : ℝ) : Prop :=
  0 ≤ gN ∧ 0 ≤ gc ∧ gc ^ 2 + gN * gc = a0 * gN

/-- P2 (threshold / free boundary): the push acts exactly where the calm charge's
    own pull divided by a0 reaches `D0`, with `0 < D0 < 1`. Outside, `g_c = 0`. -/
def ThresholdActive (a0 D0 gc : ℝ) : Prop :=
  gc / a0 ≥ D0

/-- P3 (horizon-length principle, fixes a LENGTH, not a shape): the characteristic
    acceleration scale `a0` is the surface gravity of a Schwarzschild horizon whose
    Gauss curvature equals the vacuum energy density `rhoLambda` (in units with c).
    Contains no target constant `kappa`. FP5 proves `kappa = 1/2` from it AND proves
    that no Schwarzschild-de Sitter horizon of nonnegative mass can sit at that radius. -/
def HorizonLengthPrinciple (c G rhoLambda r_s a0 : ℝ) : Prop :=
  0 < c ∧ 0 < G ∧ 0 < rhoLambda ∧ 0 < r_s ∧
  a0 = c ^ 2 / (2 * r_s) ∧ 1 / r_s ^ 2 = G * rhoLambda / c ^ 2

/-- The acceleration scale as a fraction of `c sqrt(G rhoLambda)`. -/
noncomputable def kappaOf (c G rhoLambda a0 : ℝ) : ℝ :=
  a0 / (c * Real.sqrt (G * rhoLambda))

/-- P4 (spherical edge bookkeeping): at the outer free boundary `r_e` of a
    spherically symmetric calm halo, the ordinary mass inside `r_e` and the mass
    of the surface shell released by the threshold are given by Newton's law from
    the ordinary and calm pulls respectively. -/
def SphericalEdgeBookkeeping (G r_e M_b M_shell gN gc : ℝ) : Prop :=
  0 < G ∧ 0 < r_e ∧ 0 ≤ M_b ∧ 0 ≤ M_shell ∧
  M_b = r_e ^ 2 * gN / G ∧ M_shell = r_e ^ 2 * gc / G

end FirstPrinciples
