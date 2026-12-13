import TPS1_Equations

/-!
# SLP1 definitions: the static radial (A) equation with N, A, R kept independent until after variation

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Metric ds^2 = -N^2 dt^2 + A^2 dr^2 + R^2 dOmega^2 (N, A, R > 0, functions of r), clock tau = t, off the axis.
Values at one radius: n = N, n1 = N', a = A, r1 = R', rr = R. Baryon radial pressure, any layer stress and the gamma
term are set to 0 (disclosed). The bulk density D is 2K times the reduced density per sin theta, the radial
covector eliminated at its optimum (SRA1's Legendre value `SRA1.legH`). The step from HIL1's chart density to D on
the unfixed chart (the Ricci contraction with independent A and R, and its divergence) is checked in computer algebra
by the source (radial.py), NOT proved here. Lifting a static A variation to a compactly supported one is the NAMED
OPEN STEP; the radial equation below is the A slot of D, not derived from a variation of the action.
-/

noncomputable section
namespace SLP1

/-- the bulk density D(N, A, R) at one radius (2K times the reduced density per sin theta):
N (A + R'^2/A - Lam A R^2) + 2 N' R R'/A + N A R^2 [mu^2 (1/N - 1)^2 + 2 a0^2 h(|N'|/(a0 N A))]. -/
def Dbulk (a0 Lam mu n n1 a r1 rr : ℝ) : ℝ :=
  n * (a + r1 ^ 2 / a - Lam * a * rr ^ 2) + 2 * n1 * rr * r1 / a
    + n * a * rr ^ 2 * (mu ^ 2 * (1 / n - 1) ^ 2 + 2 * a0 ^ 2 * SRA1.legH (|n1| / (a0 * n * a)))

/-- the normalized radial residual E = (dD/dA)/N:
1 - (R'/A)^2 - 2 (N'/N) R R'/A^2 - Lam R^2 + R^2 [mu^2 (1/N - 1)^2 + 2 a0^2 (u/(1+u) - log(1+u))], u = |N'|/(a0 N A). -/
def Erad (a0 Lam mu n n1 a r1 rr : ℝ) : ℝ :=
  1 - (r1 / a) ^ 2 - 2 * (n1 / n) * rr * r1 / a ^ 2 - Lam * rr ^ 2
    + rr ^ 2 * (mu ^ 2 * (1 / n - 1) ^ 2 + 2 * a0 ^ 2 * (|n1| / (a0 * n * a) / (1 + |n1| / (a0 * n * a))
      - Real.log (1 + |n1| / (a0 * n * a))))

/-- the weak-field family at radius r: N = 1 + e Phi, A = 1 - e Psi, R = r (1 - e Psi) (so R' = 1 - e Psi - e r Psi'),
N' = e Phi', Lam -> e Lam; phi, psi, phi1, psi1 are the values Phi(r), Psi(r), Phi'(r), Psi'(r). -/
def weak (a0 Lam mu r φ ψ φ1 ψ1 ε : ℝ) : ℝ :=
  Erad a0 (ε * Lam) mu (1 + ε * φ) (ε * φ1) (1 - ε * ψ) (1 - ε * ψ - ε * r * ψ1) (r * (1 - ε * ψ))

/-- the first-order radial residual E1 = 2 r (Psi' - Phi') - Lam r^2. -/
def E1 (Lam r φ1 ψ1 : ℝ) : ℝ := 2 * r * (ψ1 - φ1) - Lam * r ^ 2

/-- witness potentials with c = 0 at Lam = 1: Phi = -r^2/6 (Phi' = -Lam r/3), Psi = r^2/12 (Psi' = Lam r/6). -/
def PhiS (r : ℝ) : ℝ := -(r ^ 2 / 6)

/-- see `PhiS`. -/
def PsiS (r : ℝ) : ℝ := r ^ 2 / 12

end SLP1
end
