/- Closed-form tables, emitted by cd_sympy_check.py K8 and PROVED equal to the record objects in
   QW4CD_Geom.lean. Do not edit by hand: rerun the script. -/

/-- the lowered metric of the static field: diag(-N^2, A^2, R^2, R^2 sin^2 theta). -/
def lowcf (n a rr θ : ℝ) : Fin 4 → Fin 4 → ℝ :=
  ![![(-(n ^ 2)), 0, 0, 0], ![0, (a ^ 2), 0, 0], ![0, 0, (rr ^ 2), 0], ![0, 0, 0, ((rr ^ 2) * (Real.sin θ) ^ 2)]]

/-- Christoffel symbols Gam^a_bc of the static field (slots n, n1, a, a1, rr, r1, theta). -/
def Gamcf (n n1 a a1 rr r1 θ : ℝ) : Fin 4 → Fin 4 → Fin 4 → ℝ :=
  ![![![(0 : ℝ), (n1) / (n), (0 : ℝ), (0 : ℝ)], ![(n1) / (n), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)]], ![![((n * n1)) / ((a) ^ 2), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (a1) / (a), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (((-1 : ℝ) * rr * r1)) / ((a) ^ 2), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (((-1 : ℝ) * rr * r1 * (Real.sin (theta)) ^ 2)) / ((a) ^ 2)]], ![![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (r1) / (rr), (0 : ℝ)], ![(0 : ℝ), (r1) / (rr), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (((-1 : ℝ) * Real.sin (((2 : ℝ) * theta)))) / ((2 : ℝ))]], ![![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (r1) / (rr)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), ((1 : ℝ)) / (Real.tan (theta))], ![(0 : ℝ), (r1) / (rr), ((1 : ℝ)) / (Real.tan (theta)), (0 : ℝ)]]]

/-- d Gam^a_bc / dr in slots (second derivatives of N, A, R enter). -/
def dGrcf (n n1 n2 a a1 a2 rr r1 r2 : ℝ) : Fin 4 → Fin 4 → Fin 4 → ℝ :=
  ![![![(0 : ℝ), ((((-1 : ℝ) * (n1) ^ 2) + (n * n2))) / ((n) ^ 2), (0 : ℝ), (0 : ℝ)], ![((((-1 : ℝ) * (n1) ^ 2) + (n * n2))) / ((n) ^ 2), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)]], ![![(((a * (n1) ^ 2) + (a * n * n2) + ((-2 : ℝ) * a1 * n * n1))) / ((a) ^ 3), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), ((((-1 : ℝ) * (a1) ^ 2) + (a * a2))) / ((a) ^ 2), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), ((((-1 : ℝ) * a * (r1) ^ 2) + ((-1 : ℝ) * rr * a * r2) + ((2 : ℝ) * rr * a1 * r1))) / ((a) ^ 3), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), ((((-1 : ℝ) * a * (r1) ^ 2 * (Real.sin (theta)) ^ 2) + ((-1 : ℝ) * rr * a * r2 * (Real.sin (theta)) ^ 2) + ((2 : ℝ) * rr * a1 * r1 * (Real.sin (theta)) ^ 2))) / ((a) ^ 3)]], ![![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), ((((-1 : ℝ) * (r1) ^ 2) + (rr * r2))) / ((rr) ^ 2), (0 : ℝ)], ![(0 : ℝ), ((((-1 : ℝ) * (r1) ^ 2) + (rr * r2))) / ((rr) ^ 2), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)]], ![![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), ((((-1 : ℝ) * (r1) ^ 2) + (rr * r2))) / ((rr) ^ 2)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), ((((-1 : ℝ) * (r1) ^ 2) + (rr * r2))) / ((rr) ^ 2), (0 : ℝ), (0 : ℝ)]]]

/-- d Gam^a_bc / d theta in slots. -/
def dGtcf (n n1 a a1 rr r1 θ : ℝ) : Fin 4 → Fin 4 → Fin 4 → ℝ :=
  ![![![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)]], ![![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (((-1 : ℝ) * rr * r1 * Real.sin (((2 : ℝ) * theta)))) / ((a) ^ 2)]], ![![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), ((-1 : ℝ) * Real.cos (((2 : ℝ) * theta)))]], ![![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), ((-1 : ℝ)) / ((Real.sin (theta)) ^ 2)], ![(0 : ℝ), (0 : ℝ), ((-1 : ℝ)) / ((Real.sin (theta)) ^ 2), (0 : ℝ)]]]

/-- the diagonal Ricci tensor Ric_bb in slots (b = 0,1,2,3; the phi-phi entry carries sin^2 theta). -/
def Riccf (n n1 n2 a a1 a2 rr r1 r2 θ : ℝ) : Fin 4 → ℝ :=
  ![(((rr * a * n * n2) + ((-1 : ℝ) * rr * a1 * n * n1) + ((2 : ℝ) * a * n * n1 * r1))) / ((rr * (a) ^ 3)), (((rr * a1 * n1) + ((-1 : ℝ) * rr * a * n2) + ((-2 : ℝ) * a * n * r2) + ((2 : ℝ) * a1 * n * r1))) / ((rr * a * n)), (((n * (a) ^ 3) + ((-1 : ℝ) * a * n * (r1) ^ 2) + (rr * a1 * n * r1) + ((-1 : ℝ) * rr * a * n * r2) + ((-1 : ℝ) * rr * a * n1 * r1))) / ((n * (a) ^ 3)), (((n * (a) ^ 3 * (Real.sin (theta)) ^ 2) + ((-1 : ℝ) * a * n * (r1) ^ 2 * (Real.sin (theta)) ^ 2) + (rr * a1 * n * r1 * (Real.sin (theta)) ^ 2) + ((-1 : ℝ) * rr * a * n * r2 * (Real.sin (theta)) ^ 2) + ((-1 : ℝ) * rr * a * n1 * r1 * (Real.sin (theta)) ^ 2))) / ((n * (a) ^ 3))]

/-- the Ricci scalar in slots, theta-free. -/
def RsU (n n1 n2 a a1 a2 rr r1 r2 : ℝ) : ℝ :=
  ((((2 : ℝ) * n * (a) ^ 3) + ((-2 : ℝ) * a * n * (r1) ^ 2) + ((-2 : ℝ) * a * n2 * (rr) ^ 2) + ((2 : ℝ) * a1 * n1 * (rr) ^ 2) + ((-4 : ℝ) * rr * a * n * r2) + ((-4 : ℝ) * rr * a * n1 * r1) + ((4 : ℝ) * rr * a1 * n * r1))) / ((n * (rr) ^ 2 * (a) ^ 3))

/-- the gravity part of the chart density: N (A + R'^2/A - Lam A R^2) + 2 N' R R'/A. -/
def gravU (Lam n n1 a r1 rr : ℝ) : ℝ :=
  (((n * (a) ^ 2) + (n * (r1) ^ 2) + ((2 : ℝ) * rr * n1 * r1) + ((-1 : ℝ) * Lam * n * (rr) ^ 2 * (a) ^ 2))) / (a)

/-- the divergence d/dr[(R^2 N' + 2 N R R')/A] in slots. -/
def fluxD (n n1 n2 a a1 rr r1 r2 : ℝ) : ℝ :=
  (((a * n2 * (rr) ^ 2) + ((-1 : ℝ) * a1 * n1 * (rr) ^ 2) + ((2 : ℝ) * a * n * (r1) ^ 2) + ((-2 : ℝ) * rr * a1 * n * r1) + ((2 : ℝ) * rr * a * n * r2) + ((4 : ℝ) * rr * a * n1 * r1))) / ((a) ^ 2)

/-- the A-slot mass of the divergence: d/dr of -(R^2 N' + 2 N R R')/A^2 in slots. -/
def fluxDa (n n1 n2 a a1 rr r1 r2 : ℝ) : ℝ :=
  ((((-1 : ℝ) * a * n2 * (rr) ^ 2) + ((-2 : ℝ) * a * n * (r1) ^ 2) + ((2 : ℝ) * a1 * n1 * (rr) ^ 2) + ((-4 : ℝ) * rr * a * n1 * r1) + ((-2 : ℝ) * rr * a * n * r2) + ((4 : ℝ) * rr * a1 * n * r1))) / ((a) ^ 3)

/-- the dark matter density per sqrt(-g), P eliminated at the Legendre value. -/
def Ldark (a0 mu K n n1 a : ℝ) : ℝ :=
  mu ^ 2 * (1 / n - 1) ^ 2 / (2 * K) + a0 ^ 2 / K * SRA1.legH (|n1| / (a0 * n * a))

/-- the A-slot closed form of Pi at fixed p, p1 (K6), for the gamma term. -/
def Picf (n n1 a a1 p p1 rr r1 : ℝ) : ℝ :=
  (((rr * a * n * p1) + ((-1 : ℝ) * rr * a * n1 * p) + ((-1 : ℝ) * rr * a1 * n * p) + ((2 : ℝ) * a * n * r1 * p))) / ((rr * n * (a) ^ 3))
