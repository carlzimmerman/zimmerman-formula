# LSR1 frozen criteria: is there a law that counts rho over one local steradian?

Frozen 2026-12-02, committed alone before any script or number of this lane exists. Never edited; any change is a new
dated section in AMENDMENTS.md, marked "before any graded number" or POST HOC. Under
`campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_CAMPAIGN_RULES.md`. kappa = 1/2 and 5.41 FITTED. Cold dark
energy is a gravitating field component, never a particle. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## 0. Why

ANU1 (K858) found that the radian / steradian is privileged by local laws (dA = r^2 dOmega), but every law it listed in
which rho sets a rate sums over all directions (lambda = 4 pi in sr), and lambda = 1 appeared only in Newton's angle-free
force law. The owner (2026-12-02): "look for a law that counts rho over one local steradian then". LSR1 lists laws that
count rho per local (infinitesimal) solid angle and asks whether any of them sets the rate s^2 = lambda G rho with
lambda = 1 while staying isotropic and dimensionally consistent.

Record checked first: ANU1 (K858), STR1 (K857), K810 (per-steradian mass gap: the 4 pi stays on the source), K490 /
K491 (CFG174 vacuum column budget: restatement; CFG181: any kappa 0.35-0.72 passes), K843 (KC2 premise screen).

## 1. Setup

Uniform medium of density rho; L a length; G Newton's constant; solid angle in steradians. Candidate laws (rows), each
giving a rate s^2 = lambda G rho (a quantity / L, or a quantity directly of dimension 1/time^2):
- D1 column pull per steradian: a cone of solid angle dOmega and length L pulls its apex with dg = G rho L dOmega, so
  dg/dOmega = G rho L; s^2 = (dg/dOmega) / L.
- D2 mass per steradian within L: dM/dOmega = rho L^3 / 3; s^2 = G (dM/dOmega) / L^3.
- D3 source per steradian of an isotropic distribution: drho/dOmega = rho / (4 pi); s^2 = G drho/dOmega.
- D4 mean over directions of the column pull per steradian (a "mean intensity"): (1/4 pi) of the sphere integral of
  dg/dOmega = G rho L; s^2 = that / L.
- D5 unsigned total of the column pulls over the sphere: G rho L 4 pi; s^2 = that / L.
- D6 null-beam focusing (Sachs / Raychaudhuri for an infinitesimal bundle of rays, the local-steradian law of GR):
  d^2 sqrt(A) / dlambda^2 = -(1/2) R_ab k^a k^b sqrt(A), R_ab k^a k^b = 8 pi G rho / c^2 per unit c^2 for dust, so the
  focusing rate (k normalised to c) is (1/2) 8 pi G rho.
- D7 per-direction tidal eigenvalue (geodesic deviation along one axis): (4 pi / 3) G rho.
- D8 Newton two-body force along one line: F = G M m / r^2, read as the rate G rho with M = rho L^3 (no 4 pi).
- D9 one-sided pull of a hemisphere of columns (the axial component): pi G rho L; s^2 = that / L.

## 2. Tests (declared now)

- T1 isotropy: the law treats every direction alike; it needs no chosen axis or beam direction to set the rate. D8 and
  D9 need a direction. D6 is a law about a beam, but holds identically for every beam direction in a uniform medium, so
  it passes. D1 / D2 / D3 / D4 are densities, the same in every direction, and pass.
- T2 angle consistency: give angle its own dimension Theta (sr = Theta^2). a0 and the rate carry no angle. A row passes
  only if its rate has Theta exponent 0. Per-steradian densities (D1, D2, D3, D4) carry Theta^-2: they set a rate only
  after a solid angle is multiplied in, and the choice of that solid angle is STR1's question (1 sr = the unit).
- T3 value: lambda = 1.

## 3. Words (frozen)

- **LOCAL STERADIAN LAW FOUND**: a row passes T1 and T2 and has lambda = 1.
- **PER-STERADIAN DENSITY ONLY**: lambda = 1 appears only in rows that fail T2 (densities) or T1.
- **NO LOCAL STERADIAN LAW**: no row has lambda = 1.
Reported: each row's lambda, Theta exponent, T1 / T2 / T3; kappa = f sqrt(lambda) for the rows passing T1 and T2,
f in {1/2, 1, 2 pi, 1 / (2 pi)}, on each footing's 2 sigma window (canonical 0.417 +- 0.095, alt 0.345 +- 0.078,
CFG493; never pooled). Also reported: D1's self-consistent length (G rho L^2 = c^2 when dg/dOmega times 1 sr is set to
c^2 / L) and whether it reproduces premise A. Order: FOUND > PER-STERADIAN DENSITY ONLY > NO LOCAL STERADIAN LAW.

## 4. Known answers (all must pass, else NOT EVALUABLE)

- KA1 D1 by quadrature: the axial pull of a cone of half-angle 0.01 rad, length 1, G = rho = 1, divided by its solid
  angle, is 1 to 1e-4.
- KA2 D3 by quadrature: an isotropic unit density spread over the sphere has 1 / (4 pi) per sr.
- KA3 D6: (1/2) 8 pi = 4 pi.
- KA4 D5 by quadrature: the sphere integral of dOmega is 4 pi.
- KA5 D7: the trace 4 pi G rho shared equally over 3 axes gives 4 pi / 3.

## 5. Twins (MUTATE=1; exit 1 when all bite, chain6 convention)

- TW1 drop T2: D1 passes and the word must become LOCAL STERADIAN LAW FOUND.
- TW2 replace the Einstein coupling 8 pi G by 2 G: D6 gets lambda = 1 and the word must become FOUND.
- TW3 drop T1: D8 passes and the word must become FOUND.

## 6. Lean

LSR1.lean (Mathlib, `lake env lean` in fable_independent_2026/lean_2026): (1/2)(8 pi) = 4 pi; 4 pi / 3 != 1;
1 / (4 pi) != 1; 4 pi != 1. LSR1_MUTATE.lean flips two and must fail.

## 7. Register

Row K859 (family PS), appended in a separate commit after the result; kappa_campaign_lee.py rerun.
