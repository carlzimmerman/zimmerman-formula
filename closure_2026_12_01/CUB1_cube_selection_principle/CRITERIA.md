# CUB1 frozen criteria: is there a principle that selects the cube of side l?

Frozen 2026-12-01, committed alone before any script or number of this lane exists. Never edited; any change is a new
dated section in AMENDMENTS.md, marked "before any graded number" or POST HOC. Under
`campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_CAMPAIGN_RULES.md`. kappa = 1/2 and 5.41 FITTED. Cold dark
energy is a gravitating field component, never a particle. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## 0. Why

PEV1 (K854) found that premise A is the cube of side l = c / sqrt(G rho) (mass rho l^3) read as surface gravity
c^2 / (2 l), and that no principle in the record selects it. The owner (2026-12-01): "look for a principle that selects
the cube then".

Record checked first: K058 (cube source, VOID), K382 / K389 (cube and orbifold-8 stories, numerology), K667 (flux
lattice), K735 / K744 (lattices; static lattice is dust), K140 / K183 / K336-K338 (topological routes, none on spatial
topology or tilings), K848-K854. No record row tests space-filling tilings, minimal-area partitions, flat compact
topology or a sup-norm metric. Those are new here.

## 1. Part A: principles that could select a cube

| id | principle | how it would pick a cube |
|---|---|---|
| P1 | dimensional naturalness | M = rho l^3 with coefficient 1 |
| P2 | coordinate cell | the Cartesian cell d^3x of a comoving grid |
| P3 | regular space-filling | the a0 sector partitions space into identical regular cells with no gaps |
| P4 | minimal-area partition | cells of equal volume with the least wall area (Kelvin problem) |
| P5 | flat compact topology | space is a cubic 3-torus with side l (flat, so Omega_k = 0) |
| P6 | sup-norm metric | the sector measures distance by max(|x|, |y|, |z|), whose ball is a cube |
| P7 | binary cube / orbifold 8 | {0, 1}^3 (K389) |

Tests, declared now:
- **S1 uniqueness.** Within its own class the principle must select the cube and nothing else. P3 is checked by
  computation: a regular polyhedron tiles space only if 360 deg / its dihedral angle is an integer, over the five
  Platonic solids. P4 is checked against the known cell areas at unit volume: cube 6, truncated octahedron (Kelvin)
  (6 + 12 sqrt3) / (8 sqrt2)^(2/3) = 5.315, Weaire-Phelan 5.288 (literature value, cited). P5 is checked against the
  classification: there are six compact orientable flat 3-manifolds, and the 3-torus's fundamental domain can be any
  parallelepiped, so the cube is one choice among many. P1 and P2 select no shape (the coefficient and the chart are
  free).
- **S3 compatibility.** The principle must not contradict the record's or the data's isotropy, flatness or topology:
  - a principle that fixes preferred axes (P3, P6) fails, because the a0 sector would then be anisotropic. If the axes
    are declared unobservable bookkeeping, the principle has no physical content and fails S4 instead;
  - P5 is checked against the CMB matched-circles and likelihood bound on the cubic 3-torus: inscribed radius
    R_i > 0.92 chi_rec (Planck 2013 XXVI / 2015 XVIII; web look-up, provisional). Here R_i = l / 2, with l the comoving
    side today and chi_rec computed for Omega_m = 0.315, Omega_r = 9.1e-5, z_rec = 1090;
  - P5 also needs time invariance: a comoving side grows as a(t), and l = c / sqrt(G rho_DE) does not, so they agree
    at most at one epoch. This is reported, not used as the deciding test.
- **S4 independence.** The principle must be motivated independently of kappa = 1/2. It must not be premise A restated,
  numerology (P7, K389), hbar-laden, or carry a free parameter.

Part A word: **CUBE SELECTED** if some principle passes S1, S3 and S4; else **NO PRINCIPLE SELECTS THE CUBE**.

## 2. Part B: given a cube, does 1/2 follow physically?

A cube of side l = c / sqrt(G rho), uniform density rho, kappa = a / (c sqrt(G rho)) = a / (G rho l):
- B1 premise A literally: a = c^2 / (2 l) (KPE1 c7.V2; no horizon at l, SGL1);
- B2 the cube's mass as a point, field at distance l: a = G rho l^3 / l^2;
- B3 the actual Newtonian field of the uniform cube at the centre of a face;
- B4 the same at a corner;
- B5 the same on the face normal, at distance l from the centre;
- B6 a self-consistent Schwarzschild horizon around the cube, cube side = alpha r_s, r_s = 2 G M / c^2,
  a = c^2 / (2 r_s): kappa = sqrt(alpha^3 / 2). alpha = 2 (cube contains the horizon sphere), 2 / sqrt3 (sphere
  contains the cube), 1 (side = r_s).
B3-B5 are computed by numerical integration (relative error < 1e-6).

Part B word: **CUBE GIVES 1/2 PHYSICALLY** if one of B2-B6 equals 1/2 (to 1e-6, with a closed form). Otherwise
**ONLY THE LITERAL FORMULA GIVES 1/2**. Every value is reported with its window status on both footings
(canonical 0.417 +- 0.095, alt 0.345 +- 0.078, CFG493; never pooled).

## 3. Known answers (all must pass, else NOT EVALUABLE)

- KA1 dihedral angles: cube 90 deg, tetrahedron arccos(1/3) = 70.53 deg.
- KA2 unit-volume areas: cube 6, truncated octahedron 5.315, sphere (36 pi)^(1/3) = 4.836.
- KA3 chi_rec between 3.0 and 3.3 c / H0.
- KA4 the cube field at 100 l on the normal equals the point-mass field to 1e-4.
- KA5 B1 = 1/2 (ELM1's c7.V2).

## 4. Twins (MUTATE=1; exit 1 when all bite, chain6 convention)

- TW1 drop the isotropy requirement in S3: P3 passes and the Part A word must change.
- TW2 plant a reading a = c^2 / (2 l) flagged physical among B2-B6: the Part B word must change.
- TW3 change the cube's dihedral angle to 91 deg: the tiling check must then find no regular tiler.

## 5. Lean

CUB1.lean (Mathlib): 360 / 90 = 4 is an integer; the Kelvin cell's area is below the cube's (a numeric inequality);
B6 for alpha = 1 gives kappa^2 = 1/2, not 1/4; and the P5 inequality R_i / chi_rec < 0.92 for the computed numbers.
CUB1_MUTATE.lean flips two of them and must fail.

## 6. Register

Row K855 (family PS), appended in a separate commit after the result.
