# CUB1 RESULT: is there a principle that selects the cube of side l?

**Part A word: NO PRINCIPLE SELECTS THE CUBE.** Seven candidate principles were graded. Three select the cube uniquely:
regular space-filling (the cube is the only Platonic solid that tiles space), a sup-norm metric, and the binary cube.
The first two fix preferred axes, which makes the a0 sector anisotropic. The third is numerology already in the record
(K389). The other four do not select the cube at all. Minimal-area partition picks Weaire-Phelan (5.288) or Kelvin
(5.315) over the cube (6). A cubic flat 3-torus of side l is one choice among many, and the CMB excludes it:
R_i / chi_rec = 0.56 against a bound of 0.92.

**Part B word: ONLY THE LITERAL FORMULA GIVES 1/2.** Take the cube as given. No physical reading of a uniform cube of
side l gives 1/2. Its actual Newtonian field is 2.60 (face centre), 1.68 (corner) and 0.94 (at distance l), in units of
G rho l. A self-consistent horizon around it gives 2, 0.877 or 0.707, depending on how the cube and the horizon nest.
1/2 comes only from writing a0 = c^2 / (2 l) directly. That is the surface-gravity formula, evaluated at a length where
no horizon exists: the cube's own mass puts r_s at 2 l (SGL1).

Criteria: CRITERIA.md, frozen and committed alone (519ec188b3) before any script; sha256 in CRITERIA_SHA256.txt. No
amendments. Script cub1.py; output cub1.out / .json, exit 0. MUTATE run cub1_MUTATE.out / .json exits 1 as required.
Lean CUB1.lean compiles (compile.txt, exit 0); CUB1_MUTATE.lean (two facts flipped) fails with 2 errors (exit 1).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## Part A: the principles

| principle | S1 selects the cube only | S3 compatible | S4 independent |
|---|---|---|---|
| P1 dimensional naturalness | no: the coefficient is free (4 pi / 3 is as natural) | yes | no: premise A restated |
| P2 coordinate cell | no: depends on the chart | yes | no: a chart is not physics |
| P3 regular space-filling | **yes**: dihedral angles 70.5, 90, 109.5, 116.6, 138.2 deg; only 360 / 90 is an integer | **no**: preferred axes | yes |
| P4 minimal-area partition | no: Weaire-Phelan 5.288 < Kelvin 5.315 < cube 6 | yes | yes |
| P5 cubic flat 3-torus, side l | no: six orientable flat manifolds, any parallelepiped | **no**: R_i / chi_rec = 0.561 < 0.92; a comoving side cannot track a fixed l | yes |
| P6 sup-norm metric | **yes**: its unit ball is the cube | **no**: not rotation-invariant | yes |
| P7 binary cube / orbifold 8 | yes | yes | **no**: numerology (K389) |

Inputs: chi_rec = 3.117 c/H0 (Omega_m 0.315, z_rec 1090) and l = c / sqrt(G rho_DE) = 3.497 c/H0. A cubic torus of side
l would have an inscribed radius of only 0.56 of the distance to last scattering. The CMB bound on the cubic 3-torus
(Planck 2013 XXVI / 2015 XVIII, R_i > 0.92 chi_rec) is a web look-up and provisional. The margin is wide: the side
would have to be at least 1.64 times larger.

The pattern is the PEV1 result again, now for principles: the cube is selected only by principles that break isotropy.
The record and the data both need an isotropic a0 sector.

## Part B: what a cube actually gives

| reading | kappa | in window (canonical / alt 2 sigma) |
|---|---|---|
| B1 premise A literally, a0 = c^2 / (2 l) | 0.500 | yes / yes (it is the premise) |
| B2 cube mass as a point, field at l | 1.000 | no / no |
| B3 true field at a face centre | 2.597 | no / no |
| B4 true field at a corner | 1.679 | no / no |
| B5 true field at distance l on the face normal | 0.943 | no / no |
| B6 horizon, cube contains the horizon sphere (side 2 r_s) | 2.000 | no / no |
| B6 horizon, sphere contains the cube (side 2 r_s / sqrt3) | 0.877 | no / no |
| B6 horizon, side = r_s | 0.707 | no / no |

So even a principle that selected the cube would not give 1/2 by itself. Every physical way of turning a uniform cube of
side l into an acceleration lands outside the window, between 0.7 and 2.6. The 1/2 needs one more posit: that a0 is
c^2 / (2 l) at a length l where there is no horizon. The cube supplies no reason for that posit.

## Checks

- Known answers KA1-KA5 pass:
  - the dihedral angles (cube 90 deg, tetrahedron 70.53 deg);
  - unit-volume areas (cube 6, Kelvin 5.315, sphere 4.836);
  - chi_rec = 3.117 c/H0;
  - the cube field at 100 l matches the point mass to 1e-4;
  - B1 = 1/2.
- Twins bite:
  - TW1 (drop the isotropy requirement): P3 and P6 pass, and the word becomes CUBE SELECTED.
  - TW2 (plant c^2 / (2 l) as a physical reading): CUBE GIVES 1/2 PHYSICALLY.
  - TW3 (cube dihedral angle 91 deg): no regular tiler remains.
- Lean: 360 / 90 = 4; for alpha = 1, B6 gives kappa^2 = 1/2, not 1/4; Weaire-Phelan < Kelvin < cube; the torus
  inequality.
- Script tidy before the first run: one dead table entry removed and one always-true clause dropped from P5's S3 test.

## Limits

- The seven principles are a list. A principle outside it that selects the cube while keeping isotropy is not ruled
  out. Part A shows only the principles that do select the cube uniquely; each of them breaks isotropy or is numerology.
- S3 treats any preferred axes as observable anisotropy. If the cells were unobservable, the principle would carry no
  physical content, which is S4.
- Weaire-Phelan's area (5.288) and the CMB topology bound are literature values, not recomputed here.

## Register

Row K855 (family PS, class free, half 0) is appended to kappa_attempts_register.csv in a separate commit.
