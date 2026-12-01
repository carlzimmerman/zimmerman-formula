# STR1 RESULT: is there a reason to count the vacuum's gravitational source per steradian?

**Word: NO STERADIAN REASON.** Counting the source over a physical solid angle Omega gives lambda = Omega, and premise A
needs exactly 1 sr. Two selectors give 1 sr, and both fail the tests frozen before the run:
- **The steradian unit itself (O7).** Its value is the unit. Measure the same count per square degree and lambda becomes
  3.0e-4; per spat (one whole sky) it becomes 4 pi. A physical coupling cannot depend on the unit of angle.
- **A cap whose area at distance L is the square L^2 (O5).** It needs a beam direction, which breaks isotropy. And the
  square area is CUB1's cube in two dimensions, which is premise A again.
Every isotropic, unit-independent selector is the full sky, 4 pi, which is Gauss's law. Every other physical solid angle
needs a preferred direction or set of axes, and carries pi anyway (2 pi, pi, 4 pi / N) or a cos(1). No equal partition
of the sky gives 1 sr per cell, because that needs N = 4 pi cells (Lean: 4 pi is not a natural number).

Criteria: CRITERIA.md, frozen and committed alone (530d953d21) before any script; sha256 in CRITERIA_SHA256.txt. No
amendments. Script str1.py; output str1.out / .json, exit 0. MUTATE run str1_MUTATE.out / .json exits 1 as required.
Lean STR1.lean compiles (compile.txt, exit 0); STR1_MUTATE.lean (two facts flipped) fails with 2 errors (exit 1).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## The selectors

| selector | lambda | fails |
|---|---|---|
| O1 full sky (Gauss) | 4 pi | passes |
| O2 hemisphere (one-sided), magnitude / axial | 2 pi / pi | U1 isotropy |
| O3 one-radian cap, magnitude / axial | 2.888 / 2.224 | U1 |
| O4 disk-area cap, magnitude / axial | pi / 3 pi / 4 | U1 |
| O5 square-area cap, magnitude / axial | **1** / 0.920 | U1, U3 (premise A in 2D) |
| O6 Platonic partitions, N = 4, 6, 8, 12, 20 | 4 pi / N | U1 |
| O7 per steradian (the unit) | **1** | U2 unit dependence |
| O8 per square degree (control) | (pi / 180)^2 | U2 |

Over the one passing selector, the full sky, kappa = f sqrt(4 pi) gives 1.77, 3.54, 22.3 and 0.564 for
f = 1/2, 1, 2 pi and 1 / (2 pi). Only 0.564 lies in the canonical 2 sigma window. It is ELM1's Poisson value c1.V5 and is
outside the alt window. All four are pi-odd.

## What this means

- **"Per steradian" is not a physical count. It is a choice of unit.** The steradian is defined so that a cap's area is
  r^2 Omega, so "per steradian at distance L" means "through an area L^2". The only isotropic count of a source is over
  the whole sky, and the whole sky is 4 pi sr in steradians.
- **So the chain closes on one statement.** PEV1 found no reason for the pi-even coupling. CUB1 found no isotropic
  principle that selects the cube, and showed that a uniform cube's own field never gives 1/2. ISO1 found that the 1/2
  has an isotropic reading but the length does not. STR1 finds that the per-steradian count that would supply that
  length is a unit choice. Each step pushes premise A's pi-free length into a different form: Newton's constant, a cube,
  a square area, and now a unit. None of these forms carries physics.
- **kappa = 1/2 is therefore not derivable from isotropic physics with the grammars tested.** It remains a fitted
  value. It can still be correct, and the data allow it (+0.87 sigma canonical, +1.99 sigma alt), but by deduction it
  stands on a convention. A measurement of a0 to about 2.8 % can decide it.

## Checks

- Known answers KA1-KA5 pass:
  - the cap formula gives 2 pi and 4 pi;
  - the hemisphere's axial projection is pi, and the full sky's is 0;
  - the one-radian cap is 2.888 sr;
  - 1 sr = 3282.8 square degrees;
  - the full sky with f = 1 / (2 pi) gives 0.5642 (c1.V5).
- Twins bite:
  - TW1 (drop isotropy and the posit test): the square-area cap passes and the word becomes STERADIAN REASON FOUND.
  - TW2 (drop unit independence): the steradian unit passes, with the same word.
  - TW3 (a sky of 6 sr): six equal cells give 1 sr each, which shows the discrete check bites when the sky is an integer.
- Lean: 4 pi is not a natural number; 2 pi (1 - cos(pi/2)) = 2 pi; 4 pi / (4 pi^2) = 1 / pi. One tactic fix before the
  final compile (`try ring` after field_simp closed the goal).

## Limits

- The selectors are a list of physically motivated solid angles. A mechanism that counts over exactly 1 sr while staying
  isotropic and unit-independent is not ruled out in general. The unit argument suggests it cannot exist, because any
  such count must equal a whole-sky count divided by a pure number, and that number would itself need a reason.
- The grammar does not include anisotropic a0 sectors (e.g. one tied to each galaxy's radial direction). In those
  sectors a0 would not be a universal constant, which the record's law requires.

## Register

Row K857 (family PS, class free, half 0) is appended to kappa_attempts_register.csv in a separate commit.
