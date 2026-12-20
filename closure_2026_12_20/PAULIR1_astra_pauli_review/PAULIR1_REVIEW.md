# PAULIR1: review of Astra 63's PAULI note (day20, commit 17fc3f821a)

Information only. Adopts nothing; no gate word moves; frozen v3s κ = ½ stays FITTED; footings never pooled. Astra 63's files are not edited.

## 1. Reproduction

- `pauli.py` and `pauli_bounds.py` run clean under `-W error`. Output equals the saved `pauli.txt` except a last-digit float difference in one line (1.1158143904602922 vs …926).
- `Pauli.lean` builds with `-DwarningAsError=true`. Its 4 theorems use only propext, Classical.choice and Quot.sound.

## 2. Independent re-implementation

`paulir1_independent.py` was written from the formulas in PAULI.md §2–4 only, without reading `pauli.py`. It uses:

- the hexagonal image sums for P(s) and I(s);
- the mode table: scalar monopoles 9; gravity levels L, L ± √(2L); fermion branches (n ± c)² with weight −12n;
- a lattice |i|, |j| ≤ 40 and sphere index n ≤ 60.

Output (`paulir1_independent.out`):

| c | b* (here) | b* (PAULI table) | a²W_aa (here) | a²W_aa (table) |
|---:|---:|---:|---:|---:|
| 0.75 | 20.60368 | 20.60368 | 1.30933 | 1.30933 |
| 0.80 | 30.86569 | 30.86569 | 1.28908 | 1.28908 |
| 0.90 | 111.79857 | 111.79857 | 1.00531 | 1.00531 |
| 0.96 | 697.38399 | 697.38399 | 0.99387 | 0.99387 |
| 1.10 | 113.12955 | 113.12955 | 1.06101 | 1.06101 |

Every printed digit agrees. The conditional mechanism holds as stated: a Pauli moment gives a joint strict local minimum of the area and both hexagonal shears.

## 3. What the minimum fixes

The one-loop determinant contains no G. By dimensional analysis it can therefore fix only the dimensionless product b = a·h (channel area times sphere curvature), never a by itself. PAULI's own relation is κ_proxy = √(h/b*)/2, so κ = ½ requires h = b*.

- **Lower bound on b*.** A scan of c over [0.55, 0.75] (81 values; b from 0.5 to 100) finds the smallest stable b* ≈ 5.09, at c ≈ 0.61. The note's fold sits at b ≈ 4.30, where it is marginally stable. Reaching κ = ½ on this branch family therefore needs h ≳ 4: a sphere of Planck curvature, in units 8πGħ/c³ = 1.
- **Physical scale.** A sphere of radius c/H₀ has h ≈ 3.5e-121, which gives κ_proxy ≲ 1.3e-61. This matches the ~1e-61 scale found in day19 GRAVITY.

## 4. Suggested next step

PAULI lists "the independent quantum sphere equation" as unsolved, and that is the gap that matters. Two conditions together could fix a as a pure number set by the field content (9 scalars, 3 Dirac fields, the Pauli coefficient c):

- solve the sphere (h) equation with its one-loop backreaction jointly with the area equation;
- impose the physical requirement h ≈ 0.

This is the mechanism of Candelas & Weinberg, Nucl. Phys. B237 (1984) 397, which should be cited. The cost is one tuning of the six-dimensional cosmological constant, the usual cosmological-constant tuning. The test is whether the resulting a equals 1 (𝒜 = 8πG₄). Without that step, the Pauli minimum fixes the channel area in curvature units, and κ_proxy is of order 1e-61 for the physical universe.
