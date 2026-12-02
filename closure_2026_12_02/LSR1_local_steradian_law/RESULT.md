# LSR1 RESULT: is there a law that counts rho over one local steradian?

**Word: PER-STERADIAN DENSITY ONLY.** Laws that count rho per local steradian exist, and two give exactly lambda = 1:
- **D1, the column pull per steradian.** A thin cone of length L pulls its apex with dg / dOmega = G rho L.
- **D4, the same quantity averaged over directions.**
Both are densities: they carry "per steradian", a dimension of angle^-2. They set a rate only after a solid angle is
multiplied in. With 1 sr multiplied in, D1 gives premise A exactly (G rho L^2 = c^2, so L = c / sqrt(G rho)). With the
full sky it gives 0.282 of that length, and with one square degree 57.3 times it. So the 1 still comes from the unit.

Every row that sets a rate with no leftover angle has lambda != 1:
- the unsigned sum over the sphere: 4 pi;
- null-beam focusing (Sachs / Raychaudhuri), which is GR's own law for one local bundle of rays: 4 pi;
- the per-direction tidal eigenvalue: 4 pi / 3.
The only other lambda = 1 is Newton's two-body force along one line, which needs a direction.

Criteria: CRITERIA.md, frozen and committed alone (93abf0389b) before any script; sha256 in CRITERIA_SHA256.txt. No
amendments. Script lsr1.py; output lsr1.out / .json, exit 0. MUTATE run lsr1_MUTATE.out / .json exits 1 as required.
Lean LSR1.lean compiles (compile.txt, exit 0); LSR1_MUTATE.lean (two facts flipped) fails with 2 errors (exit 1).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## The rows

| row | law | lambda | angle dimension of the rate | fails |
|---|---|---|---|---|
| D1 | column pull per sr, (dg/dOmega) / L | **1** | sr^-1 | T2 |
| D2 | mass per sr within L | 1/3 | sr^-1 | T2 |
| D3 | source per sr, rho / (4 pi) | 1 / (4 pi) | sr^-1 | T2 |
| D4 | mean over directions of D1 | **1** | sr^-1 | T2 |
| D5 | unsigned sphere total of column pulls | 4 pi | none | passes; lambda != 1 |
| D6 | null-beam focusing (1/2) R_ab k^a k^b | 4 pi | none | passes; lambda != 1 |
| D7 | per-direction tidal eigenvalue | 4 pi / 3 | none | passes; lambda != 1 |
| D8 | Newton two-body along one line | **1** | none | T1 (needs a direction) |
| D9 | hemisphere axial pull | pi | none | T1 |

The rows that pass T1 and T2 give kappa = f sqrt(lambda), with f in {1/2, 1, 2 pi, 1 / (2 pi)}:
- D5 and D6 give 1.77, 3.54, 22.3 and 0.564. Only 0.564 is in a window (canonical only).
- D7 gives 1.02, 2.05, 12.9 and 0.326. 0.326 is in both windows.
All are pi-odd and all have been seen before (ELM1 c1.V5, ISO1).

## What this means

- **"Per local steradian" makes sense as a density, not as an amount.** Counting rho per local steradian gives a density
  over directions. To set a rate it must be summed over some solid angle. Summing over everything gives 4 pi. Taking
  "one" of it means picking 1 sr, which is the unit.
- **GR's own local-steradian law is null-beam focusing,** and it carries 4 pi. The beam's solid angle cancels out of the
  law, and the Einstein coupling 8 pi G leaves 4 pi G rho. The local beam law therefore counts the source the same way
  Gauss does.
- **D1 shows exactly where premise A sits.** "The pull of a one-steradian column of length L equals c^2 / L" is premise
  A word for word. It holds only if the column's solid angle is the unit.
- **kappa = 1/2 stays FITTED.** The data allow it (+0.87 sigma canonical, +1.99 sigma alt). A measurement of a0 to about
  2.8 % can decide it.

## Checks

- Known answers KA1-KA5 pass:
  - a cone of half-angle 0.01 rad pulls its apex with dg / dOmega = 1 to 1e-4 (G = rho = L = 1);
  - an isotropic unit density has 1 / (4 pi) per sr;
  - (1/2) 8 pi = 4 pi;
  - the sphere integral of dOmega is 4 pi;
  - the tidal trace shared over 3 axes gives 4 pi / 3.
- Twins bite:
  - TW1 (drop angle consistency): D1 passes and the word becomes FOUND.
  - TW2 (Einstein coupling 2 G in place of 8 pi G): null-beam focusing gets lambda = 1 and the word becomes FOUND.
  - TW3 (drop isotropy): Newton's two-body row passes and the word becomes FOUND.
- Lean: (1/2)(8 pi) = 4 pi; 4 pi / 3 != 1; 1 / (4 pi) != 1; 4 pi != 1. The certificate compiled on the first try.

## Limits

- The test for angle consistency gives angle its own dimension, as some metrology proposals do. In SI, where sr = 1,
  D1 and D4 pass and the word would be FOUND (that is TW1). So the verdict depends on whether a "per steradian" quantity
  may stand as an amount without naming the solid angle. In SI it may, and that is exactly the unit convention STR1
  identified.
- Nine rows. A rate law with no leftover angle and lambda = 1 is not ruled out in general. GR's coupling 8 pi G makes
  every field-equation route carry pi (TW2 shows what would be needed).

## Register

Row K859 (family PS, class free, half 0) is appended to kappa_attempts_register.csv in a separate commit.
