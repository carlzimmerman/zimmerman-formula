# ANU1 RESULT: is the unit of solid angle physical?

**Word: RADIAN LOCAL, SOURCE GLOBAL.** The radian and steradian are physically privileged, but only by local laws:
arc length s = r theta, analyticity (sin x ~ x, e^{i x}), the cap area dA = r^2 dOmega, and the rotation generators all
have coefficient 1 only in radians. Laws about a whole turn or a whole sphere select other units: periodicity and
Gauss-Bonnet select the turn (2 pi rad), and the Chern count selects the spat (4 pi sr). The vacuum source enters
gravity only through global laws. Gauss's flux and the Poisson trace both count the full sphere of directions, so
they select the spat, and in steradians lambda = 4 pi. The per-direction tidal reading selects a unit of 4 pi / 3 sr
(lambda = 4 pi / 3). lambda = 1 appears in one row only: Newton's two-body force F = G M m / r^2. That law contains no
angle, so it selects no unit. Reading G as "per steradian" there is Newton's choice to keep the 4 pi out of the force
law and put it into the field equation.

Criteria: CRITERIA.md, frozen and committed alone (ff2adaa165) before any script; sha256 in CRITERIA_SHA256.txt. No
amendments. Script anu1.py; output anu1.out / .json, exit 0. MUTATE run anu1_MUTATE.out / .json exits 1 as required.
Lean ANU1.lean compiles (compile.txt, exit 0); ANU1_MUTATE.lean (two facts flipped) fails with 2 errors (exit 1).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## The laws

| row | law | tag | selected unit u* | source, lambda in sr |
|---|---|---|---|---|
| L1 | arc length s = r theta | local | **1 rad** | - |
| L2 | analyticity sin x ~ x, e^{i x} | local | **1 rad** | - |
| L3 | cap area dA = r^2 dOmega | local | **1 rad (1 sr)** | - |
| L4 | rotation generators exp(-i theta J / hbar) | local | **1 rad** | - |
| L5 | Berry phase gamma = s Omega | local | 1/s rad (depends on spin) | - |
| L6 | periodicity, one full turn | global | 2 pi rad (turn) | - |
| L7 | Gauss-Bonnet, int K dA = 2 pi chi | global | 2 pi rad (turn) | - |
| L8 | Chern / monopole count over the sphere | global | 2 sqrt(pi) rad (spat) | - |
| L9 | Gauss flux of a point mass | global | spat | 4 pi |
| L10 | Poisson trace | global | spat | 4 pi |
| L11 | Newton two-body force | no angle | none | **1** |
| L12 | per-direction tidal eigenvalue | global | sqrt(4 pi / 3) rad | 4 pi / 3 |

kappa = f sqrt(lambda) for the source rows, with f in {1/2, 1, 2 pi, 1 / (2 pi)}:
- Gauss / Poisson (4 pi) give 1.77, 3.54, 22.3 and 0.564. Only 0.564 is in a window (canonical only); it is ELM1's c1.V5.
- The per-direction tidal reading (4 pi / 3) gives 1.02, 2.05, 12.9 and 0.326. 0.326 is in both windows; it is ISO1's
  value.
- Newton's G (1) gives 0.5, 1, 6.28 and 0.159. 0.5 is in both windows, but this row selects no unit.

## Q2: angle as a base dimension (reported, not graded)

Give angle its own dimension, so sr = rad^2. If Newton's G is read as per steradian, then a0 = kappa c sqrt(G rho)
forces kappa to carry an angle. kappa = 1/2 then means half a radian: 28.6 degrees, or 1 / (4 pi) of a turn. That is
not a pure number. If G is read as angle-free, kappa is a pure number, and the 1/2 has no link to solid angle.

## What this means

- **The radian is physical, in a limited sense.** It is the unit in which an angle equals a ratio of lengths, so local
  and analytic laws have coefficient 1 only in radians. This corrects STR1's test U2 on one point. The steradian is not
  an arbitrary unit like the square degree: it is the local measure dA / r^2.
- **But the source is not counted locally.** Every law in which the density rho sets a rate sums over all directions
  around a point: Gauss's flux, the Poisson divergence, the trace of the tidal tensor. A sum over the full sphere selects
  the spat, which is 4 pi in steradians. One direction of that sum gives 4 pi / 3. Neither is 1.
- **The only lambda = 1 is Newton's G itself,** and the law that defines G contains no angle. Calling it "per
  steradian" is a reading, not a selection: it is the unrationalised convention (like Gaussian units in
  electromagnetism), which puts the 4 pi into the field equation instead of the force law. That is PEV1's Q0 again.
- **So the chain still ends on the same statement.** The radian is privileged, but the vacuum's source is counted over
  the whole sphere, where the natural unit is the spat. kappa = 1/2 needs the source counted per local steradian, and
  no law that contains rho does that. kappa stays FITTED. The data allow 1/2 (+0.87 sigma canonical, +1.99 sigma alt).
  A measurement of a0 to about 2.8 % can decide it.

## Checks

- Known answers KA1-KA5 pass:
  - an arc of 1 rad on radius 1 has length 1;
  - Gauss-Bonnet on the unit sphere integrates to 4 pi, which is chi = 2 turns;
  - the spin-1/2 Berry phase on an equatorial loop is pi;
  - the Gauss flux of 1/r^2 through a sphere is 4 pi;
  - the spat's u* is 2 sqrt(pi) = 3.545 rad.
- Twins bite:
  - TW1 (a sky of 1 sr): the Gauss and Poisson rows select the steradian with lambda = 1, and the word becomes PHYSICAL
    STERADIAN FOUND.
  - TW2 (drop the local rows): the word changes. Disclosed gap: no frozen word covers this twin's case (rows select a
    unit, but none selects the radian), so the script reports "(no frozen word applies)". The twin's test was only that
    the word changes, and it does.
  - TW3 (spin fixed to s = 1): the Berry row selects the radian, which shows the free-label test bites.
- Lean: 4 pi != 1; 2 pi != 1; (1/2)(2 pi) = pi; (2 sqrt pi)^2 = 4 pi. The certificate compiled on the first try.

## Limits

- The list holds twelve laws. A law that both contains rho and counts it over exactly one local steradian, while staying
  isotropic, is not ruled out in general. Any such law would have to single out a direction, as the two-body force does
  (along the line between the masses).
- The selection rule c(u*) = 1 treats "coefficient 1" as what privileges a unit. That is how the radian is privileged in
  calculus. A different criterion, such as integer topological counts, privileges the turn and the spat instead. The
  table reports both.

## Register

Row K858 (family PS, class free, half 0) is appended to kappa_attempts_register.csv in a separate commit.
