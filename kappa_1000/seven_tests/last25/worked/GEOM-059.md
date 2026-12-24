# GEOM-059, Cheapest bend of a closed sheet: DEAD
The theory gives a sheet of calm charge no bending energy, and c^4/G is a force, not a bending stiffness; put in by hand, the stiffness is a free number and kappa follows it.

**Chain in full.**
1. A sheet with stiffness k has the bending energy (k/2) Int (2H)^2 dA. For a sphere of any size it is 8 pi k; a sheet that crosses itself needs at least 16 pi k (Willmore; Li and Yau 1982; from memory). Checked on spheroids: 25.13 for the sphere, more for all others tried (GEOM-059.out).
2. Tension t from the cap: the flux a0/(4 pi G) on one or both sides, so t = gamma a0 c^2/G with gamma = 1/(4 pi) or 1/(2 pi).
3. Pinch radius, where bending and tension weigh alike: R^2 = k/t.
4. Pinching frees the extra 8 pi k in the volume (4 pi/3) R^3. Call that rho_DE c^2.

**What breaks.**
- *Step 1, the stiffness.* **This is the false step.** In Einstein's theory a thin sheet enters as (surface energy) x (area). Its equation relates its bending to its energy, but the sheet has no energy *of* bending. Nor does W: it depends on the size of the flux, not on its slope along a sheet. The row's quickest kill holds.
- *Units.* k is an energy. c^4/G is a force. A length is needed as well, and c, G alone give none. Taking c^2/a0 gives k = beta c^6/(G a0), with beta open. So "no size is needed" is not true.
- *Step 2.* Calm charge at rest in a sheet has weight but no tension.
- *Step 3.* Bending energy that does not depend on size cannot hold a sheet open. With tension the energy 4 pi R^2 t + 8 pi k falls all the way to R = 0. R is a crossover, not a resting radius.
- *Pinching.* 16 pi is needed to cross; that does not say a sheet with 16 pi pinches.
- *Step 4.* What pinching frees is calm charge, which is conserved and thins out. It does not stay as empty space's energy.

**Repair, tried once.** Take the stiffness as given, k = beta c^6/(G a0). Then
  s = 24 pi gamma^(3/2)/sqrt(beta), kappa = sqrt(4 pi/s).
Checked against the energies directly. The canonical / alt values: beta = 1 gives 1.620 / 1.339 (flux on both sides) or 2.725 / 2.252 (one side); beta = 0.01 gives 0.512 / 0.423 or 0.862 / 0.712. kappa = 1/2 needs beta = 0.0091 or 0.0011. The row also names the pull at pinching as a0: that would set beta = gamma, and kappa = (1/(6 gamma))^(1/2) = 1.023 / 0.846 or 1.447 / 1.196. That uses up the freedom, but by one more demand set by hand (R is only a crossover), with two readings, both outside the window. So even repaired the row is FREE at best.

**An added constant.** Lambda is the same on both sides of the sheet and drops out of every difference of energies. The row says so itself ("ignoring constants"). So it cannot say what the total rho_DE is.

**The large number.** 16 pi = 50.3 is exactly the s that kappa = 1/2 needs, and it stands in the row as the energy of a sheet that crosses itself. It does not become s: it is multiplied by k and divided by a volume, and what comes out hangs on beta and gamma. To make it s one has to choose them.

**Left.** The row rests on a bending stiffness that the theory does not contain.
