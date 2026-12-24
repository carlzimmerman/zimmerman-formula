# GRAV-061, long horizons threaded by flux: DEAD

The unstable mode does stop at a definite field, but that field exists for every a0, nothing makes it equal to a0, and the theory's own push cannot thread such a space at all.

**Reading taken first.** The push flux is treated like an electric field: strength P, fixed total flux through the sphere (P R^2 constant), energy density W(P), pressure -W along the flux and PE - W across it (E = dW/dP; units c = 1). This is the only reading in which the product space is a solution.

**Background.** Sphere of radius R, two-dimensional de Sitter space of radius A:

    1/R^2 = Lambda + 8 pi G W
    1/A^2 = Lambda - 8 pi G (P E - W)

**Lowest change of the sphere's radius.** For ANY energy function W:

    box(dR) = -(2/A^2) dR,   a uniform change grows as exp(t/A)

The derivatives of W drop out because of the second background equation. The full non-linear equation, run forward in time, gives the same rate (GRAV-061.out, B). So flux slows the growth, and stops it exactly when 1/A^2 = 0, where the de Sitter part has become flat:

    Lambda = 8 pi G (P E - W)

**Check, Maxwell.** W = P^2/2 (4 pi G = 1) gives 8 pi G W = Lambda and R^2 = 1/(2 Lambda). That is the known "ultracold" end point of charged black holes in de Sitter space.

**The push.** P E - W = (a0^2/(4 pi G)) (E - ln(1+E)), the field being a0 E. The mode stops at

    E - ln(1+E) = Lambda c^4 / (2 a0^2)

The left side runs from 0 to infinity, so there is one answer E for every a0 and every Lambda.

**Where the chain breaks**
1. "The least flux is a pure number times sqrt(Lambda)" holds for Maxwell, which has no scale of its own. The push has one, a0. Its least field depends on Lambda c^4/a0^2, the very thing sought.
2. "It is the field a0 that empty space must be able to hold" is a choice (E = 1). The push can hold a field of any strength, since E has no ceiling. Nothing singles out E = 1.
3. In the written action the push is no electric field of this kind. Its field is the slope of one potential y on a slice. The slice here is a closed ring times a sphere, and the slope of a single-valued y adds up to zero round a ring. A steady E round it is impossible. Below the threshold E is zero and W is zero, so such flux does nothing. If one looks only between the two horizons, the push's equation holds the clock rate N: N P is constant and P blows up at the horizons. Its energy density without charge is W - P E, while the product space needs it to be W (minus the pressure along the flux). So the product space is no solution.

**Numbers, if one insists**

| choice | condition 1: real growth stops | condition 2: Euclidean mode at fixed four-volume stops |
|---|---|---|
| Maxwell field, pull set to a0 | kappa = 5.01 | 3.54 |
| push, E = 1 by hand | 6.40 | 3.95 |

Condition 2 is a second fair reading of "the negative mode reaches zero": 1/A^2 = 4 pi G P^2 W''. It gives other numbers, so none is derived, and none is inside 0.29 to 0.83.

**What carries the row:** the unsupported wish that the stopping field be a0 itself.
