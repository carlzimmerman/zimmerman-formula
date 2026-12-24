# QGRAV-068, End-of-space wall picks the superpotential: DEAD

Every value of the vacuum energy v reaches D = 1 at finite distance, which is the kill the row named, and no value shows the scaling of a true end of space.

**The chain.** Units: energy a0^2/(4 pi G), D = 4 pi G |P|/a0, w = -ln(1-D) - D, vacuum rho_DE c^2 = v a0^2/(4 pi G), so kappa = sqrt(4 pi/v). Demand a superpotential Z with w + v = A Z'^2 - B Z^2. With z = sqrt(A) Z and b = B/A:

    z' = sqrt(w + v + b z^2).

**1. All v arrive.** w grows only like a logarithm at D = 1, and its root can be integrated. So z stays finite there, and the distance, the integral of dD/z', is finite. Eighteen runs (v from -5 to 50, b from 0.1 to 10) all arrive. Nothing is selected.

**2. "Smoothly from empty space" selects nothing either.** Rest at D = 0 needs z'(0) = 0, so v = -b z(0)^2. Near D = 0, z = z0 + t D^2/2 with t^2 - b z0 t - 1/2 = 0, which always has a real answer. So every v <= 0 works, and no v > 0 does. The row's sign belongs to a wall in space, and there the smooth start has negative vacuum energy. Ours is positive.

**3. The other sign.** For expanding space w + v = b z^2 - z'^2. Then v = b z0^2 > 0 and t^2 - b z0 t + 1/2 = 0, real only for v >= 2/b. The steepest smooth solution reaches D = 1 for every v above a least value:

| b | least v that starts | least v that arrives |
|---|---|---|
| 0.5 | 4.00 | 24.04 |
| 1 | 2.00 | 10.48 |
| 4 | 0.50 | 1.30 |
| 20 | 0.10 | 0.10 |

That is a half-line and not a value, and its lower end moves with b. For a plain field phi = l D, b = 12 pi G l^2, with l a length of field space that must be given. The push in the theory has no kinetic term, so l does not exist there. "A and B follow from G and dimension" is not true: B does, A does not. Taking the lower end as "the" value, and then an l, would be two choices.

**4. No universal scaling.** At a true end of space the curvature grows as 1/(distance left)^2. Here w x (distance left)^2 falls from 1e-5 to 1e-17 as 1 - D goes from 1e-2 to 1e-8, for every v tried. The energy is too tame. Z' does grow without limit, but so slowly that this is not such a wall.

**5. Second reading.** Let the running field be x = -ln(1-D) = ln(1+E) with a plain kinetic term. Now it does run to infinity, z grows as exp(sqrt(b) x), the distance is finite and the scaling is universal. But the exponent is sqrt(b) for every v tried (0, 1, 50), since the potential grows only like x and drops out. Again no v is picked.

**6. The wall is not in the theory.** The adopted function has eps = 0.003 in it: D = E/(1+E) + eps E. It passes D = 1 at E = 17.8 with finite energy w = 2.46 and goes on. The end at D = 1 exists only with eps = 0.

**Checks.** Two integrators (adaptive in -ln(1-D), midpoint in D) agree to four digits or better at all eight points compared.

**What carries the row:** the belief that regularity at both ends is two conditions on one unknown. It is not: the wall is a point any solution runs into, so it gives no condition at all.
