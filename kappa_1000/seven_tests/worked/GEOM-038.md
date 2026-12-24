# GEOM-038, Stable walls of constant bending in curved space: DEAD

The vacuum energy drops out of the bound completely, with or without a mass, so the condition cannot tie a0 to it.

**The idea.** A closed surface that bends the same everywhere and is stable obeys a known bound (Christodoulou and Yau): its bending plus the curvature of the space around it stays below 16 pi. Let the edge of a calm region be such a surface, sitting right at the bound. The space around is curved by the vacuum and by the push, so perhaps the bound ties the two.

**The chain** ([program](GEOM-038.py), [output](GEOM-038.out); G = c = 1, L = c/H_L).
1. The bound: Int [H^2 + (2/3) R] <= 16 pi over the surface, H its bending, R the curvature of space.
2. Space with a mass m(r) inside radius r and a vacuum: f = 1 - 2m/r - r^2/L^2. The bending gives 16 pi f.
3. The curvature gives 16 pi (r^2/L^2 + 2m'/3). **The vacuum's two parts, - r^2/L^2 and + r^2/L^2, cancel.**
4. What is left: 1 - 2m/r + 2m'/3 <= 1, or 3m >= r m'. In words: *the mean density inside must be at least the density at the wall.* The vacuum is in neither.

Checked a second way, without the bound: ask directly whether the wall can lower its area by sliding sideways at fixed volume. The same condition comes out, again without L.

**So the row's own worry was too kind.** It feared that only empty round space gives an identity and hoped the case with a mass would choose. The case with a mass does not contain the vacuum either.

**Can the wall at least sit on the border?** Take calm charge at rest, with the push's energy W at the wall (E = pull over a0).
- The border then needs r = 3E/(ln(1+E) - E/(1+E)) in units of c^2/a0. Its smallest value over all masses is 13.9.
- But there 2m/r is always 12 or more. Outside a black hole it must be below 1. So no wall round charge at rest is ever on the border: all are stable by a wide margin.
- If the calm charge's own density at the wall is counted too, nothing changes: a halo gets thinner outward, so its mean density inside is above the density at its edge.

**Second reading.** One can force a number by saying that this smallest radius, 13.9 c^2/a0, is the horizon. That gives kappa = 40 canonical / 33 alt. It is a choice, it is 80 times too large, and the wall would lie inside its own black hole. Read as "bending = push over tension", the row needs a wall tension. The theory has none, so that would be a new free number.

**What carries the row:** that the largest stable edge sits exactly at the bound. It never does, and the bound does not know the vacuum.

**Worth keeping:** the vacuum can never enter a stability test of this kind for round walls. Any other route that uses this bound on round surfaces ends the same way.

**How sure:** very sure for round walls; it is algebra, done twice. Walls that are not round were not looked at. Done by one worker, without an independent check.
