"""The kick at the zone's edge, by hand, order of magnitude only (LINE_SETTLED.md, no vote). A switch that reads the matter must push back on it. To make the law's phase win at the mark rho*, its tie to matter must outweigh the field energy that changes hands there, about A^2/(8 pi G) in each volume; per unit of matter at the mark that is a step in potential of A^2/(8 pi G rho*). python3 kick.py"""
import math
G, a0, rho = 4.30091e-6, 9.3603e-11 * 3.0857e19 / 1e6, 200 * 3 * .0674**2 * .315 / (8 * math.pi * 4.30091e-6)
for m, r in ((1e10, 160.), (1e11, 350.), (1e12, 700.)):
    n = G * m / r**2; A = (n + math.sqrt(n * n + 4 * n * a0)) / 2; print(f'{m:.0e} Msun, edge {r:.0f} kpc: law\'s circular speed there {math.sqrt(A * r):.0f} km/s; step worth {math.sqrt(2 * A * A / (8 * math.pi * G * rho)):.0f} km/s to a body crossing it')
