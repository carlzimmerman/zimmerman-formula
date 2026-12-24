"""OWH1, on paper, after the fact, no vote: can two equal halos that fall together from far away pay for becoming one halo on the law? Energy of a round halo at rest on the law: gravity (minus) and the push's own field (plus), charge inside the let-go radius, ordinary matter as a small ball; energy zero when all is far apart.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import numpy as np
G = 4.30091e-6; KM = 3.0857e16; A0 = {f: a * KM / 1e3 for f, a in dict(canonical=9.3603e-11, alt=1.1312e-10).items()}; D0, EPS = .0741, .003   # kpc, km/s, Msun; a0 in km^2/s^2/kpc
def halo(f, Mb):
    """radius, calm charge inside, up to the place where its own pull falls to D0 a0"""
    a = A0[f]; rb = .02 * np.sqrt(G * Mb / a); r = np.geomspace(1e-3 * rb, 3 * np.sqrt(G * Mb / a) / D0, 60000); B = Mb * r ** 3 / (r * r + rb * rb) ** 1.5; gb = G * B / r ** 2; x = np.linspace(-9, 6, 40001); E = 10 ** x; D = np.maximum(D0, E / (1 + E)) + EPS * E; g = np.interp(gb, a * (E - D), a * E); gc = a * np.interp(g / a, E, D); k = np.nonzero(g / a > D0 / (1 - D0))[0][-1] + 1; return r[:k], B[:k], np.maximum.accumulate(gc[:k] * r[:k] ** 2 / G), g[:k], rb
def energy(f, Mb):
    r, B, C, g, rb = halo(f, Mb); a = A0[f]; T = lambda y, x: float(np.sum(.5 * (y[1:] + y[:-1]) * np.diff(x)))
    # gravity's field energy with everything inside: -(1/8 pi G) int g^2 dV, less the ball's own; outside the edge a point
    F = lambda M: -.5 * G * (T(M * M / r ** 2, r) + M[-1] ** 2 / r[-1]); Wg = F(B + C) - F(B)
    # the push's field energy: W = int a0 E dP, P = D a0/(4 pi G); so dV W = r^2/G int a0^2 E dD dr; D from 0 to C G/(a r^2)
    D = np.linspace(0, 1 - 1e-7, 200001); e = np.where(D <= D0, 0, np.minimum(D / (1 - D), 1e7)); W = np.concatenate([[0], np.cumsum(.5 * (e[1:] + e[:-1]) * np.diff(D))]); d = np.minimum(G * C / (a * r * r), 1 - 1e-7); Wp = a * a / G * T(np.interp(d, D, W) * r * r, r); return Wg, Wp, C[-1], r[-1]
print("OWH1, on paper: energy of a halo at rest on the law, in Msun (km/s)^2")
for f in A0:
    E = {}
    for M in (.5e11, 1e11, 1e10, 2e10):
        Wg, Wp, C, R = energy(f, M); E[M] = Wg + Wp; print("  %-9s %.1e Msun: edge %.0f kpc, calm charge %.1f times the ordinary; gravity %.3e, push %+.3e, together %.3e (per calm charge %.0f (km/s)^2)" % (f, M, R, C / M, Wg, Wp, E[M], E[M] / C))
    for M in (1e11, 2e10): print("  %-9s two of %.1e become one of %.1e: energy of the one over that of the two %.3f (by similarity 2^(1/2) = 1.414); set free %.3f of the one's; %s" % (f, M / 2, M, E[M] / (2 * E[M / 2]), 1 - 2 * E[M / 2] / E[M], "can be paid for" if E[M] < 2 * E[M / 2] else "cannot be paid for"))
print("OWH1; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled")
