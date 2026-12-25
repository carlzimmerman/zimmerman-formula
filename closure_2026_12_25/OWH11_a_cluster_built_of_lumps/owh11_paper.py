"""OWH11, sums on paper before any run: what a galaxy's halo asks for a bit that breaks, how much of a cluster's charge lies in such halos.
python3 -B owh11_paper.py -> owh11_paper.out. Information only; adopts nothing; kappa = 1/2, 5.41 FITTED; alpha by hand; footings never pooled."""
import os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
G, X, ALPHA = 4.30091e-6, 5.41, 3.  # kpc (km/s)^2 / Msun
FT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
A = {f: a * 3.08568e19 / 1e6 for f, a in FT.items()}  # (km/s)^2 / kpc
E = lambda z: np.sqrt(.315 * (1 + z) ** 3 + .685)
size = lambda M: (2. if M < 3e9 else 4. if M < 3e10 else 8. if M < 2e11 else 11.) / (1 + np.sqrt(2.))  # OWH8's galaxies


def halo(M, a0, z=0.):
    """a halo at rest round a galaxy of ordinary mass M: its calm mass N, its edge, and by share of N the depth of its own push, over (G a0 N)^(1/2)"""
    D0, a = .08 / 1.08 * E(z), size(M)
    r = np.geomspace(1e-3, 3e3, 20001)
    gN = G * M * (r / (r + a)) ** 2 / r ** 2 / a0
    g = .5 * (gN + np.sqrt(gN ** 2 + 4 * gN))
    gc = g - gN
    j = np.nonzero(gc >= D0)[0][-1]
    N = np.maximum.accumulate(gc[:j + 1] * a0 * r[:j + 1] ** 2 / G)
    y = np.append(np.cumsum((.5 * (g[1:j + 1] + g[:j]) * np.diff(r[:j + 1]))[::-1])[::-1], 0) * a0
    return N[-1], r[j], N / N[-1], y / np.sqrt(G * a0 * N[-1])


if __name__ == "__main__":
    O = []
    say = lambda s: (O.append(s), print(s))
    say("OWH11, on paper. Information only; adopts nothing; kappa = 1/2, 5.41 FITTED; alpha = 3 by hand; footings never pooled")
    for f, a0 in A.items():
        for z in (0., 1.):
            for M in (1e10, 1e11, 3e11):
                N, R, u, y = halo(M, a0, z)
                c = np.sqrt(G * a0 * N)
                p = (ALPHA - np.interp([.1, .5, 1.], u, y)) * c
                say("%-9s came to rest at z %g, galaxy %.0e Msun: calm mass %.2e (%.1f of the ordinary), edge %4.0f kpc; least speed to break at a tenth, half, all of the calm mass: against free charge %s km/s, against a bit like it %s" % (f, z, M, N, N / M, R, " ".join("%4.0f" % (2 * np.sqrt(q)) for q in p), " ".join("%4.0f" % (2 * np.sqrt(2 * q)) for q in p)))
        N = 7e12
        c = np.sqrt(G * a0 * N)
        say("%-9s a halo of 7e12 Msun of calm charge (the most that ever came to rest in SZE1): against free charge %.0f km/s, against a bit like it %.0f, at its edge" % (f, 2 * np.sqrt(3 * c), 2 * np.sqrt(6 * c)))
    for w, s in (("rich clusters", .15), ("groups", .35)):
        say("%s: stars are about %.2f of the ordinary matter, so of the cold charge there lies in galaxies' halos %.2f (come to rest at z 1) / %.2f (today)" % (w, s, *(s * (1 - .08 / 1.08 * E(z)) / (.08 / 1.08 * E(z)) / X for z in (1., 0.))))
    open(os.path.join(HERE, "owh11_paper.out"), "w").write("\n".join(O) + "\n")
