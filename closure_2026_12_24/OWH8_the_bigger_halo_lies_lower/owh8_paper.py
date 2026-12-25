"""OWH8 on paper: how low must the bigger halo lie, so that going over sets energy free at every place, for every pair? Writes owh8_paper.out.
Units kpc, Gyr, Msun; speeds in km/s. The law, the push and its threshold as in owh3.c. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import numpy as np
G, KMS = 4.49852e-6, 1.022712
D0, SL = .08 / 1.08, .003
E0 = D0 / (1 - D0)
def D_of(E): return np.where(E <= E0, D0 + SL * E, E / (1 + E) + SL * E)
def halo(M, a0):
    """radii from 0.3 kpc to the edge, calm charge inside, the push there, its potential (0 at the edge)"""
    h = (2. if M < 3e9 else 4. if M < 3e10 else 8. if M < 2e11 else 11.) / (1 + np.sqrt(2))
    A = a0 * (3.15576e16 ** 2) / 3.08568e19
    Mb = lambda r: M * (r / (r + h)) ** 2
    y = .08 * .08 / 1.08
    R = 1.
    for _ in range(300): R = np.sqrt(G * Mb(R) / (A * y))
    r = R * np.geomspace(.2 / R, 1, 6000)
    gN = G * Mb(r) / r ** 2 / A
    lo, hi = np.zeros_like(r), np.full_like(r, 400.)
    for _ in range(70):
        m = .5 * (lo + hi); up = m - D_of(m) - gN > 0
        hi = np.where(up, m, hi); lo = np.where(up, lo, m)
    E = .5 * (lo + hi)
    N = D_of(E) * A * r ** 2 / G
    p = E * A
    ph = np.concatenate([np.cumsum((.5 * (p[1:] + p[:-1]) * np.diff(r))[::-1])[::-1], [0.]])
    return r, N, p, ph, R, A
O = []
say = lambda s: (O.append(s), print(s))
say("OWH8 on paper. c(N) = alpha (G a0 N)^(1/2) per unit of calm mass, N the calm mass of the whole halo. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled")
for f, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    H = {}
    for M in (1e9, 1e10, 1e11, 3e11): H[M] = halo(M, a0)
    for M in H:
        r, N, p, ph, R, A = H[M]
        s2 = np.sqrt(G * A * N[-1]); at = lambda x: np.interp(x, r, ph)
        say("%-9s %.0e Msun: edge %.0f kpc, calm %.2f of ordinary; depth of the push at 2 kpc %.0f (km/s)^2, in the scale (G a0 N)^(1/2) = %.0f (km/s)^2: %.2f; at 1 kpc %.2f" % (f, M, R, N[-1] / M, at(2.) / KMS ** 2, s2 / KMS ** 2, at(2.) / s2, at(1.) / s2))
    # what alpha must be, from 1 kpc and from 2 kpc out, for a small halo going into a big one (own push left out, the hard case) and for halves that differ by a hair
    for x0 in (1., 2.):
        worst = {}
        for M in (1e9, 1e10, 1e11, 3e11):
            r, N, p, ph, R, A = H[M]; o = []
            for q in (1e-6, .15, .5, .9):
                n1, n2 = N[-1] / (1 + q), N[-1] * q / (1 + q)
                m1 = halo(M / (1 + q), a0); m2 = halo(M * q / (1 + q), a0) if q > 1e-3 else None
                xs = np.geomspace(x0, m1[4], 200)
                Y = np.interp(xs, m1[0], m1[3]) - (np.interp(xs, m2[0], m2[3], right=0) if m2 else 0)
                o.append((Y / (np.sqrt(G * m1[5] * m1[1][-1]) - (np.sqrt(G * m1[5] * m2[1][-1]) if m2 else 0))).max())
            worst[M] = o
        say("%-9s least alpha so that every bit from %g kpc out gains, lesser to greater 0 / 0.15 / 0.5 / 0.9: %s" % (f, x0, "; ".join("%.0e: %s" % (M, " ".join("%.2f" % z for z in o)) for M, o in worst.items())))
    r, N, p, ph, R, A = H[1e11]; s2 = np.sqrt(G * A * N[-1])
    say("%-9s 1e11 Msun: push energy per calm mass %.2f of that scale; speed squared of a fall from the edge to 2 kpc, a quarter of (2v)^2, %.2f; so the way back costs more than any touch carries if alpha is above %.2f"
        % (f, np.trapz(ph * np.gradient(N, r), r) / N[-1] / s2 / 2, 2 * np.interp(2., r, ph) / s2, 3 * np.interp(2., r, ph) / s2))
open("owh8_paper.out", "w").write("\n".join(O) + "\n")
