"""OWH10 on paper: is OWH8's energy of size a plain energy of volume? Writes owh10_paper.out.
Claim: give empty space the energy density -B wherever a halo's own calm charge pulls with more than g0 = D0 a0. A round halo of calm mass N then has -B V, V = (4 pi/3) (G N/g0)^(3/2): OWH8's energy of size, now local.
Units kpc, Gyr, Msun. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os
import numpy as np
G, KMS, C = 4.49852e-6, 1.022712, 299792.458
D0, SL, AL = .08 / 1.08, .003, 3.
O = []
say = lambda s: (O.append(s), print(s, flush=True))
say("OWH10 on paper. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled")

# 1. the volume where the own pull is over g0, for a lumpy round halo, and what one more bit adds to it, by where it is put
rng = np.random.default_rng(1)
def vol(P, m, n=60, L=4.):
    """volume with |own pull| > 1 for masses m at P (G = 1), along rays from the middle: the outermost crossing on 4,000 rays"""
    k = np.arange(4000) + .5; z = 1 - 2 * k / 4000; f = np.pi * (1 + 5 ** .5) * k
    d = np.c_[np.sqrt(1 - z * z) * np.cos(f), np.sqrt(1 - z * z) * np.sin(f), z]
    lo, hi = np.full(4000, .5), np.full(4000, L)
    for _ in range(45):
        r = .5 * (lo + hi); g = np.zeros((4000, 3))
        for a in range(0, len(P), 500):
            s = P[a:a + 500, None] - r[:, None] * d
            g += (m[a:a + 500, None, None] * s / (np.sum(s * s, 2) ** 1.5)[..., None]).sum(0)
        on = np.sum(g * g, 1) > 1
        lo, hi = np.where(on, r, lo), np.where(on, hi, r)
    return 4 * np.pi / 3 * np.mean(lo ** 3)
P0 = np.zeros((1, 3)); V0 = vol(P0, np.ones(1))
say("1. one mass, G = N = g0 = 1: volume %.6f, by hand 4 pi/3 = %.6f" % (V0, 4 * np.pi / 3))
e = 1e-3
want = 2 * np.pi * e
for x in (0, .1, .3, .5, .7, .85, 1.2, 1.5, 2.5):
    w = vol(np.r_[P0, [[x, 0, 0]]], np.array([1, e])) - V0
    say("   one more bit of 0.001 at %.2f of the edge: volume grows by %.3f of what Gauss's law gives inside (2 pi N^(1/2) per mass)" % (x, w / want))

# 2. B in numbers
for f, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    A = a0 * 3.15576e16 ** 2 / 3.08568e19
    B = AL * D0 ** 1.5 * A * A / (2 * np.pi * G)            # Msun kpc^-3 (kpc/Gyr)^2
    N = 12.2 * 1e11
    size = -2 / 3. * AL * np.sqrt(G * A) * N ** 1.5
    say("2. %s: alpha 3 is B = %.4f a0^2/(8 pi G) = %.2e of the energy density rho c^2 in a0 = kappa c (G rho)^(1/2); energy of a halo of 1.22e12 Msun calm: %.6e by size, %.6e by volume"
        % (f, B / (A * A / (8 * np.pi * G)), AL * .25 * D0 ** 1.5 / (2 * np.pi), size, -B * 4 * np.pi / 3 * (G * N / (D0 * A)) ** 1.5))
    say("   its weight: as mass density %.2e Msun/kpc^3, the calm charge at the edge has %.2e: %.0e of it" % (B / (C * KMS) ** 2, D0 * A / (4 * np.pi * G * np.sqrt(G * N / (D0 * A))), B / (C * KMS) ** 2 / (D0 * A / (4 * np.pi * G * np.sqrt(G * N / (D0 * A))))))

# 3. the wall at the edge, and what it does to charge of the halo's own that falls in from outside
import importlib.util, sys, io, contextlib
def halo(M, a0, d0=D0):
    h = (2. if M < 3e9 else 4. if M < 3e10 else 8. if M < 2e11 else 11.) / (1 + np.sqrt(2))
    A = a0 * (3.15576e16 ** 2) / 3.08568e19; E0 = d0 / (1 - d0)
    D_of = lambda E: np.where(E <= E0, d0 + SL * E, E / (1 + E) + SL * E)
    Mb = lambda r: M * (r / (r + h)) ** 2
    y = E0 - d0; R = 1.
    for _ in range(400): R = np.sqrt(G * Mb(R) / (A * y))
    r = np.geomspace(.2, R, 6000); gN = G * Mb(r) / r ** 2 / A
    lo, hi = np.zeros_like(r), np.full_like(r, 400.)
    for _ in range(70):
        m = .5 * (lo + hi); up = m - D_of(m) - gN > 0
        hi = np.where(up, m, hi); lo = np.where(up, lo, m)
    E = .5 * (lo + hi); N = D_of(E) * A * r ** 2 / G; p = E * A
    ph = np.concatenate([np.cumsum((.5 * (p[1:] + p[:-1]) * np.diff(r))[::-1])[::-1], [0.]])
    return r, N, ph, R, A
for f, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    for M in (1e9, 1e10, 1e11, 3e11):
        r, N, ph, R, A = halo(M, a0); c = AL * np.sqrt(G * A * N[-1]) / KMS ** 2; vf = (G * M * A) ** .25 / KMS
        say("3. %s %.0e Msun: edge %.0f kpc, flat speed %.0f km/s; the wall is %.0f (km/s)^2 high; own charge that falls through it from rest comes in with %.0f km/s, %.1f times the flat speed%s"
            % (f, M, R, vf, c, np.sqrt(2 * c), np.sqrt(2 * c) / vf, " (over w_b = 900: its touches break)" if np.sqrt(2 * c) > 900 else ""))

# 4. in the young universe: D0 goes with H. B held fixed, or going with D0^2 (the field's own energy at the threshold)
H = lambda z: np.sqrt(.3 * (1 + z) ** 3 + .7)
say("4. least alpha (every bit from 2 kpc out gains by joining, small into big), and what alpha is then, by redshift; canonical")
for M in (1e10, 1e11):
    for z in (0, .5, 1, 2, 3):
        d0 = min(D0 * H(z), .45); r, N, ph, R, A = halo(M, 9.3603e-11, d0)
        need = np.interp(2., r, ph) / np.sqrt(G * A * N[-1])
        say("   %.0e Msun, z %.1f: D0 %.3f, edge %.0f kpc, least alpha %.2f; alpha with B fixed %.2f%s, with B as D0^2 %.2f%s" % (M, z, d0, R, need, AL * H(z) ** -1.5, "" if AL * H(z) ** -1.5 > need else " TOO LITTLE", AL * H(z) ** .5, "" if AL * H(z) ** .5 > need else " TOO LITTLE"))

# 5. breaking costs the wall's height: how fast must a touch be to pay for two bits at the edge of a halo of calm mass N
say("5. a touch that breaks both bits must pay the wall for both: least speed against each other, if all of it pays (w^2 = 8 c)")
for N in (1e10, 1e11, 1.2e12, 4e12, 1e13, 1e14, 5e14):
    A = 9.3603e-11 * 3.15576e16 ** 2 / 3.08568e19
    say("   N %.1e Msun: %.0f km/s" % (N, np.sqrt(8 * AL * np.sqrt(G * A * N)) / KMS))
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "owh10_paper.out"), "w").write("\n".join(O) + "\n")
