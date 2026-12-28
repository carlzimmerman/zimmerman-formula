"""By hand, no vote: can a local action weigh a closed surface? python3 -W ignore turning_by_hand.py > turning_by_hand.out
Mass inside a closed surface = flux of the pull through it / (4 pi G): local. To turn that into a number every place on the surface can read, one needs a local density whose sum over ONE closed surface is a fixed number. The turning of the surface's own normal (Gauss curvature) adds up to 4 pi (1 - holes).
(1) both sums on level surfaces of a few lumps; (2) single stars and pairs of stars poking through a galaxy's surface: how many holes do pairs make?"""
import math
import numpy as np
from scipy import ndimage
def fields(X, lumps, pull=0.):
    """potential of all matter, its slopes and second slopes; lumps (m, x, y, z, core), G = 1"""
    U = pull * X[2]; g = [0 * X[0], 0 * X[0], 0 * X[0] + pull]; H = {(i, j): 0 * X[0] for i in range(3) for j in range(i, 3)}
    for m, *c, e in lumps:
        d = [X[i] - c[i] for i in range(3)]; s = (d[0]**2 + d[1]**2 + d[2]**2 + e * e)**-.5; U = U - m * s; g = [g[i] + m * d[i] * s**3 for i in range(3)]
        for i, j in H: H[i, j] = H[i, j] + m * ((i == j) * s**3 - 3 * d[i] * d[j] * s**5)
    return U, g, H
def turning(g, H):
    """Gauss curvature of the level surface: g adj(H) g / |g|^4"""
    h = lambda i, j: H[min(i, j), max(i, j)]; a = 0
    for i in range(3):
        for j in range(3): p, q = [k for k in range(3) if k != i], [k for k in range(3) if k != j]; a = a + (-1)**(i + j) * g[i] * g[j] * (h(p[0], q[0]) * h(p[1], q[1]) - h(p[0], q[1]) * h(p[1], q[0]))
    return a / (g[0]**2 + g[1]**2 + g[2]**2)**2
def euler(q):
    """points - edges + faces - cells of a set of cells: 1 for a ball, 0 for a ring"""
    p = np.pad(q, 1); c = p.sum(); n = 0
    for ax in ((0,), (1,), (2,)): n += (p | np.roll(p, 1, ax[0])).sum()
    e = 0
    for a, b in ((0, 1), (0, 2), (1, 2)): u = p | np.roll(p, 1, a); e += (u | np.roll(u, 1, b)).sum()
    u = p | np.roll(p, 1, 0); u = u | np.roll(u, 1, 1); v = (u | np.roll(u, 1, 2)).sum(); return int(v - e + n - c)
if __name__ == '__main__':
    n = 200; u = (np.arange(n) + .5) / n * 2 - 1
    ring = [(1., math.cos(t), math.sin(t), 0., .15) for t in 2 * math.pi * np.arange(8) / 8]; two = [(1., -1., 0, 0, .15), (.3, 1., 0, 0, .15)]
    for name, L, lumps, levels in (('one lump and a lighter one', 3.2, two, (-1.6, -1.1, -.85, -.6)), ('eight alike in a ring', 3.2, ring, (-11.6, -8.6, -7.6, -5.))):
        X = np.meshgrid(u * L, u * L, u * L, indexing='ij'); U, g, H = fields(X, lumps); g2 = g[0]**2 + g[1]**2 + g[2]**2; K = turning(g, H); dV = (2 * L / n)**3; box = min(U[0].min(), U[:, 0].min(), U[:, :, 0].min())
        for c in levels:
            w = .02 * abs(c); q = np.abs(U - c) < w; lab, k = ndimage.label(U < c); inside = U < c; m = sum(M * bool(1) for M, *_ in lumps)
            print(f'{name}, level {c:g}: {k} closed piece(s), holes {k - euler(inside)}; turning of the normal / 4 pi = {(K * np.sqrt(g2))[q].sum() * dV / (2 * w) / (4 * math.pi):+.3f}; flux / 4 pi = {g2[q].sum() * dV / (2 * w) / (4 * math.pi):.3f} (all matter {m:g}, less what the soft cores spread outside)' + ('' if c < box else '  [touches the box]'), flush=True)
    # (2) a pair of stars in a galaxy's even pull; unit of length: where one star's pull equals the galaxy's, r1 = sqrt(G m/g). The galaxy's inside is the lower half space.
    # In the plane of pair and pull a hole opens round every highest point of the potential, and lasts as long as that point stands above the lowest pass out of it (across the plane the potential always rises).
    def hole(d, cos, ratio=1., n=700, L=3.):
        u = (np.arange(n) + .5) / n * 2 * L - L; x, z = np.meshgrid(u, u, indexing='ij'); s = math.sqrt(1 - cos * cos); U = z.copy()
        for m, k in ((1., 1), (ratio, -1)): U -= m / np.hypot(x - k * s * d / 2, z - k * cos * d / 2)
        top = (U == ndimage.maximum_filter(U, 5)); top[:3] = top[-3:] = False; top[:, :3] = top[:, -3:] = False; o = 0.
        for i, j in zip(*np.where(top)):
            lo, hi = U[i, j] - 3., U[i, j]
            for _ in range(18): c = (lo + hi) / 2; q = ndimage.label(U > c)[0]; k = q == q[i, j]; out = k[0].any() or k[-1].any() or k[:, -1].any() or k[:, 0].any(); lo, hi = (c, hi) if out else (lo, c)
            o += U[i, j] - hi
        return o
    COS = (.02, .1, .2, .35, .5, .7, .9); WT = np.array((.06, .09, .125, .15, .175, .2, .2)); tot = {}
    for d in (.5, .8, 1.1, 1.3, 1.5, 1.7, 1.9, 2.2, 2.6, 3.):
        o = [hole(d, c) for c in COS]; p = [hole(d, c, .3) for c in COS[:3]]; tot[d] = float(np.dot(o, WT)); print(f'two stars {d:g} r1 apart: a hole lasts over levels, side by side {o[0]:.4f} g r1, tilted ' + ' '.join(f'{v:.4f}' for v in o[1:]) + f'; mean {tot[d]:.4f}; one three times lighter: ' + ' '.join(f'{v:.4f}' for v in p), flush=True)
    G = 4.30e-3; D = np.array(sorted(tot)); mean = float(np.trapz([tot[d] / d for d in D], D)) / math.log(10)       # sum over log10 of the distance
    for what, R, V, star, thick in (('disc', 10e3, 220., .1, 600.), ('disc', 20e3, 220., .1 * math.exp(-10 / 2.6), 600.), ('halo stars', 50e3, 200., 3e-7, 0)):
        g = V * V / R; r1 = math.sqrt(G * .5 / g); A = 2 * math.pi * R * thick if thick else 4 * math.pi * R * R; print(f'a galaxy like ours, surface at {R / 1e3:.0f} kpc ({what}): r1 = {r1:.3f} pc = {r1 * 206265:.0f} times the distance from Earth to Sun; {star:.2g} stars per pc^3; if 5 in 100 stars per factor ten in distance have a far companion: holes in one surface about {A * star * .05 * mean * r1:.2g}', flush=True)
    # (3) rings of n alike lumps: over which share of the depth does a hole last?
    for n in (3, 4, 5, 6, 8, 12): a = math.pi / n; f = lambda x: -sum(1 / math.hypot(x - math.cos(2 * math.pi * k / n + a), math.sin(2 * math.pi * k / n + a)) for k in range(n)); lv = min(f(x) for x in np.linspace(.3, 1.3, 400)) if n > 9 else max(f(x) for x in np.linspace(.6, 1.3, 400) if x > 0) ; neck = -sum(1 / math.hypot(math.cos(a) - math.cos(2 * math.pi * k / n + a), math.sin(2 * math.pi * k / n + a)) for k in range(n)); print(f'{n} alike lumps in a ring: necks at {neck:.3f}, middle at {-n:.3f}: a hole over {100 * (-n - neck) / n:.1f} per cent of the depth', flush=True)
