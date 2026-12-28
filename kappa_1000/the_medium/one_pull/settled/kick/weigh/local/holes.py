"""Q of LINE_LOCAL.md: how much of the volume that should be lit lies on a surface with a hole? python3 -W ignore holes.py <seed block 0..3> [0|1: finer cells, half as wide, the same bodies, only the first of each five, even or odd lines]
Cube, potential of all matter smoothed over l = 5 kpc. Host: cold and ordinary matter growing as r out to its zone's edge, 10^12.1 Msun (1e11 galaxy, 350 kpc) or 10^12.45 (10^11.5, 500 kpc). Companions: single points, 1/100 to 1/10 of the host, even in log, spread as 1/r^2 from 30 kpc to the edge. Loose groups: 3 to 12 galaxies with 10^11.3 to 10^11.9 Msun each, all together under 10^12.32, anywhere in a ball of 150 or 300 kpc.
On each of 70 levels the piece round the heaviest body: its matter (under 10^12.32: should be lit) and its holes = 1 - (points - edges + faces - cells)."""
import math, sys
import numpy as np
from scipy import ndimage
from turning_by_hand import euler
G = 4.49850e-6; block = int(sys.argv[1]); fine = sys.argv[2:]; rng = np.random.default_rng(100 + block); N = 168 if fine else 84; TOP = 10**12.32
def share(bodies, host, box, skip=False):
    if skip: return float('nan'), 0
    u = (np.arange(N) + .5) / N * 2 * box - box; X = np.meshgrid(u, u, u, indexing='ij', sparse=True); U = 0; rho = 0
    if host: M, R = host; r = np.sqrt(sum(x * x for x in X)); U = U + np.where(r < R, G * M / R * (np.log(np.maximum(r, 5) / R) - 1), -G * M / np.maximum(r, 1)); rho = rho + np.where(r < R, M / (4 * math.pi * R * np.maximum(r, 5)**2), 0)
    c = 2 * box / N; dm = rho * c**3 + np.zeros((N,) * 3)
    for m, *p in bodies: d = np.sqrt(sum((x - y)**2 for x, y in zip(X, p))); d = np.maximum(d, .3 * c); U = U - G * m * (1 - np.exp(-d / 5)) / d; dm[tuple(np.clip(((np.array(p) + box) / c).astype(int), 0, N - 1))] += m
    i0 = (N // 2,) * 3 if host else tuple(np.clip(((np.array(max(bodies)[1:]) + box) / c).astype(int), 0, N - 1)); edge = min(np.take(U, k, a).min() for a in range(3) for k in (0, -1)); lv = np.quantile(U[U < edge], np.linspace(.0005, 1, 70)); lit = bad = last = 0; most = 0
    for v in lv:
        lab = ndimage.label(U < v, np.ones((3, 3, 3)))[0]
        if not lab[i0]: continue
        q = lab == lab[i0]; vol = q.sum()
        if dm[q].sum() > TOP: break
        h = 1 - euler(q); lit += vol - last; bad += (vol - last) * (h > 0); most = max(most, h); last = vol
    return bad / max(lit, 1), most
if __name__ == '__main__':
    if block == 0 and fine != ['1']:
        for k in (4, 6, 8): print(f'control, {k} alike galaxies in a flat ring of 150 kpc: ' + '{:.4f}({})'.format(*share([(.9 * TOP / k, 150 * math.cos(2 * math.pi * j / k + .3), 150 * math.sin(2 * math.pi * j / k + .3), 0.) for j in range(k)], None, 330.)), flush=True)
    for name, host in (('10^11', (10**12.1, 350.)), ('10^11.5', (10**12.45, 500.))):
        for k in (2, 4, 8, 16):
            o = []
            for j in range(5):
                b = []
                for _ in range(k): r = rng.uniform(30, host[1]); v = rng.normal(size=3); b.append((host[0] * 10**rng.uniform(-2, -1), *(r * v / np.linalg.norm(v))))
                o.append(share(b, host, 1.25 * host[1], j and fine or fine and int(fine[0]) != (k in (4, 16))))
            print(f'galaxy {name} with {k} companions: ' + ' '.join(f'{x:.4f}({h})' for x, h in o), flush=True)
    for R in (150., 300.):
        for k in (3, 5, 8, 12):
            o = []
            for j in range(5):
                m = 10**rng.uniform(11.3, 11.9, k); m *= min(1, .95 * TOP / m.sum()); v = rng.normal(size=(k, 3)); v *= (R * rng.uniform(size=k)**(1 / 3) / np.linalg.norm(v, axis=1))[:, None]; o.append(share([(a, *p) for a, p in zip(m, v)], None, 2.2 * R, j and fine or fine and int(fine[0]) != (k in (5, 12))))
            print(f'group of {k} within {R:.0f} kpc: ' + ' '.join(f'{x:.4f}({h})' for x, h in o), flush=True)
