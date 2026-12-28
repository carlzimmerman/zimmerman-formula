"""N of LINE_SMOOTH.md, program two: random waves in all three dimensions on a cube, no axis, no Legendre polynomials. python3 -W ignore bunch_two.py <canonical|alt> [cells] [<lump> ...]
Extra density over density: random noise kept between 0.7 and 1.4 of one wavelength, inside a bell about r0, or round shells (cosine of ln r, two phases), scaled so that its greatest value is the size. Its potential by Fourier sums on a cube twice as wide (no copies of the lump), pull and tide by Fourier derivatives. The closed surface: cells put in order of potential, their mass added up. Energy, heat and readings as in bunch_one.py, whose lumps are used."""
import math, os, sys
import numpy as np
from scipy import fft as F
import bunch_one as B
G = B.G
def cube(f, name, r0, n):
    lm, fb, _ = B.lumps(f)[name]; L = 2.6 * r0; u = (np.arange(n) + .5) / n * 2 * L - L; X, Y, Z = np.meshgrid(u, u, u, indexing='ij', sparse=True); r = np.sqrt(X * X + Y * Y + Z * Z); x = np.log(np.maximum(r, .3 * r0)); m = np.exp(lm(x)); al = lm(x, 1); g = G * m / r**2; gc = (1 - fb(x)) * g; gb = g - gc
    xs = np.linspace(math.log(.29 * r0), math.log(5 * r0), 3000); gg = G * np.exp(lm(xs)) / np.exp(xs); N0 = np.interp(x, xs, np.concatenate([[0], np.cumsum(gg[1:] + gg[:-1]) * (xs[1] - xs[0]) / 2])); a0 = B.A0[f]; q = dict(n=n, L=L, X=X, Y=Y, Z=Z, r=r, m=m, al=al, g=g, gc=gc, N0=N0, rho=m * al / (4 * math.pi * r**3), dV=(2 * L / n)**3, a0=a0, r0=r0, core=r < .32 * r0, m_in=float(np.exp(lm(math.log(.32 * r0)))))
    h = B.step(np.log(m / (1 - al / 3)**2), 12.5, 13.28); N = gb + (1 - np.minimum(1, 2 * h)) * gc; a = a0 * np.maximum(2 * h - 1, 0); q['Aold'] = N / 2 + np.sqrt(N * N / 4 + a * N); h = B.step(np.log(m), 12.32, 12.72); N = gb + (1 - h) * gc; b = a0 * (1 - h) - N; q['Anew'] = (-b + np.sqrt(b * b + 4 * N * a0)) / 2; return q
def wave(q, lam, seed):
    n = q['n']; rng = np.random.default_rng(abs(seed)); k = 2 * math.pi * F.fftfreq(n, 2 * q['L'] / n); kz = 2 * math.pi * F.rfftfreq(n, 2 * q['L'] / n); K = np.sqrt(k[:, None, None]**2 + k[None, :, None]**2 + kz[None, None]**2) * lam * q['r0'] / (2 * math.pi); d = F.irfftn(F.rfftn(rng.standard_normal((n, n, n)), workers=2) * ((K > .7) & (K < 1.4)), (n, n, n), workers=2) if seed > 0 else np.cos(2 * math.pi * np.log(q['r'] / q['r0']) / lam + (seed + 2) * math.pi / 2); d = d * np.exp(-(np.log(q['r'] / q['r0']))**2 / (2 * .25**2)); d /= np.abs(d).max()
    p = 2 * n; k = 2 * math.pi * F.fftfreq(p, 2 * q['L'] / n); kz = 2 * math.pi * F.rfftfreq(p, 2 * q['L'] / n); kx, ky, kz = k[:, None, None], k[None, :, None], kz[None, None]; k2 = kx**2 + ky**2 + kz**2
    # pull of far copies: the potential of a cube twice as wide is cut at the lump's own width (Hockney's way)
    RR = np.abs((np.arange(p) + n) % p - n) * 2 * q['L'] / n; c = 2 * q['L'] / n; Gr = -G / np.sqrt(RR[:, None, None]**2 + RR[None, :, None]**2 + RR[None, None]**2 + (1e-9)**2); Gr[0, 0, 0] = -G * 2.38 / c; Nk = F.rfftn(q['rho'] * d * q['dV'], (p, p, p), workers=2) * F.rfftn(Gr, workers=2); sm = 1.; back = lambda y: F.irfftn(y, (p, p, p), workers=2)[:n, :n, :n]
    return d, back(Nk * sm), [back(1j * a * Nk) for a in (kx, ky, kz)], {(i, j): back(-a * b * Nk) for i, a in enumerate((kx, ky, kz)) for j, b in enumerate((kx, ky, kz)) if i <= j}
def read(q, w, e, how):
    d, N, g1, T1 = w
    if how == 'whole':
        N = q['N0'] + e * N; y = np.where(q['core'], 0, q['rho'] * (1 + e * d) * q['dV']).ravel(); N = np.where(q['core'], -1e9, N).ravel(); o = np.argsort(N); M = np.empty_like(y); M[o] = q['m_in'] + np.cumsum(y[o]) - y[o] / 2; return np.log(M).reshape(q['r'].shape)
    r, g = q['r'], q['g']; P = [q['X'] / r, q['Y'] / r, q['Z'] / r]; v = [g * P[i] + e * g1[i] for i in range(3)]; t = g / r; T = {k: t * ((k[0] == k[1]) + (q['al'] - 3) * P[k[0]] * P[k[1]]) + e * T1[k] for k in T1}; g2 = v[0]**2 + v[1]**2 + v[2]**2; tr = T[0, 0] + T[1, 1] + T[2, 2]; dot = lambda S: sum((1 if i == j else 2) * S[i, j]**2 for i, j in S)
    if how == 'old': s2 = (dot(T) - tr**2 / 3) / 6
    else:      # sum of squares across the pull n: T:T - 2 |T n|^2 + (n T n)^2
        S = lambda i, j: T[min(i, j), max(i, j)]; Tn = [sum(S(i, j) * v[j] for j in range(3)) for i in range(3)]; nn = sum(Tn[i] * v[i] for i in range(3)) / g2; s2 = (dot(T) - 2 * sum(a * a for a in Tn) / g2 + nn**2) / 2
    return 1.5 * np.log(g2) - np.log(np.maximum(s2, 1e-30)) - math.log(G)
def price(q, lM, how):
    if how == 'old': h = B.step(lM, 12.5, 13.28); A = q['Aold']; a = q['a0'] * np.maximum(2 * h - 1, 0); return np.minimum(1, 2 * h) * A * q['gc'] - np.where(a > 0, a * A - a * a * np.log1p(A / np.maximum(a, 1e-9 * q['a0'])), 0)
    A = q['Anew']; return B.step(lM, 12.32, 12.72) * (A * q['gc'] - q['a0'] * A + q['a0']**2 * np.log1p(A / q['a0']))
if __name__ == '__main__':
    f = sys.argv[1]; n = int(sys.argv[2]) if len(sys.argv) > 2 else 96; only = sys.argv[3:]; best = {}
    for name, (lm, fb, rad) in B.lumps(f).items():
        if only and name.replace(' ', '_') not in only: continue
        o = {k: [] for k in ('old', 'across', 'whole')}
        for r0 in rad[[0, 2, 4, 6]]:
            q = cube(f, name, r0, n); keep = (q['r'] > .36 * r0) & (q['r'] < 2.5 * r0)
            for lam in (.25, .5, 1.):
                for seed in (1, 2, -1, -2):      # -1, -2: round shells, the known fault of the old reading
                    w = wave(q, lam, seed)
                    for how in o:
                        A = q['Aold' if how == 'old' else 'Anew']; E = lambda e: float((price(q, read(q, w, e, how), how))[keep].sum()) * q['dV'] / (4 * math.pi * G); E0 = E(0.)
                        for z in (.2, .5): heat = float((.5 * A * q['r'] / 2 * q['rho'] * (z * w[0])**2)[keep].sum()) * q['dV']; o[how].append((-(E(z) + E(-z) - 2 * E0) / 2 / heat, r0, lam, z))
        print(f'[{f}] {name}: ' + '; '.join(f'{k} {max(v)[0]:.3g} at {max(v)[1]:.0f} kpc, wavelength {max(v)[2]:g} r, size {max(v)[3]:g} (least {min(v)[0]:.2g})' for k, v in o.items()), flush=True)
        for k, v in o.items(): best[k] = max(best.get(k, -9), max(v)[0])
    wd = lambda v: 'PASS' if v <= .3 else 'STRAINED' if v <= 1 else 'FAIL'; print(f'[{f}] N, program two, {n}^3 cells: ' + '; '.join(f'{k} {v:.3g} {wd(v)}' for k, v in best.items()))
