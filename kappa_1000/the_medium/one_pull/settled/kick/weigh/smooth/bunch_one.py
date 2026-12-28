"""N of LINE_SMOOTH.md, program one: does the push gain energy when matter bunches? Waves on round lumps, on radius and angle (axis symmetry). python3 -W ignore bunch_one.py <canonical|alt> [quick]
Wave: extra density over density = size x cos(2 pi ln(r/r0)/L + phase) x P_l(cos angle) x bell of width 0.35 in ln r about r0. Potential from the multipole sums, pull and tide by its own derivatives.
E = 1/(4 pi G) times the volume integral of the price e at a fixed pull A and a fixed cold pull (what the push is made from). Second order: [E(+) + E(-) - 2 E(0)]/2. Matter's own heat costs 1/2 times the integral of sigma^2 (extra density)^2/density, sigma^2 = A r/2.
Number: energy gained over heat's cost. Over 1 the heat no longer holds matter apart.
Readings: old = pull and tide on the spot, all of the tide without its trace, step 10^12.5 to 10^13.28, cold pull first (LINE_WEIGH). across = only the tide across the pull, new step, mixed. whole = all mass inside the closed surface of equal potential, new step, mixed."""
import math, pathlib, sys
import numpy as np
from numpy.polynomial import legendre as Lg
from scipy.interpolate import CubicSpline
H = pathlib.Path(__file__).resolve().parent; W = H.parents[6] / '_external_data' / 'one_pull_settled_weigh'; G, SI = 4.49850e-6, 3.0857e19 / 3.15576e16**2; A0 = {'canonical': 9.3603e-11 / SI, 'alt': 1.1312e-10 / SI}; LN = math.log(10)
def step(lM, lo, hi): y = np.clip((lM / LN - lo) / (hi - lo), 0, 1); return 1 - y * y * (3 - 2 * y)
def nfw(m1, r1, m2, r2):
    f = lambda y: np.log(1 + y) - y / (1 + y); s = np.geomspace(5, 5000, 4000); q = f(r2 / s) / f(r1 / s); rs = s[np.argmin(np.abs(q - m2 / m1))]; return lambda r: m1 * f(r / rs) / f(r1 / rs)
def lumps(f):
    """ln of all mass inside against ln r, share of it that is ordinary, radii to test"""
    z = np.load(W / 'more_real_off.npz'); o = {}
    for x in (11., 11.5):
        q = z[f'{f} 5.41 {x:.3f} 0']; r, m, b = q[:, 0], (q[:, 1] + q[:, 2]) * q[:, 0]**2 / G, q[:, 1] * q[:, 0]**2 / G; e = r[q[:, 4] > .5].max(); u = np.linspace(math.log(8), math.log(3000), 36); s = lambda y: np.interp(u, np.log(r), np.log(np.maximum.accumulate(y))); w = np.exp(-(u[:, None] - u[None])**2 / (2 * .2**2)); w /= w.sum(1, keepdims=True); m_, b_ = np.exp(w @ s(m)), np.exp(w @ s(b)); o[f'galaxy 10^{x:g}'] = CubicSpline(u, np.log(m_)), CubicSpline(u, b_ / m_), np.geomspace(30, .95 * e, 7)
    for name, a, fb in (('lightest group', (10**12.72, 155., 10**13.35, 427.), .06), ('cluster', (3.5e13, 150., 1.7e14, 500.), .12)): m = nfw(*a); u = np.linspace(math.log(3), math.log(4000), 200); o[name] = CubicSpline(u, np.log(m(np.exp(u)))), (lambda x, fb=fb: fb + 0 * x), np.geomspace(20, 300, 8)
    return o
class Lump:
    def __init__(s, lm, fb, a0, r0, nr=700, nm=48, wide=1.7):
        s.x = np.linspace(math.log(r0) - wide, math.log(r0) + wide, nr); s.r = np.exp(s.x); s.dx = s.x[1] - s.x[0]; s.mu, s.w = Lg.leggauss(nm); s.m = np.exp(lm(s.x)); s.al = lm(s.x, 1); s.a0, s.r0 = a0, r0; s.rho = s.m * s.al / (4 * math.pi * s.r**3); s.g = G * s.m / s.r**2; s.gc = (1 - fb(s.x)) * s.g; s.gb = s.g - s.gc
        s.N0 = np.concatenate([[0], np.cumsum((s.g * s.r)[1:] + (s.g * s.r)[:-1]) * s.dx / 2])       # potential from the inner edge
        s.rho_ = np.maximum(s.rho, 1e-30); lM = {'old': np.log(s.m / (1 - s.al / 3)**2), 'new': np.log(s.m)}
        h = step(lM['old'], 12.5, 13.28); n = s.gb + (1 - np.minimum(1, 2 * h)) * s.gc; a = a0 * np.maximum(2 * h - 1, 0); s.Aold = n / 2 + np.sqrt(n * n / 4 + a * n); h = step(lM['new'], 12.32, 12.72); n = s.gb + (1 - h) * s.gc; b = a0 * (1 - h) - n; s.Anew = (-b + np.sqrt(b * b + 4 * n * a0)) / 2
    def price(s, lM, old):
        if old: h = step(lM, 12.5, 13.28); A = s.Aold[:, None]; a = s.a0 * np.maximum(2 * h - 1, 0); return np.minimum(1, 2 * h) * A * s.gc[:, None] - np.where(a > 0, a * A - a * a * np.log1p(A / np.maximum(a, 1e-9 * s.a0)), 0)
        A = s.Anew; return step(lM, 12.32, 12.72) * (A * s.gc - s.a0 * A + s.a0**2 * np.log1p(A / s.a0))[:, None]
    def wave(s, l, L, ph):
        P = Lg.legval(s.mu, [0] * l + [1]); f = np.cos(2 * math.pi * (s.x - math.log(s.r0)) / L + ph) * np.exp(-(s.x - math.log(s.r0))**2 / (2 * .35**2)); d = s.rho * f; r = s.r; k = lambda q: np.concatenate([[0], np.cumsum(q[1:] + q[:-1]) * s.dx / 2]); I = k(d * r**(l + 3)) * r**-(l + 1.); J = k(d * r**(2. - l)); J = (J[-1] - J) * r**l; c = -4 * math.pi * G / (2 * l + 1); N = c * (I + J); N1 = c * (-(l + 1) * I + l * J) / r; N2 = 4 * math.pi * G * d - 2 * N1 / r + l * (l + 1) * N / r**2
        P1 = Lg.legval(s.mu, Lg.legder([0] * l + [1])) if l else 0 * s.mu; si = np.sqrt(1 - s.mu**2); Pt = -si * P1; Ptt = -l * (l + 1) * P + s.mu * P1       # derivatives with the angle: P'' = -l(l+1)P - cot P'
        o = lambda a, b: a[:, None] * b[None]; return dict(d=o(f, P), N=o(N, P), gr=o(N1, P), gt=o(N / r, Pt), rr=o(N2, P), rt=o(N1 / r - N / r**2, Pt), tt=o(N1 / r, P) + o(N / r**2, Ptt), ff=o(N1 / r, P) - o(N / r**2, s.mu * P1))
    def read(s, w, e, how):
        R = s.r[:, None]
        if how == 'whole':
            N = s.N0[:, None] + e * w['N']; rho = s.rho[:, None] * (1 + e * w['d']); q = rho * 4 * math.pi * R**3; ray = s.m[0] + np.concatenate([0 * q[:1], np.cumsum(q[1:] + q[:-1], 0) * s.dx / 2]); c = np.linspace(N.min(1).max() * 0 + N[0].max(), N[-1].min(), 1500); M = np.zeros_like(c)
            for j in range(len(s.mu)): M += s.w[j] / 2 * np.interp(c, N[:, j], ray[:, j])
            return CubicSpline(c, np.log(np.maximum.accumulate(M)))(np.clip(N, c[0], c[-1]))
        g = G * s.m / s.r**2; t = (g / s.r)[:, None]; gr, gt = g[:, None] + e * w['gr'], e * w['gt']; rr, rt, tt, ff = t * (s.al[:, None] - 2) + e * w['rr'], e * w['rt'], t + e * w['tt'], t + e * w['ff']; g2 = gr**2 + gt**2
        if how == 'old': tr = (rr + tt + ff) / 3; s2 = ((rr - tr)**2 + (tt - tr)**2 + (ff - tr)**2 + 2 * rt**2) / 6
        else: T = (gt * gt * rr - 2 * gt * gr * rt + gr * gr * tt) / g2; s2 = (T * T + ff * ff) / 2
        return 1.5 * np.log(g2) - np.log(np.maximum(s2, 1e-30)) - math.log(G)
    def number(s, w, size, how):
        V = (2 * math.pi * s.r**3 * s.dx)[:, None] * s.w[None]; old = how == 'old'; keep = (np.abs(s.x - math.log(s.r0)) < 1.2)[:, None]; E = lambda e: float((s.price(s.read(w, e, how), old) * V * keep).sum()) / (4 * math.pi * G); A = s.Aold if old else s.Anew; heat = float((.5 * (A * s.r / 2 * s.rho)[:, None] * (size * w['d'])**2 * V).sum()); return -(E(size) + E(-size) - 2 * E(0.)) / 2 / heat
LL, WL, SZ = (0, 1, 2, 3, 4, 6, 8, 12), (.1, .2, .4, 1.), (.05, .2, .5)
if __name__ == '__main__':
    f = sys.argv[1]; quick = len(sys.argv) > 2; best = {}
    for name, (lm, fb, rad) in lumps(f).items():
        for how in ('old', 'across', 'whole'):
            o = []
            for r0 in rad[::3] if quick else rad:
                q = Lump(lm, fb, A0[f], r0)
                for l in LL[::3] if quick else LL:
                    for L in WL[1::2] if quick else WL:
                        for ph in (0., math.pi / 2):
                            w = q.wave(l, L, ph)
                            for z in SZ: o.append((q.number(w, z, how), r0, l, L, z))
            o = [x for x in o if np.isfinite(x[0])]; b = max(o); by = {l: max(x[0] for x in o if x[2] == l) for l in sorted({x[2] for x in o})}; best[how] = max(best.get(how, -9), b[0]); print(f'[{f}] {name}, {how}: most gained over heat {b[0]:.3g} at {b[1]:.0f} kpc, l = {b[2]}, wavelength {b[3]:g}, size {b[4]:g}; by l ' + ' '.join(f'{l}:{v:.2g}' for l, v in by.items()) + f' | least {min(o)[0]:.2g} | {len(o)} waves', flush=True)
    wd = lambda v: 'PASS' if v <= .3 else 'STRAINED' if v <= 1 else 'FAIL'; print(f'[{f}] N, program one: ' + '; '.join(f'{k} {v:.3g} {wd(v)}' for k, v in best.items()))
