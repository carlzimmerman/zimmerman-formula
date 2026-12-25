"""Can the law's own field, held a part d away from rest, be the dark energy? Line committed first: LINE_FIRST.md.
Form B with a standing part: X^2 = x^2 + d^2, y = x/(1-X), g_N/a0 = y X. First program."""
import glob, os
import numpy as np
from scipy.optimize import minimize
S = os.environ.get('SPARC_DIR', os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc')) + '/'
KPC, G, C = 3.0856775814913673e19, 6.6743e-11, 299792458.0
HL = 67.4e3 / 3.0856775814913673e22 * np.sqrt(0.6847); rho = 3 * HL**2 / (8 * np.pi * G); unit = C * np.sqrt(G * rho)
W = lambda d: -d - np.log1p(-d)
kap = lambda d: np.sqrt(4 * np.pi / W(d))                       # canonical; alt = canonical x sqrt(0.685)
Z = np.concatenate([np.logspace(-9, -2, 1500), np.linspace(0.0101, 0.99, 3000), 1 - np.logspace(-2, -7, 1500)[1:]])   # share of the way from d to 1
def curve(d):
    X = d + (1 - d) * Z; x = np.sqrt((X - d) * (X + d)); y = x / (1 - X); return np.log10(y * X), np.log10(y)
def data(one_h):
    t = {}
    for l in open(S + 'SPARC_Lelli2016c.mrt'):
        w = l.split()
        if len(w) >= 18:
            try: t[w[0]] = (int(w[4]), float(w[5]), int(w[17]))
            except ValueError: pass
    out = []
    for f in sorted(glob.glob(S + 'rotmod/*_rotmod.dat')):
        n = os.path.basename(f)[:-11]
        if n not in t or t[n][2] >= 3 or t[n][1] < 30: continue
        r, v, e, vg, vd, vb = np.loadtxt(f, ndmin=2)[:, :6].T
        ok = (v > 0) & (e / v < 0.1) & (r > 0)
        if not ok.any(): continue
        r, v, vg, vd, vb = (q[ok] for q in (r, v, vg, vd, vb)); m = r * KPC; far = 73 / 67.4 if one_h and t[n][0] == 1 else 1.0
        out.append((1e6 * v**2 / m / far, 1e6 * vg * abs(vg) / m, 1e6 * vd**2 / m, 1e6 * vb**2 / m))
    return out
def fit(gal, d):
    o, g, s, b = (np.concatenate([q[k] for q in gal]) for k in range(4)); per = len(o) / len(gal); lo = np.log10(o); cx, cy = curve(d)
    def res(p):
        gn = np.maximum(g + 0.5 * 10**p[0] * s + 0.7 * 10**p[1] * b, 1e-14); la = p[2] - 10
        return lo - la - np.interp(np.log10(gn) - la, cx, cy)
    c = lambda p: np.sum(res(p)**2) / 0.13**2 / per + (p[0] / 0.1)**2 + (p[1] / 0.1)**2
    q = minimize(c, [0, 0, 0], method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-3, maxiter=600)); return q.fun, 10**(q.x[2] - 10) / unit, res(q.x).std()
def edge(ds, c, up):                                             # largest d still within `up` of the best
    i = int(np.argmin(c)); k = [j for j in range(i, len(ds)) if c[j] - c[i] > up]
    if not k: return ds[-1]
    j = k[0]; return np.interp(c[i] + up, [c[j-1], c[j]], [ds[j-1], ds[j]])
if __name__ == '__main__':
    gn = np.logspace(-4, 3, 9); cx, cy = curve(0.0); back = 10**np.interp(np.log10(gn), cx, cy)
    print('known answer, d = 0 is form B: largest miss', f'{np.max(abs(back / (gn / 2 + np.sqrt(gn**2 / 4 + gn)) - 1)):.1e}')
    for k in (0.456, 0.5): print(f'kappa {k}: W(d) must be {4*np.pi/k**2:.1f}, so 1 - d = e^-{4*np.pi/k**2 + 1:.0f}')
    ds = np.array([0, .003, .006, .01, .015, .02, .03, .04, .05, .06, .08, .10, .13, .17, .22, .30, .5, .8, .98])
    for h in (True, False):
        gal = data(h); r = [fit(gal, d) for d in ds]; c = np.array([q[0] for q in r])
        print(f"\n{len(gal)} galaxies, {sum(len(q[0]) for q in gal)} places;", 'one H0' if h else 'distances as published')
        print('  d      worse than best   kappa from a0   scatter   kappa if this d were the dark energy')
        for d, q in zip(ds, r): print(f'{d:5.3f}  {q[0]-c.min():10.1f}  {q[1]:14.3f}  {q[2]:11.4f}   {"none" if d == 0 else f"{kap(d):.4g}"}')
        rng = np.random.default_rng(20261225); sub = ds[ds <= 0.31]; B = []
        for _ in range(40):
            pick = [gal[i] for i in rng.integers(0, len(gal), len(gal))]; B.append(sub[int(np.argmin([fit(pick, d)[0] for d in sub]))])
        lim = max(edge(ds, c, 9.0), np.max(B))
        print(f'best d {ds[c.argmin()]:.3f}; 3 errors: d < {edge(ds, c, 9.0):.3f}; best d in 40 redraws: middle {np.median(B):.3f}, largest {np.max(B):.3f}; taking the larger: kappa > {kap(lim):.0f}')
