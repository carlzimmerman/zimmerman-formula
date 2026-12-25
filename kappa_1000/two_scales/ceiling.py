"""One law with two scales, g_c^2 + alpha g_c g_N = a0 g_N, on SPARC. Line written first: LINE_FIRST.md."""
import glob, os, sys
import numpy as np
from scipy.optimize import minimize
S = os.environ.get('SPARC_DIR', os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc')) + '/'
KPC, G, C = 3.0856775814913673e19, 6.6743e-11, 299792458.0
H0, OL = 67.4e3 / 3.0856775814913673e22, 0.6847
HL = H0 * np.sqrt(OL); rho = 3 * HL**2 / (8 * np.pi * G)
unit = C * np.sqrt(G * rho)                                   # a0 = kappa * unit
A6 = C * HL / 6
table = {}
for l in open(S + 'SPARC_Lelli2016c.mrt'):
    w = l.split()
    if len(w) >= 18:
        try: table[w[0]] = (int(w[4]), float(w[5]), int(w[17]))   # distance method, inclination, quality
        except ValueError: pass
def data(h_fix=True):
    out = []
    for f in sorted(glob.glob(S + 'rotmod/*_rotmod.dat')):
        n = os.path.basename(f)[:-11]
        if n not in table: continue
        fd, inc, q = table[n]
        if q >= 3 or inc < 30: continue
        d = np.loadtxt(f, ndmin=2); r, v, e, vg, vd, vb = d[:, :6].T
        ok = (v > 0) & (e / v < 0.1) & (r > 0)
        if not ok.any(): continue
        r, v, vg, vd, vb = (x[ok] for x in (r, v, vg, vd, vb)); m = r * KPC
        far = 73 / 67.4 if h_fix and fd == 1 else 1.0          # Hubble-flow distances put on the same H0 as the vacuum density
        out.append((1e6 * v**2 / m / far, 1e6 * vg * abs(vg) / m, 1e6 * vd**2 / m, 1e6 * vb**2 / m))
    return out
def model(gn, a0, al): return gn + (-al * gn + np.sqrt((al * gn)**2 + 4 * a0 * gn)) / 2
def fit(gal, a0=None, al=None):
    """free: log10 of the two star weights, then a0 and alpha if not given. Each galaxy counts about once."""
    o, g, d, b = (np.concatenate([x[k] for x in gal]) for k in range(4)); per = len(o) / len(gal); lo = np.log10(o)
    def parts(p):
        i = 2; A, L = a0, al
        if A is None: A = 10**p[i] * 1e-10; i += 1
        if L is None: L = p[i]
        return A, L
    def res(p):
        A, L = parts(p); gn = np.maximum(g + 0.5 * 10**p[0] * d + 0.7 * 10**p[1] * b, 1e-14)
        t = L * gn
        return lo - np.log10(gn + (-t + np.sqrt(t * t + 4 * A * gn)) / 2)
    def cost(p): return np.sum(res(p)**2) / 0.13**2 / per + (p[0] / 0.1)**2 + (p[1] / 0.1)**2
    x0 = [0, 0] + ([-0.05] if a0 is None else []) + ([0.8] if al is None else [])
    s = minimize(cost, x0, method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-4, maxiter=1500))
    A, L = parts(s.x)
    return dict(cost=s.fun, a0=A, al=L, yd=0.5 * 10**s.x[0], yb=0.7 * 10**s.x[1], rms=res(s.x).std(), off=res(s.x).mean())
if __name__ == '__main__':
    for h in (True, False):
        gal = data(h); print(f"\n{len(gal)} galaxies, {sum(len(x[0]) for x in gal)} places;", 'one H0' if h else 'distances as published')
        print(f"{'law':46s}  a0/1e-10  kappa  alpha  stars disc/bulge  scatter  cost")
        rows = [('two scales from the counting, nothing free', A6, 1/3), ('Verlinde as written (alpha 0)', A6, 0.0), ('one scale, a0 = cH/6', A6, 1.0),
                ('form B, kappa 1/2', 0.5 * unit, 1.0), ('form B, a0 free', None, 1.0), ('a0 = cH/6, alpha free', A6, None), ('both free', None, None)]
        for name, a, L in rows:
            f = fit(gal, a, L); print(f"{name:46s}  {f['a0']*1e10:7.3f}  {f['a0']/unit:5.3f}  {f['al']:5.2f}   {f['yd']:.3f} / {f['yb']:.3f}   {f['rms']:.4f}  {f['cost']:.1f}")
        rng = np.random.default_rng(20261225); n = 60
        B = [fit([gal[i] for i in rng.integers(0, len(gal), len(gal))], A6, None)['al'] for _ in range(n)]
        F = [fit([gal[i] for i in rng.integers(0, len(gal), len(gal))]) for _ in range(n)]
        print(f"alpha with a0 = cH/6: {np.mean(B):.2f} +- {np.std(B):.2f}; smallest {min(B):.2f}, largest {max(B):.2f} of {n} draws")
        print(f"both free: alpha {np.mean([x['al'] for x in F]):.2f} +- {np.std([x['al'] for x in F]):.2f}, kappa {np.mean([x['a0'] for x in F])/unit:.3f} +- {np.std([x['a0'] for x in F])/unit:.3f}")
