"""Second program for LINE_LIGHT.md. Edges and outer matter from ../second.py (fixed radii); light from the pull itself: mass in a cylinder = (R/2G) x integral of pull x R/r along the line of sight (Gauss), so no density is ever formed; galaxy masses from speeds by one line; WLS1's light as printed on its page (wls1_a1_sight.out), rings taken as independent. Shares no code with light.py, only WLS1's lists of discs and lenses. python3 -W ignore second_light.py runs | read"""
import math, pathlib, re, sys
from multiprocessing import Pool
import numpy as np
H = pathlib.Path(__file__).resolve().parent; g_, HH, Om = 4.30091e4, .0674, .315; A0 = {f: a * 3.0856776e19 / 1e6 for f, a in (('canonical', 9.3603e-11), ('alt', 1.1312e-10))}      # km/s, kpc, 1e10 Msun
ED = np.array([45., 65, 95, 140, 205, 300, 440, 650, 1000]); LM = np.arange(9., 12.01, .25)
def one(j):
    s = (H.parent / 'second.py').read_text(); a = "rows[z] = ("; assert s.count(a) == 1; ns = {'__name__': 'x'}; keep, av = [], sys.argv; sys.argv = ['x']; s = s.replace(a, "KEEP.append((z, r.copy(), gb.copy(), gc.copy(), S.copy())); " + a); ns['KEEP'] = keep; exec(compile(s, 'second', 'exec'), ns); sys.argv = av
    f, lm, sh = j; ns['collapse']((f, 10**lm, sh, 10., .1, 1, float(np.interp(lm, [9, 10, 11, 12], [2.5, 2, 2, 1.5])), 160, 500, 260)); q = [k for k in keep if k[0] == .2]
    if not q: return j, None
    _, r, gb, gc, S = q[0]; k = np.nonzero(S > .5)[0]; return j, (r[min(k[-1], len(r) - 1)] if len(k) else 0., r, (gb + gc) * r * r / g_)
def light(m, a0, re, r, M, on=1.):
    """excess surface density over the area of each ring, 1e10 Msun/kpc^2"""
    rho = 3 * HH**2 * Om / (8 * math.pi * g_) * 1.728 * on; L = (1 - Om) * HH**2 * on
    def g(x):
        n = g_ * m / x**2 - L * x; A = np.where(n > 0, (n + np.sqrt(n * n + 4 * a0 * np.abs(n))) / 2, (n - np.sqrt(n * n + 4 * a0 * np.abs(n))) / 2); i = A + L * x if a0 else n
        return np.where(x < re, i, g_ * np.interp(x, r, M) / x**2) - 4 * math.pi / 3 * g_ * rho * x
    R = np.geomspace(20, 1100, 700); zm = .95 * r[-1]; C = np.empty(len(R))
    for i, x in enumerate(R):
        z = np.concatenate([[0], np.geomspace(x * 1e-3, zm, 2500)])
        if x < re: ze = math.sqrt(re * re - x * x); z = np.sort(np.concatenate([z, ze + np.linspace(-1, 1, 41) * 1e-3 * ze]))
        y = np.sqrt(z * z + x * x); f = g(y) * x / y; C[i] = x / g_ * (((f[1:] + f[:-1]) / 2 * np.diff(z)).sum() + f[-1] * zm / 2)
    S = np.gradient(C, R) / (2 * math.pi * R); D = C / (math.pi * R**2) - S; h = np.concatenate([[0], np.cumsum((D[1:] * R[1:] + D[:-1] * R[:-1]) / 2 * np.diff(R))]); return np.diff(np.interp(ED, R, h)) * 2 / np.diff(ED**2)
def lawlight(m, a0):
    r = np.geomspace(1, 2e4, 3000); n = g_ * m / 1e6; return light(m, a0, 1000., r, 0 * r + 1e6 * (n + math.sqrt(n * n + 4 * a0 * n)) / 2 / g_, 0.)      # its extra mass ends at 1 Mpc; no push, no mean matter, as in WLS1
if __name__ == '__main__' and sys.argv[1] == 'runs':
    J = [(f, float(m), s) for f in A0 for s in (5.41, 29.) for m in LM]; out = {}
    with Pool(12) as p:
        for j, o in p.imap(one, J, chunksize=1):
            if o is None: print('no answer', j); continue
            out[f'{j[0]} {j[2]:g} {j[1]:.2f}'] = np.column_stack([o[1], o[2], np.full(len(o[1]), o[0])])
    np.savez_compressed(H.parents[3] / '_external_data' / 'one_pull_light' / 'second_runs.npz', **out)
    for s in (5.41, 29.): print(f'canonical, cold {s:g}: zone ends at z = 0.2, kpc: ' + ', '.join(f'{m:.2f}: {out[f"canonical {s:g} {m:.2f}"][0, 2]:.0f}' for m in LM if f'canonical {s:g} {m:.2f}' in out))
if __name__ == '__main__' and sys.argv[1] == 'read':
    sys.path.insert(0, str(H.parents[3] / 'closure_2026_12_23' / 'WLS1_where_light_stops')); import wls1_lib as W, pandas as pd
    sp = W.spinners(); d = pd.read_pickle(W.SW + '/all.pkl'); d = d[d.lone]; v = 10**np.where((sp.kind == 'radio').values, sp.lv.values, sp.lvo.values); ls = sp.lmd.values; D = np.load(H.parents[3] / '_external_data' / 'one_pull_light' / 'second_runs.npz'); T = (H.parents[3] / 'closure_2026_12_23' / 'WLS1_where_light_stops' / 'wls1_a1_sight.out').read_text()
    ok = np.isfinite(v) & np.isfinite(ls) & (v > 0); v, ls = v[ok], ls[ok]
    for f in A0:
        a0 = A0[f]; t = T[T.index(f'[{f}] THE LIGHT'):]; t = t[t.index('both (number to quote)'):]; nr = re.search(r'near ([\d.]+) \+- ([\d.]+), far ([\d.]+) \+- ([\d.]+)', t); n, en, fa, ef = map(float, nr.groups()); y = re.search(r'rings (.*)', t).group(1).split(); y = np.array([[float(q) for q in re.match(r'([-\d.]+)\(([\d.]+)\)', w).groups()] for w in y])
        gn = lambda V: (V * V / 20.)**2 / (V * V / 20. + a0); lm = np.log10(gn(v) * 400 / g_ * 1e10)      # a point mass seen at 20 kpc
        cls = np.digitize(d.lm.values, [9.9, 10.2, 10.4, 10.6, 10.9]); N_ = np.bincount(cls, minlength=6); mc = np.array([d.lm.values[cls == i].mean() for i in range(6)]); sets = [np.abs(ls - x) < .1 for x in mc]
        law = np.array([lawlight(10**(x - 10), a0) for x in LM]); at = lambda U, x: np.array([np.interp(x, LM, U[:, k]) for k in range(8)]).T
        for sh in (5.41, 29.):
            U = np.array([light(10**(x - 10), a0, (q := D[f'{f} {sh:g} {x:.2f}'])[0, 2], q[:, 0], q[:, 1]) for x in LM]); a = b = 0
            for i, k in enumerate(sets): x = lm[k].clip(9, 12); l = np.exp(at(np.log(law), x)); w = N_[i] * np.exp(at(np.log(law), np.array([mc[i] + .35])))[0]; a = a + w * (at(U / law, x) * l).mean(0); b = b + w * l.mean(0)
            z = a / b; ar = np.diff(ED**2)       # WLS1 weighs a ring by law light x pairs, pairs go as area; b already holds law light twice
            wr = ar * b; Q = (wr[5:] * z[5:]).sum() / wr[5:].sum() / ((wr[:5] * z[:5]).sum() / wr[:5].sum()); g1 = (fa - Q * n) / math.sqrt(ef**2 + (Q * en)**2 + .05**2); w = 1 / (y[:, 1]**2 + .05**2); h = (w * z * y[:, 0]).sum() / (w * z * z).sum(); chi = (w * (y[:, 0] - h * z)**2).sum(); h1 = (w * y[:, 0]).sum() / w.sum(); cl = (w * (y[:, 0] - h1)**2).sum()
            print(f'{f}, cold {sh:g}: light over the law\'s ' + ' '.join(f'{x:+.2f}' for x in z) + f'; far over near {Q:+.2f}, {g1:+.1f} errors; chi-square {chi:.1f} for 7, height {h:.2f} (law to 1 Mpc {cl:.1f}) -> ' + ('FAILS' if abs(g1) >= 3 or chi >= 21.8 else 'AGREES' if abs(g1) < 2 and chi < 14.3 else 'STRAINED'), flush=True)
