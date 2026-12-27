"""Second program for LINE_COMPANIONS.md. Its own pull (../second_kick.py's solver, fixed radii), its own tracers (all at once, leapfrog), its own list of hosts and companions (CGS1B's, written blind on 24 December), its own number:
the spread of the companions' speeds inside 400 km/s, strangers (600 to 1,000 km/s) and 25 km/s of error taken off, middle of three rings. It shares with program one the list of pairs in the simulated boxes (made_skies.pairs) and the table own_zone.npz, which 'zone' checks by random points in space.
python3 -W ignore second_companions.py zone | fields | tracers | sky | made <box> | sum"""
import math, pathlib, sys
from multiprocessing import Pool
import numpy as np
HC = pathlib.Path(__file__).resolve().parent; W = list(sys.argv); O2 = HC.parents[5] / '_external_data' / 'kick_companions'; MM = (9.25, 9.75, 10.25, 10.75, 11.1); FT2 = ('canonical', 'alt'); HH = .0674; GY = .977792; GG = 4.30091e4; OM = .315
edge200 = lambda lm: (3 * 6.41 * 10**(lm - 10) * GG / (300 * OM * HH**2))**(1 / 3)      # G M / r^3 = 100 Om H0^2
def zone():
    rg = np.random.default_rng(1); m = .01; rc = m**(1 / 3); n = 3_000_000; out = {}
    def tide(p, c, M, rs): d = p - c; s = np.linalg.norm(d, axis=1); mi = M * np.minimum(s / rs, 1); T = mi / s**3; rho = np.where(s < rs, M / rs / s**2 / 3, 0); e = d / s[:, None]; return T[:, None, None] * np.eye(3) + ((3 * rho - 3 * T)[:, None, None] * e[:, :, None] * e[:, None, :])
    f = lambda T: np.clip((T - .9) / .2, 0, 1)
    for d in (6., 1.5, 1., .8, .4):      # points in the host's box, more of them round the companion
        c = np.array([0, 0, d]); b = 2.5 * rc; big = rg.uniform(-1.6, 1.6, (n, 3)); small = c + rg.uniform(-b, b, (n, 3)); V = np.zeros(3); E = np.zeros(3)
        for p, vol, keep in ((big, 3.2**3, np.abs(big - c).max(1) > b), (small, (2 * b)**3, np.ones(n, bool))): p = p[keep]; ev = np.linalg.eigvalsh(tide(p, np.zeros(3), 1., .5) + tide(p, c, m, .25 * rc)); q = np.stack([f(ev[:, 2]), f(ev[:, 1]), f((ev[:, 1] + ev[:, 2]) / 2)], 1); V += q.sum(0) / n * vol; E += q.var(0) * keep.mean() / n * vol**2
        out[d] = V, E
    z = np.load(HC / 'own_zone.npz'); u = 4 * np.pi / 3 * m
    for d in (1.5, 1., .8, .4): print(f'companion of 1 per cent with its own zone, at {d:g} of the edge, gain over v_k^2/2 by random points: ' + ', '.join(f'{k} {x:+.2f} +- {e:.2f} (table {np.interp(d, z["x"], z["g"][1, :, c]):+.2f})' for k, x, e, c in zip(('largest', 'middle', 'mean'), (out[d][0] - out[6.][0]) / u, np.sqrt(out[d][1] + out[6.][1]) / u, (0, 1, 2))), flush=True)
def field(j):
    f, lm = j; av, sys.argv = sys.argv, ['x']; ns = {'__name__': 'k'}; t = (HC.parent / 'second_kick.py').read_text(); ns['__file__'] = str(HC.parent / 'second_kick.py'); exec(compile(t[:t.index("LM = np.arange(9., 12.01, .25); W =")], 'second_kick', 'exec'), ns); s = ns['kicked'](150.); a = 'TR.append(('; assert s.count(a) == 1
    s = s.replace(a, 'HI.append((t * GYR, r.copy(), gb + gc, X.copy(), q2.copy())) if not HI or t * GYR > HI[-1][0] + .05 else None; ' + a); H = []; n2 = {'__name__': 'x', 'KEEP': [], 'TRACK': [], 'HI': H}; exec(compile(s, 'second', 'exec'), n2); sys.argv = av; o = n2['collapse']((f, 10**lm, 5.41, 10., .1, 1, float(np.interp(lm, [9, 10, 11, 12], [2.5, 2., 2., 1.5])), 160, 500, 160))
    np.savez_compressed(O2 / f'second_{f}_{lm:g}.npz', t=np.array([h[0] for h in H]), r=H[0][1], g=np.array([h[2] for h in H]), X=np.array([h[3] for h in H]), q=np.array([h[4] for h in H])); return j, len(H), 'stops' if o[1] is None else 'to today'
def fall(j, n=2000, vk=150.):
    """bodies let fall; kind none, full, mean, middle"""
    f, lm, kind = j; z = np.load(O2 / f'second_{f}_{lm:g}.npz'); T, r, g, X, q = (z[k] for k in 'trgXq'); Mt = 6.41 * 10**(lm - 10); zc = float(np.interp(lm, [9, 10, 11, 12], [2.5, 2., 2., 1.5])); rg = np.random.default_rng(int(lm * 4)); OL = 1 - OM; age = lambda a: 2 / (3 * HH * math.sqrt(OL)) * math.asinh(math.sqrt(OL / OM) * a**1.5) * GY
    m = np.exp(rg.uniform(math.log(.01), math.log(80), n)); w = m / m.sum(); a = 1 / 31.; rho = 3 * HH**2 * OM / (8 * math.pi * GG); d = 1.686 * a * (1 + zc) * math.sqrt(2) / np.sqrt(m**.3 + m * m); x = (3 * m * Mt / (4 * math.pi * rho / a**3 * (1 + d)))**(1 / 3); u = HH * math.sqrt(OM / a**3 + OL) * x * (1 - d / 3)
    t, te = age(a), age(1.); L = np.zeros(n); back = np.zeros(n, bool); sp = rg.uniform(.25, .6, n); mk = 100 * OM * HH**2; tb = np.load(HC / 'own_zone.npz'); c = {'mean': 2, 'middle': 1}.get(kind); sl = np.gradient(tb['g'][2, :, c], tb['x']) if c else None; out = []; nx = te - 1.2
    def pull(x, t):
        if t < T[0]: gn = GG * m * Mt / x**2; return gn, gn - OL * HH**2 * x
        i = min(np.searchsorted(T, t), len(T) - 1); i = max(i, 1); b = min((t - T[i - 1]) / (T[i] - T[i - 1]), 1.); G_ = (1 - b) * g[i - 1] + b * g[i]; X_ = (1 - b) * X[i - 1] + b * X[i]; Q_ = q[i]; gn = np.interp(x, r, G_); p = gn + np.interp(x, r, X_) - OL * HH**2 * x; s = np.flatnonzero(Q_ > .5)
        if kind != 'none' and len(s):
            re = r[s[-1]]
            if kind == 'full': y = gn / x / mk; p = p + np.where((np.abs(y - 1) < .1) & (np.abs(x / re - 1) < .4), 1.5 * vk**2 / .2 / x, 0)
            else: p = p - vk**2 / 2 / re * np.interp(x / re, tb['x'], sl, 0., 0.)
        return gn, p
    gn, p = pull(x, t)
    while t < te:
        h = (.0005 if t < 1.5 else .002); u = u + h / 2 / GY * (L**2 / x**3 - p); x = x + h / GY * u; bad = x < 1; x = np.where(bad, 2 - x, x); u = np.where(bad, np.abs(u), u); t += h; gn, p = pull(x, t); new = (u < 0) & ~back; L = np.where(new, sp * np.sqrt(gn * x) * x, L); back |= new; u = u + h / 2 / GY * (L**2 / x**3 - p)
        if t > nx: nx += .05; out.append(np.c_[x, u, L / x, w])
    return j, np.concatenate(out)
RI = (.1, .4, .7, 1.); GP = ((9., 10.2), (10.2, 10.7), (10.7, 11.1))
def number(mb, x, dv, w=None):
    """ln of the spread in three groups of hosts, middle of three rings; speeds in units of the law's (10^10 Msun)^(1/4)"""
    o = []; w = np.ones(len(mb)) if w is None else w; u = np.abs(dv)
    for lo, hi in GP:
        v = []
        for a, b in zip(RI[:-1], RI[1:]): k = (mb >= lo) & (mb < hi) & (x >= a) & (x < b); i = k & (u < 400); n, c = w[i].sum(), w[k & (u > 600) & (u < 1000)].sum(); s = 10**((mb[i] - 10) / 4); s2 = ((w[i] * (dv[i]**2 - 625) / s**2).sum() - c * (400**2 / 3) / (w[i] * s**2).sum() * n) / max(n - c, 1); v.append(.5 * math.log(max(s2, 100.)))
        o.append(np.mean(v))
    return np.array(o)
def mysky():
    sys.path.insert(0, str(HC.parents[5] / 'closure_2026_12_24' / 'CGS1B_blind_companions')); import cgs1b_lib as B
    h, c = B.hosts(lo=9., hi=11.1, cz=(1500., 15000.), rin=10., rout=420., sep=0., optical=True); m = h['mb'][c['h']]; return m, c['R'] / edge200(m), c['dv'], c['h']
def made(bx):
    import made_skies as MS; p = MS.pairs(bx); z = np.load(O2 / 'second_tracers.npz'); m, x, dv, _ = (np.load(O2 / 'second_sky.npz')[k] for k in ('m', 'x', 'dv', 'h')); hid = np.unique(p[:, 0], return_inverse=True)[1]; cm = lambda m, x: np.digitize(m, (9.4, 9.8, 10.2, 10.45, 10.7, 10.9)) * 10 + np.digitize(x, (.1, .2, .4, .55, .7, .85, 1.)); R = {}
    for f in FT2:
        for kd in ('none', 'full'):
            v = []
            for s in range(16):
                rg = np.random.default_rng(100 + s); d = p[:, 2].copy(); near = np.flatnonzero((p[:, 3] < 1.3) & (p[:, 5] > .5)); ii = np.abs(p[near, 0][:, None] - np.array(MM)[None]).argmin(1)
                for i, lm in enumerate(MM):
                    q = near[ii == i]; T = z[f'{f} {lm:g} {kd}']; T = T[np.argsort(T[:, 0])]; k = np.clip(np.searchsorted(T[:, 0], p[q, 3] * edge200(lm)) + rg.integers(-150, 151, len(q)), 0, len(T) - 1)      # neighbours in place, all of nearly one weight per unit of matter there
                    alt = np.clip(k[:, None] + rg.integers(-150, 151, (len(q), 8)), 0, len(T) - 1); pw = np.cumsum(T[alt, 3], 1); k = alt[np.arange(len(q)), (rg.random(len(q))[:, None] * pw[:, -1:] > pw).sum(1)]; mu = p[q, 4]; d[q] = 10**((p[q, 0] - lm) / 4) * (T[k, 1] * mu + T[k, 2] * np.sqrt(1 - mu**2) * np.cos(2 * np.pi * rg.random(len(q))))
                d = d + 25 * rg.normal(size=len(d)); w = rg.poisson(1, hid.max() + 1)[hid].astype(float); ok = np.abs(d) < 1000; a, b = cm(p[:, 0], p[:, 1]), cm(m, x); nr = np.bincount(b, minlength=100); nm = np.bincount(a[ok], w[ok], minlength=100); w = np.where(ok, w * (nr / np.maximum(nm, 1e-9))[a], 0); w[nm[a] == 0] = 0; v.append(number(p[:, 0], p[:, 1], d, w))
            R[f'{f} {kd}'] = np.r_[np.mean(v, 0), np.std(v, 0)]
    np.savez(O2 / f'second_made_{bx}.npz', **R); print(bx, 'done')
def total():
    z = np.load(O2 / 'second_sky.npz'); m, x, dv, h = (z[k] for k in ('m', 'x', 'dv', 'h')); rg = np.random.default_rng(4); y = number(m, x, dv); e = np.std([number(m, x, dv, rg.poisson(1, h.max() + 1)[h].astype(float)) for _ in range(100)], 0); print('spread read, hosts ' + ', '.join(f'{a:g}-{b:g}' for a, b in GP) + ' (scaled to 10^10 Msun): ' + ' '.join(f'{a:.0f} +- {a * b:.0f}' for a, b in zip(np.exp(y), e)) + ' km/s')
    Z = [np.load(O2 / f'second_made_{b}.npz') for b in ('TNG100', 'EAGLE', 'TNG300')]
    for f in FT2:
        A, B = (np.mean([q[f'{f} {k}'][:3] for q in Z], 0) for k in ('none', 'full')); D = np.array([q[f'{f} {k}'][:3] - M for q in Z for k, M in (('none', A), ('full', B))]); C = D.T @ D / len(D) + np.diag(np.mean([q[f'{f} {k}'][3:]**2 for q in Z for k in ('none', 'full')], 0) / 3) + .06**2 + .07**2      # 6 per cent for the star masses, 7 for the shape of the orbits (program one's rows)
        V = np.linalg.inv(C + np.diag(e**2)); d = B - A; s = (d @ V @ d)**-.5; t = s * s * (d @ V @ (y - A)); print(f'[{f}] no kick should read ' + ' '.join(f'{v:.0f}' for v in np.exp(A)) + ', full kick ' + ' '.join(f'{v:.0f}' for v in np.exp(B)) + f'; share of the full kick felt {t:+.2f} +- {s:.2f}: full kick {"OUT" if 1 - t > 3 * s else "STRAINED" if 1 - t > 2 * s else "ALLOWED"} ({(1 - t) / s:.1f} errors); fit of no kick {(y - A) @ V @ (y - A):.1f}, full {(y - B) @ V @ (y - B):.1f} for 3')
    u = np.abs(dv); k = (m > 9.4) & (m < 10.2); n = lambda a, b: (((x >= a) & (x < b) & k & (u < 300)).sum() - ((x >= a) & (x < b) & k & (u > 700)).sum()) / (b * b - a * a); print(f'companions per area, .25 to .75 of r200 over 1.5 to 2.5, hosts 9.4-10.2: {n(.25, .75) / n(1.5, 2.5):.1f}')
    T = np.load(O2 / 'second_tracers.npz')
    for kd in ('none', 'full', 'mean', 'middle'): print(f'  {kd}: matter inside r200 today, in units of the galaxy, hosts 10^9.25, 9.75, 10.25: ' + ', '.join(f'{T[f"canonical {lm:g} {kd}"][:, 3][T[f"canonical {lm:g} {kd}"][:, 0] < edge200(lm)].sum() / 24:.4f}' for lm in MM[:3]))
if __name__ == '__main__':
    if W[1] == 'zone': zone()
    if W[1] == 'fields':
        with Pool(8) as p: [print(*r, flush=True) for r in p.imap(field, [(f, m) for f in FT2 for m in MM])]
    if W[1] == 'tracers':
        with Pool(8) as p: R = p.map(fall, [(f, m, k) for f in FT2 for m in MM for k in (('none', 'full', 'mean', 'middle') if f == 'canonical' else ('none', 'full'))], chunksize=1)
        np.savez_compressed(O2 / 'second_tracers.npz', **{f'{j[0]} {j[1]:g} {j[2]}': o.astype(np.float32) for j, o in R}); print(len(R), 'sets of tracers')
    if W[1] == 'sky': m, x, dv, h = mysky(); np.savez(O2 / 'second_sky.npz', m=m, x=x, dv=dv, h=h); print(len(m), 'companions round', len(np.unique(h)), 'lone hosts; inside r200', int((x < 1).sum()))
    if W[1] == 'made': made(W[2])
    if W[1] == 'sum': total()
