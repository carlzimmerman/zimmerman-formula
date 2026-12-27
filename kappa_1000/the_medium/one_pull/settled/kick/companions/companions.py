"""Do the companions of lone galaxies feel the kick? (LINE_COMPANIONS.md) Program one: tables of the speeds along the line of sight that tracers.c gives, and the reading.
python3 companions.py tables <name> | forecast | power | read
names: main; round, radial (sideways speeds); m01, m10, m30 (companion weighs 1, 10, 30 per cent of the host, not 3); v300 (needs fields.py 300)      -> _external_data/kick_companions/tables_<name>.npz"""
import os, pathlib, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np
H = pathlib.Path(__file__).resolve().parent; O = H.parents[5] / '_external_data' / 'kick_companions'; LM = np.arange(9., 11.26, .25); FT = ('canonical', 'alt')
r200 = lambda lm: (3 * 6.41 * 10**np.asarray(lm, float) / (4 * np.pi * 200 * .315 * 2.775e11 * .674**2 / 1e9))**(1 / 3)      # where the host's own matter averages 200 times today's mean, kpc
XE = np.array([.1, .25, .4, .55, .75, 1., 1.5, 2.5]); NX = 5; DV = 5.; NV = 320; KINDS = dict(none=(0, 1.), full=(1, 1.), a1=(2, 1.), a75=(2, .75), a5=(2, .5), a0=(2, 0.)); zg = lambda lm: float(np.interp(lm, [9, 10, 11, 12], [2.5, 2., 2., 1.5]))
NAMES = dict(main=(.03, .25, .6, 150), round=(.03, .5, .9, 150), radial=(.03, .05, .35, 150), m01=(.01, .25, .6, 150), m10=(.1, .25, .6, 150), m30=(.3, .25, .6, 150), v200=(.03, .25, .6, 200), v300=(.03, .25, .6, 300))
def tables(name, nt=None):
    """[footing, kind, mass, ring, speed bin]: companions per kpc^2 and km/s (matter of the galaxy = 1); three reaches in r: 2.5, 5, all"""
    nt = nt or (6000 if name == 'main' else 2000); m, s0, s1, vk = NAMES[name]; z = np.load(H / 'own_zone.npz'); T = pathlib.Path(tempfile.mkdtemp()); subprocess.run(['cc', '-O3', '-o', str(T / 'tr'), str(H / 'tracers.c'), '-lm'], check=True); k = int(np.argmin(abs(z['m'] - m)))
    for c, a in enumerate(z['a']): np.savetxt(T / f'g{a:g}', np.c_[z['x'], z['g'][k, :, c]])
    out = np.zeros((3, 2, len(KINDS), len(LM), len(XE) - 1, NV)); far = np.zeros((2, len(KINDS), len(LM), 2))
    def one(j):
        f, q, x = j; kd, a = list(KINDS.values())[q]; tag = '' if vk == 150 else f'_{vk:g}'; o = subprocess.run([str(T / 'tr'), str(O / f'field_{FT[f]}_{LM[x]:.2f}{tag}.txt'), str(T / f'g{a:g}'), repr(6.41 * 10**LM[x]), str(zg(LM[x])), '.3', str(kd), str(vk), str(nt), str(s0), str(s1), str(7 + x)], capture_output=True, text=True).stdout
        d = np.fromstring(o, sep=' ').reshape(-1, 6); t, r, v, vt, w, ta = d.T; n = len(np.unique(t)); rg = np.random.default_rng(11); re = r200(LM[x]); I = r < re; tot = []
        for _ in range(30):
            mu, ps = rg.uniform(-1, 1, len(r)), rg.uniform(0, 2 * np.pi, len(r)); R = r * np.sqrt(1 - mu**2) / re; u = np.abs(v * mu + vt * np.sqrt(1 - mu**2) * np.cos(ps)); g = np.digitize(R, XE) - 1; b = (u / DV).astype(int); ok = (g >= 0) & (g < len(XE) - 1) & (b < NV)
            for e, cut in enumerate((2.5, 5., 1e9)): p = ok & (r < cut * re); np.add.at(out[e, f, q, x], (g[p], b[p]), w[p])
        out[:, f, q, x] /= 30 * n * DV * (np.pi * re**2 * np.diff(XE**2))[None, :, None]; far[f, q, x] = w[I].sum() / n, np.sqrt(np.average(v[I]**2 + vt[I]**2, weights=w[I])) if I.any() else 0
    with ThreadPoolExecutor(8) as ex: list(ex.map(one, [(f, q, x) for f in range(2) for q in range(len(KINDS)) for x in range(len(LM))]))
    np.savez_compressed(O / f'tables_{name}.npz', t=out, inside=far); print(name, 'done', flush=True)
def spread(h, w=300.): v = (np.arange(NV) + .5) * DV; k = v < w; return np.sqrt((h[..., k] * v[k]**2).sum(-1) / np.maximum(h[..., k].sum(-1), 1e-99))
def forecast():
    z = np.load(O / 'tables_main.npz'); t = z['t'][1]; K = list(KINDS)
    for f in range(2):
        print(f'[{FT[f]}] speed spread along the line of sight inside 300 km/s, rings of R/r200 ' + ' '.join(f'{a:g}-{b:g}' for a, b in zip(XE[:-1], XE[1:])))
        for x in range(0, len(LM), 1):
            print(f'  10^{LM[x]:.2f}, r200 {r200(LM[x]):.0f} kpc: ' + '; '.join(f'{K[q]} ' + ' '.join(f'{s:.0f}' for s in spread(t[f, q, x])) + f' (inside r200: {z["inside"][f, q, x, 0]:.2f} of the galaxy, 3-D {z["inside"][f, q, x, 1]:.0f})' for q in (0, 1, 2)))
        n = t[..., :60].sum(-1) * DV; c = lambda q: ' '.join(f'{(n[f, q, x, 1:4] @ np.diff(XE**2)[1:4]) / np.diff(XE**2)[1:4].sum() / n[f, q, x, 6]:.1f}' for x in range(len(LM)))
        print('  companions per area at .25 to .75 of r200 over 1.5 to 2.5, by mass: ' + '; '.join(f'{k} {c(q)}' for q, k in enumerate(K)))
# ---------------------------------------------------------------- the reading
LV = np.round(np.arange(.5, 2.01, .05), 2); MC = np.array([9., 9.7, 10.2, 10.7, 11.1]); NW = 200      # levels; mass classes for the strangers' share; the window, 1,000 km/s
def curves(t, err=25.):
    """[kind, level, mass, ring, speed bin] of one footing: chance of a speed in the window, the speeds stretched by the level, then blurred by the error"""
    c = (np.arange(NV) + .5) * DV; e = np.arange(NV + 1) * DV; B = np.exp(-.5 * ((c[:, None] - c[None]) / err)**2) + np.exp(-.5 * ((c[:, None] + c[None]) / err)**2); B /= B.sum(0, keepdims=True); t = t[..., :NX, :]; C = np.concatenate([np.zeros(t.shape[:-1] + (1,)), np.cumsum(t, -1)], -1); o = []
    for l in LV: x = np.clip(e / l / DV, 0, NV - 1e-6); i = x.astype(int); h = np.diff(C[..., i] + (x - i) * (C[..., np.minimum(i + 1, NV)] - C[..., i]), axis=-1); o.append((h @ B.T)[..., :NW])
    o = np.stack(o, 1); return o / np.maximum(o.sum(-1, keepdims=True), 1e-99)
def pick(mb, x, dv, lo=9., hi=11.1): return (mb >= lo) & (mb < hi) & (x >= XE[0]) & (x < XE[NX]) & (np.abs(dv) < 1000)
def chi(P, mb, x, dv, w=None, kinds=(0, 1, 2, 3)):
    """-2 ln L for every kind and level; the strangers' share is free in each ring and mass class"""
    w = np.ones(len(mb)) if w is None else w; g = np.digitize(x, XE) - 1; b = np.minimum((np.abs(dv) / DV).astype(int), NW - 1); u = np.clip((mb - LM[0]) / .25, 0, len(LM) - 1.001); i = u.astype(int); h = u - i; cell = g * 10 + np.digitize(mb, MC); _, cell = np.unique(cell, return_inverse=True); n = np.maximum(np.bincount(cell, w), 1e-9); out = np.full((len(KINDS), len(LV)), np.inf)
    for k in kinds:
        for l in range(len(LV)):
            p = (1 - h) * P[k, l, i, g, b] + h * P[k, l, i + 1, g, b]; f = np.full(len(n), .15)
            for _ in range(60):
                q = f[cell] / NW; s = q + (1 - f[cell]) * p; fn = np.bincount(cell, w * q / s) / n; d = np.abs(fn - f).max(); f = np.clip(fn, 1e-6, 1)
                if d < 1e-3: break
            out[k, l] = -2 * (w * np.log(f[cell] / NW + (1 - f[cell]) * p)).sum()
    return out
def level(P, mb, x, dv, w=None, k=0):
    """the lane's number: how much faster the companions are than the no-kick tables say, strangers falling in included"""
    return ends(chi(P, mb, x, dv, w, (k,))[k])
def ends(c):
    """best level and where it is worse by 1"""
    j = int(np.argmin(c)); k = np.flatnonzero(c < c[j] + 1); return LV[j], LV[k[0]], LV[k[-1]]
def counts(mb, x, dv, nh=None, lo=9.4, hi=10.2):
    """companions per area at .25 to .75 of r200 over 1.5 to 2.5: within 300 km/s, less the strangers at 700 to 1,000"""
    k = (mb >= lo) & (mb < hi); v = np.abs(dv); s = lambda a, b: (((x >= a) & (x < b) & k & (v < 300)).sum() - ((x >= a) & (x < b) & k & (v >= 700) & (v < 1000)).sum()) / (b * b - a * a); e = lambda a, b: ((x >= a) & (x < b) & k & ((v < 300) | (v >= 700) & (v < 1000))).sum()**.5 / (b * b - a * a); A, B = s(.25, .75), s(1.5, 2.5); return A / B, A / B * np.hypot(e(.25, .75) / A, e(1.5, 2.5) / B)
GR = ((9., 10.2), (10.2, 10.7), (10.7, 11.1)); BOX = ('TNG100', 'EAGLE', 'TNG300'); ROWS = ('main', 'round orbits', 'radial orbits', 'planted inside r200 only', 'planted out to 1.7 r200')
def expected(boxes=BOX):
    """what the reading should give in the three groups of hosts, ln level: no kick, full kick, and the errors they share: every row of every box is one try, half the scatter of the boxes' own few hosts counted, 6 per cent for the star masses (0.1 dex)"""
    A = {(b, r, q): (np.log(np.load(O / f'made_{b}.npz')[f'{r}|{q}'][[0, 3, 4]]), np.load(O / f'made_{b}.npz')[f'{r}|{q}'][[5, 8, 9]] / np.load(O / f'made_{b}.npz')[f'{r}|{q}'][[0, 3, 4]]) for b in boxes for r in ROWS for q in (0, 1)}
    M = [np.mean([A[b, 'main', q][0] for b in boxes], 0) for q in (0, 1)]; D = np.array([A[b, r, q][0] - M[q] for b in boxes for r in ROWS for q in (0, 1)]); box = np.mean([A[b, 'main', q][1]**2 for b in boxes for q in (0, 1)], 0) / len(boxes); return M[0], M[1], D.T @ D / len(D) + np.diag(box) + .06**2
def share(y, e, X):
    """how much of the kick the companions feel, t (0 none, 1 full): y = none + t (full - none); its error; how well each end fits (chi-square for 3)"""
    a, b, C = X; V = np.linalg.inv(C + np.diag(np.asarray(e)**2)); d = b - a; s = 1 / (d @ V @ d); q = lambda t: float((y - a - t * d) @ V @ (y - a - t * d)); return float(s * (d @ V @ (y - a))), s**.5, q(0), q(1)
def power():
    a, b, C = expected(); print('level the reading should give, hosts ' + ', '.join(f'{x:g}-{y:g}' for x, y in GR) + ': no kick ' + ' '.join(f'{v:.2f}' for v in np.exp(a)) + '; full kick ' + ' '.join(f'{v:.2f}' for v in np.exp(b)) + '; errors ' + ' '.join(f'{v:.2f}' for v in np.diag(C)**.5)); print(f'error of the share t with 3 per cent of counting error: {share(a, [.04, .03, .03], (a, b, C))[1]:.2f}')
    for bx in BOX:      # each box read with the other two
        z = np.load(O / f'made_{bx}.npz'); X = expected([q for q in BOX if q != bx]); print(f'  {bx} by the other two: ' + '; '.join(f'{r}, {k}: {t:+.2f} +- {s:.2f}' for r in ('main', 'round orbits', 'radial orbits') for q, k in ((0, 'none'), (1, 'full')) for t, s, _, _ in [share(np.log(z[f'{r}|{q}'][[0, 3, 4]]), z[f'{r}|{q}'][[5, 8, 9]] / z[f'{r}|{q}'][[0, 3, 4]], X)]))
    for n in ('main', 'm10', 'm30'):
        z = np.load(O / f'tables_{n}.npz')['t'][1]; w = np.diff(XE**2); v = z[..., :60].sum(-1) * DV; C2 = (v[..., 1:4] * w[1:4]).sum(-1) / w[1:4].sum() / np.maximum(v[..., 6], 1e-12); print(f'companions per area, inner over outer, hosts 10^9.5, 9.75, 10, {n}: ' + '; '.join(f'{k} ' + '/'.join(f'{x:.1f}' for x in C2[0, q, 2:5]) for q, k in enumerate(KINDS)))
def sky():
    z = np.load(O / 'sky.npz'); i = z['i']; m = z['mb'][i]; return dict(mb=m, x=z['R'] / r200(m), dv=z['dv'], i=i, far=z['far'][i], s=z['s'], src=z['src'][i], psrc=z['psrc'], cz=z['cz'][i])
def three(P, S, k, w=None, kind=0): return np.log([level(P, *(S[q][j] for q in ('mb', 'x', 'dv')), None if w is None else w[j], kind)[0] for lo, hi in GR for j in [np.flatnonzero(pick(S['mb'], S['x'], S['dv'], lo, hi) & k)]])
def grade(P, S, k=None, w=None, n=0):
    k = np.ones(len(S['mb']), bool) if k is None else k; y = three(P, S, k, w); rg = np.random.default_rng(8)
    if n: B = np.array([three(P, S, k, rg.poisson(1, S['i'].max() + 1)[S['i']] + 1e-9) for _ in range(n)]); return y, np.maximum(B.std(0), .015)
    return y
def word(t, s): z = (1 - t) / s; return 'OUT' if z >= 3 else 'STRAINED' if z >= 2 else 'ALLOWED'
def read():
    S = sky(); X = expected(); ONE = 1 / np.bincount(S['i'])[S['i']]; W = []
    for f in range(2):
        T = np.load(O / 'tables_main.npz')['t']; P = curves(T[1, f]); y, e = grade(P, S, n=20); t, s, a, b = share(y, e, X); W.append(word(t, s)); print(f'[{FT[f]}] level read, hosts ' + ', '.join(f'{p:g}-{q:g}' for p, q in GR) + ': ' + ' '.join(f'{v:.2f} +- {v * d:.2f}' for v, d in zip(np.exp(y), e)) + f'; share of the full kick felt {t:+.2f} +- {s:.2f} -> full kick {word(t, s)} ({(1 - t) / s:.1f} errors); fit of no kick {a:.1f}, of the full kick {b:.1f} for 3', flush=True)
        R = {'lone out to 1,000 kpc': dict(k=S['far'] > 1000), 'more than 3 arcmin away': dict(k=S['s'] > 180), 'inside 0.55 of r200': dict(k=S['x'] < .55), 'beyond 0.25 of r200': dict(k=S['x'] > .25), 'companions from DESI': dict(k=S['psrc'] < 2), 'nearer half': dict(k=S['cz'] < np.median(S['cz'])), 'farther half': dict(k=S['cz'] >= np.median(S['cz'])), 'one weight per host': dict(w=ONE)}
        for n, o in R.items(): v = grade(P, S, **o); q = share(v, e * (1.4 if 'half' in n or '1,000' in n else 1.1), X); W.append(word(*q[:2])); print(f'    {n}: levels ' + ' '.join(f'{c:.2f}' for c in np.exp(v)) + f', t {q[0]:+.2f} +- {q[1]:.2f} -> {W[-1]}', flush=True)
        for n, Q in (('15 km/s of error', curves(T[1, f], 15.)), ('40 km/s', curves(T[1, f], 40.)), ('tracers within 2.5 r200 only', curves(T[0, f])), ('all tracers', curves(T[2, f]))): v = grade(Q, S); q = share(v, e, X); W.append(word(*q[:2])); print(f'    {n}: levels ' + ' '.join(f'{c:.2f}' for c in np.exp(v)) + f', t {q[0]:+.2f} +- {q[1]:.2f} -> {W[-1]}', flush=True)
        print('    beside, no vote: hosts 9-9.7, 9.7-10.2 ' + ', '.join('{:.2f} ({:.2f} to {:.2f})'.format(*level(P, *(S[q][j] for q in ('mb', 'x', 'dv')))) for lo, hi in ((9., 9.7), (9.7, 10.2)) for j in [np.flatnonzero(pick(S['mb'], S['x'], S['dv'], lo, hi))]) + '; level read with each kick\'s own tables, hosts 9-10.2 ' + ', '.join(f'{n} ' + '{:.2f} ({:.2f} to {:.2f})'.format(*level(P, *(S[q][j] for q in ('mb', 'x', 'dv')), None, k)) for k, n in enumerate(list(KINDS)[:4]) for j in [np.flatnonzero(pick(S['mb'], S['x'], S['dv'], 9., 10.2))]), flush=True)
    c, e = counts(S['mb'], S['x'], S['dv']); print(f'companions per area, .25 to .75 of r200 over 1.5 to 2.5, hosts 9.4-10.2: {c:.1f} +- {e:.1f}; lone out to 1,000 kpc ' + '{:.1f} +- {:.1f}'.format(*counts(*(S[q][S['far'] > 1000] for q in ('mb', 'x', 'dv')))) + '; hosts 9-9.7 ' + '{:.1f} +- {:.1f}'.format(*counts(S['mb'], S['x'], S['dv'], lo=9., hi=9.7)) + f' -> middle, mean: {"OUT" if c - 3 * e > 2 * 1.2 else "ALLOWED"} (line: 3 errors above 2.4)')
    print('words for the full kick, main and rows:', ', '.join(f'{w} {W.count(w)}' for w in dict.fromkeys(W)))
if __name__ == '__main__':
    if sys.argv[1] == 'tables': [tables(n) for n in sys.argv[2:]]
    if sys.argv[1] == 'forecast': forecast()
    if sys.argv[1] == 'power': power()
    if sys.argv[1] == 'read': read()
