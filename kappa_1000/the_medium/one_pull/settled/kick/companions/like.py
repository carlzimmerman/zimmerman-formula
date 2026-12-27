"""After the reading: the rows of LINE_COMPANIONS.md again, with the made-up skies cut and read in the same way as the real one (the first reading set every row beside the forecast of the uncut sample). python3 -W ignore like.py <box> (forecasts of all rows, one box) | sum | faster <box> | fastersum (larger kicks, 200 and 300 km/s, no vote; canonical)"""
import sys
from made_skies import *
S = sky(); med = np.median(S['cz']); T0 = np.load(O / 'tables_main.npz')['t']; N = len(S['mb']); al = np.ones(N, bool)
ROWL = {'main': (al, 0, 9, 1, 25.), 'lone out to 1,000 kpc': (S['far'] > 1000, 0, 9, 1, 25.), 'more than 3 arcmin away': (S['s'] > 180, 0, 9, 1, 25.), 'inside 0.55 of r200': (S['x'] < .55, 0, .55, 1, 25.), 'beyond 0.25 of r200': (S['x'] > .25, .25, 9, 1, 25.), 'beyond 0.55 of r200': (S['x'] > .55, .55, 9, 1, 25.), 'tracers within 2.5 r200 only': (al, 0, 9, 0, 25.), 'all tracers': (al, 0, 9, 2, 25.), '15 km/s of error, the sky really has 25': (al, 0, 9, 1, 15.), '40 km/s of error, the sky really has 25': (al, 0, 9, 1, 40.)}
ME = np.arange(9., 11.11, .3); cl = lambda m, x: (np.digitize(m, ME) - 1) * 10 + np.digitize(x, XE)
if __name__ == '__main__' and sys.argv[1] in BOX:
    bx = sys.argv[1]; PP = {(a, e): curves(T0[a, 0], e) for a, e in {(r[3], r[4]) for r in ROWL.values()}}; near = {}; P0 = pairs(bx); P1 = pairs(bx, 1000.); out = {}; rs = {o: raw(o) for o in ('main', 'round', 'radial')}
    for n, (k, lo_, hi_, a, e) in ROWL.items():
        p = P1 if '1,000' in n else P0; p = p[(p[:, 1] > lo_) & (p[:, 1] < hi_)]; hid = np.unique(p[:, 0], return_inverse=True)[1]; real = pick(S['mb'], S['x'], S['dv']) & k; m, x = S['mb'], S['x']
        for orb in rs:
            for q in (0, 1):
                rg = np.random.default_rng(5); v = []
                for s in range(6):
                    hw = rg.poisson(1, hid.max() + 1)[hid]; dv = plant(p, q, rs[orb], rg) + 25 * rg.normal(size=len(p)); o = []
                    for lo, hi in GR: a_ = np.flatnonzero(pick(p[:, 0], p[:, 1], dv, lo, hi) & (hw > 0)); b = real & (m >= lo) & (m < hi); c, r = cl(p[a_, 0], p[a_, 1]), cl(m[b], x[b]); G = [g for g in np.unique(r) if (c == g).any()]; j = np.concatenate([rg.choice(a_[c == g], max(int((r == g).sum() * min(1, 1200 / len(r))), 1), p=hw[a_[c == g]] / hw[a_[c == g]].sum()) for g in G]); o.append(np.log(level(PP[a, e], p[j, 0], p[j, 1], dv[j])[0]))
                    v.append(o)
                out[f'{n}|{orb}|{q}'] = np.r_[np.mean(v, 0), np.std(v, 0)]
    np.savez(O / f'like_{bx}.npz', **out); print(bx, 'done')
if __name__ == '__main__' and sys.argv[1] == 'sum':
    Z = [np.load(O / f'like_{b}.npz') for b in BOX]
    for f in range(2):
        W = []; print(f'[{FT[f]}] levels for hosts ' + ', '.join(f'{a:g}-{b:g}' for a, b in GR) + '; no kick should read / full kick should read / the sky reads')
        for n, (k, lo_, hi_, a, e) in ROWL.items():
            M = [np.mean([z[f'{n}|main|{q}'][:3] for z in Z], 0) for q in (0, 1)]; D = np.array([z[f'{n}|{o}|{q}'][:3] - M[q] for z in Z for o in ('main', 'round', 'radial') for q in (0, 1)]); C = D.T @ D / len(D) + np.diag(np.mean([z[f'{n}|main|{q}'][3:]**2 for z in Z for q in (0, 1)], 0) / 3) + .06**2; y, er = grade(curves(T0[a, f], e), S, k, n=12); t, s, c0, c1 = share(y, er, (*M, C)); W.append(word(t, s)); print(f'  {n}: ' + ' '.join(f'{v:.2f}' for v in np.exp(M[0])) + ' / ' + ' '.join(f'{v:.2f}' for v in np.exp(M[1])) + ' / ' + ' '.join(f'{v:.2f}' for v in np.exp(y)) + f'; t {t:+.2f} +- {s:.2f}, full kick {word(t, s)} ({(1 - t) / s:.1f} errors); fit of no kick {c0:.1f}, full {c1:.1f} for 3', flush=True)
        print('  words:', ', '.join(f'{w} {W.count(w)}' for w in dict.fromkeys(W)))
if __name__ == '__main__' and sys.argv[1] == 'faster':
    bx = sys.argv[2]; P = curves(T0[1, 0]); p = pairs(bx); hid = np.unique(p[:, 0], return_inverse=True)[1]; real = pick(S['mb'], S['x'], S['dv']); m, x = S['mb'], S['x']; out = {}
    for orb, qs in (('main', (0, 1, 2, 3)), ('v200', (1, 2, 3)), ('v300', (1, 2, 3))):
        rw = raw(orb)
        for q in qs:
            rg = np.random.default_rng(5); v = []
            for s in range(8):
                hw = rg.poisson(1, hid.max() + 1)[hid]; dv = plant(p, q, rw, rg) + 25 * rg.normal(size=len(p)); o = []
                for lo, hi in GR: a_ = np.flatnonzero(pick(p[:, 0], p[:, 1], dv, lo, hi) & (hw > 0)); b = real & (m >= lo) & (m < hi); c, r = cl(p[a_, 0], p[a_, 1]), cl(m[b], x[b]); G = [g for g in np.unique(r) if (c == g).any()]; j = np.concatenate([rg.choice(a_[c == g], max(int((r == g).sum() * min(1, 1200 / len(r))), 1), p=hw[a_[c == g]] / hw[a_[c == g]].sum()) for g in G]); o.append(np.log(level(P, p[j, 0], p[j, 1], dv[j])[0]))
                v.append(o)
            out[f'{orb}|{q}'] = np.r_[np.mean(v, 0), np.std(v, 0)]
    np.savez(O / f'faster_{bx}.npz', **out); print(bx, 'done')
if __name__ == '__main__' and sys.argv[1] == 'fastersum':
    Z = [np.load(O / f'faster_{b}.npz') for b in BOX]; L = [np.load(O / f'like_{b}.npz') for b in BOX]; M = {q: np.mean([z[f'main|{o}|{q}'][:3] for z in L for o in ('main',)], 0) for q in (0, 1)}; D = np.array([z[f'main|{o}|{q}'][:3] - M[q] for z in L for o in ('main', 'round', 'radial') for q in (0, 1)]); C = D.T @ D / len(D) + np.diag(np.mean([z[f'main|main|{q}'][3:]**2 for z in L for q in (0, 1)], 0) / 3) + .06**2
    y, er = grade(curves(T0[1, 0]), S, n=20); n0 = np.mean([z['main|0'][:3] for z in Z], 0); print('[canonical] the sky reads ' + ' '.join(f'{v:.2f}' for v in np.exp(y)) + '; no kick should read ' + ' '.join(f'{v:.2f}' for v in np.exp(n0)))
    z2 = np.load(O / 'second_sky.npz'); y2 = grade(curves(T0[1, 0]), dict(mb=z2['m'], x=z2['x'], dv=z2['dv'], i=z2['h'])); print('  the second program\'s list reads ' + ' '.join(f'{v:.2f}' for v in np.exp(y2)))
    for orb, vk in (('main', 150), ('v200', 200), ('v300', 300)):
        for q, k in ((1, 'full kick'), (2, 'own zone, largest'), (3, 'own zone, three quarters largest')):
            b = np.mean([z[f'{orb}|{q}'][:3] for z in Z], 0); d = b - n0; t, s, c0, c1 = share(y, er, (n0, b, C)); print(f'  {vk} km/s, {k}: should read ' + ' '.join(f'{v:.2f}' for v in np.exp(b)) + f'; chi-square {c1:.1f} for 3 (no kick {c0:.1f})' + (f'; share felt {t:+.2f} +- {s:.2f}, {(1 - t) / s:.1f} errors below full; second list {(t2 := share(y2, er, (n0, b, C))[0]):+.2f}, {(1 - t2) / s:.1f}' if q == 1 else ''), flush=True)
