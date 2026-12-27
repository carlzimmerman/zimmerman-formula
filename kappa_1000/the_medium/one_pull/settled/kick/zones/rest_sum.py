"""Grades LINE_SWITCH.md from the stored runs of rest_one.py and rest_two.py. python3 rest_sum.py
Z1 share of a cluster with the law on; Z2 pull at the half-light radius; Z3 line width of the 52 discs in clusters with hot gas (discs.py: same discs, same place(), same width)"""
import pathlib, sys
import numpy as np
H = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(H)); sys.argv = ['discs.py', 'none']
import discs as D
O, KZ, A0 = D.O, D.KZ, D.A0; X = np.array([10., 10.5, 11., 11.5]); RE = {10.: 2.5, 10.5: 3.5, 11.: 6.5, 11.5: 12.5}
READ, ERR = .0007, .0216      # discs.out: the 52 discs as read, error with 0.02 for distances and stripped gas
ROWS = ['tau20', 'tau2', 'tau02', 'at once', 'kick 200', 'kick 350', 'cluster 14', 'cluster 14.5', 'slow', 'fast', 'all back', 'none back', 'finer', 'tau20 finer']; NAME = {'tau20': '20 Myr', 'tau2': '2 Myr', 'tau02': '0.2 Myr'}
word = lambda e: 'PASS' if e <= 2 else 'STRAINED' if e <= 3 else 'FAIL'; one = lambda s: 'SAFE' if s < .4 else 'STRAINED' if s <= .64 else 'NOT SAFE'
def table(f, n):
    """discs.by_run with the runs' own numbers handed in: beyond 30 kpc as at 30, below 10^10 Msun as at 10^10"""
    a = A0[f] / O.A0C; o = np.zeros((len(O.LS), len(O.LH))); d = {}
    for x in X: R0, y0 = zip(*sorted([(np.log(RE[x]), n[x][0]), (np.log(10.), n[x][1]), (np.log(20.), n[x][2]), (np.log(30.), n[x][3])])); d[x] = R0, y0
    for i, s in enumerate(O.LS):
        for j, h in enumerate(O.LH): R, wt, y = O.curve(s, h); lm = np.clip(np.log10(10**s + 1.33 * 10**h), 10, 11.5); k = min(np.searchsorted(X, lm, 'right') - 1, 2); u = (lm - X[k]) / .5; e = (1 - u) * np.interp(np.log(R), *d[X[k]]) + u * np.interp(np.log(R), *d[X[k + 1]]); V = np.sqrt((y / 2 + np.sqrt(y * y / 4 + a * y)) * O.AK * R); o[i, j] = np.log10(O.width(R, wt, V * 10**(e / 2), .2) / O.width(R, wt, V, .2))
    return o
if __name__ == '__main__':
    for f in A0:
        Q = O.ready(f); I = [D.place(q)[0] < 1 for q in Q]; keep = {}
        print(f'== {f}. {sum(i.sum() for i in I)} disc entries inside clusters with hot gas, read {READ:+.4f} +- {ERR}')
        for w in ROWS:
            for p in (1, 2):
                z = {x: KZ / f'rest{p}_{f}_{w.replace(" ", "_")}_{x:g}.npz' for x in X}
                if not all(y.exists() for y in z.values()):
                    if not (p == 2 and w == 'tau20 finer'): print(f'   {NAME.get(w, w):12s} program {p}: not all there yet')
                    continue
                n = {x: np.load(y)['n'] for x, y in z.items()}; s = .44 * max(v[0] for v in n.values()); m = np.mean([n[x][1:] for x in (10.5, 11., 11.5)], 0); e2 = abs(m[0] - .005) / .03; v = np.concatenate([D.on(table(f, {x: n[x][1:] for x in X}), q)[i] for q, i in zip(Q, I)]).mean(); e3, eh = abs(READ - .75 * v) / ERR, abs(READ - .5 * v) / ERR; keep[w, p] = one(s), word(e2), word(e3), word(eh), m
                print(f'   {NAME.get(w, w):12s} program {p}: Z1 {s:.3f} {one(s):8s} | Z2 {m[0]:+.3f} dex, {e2:.1f} errors {word(e2):8s} | Z3 three in four {.75 * v:+.3f}, {e3:.1f} errors {word(e3):8s}; one in two {.5 * v:+.3f}, {eh:.1f} {word(eh):8s} | at 10, 20, 30 kpc ' + ' '.join(f'{y:+.3f}' for y in m[1:]) + '   | 10^10 Msun ' + ' '.join(f'{y:+.3f}' for y in n[10.][1:]), flush=True)
        if ('at once', 1) in keep and ('at once', 2) in keep:
            a, b = keep['at once', 1], keep['at once', 2]; d = np.abs(a[4] - b[4]); print(f'   the two programs at once, apart by ' + ' '.join(f'{y:.3f}' for y in d) + f' dex at the half-light radius, 10, 20, 30 kpc (allowed 0.05, then 0.10): {"AGREE" if d[0] <= .05 and d[1:].max() <= .1 else "DO NOT AGREE"}; words {a[:3]} and {b[:3]}')
