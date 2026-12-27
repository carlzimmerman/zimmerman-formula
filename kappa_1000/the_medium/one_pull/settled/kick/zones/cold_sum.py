"""Grades LINE_BACK.md from the stored runs of cold_one.py and cold_two.py with rest_sum.py's own lines, discs and widths. python3 cold_sum.py"""
import numpy as np
import rest_sum as S
KZ, X, D = S.KZ, S.X, S.D; ROWS = ['at once', 'tau20', 'simple', 'no kick', 'no spin', 'cluster 14', 'cluster 14.5', 'near', 'fast', 'finer', 'stay']
NAME = {'tau20': '20 Myr', 'simple': 'lit: no pull', 'near': 'from 3.5 Mpc', 'fast': '600 km/s', 'stay': 'long stay'}
def verdict(k):
    """words of both programs, at one row: (Z1, Z2, Z3) each"""
    a, b = k
    if a[2] == b[2] == 'FAIL': return 'DOES NOT COME BACK'
    if all(y == ('SAFE', 'PASS', 'PASS') for y in (a, b)): return 'COMES BACK'
    return 'STRAINED' if a == b else 'CANNOT TELL'
for f in S.A0:
    Q = S.O.ready(f); I = [D.place(q)[0] < 1 for q in Q]; g = np.load(KZ / f'gal_{f}.npz'); never = {x: np.array([np.interp(r, g['r'], g[f'{x:g} 0'][1]) for r in (10, 30, 100)]) / 10**x for x in X}
    print(f'== {f}. {sum(i.sum() for i in I)} disc entries inside clusters with hot gas, read {S.READ:+.4f} +- {S.ERR}')
    for w in ROWS:
        words, half, pulls = [], [], []
        for p in (1, 2):
            z = {x: KZ / f'cold{p}_{f}_{w.replace(" ", "_")}_{x:g}.npz' for x in X}; miss = [x for x in X if not z[x].exists()]
            if miss: print(f'   {NAME.get(w, w):13s} program {p}: not there yet: {miss}'); continue
            n = {x: np.load(z[x])['n'] for x in X}; c = {x: np.load(z[x])['cold'] / never[x] for x in X}; s = .44 * max(v[0] for v in n.values()); m = np.mean([n[x][1:] for x in (10.5, 11., 11.5)], 0); e2 = abs(m[0] - .005) / .03; v = np.concatenate([D.on(S.table(f, {x: n[x][1:] for x in X}), q)[i] for q, i in zip(Q, I)]).mean(); e3, eh = abs(S.READ - .75 * v) / S.ERR, abs(S.READ - .5 * v) / S.ERR; words.append((S.one(s), S.word(e2), S.word(e3))); half.append((S.one(s), S.word(e2), S.word(eh))); pulls.append(m)
            k = {x: n[x][1:] for x in X}; k[10.] = np.load(KZ / f'rest{p}_{f}_all_back_10.npz')['n'][1:]; u = .75 * np.concatenate([D.on(S.table(f, k), q)[i] for q, i in zip(Q, I)]).mean(); eu = abs(S.READ - u) / S.ERR      # the smallest galaxy, where known answers missed, given all its cold matter back
            print(f'   {NAME.get(w, w):13s} program {p}: Z1 {s:.3f} {S.one(s):8s} | Z2 {m[0]:+.3f} dex, {e2:.1f} errors {S.word(e2):8s} | Z3 three in four {.75 * v:+.3f}, {e3:.1f} errors {S.word(e3):8s}; one in two {.5 * v:+.3f}, {eh:.1f} {S.word(eh):8s} | at 10, 20, 30 kpc ' + ' '.join(f'{y:+.3f}' for y in m[1:]) + ' | share of never-had-the-law back inside 30 kpc ' + ' '.join(f'{c[x][1]:.2f}' for x in X) + ', 100 kpc ' + ' '.join(f'{c[x][2]:.2f}' for x in X) + f' | Z3 if 10^10 Msun had all of it back {u:+.3f}, {eu:.1f} errors {S.word(eu)}', flush=True)
        if len(words) == 2:
            d = np.abs(pulls[0] - pulls[1]); far = d[0] > .05 or d[1:].max() > .1; print(f'   {"":13s} -> {"CANNOT TELL (pulls too far apart)" if far else verdict(words)}; one in two: {verdict(half)}; programs apart by ' + ' '.join(f'{y:.3f}' for y in d), flush=True)
