"""Grades LINE_TRAVEL.md. python3 travel_sum.py measured | sum | scan
measured: number T, the measured groups and clusters of ../../clusters/clusters.py with the switch read from each one's own measured matter. sum: all five numbers from the stored runs. scan: every mark, no vote."""
import pathlib, sys
import numpy as np
H = pathlib.Path(__file__).resolve().parent; sys.path[:0] = [str(H), str(H.parent), str(H.parent.parent / 'clusters')]; mine = sys.argv[1:]; sys.argv = ['x', 'none']
import clusters as K
OUT = H.parents[6] / '_external_data' / 'kick_zones' / 'travel'; G = K.G; X = (10., 10.5, 11., 11.5)
MARKS = {'main': (12., 12.3, 0, 0), 'all matter': (12.75, 13.25, 1, 0), 'mark half': (11.7, 12., 0, 0), 'mark twice': (12.3, 12.6, 0, 0), 'sharp': (12.1, 12.2, 0, 0), 'together': (12., 12.3, 0, 1)}
NAME = {'main': 'main', 'all matter': 'all matter read', 'sharp': 'sharper step', 'together': 'switched together', 'bare': 'own gas stripped'}
def share(r, m, lo, hi):
    a = np.gradient(np.log(m), np.log(r)); y = np.clip((np.log10(m / np.maximum(1 - a / 3, .03)**2) - lo) / (hi - lo), 0, 1); return 1 - y * y * (3 - 2 * y)
def pull(gb, gc, h, a0, one): c, a = (h, a0 * h) if one else (np.minimum(1, 2 * h), a0 * np.maximum(2 * h - 1, 0)); y = gb + (1 - c) * gc; return y / 2 + np.sqrt(y * y / 4 + a * y)
def measured(f, lo, hi, what=0, one=0):
    a0 = K.A0[f]; L, L2 = (K.Lumps(f, 'usual', 300, z) for z in (0., .2)); D = {k: [] for k in ('gas outer', 'gas inner', 'light outer', 'light inner')}; lit = []
    for t in K.gas().values(): r, Mb = t['r'], t['Mb']; x = L.match(r[5], Mb[5]); h = share(r, t['M'] if what else Mb, lo, hi); d = np.log(G * t['M'] / r**2 / pull(G * Mb / r**2, G * L.mass(x, r, 1) / r**2, h, a0, one)); D['gas outer'].append(d[3:].mean()); D['gas inner'].append(d[:3].mean()); lit.append(h.max())
    for t in K.light().values():
        if t['R'] < 599: continue
        r, Mb = t['r'], t['Mb']; x = L2.match(r[3], Mb[3]); h = share(r, t['g'] * r**2 / G if what else Mb, lo, hi); d = np.log(t['g'] / pull(G * Mb / r**2, G * L2.mass(x, r, 1) / r**2, h, a0, one)); D['light outer'].append(d[2:].mean()); D['light inner'].append(d[:2].mean()); lit.append(h.max())
    o = {k: K.level(d, K.COM[k.split()[1]]) for k, d in D.items()}; gl = []
    for way in ('ordinary', 'total'):
        d = []
        for t in K.groups().values(): r, Mb = t['r'], t['Mb']; x = L.match(r[1], Mb[1]) if way == 'ordinary' else L.match(r[1], t['M'][1], True); h = share(r, t['M'] if what else Mb, lo, hi); d.append(np.log(G * t['M'] / r**2 / pull(G * Mb / r**2, G * L.mass(x, r, 1) / r**2, h, a0, one))); gl.append(h[0])
        d = np.array(d); o[f'groups R2500, by {way}'] = K.level(d[:, 0], K.COM['group']); o[f'groups R500, by {way}'] = K.level(d[:, 1], K.COM['group'])
    return o, max(lit), sum(np.array(gl[:20]) > .01)
word = lambda e: 'PASS' if e <= 2 else 'STRAINED' if e <= 3 else 'FAIL'; safe = lambda s: 'SAFE' if s < .4 else 'STRAINED' if s <= .64 else 'NOT SAFE'; hard = lambda p: 'PASS' if p < .3 else 'STRAINED' if p <= 3 else 'FAIL'
def verdict(T, Z1, Z2, Z3, P):
    if T == 'NOT CURED' or Z1 == 'NOT SAFE': return 'IT BREAKS THE CLUSTERS'
    if 'FAIL' in (Z2, Z3): return 'THE ZONE IS TOO SMALL'
    if P == 'FAIL': return 'TRAVELS, BUT ITS EDGE PUSHES TOO HARD'
    return 'IT WORKS' if (T, Z1, Z2, Z3, P) == ('CURED', 'SAFE', 'PASS', 'PASS', 'PASS') else 'STRAINED'
if __name__ == '__main__' and mine[0] == 'measured':
    for f in K.A0:
        for w, m in MARKS.items(): o, lit, n = measured(f, *m); print(f'[{f}] {NAME.get(w, w)}: {K.line(o)}; law on at most {lit:.2f} in any cluster at the radii used, on at all in {n} of 20 groups at R2500', flush=True)
if __name__ == '__main__' and mine[0] in ('sum', 'scan'):
    import rest_sum as S; D = S.D
    rows = ['main', 'all matter', 'mark half', 'mark twice', 'sharp', 'together', 'cluster 14', 'cluster 14.5', 'no cold', 'all cold', 'bare', 'finer'] if mine[0] == 'sum' else [f'scan {v:g}' for v in np.arange(8, 13.6, .5)]
    for f in K.A0:
        Q = D.O.ready(f); I = [D.place(q)[0] < 1 for q in Q]; print(f'== {f}. {sum(i.sum() for i in I)} disc entries inside clusters with hot gas, read {S.READ:+.4f} +- {S.ERR}; stills 2,000 to 1,000 kpc from the centre')
        z3 = lambda n: float(np.concatenate([D.on(S.table(f, n), q)[i] for q, i in zip(Q, I)]).mean())
        for w in rows:
            v = float(w.split()[1]) if mine[0] == 'scan' else 0; mk = (v - .15, v + .15) if v else MARKS.get(w, MARKS['main']); T, worst, gr = K.word(measured(f, *mk)[0]); ws, wh, keep = [], [], []
            for p in ('one', 'two'):
                z = {x: OUT / f'{p}_{f}_{w.replace(" ", "_")}_{x:g}.npz' for x in X}
                if not all(y.exists() for y in z.values()): print(f'   {NAME.get(w, w):17s} program {p}: not all there yet'); continue
                z = {x: np.load(y) for x, y in z.items()}; s = .44 * max(q['n'][0] for q in z.values()); m = np.mean([z[x]['n'][1:] for x in X[1:]], 0); e2 = abs(m[0] - .005) / .03; a = z3({x: z[x]['n'][1:] for x in X}); b = z3({x: z[x]['pushed'] for x in X}); e3, eh = [abs(S.READ - k * a) / S.ERR for k in (.75, .5)]; P = float(np.mean([z[x]['depth'] for x in X[1:]])); all_ = np.array([z[x]['depth'] for x in X]); W = T, safe(s), word(e2), word(e3), hard(P); ws.append(verdict(*W)); wh.append(verdict(*W[:3], word(eh), W[4])); keep.append(m)
                print(f'   {NAME.get(w, w):17s} program {p}: T {T:9s} | Z1 {s:.4f} {W[1]:8s} | Z2 {m[0]:+.3f} dex, {e2:.1f} errors {W[2]:8s} | Z3 {.75 * a:+.3f}, {e3:.1f} errors {W[3]:8s}; one in two {.5 * a:+.3f}, {eh:.1f} {word(eh):8s}; with the push {.75 * b:+.3f} | P {P:.2f} ({all_.min():.1f} to {all_.max():.1f}) {W[4]:8s} | at 10, 20, 30 kpc ' + ' '.join(f'{y:+.3f}' for y in m[1:]) + ' | 10^10 Msun ' + ' '.join(f'{y:+.3f}' for y in z[10.]['n'][1:]) + ' | zone at the side at 1,500 kpc ' + ' '.join(f'{z[x]["reach"][4][1]:.0f}' for x in X), flush=True)
            if len(ws) == 2: d = np.abs(keep[0] - keep[1]); tell = lambda y: 'CANNOT TELL (pulls too far apart)' if d[0] > .05 or d[1:].max() > .1 else y[0] if y[0] == y[1] else 'CANNOT TELL'; print(f'   {"":17s} -> {tell(ws)}; one in two: {tell(wh)}; pulls apart by ' + ' '.join(f'{y:.3f}' for y in d), flush=True)
