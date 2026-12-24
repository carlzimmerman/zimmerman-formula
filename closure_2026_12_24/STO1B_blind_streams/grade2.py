"""STO1B, STO2's words. python3 -B grade2.py -> grade2.out"""
import os, re, statistics as st, sys
import numpy as np
import grade as T, score, groups
from model import A0, EXT, OLD, KIND
EE = score.EE; out = open('grade2.out', 'w')
def say(x=''): print(x); out.write(x + '\n')
def gal12(v, m, f):
    fs = [os.path.join(OLD, 'gal_xboth0.txt' if v == 'old_both0' else 'gal_vote.txt')] if v.startswith('old_') else [os.path.join(EXT, f'gal_{v}{x}_{m}.txt') for x in ('', 'b')]; r = {}
    for fn in fs:
        if os.path.exists(fn):
            for s in open(fn):
                _, a, b, i, o = s.rstrip('\n').split('|')
                if (a, b) == (f, m): r[int(i)] = dict(re.findall(r'(\S+?)=(\S+)', o)) if o.startswith('RUN') else None
    return dict(sorted(r.items()))
def grp7(v, f): return {e: (groups.miss(v, 1, f, e)[0], groups.miss(v, 2, f, e)[0]) for e in EE if groups.have(v, f, e)}
def fullword(G, v, f, c, g):
    w = score.word14(v, f, c); bad = [m + ' Msun' for m in T.MASS if not (T.on(G[m]) >= 10 and T.on({i: d for i, d in G[m].items() if i < 6}) >= 5)] + ([] if w == 'FITS' else ['clusters ' + w])
    if not (T.agree(*g[.4]) and any(T.agree(*x) for e, x in g.items() if e != .4)): bad += ['groups']
    a, b = g[.4]; weak = ', WEAK' if abs(a - b) > .3 or abs(a + b) / 2 > .1 else ''
    if not bad: return 'ONE LAW CARRIES ALL THREE SIZES' + weak
    return (f'ALL BUT ONE: {bad[0]}' if len(bad) == 1 and (bad[0] in ('3e11 Msun', 'groups') or bad[0].startswith('clusters CANNOT')) else 'FAILS: ' + ', '.join(bad)) + weak
for f in A0:
    say(f'==== {f} ====')
    for v in ('s2', 's2_choice1', 'old_both0', 'old_vote'):
        G = {m: gal12(v, m, f) for m in T.MASS}; c = score.hist(v, f); g = grp7(v, f)
        for m in T.MASS:
            d = {i: x for i, x in G[m].items() if x}
            if d:
                w = max(d.values(), key=lambda x: abs(float(x['worst']))); med = st.median(abs(float(x['worst'])) for x in d.values())
                say(f"{v:10s} {m:>4s}: {T.on(G[m])} of {len(G[m])} | worst {float(w['worst']):+.4f} at {w['at']} kpc (R {w['R']}), middle size {med:.4f}" + (f" WITH ROOM {'yes' if T.on(G[m]) == 12 and med <= .06 else 'no'}" if m == '3e11' and len(d) == 12 else '') + ' | ' + ' '.join(f"{i}: {float(x['worst']):+.3f}" for i, x in d.items()) + (' | moving inside .1 .25 .5 1 2 R, median ' + ' '.join(f'{q:.2f}' for q in np.median([[float(y) for y in x['mov'].split(',')] for x in d.values()], 0)) if 'mov' in w else ''))
        if c: say(f'{v:10s} clusters {score.word14(v, f, c)} | ' + ' | '.join(f'{e}: C100 {a[0]:+.2f} (X-COP {a[1]:+.2f}, CLASH {a[2]:+.2f}) C300 {b[0]:+.2f}' for e, (a, b) in c.items()))
        z = score.four(v, f, c) if c else {}
        if z: say(f'{v:10s} four more: ' + '; '.join(f"{e} {'as well' if x[0] else 'MISSES'} {', '.join(x[2])}" for e, x in z.items()))
        if g: say(f'{v:10s} groups ' + ' | '.join(f"{e}: {a:+.3f} {b:+.3f} apart {abs(a - b):.3f} middle {(a + b) / 2:+.3f} {'AGREE' if T.agree(a, b) else 'MISS'}" for e, (a, b) in g.items()))
        t = {m: {i: x for i, x in G[m].items() if i in T.HI[m]} for m in T.MASS}
        if all(len(x) == 4 for x in t.values()) and all(e in c for e in T.CE) and all(e in g for e in T.GE): say(f"THIRD {f} {v}: {T.word({m: T.on(t[m]) for m in t}, {e: c[e] for e in T.CE}, {e: g[e] for e in T.GE})}")
        if all(len(x) == 12 for x in G.values()) and len(c) == 7 and len(g) >= 2: say(f'FULL  {f} {v}: {fullword(G, v, f, c, g)}')
    base = {m: gal12('s2', m, f) for m in T.MASS}; bn = {m: T.on({i: x for i, x in base[m].items() if i in T.HI[m]}) for m in T.MASS}
    for r in ('seed2', 'half', 'q30', 'q60', 'wb800', 'wb1000', 'twelfth', 'third'):
        v = 's2_' + r; G = gal12(v, '3e11', f); c = score.hist(v, f); g = grp7(v, f)
        if len(G) == 4 and len(c) == 3 and len(g) == 2: say(f"ROW {r:7s} 3e11 {T.on(G)} of 4: " + ' '.join(f"{float(x['worst']):+.3f}" for x in G.values()) + f' | clusters {score.word(c)} ' + ' '.join(f'{e}: {a[0]:+.2f} {b[0]:+.2f}' for e, (a, b) in c.items()) + ' | groups ' + ' '.join(f"{e}: {a:+.3f} {b:+.3f}" for e, (a, b) in g.items()) + ' | ' + T.word({**bn, '3e11': T.on(G)}, c, g))
    for v in ('s2', 'old_both0'):
        for k in KIND:
            for e in EE:
                x = score.load(v, k, f, e)
                if x: say(f"{v} {k} {e}: free inside 300, 1000 kpc {1 - x[2][5]:.3f} {1 - x[2][6]:.3f}, breakings {x[3]['led'][3]:.0f}" + (' | calm that moves between 0 50 100 150 200 300 500 700 1000 kpc ' + ' '.join('none' if q < 0 else f'{q:.2f}' for q in x[3]['mov']) if 'mov' in x[3] else ''))
        for e in EE:
            if groups.have(v, f, e): say(f'{v} groups {e}: free inside 1200 kpc ' + ', '.join(f'{groups.miss(v, i, f, e)[4]:.3f}' for i in (1, 2)))
out.close()
