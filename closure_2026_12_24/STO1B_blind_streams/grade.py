"""STO1B: words. python3 -B grade.py -> grade.out. GWP14's word function on STO1's set of runs"""
import glob, os, re
import numpy as np
import groups, score
from model import A0, EXT, OLD, KIND
MASS = ('3e11', '1e11', '1e10', '1e9'); HI = {m: (3, 4, 5, 8) if m == '1e9' else (3, 6, 9, 10) for m in MASS}; CE, GE = (.4, .25, .6), (.4, .25)
out = None
def say(x=''): print(x); out.write(x + '\n')
def gal(v, m, f):
    fn = os.path.join(OLD, f"gal_{ {'old_both0': 'xboth0', 'old_vote': 'vote'}[v]}.txt") if v.startswith('old_') else os.path.join(EXT, f'gal_{v}_{m}.txt')
    if not os.path.exists(fn): return {}
    L = [s.rstrip('\n').split('|') for s in open(fn)]; return {int(i): dict(re.findall(r'(\S+?)=(\S+)', o)) if o.startswith('RUN') else None for _, a, b, i, o in L if (a, b) == (f, m) and int(i) in HI[m]}
on = lambda g: sum(bool(d) and d['OK'] == '1' for d in g.values())
def clus(v, f): c = score.hist(v, f); return {e: c[e] for e in CE if e in c}
def grp(v, f): return {e: (groups.miss(v, 1, f, e)[0], groups.miss(v, 2, f, e)[0]) for e in GE if groups.have(v, f, e)}
agree = lambda a, b: min(a, b) <= .1 and max(a, b) >= -.1
def word(G, c, g):
    """G: mass -> galaxies on the law of 4"""
    w = score.word(c); miss = [m + ' Msun' for m in MASS if G[m] < 3] + (['clusters ' + w] if w != 'FITS' else []) + (['groups'] if not (all(agree(*g[e]) for e in GE)) else [])
    a, b = g[.4]; weak = ', WEAK' if abs(a - b) > .3 or abs(a + b) / 2 > .1 else ''
    if not miss: return 'ONLY STREAMS NEED TOUCH' + weak
    if len(miss) == 1 and miss[0] in ('3e11 Msun', 'groups', 'clusters CANNOT TELL'): return f'ALL BUT ONE: {miss[0]}' + weak
    return 'FAILS: ' + ', '.join(miss)
sg = lambda d, k: '+nan' if not d else f'{float(d[k]):+.3f}'
if __name__ == '__main__':
    out = open('grade.out', 'w')
    for f in A0:
        say(f'==== {f} ===='); keep = {}
        for v in ('vote', 'choice1', 'old_both0', 'old_vote', 'twelfth', 'third', 'none', 'oldlaw'):
            G = {m: gal(v, m, f) for m in MASS}; n = {m: on(G[m]) for m in MASS}
            for m in MASS:
                if G[m]:
                    ds = [d for d in G[m].values() if d]; w = max(ds, key=lambda d: abs(float(d['worst'])))
                    say(f"{v:9s} {m:>4s}: {n[m]} of {len(G[m])} | worst {float(w['worst']):+.4f} at {w['at']} kpc (R {w['R']}) | by history " + ' '.join(f"{i}: {sg(d, 'worst')} (R/2 {sg(d, 'half')}, R {sg(d, 'edge')})" for i, d in G[m].items()) + ' | touches ' + ' '.join(d['soft'] for d in ds) + (' | moving inside .1 .25 .5 1 2 R ' + ' ; '.join(d['mov'] for d in ds) if 'mov' in w else ''))
            c, g = clus(v, f), grp(v, f)
            if c: say(f'{v:9s} clusters {score.word(c)} | ' + ' | '.join(f'{e}: C100 {a[0]:+.2f} (X-COP {a[1]:+.2f}, CLASH {a[2]:+.2f}) C300 {b[0]:+.2f}' for e, (a, b) in c.items()))
            if g: say(f"{v:9s} groups " + ' | '.join(f"{e}: gas alone {a:+.3f}, doubled {b:+.3f}, apart {abs(a - b):.3f}, middle {(a + b) / 2:+.3f} {'AGREE' if agree(a, b) else 'MISS'}" for e, (a, b) in g.items()))
            if v in ('vote', 'choice1', 'old_both0', 'old_vote') and len(c) == 3 and len(g) == 2 and all(len(G[m]) == 4 for m in MASS): keep[v] = (n, c, g); w = word(n, c, g); say(f"WORD {f} {v}: {w.replace('ONLY STREAMS NEED TOUCH', 'ONE LAW CARRIES ALL THREE SIZES') if v[:3] == 'old' else w}")
            if v in ('twelfth', 'third', 'none') and 'vote' in keep and G['3e11'] and G['1e9']:
                q = keep['vote']; say(f"ROW  {f} {v}: with these two masses in place the word reads {word({**q[0], '3e11': n['3e11'], '1e9': n['1e9']}, q[1], q[2])}")
        for v in ('vote', 'oldlaw'):
            for k in KIND:
                for e in CE:
                    x = score.load(v, k, f, e)
                    if x: say(f"{v} {k} {e}: calm charge that moves, between 0 50 100 150 200 300 500 700 1000 kpc: " + ' '.join('none' if q < 0 else f'{q:.2f}' for q in x[3]['mov']) + f' | free share inside 300 kpc {1 - x[2][5]:.3f}, 1000 kpc {1 - x[2][6]:.3f} | touches {x[3]["led"][2]:.0f}, passed over {int(x[3]["rest"])}, breakings {x[3]["led"][3]:.0f}')
    out.close()
