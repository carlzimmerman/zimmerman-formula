"""PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
PA23 grades. python3 grade.py screen|vote CAND ... ; the lines and statistics are GWP14B's own (score.py, groups.py), imported unchanged."""
import glob, os, re, sys
from run import *
import score, groups
OLD = os.path.join(HERE, '..', '..', '_external_data', 'gwp14b')
def load(v, kind, foot, e):
    if v == 'REF': fn = os.path.join(OLD, f'cl_vote_{kind}_{foot}_{e}.npz')
    elif v in ('ctrl', 'COLD'): fn = os.path.join(OLD, f'cl_ctrl_{kind}_canonical_{e}.npz')
    else: fn = fcl(v, kind, foot, e)
    if not os.path.exists(fn): return None
    d = np.load(fn); f = A0['canonical'] / A0[foot] if v in ('ctrl', 'COLD') else 1.; return d['K'] * f, d['b'] * f, d['eng'][-1], d
score.load = load
groups.fn = lambda v, st, f, e: os.path.join(OLD, f'grp_vote_{st}_{f}_{e}.npz') if v == 'REF' else os.path.join(OLD, f'grp_nopush_{st}_{f}_{e}.npz') if v == 'COLD' else fgr(v, st, f, e)
OLDG = {tuple(l.split('|')[1:4]): l.split('|')[4] for l in open(os.path.join(OLD, 'gal_vote.txt')) if l.startswith('vote|')}
def gal(v, f, m, i):
    if v == 'REF': t = OLDG.get((f, m, str(i)))
    else: fn = fgal(v, f, m, i); t = open(fn).read() if os.path.exists(fn) else None
    return dict(re.findall(r'(\S+?)=(\S+)', t)) if t and 'RUN' in t else None
WARM = 1.022712 ** 2
def gline(v, f, m, hs):
    d = {i: gal(v, f, m, i) for i in hs}; d = {i: x for i, x in d.items() if x}
    return (sum(x['OK'] == '1' for x in d.values()), len(d), ' '.join(f"h{i} {float(x['worst']):+.3f}@{x['at']}" for i, x in d.items()), max((1 - float(x['calm']) for x in d.values()), default=0)) if d else None
if __name__ == '__main__':
    st, tags = sys.argv[1], sys.argv[2:]; feet = ['canonical'] if st == 'screen' else list(A0); hs = {'screen': {'3e11': (3, 9), '1e11': (9,), '1e9': (3,)}, 'vote': {m: (0, 1, 5, 7, 10, 11) for m in ('1e9', '1e10', '1e11', '3e11')}}[st]
    for f in feet:
        for v in tags:
            print(f'== {f} {v}'); allg = []
            for m, h in hs.items():
                g = gline(v, f, m, h)
                if g: allg.append(g[0] >= 5 if st == 'vote' else g[0] == g[1]); print(f'   galaxies {m}: {g[0]} of {g[1]} on the law | {g[2]} | broken share inside R at most {g[3]:.3f}')
            c = score.hist(v, f)
            if c:
                w = score.word({e: c[e] for e in (.4, .25, .6) if e in c}); z = score.four(v, f, c) if st == 'vote' else {}
                print(f'   clusters: {w} | ' + '; '.join(f'{e}: {a[0]:+.2f} ({a[1]:+.2f}, {a[2]:+.2f}) / {b[0]:+.2f}' for e, (a, b) in c.items()) + ('' if not z else ' | the three more: ' + ', '.join(f"{e} {'as well' if x[0] else 'MISSES'}" for e, x in z.items() if e != .55)))
                fr = [load(v, k, f, e)[2][5] for e in c for k in ('XCOP', 'CLASH')]; print(f'   calm share left inside 300 kpc: {min(fr):.3f} to {max(fr):.3f}')
            G = [e for e in (.4, .25) if all(os.path.exists(groups.fn(v, s, f, e)) for s in (1, 2))]
            for e in G if st == 'vote' else []:
                a, b = groups.miss(v, 1, f, e)[0], groups.miss(v, 2, f, e)[0]; lo, hi = sorted((a, b)); print(f"   groups {e}: {a:+.3f}, {b:+.3f} {'AGREE' if lo <= .1 and hi >= -.1 else 'MISS'}")
            x = gline(v, f, '3e11', (2, 4, 6, 8))
            if st == 'vote' and x: print(f'   galaxies 3e11 at histories nothing had touched: {x[0]} of {x[1]} | {x[2]} | broken {x[3]:.3f}')
            if st == 'vote': print('   galaxies hold at every mass:', len(allg) == 4 and all(allg))
