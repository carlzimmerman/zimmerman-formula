"""KNP1B second stage: counts and words. python3 -B stage2.py -> stage2.out. Clusters and groups are graded by GWP14B's own functions (score.py, groups.py)."""
import os, re
import score, groups, grid
from model import A0
E = grid.EXT; HIS = {'3e11': (3, 6, 9, 10), '1e9': (3, 4, 5, 8)}; out = open(os.path.join(score.HERE, 'stage2.out'), 'w')
def say(x=''): print(x); out.write(x + '\n')
def gal(fn, f, m):
    R = {}
    for l in open(fn) if os.path.exists(fn) else []:
        t, g, mm, i, o = l.rstrip('\n').split('|')
        if g == f and mm == m and int(i) in HIS[m]: R[int(i)] = dict(re.findall(r'(\S+?)=(\S+)', o)) if o.startswith('RUN') else None
    return R
held = lambda R: sum(bool(d) and d['OK'] == '1' for d in R.values())
g3 = lambda R, k: ' '.join(f'{float(R[i][k]):+.3f}' if R[i] else 'STOP' for i in sorted(R))
def galline(name, R): return f"  {name}: {held(R)} of {len(R)} {'holds' if held(R) >= 3 else 'does not hold'} | worst {g3(R, 'worst')} | at kpc " + ' '.join(R[i]['at'] if R[i] else '-' for i in sorted(R)) + f" | R/2 {g3(R, 'half')} | R {g3(R, 'edge')} | calm share inside R " + ' '.join(R[i]['calm'] if R[i] else '-' for i in sorted(R)) + ' | meetings ' + ' '.join(R[i]['soft'] if R[i] else '-' for i in sorted(R))
W = {'vote': 'the law on record (GWP14B\'s stored vote)', 'ctrl': 'ordinary halos', 'q1': 'q = 1', 'q45': 'q = 0.45', 'q1s2': 'q = 1, seed 2', 'q45s2': 'q = 0.45, seed 2'}
def galfile(v, b=''): return os.path.join(grid.OLD, 'gal_xboth0.txt' if b else 'gal_vote.txt') if v == 'vote' else os.path.join(E, f'gal_{v}{b}.txt')
if __name__ == '__main__':
    KP = (50., 100., 200., 300., 500., 1000.)
    for f in A0:
        say(f'\n==== {f} ====')
        for v in ('vote', 'q1', 'q45', 'q1s2', 'q45s2'):
            say(f'\n{W[v]}'); G = {m: gal(galfile(v), f, m) for m in HIS}
            for m in HIS: say(galline(f'{m} Msun, histories {HIS[m]}', G[m]))
            B = gal(galfile(v, '_B'), f, '3e11')
            if B: say(galline('beside: 3e11 Msun, set B', B))
            ga = {}
            for e in (.4, .25):
                a, b = groups.miss(v, 1, f, e), groups.miss(v, 2, f, e); lo, hi = sorted((a[0], b[0])); mid = (a[0] + b[0]) / 2; ga[e] = lo <= .1 and hi >= -.1
                wk = abs(a[0] - b[0]) > .3 or abs(mid) > .1; weak = wk if e == .4 else weak
                say(f"  groups at {e}: gas alone {a[0]:+.3f}, doubled {b[0]:+.3f}: {'AGREE' if ga[e] else 'MISS'}; middle {mid:+.3f}, apart {hi - lo:.3f} | free share of all turned {a[5]:.2f} {b[5]:.2f}")
            c = {e: x for e, x in score.hist(v, f).items() if e in (.4, .25, .6)}; w = score.word(c); say(f'  clusters: {w} | {score.line(c)}')
            say('    free share inside 300 kpc today: ' + ' '.join(f'e {e} {k} {1 - score.load(v, k, f, e)[2][5]:.3f};' for e in (.4, .25, .6) for k in score.KIND))
            big, small, gr = held(G['3e11']) >= 3, held(G['1e9']) >= 3, all(ga.values()); miss = [n for n, x in (('3e11 Msun', big), ('1e9 Msun', small), ('groups', gr), (f'clusters {w}', w == 'FITS')) if not x]
            word = 'ALL THREE' + (', WEAK' if weak else '') if not miss else f'ALL BUT ONE: {miss[0]}' if len(miss) == 1 and miss[0] in ('3e11 Msun', 'groups', 'clusters CANNOT TELL') else 'FAILS: ' + ', '.join(miss)
            say(f"  GWP14's word on this set: {word}. Both galaxy masses hold (the page's rule for going on): {'yes' if big and small else 'no'}")
        say('\nclusters, C in errors (plus: run too light; minus: too heavy) at 50 100 200 300 500 kpc, and 1000 kpc (X-COP alone)')
        for e in (.4, .25, .6):
            for v in ('ctrl', 'vote', 'q1', 'q45', 'q1s2', 'q45s2'): say(f'  history {e:4} {W[v]:42s} ' + ' '.join(f'{score.Cany(v, f, e, r):+.2f}' for r in KP))
    out.close()
