# LBL3; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""LBL3: the reading of FROZEN_CRITERIA.md.   python3 -B grade.py"""
import json, os, glob, numpy as np
from runs import R, ORB, ALONE, name
RAD = ['4/3 Re', '10', '30', '100', '300']
def load(n):
    f = os.path.join(R, n + '.json'); return json.load(open(f)) if os.path.exists(f) else None
def late(j, k='all'): return np.mean([o[k] for o in j['out'] if o['t'] > 4.55], 0)
def num(s, g, o, n=10000, d=1, extra='', base=None):
    a = load(name(s, g, o, n, d, extra)); b = load(name(base or s, g, 'alone', n, d, '' if extra.startswith('sab') else extra))
    if a is None or b is None: return None
    L = np.log10(late(a) / late(b)); q = [o_ for o_ in a['out'] if o_['t'] > 4.55]
    return dict(L=L, sh=late(a, 'share'), dens=np.mean([z['dens'] for z in q]), s0=np.mean([z['s_below'] for z in q]), noway=np.mean([z['noway'] for z in q]), rmin=a['rmin'], star=np.log10(late(a, 'stars')[0] / late(b, 'stars')[0]), sc=np.std(np.log10([z['all'][0] for z in q])), sec=a['sec'], a=a, b=b)
def line(t, r):
    if r is None: print('%-34s not there' % t); return
    print('%-34s %+.4f  (10: %+.3f  30: %+.3f  100: %+.3f  300: %+.3f)  G %.3f C %.3f X %.3f  densest %5.1f kpc  s<y0 %.3f  no way down %.3f  nearest %.0f  stars alone %+.3f  %4.0f s' % (t, *r['L'], *r['sh'], r['dens'], r['s0'], r['noway'], r['rmin'], r['star'], r['sec']))
def inside(x): return -.035 <= x <= .045
if __name__ == '__main__':
    for s in ('way', 'off', 'reach'):
        print('==== setting', s); v = {}
        for g, o in ORB:
            r = [num(s, g, o, d=d) for d in (1, 2)]
            for d in (1, 2):
                if r[d - 1] is not None or d == 1: line('%s %s draw %d' % (g, o, d), r[d - 1])
            x = [z['L'][0] for z in r if z is not None]
            if x: v[g, o] = x
        if len(v) == 4:
            m = {k: np.mean(x) for k, x in v.items()}; out = [k for k in m if not inside(m[k])]; split = [k for k, x in v.items() if len({inside(z) for z in x}) > 1]
            print('  mean of draws:', '  '.join('%s %s %+.4f' % (*k, m[k]) for k in m), ' mean of four %+.4f' % np.mean(list(m.values()))); print('  WORD', 'INSIDE' if not out else 'OUTSIDE: ' + ', '.join(' '.join(k) for k in out), '' if not split else ' ; draws on two sides of a line: ' + ', '.join(' '.join(k) for k in split))
    print('==== alone, over the start')
    for f in sorted(glob.glob(os.path.join(R, '*_alone_*.json'))):
        j = json.load(open(f)); a = np.array([o['all'][0] for o in j['out']]); L = np.log10(a / a[0]); m = np.array(j['out'][-1]['mom']) / (np.sum(j['out'][0]['all'][4])); print('%-34s largest %.4f  late %+.4f ; whole moves with %.3f km/s at the end' % (os.path.basename(f)[:-5], abs(L).max(), np.log10(late(j)[0] / a[0]), np.linalg.norm(m)))
    print('==== no meetings')
    for g, o in ORB: line('%s %s' % (g, o), num('nomeet', g, o))
    print('==== sabotage')
    for k in (1, 2):
        for s in ('way', 'off'): line('s%d, %s, 1e11 o1000_150' % (k, s), num(s, '1e11', 'o1000_150', extra='sab%d' % k))
    print('==== resolution')
    for s in ('way', 'off'):
        for g, o in ORB:
            b = num(s, g, o)
            for t, kw in (('20,000 bits', dict(n=20000)), ('half cubes', dict(extra='half'))):
                r = num(s, g, o, base='off', **kw)
                if r is not None and b is not None: line('%s %s %s %s' % (s, g, o, t), r); x, y = b['L'][0], r['L'][0]; print('      %+.4f -> %+.4f  moved %+.4f %s' % (x, y, y - x, 'NOT SETTLED' if abs(y - x) > .02 or inside(x) != inside(y) else 'settled'))
