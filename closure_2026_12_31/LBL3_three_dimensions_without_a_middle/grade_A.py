# LBL3; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""LBL3: the reading of ADDENDUM_A.md.   python3 -B grade_A.py"""
import json, os, numpy as np
from runs_A import R, OLD, EDGE, FIRST, SECOND, LONG, name, snap
def load(n, r=R): f = os.path.join(r, n + '.json'); return json.load(open(f)) if os.path.exists(f) else None
def win(j, n, k='all'):
    """mean of the five outputs that end at n billion years"""
    return np.mean([o[k] for o in j['out'] if n - .45 < o['t'] < n + .05], 0)
def over(j, b, n): return np.log10(win(j, n) / win(b, n))
def inside(x): return -.035 <= x <= .045
def parts(g, f, k):
    r, s, w, b = snap(f, k); t = r > 1.5 * EDGE[g]; n = len(r); return dict(torn=t.mean(), calm=(t & (s == 1)).sum() / n, broken=(t & (s == 3)).sum() / n, other=(t & (s == 2)).sum() / n, noway=((s == 1) & ~w).sum() / n, G=(s == 1).mean(), far=(r > 300).mean())
def tries(c): return 'tries to let go: in own meetings %d done, %d failed; with the cluster\'s charge %d done, %d failed; broken: own %d, cluster\'s %d; put back: own %d, loose %d' % (c['letgo'], c['letgono'], c['c_letgo'], c['c_letgono'], c['break'], c['c_break'], c['heal'], c['c_heal1'])
if __name__ == '__main__':
    print('==== A: five billion years far out')
    for s, g, o, t in FIRST + SECOND:
        n = name(s, g, o, t); j = load(n); b = load(name(s, g, 'alone'), OLD)
        if j is None: print(n, 'not there'); continue
        L = over(j, b, 5); q = [z for z in j['out'] if z['t'] > 4.55]; sh = win(j, 5, 'share')
        print('%-4s %s %-10s %+.4f %s  (10: %+.3f  30: %+.3f  100: %+.3f  300: %+.3f)  G %.3f C %.3f X %.3f  no way down %.3f of the calm  densest %.1f kpc  nearest %.0f  %d s' % (s, g, o, L[0], 'IN ' if inside(L[0]) else 'OUT', *L[1:], *sh, np.mean([z['noway'] for z in q]), np.mean([z['dens'] for z in q]), j['rmin'], j['sec']))
        print('     by whole billions:', '  '.join('%d: %+.4f' % (k, over(j, b, k)[0]) for k in range(1, 6)), '; lowest single output %+.4f' % min(np.log10(x['all'][0] / y['all'][0]) for x, y in zip(j['out'], b['out'])))
        print('     ' + tries(j['counts']))
        for k in range(5, 51, 5):
            p = parts(g, os.path.join(R, n), k); print('     at %.1f: torn off %.3f (calm %.3f, broken %.3f, the cluster\'s %.3f), beyond 300 kpc %.3f; calm without a way down %.3f of all; calm %.3f' % (k / 10, p['torn'], p['calm'], p['broken'], p['other'], p['far'], p['noway'], p['G']))
    print('==== B: ten billion years')
    for s, g, o, t in LONG:
        n = name(s, g, o, t); j = load(n)
        if j is None: print(n, 'not there'); continue
        a = np.array([z['all'][0] for z in j['out']]); z0 = load(name(s, g, o), OLD); same = all(j['out'][k] == z0['out'][k] for k in range(51))
        print('%s %s: the first five billion years %s the stored run; %d s' % (g, o, 'are digit for digit' if same else 'ARE NOT', j['sec']))
        print('     over its own start:', '  '.join('%d: %+.4f' % (k, np.log10(win(j, k)[0] / a[0])) for k in range(1, t + 1)), '; largest change %.4f' % abs(np.log10(a / a[0])).max())
        if o == 'alone': continue
        b = load(name(s, g, 'alone', t)); 
        if b is None: print('     lone galaxy not there'); continue
        x = [over(j, b, k)[0] for k in range(1, t + 1)]; u = [k + 1 for k, y in enumerate(x) if y < -.035]; w = [z['t'] for z, y in zip(j['out'], b['out']) if np.log10(z['all'][0] / y['all'][0]) < -.035]
        print('     over the lone galaxy:', '  '.join('%d: %+.4f' % (k + 1, y) for k, y in enumerate(x)))
        print('     AT TEN: %+.4f %s ; windows below the line: %s ; single outputs below it: %s' % (x[-1], 'IN' if inside(x[-1]) else 'OUT', u or 'none', w or 'none'))
        for k in (5, 10):
            L = over(j, b, k); print('     at %d: 10 kpc %+.3f  30: %+.3f  100: %+.3f  300: %+.3f' % (k, *L[1:]))
        for k in range(10, 10 * t + 1, 10):
            p = parts(g, os.path.join(R, n), k); z = j['out'][k]; print('     at %d: G %.3f C %.3f X %.3f; torn off %.3f (calm %.3f); no way down %.3f of the calm; stars %.0f kpc from the cluster\'s middle' % (k // 10, *z['share'], p['torn'], p['calm'], z['noway'], z['R']))
        print('     ' + tries(j['counts']))
