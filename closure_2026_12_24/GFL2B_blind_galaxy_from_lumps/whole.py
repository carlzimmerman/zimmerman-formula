"""GFL2B: is every run the grade reads whole? No pull is printed. whole.py"""
from run import *
S = [int(q) for q in open(os.path.join(HERE, 'starts.txt')).read().split()]; bad = 0
for s in S:
    for k, f in (('main', 'none'), ('half', 'none'), ('main', 'canonical'), ('main', 'alt')):
        p = fn(s, k, f, 1)
        if not os.path.exists(p): print(s, k, f, 'NOT THERE'); bad += 1; continue
        o = np.load(p); t = o['t']; ok = abs(t[-1] - TE) < 1e-6 and np.isfinite(o['M']).all() and np.isfinite(o['x']).all() and len(o['M']) == len(t) and (np.diff(t) > 0).all() and not os.path.exists(p + '.ck'); bad += not ok
        print(s, k, f, 'last reading %.4f of %.4f Gyr, %d readings, last 21 span %.3f Gyr' % (t[-1], TE, len(t), t[-1] - t[-21]), 'whole' if ok else 'NOT WHOLE')
print('ALL WHOLE' if not bad else f'{bad} NOT WHOLE')
