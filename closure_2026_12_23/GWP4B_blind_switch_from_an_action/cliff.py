"""GWP4B, no vote: where do clusters settle? OWN's speed times 1, 1.25, 1.5, 2, 3; coarse, histories 0.4 and 0.25. python3 cliff.py PROCS -> cliff.out"""
import sys
from multiprocessing import Pool
from model import *
T = [(x, f, e, k) for x in (1., 1.25, 1.5, 2., 3.) for f in A0 for e in (.4, .25) for k in KIND]
def go(c):
    x, f, e, k = c; o = cluster(k, f, 2., .35, e, n=8000, no=2000, eta=.1, sc=x * SET['own'](f)); return np.log(np.maximum((o[0] / Klaw(o[1])).mean(0), 1e-3)), o[5].mean(0)[1]
if __name__ == '__main__':
    os.nice(5)
    with Pool(int(sys.argv[1])) as p: R = dict(zip(T, p.map(go, T, 1)))
    from score import stat
    out = open('cliff.out', 'w')
    for x in (1., 1.25, 1.5, 2., 3.):
        for f in A0:
            s = f'{f} OWN x {x:g} = {x * SET["own"](f):.0f} km/s: '
            for e in (.4, .25):
                a, b = R[x, f, e, 'XCOP'], R[x, f, e, 'CLASH']; v = [stat(f, a[0][i], b[0][i], r)[1:4] for i, r in ((1, 100.), (4, 300.))]
                s += f'e {e}: C100 {v[0][0]:+.2f} (X-COP alone {v[0][1]:+.2f}, CLASH alone {v[0][2]:+.2f}) C300 {v[1][0]:+.2f}, s at 100 kpc {a[1]:.0f}, {b[1]:.0f} | '
            print(s); out.write(s + '\n')
