"""PWO1, beside test 4, no vote, written after the canonical satellites were graded: six count as broken only because they end more than 10 kpc from where a point would be on their orbit. Are they still on the same path, early or late? And does the gap depend on the steps?
Same program as pwo1_sat.py, with the place of the stars and of the point written down. python3 -B pwo1_sat_drift.py run [workers] ; python3 -B pwo1_sat_drift.py grade -> pwo1_sat_drift.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import json, os, sys
import numpy as np
from multiprocessing import Pool
import pwo1_sat as s
M = {'__file__': s.SRC, '__name__': 'hps1b_track', 'held': s.held}; t = s.t[:]; t = s.rep(t, 'off_=np.linalg.norm(c-xo)', 'off_=np.linalg.norm(c-xo); hist.append([(k+1)*dt*GYR,*map(float,c),*map(float,xo)])'); t = s.rep(t, 'k1=k+1; out.update(', 'k1=k+1; out.update(hist=hist,'); exec(compile(t, s.SRC, 'exec'), M)
SET = [(n, 'canonical', d, cap) for n in ('carina_1', 'aquarius_2') for d, cap in ((.1, 10.), (.05, 4.), (.2, 4.))]; fn = lambda a: s.E + '/drift_%s_%s_d%g.json' % (a[1], a[0], a[2])
def one(a):
    if os.path.exists(fn(a)): return
    sat = [x for x in M['satellites']() if x['name'] == a[0]][0]; o = M['run'](sat, a[1], 'H', lam=0., host=True, Tcap=a[3], dtf=a[2]); json.dump({k: (float(v) if isinstance(v, (np.floating, float)) else bool(v) if isinstance(v, np.bool_) else v) for k, v in o.items()}, open(fn(a), 'w')); print(a, 'off', round(o['off'], 2), 'at', round(o['tmesh'], 2), flush=True)
if __name__ == '__main__':
    if sys.argv[1] == 'run':
        os.nice(12)
        with Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 2) as p:
            for _ in p.imap_unordered(one, SET, 1): pass
        print('done')
    else:
        OUT = []; say = lambda x='': (print(x), OUT.append(x)); say('PWO1, beside: satellites that end more than 10 kpc from a point\'s place. Steps 0.1 as voted; 0.05 and 0.2 beside'); H = {a: np.array(json.load(open(fn(a)))['hist']) for a in SET if os.path.exists(fn(a))}
        for a, h in H.items():
            at = [x for x in (1, 2, 3, 4, 6, 8, 10) if x <= h[-1, 0] + .01]; g = lambda x: h[abs(h[:, 0] - x).argmin()]; say('  %-11s %s step %-4g: gap to the point, kpc: %s' % (a[0], a[1], a[2], ', '.join('%.1f at %g' % (np.linalg.norm(g(x)[1:4] - g(x)[4:7]), x) for x in at)))
            if a[2] == .1:
                T, P = h[:, 0], h[:, 4:7]; r = []                                                         # nearest place of the point's own path within 1 Gyr of the time asked for
                for x in at: q = g(x); k = abs(T - q[0]) < 1.; d = np.linalg.norm(P[k] - q[1:4], axis=1); r.append('%.1f kpc from its path, %+.0f million years' % (d.min(), 1e3 * (T[k][d.argmin()] - q[0])))
                say('      ' + '; '.join('at %g: %s' % z for z in zip(at, r)))
        say('PWO1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); open(s.H + '/pwo1_sat_drift.out', 'w').write('\n'.join(OUT) + '\n')
