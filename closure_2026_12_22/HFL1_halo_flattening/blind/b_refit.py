"""Known-answer check: refit f_h in every panel. usage: b_refit.py read.json fit.json"""
import sys, json, numpy as np
from b_nfw import *
P = json.load(open(sys.argv[1]))['panels']
PR = {'red': [[(.200, .0485), (.141, .0365), (.165, .0425)], [(.178, .070), (.109, .0335), (.152, .0325)], [(.638, .277), (.051, .052), (.179, .0435)]],
      'blue': [[(.138, .1115), (.200, .1215), (.373, .189)], [(-.017, .139), (.006, .131), (.039, .2115)], [(-.335, .286), (.128, .1445), (.094, .226)]]}
LAB = {'red': ['10.0', '10.5', '11.0'], 'blue': ['9.5', '10.0', '10.5']}
out = {}
for col in ('red', 'blue'):
    for i in range(3):
        for j in range(3):
            p = P[f'{col}|{i}|{LAB[col][j]}']; q = p['pts']; e = p['err']
            r = np.array([a['r'] for a in q]); D = np.array([a['dS'] for a in q]); fit = np.array([a['infit'] for a in q])
            y = np.array([np.nan if a.get('y') is None else a['y'] for a in q])
            siso = 1000*0.45*e/r                       # shape noise: round error = 2 rms(eps) x flattening error, times 1/r
            k1 = (r > 40) & (r < 100); M1 = fitM(r[k1], D[k1], 1/siso[k1]**2, Z[i]); r1 = pars(M1, Z[i])[0]
            k = (r > 40) & (r < p['r200']); M = fitM(r[k], D[k], 1/siso[k]**2, Z[i])
            t = T(r, M, Z[i])*r/1000; ok = k & np.isfinite(y)
            F = (t*y)[ok].sum()/(t*t)[ok].sum(); E = e/np.sqrt((t*t)[k].sum()); fp, ep = PR[col][i][j]
            c2 = ((y-F*t)[ok]**2).sum()/e**2
            ch = np.sqrt(np.mean(np.log(dS(r[k], M, Z[i])/D[k])**2))
            out[f'{col}|{i}|{j}'] = dict(M=M, r=r[k].tolist(), y=[None if np.isnan(a) else a for a in y[k]], e=e, f=F, ef=E, fp=fp, ep=ep, t=t[k].tolist(),
                                         rall=r.tolist(), Dall=D.tolist())
            print(f"{col:4s} z{i} {LAB[col][j]:4s} n={ok.sum():2d}/{k.sum():2d} logM={np.log10(M):.2f} r200: grey {p['r200']:.0f} fit(40-100) {r1:.0f} joint {pars(M, Z[i])[0]:.0f} | f {F:+.3f} +- {E:.3f}  printed {fp:+.3f} +- {ep:.3f}  diff/err {(F-fp)/ep:+.2f}  err ratio {E/ep:.2f}  chi2 {c2:.1f}")
    a = np.array([[v['f'], v['ef'], v['fp'], v['ep']] for q, v in out.items() if q.startswith(col)])
    for n, s in (('mine', a[:, :2]), ('printed', a[:, 2:])): w = s[:, 1]**-2; print(col, n, 'combined %.3f +- %.3f' % ((w*s[:, 0]).sum()/w.sum(), w.sum()**-.5))
json.dump(out, open(sys.argv[2], 'w'))
