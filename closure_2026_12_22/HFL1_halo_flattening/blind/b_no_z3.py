"""After the fact: low-mass red column without the z3 bin whose markers are off the plot. usage: b_no_z3.py read.json fit.json WANGPAGE.png"""
import sys; sys.argv = ['x']+sys.argv[1:]+['/dev/null']
import numpy as np, b_predict as P
for law in 'AQ':
    for ft in P.A0:
        ep = np.array([P.FIT[f'red|{i}|0']['ep'] for i in (0, 1)]); o = np.array([P.FIT[f'red|{i}|0']['fp'] for i in (0, 1)]); w = ep**-2
        g = lambda **k: (w*[P.fval('red', i, 0, law, ft, **k) for i in (0, 1)]).sum()/w.sum()
        b = g(); u = sum(max([0]+[np.log10(g(**k)/b) for k in up+dn])**2 for _, up, dn in P.brackets('red')); hi = b*10**u**.5
        ob, e = (w*o).sum()/w.sum(), w.sum()**-.5; print(law, ft, 'obs %.3f+-%.3f law %.3f hi %.3f (obs-hi)/e %.2f' % (ob, e, b, hi, (ob-hi)/e))
