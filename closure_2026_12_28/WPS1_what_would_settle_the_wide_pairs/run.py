"""the table: follow-up plans against the error of B (0 Newton, 1 the law) and the number of weak pairs needed"""
from wps1 import *
import json
n = 300000; G, DM = 14, 200; Dw, Ds = make(weak, n, G, DM), make(strong, n, G, DM)
alts = {'heavier': dict(ql=.5), 'lighter': dict(ql=-.5), 'wider': dict(lpm=5.6), 'closer': dict(lpm=4.5)}; DA = {k: (make(weak, n, G, DM, **v), make(strong, n, G, DM, **v)) for k, v in alts.items()}
plans = [('Gaia alone', None), ('1 visit, 100 m/s', (.1, 1, 0, 0)), ('4 visits/2 yr, 30 m/s', (.03, 4, 2, 0)), ('5 visits/3 yr, 10 m/s', (.01, 5, 3, 0)), ('10 visits/5 yr, 3 m/s', (.003, 10, 5, 0)), ('picture alone', (.1, 0, 0, 1)), ('picture + 5/3 yr, 10 m/s', (.01, 5, 3, 1))]
print(f'{foot}: boost of weak pairs {np.median(boost(M, C["s"])[weak]):.3f}; hidden star per star 0.45; {n} made-up pairs of each kind')
print('plan | found of those Gaia keeps | pairs with one left, weak | error at 100/200/400/1000 weak pairs | floor from wrong companions at 200, at 1000 | pairs for total 0.33, 0.20'); out = {}
for name, p in plans:
    fol = lambda D: np.zeros(n, bool) if p is None else np.ones(n, bool) if p == 'all' else follow(D, *p)
    fw, fs = fol(Dw), fol(Ds); err, bias, p0 = forecast(Dw, Ds, fw, fs, None, None); W = Dw['w']*Dw['keep']; fnd = (W*fw).sum()/W.sum(); left = templ(Dw, fw, 0, 1, 1, 1, .45)[1]
    al = {k: (templ(a, fol(a), 0, 1, 1, 1, .45)[0], templ(b, fol(b), 0, 1, 1, 1, .45)[0]) for k, (a, b) in DA.items()}
    sysm = lambda N: np.sqrt(np.mean([bias(N, v)**2 for v in al.values()])); tot = lambda N: np.hypot(err(N), sysm(N)); NN = np.unique(np.geomspace(30, 30000, 120).astype(int)); t = np.array([tot(N) for N in NN]); need = [int(NN[t < x][0]) if (t < x).any() else None for x in (1/3, .2)]
    print(f'{name:24s}| {fnd:.2f} | {left:.3f} | ' + ' '.join(f'{err(N):.2f}' for N in (100, 200, 400, 1000)) + f' | {sysm(200):.2f} {sysm(1000):.2f} | {need}', ' '.join(f'{k}:{bias(1000, v):+.2f}' for k, v in al.items()), flush=True)
    out[name] = dict(found=fnd, left=left, need=need)
json.dump(out, open(f'run_{foot}.json', 'w'), indent=1)
