"""Part 1. usage: w_outer.py OUT.json"""
from w_fcore import *
r = lambda v: np.round(v, 4).tolist(); T2 = H2+'/out'; out = {}
print('measured', r(OBS), '+-', r(ERR))
for k in ('P', 'gauss', 'poisson'):
    p = Pred(f'{T2}/tab_{k}_%s.npz', f'out/tab_{k}_ramp_%s.npz', f'{T2}/lin_{k}.json'); old = json.load(open(f'{T2}/pred_{k}.json'))
    for foot in A0:
        b = p.row(foot); o = np.append(old[foot]['red_columns'], old[foot]['red_all']); print(k, foot, 'F=1 against the earlier numbers: largest difference', np.abs(b-o).max(), 'PASS' if np.abs(b-o).max() < 1e-6 else 'FAIL')
        f = p.row(foot, FCOL['F']); out[f'{k}|{foot}'] = r(f); print(k, foot, 'f [3 columns, all]', r(f), flush=True)
        if k != 'P': continue
        fl, fh = p.row(foot, FCOL['lo']), p.row(foot, FCOL['hi']); print(' F lo', r(fl), ' F hi', r(fh)); g = lambda **q: p.row(foot, FCOL['F'], **q)
        V = {'mass': (g(sm=1.7), g(sm=.8)), 'light': (g(prof='n6'), g(prof='n2.5')), 'size': (g(ds=.1), g(ds=-.1)), 'outer F': (fh, fl), 'mean q -+0.03': (g(qm=.65), g(qm=.71))}
        for nm, dm in (('+-half a bin (0.25 dex)', .25), ('+-0.1 dex (frozen list)', .1)):
            v = dict(V); v['bin mass '+nm] = (g(dm=dm), g(dm=-dm)); d = np.array([[a-f, c-f] for a, c in v.values()]); hi = f+np.sqrt((np.maximum(d, 0).max(1)**2).sum(0)); lo = f-np.sqrt((np.minimum(d, 0).min(1)**2).sum(0))
            out[f'{k}|{foot}|{nm}'] = dict(lo=r(lo), hi=r(hi), words=[word(*q) for q in zip(f, lo, hi, OBS, ERR)]); print(' ', nm, 'lo', r(lo), 'hi', r(hi), out[f'{k}|{foot}|{nm}']['words'], '(obs-f)/e', np.round((OBS-f)/ERR, 1).tolist())
        print('  ratios', {n: [np.round(a/f, 3).tolist(), np.round(c/f, 3).tolist()] for n, (a, c) in v.items()}, flush=True)
json.dump(out, open(sys.argv[1], 'w'), indent=1)
