"""Flattening ratio f of the Euclid lenses under the window law. The averaging over masses, sizes and shapes is copied from the earlier blind lane
(HFL1_halo_flattening/blind/b_predict.py); only the law's tables are new. usage: w_predict.py KIND STEM lin.json OUT.json [Q] ; with Q as KIND the old FLAT-Q numbers are repeated (check)"""
import sys, json, numpy as np
from w_tab import *
from scipy.interpolate import RectBivariateSpline
HERE = os.path.dirname(os.path.abspath(__file__)); OLD = os.path.join(HERE, '../../HFL1_halo_flattening/blind')
HI = json.load(open(OLD+'/b_read.json'))['hist']; FIT = json.load(open(OLD+'/b_fit.json')); h = .67; Z = (.3, .5, .7)
kind, stem, linf, outf = sys.argv[1:5]
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}; GMK = 6.6743e-11*1.98841e30/(3.0856776e19)**2
X = np.exp(np.linspace(np.log(.4), np.log(1500), 60)); _t = {}
if kind == 'Q': LIN = ([0, .0526, .19, .4286, .67], [1, 1, .982, .872, .74])
else:
    J = json.load(open(linf)); v = [np.mean([J[f'{q}|{e}'] for e in (.3, 3., 30.)]) for q in (.9, .68, .4)]; ee = [(1-q)/(1+q) for q in (.9, .68, .4)]
    LIN = ([0]+ee+[.67], [1]+v+[v[2]+(v[2]-v[1])/(ee[2]-ee[1])*(.67-ee[2])])
print(kind, 'step beyond linear', np.round(LIN, 3).tolist())
def table(name):
    if name not in _t:
        r0, r2, m = light(name); a, b = [], []
        if kind != 'Q': d = np.load(f'{stem}_{kind}_{name}.npz'); assert np.allclose(d['et'], ET)
        assert kind == 'Q' or np.isfinite(d['o']).all()
        for j, e in enumerate(ET):
            if kind == 'Q': p, q = L.solve(r0, r2, np.exp(e), 'Q')
            else: p, q = r0+onto(d['x'], d['o'][0, j]), r2+onto(d['x'], d['o'][1, j])
            q = L.project(p, q, X); a.append(q[2]*X**2); b.append(q[1]*X)
        _t[name] = [RectBivariateSpline(ET, np.log(X), np.array(v)) for v in (a, b)]
    return _t[name]
def ev(tb, M, Rc, a0, R):
    e = np.log(GMK*M/Rc**2/a0); lx = np.log(R/Rc); u = M/Rc**2/1e6; assert ET[0] < e < ET[-1]
    return tb[0](e, lx, grid=False)/np.exp(2*lx)*u, tb[1](e, lx, grid=False)/np.exp(lx)*u
K21 = {'red': [(.14, .63, 2.1, 10.2, .15), (.10, .63, 1.9, 10.3, .17), (.10, .67, 2.0, 10.5, .19)],
       'blue': [(.17, .62, 5.4, 10.6, .17), (.18, .39, 5.3, 10.6, .17), (.16, .27, 4.9, 10.7, .17)]}
def size(col, i, lm): a, b, rp, mp, sg = K21[col][i]; m = 10**(lm-mp); return np.log10(rp*m**a*(.5*(1+m**6))**((b-a)/6)), sg
def shapes(col):
    if col == 'red': q = np.linspace(.03, .999, 60); w = np.exp(-.5*((q-.68)/.18)**2)
    else: ci = (np.arange(60)+.5)/60; q = np.sqrt(ci**2+.04*(1-ci**2)); w = np.ones(60)
    e = (1-q)/(1+q); k = (e >= .05) & (e <= .95); q, e, w = q[k], e[k], w[k]/w[k].sum(); Q, W = [], []
    for a in range(0, len(q), 6): Q.append((q[a:a+6]*w[a:a+6]).sum()/w[a:a+6].sum()); W.append(w[a:a+6].sum())
    Q, W = np.array(Q), np.array(W); E = (1-Q)/(1+Q); return Q, W, E/(1-E**2)*np.interp(E, *LIN)*E, (W*E*E).sum()
def fval(col, i, j, foot, sm=1., prof=None, ds=0.):
    v = FIT[f'{col}|{i}|{j}']; R = np.array(v['r'])/h; lo = {'red': 10, 'blue': 9.5}[col]+.5*j; hh = HI[f'{col}|{i}']; e = np.array(hh['edges'])
    w = np.array([n*max(0, min(b, lo+.5)-max(a, lo)) for n, a, b in zip(hh['n'], e[:-1], e[1:])]); c = np.array([(min(b, lo+.5)+max(a, lo))/2 for a, b in zip(e[:-1], e[1:])])
    k = w > 0; w = w[k]/w[k].sum(); c = c[k]; Q, Wq, Eq, e2 = shapes(col); tb = table(prof or ('n4' if col == 'red' else f'gas{j}')); P = 0
    for wm, lm in zip(w, c):
        lr, sg = size(col, i, lm)
        for t, wt in zip((-1.7320508, 0, 1.7320508), (1/6, 2/3, 1/6)):
            for q, wq, eq in zip(Q, Wq, Eq): P = P+wm*wt*wq*eq/e2/4*ev(tb, 10**lm*sm, 10**(lr+ds+t*sg)*np.sqrt(q), A0[foot], R)[0]
    t = np.array(v['t']); return (t*P*R/1000).sum()/(t*t).sum()
def comb(col, cells, a):
    w = np.array([FIT[f'{col}|{i}|{j}']['ep']**-2 for i, j in cells]); return (w*np.array([a[c] for c in cells])).sum()/w.sum()
ALL = [(i, j) for i in range(3) for j in range(3)]; out = {}
for foot in A0:
    g = lambda col, **k: {(i, j): fval(col, i, j, foot, **k) for i, j in ALL}
    r, b = g('red'), g('blue')
    out[foot] = dict(red_bins=[[r[i, j] for j in range(3)] for i in range(3)], blue_bins=[[b[i, j] for j in range(3)] for i in range(3)],
        red_columns=[comb('red', [(i, j) for i in range(3)], r) for j in range(3)], red_all=comb('red', ALL, r), blue_all=comb('blue', ALL, b), blue_z04=comb('blue', [c for c in ALL if c[0]], b))
    print(kind, foot, {k: np.round(v, 4).tolist() for k, v in out[foot].items()}, flush=True)
    if foot == 'canonical' and kind != 'Q' and os.path.exists(f'{stem}_{kind}_out0.7.npz'):
        br = {}
        for n, k in (('mass x1.7', dict(sm=1.7)), ('mass x0.8', dict(sm=.8)), ('n=6', dict(prof='n6')), ('n=2.5', dict(prof='n2.5')), ('outer x1.5', dict(prof='out1.5')), ('outer x0.7', dict(prof='out0.7')), ('size x1.26', dict(ds=.1)), ('size x0.79', dict(ds=-.1))):
            br[n] = comb('red', ALL, g('red', **k))/out[foot]['red_all']
        out['brackets'] = br; print(kind, 'brackets, all red, canonical', {k: round(v, 3) for k, v in br.items()}, flush=True)
json.dump(out, open(outf, 'w'), indent=1)
