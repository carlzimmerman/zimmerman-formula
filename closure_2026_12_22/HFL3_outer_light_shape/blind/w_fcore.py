"""Averaging over masses, sizes and shapes, red lenses only; same recipe as HFL2_window_law_halo_shape/blind/w_predict.py, with a factor F on the outer l=2 light."""
import sys, os, json, numpy as np
H2 = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../HFL2_window_law_halo_shape/blind'); sys.path.insert(0, H2)
from w_tab import *
from scipy.interpolate import RectBivariateSpline
OLD = os.path.join(H2, '../../HFL1_halo_flattening/blind'); HI = json.load(open(OLD+'/b_read.json'))['hist']; FIT = json.load(open(OLD+'/b_fit.json')); h = .67
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}; GMK = 6.6743e-11*1.98841e30/(3.0856776e19)**2; X = np.exp(np.linspace(np.log(.4), np.log(1500), 60))
FJ = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../shape/F.json'))); FCOL = {k: [FJ[c][k] for c in ('10.0-10.5', '10.5-11.0', '11.0-11.5')] for k in ('F', 'lo', 'hi')}
ramp = lambda x: np.clip(np.log(x/1.5)/np.log(4.), 0, 1)
K21 = [(.14, .63, 2.1, 10.2, .15), (.10, .63, 1.9, 10.3, .17), (.10, .67, 2.0, 10.5, .19)]
def step(linf):
    J = json.load(open(linf)); v = [np.mean([J[f'{q}|{e}'] for e in (.3, 3., 30.)]) for q in (.9, .68, .4)]; e = [(1-q)/(1+q) for q in (.9, .68, .4)]
    return [0]+e+[.67], [1]+v+[v[2]+(v[2]-v[1])/(e[2]-e[1])*(.67-e[2])]
class Pred:
    def __init__(s, main, rampf, linf): s.main, s.rampf, s.lin, s.t = main, rampf, step(linf), {}
    def table(s, n):
        if n not in s.t:
            r0, r2, m = light(n); d, k = np.load(s.main % n), np.load(s.rampf % n); a, b = [], []
            for j in range(len(d['et'])):
                p = r0+onto(d['x'], d['o'][0, j]); a.append(L.project(p, r2+onto(d['x'], d['o'][1, j]), X)[2]*X**2); b.append(L.project(p, r2*ramp(L.x)+onto(k['x'], k['o'][1, j]), X)[2]*X**2)
            s.t[n] = [RectBivariateSpline(d['et'], np.log(X), np.array(v)) for v in (a, b)]
        return s.t[n]
    def f(s, i, j, foot, F=1., sm=1., prof='n4', ds=0., qm=.68, dm=0.):
        v = FIT[f'red|{i}|{j}']; R = np.array(v['r'])/h; lo = 10+.5*j; hh = HI[f'red|{i}']; e = np.array(hh['edges'])
        w = np.array([n*max(0, min(b, lo+.5)-max(a, lo)) for n, a, b in zip(hh['n'], e[:-1], e[1:])]); c = np.array([(min(b, lo+.5)+max(a, lo))/2 for a, b in zip(e[:-1], e[1:])]); k = w > 0; w = w[k]/w[k].sum(); c = c[k]
        q = np.linspace(.03, .999, 60); u = np.exp(-.5*((q-qm)/.18)**2); e = (1-q)/(1+q); k = (e >= .05) & (e <= .95); q, e, u = q[k], e[k], u[k]/u[k].sum()
        g = [slice(a, a+6) for a in range(0, len(q), 6)]; Q = np.array([(q[a]*u[a]).sum()/u[a].sum() for a in g]); W = np.array([u[a].sum() for a in g]); E = (1-Q)/(1+Q); Eq = E/(1-E**2)*np.interp(E, *s.lin)*E; e2 = (W*E*E).sum()
        A, B = s.table(prof); P = 0
        for wm, lm in zip(w, c):
            a, b, rp, mp, sg = K21[i]; m = 10**(lm+dm-mp); lr = np.log10(rp*m**a*(.5*(1+m**6))**((b-a)/6))
            for t, wt in zip((-1.7320508, 0, 1.7320508), (1/6, 2/3, 1/6)):
                for q_, wq, eq in zip(Q, W, Eq):
                    M = 10**(lm+dm)*sm; Rc = 10**(lr+ds+t*sg)*np.sqrt(q_); et, lx = np.log(GMK*M/Rc**2/A0[foot]), np.log(R/Rc)
                    P = P+wm*wt*wq*eq/e2/4*(A(et, lx, grid=False)+(F-1)*B(et, lx, grid=False))/np.exp(2*lx)*M/Rc**2/1e6
        t = np.array(v['t']); return (t*P*R/1000).sum()/(t*t).sum()
    def row(s, foot, F=(1, 1, 1), **k):
        """three columns and all red"""
        a = np.array([[s.f(i, j, foot, F=F[j], **k) for j in range(3)] for i in range(3)]); w = WT; return np.append((w*a).sum(0)/w.sum(0), (w*a).sum()/w.sum())
WT = np.array([[FIT[f'red|{i}|{j}']['ep']**-2 for j in range(3)] for i in range(3)]); _o = np.array([[FIT[f'red|{i}|{j}']['fp'] for j in range(3)] for i in range(3)])
OBS = np.append((WT*_o).sum(0)/WT.sum(0), (WT*_o).sum()/WT.sum()); ERR = np.append(WT.sum(0)**-.5, WT.sum()**-.5)
def word(f, lo, hi, o, e):
    if abs(o-f) < 2*e: return 'ON THE NUMBER'
    a, b = (o-hi)/e, (lo-o)/e
    return 'SHORT' if a >= 3 else 'SHORT (FRAGILE)' if a >= 2 else 'TOO FLAT' if b >= 3 else 'TOO FLAT (FRAGILE)' if b >= 2 else 'WITHIN THE BRACKETS'
