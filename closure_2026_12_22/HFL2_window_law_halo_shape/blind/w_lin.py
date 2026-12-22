"""How far from linear in the flattening: full law for an oblate n=4 galaxy seen edge-on / the linear answer.
usage: w_lin.py KIND OUT.json"""
import sys, json, numpy as np
from w_tab import *
kind, out = sys.argv[1:3]; R = np.array([5., 8., 15., 30.]); et = np.array([.3, 3., 30.]); H = Hball() if kind == 'P' else Hsoft(kind); J = {}
def linear(n):
    r0, r2 = L.light(n); B = Body(L.x, [0, 2], [r0, r2], rmax=2000., rmin=1e-4); xr = (.03, 1200.)
    if kind == 'P': X = np.exp(np.arange(np.log(xr[0]), np.log(xr[1]), .16)); o = Ball(B, X, eps=.05).linear(H, et)
    else: S = Soft(B, kind, h=.08, lo=np.log(.03)-3.5, hi=np.log(1200.)+3.5); ix = np.where((S.x > .0299) & (S.x < 1200))[0][::2]; X = S.x[ix]; o = S.linear(H, et, ix)
    return [L.project(r0+onto(X, o[0, k]), r2+onto(X, o[1, k]), R)[1:3] for k in range(len(et))]   # DeltaSigma, A per unit e/(1-e^2)
def full(B):
    if kind == 'P': X = np.exp(np.arange(np.log(.03), np.log(1200.), .16)); C = Ball(B, X, eps=.05); return X, [C.full(H, a) for a in et]
    S = Soft(B, kind, h=.08, lo=np.log(.03)-3.5, hi=np.log(1200.)+3.5); ix = np.where((S.x > .0299) & (S.x < 1200))[0][::2]; return S.x[ix], [S.full(H, a, ix) for a in et]
g = SX > 1e-3
def signal(B, X, f, si):
    own = [np.interp(np.log(SX), B.lx, q)[g]/SX[g]**3 for q in B.g[:3]]; a = project(SX[g], (0, 2, 4), own, R, si); b = project(X, (0, 2, 4), f, R, si); return a[2]+b[2], a[3]+b[3]
l4 = linear(4)
for q in (.9, .68, .4):
    e = (1-q)/(1+q); B = oblate(4, 1/np.sqrt(q), q); X, f = full(B)
    for k, a in enumerate(et):
        D, A = signal(B, X, f[k], 1.); J[f'{q}|{a}'] = (A/l4[k][1]/(e/(1-e*e))).tolist()
        print(kind, f'q={q} eta={a}: full/linear at R/Rc 5,8,15,30', np.round(J[f'{q}|{a}'], 3), 'round part', np.round(D/l4[k][0], 3), flush=True)
json.dump(J, open(out, 'w'))
