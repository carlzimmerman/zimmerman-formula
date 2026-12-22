"""Thin exponential discs (true thickness 0.2) at random tilts: the full law against the linear recipe used for the blue lenses (which has a 'step beyond linear'
from edge-on ellipsoids on top). usage: w_disc.py KIND"""
import sys, numpy as np
from w_tab import *
kind = sys.argv[1]; R = np.array([5., 8., 15., 30.]); et = np.array([.3, 3., 30.]); H = Hball() if kind == 'P' else Hsoft(kind)
def full(B):
    if kind == 'P': X = np.exp(np.arange(np.log(.03), np.log(1200.), .16)); C = Ball(B, X, eps=.05); return X, [C.full(H, a) for a in et]
    S = Soft(B, kind, h=.08, lo=np.log(.03)-3.5, hi=np.log(1200.)+3.5); ix = np.where((S.x > .0299) & (S.x < 1200))[0][::2]; return S.x[ix], [S.full(H, a, ix) for a in et]
g = SX > 1e-3
def signal(B, X, f, si):
    own = [np.interp(np.log(SX), B.lx, q)[g]/SX[g]**3 for q in B.g[:3]]; a = project(SX[g], (0, 2, 4), own, R, si); b = project(X, (0, 2, 4), f, R, si); return a[2]+b[2], a[3]+b[3]
# discs: major-axis half-light radius 1 for all tilts; linear recipe: Rc = sqrt(q_sky), full: the same disc tilted
B = oblate(1, 1., .2, lmax=10); X, f = full(B)
from scipy.interpolate import RectBivariateSpline
r0, r2 = L.light(1); B1 = Body(L.x, [0, 2], [r0, r2], rmax=2000., rmin=1e-4)
xg = np.exp(np.arange(np.log(.03), np.log(1200.), .16))
if kind == 'P': BL = Ball(B1, xg, eps=.05)
else: SL = Soft(B1, kind, h=.08, lo=np.log(.03)-3.5, hi=np.log(1200.)+3.5); il = np.where((SL.x > .0299) & (SL.x < 1200))[0][::2]
ci = (np.arange(8)+.5)/8; qs = np.sqrt(ci**2+.04*(1-ci**2)); es = (1-qs)/(1+qs)
for k, a in enumerate(et):
    F = 0; Li = 0; Dn = 0; Dl = 0
    for c, q, e in zip(ci, qs, es):
        if not .05 <= e <= .95: continue
        D, A = signal(B, X, f[k], np.sqrt(1-c*c)); rc = np.sqrt(q)
        ek = np.array([a/q])                                        # eta in units of Rc^2
        if kind == 'P': XX = xg; o = BL.linear(H, ek)
        else: XX = SL.x[il]; o = SL.linear(H, ek, il)
        p = L.project(r0+onto(XX, o[0, 0]), r2+onto(XX, o[1, 0]), R/rc); F = F+A*e; Li = Li+p[2]/q*e*e/(1-e*e); Dn = Dn+D; Dl = Dl+p[1]/q
    print(kind, f'DISC eta(major)={a}: full/linear-without-step at R/a 5,8,15,30', np.round(F/Li, 3), 'round', np.round(Dn/Dl, 3), flush=True)
