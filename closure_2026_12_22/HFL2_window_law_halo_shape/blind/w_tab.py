"""Extra density (round part, l=2 part per unit ellipticity) for every light profile and 24 values of eta = G M/(Rc^2 a0). Rc = round half-light radius.
usage: w_tab.py P|gauss|poisson OUTSTEM profile [profile ...]"""
import sys, os, time, numpy as np
from w_law import *
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../HFL1_halo_flattening/blind'))
import b_law as L                                                   # only the light profiles and the projection of the earlier blind lane
PROF = {'n4': (4,), 'n6': (6,), 'n2.5': (2.5,), 'out1.5': (4, 1.5), 'out0.7': (4, .7), 'gas0': (1, 1., 1.3), 'gas1': (1, 1., .65), 'gas2': (1, 1., .33)}
ET = np.linspace(np.log(1e-3), np.log(3e4), 24)
def light(name): r0, r2 = L.light(*PROF[name]); return r0, r2, 4*np.pi*L.cum(r0*L.x**3)[-1]
def tab(kind, name, etas, fine=1, step=.16, xr=(.02, 6000.)):
    r0, r2, m = light(name); B = Body(L.x, [0, 2], [r0, r2], rmax=2000., rmin=1e-4); H = Hball() if kind == 'P' else Hsoft(kind)
    # Body normalises the mass to 1; the total is m (stars = 1), so H sees eta m
    if kind == 'P':
        X = np.exp(np.arange(np.log(xr[0]), np.log(xr[1]), step)); o = Ball(B, X, eps=.05, fine=fine).linear(H, etas*m)
    else:
        S = Soft(B, kind, h=.08/fine, lo=np.log(xr[0])-3.5, hi=np.log(xr[1])+3.5); ix = np.where((S.x > xr[0]*.999) & (S.x < xr[1]))[0][::2*fine]; X = S.x[ix]; o = S.linear(H, etas*m, ix)
    return X, o*m
def onto(X, y):
    """extra density on the fine grid L.x, power laws outside the computed range"""
    lx = np.log(X); f = y*X**2; s = np.clip(L.s, lx[0], lx[-1]); v = CubicSpline(lx, f)(s)
    p = lambda a: np.polyfit(lx[a], np.log(np.abs(f[a])+1e-300), 1)[0]
    return v*np.exp(np.clip(p(slice(0, 4)), 0, 4)*np.minimum(L.s-lx[0], 0)+np.clip(p(slice(-4, None)), -9, .5)*np.maximum(L.s-lx[-1], 0))/L.x**2
if __name__ == '__main__':
    kind, out = sys.argv[1:3]
    for n in sys.argv[3:]:
        t = time.time(); x, o = tab(kind, n, np.exp(ET)); np.savez(f'{out}_{kind}_{n}.npz', x=x, o=o, et=ET); print(kind, n, x.shape, round(time.time()-t), flush=True)
