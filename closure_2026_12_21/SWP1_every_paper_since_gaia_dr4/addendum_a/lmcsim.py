"""Rigid Milky Way + LMC forward model in the style of arXiv:2612.27403 / 2603.08788:
equilibrium stellar halo 2.2 Gyr ago, both galaxies move, stars followed to today, dispersions by quadrant and distance bin."""
import numpy as np
from scipy.special import erf
from mwlib import *
from dflib import DF
from dflib_low import make
KMS = 1.0227121650537077e-3
XL = np.array([-1.2, -41.0, -27.0]); VL = np.array([-66.8, -220.3, 210.6])        # the paper's LMC today
def a_lmc(M): return 8.7*(np.sqrt(M/1.7e10)-1)                                    # M(<8.7 kpc) = 1.7e10, Hernquist
def rho_mw(mw, r):
    x = r/mw.rs; return mw.M200/(4*np.pi*mw.rs**3*mnfw(mw.c))/(x*(1+x)**2)
def lmc_orbit(mw, ML, lam=1.0, T=2200., dt=0.5):
    """relative LMC position (MW frame) on a grid of times from -T to 0, by RK4 backwards"""
    a = a_lmc(ML); lnL = np.log(100./(1.6*a)); n = int(round(T/dt)); h = -dt*KMS
    def acc(x, v):
        r = np.sqrt(x@x); g = -(G*float(mw.M(r))/r**3 + G*ML/(r*(r+a)**2))*x
        s = np.sqrt(v@v); X = s/(np.sqrt(2)*120.)
        return g - 4*np.pi*G**2*ML*rho_mw(mw, r)*lnL/s**3*(erf(X)-2*X/np.sqrt(np.pi)*np.exp(-X*X))*lam*v
    x, v = XL.copy(), VL.copy(); out = [x.copy()]
    for _ in range(n):
        k1x, k1v = v, acc(x, v); k2x, k2v = v+.5*h*k1v, acc(x+.5*h*k1x, v+.5*h*k1v); k3x, k3v = v+.5*h*k2v, acc(x+.5*h*k2x, v+.5*h*k2v); k4x, k4v = v+h*k3v, acc(x+h*k3x, v+h*k3v)
        x = x+h/6*(k1x+2*k2x+2*k3x+k4x); v = v+h/6*(k1v+2*k2v+2*k3v+k4v); out.append(x.copy())
    return np.array(out)[::-1], dt, a                                             # index 0 = -T
class Force:
    def __init__(s, mw, ML, T=2200., lam=1.0):
        s.ML = ML; s.T = T; l = np.linspace(np.log(1e-6), np.log(1e8), 30001); s.l0, s.h, s.n = l[0], l[1]-l[0], len(l); r = np.exp(.5*l); s.t = np.asarray(G*mw.M(r)/r**3, float)
        if ML > 0:
            s.orb, s.dt, s.a = lmc_orbit(mw, ML, lam, T); d = np.sqrt((s.orb**2).sum(1)); s.aM = (G*ML/(d*(d+s.a)**2))[:, None]*s.orb; s.d = d
    def __call__(s, X, t):
        r2 = (X*X).sum(0); x = (np.log(r2+1e-12)-s.l0)/s.h; i = np.clip(x.astype(np.int64), 0, s.n-2); f = x-i; A = -(s.t[i]*(1-f)+s.t[i+1]*f)*X
        if s.ML > 0:
            q = (t+s.T)/s.dt; j = np.clip(q.astype(np.int64), 0, len(s.orb)-2); g = q-j; P = (s.orb[j]*(1-g)[:, None]+s.orb[j+1]*g[:, None]).T; aM = (s.aM[j]*(1-g)[:, None]+s.aM[j+1]*g[:, None]).T
            D = X-P; sd = np.sqrt((D*D).sum(0)); A = A-(G*s.ML/(sd*(sd+s.a)**2))*D-aM
        return A
def evolve(X, V, F, eta=0.12, hmax=15., eps=0.15):
    """every star has its own clock; RK4 with step eta*r/v; ends exactly today"""
    N = X.shape[1]; X = X.copy(); V = V.copy(); t = np.full(N, -F.T); act = np.arange(N); it = 0
    while len(act):
        x, v, tt = X[:, act], V[:, act], t[act]; r = np.sqrt((x*x).sum(0)+eps**2); s = np.sqrt((v*v).sum(0))+30.
        dt = np.minimum(np.minimum(eta*r/(s*KMS), hmax), -tt); h = dt*KMS
        k1v = F(x, tt); k2x = v+.5*h*k1v; k2v = F(x+.5*h*v, tt+.5*dt); k3x = v+.5*h*k2v; k3v = F(x+.5*h*k2x, tt+.5*dt); k4x = v+h*k3v; k4v = F(x+h*k3x, tt+dt)
        X[:, act] = x+h/6*(v+2*k2x+2*k3x+k4x); V[:, act] = v+h/6*(k1v+2*k2v+2*k3v+k4v); tt = tt+dt; t[act] = tt; act = act[tt < -1e-9]; it += 1
        if it > 60000: raise RuntimeError('too many steps')
    return X, V, it
def initial(dens, mw, beta, N, rng, rref=150., tau=1.7, r1=0.5, r2=900.):
    """draw from the equilibrium f(E,L); keep stars with a probability that grows with their energy (weights undo it), so that the outer halo is well sampled"""
    d = make(dens, mw.Phi, beta); keep = [[], [], [], [], []]; n = 0
    while n < N:
        r, vr, v1, v2, _ = d.draw(1500000, r1, r2, rng, nr=300, nv=300); E = .5*(vr*vr+v1*v1+v2*v2)+mw.Phi(r)
        rE = np.exp(np.interp(np.log(np.maximum(-E, 1.)), d_lp(mw), d_lr())); p = np.minimum(1., (rE/rref)**tau); k = rng.random(len(r)) < p
        for L, a in zip(keep, (r, vr, v1, v2, 1/p)): L.append(a[k])
        n += k.sum()
    return [np.concatenate(L)[:N] for L in keep]
_lr = np.linspace(np.log(1e5), np.log(1e-2), 4000)
def d_lr(): return _lr
def d_lp(mw): return np.log(-mw.Phi(np.exp(_lr)))                                 # increasing
SUN = np.array([-8.122, 0., 0.0208])
def observe(X, V):
    D = X-SUN[:, None]; d = np.sqrt((D*D).sum(0)); n = D/d; l = np.arctan2(n[1], n[0]); sb = n[2]; cb = np.sqrt(1-sb*sb)
    el = np.array([-np.sin(l), np.cos(l), 0*l]); eb = np.array([-sb*np.cos(l), -sb*np.sin(l), cb]); r = np.sqrt((X*X).sum(0))
    return r, d, l, np.arcsin(sb), (V*n).sum(0), (V*el).sum(0), (V*eb).sum(0)
def wstd(v, w, clip=3.0):
    """weighted standard deviation after repeated 3-sigma clipping"""
    k = np.ones(len(v), bool)
    for _ in range(20 if clip else 1):
        m = np.average(v[k], weights=w[k]); s = np.sqrt(np.average((v[k]-m)**2, weights=w[k]))
        if not clip: break
        k2 = np.abs(v-m) < clip*s
        if (k2 == k).all(): break
        k = k2
    return s
def datavector(o, w, clip=3.0):
    """all 64 dispersions in the order of the paper's figure 4: (survey key, component, quadrant, bin)"""
    r, d, l, b, vg, vl, vb = o; ok = d > 30.; Q = {'Q1': (l > 0) & (b > 0), 'Q2': (l < 0) & (b > 0), 'Q3': (l > 0) & (b < 0), 'Q4': (l < 0) & (b < 0), 'N': b > 0, 'S': b < 0, 'all': b > -9}
    out = {}; ne = {}
    for key, comp, quads in (('H3N', 'r', ('Q1', 'Q2')), ('H3S', 'r', ('Q3', 'Q4')), ('SD', 'r', ('Q1', 'Q2', 'Q3', 'Q4', 'N', 'S')), ('H3T', 'l', ('all',)), ('H3T', 'b', ('all',)), ('SD', 'l', ('all',)), ('SD', 'b', ('all',))):
        v = dict(r=vg, l=vl, b=vb)[comp]
        for q in quads:
            for i, (e1, e2) in enumerate(BINS[key]):
                k = ok & Q[q] & (r >= e1) & (r < e2); out[(key, comp, q, i)] = wstd(v[k], w[k], clip); ne[(key, comp, q, i)] = w[k].sum()**2/(w[k]**2).sum()
    return out, ne
