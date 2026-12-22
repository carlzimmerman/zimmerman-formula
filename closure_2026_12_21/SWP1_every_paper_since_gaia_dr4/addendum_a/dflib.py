"""Equilibrium distribution function f(E,L) = L^(-2b) f1(E) for a given density in a given potential (Abel inversion),
and drawing of stars from it.  Independent of the Jeans equation: nothing in here uses it."""
import numpy as np
from scipy.special import gamma as Gam
from scipy.interpolate import PchipInterpolator, CubicSpline
class DF:
    def __init__(s, dens, Phi, beta, rmin=0.02, rmax=3e6, n=4000, ne=1200):
        assert 0.5 < beta < 1
        s.beta = beta; al = beta-0.5; s.dens = dens; s.Phi = Phi
        r = np.exp(np.linspace(np.log(rmin), np.log(rmax), n)); s.r = r
        P = -Phi(r); s.P = P                                    # relative potential, decreasing with r
        lng = dens.lnrho(r) + 2*beta*np.log(r); s.ln0 = lng.max(); g = np.exp(lng - s.ln0)
        lP = np.log(P)
        # dg/dPsi through derivatives in ln r (analytic slope of the density, numerical dPsi/dlnr from mass-like derivative)
        dPdl = np.gradient(P, np.log(r), edge_order=2)
        dg = g*(-dens.slope(r)+2*beta)/dPdl
        s.lnr_of_lP = PchipInterpolator(lP[::-1], np.log(r)[::-1])
        dgf = PchipInterpolator(lP[::-1], dg[::-1], extrapolate=False)
        eps = np.exp(np.linspace(np.log(P[-1])+0.5, np.log(P[0])-1e-6, ne)); s.eps = eps
        # int_0^eps g'(Psi)(eps-Psi)^(al-1) dPsi,  Psi = eps(1-t^(1/al))  ->  eps^al/al int_0^1 g'(eps(1-t^(1/al))) dt
        x, w = np.polynomial.legendre.leggauss(400)
        # split t in (0,1): the integrand changes fast near t = 1; map t = 1-(1-u)^3
        u = 0.5*(x+1); wu = 0.5*w; t = 1-(1-u)**3; wt = wu*3*(1-u)**2
        # 1-t^(1/al) computed accurately
        om = -np.expm1(np.log(t)/al)
        val = np.empty(ne)
        for i, e in enumerate(eps):
            q = dgf(np.log(np.maximum(e*om, 1e-300))); q = np.where(np.isfinite(q), q, 0.0); val[i] = (wt*q).sum()*e**al/al
        s.f1 = np.sin(np.pi*al)/np.pi*val                       # up to the constant 2 pi I_b 2^(1/2-b) exp(ln0)
        s.neg = (s.f1 < 0)
        s.epsneg = eps[s.neg].min() if s.neg.any() else np.inf
        s.f1c = np.maximum(s.f1, 0.)
        good = s.f1c > 0
        s.lf = PchipInterpolator(np.log(eps[good]), np.log(s.f1c[good]), extrapolate=False)
        s.emax = eps[good].max(); s.emin = eps[good].min()
    def f(s, e):
        e = np.asarray(e, float); out = np.zeros_like(e); k = (e > s.emin) & (e < s.emax)
        out[k] = np.exp(s.lf(np.log(e[k]))); return out
    def speedcdf(s, r, nv=600):
        """P(v) dv ~ v^(2-2b) f1(Psi-v^2/2) dv at radius r: returns v grid and cdf, plus moments"""
        Ps = -s.Phi(r); vm = np.sqrt(2*Ps); q = np.linspace(0, 1, nv+1); q = 0.5*(q[1:]+q[:-1])
        v = vm*q; p = v**(2-2*s.beta)*s.f(Ps-0.5*v*v); return v, p, vm/nv
    def rho_ratio(s, r):
        """density rebuilt from the distribution function divided by the input density (should be 1)"""
        b = s.beta; v, p, h = s.speedcdf(r, 20000)
        Ib = np.sqrt(np.pi)*Gam(1-b)/Gam(1.5-b)
        # rho r^2b = 2 pi I_b int v^(2-2b) f1 dv with f1 = C f1_code, C = 1/(2 pi I_b 2^(1/2-b)) * exp(ln0)
        return p.sum()*h/2**(0.5-b)/np.exp(s.dens.lnrho(r)+2*b*np.log(r)-s.ln0)
    def sigr2(s, r):
        """<v_r^2> = <v^2> <cos^2 eta>; the angle part has <sin^2 eta> = (2-2b)/(3-2b)"""
        v, p, h = s.speedcdf(r, 20000); return (p*v*v).sum()/p.sum()*(1-(2-2*s.beta)/(3-2*s.beta))
    def draw(s, N, r1, r2, rng, nr=260, nv=500, tilt=0.0):
        """N stars with r in [r1,r2]; radii drawn from rho r^2 (times r^tilt, undone by the returned weight)"""
        lr = np.linspace(np.log(r1), np.log(r2), 4001); w = np.exp(s.dens.lnrho(np.exp(lr))-s.dens.lnrho(r1)+(3+tilt)*lr)
        c = np.concatenate([[0], np.cumsum(0.5*(w[1:]+w[:-1]))]); c /= c[-1]
        lrs = np.interp(rng.random(N), c, lr); rs = np.exp(lrs); wt = rs**(-tilt); wt /= wt.mean()
        gr = np.linspace(np.log(r1), np.log(r2), nr); tab = np.empty((nr, nv+1)); ucdf = np.linspace(0, 1, nv+1)
        for i, x in enumerate(gr):
            v, p, h = s.speedcdf(np.exp(x), 1500); cc = np.concatenate([[0], np.cumsum(p)]); cc /= cc[-1]
            edge = np.arange(len(v)+1)*h; keep = np.concatenate([[True], np.diff(cc) > 0]); tab[i] = np.interp(ucdf, cc[keep], edge[keep])
        u = rng.random(N); fi = (lrs-gr[0])/(gr[1]-gr[0]); i0 = np.clip(fi.astype(int), 0, nr-2); a = fi-i0
        ju = u*nv; j0 = np.clip(ju.astype(int), 0, nv-1); d = ju-j0
        vq = (1-a)*((1-d)*tab[i0, j0]+d*tab[i0, j0+1]) + a*((1-d)*tab[i0+1, j0]+d*tab[i0+1, j0+1])
        B = rng.beta(1-s.beta, 1-s.beta, N); ce = 2*B-1; se = np.sqrt(np.maximum(1-ce*ce, 0))     # angle to the radius
        psi = 2*np.pi*rng.random(N); return rs, vq*ce, vq*se*np.cos(psi), vq*se*np.sin(psi), wt
