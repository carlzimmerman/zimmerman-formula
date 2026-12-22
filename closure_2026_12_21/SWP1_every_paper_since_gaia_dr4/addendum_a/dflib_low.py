"""Extension of dflib.DF to anisotropy -0.5 < beta < 0.5 (needs the second derivative of rho r^(2b) with respect to Psi)."""
import numpy as np
from scipy.special import gamma as Gam
from scipy.interpolate import PchipInterpolator, CubicSpline
import dflib
class DFlow(dflib.DF):
    def __init__(s, dens, Phi, beta, rmin=0.02, rmax=3e6, n=6000, ne=1200):
        assert -0.5 < beta < 0.5
        s.beta = beta; dl = 0.5-beta; s.dens = dens; s.Phi = Phi
        lr = np.linspace(np.log(rmin), np.log(rmax), n); r = np.exp(lr); s.r = r; P = -Phi(r); s.P = P
        lng = dens.lnrho(r)+2*beta*lr; s.ln0 = lng.max(); g = np.exp(lng-s.ln0); lP = np.log(P)
        dP = np.gradient(P, lr, edge_order=2); g1 = g*(-dens.slope(r)+2*beta)/dP              # dg/dPsi
        lg1 = np.log(np.maximum(g1, 1e-300)); g2 = np.gradient(g1, lr, edge_order=2)/dP        # d2g/dPsi2
        s.lnr_of_lP = PchipInterpolator(lP[::-1], lr[::-1]); g2f = PchipInterpolator(lP[::-1], g2[::-1], extrapolate=False)
        eps = np.exp(np.linspace(np.log(P[-1])+0.5, np.log(P[0])-1e-6, ne)); s.eps = eps; al = 1-dl
        x, w = np.polynomial.legendre.leggauss(400); u = 0.5*(x+1); wu = 0.5*w; t = 1-(1-u)**3; wt = wu*3*(1-u)**2; om = -np.expm1(np.log(t)/al); val = np.empty(ne)
        for i, e in enumerate(eps):
            q = g2f(np.log(np.maximum(e*om, 1e-300))); q = np.where(np.isfinite(q), q, 0.); val[i] = (wt*q).sum()*e**al/al
        s.f1 = np.sin(np.pi*dl)/np.pi/dl*val; s.neg = s.f1 < 0; s.f1c = np.maximum(s.f1, 0.); good = s.f1c > 0
        s.lf = PchipInterpolator(np.log(eps[good]), np.log(s.f1c[good]), extrapolate=False); s.emax = eps[good].max(); s.emin = eps[good].min()
def make(dens, Phi, beta): return dflib.DF(dens, Phi, beta) if beta > 0.5 else DFlow(dens, Phi, beta)
if __name__ == '__main__':
    from mwlib import *
    mw = MW(5.41e11, v0=237.64)
    for dens in (Formula(10.), Formula(20.), BPL()):
        for b in (0.0, 0.3, 0.4, 0.45):
            d = DFlow(dens, mw.Phi, b); print(type(dens).__name__, getattr(dens, 'rd', ''), b, 'density back:', ' '.join(f'{d.rho_ratio(r):.4f}' for r in (35., 50., 100.)), ' sigma_r/Jeans:', ' '.join(f'{np.sqrt(d.sigr2(r))/float(sig_at(dens, mw.M, b, r)):.4f}' for r in (35., 50., 100.)), 'negative nodes', d.neg.sum())
