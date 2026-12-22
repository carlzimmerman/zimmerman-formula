"""Second program, shared: law, Jeans step, likelihood, host redraws. Contains no data reading of speeds by itself.
Law g^2/(a0+g) = g_N, baryons a point mass. Tracers: number density r^-gamma (gamma = projected slope + 1), orbits isotropic unless beta given.
Pairs of one host: density in (R, dv) proportional to C(theta) R [ K (R/150)^-b N(dv; 0, s^2 + e^2) + 1/4000 ],
 K = exp(k0 + k1 (log M - 11.2)); C(theta) = share of close pairs that SDSS measured (0.36 below 55 arcsec)."""
import os, numpy as np
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__))
G, MS, KPC = 6.674e-11, 1.989e30, 3.0857e19
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10)
EPAIR = 21.0      # km/s, two redshifts of 15 km/s each (SDSS against DESI: robust sd 15 to 17 with DESI's own share)
CFIB, THF = 0.36, 55.0
R0 = 150.0
GAM = np.arange(1.3, 4.01, .05); LX = np.linspace(-2.2, 2.2, 89)
_tab = {}
def table(beta=0.0):
    """F(X, gamma) = sigma_los^2 / (a0 r_M), X = R / r_M, r_M = sqrt(G Mb / a0)"""
    if beta in _tab: return _tab[beta]
    lx = np.linspace(-2.5, 9, 4601); x = np.exp(lx*np.log(10)); gN = 1/x**2; g = gN/2 + np.sqrt(gN**2/4 + gN); T = np.zeros((len(LX), len(GAM)))
    t = np.linspace(0, 1, 1201)[:-1]; uu = 14*t**1.5; ch = np.cosh(uu)
    for i, gm in enumerate(GAM):
        f = x**(2*beta - gm)*g*x*np.log(10); seg = (f[1:] + f[:-1])/2*np.diff(lx); tail = x[-1]**(2*beta - gm)*g[-1]*x[-1]/(gm - 2*beta)
        I = np.r_[np.cumsum(seg[::-1])[::-1], 0] + tail; s2 = I*x**(gm - 2*beta)
        r = 10**LX[:, None]*ch[None]; S = np.interp(np.log10(r), lx, s2)
        w = ch**(1 - gm); T[:, i] = np.trapezoid(w*S*(1 - beta/ch**2), uu, axis=1)/np.trapezoid(w, uu) if hasattr(np, 'trapezoid') else np.trapz(w*S*(1 - beta/ch**2), uu, axis=1)/np.trapz(w, uu)
    _tab[beta] = T; return T
def s2_law(Mb, R, gam, a0, beta=0.0):
    """line-of-sight dispersion squared, km^2/s^2; Mb in suns, R in kpc"""
    T = table(beta); rM = np.sqrt(G*Mb*MS/a0); lx = np.clip(np.log10(R*KPC/rM), LX[0], LX[-1]-1e-9); i = np.clip(((lx - LX[0])/(LX[1] - LX[0])).astype(int), 0, len(LX) - 2); fi = (lx - LX[i])/(LX[1] - LX[0])
    gm = np.clip(gam, GAM[0], GAM[-1] - 1e-9); j = int((gm - GAM[0])/.05); j = min(j, len(GAM) - 2); fj = (gm - GAM[j])/.05
    F = (T[i, j]*(1 - fi) + T[i+1, j]*fi)*(1 - fj) + (T[i, j+1]*(1 - fi) + T[i+1, j+1]*fi)*fj
    return F*a0*rM/1e6
def sr2_point(Mb, r, gam, a0):
    """radial (= one-dimensional) dispersion squared at 3-D radius r, isotropic; for the mocks, integrated directly"""
    rM = np.sqrt(G*Mb*MS/a0); x = r*KPC/rM; t = np.linspace(0, 1, 2001)[1:]; y = t**2          # y = x/x', x' from x to infinity
    X = x[:, None]/y[None]; gN = 1/X**2; g = gN/2 + np.sqrt(gN**2/4 + gN)
    f = y**(gam - 2)*g*2*t                    # int (x'/x)^-gam g dx' = x int y^(gam-2) g dy
    f0 = np.zeros((len(x), 1)); f = np.c_[f0, f]; tt = np.r_[0, t]
    return x*np.sum((f[:, 1:] + f[:, :-1])/2*np.diff(tt), axis=1)*a0*rM/1e6
WQ = np.load(os.path.join(HERE, 'tmp', 'weigh.npz'))
def weight(S, m, foot, tag='main', draw=None):
    c = WQ['%s_%s' % (tag, foot)] if draw is None else WQ['%s_%s_b' % (tag, foot)][draw]
    a, b = np.log10(S) - 2.3, m - 11
    return np.exp(c[0] + c[1]*a + c[2]*b + c[3]*a*a + c[4]*a*b + c[5]*b*b)
RG = np.exp(np.linspace(np.log(30), np.log(300), 61))
class Sample:
    """hosts and pairs of one selection"""
    def __init__(s, P, tag='5', rmin=30., rmax=300., vmax=2000., hostcut=None, paircut=None, cfib=CFIB):
        s.H = {k: P['h%s_%s' % (tag, k)] for k in ('m', 'z', 'S', 'Serr', 'pred', 'da', 'mdiff', 'gal', 'ra', 'dec')}
        s.h, s.R, s.mc, s.cred = (P['p%s_%s' % (tag, k)] for k in ('h', 'R', 'mc', 'red')); s.idx = np.arange(len(s.R)); s.rmin, s.rmax, s.vmax, s.cfib = rmin, rmax, vmax, cfib
        s.tag = tag; k = (s.R > rmin) & (s.R < rmax)
        if hostcut is not None: k &= hostcut[s.h]
        if paircut is not None: k &= paircut
        s.cut(k)
    def cut(s, k):
        for n in ('h', 'R', 'mc', 'cred', 'idx'): setattr(s, n, getattr(s, n)[k])
        s.fin()
    def fin(s):
        s.n = np.bincount(s.h, minlength=len(s.H['m'])); s.hu, s.pos = np.unique(s.h, return_inverse=True)
        s.m = s.H['m'][s.h]
        # completeness integrals per pair's host are tabulated in theta55 radius
        s.r55 = THF/206264.8*s.H['da'][s.h]*1000
def area(b, r55, rmin, rmax, cfib):
    """int C(R) R (R/R0)^-b dR from rmin to rmax, C = cfib below r55"""
    p = 2 - b; F = lambda r: R0**b*(r**p/p if abs(p) > 1e-6 else np.log(r))
    x = np.clip(r55, rmin, rmax); return cfib*(F(x) - F(rmin)) + F(rmax) - F(x)
SQ2P = np.sqrt(2*np.pi)
def fit(S, dv, Mb1, w, a0, beta=0.0, free_sigma=False, eta=None, start=None, useR=True, tilt=False, epair=EPAIR, wing=False):
    """Mb1 = held baryons (suns) of each pair's host, w = pair weights. Returns dict with lnq (or sigma), k0, k1, b.
    useR: use the places R of the pairs too (the default); dv None: places only."""
    k = w > 0; R, m, r55, w = S.R[k], S.m[k] - 11.2, S.r55[k], w[k]/w[k].sum()*len(np.unique(S.h[k])); Mb = None if Mb1 is None else Mb1[k]; et = 1. if eta is None else eta[k]
    x = None if dv is None else dv[k]; V = S.vmax; lR = np.log(R/R0)
    def nll(p):
        lq, k0, k1, b = p[:4]; d = p[4] if tilt else 0.
        if not (-.2 < b < 2.6) or abs(k1) > 6 or abs(k0) > 9 or abs(lq) > 8 or abs(d) > 1.5: return 1e9
        K = np.exp(np.clip(k0 + k1*m, -20, 20)); c = K*np.exp(-b*lR); bg = np.exp(-d*lR)
        if x is None: num = c + bg
        else:
            s2 = (np.exp(lq)*100)**2 if free_sigma else et*s2_law(np.exp(lq)*Mb, R, b + 1, a0, beta); s2 = s2 + epair**2
            num = c*np.exp(-x*x/2/s2)/np.sqrt(s2)/SQ2P + bg/(2*V)
        den = K*area(b, r55, S.rmin, S.rmax, S.cfib) + area(d, r55, S.rmin, S.rmax, S.cfib) if useR else c + bg
        L = np.log(num) - np.log(den)
        return -np.dot(w, L)
    st = [0.0 if not free_sigma else np.log(1.5), 1.0, 1.0, 1.0] if start is None else list(start)
    if tilt and len(st) == 4: st.append(0.)
    dim = len(st); sx = np.array([st] + [np.array(st) + np.eye(dim)[i]*(.35, .5, .7, .25, .2)[i] for i in range(dim)])
    r = minimize(nll, st, method='Nelder-Mead', options=dict(initial_simplex=sx, xatol=2e-3, fatol=2e-4, maxiter=1500))
    if start is None:
        r = minimize(nll, r.x, method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-4, maxiter=1500))
    p = r.x; return dict(lnq=p[0], k0=p[1], k1=p[2], b=p[3], p=p, nll=r.fun)
def held(S, foot, tag='main', draw=None, one=None, gas=0.9, comp=0.05):
    """held baryons in star masses, per host (all hosts)"""
    W = np.full(len(S.H['m']), one) if one is not None else weight(S.H['S'], S.H['m'], foot, tag, draw)
    return W + comp + gas
CELLS = np.round(np.arange(10.9, 11.801, .1), 3)
def match_weights(m, a, b, ha=None, hb=None):
    """host weights that give classes a and b (masks over hosts, with multiplicities ha, hb) one common mixture of star mass"""
    ha = a.astype(float) if ha is None else ha*a; hb = b.astype(float) if hb is None else hb*b
    c = np.clip(np.digitize(m, CELLS) - 1, -1, len(CELLS) - 1); ok = (m > CELLS[0]) & (m < CELLS[-1]); wa, wb = np.zeros(len(m)), np.zeros(len(m)); mix = []
    for i in range(len(CELLS) - 1):
        s = ok & (c == i); na, nb = ha[s].sum(), hb[s].sum()
        if na < 5 or nb < 5: mix.append(0); continue
        t = na*nb/(na + nb); mix.append(t); wa[s] = ha[s]*t/na; wb[s] = hb[s]*t/nb
    return wa, wb, np.array(mix)
