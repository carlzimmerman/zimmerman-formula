"""Small library for the blind check of arXiv:2612.27403.
Units: kpc, km/s, Msun.  Everything spherical (disc monopole outside, true in-plane disc force at the Sun)."""
import numpy as np
from scipy.special import i0, i1, k0, k1, gamma as Gam
from scipy.optimize import brentq
G = 4.300917270e-6                # kpc (km/s)^2 / Msun
H0 = 67.6e-3                      # km/s/kpc, as in the paper
RHOC = 3*H0**2/(8*np.pi*G)
def mnfw(x): return np.log1p(x) - x/(1+x)

class MW:
    """Bulge 1.2e10 + exponential disc 5e10 + NFW(M200, c); c solved from v_c(R0) = v0 (the paper's family)."""
    def __init__(s, M200, c=None, v0=235., R0=8.122, Mb=1.2e10, Md=5e10, Rd=3.0, ab=0.5, inner=1.0):
        s.M200, s.v0, s.R0, s.Mb, s.Md, s.Rd, s.ab = M200, v0, R0, Mb, Md, Rd, ab
        s.r200 = (3*M200/(4*np.pi*200*RHOC))**(1/3)
        if c is None:
            f = lambda lc: s.vc_sun(np.exp(lc)) - v0
            lo, hi = np.log(0.2), np.log(400.)
            c = np.exp(brentq(f, lo, hi)) if f(lo)*f(hi) < 0 else np.nan
        s.c = c; s.rs = s.r200/c
    def Mh(s, r, c=None):
        c = s.c if c is None else c
        return s.M200*mnfw(np.asarray(r)*c/s.r200)/mnfw(c)
    def vd2(s, R):                      # razor-thin exponential disc, in the plane
        y = R/(2*s.Rd)
        return 2*G*s.Md/s.Rd*y**2*(i0(y)*k0(y) - i1(y)*k1(y))
    def Mbul(s, r): r = np.asarray(r); return s.Mb*r**3/(r**2+s.ab**2)**1.5          # compact Plummer
    def Mdis(s, r): x = np.asarray(r)/s.Rd; return s.Md*(1-(1+x)*np.exp(-x))
    def vc_sun(s, c): return np.sqrt(s.vd2(s.R0) + G*(s.Mbul(s.R0) + s.Mh(s.R0, c))/s.R0)
    def M(s, r): return s.Mh(r) + s.Mbul(r) + s.Mdis(r)
    def vc(s, r): return np.sqrt(G*s.M(r)/r)
    def Phi(s, r):
        r = np.asarray(r, float); x = r/s.Rd
        ph_h = -G*s.M200/mnfw(s.c)*np.log1p(r/s.rs)/r
        ph_b = -G*s.Mb/np.sqrt(r**2+s.ab**2)
        ph_d = -G*s.Md*(-np.expm1(-x))/r        # exact for M(<r) = Md[1-(1+x)e^-x]
        return ph_h + ph_b + ph_d

class Formula:
    """the paper's eq. 2: rho ~ x^-1 (1+x)^(1-gamma), x = r/rd"""
    def __init__(s, rd, gam=4.55): s.rd, s.gam = rd, gam
    def lnrho(s, r): x = np.asarray(r)/s.rd; return -np.log(x) - (s.gam-1)*np.log1p(x)
    def slope(s, r): x = np.asarray(r)/s.rd; return 1 + (s.gam-1)*x/(1+x)
class BPL:
    """broken power law (the cited source): break 19.1, slopes 2.85 / 4.55"""
    def __init__(s, rb=19.1, ain=2.85, aout=4.55): s.rb, s.ain, s.aout = rb, ain, aout
    def lnrho(s, r): u = np.log(np.asarray(r)/s.rb); return np.where(u < 0, -s.ain*u, -s.aout*u)
    def slope(s, r): return np.where(np.asarray(r) < s.rb, s.ain, s.aout)*1.0
class Power:
    def __init__(s, g): s.g = g
    def lnrho(s, r): return -s.g*np.log(np.asarray(r))
    def slope(s, r): return s.g + 0*np.asarray(r)

def jeans(dens, Mfun, beta, rmin=0.05, rmax=3e5, n=6001):
    """sigma_r^2 on a log grid: (1/(rho r^2b)) int_r^inf rho r^2b G M/r^2 dr, trapezoid in ln r with Simpson accuracy"""
    lr = np.linspace(np.log(rmin), np.log(rmax), n); r = np.exp(lr); h = lr[1]-lr[0]
    lf = dens.lnrho(r) + 2*beta*lr
    y = np.exp(lf - lf.max())*G*Mfun(r)/r         # integrand per dln r
    # cumulative integral from the outside, 4th-order (cubic) end-corrected trapezoid
    dy = np.gradient(y, h, edge_order=2)
    seg = 0.5*h*(y[1:]+y[:-1]) + h*h/12*(dy[:-1]-dy[1:])
    I = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.]])
    return r, I/np.exp(lf - lf.max())

def sig_at(dens, Mfun, beta, rq, **k):
    r, s2 = jeans(dens, Mfun, beta, **k)
    return np.sqrt(np.exp(np.interp(np.log(rq), np.log(r[:-1]), np.log(np.maximum(s2[:-1], 1e-300)))))

def binned(dens, Mfun, beta, edges, extra=0.0, **k):
    """tracer-weighted rms radial velocity in shells; extra = additional power of r in the weight (selection)"""
    r, s2 = jeans(dens, Mfun, beta, **k); out = []
    for a, b in edges:
        q = np.exp(np.linspace(np.log(a), np.log(b), 401)); w = np.exp(dens.lnrho(q)-dens.lnrho(a))*q**(3+extra)
        v = np.exp(np.interp(np.log(q), np.log(r[:-1]), np.log(s2[:-1])))
        out.append(np.sqrt(np.trapezoid(w*v, np.log(q))/np.trapezoid(w, np.log(q))) if hasattr(np, 'trapezoid') else np.sqrt(np.trapz(w*v, np.log(q))/np.trapz(w, np.log(q))))
    return np.array(out)
# the paper's bins (read off figures 4 and 13; 4 per panel gives the quoted 128 data)
def edges(a, b, n=4): e = np.linspace(a, b, n+1); return list(zip(e[:-1], e[1:]))
BINS = {'H3N': edges(30, 90), 'H3S': edges(40, 150), 'H3T': edges(30, 160), 'SD': edges(30, 100)}
