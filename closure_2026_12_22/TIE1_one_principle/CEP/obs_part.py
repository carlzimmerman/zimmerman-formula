"""Copy of the growth, halo and star formation part of VAC1 OBS obs.py (unchanged; its later checks against print left out)."""
import os, sys
import numpy as np
from scipy.integrate import quad, cumulative_trapezoid as ct
from scipy.special import hyp2f1, gammaincc, ndtr, erfc, gamma
from scipy.optimize import brentq
if not hasattr(np, "trapezoid"): np.trapezoid = np.trapz
MUT = False
OL, OM, h = .685, .315, .674; OB = OM/6.41; fb = 1/6.41; ns = .965; s8 = .811
G = 6.674e-11; c = 2.998e8; Msun = 1.989e30; Mpc = 3.0857e22; Gyr = 3.1557e16
H0 = h*1e5/Mpc; rc = 3*H0**2/(8*np.pi*G); rv0 = OL*rc; r0 = OL/OM
A0 = .456*c*np.sqrt(G*rv0)               # LCK3
fails = []
def chk(n, v, ok):
    print(f"CHECK {'PASS' if ok else 'FAIL'} {n}: {v}")
    if not ok: fails.append(n)
# ---------- power spectrum
def T_eh(k):  # k in 1/Mpc, Eisenstein-Hu 1998 no-wiggle
    om = OM*h*h; ob = OB*h*h; th = 2.7255/2.7
    s = 44.5*np.log(9.83/om)/np.sqrt(1+10*ob**.75)
    a = 1-.328*np.log(431*om)*OB/OM+.38*np.log(22.3*om)*(OB/OM)**2
    g = OM*h*(a+(1-a)/(1+(.43*k*s)**4)); q = k*th**2/g/h
    L = np.log(2*np.e+1.8*q); C = 14.2+731/(1+62.5*q)
    return L/(L+C*q*q)
lk = np.linspace(np.log(1e-5), np.log(3e3), 6000); k = np.exp(lk); Pk = k**ns*T_eh(k)**2
def sig(R):
    x = k*R; W = 3*(np.sin(x)-x*np.cos(x))/x**3
    return np.sqrt(np.trapezoid(k**3*Pk*W**2, lk))
rhom = OM*rc*Mpc**3/Msun
lM = np.linspace(np.log(1e7), np.log(1e16), 400); M = np.exp(lM)
NRM = s8/sig(8/h)
S0 = np.array([sig((3*m/(4*np.pi*rhom))**(1/3)) for m in M])*NRM
S0q = np.array([sig((3*m/2.2/(4*np.pi*rhom))**(1/3)) for m in M])*NRM
lnsig = lambda m: np.exp(np.interp(np.log(m), lM, np.log(S0)))
dls = -np.gradient(np.log(S0), lM)
# ---------- growth and threshold; y = rho_v/rho_m
def Da(a, x):
    return a if MUT else a*hyp2f1(1/3, 1, 11/6, -r0*x*a**3)
def Dinf(x):
    if MUT: return 50.*np.ones_like(np.asarray(x, float))
    return (r0*x)**(-1/3)*gamma(11/6)*gamma(2/3)/gamma(1.5)
D1 = hyp2f1(1/3, 1, 11/6, -r0)
def dc_table():
    kmin = 3/2**(2/3); lya = []; d = []
    for K in kmin*(1+np.geomspace(1e-9, 1e4, 160)):
        rt = min(r.real for r in np.roots([1, 0, -K, 1]) if abs(r.imag) < 1e-4 and r.real > 0)
        def f(u):
            r = rt*np.sin(u)**2
            return 2*rt*np.sin(u)**2/np.sqrt(max(1/rt-r*r-rt*r, 1e-300))
        t = 2*quad(f, 0, np.pi/2, limit=400)[0]
        y = np.sinh(1.5*t)**2; a = y**(1/3)
        lya.append(np.log(y)); d.append(.6*K*a*hyp2f1(1/3, 1, 11/6, -y))
    o = np.argsort(lya)
    return np.array(lya)[o], np.array(d)[o]
LY, DC = dc_table()
dc = lambda y: np.interp(np.log(y), LY, DC)
DCI = .6*3/2**(2/3)*gamma(11/6)*gamma(2/3)/gamma(1.5)
chk("threshold early 1.686, late 1.629", (round(DC[0], 4), round(DC[-1], 4), round(DCI, 4)),
    abs(DCI-1.6293) < 2e-3 and abs(DC[-1]-1.6293) < 4e-3 and abs(DC[0]-1.6865) < 2e-3)
g_ = float(Da(3e3, 1.)/Dinf(1.)); chk("growth stops at its limit", round(g_, 5), abs(g_-1) < 1e-3)
# ---------- mass function
def f_st(nu):
    a, p, A = .707, .3, .3222; v = a*nu*nu
    return A*np.sqrt(2*v/np.pi)*(1+v**-p)*np.exp(-v/2)
def F_gt(nu, ps=False):
    if ps: return erfc(nu/np.sqrt(2))
    A, p = .3222, .3; v = .707*nu*nu/2
    up = lambda s, z: gammaincc(s, z)*gamma(s)
    return A/np.sqrt(np.pi)*(up(.5, v)+2**-p*up(.5-p, v))
chk("all mass in halos", round(float(F_gt(1e-9)), 4), abs(F_gt(1e-9)-1) < .01)
nu_ = 1.3; num = quad(lambda q: f_st(q)/q, nu_, 40)[0]
chk("share above a threshold, two ways", (round(num, 6), round(float(F_gt(nu_)), 6)), abs(num-F_gt(nu_)) < 1e-6)
X = np.geomspace(1e-5, 1e7, 481)
def Wcoll(Mm, ps=False): return F_gt(DCI*D1/(lnsig(Mm)*Dinf(X)), ps)
# ---------- star formation
HL = lambda x: H0*np.sqrt(OL*x)
def eff(m, M1=10**11.8):
    u = m/M1
    return .7/(u**-1.3+u)
def grid(x, n):
    a = np.geomspace(min(.02, (1e-3/(r0*x))**(1/3)), (1e6/(r0*x))**(1/3), n); y = r0*x*a**3
    return a, y, 2/(3*HL(x))*np.arcsinh(np.sqrt(y)), Da(a, x)/D1
BN = lambda O: 18*np.pi**2+82*(O-1)-39*(O-1)**2
def hist(x, a0=A0, mmin=0., wells='law', disc=None, md=1., spin=.035, M1=10**11.8, n=260, out=False):
    """star formation per unit matter against time"""
    a, y, t, D = grid(x, n); H = HL(x)*np.sqrt(1+1/y)
    w = dc(np.maximum(y, np.exp(LY[0])))/D
    wd = np.maximum(-np.gradient(np.log(w), np.log(t))*w/t, 0)
    f = f_st(w[:, None]/S0[None, :])*dls
    acc = np.sqrt(2/np.pi)*wd[:, None]/np.sqrt(S0q**2-S0**2)
    R = (2*G*M*Msun/(BN(1/(1+y))*H**2)[:, None])**(1/3); Vv = np.sqrt(G*M*Msun/R)
    if wells == 'law': e = eff(M*a0/A0, M1)[None, :]*np.ones_like(R)
    else:  # usual wells: the mass that has this circular speed at z = 1 in our region
        y1 = r0/8; H1 = HL(1)*np.sqrt(1+1/y1)
        e = eff(Vv**3/(G*H1*np.sqrt(BN(1/(1+y1))/2))/Msun, M1)
    e = e*(M >= mmin); g = f*acc*e
    if disc:
        e = np.maximum(e, 1e-12)
        m = md*np.minimum(e, 1)*fb*M*Msun; Vf = (G*m*a0)**.25
        rd = spin*R*Vv/(np.sqrt(2)*Vf)
        b = .387*G*m/(2.2*rd**2)            # Newton's pull of a thin exponential disc at 2.2 rd, median spin
        if out: return t, a, b/a0, R, Vv, Vf, acc
        g = g*ndtr(-np.log(b/(disc*a0))/(2*.5))
    if out: return t, a, None, R, Vv, None, acc
    return t, np.trapezoid(g, lM, axis=1), a, y
XS = X[::4]
