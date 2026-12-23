#!/usr/bin/env python3
"""IND: second method for the pieces of the certified theorem. Plain numerics; no value of kappa is produced.
MUTATE=1 leaves an energy a0^2 of the law at zero pull (SI units); then the expansion sees kappa and check 1 must fail (exit 1)."""
import os, sys
import numpy as np
from scipy.integrate import solve_ivp, quad
MUT = os.environ.get("MUTATE") == "1"
c, G, pi = 2.99792458e8, 6.67430e-11, np.pi
H0 = 67.4e3/3.0857e22
rcrit = 3*H0**2/(8*pi*G)
rL, rb = 0.685*rcrit, 0.315*rcrit/6.41
rn = 0.315*rcrit - rb                       # cold part 5.41 times ordinary matter (FITTED)
mu = np.sqrt(9.6e24*8*pi*G*rL)              # clock constant, KDL1: mu^2/Lambda = 9.6e24
KAP = [0.05, 0.456, 0.5, 3.0]
ok = True
def check(name, good, txt):
    global ok; ok &= bool(good); print(("PASS " if good else "FAIL ") + name + ": " + txt)

for foot, rf in (("canonical", rL), ("alt", rcrit)):
    print("== footing", foot)
    a0s = [k*c*np.sqrt(G*rf) for k in KAP]
    # 1 background: integrate Friedmann's equation and compare with the closed form of `background`
    w, b = np.sqrt(24*pi*G*rL), (rb+rn)/(2*rL)
    D = np.sqrt(2*pi*G*rn**2/(mu**2*rL))
    vex = lambda t: b*(np.cosh(w*t)-1) + D*np.sinh(w*t)
    t1, t2 = 0.05/H0, 2.0/H0
    worst = 0
    for a in a0s:
        off = a**2/(4*pi*G*c**2) if MUT else 0.0
        def rhs(t, y):
            v = np.exp(3*y[0])
            return [np.sqrt(8*pi*G/3*((rb+rn)/v + 2*pi*G*rn**2/(mu**2*v**2) + rL + off))]
        s = solve_ivp(rhs, (t1, t2), [np.log(vex(t1))/3], rtol=1e-11, atol=1e-12)
        worst = max(worst, abs(np.exp(3*s.y[0, -1])/vex(t2) - 1))
    check("1 expansion the same for every kappa", worst < 1e-7, f"largest relative difference in volume {worst:.1e}")
    # 2 growth: slope of the law at zero pull by finite difference, for every a0
    k = 0.1/3.0857e22
    def grow(a):
        h = 1e-6*a; slope = (2*h/(1-h/a))/(2*h)
        def rhs(t, y):
            v = vex(t); vp = w*(b*np.sinh(w*t) + D*np.cosh(w*t)); H = vp/(3*v); s = v**(1/3); Q = 1 + 4*pi*G*rn/(mu**2*v)
            n = 4*pi*G*rn/v; th = n*y[2]/(mu**2*Q**2 + c**2*(k/s)**2/slope); S = 4*pi*G*rb/v*y[0] + n*y[2]
            return [y[1], -2*H*y[1] + S, y[3], -2*H*y[3] + S - c**2*(k/s)**2*th]
        s = solve_ivp(rhs, (t1, 1/H0), [1e-3, 0, 1e-3, 0], rtol=1e-10, atol=1e-30)
        return s.y[0, -1], s.y[2, -1]
    g = np.array([grow(a) for a in a0s]); sp = np.max(abs(g/g[0]-1))
    check("2 growth the same for every kappa", sp < 1e-6, f"growth of ordinary matter {g[0,0]/1e-3:.3f}, spread {sp:.1e}")
    # 3 round body: 3D divergence of g - q by central differences, and the bending of light
    R, r0 = 3.0857e19*3, 1e-20
    rho = lambda r: r0*np.maximum(1-r/(3*R), 0)
    M = lambda r: 4*pi*r0*np.where(r < 3*R, r**3/3 - r**4/(12*R), (3*R)**3/12)
    def fields(x, a):
        r = np.linalg.norm(x); y = G*M(r)/r**2; g = (y + np.sqrt(y*y + 4*a*y))/2; q = a*g/(a+g)
        return g*x/r, q*x/r
    bad, bend = 0, []
    for a in a0s:
        for x in (np.array([.3, .2, .1])*R, np.array([1., -.7, .4])*R):
            h = 1e-4*R; d = 0
            for i in range(3):
                e = np.zeros(3); e[i] = h
                f = [np.subtract(*fields(x+s*e, a))[i] for s in (1, -1)]; d += (f[0]-f[1])/(2*h)
            bad = max(bad, abs(d/(4*pi*G*rho(np.linalg.norm(x))) - 1))
            g, q = fields(x, a); bad = max(bad, np.max(abs(q/(1-np.linalg.norm(q)/a) - g))/np.linalg.norm(g))
        B = 5*R
        bend.append(2/c**2*2*quad(lambda u: np.linalg.norm(fields(np.array([B, B*np.tan(u), 0.]), a)[0])*B/np.cos(u), 0, pi/2-1e-9)[0])
    check("3 round body, law and Poisson", bad < 1e-5, f"largest relative error {bad:.1e}")
    check("3b light sees kappa when the mass is known", all(np.diff(bend) > 0), "bending in arcsec " + ", ".join(f"{b*206265:.4f}" for b in bend))
    # 4 sheet with the stiffness on, in units of a0 = kappa: matter by central differences of g - q
    worst, neg = 0, 0
    for a in KAP:
        A, L, y1 = 2.0, 1.0, 1.0
        P = 660*A*L**2*a; ep = min(1, a/2, y1/2, 1/(P+1))
        T = np.tanh; q = lambda z: ep*T(z); S = lambda z: 6*A*(ep*(1-T(z)**2))**5
        z = np.linspace(-6, 6, 2401); h = 1e-3
        ez = lambda z: (S(z+h)-S(z-h))/(2*h)
        f = lambda z: q(z)/(1-abs(q(z))/a) - L**2*ez(z) - q(z)
        num = (f(z+h)-f(z-h))/(2*h)
        s = abs(q(z)); ana = (2*a*s-s*s)/(a-s)**2*ep*(1-T(z)**2) + L**2*60*A*ep**5*(1-T(z)**2)**5*(1-11*T(z)**2)
        worst = max(worst, np.max(abs(num-ana))/np.max(ana)); neg = min(neg, ana.min())
    check("4 sheet with stiffness", worst < 3e-3 and neg >= 0, f"formula against differences {worst:.1e}, least matter {neg:.1e}")
print("ALL PASS" if ok else "SOME FAIL"); sys.exit(0 if ok else 1)
