#!/usr/bin/env python3
"""RGV7, part 3 of 3: the planets when the Sun moves through the preferred frame. Raised by the second reader of the draft
(2026-12-27), who found that notice 4 assumed a Sun at rest; written afresh here, with the true directions of motion.

The action contains preferred-frame time, so the speed in it is |v + V|, V being the Sun's velocity in that frame. The
memory variable Theta holds velocity differences only and does not see V. For the paper's alpha = 2 function and
Theta >> 1 the part of L beyond Newton is dL = -|v + V|^2 / (8 Theta^2), with kernel moment M1 = (2/3) c/a0.

A. short memory: two methods (averaged action; the perturbing force integrated over an orbit) and a closed form
B. any memory time lambda, by the averaged action, checked against the limits of A and of rgv7_orbits.py
C. the planets: Sun moving as it does in a frame at rest in the Galaxy, and in the frame of the microwave background
D. how fast the Sun may move
E. how much of this is alpha = 2: the same drift for a mu whose tail is 1 - Theta^-alpha/(2 alpha), short memory

First-order estimates against published perihelion limits, not a fit of planetary data. Both a0 footings, never pooled.
Exits 1 if a check fails. Information only; adopts nothing; kappa = 1/2 is FITTED.
"""
import sys
from functools import lru_cache
import numpy as np
import sympy as sp

bad = []


def check(ok, what):
    print('  [%s] %s' % ('ok' if ok else 'FAIL', what))
    if not ok:
        bad.append(what)


FOOT = (('canonical', 9.3619e-11), ('alt', 1.1279e-10))
AU, YR, MAS, GM, C = 1.495978707e11, 3.15576e7, 206264806., 1.32712440018e20, 299792458.
# semi-major axis (AU), eccentricity, longitude of perihelion (deg, J2000), INPOP10a centre and half-width (mas/cy;
# Fienga et al. 2011, arXiv:1108.5546, Table 5)
PLANETS = (('Mercury', .38710, .2056, 77.46, .4, .6), ('Earth', 1., .0167, 102.94, -.2, .9),
           ('Mars', 1.52371, .0934, 336.06, -.04, .15), ('Saturn', 9.53668, .0539, 92.60, .15, .65))


def ecliptic(l, b):
    """unit vector in ecliptic axes from galactic coordinates (J2000)"""
    l, b = np.radians((l, b))
    g = np.array([np.cos(b)*np.cos(l), np.cos(b)*np.sin(l), np.sin(b)])
    G = np.array([[-.0548755604, -.8734370902, -.4838350155], [.4941094279, -.4448296300, .7469822445],
                  [-.8676661490, -.1980763734, .4559837762]])            # equatorial -> galactic
    x, y, z = G.T@g
    e = np.radians(23.4392911)
    return np.array([x, y*np.cos(e)+z*np.sin(e), -y*np.sin(e)+z*np.cos(e)])


def orbit(ec, E):
    """a = GM = 1, perihelion along x"""
    r = 1-ec*np.cos(E)
    b = np.sqrt(1-ec**2)
    return r, np.array([np.cos(E)-ec, b*np.sin(E)]), np.array([-np.sin(E), b*np.cos(E)])/r


def kepler(M, ec):
    E = M+ec*np.sin(M)
    for _ in range(12):
        E = E-(E-ec*np.sin(E)-M)/(1-ec*np.cos(E))
    return E


@lru_cache(maxsize=None)
def inv_theta2(ec, lam, N=192, K=160):
    """<weights>, speeds and 1/Theta^2 along the orbit in units (a0/g_a)^2, g_a = GM/a^2; lam in units of 1/n.
    lam = 0 is the short-memory limit Theta = (2/3) |a|/a0."""
    E = 2*np.pi*(np.arange(N)+.5)/N
    r, x, v = orbit(ec, E)
    if lam == 0:
        return r/N, v, (9/4)*r**4
    P = 2*np.pi
    top = min(P, 40*lam)
    q, w = np.polynomial.legendre.leggauss(K)
    s, w = top*(q+1)/2, top*w/2
    fold = 1/(1-np.exp(-P/lam)) if top == P else 1.
    M = E-ec*np.sin(E)
    _, _, vb = orbit(ec, kepler(M[:, None]-s[None], ec))
    dv = np.hypot(v[0][:, None]-vb[0], v[1][:, None]-vb[1])
    th = (2/3)/lam**2*(dv*np.exp(-s/lam)*w).sum(1)*fold                  # K = (N/lam) exp(-s/lam), N = M1/lam
    return r/N, v, 1/th**2


def rate(ec, lam, V, h=1e-4):
    """secular (d perihelion/dt)/n in units (a0/g_a)^2; V = (along perihelion, across it in the plane, normal), in v_a"""
    def R(e):
        w, v, q = inv_theta2(e, lam)
        return (w*((v[0]+V[0])**2+(v[1]+V[1])**2+V[2]**2)*q).sum()/(-8)
    return np.sqrt(1-ec**2)/ec*(R(ec+h)-R(ec-h))/(2*h)


print('A. short memory, Theta = (2/3)|a|/a0')
# method 2: force of dL = -(9/32) |v+V|^2/|a|^2 with a = -x/r^3 on the unperturbed orbit, and the turn of the Laplace vector
X, U, W = sp.Matrix(sp.symbols('x:3', real=True)), sp.Matrix(sp.symbols('u:3', real=True)), sp.Matrix(sp.symbols('w:3', real=True))
rr = sp.sqrt(X.dot(X))
acc = -X/rr**3
ddt = lambda f: f.jacobian(X)*U+f.jacobian(U)*acc
k = sp.Rational(9, 32)
F = -ddt(-2*k*(U+W)*rr**4)+ddt(ddt(-2*k*(U+W).dot(U+W)*X*rr**5))
Fn = sp.lambdify((*X, *U, *W), F, 'numpy')


def rate_force(ec, V, N=400):
    E = 2*np.pi*(np.arange(N)+.5)/N
    r, x, v = orbit(ec, E)
    x3, v3 = np.vstack([x, 0*r]).T, np.vstack([v, 0*r]).T
    f = np.array([np.ravel(Fn(*p, *q, *V)) for p, q in zip(x3, v3)])
    de = np.cross(f, np.cross(x3, v3))+np.cross(v3, np.cross(x3, f))
    return (de[:, 1]*r/N).sum()/ec


for ec, V in ((.0539, (0, 0, 0)), (.0539, (0, 0, 24.)), (.0539, (9., -17., 14.)), (.2056, (3., 5., 2.))):
    a, b = rate(ec, 0, V), rate_force(ec, V)
    check(abs(a/b-1) < 1e-5, 'e = %.4f, V/v = %s: averaged action %.5g, force over one orbit %.5g' % (ec, V, a, b))
a = rate(1e-3, 0, (0, 0, 0))
check(abs(a/(-9/16)-1) < 1e-4, 'Sun at rest, e -> 0: %.5f (a0/g)^2 of a turn per turn; -9/16 = %.5f' % (a, -9/16))
a = rate(1e-3, 0, (0, 0, 30.))-rate(1e-3, 0, (0, 0, 0))
check(abs(a/(-45/16*900)-1) < 1e-4, 'V normal to the orbit adds -(45/16)(a0/g)^2 V^2/v^2')
check(abs(rate(.0539, 0, (0, 0, 24.))/rate(.0539, 0, (0, 0, 0))) > 100, 'control: the term in V^2 is not small for Saturn')

print('B. any memory time')
for ec in (.0539, .0934):
    V = (2., -3., 5.)
    a, b = rate(ec, 1e-3, V), rate(ec, 0, V)
    check(abs(a/b-1) < 1e-3, 'e = %.4f: lambda Omega = 0.001 gives the short-memory value (%.5g, %.5g)' % (ec, a, b))
a = rate(.0934, 400., (0, 0, 0))/400**2
b = rate(.0934, 800., (0, 0, 0))/800**2
check(a > 0 and abs(a/b-1) < 1e-4, 'long memory, Sun at rest: positive and rising as lambda^2')
LONG = b


def planet(nm, a, ec, V, lam_yr, a0):
    """V: velocity vector in ecliptic axes, m/s; returns drift in mas per century"""
    pl = [p for p in PLANETS if p[0] == nm][0]
    A = a*AU
    n, va, w = np.sqrt(GM/A**3), np.sqrt(GM/A), np.radians(pl[3])
    along = np.array([np.cos(w), np.sin(w), 0])
    across = np.array([-np.sin(w), np.cos(w), 0])
    v = (V@along/va, V@across/va, V[2]/va)
    return rate(ec, lam_yr*YR*n, v)*(a0*A**2/GM)**2*n*100*YR*MAS


rest = np.zeros(3)
for foot, a0 in FOOT:
    top = -.04+2*.15                                     # the drift is positive (part B)
    lam = 200.*np.sqrt(top/planet('Mars', 1.52371, .0934, rest, 200., a0))
    want = {'canonical': 46.6, 'alt': 38.7}[foot]
    check(abs(lam/want-1) < .01, '%s: Sun at rest, Mars: lambda < %.1f yr, as in rgv7_orbits.py (%.1f)' % (foot, lam, want))

print('C. a moving Sun')
gal = 230e3*ecliptic(90, 0)
cmb = 369.8e3*ecliptic(264.02, 48.25)
for nm, V in (('Galaxy', gal), ('microwave background', cmb)):
    print('    frame of the %-20s: V = %3.0f km/s, ecliptic latitude %+.0f deg, longitude %.0f deg'
          % (nm, np.linalg.norm(V)/1e3, np.degrees(np.arcsin(V[2]/np.linalg.norm(V))), np.degrees(np.arctan2(V[1], V[0])) % 360))
LAMS = np.r_[0, np.geomspace(.03, 3e4, 61)]
least = {}
for foot, a0 in FOOT:
    for fr, V in (('Galaxy', gal), ('background', cmb), ('at rest', rest)):
        worst = np.zeros(len(LAMS))
        for nm, a, ec, _, c0, dc in PLANETS:
            d = np.array([planet(nm, a, ec, V, L, a0) for L in LAMS])
            pull = np.abs(d-c0)/dc
            worst = np.maximum(worst, pull)
            if nm == 'Saturn':
                one = np.all(d < 0)
                least[foot, fr] = np.abs(d).min()
                i = np.abs(d).argmin()
                print('    %-9s %-10s Saturn: short memory %8.2f mas/cy; smallest %6.2f at lambda = %.3g yr; allowed -1.15 to 1.45'
                      % (foot, fr, d[0], d[i], LAMS[i]))
                if fr != 'at rest':
                    fine = [planet(nm, a, ec, V, L, a0) for L in np.geomspace(LAMS[i-1], LAMS[i+1], 9)]
                    check(one and max(fine) < 0, '%s, %s: Saturn\'s drift never changes sign, so no zero hides between the'
                          ' values tried; smallest on a finer grid %.2f' % (foot, fr, max(fine)))
        ok = LAMS[worst <= 2]
        print('    %-9s %-10s all four planets within two half-widths: %s; best lambda is off by %.1f half-widths'
              % (foot, fr, 'yes, up to lambda = %.0f yr on this grid' % ok.max() if len(ok) else 'at no lambda from 0 to 30000 yr', worst.min()))
        check((len(ok) > 0) == (fr == 'at rest'), '%s, %s: %s' % (foot, fr, 'some lambda passes' if fr == 'at rest' else 'no lambda passes'))

print('D. how fast may the Sun move (direction of the Galaxy\'s rotation; all planets; any lambda)')
for foot, a0 in FOOT:
    def passes(s):
        for L in LAMS:
            if all(abs(planet(nm, a, ec, gal*s, L, a0)-c0) <= 2*dc for nm, a, ec, _, c0, dc in PLANETS[::-1]):
                return True
        return False
    lo, hi = 0., 1.
    for _ in range(8):
        mid = (lo+hi)/2
        lo, hi = (mid, hi) if passes(mid) else (lo, mid)
    print('    %-9s up to about %.0f km/s' % (foot, 230*lo))
    check(230*lo < 150, '%s: well below 230 km/s' % foot)

print('E. other tails, 1 - mu = Theta^-alpha/(2 alpha), short memory, frame at rest in the Galaxy')


def tail_drift(nm, al, V, a0, h=1e-4, N=720):
    pl = [p for p in PLANETS if p[0] == nm][0]
    A, ec, w = pl[1]*AU, pl[2], np.radians(pl[3])
    n, va = np.sqrt(GM/A**3), np.sqrt(GM/A)
    v0 = V@np.array([np.cos(w), np.sin(w), 0])/va, V@np.array([-np.sin(w), np.cos(w), 0])/va, V[2]/va

    def R(e):
        r, _, v = orbit(e, 2*np.pi*(np.arange(N)+.5)/N)
        th = (2/3)*GM/A**2/a0/r**2
        return -(r/N*((v[0]+v0[0])**2+(v[1]+v0[1])**2+v0[2]**2)*th**-al).sum()/(4*al)
    return np.sqrt(1-ec**2)/ec*(R(ec+h)-R(ec-h))/(2*h)*n*100*YR*MAS


for foot, a0 in FOOT:
    a, b = tail_drift('Saturn', 2., gal, a0), planet('Saturn', 9.53668, .0539, gal, 0, a0)
    check(abs(a/b-1) < 1e-6, '%s: alpha = 2 returns part C (%.2f, %.2f mas/cy)' % (foot, a, b))
    fits = lambda al: all(abs(tail_drift(nm, al, gal, a0)-c0) <= 2*dc for nm, _, _, _, c0, dc in PLANETS)
    lo, hi = 2., 3.
    check(not fits(lo) and fits(hi), '%s: alpha = 2 fails and alpha = 3 passes' % foot)
    for _ in range(12):
        mid = (lo+hi)/2
        lo, hi = (lo, mid) if fits(mid) else (mid, hi)
    print('    %-9s all four planets pass for alpha above %.2f' % (foot, hi))
    check(2.1 < hi < 2.3, '%s: threshold near the second reader\'s hand estimate (2.2 canonical, 2.25 alt)' % foot)

print('\nFAILED: %d' % len(bad) if bad else '\nALL CHECKS PASS')
sys.exit(1 if bad else 0)
