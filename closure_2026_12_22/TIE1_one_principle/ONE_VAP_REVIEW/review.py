"""Own checks for the review of ONE and VAP. Written without importing one.py or vap.py. Prints numbers; exits 1 if a check fails."""
import numpy as np
from math import pi, sqrt, log, exp
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
bad = 0
def ck(n, o):
    global bad
    bad += (not o)
    print(("PASS " if o else "FAIL ") + n)

R = sqrt(.6847); W = (.350, .562); y3 = .2928/.0178
G = np.polynomial.legendre.leggauss(400); n60 = np.polynomial.legendre.leggauss(60)
def I(g, b):
    x = .5*b*(G[0] + 1)
    return .5*b*np.dot(G[1], g(x))
def f(x): return 1/(np.exp(np.minimum(x, 600)) + 1)
def ent(x): return np.log1p(np.exp(-x)) + x*f(x)

print("== ONE 1. BCS and Gross-Neveu 2+1: add up the entropy of the ordered phase from 0 to T_c (gap = 1 at T = 0)")
def gapB(T):
    h = lambda D: log(1/D) - 2*I(lambda u: f(np.sqrt(u*u + D*D)/T)/np.sqrt(u*u + D*D), 45*T + 2)
    return brentq(h, 1e-4, 1.) if h(1e-4)*h(1.) < 0 else 0.
def sB(T):
    D = gapB(T)
    return 4*I(lambda e: ent(np.sqrt(e*e + D*D)/T), 45*T + 2)
Tb = exp(np.euler_gamma)/pi
xb = .5*Tb*np.dot(n60[1], [sB(t) for t in .5*Tb*(n60[0] + 1)])/.5          # condensation energy N(0) gap^2/2
print("  BCS share %.4f, kappa %.3f / %.3f" % (xb, sqrt(4*pi*xb), R*sqrt(4*pi*xb)))
ck("BCS share 1.115", abs(xb - 1.1148) < .004)
T2 = 1/(2*log(2))
def M(T):
    h = lambda m: 1 - m - 2*T*np.log1p(np.exp(-m/T))
    return brentq(h, 1e-9, 1.) if h(1e-9)*h(1.) < 0 else 0.
def s2(T):
    m = M(T)
    return I(lambda k: k/(2*pi)*ent(np.sqrt(k*k + m*m)/T), 45*T + 2)
x2 = .5*T2*np.dot(n60[1], [s2(t) for t in .5*T2*(n60[0] + 1)])*24*pi
print("  Gross-Neveu 2+1 share %.4f, kappa %.3f / %.3f" % (x2, sqrt(4*pi*x2), R*sqrt(4*pi*x2)))
ck("Gross-Neveu 2+1 share 3.061", abs(x2 - 3.0607) < .01)
print("== ONE 1b. unitary gas from the borrowed numbers")
r = (.42 + .167*.73)/.42**2.5
for xn in (.45, .54):
    z = (r - .376**-1.5)/(.376**-1.5 - xn**-1.5); print("  normal %.2f: share %.3f kappa %.2f" % (xn, z, sqrt(4*pi*z)))
print("== ONE 1c. SU(3): pressure at 1.1 T_c from the 2025 entropy table (the 1.1 value 3.499 is taken from one.py)")
t = np.array([1, 1.01, 1.02, 1.03, 1.04, 1.05, 1.06, 1.1]); s = np.array([1.471, 2.046, 2.347, 2.571, 2.741, 2.922, 3.072, 3.499])*t**3
p11 = .0178 + float(np.sum((s[1:] + s[:-1])/2*np.diff(t)))
print("  p(1.1 T_c)/T_c^4 = %.3f = %.1f times p(T_c); a0 %.2f times" % (p11, p11/.0178, sqrt(p11/.0178)))
for L in (1.175, 1.025): print("  bag from L = %.3f: kappa %.3f (p .0178), %.3f (p .0222)" % (L, sqrt(16*pi*.0178/L), sqrt(16*pi*.0222/L)))
print("== ONE 2. rho = vacuum energy alone (page) against vacuum plus heat (all that counts as dark energy if dark energy pays)")
rows = [("SU(2)", .0219, 21.3), ("SU(3) 3.18", .0050, y3), ("SU(3) 0.012", .0324, y3), ("SU(3) bag", .0606, y3), ("SU(4) R1", .0026, 12.3),
        ("SU(4) bag", .0150, 12.3), ("QCD .012", .1242, 7.4), ("QCD .077", .0193, 7.4), ("GN 2+1", x2, 3*(x2 + 1)/x2)]
for nm, x, y in rows:
    tt = 1 + (y - 1)*x; k = sqrt(4*pi*x); q = k/sqrt(tt)
    print("  %-12s page %.3f / %.3f  total %.3f / %.3f %-7s 1+w page %.3f total %.3f" % (nm, k, k*R, q, q*R, "inside" if W[0] <= q <= W[1] else "", x*y, x*y/tt))
print("== ONE 5. T s/rho in coexistence, against today's 0.386 (cold part over dark energy)")
for nm, rr in (("3.18", 3.54), ("0.012", .55), ("bag", .294)): print("  %-6s %.2f to %.2f of rho; at most %.1f times today's mean" % (nm, .2928/rr, 1.471/rr, 1.471/rr/(.2645/.6847)))
ck("coexistence factor in size 1.71", abs((1.471/.2928)**(1/3) - 1.713) < .002)

print("\n== VAP 1. supply")
c = 2.99792458e10; H = 67.4e5/3.0856776e24; rc = .2645*3*H*H/(8*pi*6.6743e-8); h = H/(rc*c)
print("  16 H/(rho_c c) = %.0f cm^2/g; absorption per gram any drop needs, from bulk or surface, 4 H/(rho_c c) = %.0f" % (16*h, 4*h))
ck("517", abs(16*h - 517) < 2)
def floor(z):                       # thermal pieces, z = mass/T; energy flux n<pc>c/4, need 3H(e + P)
    w = lambda p: p*p*np.exp(-(np.sqrt(p*p + z*z) - z)); b = 60 + 10*sqrt(z)*1.5
    A = lambda g: I(lambda p: w(p)*g(p), b)
    e, P, F = A(lambda p: np.sqrt(p*p + z*z)), A(lambda p: p*p/np.sqrt(p*p + z*z))/3, A(lambda p: p)
    return 12*(e + P)/F, e/P
fl = []
for z in (0, 1, 3, 10, 30, 100):
    a, e = floor(z); fl.append(a); print("  mass/T %3g: factor %.1f in place of 16, %.0f cm^2/g; energy/pressure %.1f" % (z, a, a*h, e))
ck("massless vapour is the kindest case", min(fl) > 15.99)
print("  equal convex bodies, turned every way: hit area over surface = 1/2 + M^2/(8 pi A), at least 1, equal to 1 for balls only")
print("   flat disc %.2f; needle 100 radii long %.1f" % (.5 + pi**4/(8*pi*2*pi), .5 + (pi*100 + pi**2)**2/(8*pi*202*pi)))
for g in (.5, .9, .99): print("  kept at %.0f per cent of saturation: at least %.0f cm^2/g" % (100*g, 16*h*g/(1 - g)))

print("== VAP 1b. drag: a drop that takes up 4 H/(rho_c c) per gram is braked at (4/3) kappa e_v/c, whatever happens when drops meet")
E = lambda a: sqrt(.3153/a**3 + .6847)
Od, Ob = .2645, .0493
def run(x, dr):
    def rhs(N, y):
        a = exp(N); HH = E(a); d, dp, b, bp = y
        src = 1.5*(Od*(1/a**3 - x)*d + Ob/a**3*b)/HH**2; q = 2 - 1.5*.3153/a**3/HH**2
        return [dp, -(q + dr/HH)*dp + src, bp, -q*bp + src]
    s = solve_ivp(rhs, (log(1e-2), 0), [1e-2]*4, rtol=1e-8, atol=1e-10)
    return s.y[0, -1], s.y[2, -1]
d0, b0 = run(0, 0)
for nm, x in (("canonical", .206), ("alt", .301)):
    g = 16/3*.75*x
    print("  %-9s rate %.2f H0; over 10 Gyr a sideways motion falls to %.2f" % (nm, g, exp(-g*10*H*3.15576e16)))
    for lab, dr in (("no drag", 0), ("with drag", g)):
        d, b = run(x, dr); print("     %-9s contrast of the drops %.3f of standard; clumped mass, what lensing sees, %.3f" % (lab, d/d0, (Od*(1 - x)*d + Ob*b)/(Od*d0 + Ob*b0)))
print("== VAP 3. read as cold matter turned into dark radiation")
for nm, x in (("canonical", .206), ("alt", .301)):
    print("  %-9s share turned %.3f, zeta = turned/left %.2f; rate today %.2f H0 = one per %.0f Gyr" % (nm, x, x/(1 - x), 3*x/(1 - x), 14.5/(3*x/(1 - x))))
print("== VAP 2b. dense phase 3.0e7 times the mean fills all space at 1+z = %.0f; to be cold matter back to z = 1e5 it needs more than 1e15" % 3e7**(1/3))
print("== VAP leftover, thin vapour solved in time: d(e a^4)/dt = a^4 S rho_c")
F = lambda a: quad(lambda u: 1/E(u), 0, a)[0]/a**4
for z in (1, 2):
    a = 1/(1 + z); q = sqrt(F(a)/F(1)); st = sqrt((1 + z)**3/E(a))
    print("  z = %d: a0 %.2f times today's (page %.2f), power of H %.2f (page %.2f)" % (z, q, st, log(q)/log(E(a)), log(st)/log(E(a))))
print("== VAP leftover, second look: far from saturation every gram gives off at a fixed rate, which is plain decaying cold matter")
from scipy.integrate import cumulative_trapezoid
aa = np.linspace(1e-6, 1, 20001); EE = np.sqrt(.3153/aa**3 + .6847); tt = cumulative_trapezoid(1/(aa*EE), aa, initial=0)
def vap(g):                         # vapour energy today over the cold part, rate g in H0, original cold part = 1
    return float(np.sum(np.diff(aa)*((lambda v: v[1:] + v[:-1])(g*np.exp(-g*tt)/EE))/2))
for nm, x in (("canonical 1/2", .206), ("canonical 0.456", .206*(.456/.5)**2), ("alt 1/2", .301), ("alt 0.377", .301*(.377/.5)**2)):
    g = brentq(lambda q: vap(q) - .75*x, 0, 2); print("  kappa %-16s rate %.2f H0, lifetime %.0f Gyr, turned by today %.2f" % (nm, g, 14.51/g, 1 - exp(-g*tt[-1])))
print("\n%d failed" % bad); raise SystemExit(bad > 0)
