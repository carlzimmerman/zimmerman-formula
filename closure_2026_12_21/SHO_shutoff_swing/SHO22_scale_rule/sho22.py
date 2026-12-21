"""SHO22: the scale rule applied to the energy, and media that obey it. Units a0 = 1. kappa = 1/2 is FITTED.
python3 sho22.py ; python3 sho22.py MUTATE (thin layers lose 2x^2, and the logarithm rule gets a wrong scale: must fail)"""
import sys, random
import sympy as sp
from mpmath import mp, mpf, sqrt, pi, log, log1p, nsum, quad, inf, findroot, psi, tanh, exp, nstr, euler
mp.dps = 25; MUT = "MUTATE" in sys.argv; bad = 0; ALT = sqrt(mpf("0.6847")); trials = 0; hits = []
def chk(n, ok):
    global bad; bad += (not ok); print("PASS" if ok else "FAIL", n)
def trial(n, V=None, word=""):
    global trials; trials += 1
    if V is None: print(f"TRIAL {trials:2d} {n:5s} {word}"); return
    k = sqrt(8*pi/V); print(f"TRIAL {trials:2d} {n:5s} V {nstr(V,7):10s} kappa canonical {nstr(k,5)} alt {nstr(k*ALT,5)} {word}")
    if 0.47 <= k <= 0.71 or 0.47 <= k*ALT <= 0.71: hits.append(n)
p = lambda x: x/(1+x); U = lambda x: x - log1p(x); W = lambda P: -P - log1p(-P)

print("== A. the energy under the scale rule")
x, V, t, h = sp.symbols("x V t h", positive=True); ps = x/(1+x); r = 3 if MUT else 2
chk("ln(1+2x) = ln(1+x) + ln(1+p(x))", sp.simplify((1+r*x) - (1+x)*(1+ps)) == 0)
Wv = lambda z: V + z**2 - 2*z + 2*sp.log(1+z)
g = 3*x**2 - 2*x - ps**2 + 2*ps - V
d = Wv(2*x) - Wv(x) - Wv(ps) - g
chk("W(2x) = W(x) + W(p(x)) + g, g = 3x^2 - 2x - p^2 + 2p - V, so g(0) = -V", abs(sp.N(d.subs({x: sp.Rational(7, 3), V: 5}), 20)) < 1e-15)
trial("A1", word="free (total weight 1) or V = 0 (any other weight); Lean")
v = nsum(lambda n: 2*U(1/n), [1, inf]); chk("A2 = 2 gamma", abs(v - 2*euler) < 1e-12); trial("A2", v)
v = nsum(lambda n: 1/n**2, [1, inf]); trial("A3", v)
v = nsum(lambda n: 2*W(1/n), [2, inf]); chk("A4 = 2(1 - gamma)", abs(v - 2*(1-euler)) < 1e-12); trial("A4", v)
trial("A5", mpf(1))
yn = lambda n: 1/(mpf(2)**n - 1); v = sum(4**n*(2*U(yn(n)) - 8*U(yn(n)/(2+yn(n)))) for n in range(1, 36))
chk("A6 = 8(1 - ln 2) - 1", abs(v - (8*(1-log(2)) - 1)) < 1e-6); trial("A6", 8*(1-log(2)) - 1)
trial("A7", word="V = 0 in units a0 = 1; the ln x makes it depend on the unit: free")
v = quad(lambda s: 2*U(s)/s**2, [0, .1, 1]); chk("A2c = 4 ln 2 - 2", abs(v - (4*log(2)-2)) < 1e-12); trial("A2c", v)
s = findroot(lambda s: psi(1, 1/s) - 3*s*s, 0.4); chk("A3c root", abs(nsum(lambda n: (s/(1+n*s))**2, [0, inf]) - 3*s*s) < 1e-10); trial("A3c", 3*s*s, "s=" + nstr(s, 5))
trial("A5c", word="only V = 0"); trial("A5d", word="V = V, free")

print("== B. the medium")
c = 2 if MUT else 1
layers = {"x-x^2": lambda z: z - c*z*z, "x e^-x": lambda z: z*exp(-c*z), "(1-e^-2x)/2": lambda z: (1-exp(-2*c*z))/2,
          "x-x^2+5x^3": lambda z: z - c*z*z + 5*z**3}
mp.dps = 18
def run(q, X, N):
    z = mpf(X)/N
    for _ in range(N): z = q(z)
    return N*z
for name, q in layers.items():
    e = [max(abs(run(q, X, N)/p(mpf(X)) - 1) for X in (.1, 1, 10)) for N in (300, 3000)]
    print("   layer", name, "largest relative error, N = 300, 3000:", nstr(e[0], 3), nstr(e[1], 3))
    chk("B2 thin layers of " + name + " tend to x/(1+x)", e[1] < 0.02 and e[1] < e[0]/4)
def cub(X, N=3000):
    z = mpf(X)/sqrt(mpf(N))
    for _ in range(N): z = z - z**3/2
    return z*sqrt(mpf(N))
chk("B2v smooth vector layer v - |v|^2 v/2 gives x/sqrt(1+x^2), n = 2", all(abs(cub(X)*sqrt(1+mpf(X)**2)/X - 1) < 0.01 for X in (.1, 1, 5)))
print("   n measured (SHO14, SPARC) 1.05 +- 0.09 +- 0.13; n = 2 is", nstr((2-1.05)/sqrt(mpf(".09")**2+mpf(".13")**2), 3), "sigma off")
print("   finite N: planets have x up to 1e8 or so; the expansion holds only for x/N << 1, so N must exceed x")
random.seed(3)
def counter(ts):
    out, last = [], -9.
    for u in ts:
        if u - last >= 1: out.append(u); last = u
    return out
X = 2.; T = 60000.; ts = []; u = 0.
while u < T: u += random.expovariate(X); ts.append(u)
r1 = counter(ts); r2 = counter(r1)
print("   B4 dead-time counters, input rate 2: one", round(len(r1)/T, 4), "two in a chain", round(len(r2)/T, 4), "rule wants", 0.4)
chk("B4 one counter gives x/(1+x)", abs(len(r1)/T - 2/3) < 0.01); chk("B4 second counter loses nothing: the rule fails", len(r2) == len(r1))
xt = x/(1+t*x); chk("flow solves dx/dt = -x^2", sp.simplify(sp.diff(xt, t) + xt**2) == 0)
chk("loss in unit time is the Newtonian pull x mu", sp.simplify(sp.integrate(xt**2, (t, 0, 1)) - x**2/(1+x)) == 0)
chk("energy lost x^2 - p^2 is zero at zero field and grows without limit", sp.limit(x**2-ps**2, x, 0) == 0 and sp.limit(x**2-ps**2, x, sp.oo) == sp.oo)
mp.dps = 25
trial("B6", mpf(3), "repeat of SHO19 M5"); trial("B9b", (2/sqrt(mpf(3)))**(mpf(2)/3)); trial("B6e", mpf(1)/3)
trial("B6d", word="V = 3 d^2: free; 1/2 needs d = " + nstr(sqrt(32*pi/3), 6) + ", window d = " + nstr(sqrt(8*pi/3)/.71, 4) + " to " + nstr(sqrt(8*pi/3)/.47, 4))
trial("B2N", word="V = N^2: free; window N = 8, 9, 10")
th = sp.tanh(h*t); xh = (x + h*th)/(1 + x*th/h)
chk("dx/dt = h^2 - x^2 solved", sp.simplify((sp.diff(xh, t) - h**2 + xh**2).rewrite(sp.exp)) == 0)
f = xh.subs(t, 1)
chk("value at zero field h tanh h, slope 1 - tanh^2 h", sp.simplify(f.subs(x, 0) - h*sp.tanh(h)) == 0 and sp.simplify(sp.diff(f, x).subs(x, 0) - 1 + sp.tanh(h)**2) == 0)
hh = sqrt(8*pi*4/3); print("   at kappa = 1/2: h", nstr(hh, 5), "pull at zero field", nstr(hh*tanh(hh), 5), "a0")
trial("B6i", word="only h = 0, V = 0"); trial("B6j", word="only h = 0 (value at zero field -h tan h; at h = pi n the value is 0 but the flow has passed through infinity)")
chk("B6k needs 1 - tanh^2 h = 1", 1 - tanh(mpf("0.1"))**2 < 1); trial("B6k", word="only h = 0, V = 0")
chk("no trial with a fixed value in the window", not hits)
print("trials", trials); print("exit", 1 if bad else 0); sys.exit(1 if bad else 0)
