"""BREAKER2: own checks, written from the premises. SI where marked; else pulls in a0, energies in a0^2/K, K = 4 pi G.
Control: BRK_MUTATE=1 (extra pull y/(1+y) replaced by y/(1+1.1y)) must exit 1. Information only; kappa = 1/2 FITTED; footings never pooled."""
import math, os, sys, importlib.util
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
MUT = os.environ.get("BRK_MUTATE") == "1"; bad = []
def ck(n, ok, note=""):
    print(("PASS " if ok else "FAIL ") + n, note, flush=True); bad.extend([] if ok else [n])
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; F = {"canonical": 1., "alt": .685}
c, G, hb, GMs, AU, eV = 299792458., 6.6743e-11, 1.054571817e-34, 1.32712e20, 1.495978707e11, 1.602176634e-19
kap = lambda s: tuple(round(math.sqrt(4*math.pi*f/s), 3) for f in F.values())
e = lambda y: y/(1+(1.1 if MUT else 1)*y)
gN = lambda y: y*y/(1+y)

print("== AREA RULE")
ck("area to 30 = 30 - ln 31", abs(quad(e, 0, 30)[0]-(30-math.log(31))) < 1e-6, "%.3f" % quad(e, 0, 30)[0])
lo = lambda y: max(0., min(y-gN(y/.95), e(y)))
hi = lambda y: y-gN(y/1.05)
y0 = brentq(lambda y: y-gN(y/.95), 2, 40)
print("least area if form B need hold only to 5%% in total pull, 0.01 to 30: %.2f; extra pull may end at y = %.2f; most area up to 30: %.2f" % (quad(lo, 0, y0)[0], y0, quad(hi, 0, 30)[0]))
print("sharp end where the extra pull is 5%% of the total, y = 19: area %.2f" % quad(e, 0, 19)[0])
rows = []
def add(n, s): rows.append((n, s)); print("  %-58s s %8.2f kappa %s %s" % (n, s, kap(s), "WINDOW" if 40 <= s <= 103 else ""))
for Y in (19., 30.):
    A, eY = quad(e, 0, Y)[0], e(Y)
    add("sharp end at %g" % Y, A)
    add("straight line to zero at 2Y, Y=%g" % Y, A+eY*Y/2)
    add("exp(-(y-Y)/Y), Y=%g" % Y, A+eY*Y)
    add("exp(-(y-Y)), Y=%g" % Y, A+eY)
    for n in (1.5, 2, 3, 4): add("tail y^-%g from Y=%g" % (n, Y), A+eY*Y/(n-1))
    for m in (2, 3, 4): add("form B/(1+(y/Y)^%d), Y=%g" % (m, Y), quad(lambda u: e(math.exp(u))*math.exp(u)/(1+(math.exp(u)/Y)**m), -20, math.log(Y)+14, limit=400)[0])
    add("form B exp(-y/Y), Y=%g" % Y, quad(lambda y: e(y)*math.exp(-y/Y), 0, 60*Y, limit=400, points=[1, Y])[0])
    add("form B exp(-(y/Y)^2), Y=%g" % Y, quad(lambda y: e(y)*math.exp(-(y/Y)**2), 0, 10*Y, limit=400, points=[1, Y])[0])
print("  laws with a0 alone as scale (not form B at strong pull):")
add("usual relation, 2 pi^4/15", 2*math.pi**4/15)
ck("usual relation by quadrature", abs(quad(lambda u: 2*u**3/math.expm1(u), 1e-9, 60)[0]-2*math.pi**4/15) < 1e-6)
add("1-exp(-g/a0) = g_N/g", quad(lambda y: y*math.exp(-y), 0, 60)[0])
add("g_N/g = (1-exp(-g_N/a0))^(1/2)", quad(lambda x: (x*((-math.expm1(-x))**-.5-1)), 1e-12, 50)[0])  # E(gN), int E d gN; + E^2/2 ends vanish
w = [s for _, s in rows]; inn = sum(40 <= s <= 103 for s in w)
print("  count %d, inside window %d" % (len(w), inn))
n1, n2 = 1+e(30)*30/(103-quad(e, 0, 30)[0]), 1+e(30)*30/(40-quad(e, 0, 30)[0])
print("  tails from 30 inside the window: powers %.2f to %.2f" % (n1, n2))

print("== FADE at the planets and the Sun, tail y^-n from 30 (lone body, no rule 6)")
for f, a in A0.items():
    for nm, r, lim in (("Mars", 1.52371*AU, 1.4e-15), ("Saturn", 9.53668*AU, 7e-15)):
        y = GMs/r**2/a; print("  %s %s y %.3g; extra/limit without fade %.2g;" % (f, nm, y, e(y)*a/lim), {n: "%.2g" % (e(30)*(30/y)**n*a/lim) for n in (1, 1.38, 2, 3)})
    y = 2.06e-7/a; print("  %s Sun pulled by Jupiter, whole-pull reading, y %.0f, limit 3.2e-15:" % (f, y), {n: "%.2g" % (e(30)*(30/y)**n*a/3.19e-15) for n in (1, 1.38, 2, 3)})
    print("  %s radius where the Sun pulls with 30 a0: %.0f AU" % (f, math.sqrt(GMs/(30*a))/AU))
sp = importlib.util.spec_from_file_location("walls", "closure_2026_12_22/KTN1_ten_agents/BREAKER/walls.py"); W = importlib.util.module_from_spec(sp); sys.dont_write_bytecode = True; sp.loader.exec_module(W)
def nu_end(Y, n=None):
    def nu(s):
        s = np.asarray(s, float); g = (s+np.sqrt(s*s+4*s))/2; x = g-s
        return 1+np.where(g > Y, 0 if n is None else x*(Y/np.maximum(g, Y))**n, x)/s
    return nu
for f, a in A0.items():
    print("  Cassini tide 1/s^2 %s: form B %.2e; tail n=2 from 30 %.2e; sharp end 30 %.2e; data 1.6e-27 +- 1.8e-27" % (f, W.cassini(W.form_b, a)[0], W.cassini(nu_end(30, 2), a)[0], W.cassini(nu_end(30), a)[0]))

print("== HEALTH of a fading pull: sign of the clock's kinetic term along the pull is f'(y)")
for n in (1.38, 2, 3):
    y = np.geomspace(30, 3e4, 4000); fp = -n*e(30)*30**n*y**(-n-1)
    print("  tail n=%g: f' at 30 = %.3f; with dust term mu_K^2, negative only at lengths below %.2f /mu_K; static coefficient 1-f' >= %.3f" % (n, fp[0], math.sqrt(-fp[0]), (1-fp).min()))
print("  1/mu_K at 1e9 per Mpc = %.0f AU" % (3.0856775815e22/1e9/AU))

print("== SHEETS")
Ms = 1.98841e30; kpc = 3.0857e19
for f, a in A0.items():
    m = 5e10*Ms; rM = math.sqrt(G*m/a); r = 300*kpc; gn = G*m/r**2; g = (gn+math.sqrt(gn**2+4*gn*a))/2
    print("  %s r_M %.2f kpc; 300 kpc: form B/Newton %.1f, in-plane flux only 1.0, with cross-sheet pull %.1f / %.1f" % (f, rM/kpc, g/gn, 1+math.log(10), 1+math.log(5e6/300)))
# orientation mean at one point: in-sheet pull 2 G m(b)/rho, radial part; and gradient of the mean potential. GM = 1, box half-width 1
R0 = 300.; q = 1.0
for r in (30., 100.):
    cos = (np.arange(200000)+.5)/200000*(1/r)          # |b| < 1
    inpl = np.sum(q/np.sqrt(r*r-(r*cos)**2)*np.sqrt(1-cos**2))*(cos[1]-cos[0])
    cross = q*math.log(R0/r)                            # -phi jump at the flux edge b = 1, weight cos db/r
    print("  r=%g in-sheet part x r^2 = %.4f; edge of the flux adds %.3f; author's 1+ln = %.3f" % (r, inpl*r*r, cross, 1+math.log(R0/r)))

print("== CONFORMAL: s = 1.5 y^2, y = cH/a0")
for n, y in (("cube at cH", 4.5), ("ball mean", 9.), ("T4", 1.5), ("T4b", 1.), ("T4c", 12*math.pi**2), ("T4d", 3/(4*math.pi)), ("T4e", 6*math.pi), ("2 pi", 2*math.pi), ("left out: sqrt(g^2+c^2H^2)-cH, a0 = 2cH", .5)):
    s = 1.5*y*y; print("  %-45s s %10.4g kappa %s" % (n, s, kap(s)))
print("== BUILD numbers")
eta = lambda a: hb*4*math.pi*G*a*a/c**7
for f, a in A0.items():
    u = a*a/(4*math.pi*G); print("  %s u %.4e; c^2/a0 %.3e m; eta %.2e;" % (f, u, c*c/a, eta(a)), {n: "%.2g" % ((m*eV)**4/(hb*c)**3/u/(64*math.pi**2)) for n, m in (("e", .511e6), ("p", 938.272e6), ("0.05eV", .05))})
print("== MADE")
for h in (.01, 1., 30.):
    v = quad(lambda t: math.sin(t)*math.cos(t)*h/math.sqrt(math.sin(t)**2+h*h*math.cos(t)**2), 0, math.pi/2, limit=400, points=[min(h, 1.)])[0]
    ck("two-level spread gives h/(1+h) at %g" % h, abs(v-e(h)) < 1e-6, "%.6f" % v)
print("  other equally plain cuts g(D) with g(0)=1, s = -int D^2 g/(int g)^3:")
for n, g in (("1/(1+D^2)^2", lambda D: (1+D*D)**-2), ("1/(1+D)^4", lambda D: (1+D)**-4), ("1/(1+D)^3.1", lambda D: (1+D)**-3.1), ("1/(1+D)^5", lambda D: (1+D)**-5), ("1-D to 1", lambda D: max(0, 1-D))):
    i0 = quad(g, 0, 1)[0]+quad(g, 1, np.inf)[0]; i2 = quad(lambda D: D*D*g(D), 0, 1)[0]+quad(lambda D: D*D*g(D), 1, np.inf, limit=500)[0]
    print("    %-14s s %.3f" % (n, -i2/i0**3))
print("FAILED" if bad else "ALL PASS", bad); sys.exit(1 if bad else 0)
