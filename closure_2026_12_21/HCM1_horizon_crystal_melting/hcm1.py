"""HCM1: a ceiling on kappa from a two-dimensional crystal sheet at its melting point (FROZEN_CRITERIA.md, tests D1 to D5 and the controls).
Run: python3 hcm1.py            MUTATE=1 python3 hcm1.py   (one sideways motion per site, melting stiffness halved: must exit 1)
No data file is read; the five measured values are those of LCK3 (closure_2026_12_21/LCK_coupling_lock/LCK3_kappa_consistency/RESULT.md)."""
import math, os, sys
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.special import ive
MUT = os.environ.get("MUTATE") == "1"
pi = math.pi; bad = []
def check(name, ok, info=""):
    if not ok: bad.append(name)
    print(f"  {'pass' if ok else 'FAIL'}  {name}{'   ' + info if info else ''}")
MODES = 1 if MUT else 2                                   # sideways motions per site
KM = 8 * pi if MUT else 16 * pi                           # melting stiffness Y b^2/(k T)

print("A. The ceiling: kappa^2 = 4 pi N k/S = (1/4) (b^2/a_c) (16 pi/K) (Y/(T s)) x (motions per site)/2")
def kappa(shape, K=KM, stiff=1.0, modes=MODES, gauss=4 * pi): return math.sqrt(gauss * shape / K * stiff * modes / 2)
TRI = 2 / math.sqrt(3); TOP = kappa(TRI)
B, mu = sp.symbols("B mu", positive=True)
Y = 4 * B * mu / (B + mu)
check("Y <= B + mu: the difference is (B - mu)^2/(B + mu)", sp.simplify(B + mu - Y - (B - mu)**2 / (B + mu)) == 0)
spring = sp.Rational(8, 9); check("nearest-neighbour springs, B = 2 mu: Y/(B + mu) = 8/9", sp.simplify((Y / (B + mu)).subs(B, 2 * mu) - spring) == 0)
print(f"  any lattice, at most {TOP:.4f}; one site per b^2 {kappa(1):.4f}; triangular with springs {kappa(TRI, stiff=8/9):.4f}")
check("ceiling 0.5373, square cell 1/2, springs 0.5066", abs(TOP - 0.5 * (4/3)**0.25) < 1e-12 and abs(kappa(1) - 0.5) < 1e-12 and abs(kappa(TRI, stiff=8/9) - 0.5066) < 1e-4)
rng = np.random.default_rng(12); top = 0
def shortest2(u):                                         # Lagrange-Gauss reduction, all lattices at once: squared shortest step
    p, q = u[:, 0].copy(), u[:, 1].copy()
    for _ in range(200):
        sw = (p**2).sum(1) > (q**2).sum(1); p[sw], q[sw] = q[sw].copy(), p[sw].copy()
        m = np.rint((p * q).sum(1) / (p**2).sum(1)); q -= m[:, None] * p
        if not m.any(): break
    return np.minimum((p**2).sum(1), (q**2).sum(1)), not m.any()
u = rng.normal(size=(200000, 2, 2)); b2, done = shortest2(u); area = abs(u[:, 0, 0] * u[:, 1, 1] - u[:, 0, 1] * u[:, 1, 0]); m = len(u)
bm, mm = rng.uniform(0, 1, m), rng.uniform(0, 1, m); top = math.sqrt((4 * pi * b2 / area / (KM * rng.uniform(1, 3, m)) * 4 * bm * mm / (bm + mm)**2 / rng.uniform(1, 3, m) * MODES / 2).max())
shape = (b2 / area).max(); check("shortest step found for all 200000 random lattices; b^2/a_c never above 2/sqrt 3 = 1.1547", done and shape <= TRI + 1e-9, f"largest {shape:.4f}")
print(f"  the same lattices with random stiffness, inertia and melting: largest kappa {top:.4f}"); check("no random sheet passes the ceiling 0.5373", top <= 0.5 * (4/3)**0.25 + 1e-9)
s_site = KM / TRI
print(f"  entropy per site at least {s_site:.2f} k; on a horizon (area/4 in Planck units) a site covers at least {4*s_site:.0f} Planck areas, lattice step at least {math.sqrt(4*KM):.1f} Planck lengths")

print("D4. The defect: stress field of a dislocation, exact")
r, th, nu, Ys, b = sp.symbols("r theta nu Y b", positive=True); C = Ys * b / (4 * sp.pi)
ur = -C * (1 - nu) / Ys * sp.sin(th) * sp.log(r) + 2 * C / Ys * (sp.sin(th) + th * sp.cos(th))
ut = C * (1 - nu) / Ys * sp.cos(th) * (1 - sp.log(r)) - 2 * C / Ys * th * sp.sin(th)
err, ett, ert = sp.diff(ur, r), (sp.diff(ut, th) + ur) / r, (sp.diff(ur, th) / r + sp.diff(ut, r) - ut / r) / 2
f = Ys / (1 - nu**2); srr, stt, srt = f * (err + nu * ett), f * (ett + nu * err), Ys / (1 + nu) * ert
e1 = sp.simplify(sp.diff(srr, r) + sp.diff(srt, th) / r + (srr - stt) / r); e2 = sp.simplify(sp.diff(srt, r) + sp.diff(stt, th) / r + 2 * srt / r)
check("forces balance everywhere outside the core", e1 == 0 and e2 == 0)
ux, uy = ur * sp.cos(th) - ut * sp.sin(th), ur * sp.sin(th) + ut * sp.cos(th)
gap = [sp.simplify(q.subs(th, 2 * sp.pi) - q.subs(th, 0)) for q in (ux, uy)]; check("going once round the defect leaves a gap of exactly one step b", gap == [b, 0], str(gap))
w = (srr * err + stt * ett + 2 * srt * ert) / 2; per = sp.simplify(sp.integrate(sp.expand(sp.simplify(w)), (th, 0, 2 * sp.pi)) * r * r)
check("energy per e-fold of radius is Y b^2/(8 pi), whatever nu", sp.simplify(per - Ys * b**2 / (8 * sp.pi)) == 0, str(per))
print("  two opposite defects cost K/(4 pi) k T per e-fold; their mean square distance is finite only if 3 - K/(4 pi) < -1, i.e. K > 16 pi")
ex = lambda K: 3 - K / (4 * pi); check("control: finite at 17 pi, infinite at 15 pi", ex(17 * pi) < -1 < ex(15 * pi))

print("D3. Melting equations of Nelson and Halperin, integrated: stiffness left at the transition, in units of pi")
def rhs(l, z):
    K, y = z; q = K / (8 * pi); i0, i1 = ive(0, q), ive(1, q)          # ive carries exp(-q)
    dKi = y * y * math.exp(2 * q) * (1.5 / pi * i0 - 0.75 / pi * i1)
    return [-K * K * dKi, (2 - q) * y + 2 * pi * y * y * math.exp(1.5 * q) * i0]
melt = lambda l, z: z[1] - 0.3; melt.terminal = True        # defects take over
gone = lambda l, z: z[1] - 1e-13; gone.terminal = True      # defects have died out: the stiffness has settled
def flow(K0, c, L): return solve_ivp(rhs, (0, L), [K0, math.exp(-c * K0 / (16 * pi))], method="LSODA", rtol=1e-11, atol=1e-16, events=(melt, gone))
ends = []; steps = (1e-3, 1e-5, 1e-7, 1e-9)
print("  the transition is found only by whether the defects take over; the settled stiffness is then read just above it, at a relative distance t")
for c in (3.0, 4.0, 5.0, 6.0, 8.0, 10.0):
    lo, hi = 16 * pi, 60 * pi
    for _ in range(52):
        mid = (lo + hi) / 2; s = flow(mid, c, 3e4)
        if len(s.t_events[0]): lo = mid
        else: hi = mid
    left = []
    for t in steps:
        s = flow(hi * (1 + t), c, 1e6); left.append(s.y[0, -1] / pi if len(s.t_events[1]) else float("nan"))
    ends.append(left[-1]); print(f"  core energy {c:4.1f} k T: transition at starting stiffness {hi/pi:6.3f} pi; settled stiffness " + ", ".join(f"{v:.3f}" for v in left) + " pi at t = 1e-3, 1e-5, 1e-7, 1e-9")
check("settled stiffness at the transition is 16 pi within 2 % for every core energy", all(abs(k * pi / KM - 1) < 0.02 for k in ends))

print("D5. A small triangular sheet of springs with fixed rim, all springs stiffened by 1 + x")
n = 9; pos = {(i, j): np.array([i + j / 2, j * math.sqrt(3) / 2]) for i in range(n) for j in range(n)}
free = [p for p in pos if 0 < p[0] < n - 1 and 0 < p[1] < n - 1]; ix = {p: k for k, p in enumerate(free)}; N = len(free); D = np.zeros((2 * N, 2 * N))
for p in pos:
    for d in ((1, 0), (0, 1), (-1, 1)):
        q = (p[0] + d[0], p[1] + d[1])
        if q not in pos: continue
        e = pos[q] - pos[p]; P = np.outer(e, e)
        for u1, u2, sg in ((p, p, 1), (q, q, 1), (p, q, -1), (q, p, -1)):
            if u1 in ix and u2 in ix: D[2*ix[u1]:2*ix[u1]+2, 2*ix[u2]:2*ix[u2]+2] += sg * P
def miss(D):                                              # largest distance from form B's function, per site in k T
    l0 = np.linalg.slogdet(D)[1]; w = 0
    for x in (1e-3, 0.03, 0.3, 1.0, 3.0, 30.0, 1e3):
        dF = 0.5 * (np.linalg.slogdet(D * (1 + x))[1] - l0); first = 0.5 * np.trace(np.linalg.solve(D, D)) * x
        w = max(w, abs((dF - first) / N - (math.log1p(x) - x)))
    return w
with np.errstate(all="ignore"): worst, one = miss(D[::2, ::2] if MUT else D), miss(D[::2, ::2])
check(f"{N} sites: free energy per site beyond first order is -(x - ln(1+x)) k T", worst < 1e-10, f"largest error {worst:.1e} k T for x from 0.001 to 1000")
xx = sp.symbols("x", positive=True); tot = xx**2 / 2 - (xx - sp.log(1 + xx)); check("with Einstein's x^2/2 this gives form B: x^2/(1+x) = g_N/a0", sp.simplify(sp.diff(tot, xx) - xx**2 / (1 + xx)) == 0)
G_, k_, T_, H_, c_, hb = sp.symbols("G k T H c hbar", positive=True); R = c_ / H_; S = k_ * c_**3 * 4 * sp.pi * R**2 / (4 * G_ * hb); TH = hb * H_ / (2 * sp.pi * k_); rho = 3 * H_**2 / (8 * sp.pi * G_); V = 4 * sp.pi * R**3 / 3
check("horizon: T S = rho c^2 V, and T s = energy inside per horizon area", sp.simplify(TH * S - rho * c_**2 * V) == 0)

print("D1, D2. Measured kappa against the ceiling 0.5373 (LCK3 rows, total errors; the Milky Way by the side facing the ceiling)")
CE = 0.5 * (4/3)**0.25
rows = (("SPARC", .533, .087, .441, .072), ("Milky Way", .545, .115, .453, .097), ("KiDS lensing", .520, .252, .430, .209), ("MIGHTEE-HI", .444, .154, .367, .128), ("WALLABY", .266, .105, .220, .087), ("five-set mean", .456, .053, .377, .044))
word = {}
for foot, i in (("canonical", 1), ("alt", 3)):
    broken = [q[0] for q in rows if q[i] - 2 * q[i+1] > CE]; m, e = rows[-1][i], rows[-1][i+1]
    print(f"  {foot:9s} " + "  ".join(f"{q[0]} {(q[i]-CE)/q[i+1]:+.2f}" for q in rows) + "   (errors above the ceiling)")
    at = abs(m - CE) <= 2 * e and abs(m - 0.5) <= 2 * e
    word[foot] = ("BROKEN" if broken else "BELOW THE CEILING") + ("; AT THE CEILING ALLOWED" if at else "; AT THE CEILING NOT ALLOWED")
    print(f"  {foot:9s} mean {m} +- {e}: {(CE-m)/e:.2f} errors under 0.5373, {(0.5-m)/e:.2f} under 1/2, {(0.5066-m)/e:.2f} under 0.5066.  {word[foot]}")
c0, G0 = 2.99792458e8, 6.6743e-11; Hub = 67.4e3 / 3.0856775815e22
for foot, om in (("canonical", 0.6847), ("alt", 1.0)):
    a1 = c0 * math.sqrt(G0 * om * 3 * Hub**2 / (8 * pi * G0)); print(f"  {foot:9s} a0 at 1/2 {a1/2:.4e}, at the ceiling {a1*CE:.4e} m/s^2")
HL = Hub * math.sqrt(0.6847); print(f"  for the weaknesses: c H/a0 = {math.sqrt(8*pi/3)/0.5:.2f} at kappa 1/2; one thermal time 2 pi/H = {2*pi/HL/3.15576e16:.0f} Gyr")

print("Controls (each must move away from the ceiling)")
check("sound at 2c doubles it", abs(kappa(TRI, stiff=4) / TOP - 2) < 1e-12, f"{kappa(TRI, stiff=4):.3f}"); check("half the melting stiffness", abs(kappa(TRI, K=KM/2) / TOP - math.sqrt(2)) < 1e-12, f"{kappa(TRI, K=KM/2):.3f}")
check("8 pi G in place of 4 pi G", abs(kappa(TRI, gauss=8 * pi) / TOP - math.sqrt(2)) < 1e-12, f"{kappa(TRI, gauss=8*pi):.3f}")
check("counting the sites' motion energy as well", abs(kappa(TRI, modes=2 * MODES) / TOP - math.sqrt(2)) < 1e-12, f"{kappa(TRI, modes=2*MODES):.3f}")
check("springs with one sideways motion per site miss form B's function", one > 0.1, f"by {one:.3g} k T")
print(f"DATA WORD canonical {word['canonical']}; alt {word['alt']}"); print("exit", 1 if bad else 0, bad); sys.exit(1 if bad else 0)
