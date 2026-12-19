#!/usr/bin/env python3
"""CNG2: extend the CNG1 conditional no-go to N scalars (Part M), Galileon terms (Part G) and the
decoupling limit of vector fields (Part V). Charter: FROZEN_CRITERIA.md (committed alone first).

Units: G M = 1, a0 = 1, c = 1. Law: g = g_N nu(g_N), simple nu(y) = 1/2 + sqrt(1/4 + 1/y).
The scalar sector carries the whole acceleration (matter couples to psi = c.phi).

CNG2_MUTATE=1 (separate outputs): the deep law is replaced by the Newtonian law nu = 1, so the
restricted kinetic function f' tends to a constant (no deep regime). The M3 bite line (some
trial c^2 > 1.01 on the deep segment) must fail; exit 1. Part G's speed formula has the sign of
the cubic term flipped.
Information only; adopts nothing; no gate word moves; frozen v3s kappa = 1/2 FITTED.
"""
import json, os, sys
import numpy as np
import sympy as sp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("CNG2_MUTATE") == "1"
OUT = {}
CHECKS = []
def check(name, ok, detail=""):
    CHECKS.append(dict(name=name, ok=bool(ok), detail=detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}  {detail}")

def nu(y):
    return np.ones_like(y) if MUT else 0.5 + np.sqrt(0.25 + 1.0 / y)

MARGIN = 1.01   # one-sided bite line: superluminal means max c^2 > 1.01

# =============================================================================================
# Part M1: trial-mode dispersion from the Lagrangian, N = 2 general F (symbolic)
# =============================================================================================
print("== Part M1: trial-mode dispersion, N = 2, general F (sympy)")
# Only F's gradient and Hessian at the background enter the quadratic action, so a second-order
# Taylor expansion with fully symbolic gradient (F1, F2, F3) and symmetric Hessian (Hij) is general.
eps, g, th, P, Q, Yv = sp.symbols("epsilon g theta P Q Y", positive=True)
Fg = sp.symbols("F1 F2 F3"); Hs_ = sp.symbols("H11 H12 H13 H22 H23 H33")
Hm = sp.Matrix([[Hs_[0], Hs_[1], Hs_[2]], [Hs_[1], Hs_[3], Hs_[4]], [Hs_[2], Hs_[4], Hs_[5]]])
n1, n2 = sp.cos(th), sp.sin(th)
Y0 = sp.Matrix([g ** 2 * n1 ** 2, g ** 2 * n1 * n2, g ** 2 * n2 ** 2])
def Ftaylor(Yvec):
    d = sp.Matrix(Yvec) - Y0
    return (sp.Matrix(Fg).T * d)[0] + sp.Rational(1, 2) * (d.T * Hm * d)[0]
dx = [g * n1 + eps * n1 * P, g * n2 + eps * n2 * P]
dt = [eps * n1 * Q, eps * n2 * Q]
Yp = [dx[0] ** 2 - dt[0] ** 2, dx[0] * dx[1] - dt[0] * dt[1], dx[1] ** 2 - dt[1] ** 2]
L = -Ftaylor(Yp)
L2 = sp.expand(sp.diff(L, eps, 2).subs(eps, 0) / 2)
Kt = sp.diff(L2, Q, 2) / 2          # coefficient of Q^2
Kx = -sp.diff(L2, P, 2) / 2         # minus coefficient of P^2
c2_trial = Kx / Kt
vv = sp.Matrix([n1 ** 2, n1 * n2, n2 ** 2])
fp = (sp.Matrix(Fg).T * vv)[0]; fpp = (vv.T * Hm * vv)[0]
target = 1 + 2 * g ** 2 * fpp / fp
diffM1 = sp.simplify(sp.together(c2_trial - target))
check("M1 N=2 general F (symbolic gradient + Hessian): c2_trial == 1 + 2Y f''/f'", diffM1 == 0, f"residual {diffM1}")
# also by explicit non-polynomial functions, differentiated in full (guards against Taylor artefacts)
rng = np.random.default_rng(20261219)
y11, y12, y22 = sp.symbols("y11 y12 y22")
worst = 0.0
for trial in range(5):
    cf = rng.uniform(-1, 1, 6)
    Fx = y11 + y22 + cf[0] * y12 + cf[1] * y11 ** 2 + cf[2] * y12 ** 2 + cf[3] * y11 * y22 + cf[4] * sp.exp(cf[5] * y11 * y22)
    gv, tv = 0.7, 0.4 + trial * 0.3
    m1, m2 = np.cos(tv), np.sin(tv)
    dxe = [gv * m1 + eps * m1 * P, gv * m2 + eps * m2 * P]; dte = [eps * m1 * Q, eps * m2 * Q]
    Le = -Fx.subs({y11: dxe[0] ** 2 - dte[0] ** 2, y12: dxe[0] * dxe[1] - dte[0] * dte[1], y22: dxe[1] ** 2 - dte[1] ** 2}, simultaneous=True)
    Le2 = sp.diff(Le, eps, 2).subs(eps, 0) / 2
    av = float((-sp.diff(Le2, P, 2) / 2) / (sp.diff(Le2, Q, 2) / 2))
    fe = Fx.subs({y11: Yv * m1 ** 2, y12: Yv * m1 * m2, y22: Yv * m2 ** 2}, simultaneous=True)
    bv = float((1 + 2 * Yv * sp.diff(fe, Yv, 2) / sp.diff(fe, Yv)).subs(Yv, gv ** 2))
    worst = max(worst, abs(av - bv))
check("M1 N=2 explicit random F (5 draws, incl. exp terms)", worst < 1e-10, f"max |diff| {worst:.2e}")

# N = 3 random polynomial
print("== Part M1: N = 3 random polynomial")
z = sp.symbols("z0:6")  # Y11 Y12 Y13 Y22 Y23 Y33
nv = np.array([0.3, -0.5, 0.8]); nv = nv / np.linalg.norm(nv)
cfs = rng.uniform(-1, 1, 12)
F3 = z[0] + z[3] + z[5] + cfs[0] * z[1] + cfs[1] * z[2] * z[4] + cfs[2] * z[0] ** 2 + cfs[3] * z[1] * z[5] \
     + cfs[4] * z[4] ** 2 + cfs[5] * z[0] * z[3] * z[5] + cfs[6] * z[2] ** 2 + cfs[7] * z[3] ** 3
gg = 0.6
dx3 = [gg * nv[i] + eps * nv[i] * P for i in range(3)]
dt3 = [eps * nv[i] * Q for i in range(3)]
Ym = lambda i, j: dx3[i] * dx3[j] - dt3[i] * dt3[j]
L3 = -F3.subs({z[0]: Ym(0, 0), z[1]: Ym(0, 1), z[2]: Ym(0, 2), z[3]: Ym(1, 1), z[4]: Ym(1, 2), z[5]: Ym(2, 2)})
L32 = sp.diff(L3, eps, 2).subs(eps, 0) / 2
c2a = float((-sp.diff(L32, P, 2) / 2) / (sp.diff(L32, Q, 2) / 2))
f3 = F3.subs({z[0]: Yv * nv[0] ** 2, z[1]: Yv * nv[0] * nv[1], z[2]: Yv * nv[0] * nv[2], z[3]: Yv * nv[1] ** 2,
              z[4]: Yv * nv[1] * nv[2], z[5]: Yv * nv[2] ** 2})
c2b = float((1 + 2 * Yv * sp.diff(f3, Yv, 2) / sp.diff(f3, Yv)).subs(Yv, gg ** 2))
check("M1 N=3 random polynomial: trial formula", abs(c2a - c2b) < 1e-10, f"{c2a:.12f} vs {c2b:.12f}")
OUT["M1"] = dict(N2_general=str(diffM1), N2_explicit_maxdiff=worst, N3=[c2a, c2b])

# =============================================================================================
# Part M3: deep law + field equation along a fixed ray => f' ∝ sqrt(Y) => c2_trial = 2
# =============================================================================================
print("== Part M3: deep-regime growth along the ray (sympy)")
GM, a0, cn, gs = sp.symbols("GM a0 cn gs", positive=True)
# field eq contracted with n: 2 g f'(Y) = 2 (c.n) GM / r^2 ; deep law: g (c.n) = sqrt(GM a0)/r
r = sp.symbols("r", positive=True)
gdeep = sp.sqrt(GM * a0) / (r * cn)
fprime_of_r = cn * GM / (r ** 2 * gdeep)          # f' = (c.n) GM / (r^2 g)
Ysym = sp.symbols("Ysym", positive=True)
rsol = sp.solve(sp.Eq(gdeep ** 2, Ysym), r)[0]
fprime_Y = sp.simplify(fprime_of_r.subs(r, rsol))
ratio = sp.simplify(2 * Ysym * sp.diff(fprime_Y, Ysym) / fprime_Y)
check("M3 f'(Y) = (c.n)^3 sqrt(Y)/a0 along a fixed ray", sp.simplify(fprime_Y - cn ** 3 * sp.sqrt(Ysym) / a0) == 0, f"f' = {fprime_Y}")
check("M3 deep c2_trial = 1 + 2Y f''/f' = 2", sp.simplify(1 + ratio - 2) == 0, f"2Yf''/f' = {ratio}")
OUT["M3"] = dict(fprime=str(fprime_Y), c2_trial_deep=str(1 + ratio))

# =============================================================================================
# Part M families and adversarial search: numerical backgrounds, full coupled-mode speeds
# =============================================================================================
print("== Part M: 2-field families (P-U test) and adversarial search")
gN = np.logspace(1, -6, 1400)          # g_N from 10 to 1e-6 (r from 0.32 to 1000)
acc = gN * nu(gN)
DEEP = gN < 1e-2

def modes(gvec, Hgrad, Hhess):
    """A, B for L = -F(Y), gradient over (Y11, Y12, Y22), background gradient (u, v)."""
    u, v = gvec
    A = np.array([[Hgrad[0], Hgrad[1] / 2], [Hgrad[1] / 2, Hgrad[2]]])
    J = np.array([[2 * u, 0], [v, u], [0, 2 * v]])
    B = A + 0.5 * J.T @ Hhess @ J
    return A, B

def speeds(A, B):
    w = np.linalg.eigvalsh(A)
    if w.min() <= 0:
        return None, "ghost (A not positive definite)"
    Lc = np.linalg.cholesky(A); Li = np.linalg.inv(Lc)
    lam = np.linalg.eigvalsh(Li @ B @ Li.T)
    if lam.min() <= 0:
        return None, "gradient instability (B not positive definite)"
    return lam, "healthy"

Ys = sp.symbols("Y11 Y12 Y22")
def family(Pexpr, c, label):
    """F = h(Y11) + Y22 + P(Y); h' fixed pointwise by the law; returns diagnostics."""
    c1, c2 = c
    gP = [sp.lambdify(Ys, sp.diff(Pexpr, s)) for s in Ys]
    hP = [[sp.lambdify(Ys, sp.diff(Pexpr, s1, s2)) for s2 in Ys] for s1 in Ys]
    def Pg(u, v):
        u = np.asarray(u, float); v = np.asarray(v, float)
        return [np.broadcast_to(np.asarray(fn(u * u, u * v, v * v), float), np.broadcast(u, v).shape) for fn in gP]
    def Ph(u, v): return np.array([[float(fn(u * u, u * v, v * v)) for fn in row] for row in hP])
    def E2res(u, v, gn):
        pg = Pg(u, v)
        return 2 * v + pg[1] * u + 2 * pg[2] * v - 2 * c2 * gn
    us, vs, Hs = [], [], []
    uprev = aprev = None
    for gn, a in zip(gN, acc):
        if abs(c2) > 1e-12:
            fn = lambda u: float(E2res(u, (a - c1 * u) / c2, gn))
            u = None
            if uprev is not None:
                ref = uprev * a / aprev
                lo, hi = 0.8 * ref, 1.25 * ref
                if np.sign(fn(lo)) != np.sign(fn(hi)):
                    u = brentq(fn, lo, hi, xtol=1e-16 * a, rtol=1e-13)
            if u is None:
                umax = a / c1 if c1 > 0 else 10 * a
                grid = np.linspace(1e-9 * a, 3 * umax, 4001)
                vals = E2res(grid, (a - c1 * grid) / c2, gn)
                idx = np.where(np.sign(vals[:-1]) != np.sign(vals[1:]))[0]
                if len(idx) == 0:
                    return dict(label=label, realisable=False, reason=f"no background at g_N={gn:.3g}")
                roots = [brentq(fn, grid[i], grid[i + 1], xtol=1e-16 * a, rtol=1e-13) for i in idx]
                ref = uprev * a / aprev if uprev is not None else (a - c2 * c2 * gn) / c1
                u = min(roots, key=lambda x: abs(x - ref))
            v = (a - c1 * u) / c2
        else:
            u = a / c1
            fn = lambda v: float(E2res(u, v, gn))
            lo, hi = -10 * (abs(gn) + a), 10 * (abs(gn) + a)
            if np.sign(fn(lo)) == np.sign(fn(hi)):
                return dict(label=label, realisable=False, reason=f"no phi2 root at g_N={gn:.3g}")
            v = brentq(fn, lo, hi, xtol=1e-16 * a, rtol=1e-13)
        if u <= 0:
            return dict(label=label, realisable=False, reason="phi1' <= 0")
        pg = [float(x) for x in Pg(u, v)]
        H = (2 * c1 * gn - 2 * pg[0] * u - pg[1] * v) / (2 * u)
        us.append(u); vs.append(v); Hs.append(H); uprev, aprev = u, a
    us, vs, Hs = map(np.array, (us, vs, Hs))
    Y11 = us ** 2
    if not np.all(np.diff(Y11) < 0):
        return dict(label=label, realisable=False, reason="Y11 not monotone: h multivalued")
    if np.any(Hs <= 0):
        return dict(label=label, realisable=True, healthy=False, reason="h' <= 0 somewhere", maxc2=None)
    hpp = np.gradient(Hs, Y11)
    lmax, ltrial, status = [], [], "healthy"
    for i in range(len(gN)):
        pg = [float(x) for x in Pg(us[i], vs[i])]; ph = Ph(us[i], vs[i])
        grad = np.array([Hs[i] + pg[0], pg[1], 1 + pg[2]])
        hess = ph.copy(); hess[0, 0] += hpp[i]
        A, B = modes((us[i], vs[i]), grad, hess)
        lam, st = speeds(A, B)
        if lam is None:
            return dict(label=label, realisable=True, healthy=False, reason=f"{st} at g_N={gN[i]:.3g}", maxc2=None)
        nvec = np.array([us[i], vs[i]]); nvec /= np.linalg.norm(nvec)
        lmax.append(lam.max()); ltrial.append(nvec @ B @ nvec / (nvec @ A @ nvec))
    lmax, ltrial = np.array(lmax), np.array(ltrial)
    ang = np.arctan2(vs, us)
    rot = float(ang[DEEP].max() - ang[DEEP].min())
    rot_tail = float(abs(ang[-1] - ang[np.argmin(abs(gN - 1e-4))]))
    return dict(label=label, realisable=True, healthy=True, maxc2=float(lmax.max()),
                c2_deepest=float(lmax[-1]), trial_deepest=float(ltrial[-1]),
                trial_le_max=bool(np.all(ltrial <= lmax + 1e-9)),
                max_trial_deep=float(ltrial[DEEP].max()),
                rotation_deep_rad=rot, rotation_tail_rad=rot_tail,
                PU_exact=bool(rot < 1e-6))

def o2_family(c):
    """F = h(Y11 + Y22): phi' = c s, h'(s^2) = 1/nu (|c| = 1); direction fixed by construction."""
    c = np.array(c) / np.linalg.norm(c)
    s = acc; Yt = s ** 2
    Hs = gN / s                      # h'(Y) = g_N / s = 1/nu
    hpp = np.gradient(Hs, Yt)
    lmax, ltrial = [], []
    for i in range(len(gN)):
        u, v = c * s[i]
        grad = Hs[i] * np.array([1.0, 0.0, 1.0])
        e = np.array([1.0, 0.0, 1.0]); hess = hpp[i] * np.outer(e, e)
        A, B = modes((u, v), grad, hess)
        lam, st = speeds(A, B)
        if lam is None:
            return dict(label="O2 h(Y11+Y22)", realisable=True, healthy=False, reason=st, maxc2=None)
        lmax.append(lam.max()); ltrial.append(c @ B @ c / (c @ A @ c))
    lmax, ltrial = np.array(lmax), np.array(ltrial)
    return dict(label="O2 h(Y11+Y22), c=(0.6,0.8)", realisable=True, healthy=True, maxc2=float(lmax.max()),
                c2_deepest=float(lmax[-1]), trial_deepest=float(ltrial[-1]), trial_le_max=bool(np.all(ltrial <= lmax + 1e-9)),
                max_trial_deep=float(ltrial[DEEP].max()), rotation_deep_rad=0.0, rotation_tail_rad=0.0, PU_exact=True)

y1, y2, y3 = Ys
fams = [o2_family((0.6, 0.8)),
        family(sp.Integer(0), (1.0, 1.0), "decoupled h(Y11)+Y22, c=(1,1)"),
        family(0.3 * y2, (1.0, 0.0), "linear mixing +0.3 Y12, c=(1,0)"),
        family(0.2 * y2 ** 2, (1.0, 1.0), "quadratic mixing +0.2 Y12^2, c=(1,1)"),
        family(0.2 * y1 * y3, (1.0, 0.5), "cross +0.2 Y11 Y22, c=(1,0.5)"),
        family(0.2 * (y1 * y3 - y2 ** 2), (1.0, 1.0), "det +0.2 det Y, c=(1,1)"),
        family(0.05 * y1 * y2, (1.0, -0.5), "mixed +0.05 Y11 Y12, c=(1,-0.5)")]
for fm in fams:
    print("  ", {k: (round(v, 6) if isinstance(v, float) else v) for k, v in fm.items()})
OUT["families"] = fams

print("== adversarial search: 200 random healthy-candidate 2-field F (seed 20261219)")
rng2 = np.random.default_rng(20261219)
monos = [y2, y2 ** 2, y1 * y3, y1 ** 2, y3 ** 2, y1 * y2, y2 * y3, y1 * y3 - y2 ** 2]
scale = [1.0, 1e-4, 1e-4, 1e-4, 1e-4, 1e-4, 1e-4, 1e-4]
adv = []
for k in range(200):
    co = rng2.uniform(-0.5, 0.5, len(monos)) * np.array(scale)
    if rng2.random() < 0.5:
        co[0] = 0.0
    Pexpr = sum(sp.Float(float(cc)) * m for cc, m in zip(co, monos))
    cvec = (rng2.uniform(0.2, 1.5), rng2.uniform(-1.5, 1.5))
    res = family(Pexpr, cvec, f"random #{k}")
    res["coeffs"] = [float(x) for x in co]; res["c"] = list(cvec)
    adv.append(res)
n_real = sum(1 for a in adv if a.get("realisable"))
n_healthy = sum(1 for a in adv if a.get("healthy"))
escapes = [a for a in adv if a.get("healthy") and a["maxc2"] <= MARGIN]
minmax = min((a["maxc2"] for a in adv if a.get("healthy")), default=None)
print(f"   realisable {n_real}/200, healthy {n_healthy}/200, escapes (healthy, max c^2 <= {MARGIN}) {len(escapes)}, "
      f"smallest max c^2 among healthy {minmax}")
lin = [a for a in adv if a.get("realisable") and a["coeffs"][0] != 0.0]
lin_ghost = sum(1 for a in lin if not a.get("healthy"))
OUT["adversarial"] = dict(n=200, realisable=n_real, healthy=n_healthy, escapes=len(escapes),
                          smallest_maxc2_healthy=minmax, linear_Y12_realisable=len(lin), linear_Y12_unhealthy=lin_ghost,
                          deepest_c2_range=[min((a["c2_deepest"] for a in adv if a.get("healthy")), default=None),
                                            max((a["c2_deepest"] for a in adv if a.get("healthy")), default=None)],
                          max_rotation_deep=max((a["rotation_deep_rad"] for a in adv if a.get("healthy")), default=None),
                          runs=adv)

healthy_fams = [fm for fm in fams if fm.get("healthy")]
m3_bite = all(fm["max_trial_deep"] > MARGIN for fm in healthy_fams) and len(healthy_fams) > 0
check("M3 bite: every healthy family has a trial c^2 > 1.01 on the deep segment", m3_bite,
      f"min over families {min((fm['max_trial_deep'] for fm in healthy_fams), default=None)}")
check("M2 numeric: trial c^2 <= largest mode c^2 everywhere (all healthy runs)",
      all(fm["trial_le_max"] for fm in healthy_fams + [a for a in adv if a.get("healthy")]))
famM_super = all(fm["maxc2"] > MARGIN for fm in healthy_fams)
PU_all = all(fm["PU_exact"] for fm in healthy_fams)
OUT["M_summary"] = dict(healthy_families=len(healthy_fams), all_superluminal=famM_super, PU_exact_all=PU_all,
                        PU_exact=[(fm["label"], fm["PU_exact"], fm["rotation_deep_rad"], fm["rotation_tail_rad"]) for fm in healthy_fams])

# =============================================================================================
# Part G: P(X) + Galileons (static spherical); e_n structure
# =============================================================================================
print("== Part G1: Galileon terms cannot carry the deep law (sympy)")
rr, pp, yy = sp.symbols("r p y", positive=True)
pi = sp.Function("pi")
y_r = pi(rr).diff(rr) / rr
e1 = pi(rr).diff(rr, 2) + 2 * y_r
e2 = 2 * pi(rr).diff(rr, 2) * y_r + y_r ** 2
e3 = pi(rr).diff(rr, 2) * y_r ** 2
ok_td = all(sp.simplify(lhs - rhs) == 0 for lhs, rhs in [
    (e1, sp.diff(rr ** 3 * y_r, rr) / rr ** 2), (e2, sp.diff(rr ** 3 * y_r ** 2, rr) / rr ** 2),
    (e3, sp.diff(rr ** 3 * y_r ** 3, rr) / (3 * rr ** 2))])
check("G1 static e_n(pi'', y, y) are total derivatives (1/r^2)(r^3 y^n)'/n-type; e_4 = 0 (time eigenvalue 0)", ok_td)
Msym = sp.symbols("M", positive=True)
ydeep = sp.sqrt(Msym) / rr ** 2      # GM = M, a0 = 1: pi' = sqrt(M)/r
u_ = sp.symbols("u", positive=True)  # u = M/r^2: P'(X) depends on (M, r) only through u
terms = {"cubic (a2 y^2)": ydeep ** 2, "quartic (a3 y^3/3)": ydeep ** 3 / 3}
g1 = {}
for nm, t in terms.items():
    rel = sp.simplify(rr ** 3 * t / Msym)        # contribution relative to the source GM
    rel_u = sp.simplify(rel.subs(Msym, u_ * rr ** 2))
    dep_r = sp.simplify(sp.diff(rel_u, rr))       # nonzero: cannot be absorbed into P'(X(u))
    lim = sp.limit(rel_u, rr, sp.oo)
    g1[nm] = dict(relative=str(rel), at_fixed_u_depends_on_r=str(dep_r != 0), large_r_limit=str(lim))
    print(f"   {nm}: relative to source = {rel}; at fixed u = M/r^2 depends on r: {dep_r != 0}; r->oo: {lim}")
check("G1 each Galileon term has an (M, r) scaling no P'(X) can absorb, and vanishes relative to the source at large r",
      all(v["at_fixed_u_depends_on_r"] == "True" and v["large_r_limit"] == "0" for v in g1.values()))
OUT["G1"] = g1

print("== Part G2: radial/angular speeds of P(X) + Galileons on the law's background")
rg = np.logspace(-1, 4, 5000)
gNr = 1 / rg ** 2
pi1 = gNr * nu(gNr)                                   # pi' = law
pi2 = np.gradient(pi1, rg)                            # pi''
Xg = -0.5 * pi1 ** 2
yg = pi1 / rg
sgn = -1.0 if MUT else 1.0
grid = [-1.0, -0.1, 0.0, 0.1, 1.0]
G2 = []
for a2 in grid:
    for a3 in grid:
        for a4 in grid:
            Pp = (1 / rg ** 3 - a2 * yg ** 2 - a3 * yg ** 3 / 3) / yg
            Ppp = np.gradient(Pp, Xg)
            Kt = Pp + a2 * (pi2 + 2 * yg) + a3 * (2 * pi2 * yg + yg ** 2) + a4 * (pi2 * yg ** 2)
            Kr = Pp + 2 * Xg * Ppp + sgn * a2 * (2 * yg) + a3 * yg ** 2
            KO = Pp + a2 * (pi2 + yg) + a3 * (pi2 * yg)
            healthy = bool(np.all(Pp > 0) and np.all(Kt > 0) and np.all(Kr > 0) and np.all(KO > 0))
            cr, cO = Kr / Kt, KO / Kt
            G2.append(dict(a2=a2, a3=a3, a4=a4, healthy=healthy, max_c2=float(max(cr.max(), cO.max())),
                           cr2_large_r=float(cr[-1]), cO2_large_r=float(cO[-1]),
                           escape=healthy and max(cr.max(), cO.max()) <= MARGIN))
nh = sum(g["healthy"] for g in G2); nesc = sum(g["escape"] for g in G2)
crl = [g["cr2_large_r"] for g in G2 if g["healthy"]]
print(f"   grid 125: healthy {nh}, escapes {nesc}; large-r c_r^2 over healthy points: {min(crl) if crl else None:.6f}..{max(crl) if crl else None:.6f}")
check("G2 every healthy grid point is superluminal somewhere (no Part-G escape)", nh > 0 and nesc == 0,
      f"healthy {nh}/125, escapes {nesc}")
OUT["G2"] = dict(healthy=nh, escapes=nesc, cr2_large_r_range=[min(crl) if crl else None, max(crl) if crl else None], grid=G2)

# =============================================================================================
# Part V: decoupling limit. Kinetic gravity braiding P(X) + G3(X) box(pi): principal symbol
# =============================================================================================
print("== Part V: P(X) + G3(X) box(pi) (decoupling-limit cubic sector), principal symbol (sympy)")
t, R, TH = sp.symbols("t r theta", positive=True)
ph = sp.Function("phi")(t, R, TH)
X0, Px, Pxx, b, m = sp.symbols("X0 Px Pxx b m")
q1, q2, q3 = sp.symbols("q1 q2 q3")       # background pi', pi'', pi'''
def Xof(f):
    return -sp.Rational(1, 2) * (-f.diff(t) ** 2 + f.diff(R) ** 2 + f.diff(TH) ** 2 / R ** 2)
def boxof(f):
    return -f.diff(t, 2) + sp.diff(R ** 2 * f.diff(R), R) / R ** 2 + sp.diff(sp.sin(TH) * f.diff(TH), TH) / (R ** 2 * sp.sin(TH))
def principal(G3):
    """Coefficients of phi_tt, phi_rr, phi_thth in the linearised EOM about a static pi0(r)."""
    pi0 = sp.Function("pi0")(R)
    e = sp.symbols("e")
    Fn = sp.Function("Fn")(t, R, TH)
    Xf = Xof(Fn)
    Pf = Px * (Xf - X0) + Pxx / 2 * (Xf - X0) ** 2
    Ld = R ** 2 * sp.sin(TH) * (Pf + G3(Xf) * boxof(Fn))
    eq = sp.euler_equations(Ld, [Fn], [t, R, TH])[0].lhs
    eq = eq.subs(Fn, pi0 + e * ph).doit()
    lin = sp.expand(sp.diff(eq, e).subs(e, 0))
    subsbg = {pi0.diff(R, 3): q3, pi0.diff(R, 2): q2, pi0.diff(R): q1}
    co = {}
    for nm, d in [("tt", ph.diff(t, 2)), ("rr", ph.diff(R, 2)), ("thth", ph.diff(TH, 2))]:
        cexp = lin.coeff(d)
        co[nm] = sp.simplify(cexp.subs(subsbg).subs(X0, -q1 ** 2 / 2))
    return co
def noether(G3):
    """Shift current r^2 J = dL/dpi' - d/dr dL/dpi'' of the static reduced Lagrangian, with P(X) = PX * X
    (N depends on P only through P'(X) = PX)."""
    pr, pr2, PXs = sp.symbols("pr pr2 PX")
    Xs = -pr ** 2 / 2
    Ls = R ** 2 * (PXs * Xs + G3(Xs) * (pr2 + 2 * pr / R))
    dLdp = sp.diff(Ls, pr)
    dLdpp = sp.diff(Ls, pr2)
    ddr = sp.diff(dLdpp, R) + sp.diff(dLdpp, pr) * pr2
    return sp.simplify(dLdp - ddr), pr, pr2, PXs

V = []
cross = None
for (bb, mm) in [(0.1, 1), (-0.1, 1), (1.0, 1), (-1.0, 1), (0.1, sp.Rational(1, 2)), (-0.1, sp.Rational(1, 2)),
                 (0.1, sp.Rational(3, 2)), (-0.1, sp.Rational(3, 2)), (0.1, 2), (-0.1, 2)]:
    G3 = (lambda X, bb=bb, mm=mm: bb * X if mm == 1 else bb * (-X) ** mm)
    N, pr, pr2, PXs = noether(G3)
    PXsol = sp.solve(sp.Eq(N, -1), PXs)[0]          # canonical: N = -r^2 pi' = -GM = -1
    PXf = sp.lambdify((R, pr, pr2), PXsol, "numpy")
    print(f"   b={bb}, m={mm}: r^2 J -> P_X = {PXsol}")
    PXv = np.array(PXf(rg, pi1, pi2), dtype=float)
    PXXv = np.gradient(PXv, Xg)
    co = principal(G3)
    fns = {k: sp.lambdify((R, TH, q1, q2, q3, Px, Pxx), v, "numpy") for k, v in co.items()}
    pi3 = np.gradient(pi2, rg)
    Ctt = np.array(fns["tt"](rg, 1.0, pi1, pi2, pi3, PXv, PXXv), dtype=float) * np.ones_like(rg)
    Crr = np.array(fns["rr"](rg, 1.0, pi1, pi2, pi3, PXv, PXXv), dtype=float) * np.ones_like(rg)
    Cth = np.array(fns["thth"](rg, 1.0, pi1, pi2, pi3, PXv, PXXv), dtype=float) * np.ones_like(rg)
    cr2 = -Crr / Ctt; cO2 = -Cth * rg ** 2 / Ctt
    healthy = bool(np.all(PXv > 0) and np.all(Ctt < 0) and np.all(Crr > 0) and np.all(Cth > 0))
    rec = dict(b=float(bb), m=str(mm), healthy=healthy, max_c2=float(max(cr2.max(), cO2.max())),
               cr2_large_r=float(cr2[-1]), cO2_large_r=float(cO2[-1]), escape=healthy and max(cr2.max(), cO2.max()) <= MARGIN)
    V.append(rec)
    print("  ", rec)
    if bb == 0.1 and mm == 1:
        cross = (cr2, cO2)
# cross-check: cubic Galileon via e_n with a2 = 2b (static bracket r^3[P' y + 2b y^2] = GM)
a2x = 0.2
Ppx = (1 / rg ** 3 - a2x * yg ** 2) / yg
Pppx = np.gradient(Ppx, Xg)
Ktx = Ppx + a2x * (pi2 + 2 * yg); Krx = Ppx + 2 * Xg * Pppx + a2x * 2 * yg; KOx = Ppx + a2x * (pi2 + yg)
dcr = np.max(np.abs(Krx / Ktx - cross[0])); dcO = np.max(np.abs(KOx / Ktx - cross[1]))
check("V/G cross-check: cubic Galileon speeds agree between e_n method and principal symbol", max(dcr, dcO) < 1e-6,
      f"max |diff| c_r^2 {dcr:.2e}, c_Omega^2 {dcO:.2e}")
nVh = sum(v["healthy"] for v in V); nVesc = sum(v["escape"] for v in V)
check("V every healthy KGB point is superluminal somewhere (no escape)", nVh > 0 and nVesc == 0, f"healthy {nVh}/{len(V)}, escapes {nVesc}")
OUT["V"] = dict(points=V, healthy=nVh, escapes=nVesc, cross_check_maxdiff=[float(dcr), float(dcO)],
                not_evaluated="general G4(X), G5(X) Proca couplings and BIMOND")

# =============================================================================================
# Verdict word (computed)
# =============================================================================================
M_ok = diffM1 == 0 and worst < 1e-10 and abs(c2a - c2b) < 1e-10 and m3_bite and famM_super
any_escape = len(escapes) > 0 or nesc > 0 or nVesc > 0
if not (diffM1 == 0):
    word = "NOT EVALUABLE"
elif any_escape:
    word = "CNG2-ESCAPE"
elif M_ok and PU_all and nesc == 0 and nVesc == 0 and OUT["V"]["not_evaluated"] is None:
    word = "CNG2-LORENTZ-NOGO"
elif M_ok:
    word = "CNG2-PARTIAL"
else:
    word = "CNG2-ESCAPE" if not famM_super else "CNG2-PARTIAL"
OUT["word"] = word
OUT["checks"] = CHECKS
OUT["mutation"] = MUT
npass = sum(c["ok"] for c in CHECKS)
print(f"\nchecks {npass}/{len(CHECKS)}   WORD: {word}")
json.dump(OUT, open(os.path.join(HERE, "cng2_results_MUTATE.json" if MUT else "cng2_results.json"), "w"), indent=1, default=str)
sys.exit(0 if npass == len(CHECKS) else 1)
