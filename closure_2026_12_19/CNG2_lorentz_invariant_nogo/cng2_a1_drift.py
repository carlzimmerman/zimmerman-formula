#!/usr/bin/env python3
"""CNG2 addendum A1 (CHARTER_ADDENDUM_A1.md, committed alone first): drift-free bound for N scalars.

M4a  B (radial fluctuation matrix) = Hessian of Psi(G) = F(GG^T)/2, and grad Psi = A G  (sympy, general F, N = 2).
M4b  differentiated field equation B G' = c                                          (numerical, CNG2 families).
M4c  lambda_max >= a / (y a') = 1/(dln a/dln y) at every radius                      (numerical check of the Lean bound).
The solver is the frozen CNG2 solver (cng2_lorentz_nogo.py), copied here unchanged except that derivatives
along the solution use a 4th-order stencil in ln g_N (the bound is an equality for one field, so the
frozen 2nd-order differences are too coarse for the registered 1e-6 tolerance); the check runs on interior
points (two at each end excluded).

CNG2A1_MUTATE=1 (separate outputs): Newtonian law nu = 1; the bound equals 1 everywhere and the M4 bite line
(bound > 1.01 somewhere) must fail; exit 1.
Information only; adopts nothing; no gate word moves; frozen v3s kappa = 1/2 FITTED.
"""
import json, os, sys
import numpy as np
import sympy as sp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("CNG2A1_MUTATE") == "1"
CHECKS = []
def check(name, ok, detail=""):
    CHECKS.append(dict(name=name, ok=bool(ok), detail=detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}  {detail}")
def nu(y):
    return np.ones_like(y) if MUT else 0.5 + np.sqrt(0.25 + 1.0 / y)
OUT = {"mutation": MUT}

# ---------------------------------------------------------------- M4a (symbolic)
print("== M4a: B = Hessian of Psi(G) = F(GG^T)/2, grad Psi = A G  (general F via symbolic gradient + Hessian)")
G1, G2, w1, w2, t = sp.symbols("G1 G2 w1 w2 t", real=True)
Fg = sp.symbols("F1 F2 F3"); Hs_ = sp.symbols("H11 H12 H13 H22 H23 H33")
Hm = sp.Matrix([[Hs_[0], Hs_[1], Hs_[2]], [Hs_[1], Hs_[3], Hs_[4]], [Hs_[2], Hs_[4], Hs_[5]]])
Y0 = sp.Matrix([G1 ** 2, G1 * G2, G2 ** 2])
def Ftay(Yv):
    d = sp.Matrix(Yv) - Y0
    return (sp.Matrix(Fg).T * d)[0] + sp.Rational(1, 2) * (d.T * Hm * d)[0]
Gt = [G1 + t * w1, G2 + t * w2]
Psi = sp.Rational(1, 2) * Ftay([Gt[0] ** 2, Gt[0] * Gt[1], Gt[1] ** 2])
gradPsi_w = sp.diff(Psi, t).subs(t, 0)                      # w . grad Psi
hessPsi_ww = sp.diff(Psi, t, 2).subs(t, 0)                  # w^T Hess Psi w
A = sp.Matrix([[Fg[0], Fg[1] / 2], [Fg[1] / 2, Fg[2]]])
J = sp.Matrix([[2 * G1, 0], [G2, G1], [0, 2 * G2]])
B = A + sp.Rational(1, 2) * J.T * Hm * J
wv = sp.Matrix([w1, w2]); Gv = sp.Matrix([G1, G2])
r1 = sp.expand(gradPsi_w - (wv.T * A * Gv)[0])
r2 = sp.expand(hessPsi_ww - (wv.T * B * wv)[0])
check("M4a grad Psi = A G (general F)", r1 == 0, f"residual {r1}")
check("M4a Hess Psi = B, the radial fluctuation matrix of CNG2 M1 (general F)", r2 == 0, f"residual {r2}")

# ---------------------------------------------------------------- frozen CNG2 solver (copied)
gN = np.logspace(1, -6, 1400)
acc = gN * nu(gN)
lng = np.log(gN)
def dlog(f):
    """d f / d ln g_N: 4th-order central stencil (uniform in ln g_N), 2nd order at the two end points."""
    f = np.asarray(f, float); h = lng[1] - lng[0]
    d = np.gradient(f, lng, edge_order=2)
    d[2:-2] = (-f[4:] + 8 * f[3:-1] - 8 * f[1:-3] + f[:-4]) / (12 * h)
    return d

def modes(gvec, Hgrad, Hhess):
    u, v = gvec
    A_ = np.array([[Hgrad[0], Hgrad[1] / 2], [Hgrad[1] / 2, Hgrad[2]]])
    J_ = np.array([[2 * u, 0], [v, u], [0, 2 * v]])
    return A_, A_ + 0.5 * J_.T @ Hhess @ J_

def speeds(A_, B_):
    if np.linalg.eigvalsh(A_).min() <= 0:
        return None, "ghost"
    Li = np.linalg.inv(np.linalg.cholesky(A_))
    lam = np.linalg.eigvalsh(Li @ B_ @ Li.T)
    if lam.min() <= 0:
        return None, "gradient instability"
    return lam, "healthy"

Ys = sp.symbols("Y11 Y12 Y22")
def family(Pexpr, c, label):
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
                    return dict(label=label, realisable=False)
                roots = [brentq(fn, grid[i], grid[i + 1], xtol=1e-16 * a, rtol=1e-13) for i in idx]
                ref = uprev * a / aprev if uprev is not None else (a - c2 * c2 * gn) / c1
                u = min(roots, key=lambda x: abs(x - ref))
            v = (a - c1 * u) / c2
        else:
            u = a / c1
            fn = lambda v: float(E2res(u, v, gn))
            lo, hi = -10 * (abs(gn) + a), 10 * (abs(gn) + a)
            if np.sign(fn(lo)) == np.sign(fn(hi)):
                return dict(label=label, realisable=False)
            v = brentq(fn, lo, hi, xtol=1e-16 * a, rtol=1e-13)
        if u <= 0:
            return dict(label=label, realisable=False)
        pg = [float(x) for x in Pg(u, v)]
        H = (2 * c1 * gn - 2 * pg[0] * u - pg[1] * v) / (2 * u)
        us.append(u); vs.append(v); Hs.append(H); uprev, aprev = u, a
    us, vs, Hs = map(np.array, (us, vs, Hs))
    Y11 = us ** 2
    if not np.all(np.diff(Y11) < 0):
        return dict(label=label, realisable=False)
    if np.any(Hs <= 0):
        return dict(label=label, realisable=True, healthy=False)
    hpp = dlog(Hs) / dlog(Y11)
    AB = []
    for i in range(len(gN)):
        pg = [float(x) for x in Pg(us[i], vs[i])]; ph = Ph(us[i], vs[i])
        grad = np.array([Hs[i] + pg[0], pg[1], 1 + pg[2]])
        hess = ph.copy(); hess[0, 0] += hpp[i]
        A_, B_ = modes((us[i], vs[i]), grad, hess)
        if speeds(A_, B_)[0] is None:
            return dict(label=label, realisable=True, healthy=False)
        AB.append((A_, B_))
    return dict(label=label, realisable=True, healthy=True, G=np.stack([us, vs], 1), AB=AB, c=np.array(c, float))

def o2_family(c):
    c = np.array(c) / np.linalg.norm(c)
    s = acc; Yt = s ** 2; Hs = gN / s
    hpp = dlog(Hs) / dlog(Yt)
    AB = []
    for i in range(len(gN)):
        u, v = c * s[i]
        e = np.array([1.0, 0.0, 1.0])
        A_, B_ = modes((u, v), Hs[i] * e, hpp[i] * np.outer(e, e))
        if speeds(A_, B_)[0] is None:
            return dict(label="O2", realisable=True, healthy=False)
        AB.append((A_, B_))
    return dict(label="O2 h(Y11+Y22), c=(0.6,0.8)", realisable=True, healthy=True,
                G=np.outer(s, c), AB=AB, c=c)

def analyse(run):
    """M4b residual and M4c bound check on interior points."""
    G = run["G"]; c = run["c"]
    a = sum(G[:, k] * c[k] for k in range(G.shape[1]))
    ap = dlog(a) / gN                              # a' = da/dy
    Gp = np.stack([dlog(G[:, k]) / gN for k in range(G.shape[1])], 1)
    lam = np.array([speeds(A_, B_)[0].max() for A_, B_ in run["AB"]])
    bound = a / (gN * ap)
    I = slice(2, -2)
    resid = np.array([np.linalg.norm(B_ @ Gp[i] - c) / np.linalg.norm(c) for i, (A_, B_) in enumerate(run["AB"])])
    fieldres = np.array([np.linalg.norm(A_ @ G[i] - gN[i] * c) / (gN[i] * np.linalg.norm(c)) for i, (A_, B_) in enumerate(run["AB"])])
    viol = (bound[I] - lam[I]) / bound[I]
    return dict(label=run["label"], min_bound=float(bound[I].min()), bound_deepest=float(bound[-3]),
                lam_min=float(lam[I].min()), lam_deepest=float(lam[-3]),
                bound_holds=bool(np.all(viol <= 1e-6)), worst_violation=float(viol.max()),
                superluminal_every_radius=bool(np.all(lam[I] > 1)),
                max_BGp_minus_c=float(resid[I].max()), max_AG_minus_yc=float(fieldres.max()),
                bound_gt_margin_somewhere=bool(np.any(bound[I] > 1.01)))

y1, y2, y3 = Ys
print("== M4b/M4c on the seven CNG2 families")
runs = [o2_family((0.6, 0.8)),
        family(sp.Integer(0), (1.0, 1.0), "decoupled h(Y11)+Y22, c=(1,1)"),
        family(0.3 * y2, (1.0, 0.0), "linear mixing +0.3 Y12, c=(1,0)"),
        family(0.2 * y2 ** 2, (1.0, 1.0), "quadratic mixing +0.2 Y12^2, c=(1,1)"),
        family(0.2 * y1 * y3, (1.0, 0.5), "cross +0.2 Y11 Y22, c=(1,0.5)"),
        family(0.2 * (y1 * y3 - y2 ** 2), (1.0, 1.0), "det +0.2 det Y, c=(1,1)"),
        family(0.05 * y1 * y2, (1.0, -0.5), "mixed +0.05 Y11 Y12, c=(1,-0.5)")]
fam_res = [analyse(r) if r.get("healthy") else dict(label=r["label"], healthy=False) for r in runs]
for fr in fam_res:
    print("  ", {k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in fr.items()})

print("== M4b/M4c on the CNG2 adversarial set (same seed and draws)")
rng2 = np.random.default_rng(20261219)
monos = [y2, y2 ** 2, y1 * y3, y1 ** 2, y3 ** 2, y1 * y2, y2 * y3, y1 * y3 - y2 ** 2]
scale = [1.0, 1e-4, 1e-4, 1e-4, 1e-4, 1e-4, 1e-4, 1e-4]
adv_res = []
for k in range(200):
    co = rng2.uniform(-0.5, 0.5, len(monos)) * np.array(scale)
    if rng2.random() < 0.5:
        co[0] = 0.0
    Pexpr = sum(sp.Float(float(cc)) * m for cc, m in zip(co, monos))
    cvec = (rng2.uniform(0.2, 1.5), rng2.uniform(-1.5, 1.5))
    r = family(Pexpr, cvec, f"random #{k}")
    if r.get("healthy"):
        adv_res.append(analyse(r))
print(f"   healthy {len(adv_res)}/200")
allres = [f for f in fam_res if "bound_holds" in f] + adv_res
check("M4c numeric: lambda_max >= a/(y a') at every interior radius (1e-6 relative), all healthy runs",
      len(allres) > 0 and all(f["bound_holds"] for f in allres),
      f"runs {len(allres)}, worst relative violation {max(f['worst_violation'] for f in allres):.2e}")
check("M4b numeric: B G' = c along every healthy solution",
      all(f["max_BGp_minus_c"] < 1e-3 for f in allres),
      f"max |B G' - c|/|c| {max(f['max_BGp_minus_c'] for f in allres):.2e}; field |A G - y c| max {max(f['max_AG_minus_yc'] for f in allres):.2e}")
bite = all(f["bound_gt_margin_somewhere"] for f in allres)
check("M4 bite: bound 1/(dln a/dln y) > 1.01 somewhere on every healthy run", bite,
      f"min over runs of max bound: {min(f['min_bound'] for f in allres):.6f} (min), deepest bound range "
      f"{min(f['bound_deepest'] for f in allres):.6f}..{max(f['bound_deepest'] for f in allres):.6f}")
OUT["families"] = fam_res
OUT["adversarial"] = dict(healthy=len(adv_res), all_bound_holds=all(f["bound_holds"] for f in adv_res),
                          all_superluminal_every_radius=all(f["superluminal_every_radius"] for f in adv_res),
                          min_bound=min(f["min_bound"] for f in adv_res), worst_violation=max(f["worst_violation"] for f in adv_res),
                          lam_min=min(f["lam_min"] for f in adv_res))
OUT["superluminal_every_radius_all"] = all(f["superluminal_every_radius"] for f in allres)
OUT["checks"] = CHECKS
npass = sum(c["ok"] for c in CHECKS)
print(f"\nchecks {npass}/{len(CHECKS)}; superluminal at every interior radius in every healthy run: {OUT['superluminal_every_radius_all']}")
json.dump(OUT, open(os.path.join(HERE, "cng2_a1_results_MUTATE.json" if MUT else "cng2_a1_results.json"), "w"), indent=1)
sys.exit(0 if npass == len(CHECKS) else 1)
