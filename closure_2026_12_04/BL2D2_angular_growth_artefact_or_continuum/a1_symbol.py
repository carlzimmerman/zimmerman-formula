#!/usr/bin/env python3
"""BL2D2 route A1 (FROZEN_CRITERIA.md section 2): continuum linearisation of the PN charge-velocity system
(Lagrangian a = -grad h, h = H(Pi), Pi = m / Vol) about a spherical background, for axisymmetric P_l perturbations;
the frozen-coefficient symbol and its large-K roots; the sign of h' on the blend; the planted-error twin TA.
Output: a1_symbol.out / a1_symbol.json. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import json, os, sys
sys.dont_write_bytecode = True
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT, RES = [], {}


def say(*a):
    s = " ".join(str(x) for x in a); OUT.append(s); print(s, flush=True)


# ---------------------------------------------------------------- 1. linearisation, checked by direct perturbation
a, al, eps = sp.symbols("a alpha epsilon", real=True)
Lsym = sp.Symbol("L", positive=True)
r, U, V, M = [sp.Function(n)(a) for n in ("r", "U", "V", "M")]
H = sp.Function("H")
P = sp.Function("P")(al)
Pp = sp.diff(P, al)
# Legendre: P'' = -cot(alpha) P' - L P   (P = P_l(cos alpha), L = l (l + 1))
leg = {sp.diff(P, al, 2): -sp.cos(al) / sp.sin(al) * Pp - Lsym * P}
er = sp.Matrix([sp.sin(al), sp.cos(al)])           # (rho, z)
ea = sp.Matrix([sp.cos(al), -sp.sin(al)])
X = r * er + eps * (U * P * er + V * Pp * ea)       # perturbed positions, xi = U P e_r + V P' e_alpha
F = X.jacobian(sp.Matrix([a, al]))
detF = F.det()
Pi = M * sp.sin(al) / (X[0] * (-detF))              # Pi = m / (rho |det F|), m = M(a) sin(alpha); label order flips sign
h = H(Pi)
gl = sp.Matrix([sp.diff(h, a), sp.diff(h, al)])
acc = -(F.T).inv() * gl
d_acc = sp.diff(acc, eps).subs(eps, 0)
d_acc = d_acc.subs(leg).doit().subs(leg)
ar = sp.simplify((d_acc.T * er)[0])
aa = sp.simplify((d_acc.T * ea)[0])
# predicted: background Pi0 = M / (r^2 r_a); c2 = Pi0 H'(Pi0); h_r = H'(Pi0) Pi0_r; d_r = (1 / r_a) d_a
Pi0 = M / (r ** 2 * sp.diff(r, a))
c2 = Pi0 * sp.diff(H(Pi0), a) / sp.diff(Pi0, a)
hr = sp.diff(H(Pi0), a) / sp.diff(r, a)
drr = lambda f: sp.diff(f, a) / sp.diff(r, a)
Dv = drr(r ** 2 * U) / r ** 2 - Lsym * V / r
pred_r = (drr(c2 * Dv) + hr * drr(U)) * P
pred_a = (c2 * Dv / r + hr * (U - V) / r) * Pp
chk_r = sp.simplify(sp.expand(ar - pred_r))
chk_a = sp.simplify(sp.expand(aa - pred_a))
say("1. linearisation  U'' = d_r(c^2 D) + h_r d_r U,  V'' = c^2 D / r + h_r (U - V) / r,  D = (r^2 U)_r / r^2 - L V / r")
say("   residual radial:", chk_r, "  residual tangential:", chk_a)
RES["linearisation_residuals"] = [str(chk_r), str(chk_a)]
# rigid translation (l = 1, U = V = const) is a zero mode
e0 = sp.Symbol("e0")
tr_r = (drr(c2 * Dv) + hr * drr(U)).subs({U: e0, V: e0}).subs(Lsym, 2).doit()
tr_a = (c2 * Dv / r + hr * (U - V) / r).subs({U: e0, V: e0}).subs(Lsym, 2).doit()
say("   rigid translation (l = 1, U = V = const) forces:", sp.simplify(tr_r), sp.simplify(tr_a))
RES["translation_zero_mode"] = [str(sp.simplify(tr_r)), str(sp.simplify(tr_a))]

# ---------------------------------------------------------------- 2. frozen-coefficient symbol
K, kr, rr = sp.symbols("K k_r r", positive=True)
c2s = sp.Symbol("c2", positive=True)  # stiff side, c^2 > 0 (section 3)
c2r, hrs = sp.symbols("c2_r h_r", real=True)
s = sp.Symbol("s")  # s = sigma^2


def symbol(twin=False):
    """(U, W) with W = K r V the tangential amplitude; d_r -> i k_r; L -> K^2 r^2; coefficients frozen."""
    A_ = c2r + sp.I * kr * c2s; beta = sp.I * kr + 2 / rr
    Mm = sp.Matrix([[A_ * beta + sp.I * kr * hrs, -A_ * K],
                    [K * ((-1 if twin else 1) * c2s * beta + hrs), -(-1 if twin else 1) * K ** 2 * c2s - hrs / rr]])
    return Mm


res_sym = {}
for twin in (False, True):
    Mm = symbol(twin)
    cp = sp.expand((Mm - s * sp.eye(2)).det())
    roots = sp.solve(cp, s)
    tag = "TA_twin" if twin else "system"
    say(f"2. [{tag}] characteristic polynomial in s = sigma^2: {sp.collect(cp, s)}")
    lim = {}
    for path, sub in (("k_r fixed", {}), ("k_r = kappa K", {kr: sp.Symbol("kappa", positive=True) * K})):
        out = []
        for rt in roots:
            rt2 = sp.simplify(rt.subs(sub))
            lead = sp.simplify(sp.limit(rt2 / K ** 2, K, sp.oo).subs(sp.sqrt(sp.Symbol("kappa", positive=True) ** 4 + 2 * sp.Symbol("kappa", positive=True) ** 2 + 1), sp.Symbol("kappa", positive=True) ** 2 + 1))
            if path == "k_r fixed":
                l0 = sp.limit(rt2 - lead * K ** 2, K, sp.oo) if lead != 0 else sp.limit(rt2, K, sp.oo)
            else:
                l0 = "(lower orders: numeric probe below)"
            out.append((sp.simplify(lead), l0 if isinstance(l0, str) else sp.simplify(l0)))
        lim[path] = out
        say(f"   [{tag}] {path}: roots s ~ (coef of K^2, then the K-independent part / limit):")
        for lead, l0 in out:
            say(f"      K^2 * ({lead})  +  [{l0}]")
    res_sym[tag] = {p: [[str(x), str(y)] for x, y in v] for p, v in lim.items()}
RES["symbol"] = res_sym
say("   reading: in the system the acoustic root is s = -c^2 (k_r^2 + K^2) + O(K) (sigma = +- i c |k| + O(1), real speeds)")
say("   and the other root has no K^2 term: it tends to a K-independent value (with k_r fixed: -h_r c2_r / c2).")
say("   In the twin the transverse root is s = +c^2 K^2: sigma = c K, growth rising like K (Hadamard).")
# numeric probe of max Re sigma against K for representative frozen coefficients (stiff side near the switch)
import cmath
probe = []
for twin, vals0 in ((False, {rr: 1.05, c2s: 0.05, c2r: 2.0, hrs: 5.0}), (True, {rr: 1.05, c2s: 0.05, c2r: 2.0, hrs: 5.0}),
                    (False, {rr: 1.02, c2s: 1e-4, c2r: 0.02, hrs: 50.0}), (False, {rr: 1.05, c2s: 1.0, c2r: -3.0, hrs: -40.0})):
    Mm = symbol(twin)
    rowp = []
    for Kv in (10, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8):
        best = 0.0
        for krv in (0.0, 0.3 * Kv, Kv, 3 * Kv):
            vals = dict(vals0); vals.update({K: Kv, kr: krv})
            Mn = sp.matrix2numpy(Mm.subs(vals), dtype=complex)
            import numpy as np
            for lam in np.linalg.eigvals(Mn):
                best = max(best, abs(cmath.sqrt(lam).real))
        rowp.append([Kv, best])
    probe.append(dict(twin=twin, coeffs={str(k): float(v) for k, v in vals0.items()}, maxResigma_vs_K=rowp))
    say(f"   probe {dict((str(k), float(v)) for k, v in vals0.items())} {'TA twin' if twin else 'system'}: max Re sigma (k_r = 0, 0.3K, K, 3K) at K = 1e1 ... 1e8:",
        [f"{b:.3g}" for _, b in rowp])
RES["probe"] = probe
# asymptotic reading (K -> infinity at fixed coefficients): compare K = 1e7 and 1e8
sym_bounded = all(p_["maxResigma_vs_K"][-1][1] <= 1.05 * p_["maxResigma_vs_K"][-2][1] for p_ in probe if not p_["twin"])
twin_unb = probe[1]["maxResigma_vs_K"][-1][1] >= 5 * probe[1]["maxResigma_vs_K"][-2][1]
say("   (sup over K of max Re sigma at fixed coefficients is finite in the system: radial-direction part -> h_r / (2 c),")
say("    transverse part -> sqrt(max(0, -c2_r h_r / c2)); intermediate K can show a sqrt(K) rise while c^2 k^2 < |h_r| k_r)")
RES["A1_system"] = "BOUNDED-SYMBOL" if sym_bounded else "UNBOUNDED-SYMBOL"
RES["A1_twin"] = "UNBOUNDED-SYMBOL" if twin_unb else "BOUNDED-SYMBOL"
say("   A1 system:", RES["A1_system"], "  A1 twin TA:", RES["A1_twin"])

# ---------------------------------------------------------------- 3. sign of h' (so of c^2 = Pi h')
FORM = json.load(open(os.path.join(ROOT, "action_search_2026_11_05", "AC21_smooth_3d", "iter_6_fast_decay", "form.json")))
q = sp.Symbol("q")
mins = []
for lo, hi, e in FORM["pieces"]:
    lo_, hi_ = sp.Rational(lo), sp.Rational(hi); ex = sp.sympify(e, locals={"q": q})
    poly = sp.Poly(ex, q)
    crit = [x for x in sp.Poly(sp.diff(ex, q), q).real_roots() if lo_ < x < hi_]
    pts = [lo_, hi_] + crit
    vals = [ex.subs(q, x) for x in pts]
    mn = min(vals, key=lambda v: float(v))
    zeros_inside = [x for x in poly.real_roots() if lo_ < x < hi_]
    mins.append(dict(piece=[lo, hi], min=float(mn), zeros_inside=len(zeros_inside)))
    say(f"3. f'' on ({lo}, {hi}]: min {float(mn):.6g}, zeros strictly inside: {len(zeros_inside)}")
say("   q >= 1: f'' = 1.  So h' = f''(Pi / b) >= 0 on the stiff side for every b (zero only at Pi = 0); m6: h' = 5 Pi^4 >= 0.")
say("   Soft side (Pi_0 <= 0): h = 0, the perturbation equations read U'' = V'' = 0 (ballistic; at most linear in t).")
RES["fpp_pieces"] = mins
RES["fpp_nonnegative"] = all(m["min"] >= 0 and m["zeros_inside"] == 0 for m in mins)
json.dump(RES, open(os.path.join(HERE, "a1_symbol.json"), "w"), indent=1)
open(os.path.join(HERE, "a1_symbol.out"), "w").write("\n".join(OUT) + "\n")
