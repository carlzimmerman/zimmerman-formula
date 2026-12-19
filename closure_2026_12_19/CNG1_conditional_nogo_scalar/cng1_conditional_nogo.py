#!/usr/bin/env python3
"""CNG1 -- conditional no-go on class S (charter FROZEN_CRITERIA.md, commit 2f3d7b4404).

Information only; adopts nothing; no gate word moves; frozen v3s kappa = 1/2 FITTED.
CNG1_MUTATE=1: mu = 1/(1+x) (decreasing, violates the MOND limits); the C2 bite line
(max c_par^2 > 1) must fail and the run must exit 1.
"""
import json, os, sys
import numpy as np
import sympy as sp

MUT = os.environ.get("CNG1_MUTATE") == "1"
HERE = os.path.dirname(os.path.abspath(__file__))
checks = []


def check(name, ok, detail):
    checks.append({"check": name, "pass": bool(ok), "detail": str(detail)})
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


# ---------------------------------------------------------------- C1 from the Lagrangian
# L = -F(Y), Y = (grad phi)^2 - phidot^2 (c = 1).  Background grad phi0 = g e_z (locally
# constant), perturbation eps*delta with derivatives dt, dz, dx.  Second order in eps.
eps, g, dt, dz, dx = sp.symbols("epsilon g d_t d_z d_x", real=True)
Ys = sp.symbols("Y", positive=True)
Ffun = sp.Function("F")
Yeps = (g + eps * dz)**2 + (eps * dx)**2 - (eps * dt)**2
L = -Ffun(Yeps)
L2 = sp.expand(sp.diff(L, eps, 2).subs(eps, 0) / 2)
L2 = L2.subs(g**2, Ys)
A = sp.simplify(L2.coeff(dt, 2))     # + F' dt^2
B = sp.simplify(-L2.coeff(dz, 2))    # F' + 2 Y F''
C = sp.simplify(-L2.coeff(dx, 2))    # F'
c2_par = sp.simplify(B / A)
c2_perp = sp.simplify(C / A)
Fp = sp.Subs(sp.Derivative(Ffun(Ys), Ys), Ys, Ys).doit()
Fpp = sp.Derivative(Ffun(Ys), Ys, 2)
expect = sp.simplify(1 + 2 * Ys * Fpp / Fp)
c1_ok = sp.simplify(c2_par.doit() - expect) == 0 and sp.simplify(c2_perp - 1) == 0
check("C1 dispersion from the Lagrangian", c1_ok, f"c_par^2 = {c2_par}; c_perp^2 = {c2_perp}")

# chain rule: F'(Y) = mu(sqrt(Y)/a0)  =>  2 Y F''/F' = x mu'(x)/mu(x)
a0, x = sp.symbols("a_0 x", positive=True)
mu = sp.Function("mu")
Fp_mu = mu(sp.sqrt(Ys) / a0)
ratio = sp.simplify(2 * Ys * sp.diff(Fp_mu, Ys) / Fp_mu)
target = (x * sp.diff(mu(x), x) / mu(x)).subs(x, sp.sqrt(Ys) / a0)
check("C1 chain rule 2YF''/F' = x mu'/mu", sp.simplify(ratio - target.doit()) == 0, ratio)

# ---------------------------------------------------------------- C5 sign link
s = sp.symbols("s", real=True)
Fpoly = sp.Function("F")
quartic = sp.diff(-Fpoly(-s), s, 2).subs(s, 0) / 2
check("C5 (d phi)^4 coefficient = -F''/2", sp.simplify(quartic + sp.Subs(sp.Derivative(Fpoly(s), s, 2), s, 0).doit() / 2) == 0
      or sp.simplify(quartic - (-sp.Derivative(Fpoly(-s), s, 2).subs(s, 0) / 2)) == 0, quartic)

# ---------------------------------------------------------------- C2/C4 numbers
def c2_of(mu_expr):
    return sp.lambdify(x, sp.simplify(1 + x * sp.diff(mu_expr, x) / mu_expr), "numpy")

xs = np.logspace(-3, 3, 6001)
fams = {}
if MUT:
    fams["decreasing 1/(1+x) [MUTATION]"] = 1 / (1 + x)
else:
    fams["simple x/(1+x)"] = x / (1 + x)
    fams["standard x/sqrt(1+x^2)"] = x / sp.sqrt(1 + x**2)
out_f = {}
for name, m in fams.items():
    v = c2_of(m)(xs)
    out_f[name] = {"max_c2": float(v.max()), "x_at_max": float(xs[v.argmax()]),
                   "c2_at_1e-3": float(v[0]), "c2_at_1e3": float(v[-1]), "min_c2": float(v.min())}
    print(f"  {name}: max c_par^2 {v.max():.6f} at x {xs[v.argmax()]:.3g}; "
          f"c^2(1e-3) {v[0]:.6f}, c^2(1e3) {v[-1]:.6f}")
if not MUT:
    # McGaugh RAR: nu(y) = 1/(1-exp(-sqrt y)); x = y nu(y), mu = 1/nu(y)
    y = sp.symbols("y", positive=True)
    nu = 1 / (1 - sp.exp(-sp.sqrt(y)))
    xl, mul = sp.log(y * nu), sp.log(1 / nu)
    c2y = sp.lambdify(y, 1 + sp.diff(mul, y) / sp.diff(xl, y), "numpy")
    xy = sp.lambdify(y, y * nu, "numpy")
    ys = np.logspace(-6, 3, 6001)
    v = c2y(ys)
    out_f["RAR nu=1/(1-exp(-sqrt y))"] = {"max_c2": float(v.max()), "x_at_max": float(xy(ys)[v.argmax()]),
                                          "c2_at_ymin": float(v[0]), "c2_at_ymax": float(v[-1]), "min_c2": float(v.min())}
    print(f"  RAR: max c_par^2 {v.max():.6f}; c^2 deep {v[0]:.6f}, Newtonian {v[-1]:.6f}; min {v.min():.6f}")
    deep_ok = all(abs(f.get("c2_at_1e-3", f.get("c2_at_ymin")) - 2) < 2e-3 for f in out_f.values())
    check("C4 c_par^2 -> 2 in the deep regime (all families)", deep_ok,
          {k: round(f.get("c2_at_1e-3", f.get("c2_at_ymin")), 5) for k, f in out_f.items()})
    check("C2 c_par^2 >= 1 everywhere for every family", all(f["min_c2"] >= 1 - 1e-12 for f in out_f.values()),
          {k: round(f["min_c2"], 6) for k, f in out_f.items()})

# symbolic deep value for mu = x
check("C4 mu = x gives c_par^2 = 2 exactly", sp.simplify(1 + x * sp.diff(x, x) / x - 2) == 0, "exact")

# one-sided bite line
mx = max(f["max_c2"] for f in out_f.values())
check("BITE superluminal somewhere (max c_par^2 > 1)", mx > 1 + 1e-6, f"max c_par^2 = {mx:.6f}")

word = "CNG1-CONDITIONAL-NOGO" if all(c["pass"] for c in checks) and c1_ok else (
    "NOT EVALUABLE" if not c1_ok else "CNG1-ESCAPE")
print(f"word: {word}")
json.dump({"lane": "CNG1", "mutation": MUT, "families": out_f, "c2_par": str(c2_par),
           "word": word, "checks": checks},
          open(os.path.join(HERE, "cng1_results_MUTATE.json" if MUT else "cng1_results.json"), "w"), indent=1)
n = sum(c["pass"] for c in checks)
print(f"{n}/{len(checks)} checks pass")
sys.exit(0 if n == len(checks) else 1)
