#!/usr/bin/env python3
"""RSM1 Part A: the rigid-span (Rindler) reading of the record's law, exact identities R1-R8.

Run from the repository root:  python3 -I -B closure_2026_12_07/RSM1_rigid_span_reading_of_the_law/rsm1_identities.py [--mutate]
Writes rsm1_identities.out / .json (or *_MUTATE.* with --mutate). Exit 0 only if every statement passes and every
twin fails; --mutate swaps the span 2 L -> L inside the main numeric check and must exit 1.
kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import ast, json, os, sys
import numpy as np
import sympy as sp
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUTATE = "--mutate" in sys.argv
TAG = "_MUTATE" if MUTATE else ""
LINES, REC, OK = [], {}, [True]


def say(s=""):
    LINES.append(s); print(s)


def check(name, cond, detail=""):
    REC[name] = {"pass": bool(cond), "detail": detail}
    say(f"[{'PASS' if cond else 'FAIL'}] {name}  {detail}")
    if not cond:
        OK[0] = False


# ---- the record's nu and footings, read from udp1.py (function source exec'd, not retyped) ----
src_path = os.path.join(ROOT, "closure_2026_11_19/UDP1_udg_population_host_field/udp1.py")
src = open(src_path).read()
tree = ast.parse(src)
fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "nu")
a0line = next(n for n in tree.body if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "A0")
ns = {"np": np, "MUT": False}
exec(compile(ast.Module(body=[a0line, fn], type_ignores=[]), src_path, "exec"), ns)
nu_rec, A0 = ns["nu"], ns["A0"]
say("RSM1 Part A identities" + (" (MUTATE: span L in place of 2 L)" if MUTATE else ""))
say(f"record nu source: {ast.get_source_segment(src, fn).splitlines()[-1].strip()}")
say(f"record footings: {A0}")
C = 299792458.0

# ---- symbolic R1-R4, R6 ----
g, gN, a0, c, L, kap, y, nu = sp.symbols("g g_N a0 c L kappa y nu", positive=True)
law_gN = g**2 / (a0 + g)
a0_half = c**2 / (2 * L)
gd = g - law_gN
R1 = sp.simplify((g - g / (1 + 2 * L * g / c**2)) - law_gN.subs(a0, a0_half))
check("R1 symbolic: g_N = g - g/(1 + 2 L g / c^2)", R1 == 0, f"residual {R1}")
R2 = sp.simplify(c**2 / gd.subs(a0, a0_half) - (c**2 / g + 2 * L))
check("R2 symbolic: c^2/g_d = c^2/g + 2 L", R2 == 0, f"residual {R2}")
R3 = sp.simplify(g * gd - a0 * law_gN)
check("R3 symbolic: g g_d = a0 g_N", R3 == 0, f"residual {R3}")
R4 = sp.simplify(gd - a0 * g / (g + a0))
lim = sp.limit(a0 * g / (g + a0), g, sp.oo)
check("R4 symbolic: g_d = a0 g/(g + a0), sup = a0", R4 == 0 and lim == a0, f"residual {R4}, limit g->oo {lim}")
R6 = sp.simplify(c**2 / (kap * c**2 / L) - L / kap)
sol = sp.solve(sp.Eq(L / kap, 2 * L), kap)
check("R6: span c^2/a0 = L/kappa; span = 2L <=> kappa = 1/2", R6 == 0 and sol == [sp.Rational(1, 2)], f"solution {sol}")

# ---- R5: span function for a general nu ----
# g = nu gN, gN = y a0; s defined by gN = g - g/(1 + s g/c^2)  =>  s = c^2 (1/g_d - 1/g)
s_gen = c**2 * (1 / ((nu - 1) * y * a0) - 1 / (nu * y * a0))
ratio = sp.simplify(s_gen / (c**2 / a0))
check("R5a: s/(c^2/a0) = 1/(y nu (nu - 1))", sp.simplify(ratio - 1 / (y * nu * (nu - 1))) == 0, f"{ratio}")
Cc = sp.symbols("C", positive=True)
roots = sp.solve(sp.Eq(nu * (nu - 1), Cc / y), nu)
pos = [r for r in roots if sp.simplify(r.subs({Cc: 1, y: 1})) > 1]
target = sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + 1 / y)
check("R5b: constant span C c^2/a0 <=> nu = 1/2 + sqrt(1/4 + C/y) (the record's family, a0 -> a0/C); C = 1 is the record's nu",
      len(pos) == 1 and sp.simplify(pos[0].subs(Cc, 1) - target) == 0, f"nu > 1 root: {pos}")

mp.mp.dps = 40
def nu_mcg(yv): return 1 / (1 - mp.e**(-mp.sqrt(yv)))
def nu_std(yv):  # mu = x/sqrt(1+x^2), x = g/a0: x^2/sqrt(1+x^2) = y  =>  x^4 = y^2 (1 + x^2)
    x2 = (y2 := yv * yv) / 2 + mp.sqrt(y2 * y2 / 4 + y2)
    return mp.sqrt(x2) / yv
def nu_sq(yv): return mp.sqrt(1 + 1 / yv)
def nu_law(yv): return mp.mpf(1) / 2 + mp.sqrt(mp.mpf(1) / 4 + 1 / yv)
RIVALS = {"record law 1/2 + sqrt(1/4 + 1/y)": nu_law, "McGaugh 1/(1 - exp(-sqrt y))": nu_mcg,
          "standard mu x/sqrt(1 + x^2)": nu_std, "sqrt(1 + 1/y)": nu_sq}
ys = [mp.mpf(10) ** (mp.mpf(k) / 8 - 3) for k in range(41)]  # 1e-3 .. 1e2
say("")
say("R5 table: s(g) / (c^2/a0) on 1e-3 <= y <= 1e2 (41 log points); and, information only, the brief's metric:")
say("          max |g_N(rule, span c^2/a0, g from the rival) / g_N - 1|")
r5 = {}
for name, f in RIVALS.items():
    vals = [1 / (yv * f(yv) * (f(yv) - 1)) for yv in ys]
    dev = [abs((f(yv) ** 2 * yv) / (1 + f(yv) * yv) - 1) for yv in ys]  # g/a0 = nu y; g_N(rule)/a0 = (nu y)^2/(1 + nu y)
    r5[name] = {"min": float(min(vals)), "max": float(max(vals)), "at_1e-3": float(vals[0]), "at_1": float(vals[24]),
                "at_1e2": float(vals[-1]), "max_gN_dev": float(max(dev)),
                "y_at_max_dev": float(ys[dev.index(max(dev))])}
    q = r5[name]
    say(f"  {name:36s} ratio min {q['min']:.6g} max {q['max']:.6g} | y=1e-3 {q['at_1e-3']:.6g}, y=1 {q['at_1']:.6g}, "
        f"y=1e2 {q['at_1e2']:.6g} | g_N dev max {100*q['max_gN_dev']:.3f} % at y = {q['y_at_max_dev']:.3g}")
check("R5c: record law span ratio is 1 to 1e-30 everywhere", abs(r5["record law 1/2 + sqrt(1/4 + 1/y)"]["max"] - 1) < 1e-30
      and abs(r5["record law 1/2 + sqrt(1/4 + 1/y)"]["min"] - 1) < 1e-30)
check("R5d: no rival has a constant span (ratio spread > 1e-3)",
      all(r5[k]["max"] - r5[k]["min"] > 1e-3 for k in list(RIVALS)[1:]))

# ---- R7: Rindler facts from the worldlines ----
X, h, tau, a, hb, kB, eta, m = sp.symbols("X h tau a hbar k_B eta m", positive=True)
xw = X * sp.cosh(c * tau / X); tw = (X / c) * sp.sinh(c * tau / X)
hyp = sp.simplify(xw**2 - c**2 * tw**2 - X**2)
u0, u1 = sp.diff(c * tw, tau), sp.diff(xw, tau)
norm = sp.simplify(-u0**2 + u1**2 + c**2)
A0v, A1v = sp.diff(u0, tau), sp.diff(u1, tau)
acc = sp.simplify(sp.sqrt(sp.simplify(-A0v**2 + A1v**2)))
check("R7 worldline: x^2 - c^2 t^2 = X^2, |u|^2 = -c^2, proper acceleration c^2/X",
      hyp == 0 and norm == 0 and sp.simplify(acc - c**2 / X) == 0, f"accel = {acc}")
aX = c**2 / X
a_up = c**2 / (X + h)
check("R7(i): acceleration at X + h equals a/(1 + a h/c^2)", sp.simplify(a_up - aX / (1 + aX * h / c**2)) == 0)
# Rindler metric: x = X cosh eta, ct = X sinh eta  =>  ds^2 = -X^2 deta^2 + dX^2 (lapse w.r.t. eta is X)
Xs = sp.symbols("Xs", positive=True)
xx, ct = Xs * sp.cosh(eta), Xs * sp.sinh(eta)
J = sp.Matrix([[sp.diff(ct, eta), sp.diff(ct, Xs)], [sp.diff(xx, eta), sp.diff(xx, Xs)]])
metric = sp.simplify(J.T * sp.diag(-1, 1) * J)
check("R7(ii): Rindler metric diag(-X^2, 1); redshift factor N(X+h)/N(X) = 1 + a h/c^2",
      metric == sp.diag(-Xs**2, 1) and sp.simplify((X + h) / X - (1 + aX * h / c**2)) == 0, f"metric {metric.tolist()}")
TU = lambda acc_: hb * acc_ / (2 * sp.pi * kB * c)
check("R7(iii): Unruh T(X) N(X) is constant (Tolman), T(X+h) = T(X)/(1 + a h/c^2)",
      sp.simplify(TU(c**2 / X) * X - TU(c**2 / (X + h)) * (X + h)) == 0
      and sp.simplify(TU(a_up) - TU(aX) / (1 + aX * h / c**2)) == 0)
F_hold = (m * aX) * X / (X + h)  # Killing-energy balance: F_holder N_holder = F_load N_load
check("R7(iv): force at a holder h up the string = m a/(1 + a h/c^2) = m x (acceleration at X + h)",
      sp.simplify(F_hold - m * a_up) == 0)

# ---- R8: RTS1's W, Legendre maximiser equals g_d ----
p, K = sp.symbols("p K", positive=True)
W = (a0**2 / K) * (-p / a0 - sp.log(1 - p / a0))
stat = sp.solve(sp.Eq(sp.diff(p * g / K - W, p), 0), p)
check("R8 (information): argmax_p [p g/K - W(p)] = a0 g/(a0 + g) = g_d", len(stat) == 1 and sp.simplify(stat[0] - gd) == 0,
      f"p* = {stat}")

# ---- numeric R1-R4 on both footings with the record's nu ----
say("")
ygrid = np.logspace(-3, 3, 601)
num = {}
for foot, a0v in A0.items():
    gNv = ygrid * a0v
    gv = nu_rec(ygrid) * gNv
    span = (C**2 / (2 * a0v)) * (1 if MUTATE else 2)  # 2 L with L = c^2/(2 a0) (premise A); MUTATE: L
    gdv = gv - gNv
    r1 = np.max(np.abs((gv - gv / (1 + span * gv / C**2)) / gNv - 1))
    r2 = np.max(np.abs((C**2 / gdv) / (C**2 / gv + span) - 1))
    r3 = np.max(np.abs(gv * gdv / (a0v * gNv) - 1))
    r4 = np.max(np.abs(gdv / (a0v * gv / (gv + a0v)) - 1))
    num[foot] = {"R1": r1, "R2": r2, "R3": r3, "R4": r4, "max_gd_over_a0": float(np.max(gdv / a0v)),
                 "two_L_m": span, "L_m": C**2 / (2 * a0v)}
    say(f"{foot}: a0 = {a0v!r}  L = c^2/(2 a0) = {C**2/(2*a0v):.6e} m, span used {span:.6e} m")
    check(f"numeric R1-R4 {foot} <= 1e-12", max(r1, r2, r3, r4) <= 1e-12,
          f"R1 {r1:.2e} R2 {r2:.2e} R3 {r3:.2e} R4 {r4:.2e}; max g_d/a0 on grid {num[foot]['max_gd_over_a0']:.6f}")

# ---- twins (must FAIL) ----
twins = {}
for foot, a0v in A0.items():
    gNv = ygrid * a0v
    gv = nu_rec(ygrid) * gNv
    spanL = C**2 / (2 * a0v)
    m1 = np.max(np.abs((gv - gv / (1 + spanL * gv / C**2)) / gNv - 1))
    gm = np.array([float(nu_mcg(mp.mpf(float(t)))) for t in ygrid]) * gNv
    m2 = np.max(np.abs((gm - gm / (1 + 2 * spanL * gm / C**2)) / gNv - 1))
    twins[foot] = {"M1_span_L": m1, "M2_rule_on_McGaugh": m2}
    tw_ok = m1 > 1e-6 and m2 > 1e-6
    REC[f"twins {foot}"] = {"pass": tw_ok, "detail": f"M1 {m1:.3e} M2 {m2:.3e}"}
    say(f"[{'BITES' if tw_ok else 'DOES NOT BITE'}] twins {foot}: M1 (span L) residual {m1:.4f}; "
        f"M2 (rule on McGaugh, y 1e-3..1e3) residual {m2:.4f}")
    if not tw_ok:
        OK[0] = False

say("")
say("Part A word: " + ("IDENTITIES HOLD" if OK[0] else "FAIL (see FAIL lines)"))
say("kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
open(os.path.join(HERE, f"rsm1_identities{TAG}.out"), "w").write("\n".join(LINES) + "\n")
json.dump({"checks": REC, "R5": r5, "numeric": num, "twins": twins, "all_pass": OK[0], "mutate": MUTATE},
          open(os.path.join(HERE, f"rsm1_identities{TAG}.json"), "w"), indent=1, default=float)
sys.exit(0 if OK[0] else 1)
