#!/usr/bin/env python3
"""PMX1 Part A (FROZEN_CRITERIA.md section 1): the tolerance of the held law to phase-mixed dispersion, sympy.
    nice -n 19 python3 -I -B pmx1_derive.py          -> pmx1_derive.out / .json
    nice -n 19 python3 -I -B pmx1_derive.py MUTATE   -> pmx1_derive_MUTATE.out / .json  (A6: push off)
Units G = a0 = 1. Cold dark energy is a gravitating field component, never a particle. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, time
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
TAG = "pmx1_derive_MUTATE" if MUT else "pmx1_derive"
T0 = time.time(); OUT = []; RES = dict(lane="PMX1", part="derive", mode="MUTATE A6 (push off)" if MUT else "main", checks={})
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def chk(name, ok, msg, **kw):
    RES["checks"][name] = dict(ok=bool(ok), msg=msg, **{k: str(v) for k, v in kw.items()}); P(f"{name} {'PASS' if ok else 'FAIL'}  {msg}")

P(f"PMX1 derive, mode {RES['mode']}. Units G = a0 = 1. kappa = 1/2 FITTED; not theory closed.")
s, y, d, c, X, r, f, q = sp.symbols("s y delta c X r f q", positive=True)
A = (0 if MUT else s / (1 - s))                      # the held push (A6: off)
g = y + s                                            # gravity in a0 units: baryons y plus the held charge's own s
# ---------------------------------------------------------------- A1 net held force
net = sp.simplify(A - g)
r1 = sp.simplify(net - (s**2 / (1 - s) - y))
chk("A1", (r1 == 0) if not MUT else False, f"A(s) - g = {sp.factor(net)}; residual against s^2/(1 - s) - y: {r1}")
# ---------------------------------------------------------------- A2 coarse-grained Jeans from stationary 1D Vlasov
v, U, sig = sp.symbols("v U sigma", real=True)
F = sp.Function("F")
ibp = sp.simplify(sp.diff(v * F(v**2 / 2 + U), v) - (F(v**2 / 2 + U) + v**2 * sp.Subs(sp.Derivative(F(sp.Symbol("E")), sp.Symbol("E")), sp.Symbol("E"), v**2 / 2 + U).doit()))
Ur = sp.Function("U")(r); sg2 = sp.symbols("sigma2", positive=True)
lam = sp.integrate(sp.exp(-(v**2 / 2 + Ur) / sg2), (v, -sp.oo, sp.oo))
Pi = sp.integrate(v**2 * sp.exp(-(v**2 / 2 + Ur) / sg2), (v, -sp.oo, sp.oo))
r2 = sp.simplify(sp.diff(Pi, r) + lam * sp.diff(Ur, r))
chk("A2", ibp == 0 and r2 == 0,
    f"d/dv[v F(E)] = F + v^2 F'(E) (residual {ibp}), so Int v^2 F' dv = -lambda and dPi/dr = -lambda U' = lambda (A - g); "
    f"Maxwellian check dPi/dr + lambda U': residual {r2}")
# ---------------------------------------------------------------- A3 balance with dispersion support delta
h = s**2 / (1 - s)
dh = sp.factor(sp.diff(h, s))
roots = sp.solve(sp.Eq(s**2 + c * s - c, 0), s)
pos = [rt for rt in roots if sp.N(rt.subs(c, sp.Rational(1, 3))) > 0]
sroot = pos[0] if pos else None
r3a = sp.simplify(h.subs(s, sroot) - c) if sroot is not None else None
dsdc = sp.simplify(sp.diff(sroot, c)) if sroot is not None else None
samp = [float(dsdc.subs(c, cv)) for cv in (1e-6, 1e-3, 1.0, 1e3)] if dsdc is not None else []
if MUT:
    # A6: with A = 0 the balance A - g = -delta reads -(y + s) = -delta: s = delta - y, the held push plays no part;
    # with delta = 0 (charge at rest) there is no root s >= 0 for y > 0
    sol0 = sp.solve(sp.Eq(-(y + s), 0), s)
    chk("A3", False, f"A6 push off: A - g = {sp.factor(net)} < 0 for every s >= 0, y > 0; balance at rest: solutions s >= 0 {sol0} (none). No held equilibrium.")
    RES["A6_static_equilibrium"] = "NONE"
else:
    chk("A3", r3a == 0 and all(x > 0 for x in samp) and sp.simplify(dh - s * (2 - s) / (1 - s) ** 2) == 0,
        f"h(s) = s^2/(1 - s) has h' = {dh} > 0 on (0, 1) and maps [0, 1) onto [0, oo): s_bar^2/(1 - s_bar) = y - delta has one root "
        f"in [0, 1) iff delta <= y, s = {sroot} with c = y - delta (h(s(c)) - c: residual {r3a}); ds/dc = {dsdc} > 0 (samples {['%.4g' % x for x in samp]}): "
        f"the root falls as delta rises")
# ---------------------------------------------------------------- A4 deep limit and the 0.054 dex line
if not MUT:
    ratio = (y + sroot.subs(c, y * (1 - q))) / (y + sroot.subs(c, y))
    lim = sp.limit(ratio, y, 0, "+")
    r4 = sp.simplify(lim - sp.sqrt(1 - q))
    qmax = 1 - 10 ** (-2 * 0.054)
    # with sigma^2 = f g r and n = -dln Pi/dln r: delta = n f g, so delta/y = n f g/y; deep g -> sqrt(y): f_max -> qmax sqrt(y)/n
    lim2 = sp.limit((y + sroot.subs(c, y)) / sp.sqrt(y), y, 0, "+")
    chk("A4", r4 == 0 and lim2 == 1,
        f"(y + s(y(1 - q)))/(y + s(y)) -> {lim} as y -> 0 (residual against sqrt(1 - q): {r4}), so Delta log10 g -> (1/2) log10(1 - delta/y); "
        f"the 0.054 dex line is delta/y <= 1 - 10^-0.108 = {qmax:.4f}; g_law/sqrt(y) -> {lim2}, so with delta = n f g the deep tolerance is "
        f"f <= {qmax:.4f} sqrt(y)/n = {qmax:.4f} (g_bar/g)/n: it shrinks as g_bar/g")
    RES["q_max"] = qmax
# ---------------------------------------------------------------- A5 point mass, small amplitude
Xs = sp.symbols("X", positive=True); x = sp.symbols("x", positive=True)
Fsh = (0 if MUT else (Xs / x**2) / (1 - Xs / x**2)) - (1 + Xs) / x**2   # shell equation, M_b = 1, fixed charge X below (A6: no push)
req = sp.sqrt(Xs * (1 + Xs))
kst = sp.simplify(-sp.diff(Fsh, x).subs(x, req))
if MUT:
    P(f"A5 (A6 twin): with the push off the shell force is {Fsh}, never zero: F(r_eq) = {sp.simplify(Fsh.subs(x, req))}")
vc2 = sp.simplify((1 + Xs) / req)
amp2 = sp.simplify(2 * f * vc2 / (kst * req**2))                 # (a/r_eq)^2 with <v^2> = k a^2/2 = f vc^2
Tratio = sp.simplify(sp.sqrt(vc2 / (kst * req**2)))             # T_osc / t_circ = sqrt((1+X)/(k r_eq^3))
r5a = sp.simplify(amp2 - f * Xs); r5b = sp.simplify(Tratio - sp.sqrt(Xs / 2)); r5c = sp.simplify(kst - 2 / (Xs ** sp.Rational(5, 2) * sp.sqrt(1 + Xs)))
F_eq = sp.simplify(Fsh.subs(x, req))
chk("A5", r5a == 0 and r5b == 0 and r5c == 0 and F_eq == 0,
    f"point mass: F(r_eq) = {F_eq}; k = {kst} (residual vs GLR1 D5: {r5c}); (a/r_eq)^2 = {amp2} (residual vs f X: {r5a}); "
    f"T_osc/t_circ = {Tratio} (residual vs sqrt(X/2): {r5b}). So a held shell with f = 0.1 at X = 10 swings by a ~ r_eq: orbits cross")
RES["seconds"] = round(time.time() - T0, 1)
P(f"runtime {RES['seconds']} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=str)
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
