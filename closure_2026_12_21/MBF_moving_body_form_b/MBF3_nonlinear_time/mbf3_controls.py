#!/usr/bin/env python3
"""MBF3 controls (no time stepping here except through mbf3_run.py subprocesses listed in RESULT.md):
  C1   static held state on the grid vs the simple-mu law, both footings, both masses, lo and hi resolution, mu_K 0/0.1
  C1z  the discrete held state exerts no force on the clock charge (|grad(Xi - phi)| / g)
  C4a  Galilean boost of the weak-field system (sympy): Xi, phi and every equation are unchanged
  K1   E4's capture estimate (ambient charge that Newton infall can bring inside r in 10 Gyr vs the held phantom)
  P9   mu_K = 1e9 per Mpc: is the static law a solution? (resolved 1D-like solve, Sun and 1e11 Msun)
Writes mbf3_controls.out / mbf3_controls.json (MUTATE: *_MUTATE.*; the mutation flips the hold sign in C1z and
removes the boost term in C4a, both must fail).
"""
import json
import math
import os
import sys

import numpy as np
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mbf3_core as C  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = C.MUTATE
KAU = 1e3 * 1.495978707e11 / 3.0856775814913673e19
out, res = [], {}


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    out.append(s)


checks = []


def check(name, ok, detail):
    checks.append(dict(name=name, ok=bool(ok), detail=detail))
    P(("PASS " if ok else "FAIL ") + name + ": " + detail)


# ------------------------------------------------------------------ C1, C1z
c1 = {}
for res_name, (dl, nt) in [("lo", (0.08, 32)), ("hi", (0.053, 48))]:
    for fo in ("canonical", "alt"):
        for M in (1e10, 1e11):
            for muK in (0.0, 0.1):
                g = C.Grid(0.5, 20000, dl, nt)
                m = C.Model(g, C.PointBody(M), fo, muK)
                try:
                    h = m.static_held()
                except RuntimeError as exc:
                    c1[f"{res_name}|{fo}|{M:.0e}|{muK}"] = dict(no_static_solution=str(exc))
                    P(f"C1 {res_name} {fo} M={M:.0e} muK={muK}: static line-47 solve does not converge: {exc}")
                    continue
                gs = C.radial_g(g, h["psi"], m.outer_value())
                s = C.sample(g, gs, C.GRADED_R)
                errs = {str(r): s[r]["avg"] / float(C.law_g(C.G * M / r ** 2, m.a0)) - 1 for r in C.GRADED_R}
                drho = h["m_held"].copy()
                if MUT:
                    drho = -drho
                Xi, phi, rn, it = m.fields(drho, h["M_in0"], h["psi"], h["psi"])
                Fz, FR = m.force(Xi, phi)
                fz = float(np.max(np.hypot(Fz, FR)) / np.max(np.abs(gs)))
                c1[f"{res_name}|{fo}|{M:.0e}|{muK}"] = dict(err=errs, zero_force=fz)
                P(f"C1 {res_name} {fo} M={M:.0e} muK={muK}: law error at 1,3,10,30,100 kpc =",
                  " ".join("%+.2e" % v for v in errs.values()), "| max |grad(Xi-phi)|/g = %.1e" % fz)
res["C1"] = c1
mx0 = max(abs(v) for k, d in c1.items() if k.endswith("|0.0") and "err" in d for v in d["err"].values())
n_ok0 = sum(1 for k, d in c1.items() if k.endswith("|0.0") and "err" in d)
check("C1 static law within 1 per cent (mu_K = 0, both footings, both masses, lo and hi)", mx0 < 0.01 and n_ok0 == 8,
      "max |error| %.2e" % mx0)
n_bad1 = sum(1 for k, d in c1.items() if k.endswith("|0.1") and "err" not in d)
P(f"C1 at mu_K = 0.1 per Mpc: the static line-47 solve does not converge in {n_bad1} of 8 cases on the 20 Mpc grid "
  "(psi = 0 on the outer sphere): mu_K = 0.1 is NOT EVALUABLE in this lane")
mz = max(d["zero_force"] for d in c1.values() if "zero_force" in d)
check("C1z discrete held state exerts no force on the charge (line 1e-6; mu_K > 0 stops at the solver tolerance)", mz < 1e-6, "max %.1e" % mz)

# ------------------------------------------------------------------ C4a Galilean boost (sympy)
t, x, y, z, wv = sp.symbols("t x y z w", real=True)
X = sp.Matrix([x, y, z])
sig = sp.Function("sigma")
phif = sp.Function("phi")
wvec = sp.Matrix([0, 0, wv])
xs = X - wvec * t                               # old coordinates seen from the new frame
sig_old = sig(xs[0], xs[1], xs[2], t)
phi_old = phif(xs[0], xs[1], xs[2], t)
boost = 0 if MUT else 1
sig_new = sig_old - boost * (wvec.dot(X) - wv ** 2 * t / 2)   # v_new = -grad sigma_new = v_old + w
grad = lambda f: sp.Matrix([sp.diff(f, v) for v in (x, y, z)])  # noqa: E731
Xi_new = phi_old - sp.diff(sig_new, t) + grad(sig_new).dot(grad(sig_new)) / 2
# old Xi evaluated at the old point
a, b, c, s_ = sp.symbols("a b c s", real=True)
Xi_old_expr = phif(a, b, c, s_) - sp.diff(sig(a, b, c, s_), s_) + (
    sp.diff(sig(a, b, c, s_), a) ** 2 + sp.diff(sig(a, b, c, s_), b) ** 2 + sp.diff(sig(a, b, c, s_), c) ** 2) / 2
Xi_old_at = Xi_old_expr.subs({a: xs[0], b: xs[1], c: xs[2], s_: t}).doit()
diff = sp.simplify(sp.expand(Xi_new.doit() - Xi_old_at))
vel_new = -grad(sig_new)
vel_old = -sp.Matrix([sp.diff(sig(a, b, c, s_), v) for v in (a, b, c)]).subs({a: xs[0], b: xs[1], c: xs[2], s_: t})
dv = sp.simplify(vel_new - vel_old.doit())
check("C4a Galilean boost leaves Xi unchanged (sympy)", diff == 0, f"Xi_new - Xi_old = {diff}")
check("C4a the boosted clock moves at v_old + w (sympy)", dv == wvec, f"v_new - v_old = {list(dv)}")
P("C4a note: Poisson, the hold equation (with its mu_K^2 Xi term) and continuity contain only Xi, phi, rho and the "
  "convective derivative, so with Xi' = Xi the whole system is Galilean invariant; the clock frame enters only "
  "through the ambient charge and the far boundary.")

# ------------------------------------------------------------------ K1 capture estimate
k1 = {}
for fo in ("canonical", "alt"):
    a0 = C.A0[fo]
    for M in (1e10, 1e11):
        T = 10.0
        R = (2 * C.G * M * (T / (math.pi / 2)) ** 2) ** (1 / 3)        # radial Newton infall from rest in T
        M_reach = C.RHO_BAR * 4 / 3 * math.pi * R ** 3
        row = {}
        for r in (10.0, 30.0, 100.0):
            gN = C.G * M / r ** 2
            M_ph = (float(C.law_g(gN, a0)) - gN) * r * r / C.G
            row[str(r)] = dict(M_phantom=M_ph, M_reachable_all=M_reach, ratio_upper=M_reach / M_ph)
        k1[f"{fo}|{M:.0e}"] = dict(R_infall_kpc=R, rows=row)
        P(f"K1 {fo} M={M:.0e}: ambient charge within reach of Newton infall in 10 Gyr (R = {R:.0f} kpc) "
          f"= {M_reach:.2e} Msun; held phantom inside 10/30/100 kpc = " +
          " / ".join("%.2e" % row[k]["M_phantom"] for k in row) +
          "; upper bound on f (all of it inside r) = " + " / ".join("%.3f" % row[k]["ratio_upper"] for k in row))
res["K1"] = k1

# ------------------------------------------------------------------ P9: mu_K = 1e9 per Mpc
p9 = {}
for label, M, rin, rout, rs in [("Sun", 1.0, 30 * 1e-3 * KAU, 300 * KAU, [0.1 * KAU, 0.3 * KAU, 1 * KAU, 3 * KAU, 10 * KAU]),
                                ("1e11", 1e11, 1e-4, 0.05, [3e-4, 1e-3, 3e-3, 1e-2, 3e-2])]:
    for rout_x in (1.0, 2.0):
        g = C.Grid(rin, rout * rout_x, 0.002, 2)
        m = C.Model(g, C.PointBody(M), "canonical", 1e9)
        try:
            h = m.static_held()
        except RuntimeError as exc:
            p9[f"{label}|rout_x{rout_x}"] = dict(no_static_solution=str(exc))
            P(f"P9 {label} (box x{rout_x:g}): line 47 Newton solve finds no static solution: {exc}")
            continue
        gs = C.radial_g(g, h["psi"], m.outer_value())
        s = C.sample(g, gs, rs)
        ratio = [s[r]["avg"] / float(C.law_g(C.G * M / r ** 2, m.a0)) for r in rs]
        r_M = math.sqrt(C.G * M / m.a0)
        r_C = (r_M / (m.muK ** 2)) ** (1 / 3)
        p9[f"{label}|rout_x{rout_x}"] = dict(r_list=rs, g_over_law=ratio, r_C=r_C, r_M=r_M, aq_res=h["aq_res"])
        unit = KAU if label == "Sun" else 1.0
        un = "kAU" if label == "Sun" else "kpc"
        P(f"P9 {label} (box x{rout_x:g}): g/law at r = " + ", ".join("%.3g %s" % (r / unit, un) for r in rs) + ": " +
          " ".join("%.3g" % v for v in ratio) + f"; onset scale (r_M/muK^2)^(1/3) = {r_C / unit:.3g} {un}; "
          f"1/mu_K = {1 / m.muK / KAU * 1e3:.0f} AU")
res["P9"] = p9
dev = max([abs(v - 1) for k, d in p9.items() if "g_over_law" in d for v in d["g_over_law"][2:]] + [float("nan")])
P("P9 reading: at mu_K = 1e9 per Mpc line 47 is a Helmholtz problem; beyond the onset scale the static field is not "
  "the law (max |g/law - 1| at the outer three radii = %.2g) and depends on the box; the moving question is "
  "NOT EVALUABLE there because the static law it compares with does not exist." % dev)
res["checks"] = checks
nfail = sum(not c["ok"] for c in checks)
P(f"checks: {len(checks) - nfail}/{len(checks)} pass")
suf = "_MUTATE" if MUT else ""
with open(os.path.join(HERE, f"mbf3_controls{suf}.out"), "w") as fh:
    fh.write("\n".join(out) + "\n")
with open(os.path.join(HERE, f"mbf3_controls{suf}.json"), "w") as fh:
    json.dump(res, fh, indent=1, default=float)
sys.exit(1 if nfail else 0)
