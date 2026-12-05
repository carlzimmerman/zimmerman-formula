"""P5T1 Amendment A1 (POST HOC: written after the frozen run's numbers were read). Disclosed in RESULT.md.

The frozen run failed only K6 (D7, the background-vector gate added after review): 1.61e-3 x_e on the theta faces,
flat in r, largest at theta = pi/2. That is (pi/16)^2 / 24 = 1.61e-3, the truncation of a central angular difference
on Nt = 16 cells (sin(dt/2)/(dt/2) - 1), not a background error; the r faces pass at 2.5e-5 x_e.
A1 reruns K6 unchanged in form on a grid with Nt = 256 (truncation (pi/256)^2 / 24 = 6e-6), using the same background
code, and re-applies the frozen word rule to the frozen run's dA values (p5t1.json), which A1 does not recompute.
Run: python3 -I -B p5t1_a1.py   (writes p5t1_a1.out)
"""
import os, sys, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "doors_push_2026_10_22", "D10_native_Lstar"))
import d10_solver as S  # noqa: E402

src = open(os.path.join(HERE, "p5t1.py")).read()
ns = {"__file__": os.path.join(HERE, "p5t1.py"), "__name__": "p5t1_defs"}
exec(src[:src.index("# ------------------------------------------------------------------ run")], ns)
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


a0 = ns["A0"]["canonical"]; Mb = ns["EBR"]["canonical"]["E_mid"]; A_PC = ns["A_PC"]; DN = ns["DN"]; g_mw = ns["g_mw"]
xe = g_mw(ns["RGC"], Mb, a0) / a0; y0 = ns["y_of"](ns["M_PAL5"], a0)
vfun = lambda sd: np.array([g_mw(x * A_PC / 1e3, Mb, a0) / a0 for x in np.atleast_1d(sd)]).reshape(np.shape(sd))
ss = np.linspace(DN - 210, DN + 210, 200001); vv = vfun(ss)
Ptab = np.concatenate([[0.0], np.cumsum(0.5 * (vv[1:] + vv[:-1]) * np.diff(ss))])
P("P5T1 A1 (POST HOC): K6 on a fine angular grid; frozen word rule re-applied to the frozen run's dA")
res = {}
for Nt in (16, 256):
    g = S.Grid2D(rin=1e-3, rout=200.0, nper=17, Nt=Nt)
    sv = ns["RadialSolver"](g, y0, 1.0, vfun, -DN)          # background only is used; no solve
    rho_, z_ = g.r2d * np.sin(g.t2d), g.r2d * np.cos(g.t2d)
    Pc = np.interp(np.sqrt(rho_ ** 2 + (z_ + DN) ** 2), ss, Ptab)
    mr, mt = g.fr_r < 10, g.ft_r < 10
    er = float(np.max(abs((g.Dr @ Pc)[mr] - sv.ber[mr])) / xe); et = float(np.max(abs((g.Dt @ Pc)[mt] - sv.btt[mt])) / xe)
    res[Nt] = (er, et)
    P(f"  Nt {Nt:3d}: r faces {er:.2e} x_e, theta faces {et:.2e} x_e   (angular truncation (pi/Nt)^2/24 = {(math.pi / Nt) ** 2 / 24:.2e})")
k6 = max(res[256])
ok6 = k6 < 1e-4
P(f"  [K6 under A1] {'PASS' if ok6 else 'FAIL'}  {k6:.2e} x_e (need < 1e-4 x_e) at Nt 256")

R = json.load(open(os.path.join(HERE, "p5t1.json")))
others = {k: v["ok"] for k, v in R["checks"].items() if k != "K6"}
P("  other frozen gates: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in others.items()) + f"; unconverged solves: {R['solve_fail'] or 'none'}")
summ = R["summary"]; FLOOR = ns["FLOOR"]
gates = ok6 and all(others.values()) and not R["solve_fail"]
if not gates:
    word = "NOT EVALUABLE"
elif all(abs(summ[f]["dA_floor"]) >= 0.10 for f in summ):
    word = "GO"
elif any(summ[f]["marginal_Ls"] for f in summ):
    word = "MARGINAL"
else:
    word = "NO-GO"
for f in summ:
    P(f"  [{f}] |dA| at floor {abs(summ[f]['dA_floor']):.4f}, max over the window {summ[f]['max_abs']:.4f} (lines 0.10 / 0.035)")
P(f"  P5T1 WORD UNDER AMENDMENT A1 (post hoc): {word}")
P("  The frozen run's own word stays NOT EVALUABLE (K6 as frozen at Nt 16). kappa = 1/2 and 5.41 FITTED; adopts nothing.")
open(os.path.join(HERE, "p5t1_a1.out"), "w").write("\n".join(OUT) + "\n")
