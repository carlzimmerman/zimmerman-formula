#!/usr/bin/env python3
"""Reviewer, G11a in the gate's own harness: ISO1 / KRR1 exec'd unedited up to ISO1's first run (as NWT32R's r32_grade.py does), then only the galaxy's
mass function M3_formB is replaced, which the harness uses for lenses, for neighbours outside r_ta and for the hosts of 3 M_gal.
  nice -n 10 python3 -B rv_g11a.py CURVE ...      -> rv_g11a_CURVE.out     CURVE: law_can law_alt C1 C2 A1
PASS = chi2 p >= 0.01 on 48 points (73.68) and all five radius groups within 2 sigma of 1 (KRR1's `grade`)."""
import contextlib, io, json, math, os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
import rv_cand as Q
T0 = time.time(); HERE = Q.HERE; ISOD = os.path.join(Q.REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection"); ISO = os.path.join(ISOD, "iso1_g11a.py")
I = {"__file__": ISO, "__name__": "iso1_lib"}; src = open(ISO).read(); av = sys.argv; sys.argv = [ISO, "main"]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:src.index("# ---------------- reproduction with the old inputs (main mode only)")], ISO, "exec"), I)
sys.argv = av; NS = I["build"](os.path.join(ISOD, "iso1_nb_iso.npz"), None); assert NS["KA_OK"]
f0, memo, probe = NS["cyl_from_M3"], {}, np.geomspace(1e-6, 100, 61)


def cyl(M3fun, grid=None):                                                         # speed only: same profile, same grid -> same answer
    k = (np.asarray(M3fun(probe), float).tobytes(), 0 if grid is None else len(grid))
    if k not in memo: memo[k] = f0(M3fun, grid)
    return memo[k]


NS["cyl_from_M3"] = cyl; print(f"harness built, known answers pass [{time.time() - T0:.0f} s]", flush=True)
for name in sys.argv[1:]:
    foot, q = Q.CURVES[name]; OUT = []; RES = {}

    def P(s): print(s, flush=True); OUT.append(s)
    full = lambda f, Mb, z, k=3, sup="", mult=1.0, t1=False: (lambda r: Q.M_tot(np.asarray(r, float) * 1e3, Mb, z, f, q))
    lawonly = lambda f, Mb, z, k=3, sup="", mult=1.0, t1=False: (lambda r: Q.M_law(np.asarray(r, float) * 1e3, Mb, f))
    P(f"{name} [{foot}] curve {q}")
    for tag, lens, other, sup in (("gate", full, full, "R6cX"), ("neighbours inside r_ta keep their own profile", full, full, "ALLFULL"), ("neighbours and hosts law only", full, lawonly, "R6cX")):
        if q is None and other is lawonly: continue
        NS["_cache"].clear(); cen = []; NS["M3_formB"] = lens; g3 = {}
        if other is full and sup == "R6cX":
            outs, _ = NS["corner_set"]("B", foot, 3, sup); g3 = {c: NS["grade"](outs[c]) for c in ("CENTRAL", "FAVOURABLE", "UNCORRECTED")}; vec = outs["CENTRAL"]; P(f"  favourable choice {outs['_fav_choice']}")
        else:
            v = []
            for b in NS["BINS"]:                                                   # KRR1's components(), central corner, a1 + 0.013 host, written out so that lens and others can differ
                dall, dimf = 0.095, NS["FIMF"]["central"]; NS["M3_formB"] = lens; base = NS["lens_stack"](NS["lens_fun"]("B", foot, b["z"], 3, sup), b, dall, dimf); NS["M3_formB"] = other
                a1 = NS["nb_esd_ex"](NS["NCNT"][NS["BINS"].index(b)], "B", foot, 3, b, dall, dimf, dall + 0.5 * dimf, sup, 1.0); Mg = 10 ** (b["lmG_med"] + dall + b["fe"] * dimf)
                Rh = min(3.0, math.sqrt(NS["G"] * Mg * NS["MS"] / 1e-15) / NS["MPC"]); v.append(base + a1 + 0.013 * NS["offset_esd"](NS["host_M3"]("B", foot, 3, b["z"], 3 * Mg, sup), 0.68 * Rh))
            g3 = {"CENTRAL": NS["grade"](np.concatenate(v))}
        for c, g in g3.items():
            P(f"  {tag} | {c:11s} chi2 {g['chi2']:7.2f} on {g['n']} p {g['p']:.3g} | " + " ".join(f"{k} {g[k]['A']:.3f}+-{g[k]['sigma']:.3f} ({g[k]['nsig']:+.2f})" for k in NS["GROUPS"]) + f" -> {'PASS' if g['pass_'] else 'FAIL'}")
            RES[f"{tag}|{c}"] = dict(chi2=g["chi2"], A={k: (g[k]["A"], g[k]["sigma"]) for k in NS["GROUPS"]}, pass_=g["pass_"])
        P(f"    [{time.time() - T0:.0f} s]")
    open(os.path.join(HERE, f"rv_g11a_{name}.out"), "w").write("\n".join(OUT) + "\n")
