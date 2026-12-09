#!/usr/bin/env python3
"""G11A_FIRST probe: read the ISO1 G11a harness (read-only), print the CENTRAL model components per B21 radius
for the 0.5-1.1 / 1.3-2.7 Mpc groups and the adopted-layout parameters per lens bin. No numbers written outside
this folder; nothing adopted."""
import contextlib, importlib.util, io, json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_g11a.py")
RGK = os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule")
NB = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_nb_iso.npz")

spec = importlib.util.spec_from_file_location("rgk1_layout_eval", os.path.join(RGK, "rgk1_layout_eval.py"))
E = importlib.util.module_from_spec(spec); spec.loader.exec_module(E)
L = np.load(os.path.join(RGK, "rgk1_layout.npz")); FOOTL = list(L["foots"]); VARS = list(L["variants"]); LMG = L["LMG"]; ZG = L["ZG"]
ZI = int(np.argmin(np.abs(ZG - 0.3)))
def node(f, v, lg):
    i = int(np.argmin(np.abs(LMG - lg))); fi, vi = FOOTL.index(f), VARS.index(v)
    return {k: float(L[k][fi, vi, i, ZI]) for k in E.KEYS}

src = open(ISO).read(); cut = src.index("OLD_NB = os.path.join(")
G = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], ISO, "exec"), G)
sys.argv = _a
t0 = time.time()
NS = G["build"](NB, np.ones(181477, bool))
print(f"harness built {time.time()-t0:.0f} s; KA_OK {NS['KA_OK']}")
RR, DD, GROUPS, BINS = NS["RR"], NS["DD"], NS["GROUPS"], NS["BINS"]
print("radii", np.round(RR, 3))
for f in NS["FOOTS"]:
    comp = NS["components"]("B", f, 3, "central", "R6cX")
    print(f"\n[{f}] KA {NS['KA_OK']}")
    for ib, (b, c) in enumerate(zip(BINS, comp)):
        lg = b["lmG_med"] + 0.095 + b["fe"] * 0.15
        p = node(f, "c", lg)
        print(f" bin {ib+1}: N {b['N']} z {b['z']:.3f} logMb {lg:.3f}  X {p['X']:.3f} xs {p['xs']:.4f} xta {p['xta']:.4f} xset {p['xset']:.4f} Cin {p['Cin']:.4f} CRs {p['CRs']:.4f} t {p['t']:.4f} mode {p['mode']:.0f} rM {p['rM']:.3f} kpc")
        for r in (0.304, 0.561, 0.762, 1.036, 1.409, 1.915, 2.604):
            i = int(np.argmin(np.abs(RR - r)))
            print(f"    R {RR[i]:.3f}: data {DD[ib,i]:8.3f}  base {c['base'][i]:8.3f}  a1 {c['a1'][i]:8.3f}  a2 {c['a2'][i]:8.3f}  host {c['host'][i]:8.3f}  model(base+a1+.013host) {c['base'][i]+c['a1'][i]+0.013*c['host'][i]:8.3f}")
    for nm, v in (("CENTRAL", None),):
        cc = NS["components"]("B", f, 3, "central", "R6cX")
        m = np.concatenate([x["base"] + x["a1"] + 0.013 * x["host"] for x in cc])
        g = NS["grade"](m)
        print(f"  grade CENTRAL: chi2 {g['chi2']:.3f} / {g['n']}  " + " ".join(f"{gg} {g[gg]['logA']:+.3f}({g[gg]['nsig']:+.2f})" for gg in GROUPS))
