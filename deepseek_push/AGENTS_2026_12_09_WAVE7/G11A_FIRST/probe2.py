#!/usr/bin/env python3
"""G11A_FIRST probe 2: ESD convention check. Build the ISO1 harness read-only and compare the model ESD against
the analytic bound M(<R)/(pi R^2) for a single lens mass. No outputs written."""
import contextlib, importlib.util, io, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_g11a.py")
NB = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_nb_iso.npz")
RGK = os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule")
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
NS = G["build"](NB, np.ones(181477, bool))
t0 = time.time()
print("KA", NS["KA_OK"], f"{time.time()-t0:.0f}s")
RR = NS["RR"]
for f in ("canonical",):
    for lg in (10.223, 10.731):
        Mb = 10 ** lg
        M3 = NS["M3_formB"](f, Mb, 0.3, 3, "R6cX")
        for r in (0.561, 0.762, 1.036):
            print(f" logMb {lg} r {r}: M3(r) {float(M3(np.array([r]))[0]):.4e} Msun  bound {float(M3(np.array([r]))[0])/(math.pi*(r*1e6)**2):.4f} Msun/pc2")
        e = NS["esd_at"](M3)
        for r in (0.561, 0.762, 1.036):
            i = int(np.argmin(np.abs(RR - r))); print(f"   esd_at at {RR[i]:.3f}: {e[i]:.4f}")
        # pure point mass of the same total
        Mtot = float(M3(np.array([5.0]))[0])
        ep = NS["esd_at"](lambda r, M=Mtot: np.full_like(np.asarray(r, float), M))
        print("   point-mass ESD at 0.762:", np.interp(0.762, RR, ep), " expected", Mtot/(math.pi*(0.762e6)**2))
