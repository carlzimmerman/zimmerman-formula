#!/usr/bin/env python3
"""G11A_FIRST probe 3: candidate charge profiles vs the B21 stack. Read-only use of the ISO1 harness.
Prints the group logA/chi2 for each profile. No outputs written."""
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
RR, DD, GROUPS, BINS, COV = NS["RR"], NS["DD"], NS["GROUPS"], NS["BINS"], NS["COV"]
FOOTS = NS["FOOTS"]; A0 = NS["A0"]; rM_Mpc = NS["rM_Mpc"]; Xlaw = NS["Xlaw"]
FIMF = 0.15

def q_of_S(S, q1=0.16, q2=4.0, n=8.0):
    qn = q1 ** n; Qn = q2 ** n
    return (S ** n / (qn + S ** n)) * (Qn / (Qn + S ** n))

def esd_profile(f, Mb, rfun):
    return NS["esd_at"](rfun)

def profiles(f, Mb, z):
    p = node(f, "c", math.log10(Mb)); rM = rM_Mpc(Mb, A0[f]); X = p["X"]
    # layout (harness baseline)
    lay = lambda r: Mb * (1.0 + E.M3(p, np.asarray(r, float) / rM))
    # point-charge bound: all of M_b(1+X) at the centre
    pt = lambda r: np.full_like(np.asarray(r, float), Mb * (1.0 + X))
    # law's own halo, capped at X
    law = lambda r: Mb * (1.0 + np.minimum(E.Mph(np.asarray(r, float) / rM), X))
    # band-pass weighted layout: M_b + int_0^r S(q) dM_cold
    rg = np.geomspace(1e-6, 6.0, 600)
    Mc = Mb * E.M3(p, rg / rM)                      # cold enclosed (excl. baryon 1)
    dM = np.diff(Mc, prepend=0.0)
    # total enclosed for q: baryons + the *layout* cold (self-consistent, q from the actual mass)
    Menc_layout = Mb + Mc
    for name, totenc in (("q_total", Menc_layout),):
        pass
    out = {}
    for lab, Mprof, getq in (
        ("layout", Mc, lambda i: Mb + Mc[i]),
        ("law", Mb * np.minimum(E.Mph(rg / rM), X), lambda i: Mb + Mb * min(float(E.Mph(np.array([rg[i] / rM]))[0]), X)),
        ("point", np.full_like(rg, X * Mb), lambda i: Mb * (1 + X)),
    ):
        pass
    return p, rM, X, lay, pt, law, rg, Mc, dM

for f in ("canonical",):
    print(f"[{f}]")
    for ib, b in enumerate(BINS):
        Mb = 10 ** (b["lmG_med"] + 0.095 + b["fe"] * FIMF); z = b["z"]
        p, rM, X, lay, pt, law, rg, Mc, dM = profiles(f, Mb, z)
        print(f" bin {ib+1}: Mb {Mb:.3e} X {X:.2f} r_ta {p['xta']*rM:.3f} Mpc")
        for name, M3 in (("layout", lay), ("point", pt), ("lawcap", law)):
            e = NS["esd_at"](M3)
            print(f"   {name}: ESD " + " ".join(f"{r:.3f}:{np.interp(r, RR, e):8.3f}" for r in (0.304, 0.561, 0.762, 1.036, 1.409, 1.915)))
