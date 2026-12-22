#!/usr/bin/env python3
"""NWT6, printed beside step 2: the same members through HSX5's / SHO31's pair pipeline (S4 = 4 populations, EXT = 16, separation bins chi2 line 14.067;
sphere-averaged boost, one body of the total mass).  nwt6_hsx.py canonical|alt     Machinery copied from HSX5's hsx5_field.py."""
from nwt6_lib import *
import io, contextlib, json
FT = sys.argv[1]; SRCP = os.path.join(REPO, "closure_2026_12_08/SFA1_symmetric_filter_action/sfa1.py"); src = open(SRCP).read()
pre = src[:src.index("# ================================================================================================ STAGE 1 (controls only)")]
argv = sys.argv; sys.argv = [SRCP, "stage1"]; ns = {"__file__": SRCP, "__name__": "sfa1_pre"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(pre, "sfa1.py:preamble", "exec"), ns)
sys.argv = argv; OUT = []
def P(s): print(s, flush=True); OUT.append(s)
g = Grid(nr=1000, nth=96, lmax=40); a0 = ns["A0"][FT]; be = Beta({"canonical": 1.03, "alt": 1.15}[FT], 5.0, 1.0, 2.0, 1); SETS = {"S4": ns["SAVED"][FT], "EXT": ns["EXT"]}; bad = list(ns["FAILS"])
P(f"record's own controls: {'pass' if not bad else bad}; member {be}")
for x in FIELDS:
    ye = FORMB.ye(x * 1e-10 / A0[FT]); lo, hi = BANDS[(FT, x)]
    for nm, b in (("member", be), ("QUMOND", None)):
        s = solve(g, FORMB, ye, b); av = 0.5 * g.w @ s["Br"]; gm = lambda p: np.interp(0.5 * np.log(a0 / p["g_true"]), np.log(g.r), av); c = float(ns["chi2"](ns["template"](gm(ns["popF"]), FT))); r = {}
        for st, k_ in enumerate(("S4", "EXT")):
            r[k_] = float(np.mean([ns["fit"](FT, ns["vt_custom"](p, np.sqrt(np.maximum(gm(p), 0))), p, np.random.default_rng([20261208, 0 if FT == "canonical" else 1, k, st])) for k, p in enumerate(SETS[k_])]))
        P(f"[{FT}] {x} band {lo}-{hi} | {nm}: S4 {r['S4']:.4f} EXT {r['EXT']:.4f} bins chi2 {c:.2f} (line 14.067)")
open(os.path.join(HERE, f"nwt6_hsx_{FT}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if bad else 0)
