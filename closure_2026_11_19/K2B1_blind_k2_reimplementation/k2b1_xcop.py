#!/usr/bin/env python3
"""K2B1 X-COP key: the record's X-COP read (XH1 tail as patched by ZN1's grader: d = log10(M_HSE / (M_b,meas + M_cold(min(r, r_ta)))) at
x = r / R500 in {0.1, 0.2, 0.3, 0.5, 0.7}; key mean and rms over the rows; record's line |mean| <= 0.05 and rms <= 0.10), rebuilt standalone:
  - X-COP rows from CS2's X-COP block (read only, exec'd verbatim): measured hydrostatic mass, measured gas + measured stars;
  - cold mass from zn1_fn (record, "fs" mode, ZN4 shapes, via OCS1's route) or K2 (k2_core), with pp = dict(Mb=_gc2_ext(Mg500, r500, z, 3 x 1.2 x Mg500)[0],
    Mfair=NAT_RRAT x Mbt, rta) exactly as MA1's / XH1's tails build it; f* enters only through _gc2_ext (FSTAR_INJ).
    python3 -I k2b1_xcop.py [--mutate]      # --mutate: K2's charge at r_ta / 2 (the frozen MUTATE)
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, sys, json, math, csv
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
from astropy.io import fits
from scipy.optimize import minimize_scalar, brentq
ME = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, ME)
import k2_core as K
F = K.load_F(); NS, NZ, RM, MSUN, MPC = F.NS, F.NZ, F.RM, F.MSUN, F.MPC
REPO = F.REPO; RB = os.path.join(REPO, "rebuild_2026_10_22")
TS = open(os.path.join(RB, "CS2_core_law_out_of_sample", "cs2_out_of_sample.py")).read()
code = TS[TS.index("# ------------------------------------------------------------------ X-COP (matched-clumping profiles)"):TS.index("# ------------------------------------------------------------------ graders per law")]
CJ = json.load(open(os.path.join(RB, "CS2_core_law_out_of_sample", "cs2_out_of_sample_results.json"))); KX = {}
S = {"os": os, "np": np, "math": math, "csv": csv, "fits": fits, "minimize_scalar": minimize_scalar, "brentq": brentq, "REPO": REPO,
     "check": (lambda k, ok, msg: KX.__setitem__("CS2_" + k, bool(ok))), "R0C": CJ["calibration"]["r0_law"]["c"], "R0P": CJ["calibration"]["r0_law"]["p"], "SREF": 70.50}
exec(compile(code, "cs2_xcop_block", "exec"), S); XC = S["XC"]
XM = {}
for c in XC:
    p = os.path.join(REPO, "real_research", "data", "xcop", c["name"])
    with fits.open(os.path.join(p, f"{c['name']}_hydro_mass.fits")) as h: z = float(h[1].header["REDSHIFT"]); r5 = float(h[1].header["R500"])
    with fits.open(os.path.join(p, f"{c['name']}_fgas_profile.fits")) as h: g = h[1].data.copy(); rg = h[1].header["R500"]
    XM[c["name"]] = dict(z=z, r500=r5, Mg500=S["li"](g["RADIUS"] * rg, g["MGAS"], r5))
BASE = NZ["zn1_fn"]; K2 = K.make_k2(F, 1.0); K2M = K.make_k2(F, 0.5); PCm = 3.0857e16
def grade(fs, fn, foot):
    NS["FSTAR_INJ"] = fs; rows = []; per = {}
    for c in XC:
        nm = c["name"]; m = XM[nm]; mbx, Mbt = NS["_gc2_ext"](m["Mg500"], m["r500"] / 1e3, m["z"], 3.0 * 1.2 * m["Mg500"] * MSUN)
        rta = NS["r_ta_com"](Mbt) / (1 + m["z"]); f = fn(foot, "A_c2b_refit", dict(Mb=mbx, Mfair=NS["NAT_RRAT"] * Mbt, rta=rta), m["z"]); dd = []
        for x, r, mh, mb in c["rows"]:
            if x > 0.75: continue
            Mh = float(f(np.array([min(r * 1e3 * PCm, rta)]))[0]); dd.append(dict(x=x, d=math.log10(mh * MSUN / (mb * MSUN + Mh))))
        rows += dd; per[nm] = float(np.mean([v["d"] for v in dd]))
    d = np.array([v["d"] for v in rows])
    return dict(mean=float(d.mean()), rms=float(np.sqrt(np.mean(d ** 2))), n=int(len(d)), per_cluster=per,
                by_x={f"{x:g}": float(np.mean([v["d"] for v in rows if abs(v["x"] - x) < 1e-9])) for x in (0.1, 0.2, 0.3, 0.5, 0.7)})
xok = lambda x: abs(x["mean"]) <= 0.05 and x["rms"] <= 0.10
MUT = "--mutate" in sys.argv; OUT = []; RES = dict(cells={}, checks={})
def P(s): print(s, flush=True); OUT.append(s)
P("K2B1 X-COP key (record's XH1 read, standalone): kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed")
ZN4 = json.load(open(os.path.join(RB, "ZN4_cluster_resolution", "zn4_results.json")))["runs"]
models = {"k2_mut": K2M} if MUT else {"base": BASE, "k2": K2}
for lab, fn in models.items():
    for foot in ("canonical", "alt"):
        for fs in (0.034, 0.0615):
            g = grade(fs, fn, foot); g["word"] = "PASSES" if xok(g) else ("FAILS LOW" if g["mean"] < -0.05 else "FAILS" if g["mean"] > 0.05 else "FAILS (rms)")
            RES["cells"][f"{lab}|{foot}|{fs}"] = g
            P(f"  {lab:6s} {foot:9s} f* {fs}: X-COP mean {g['mean']:+.4f} rms {g['rms']:.4f} n {g['n']} -> {g['word']}; by x " + " ".join(f"{k} {v:+.3f}" for k, v in g["by_x"].items()))
if not MUT:
    ka = max(abs(RES["cells"][f"base|canonical|{fs}"][k] - ZN4[f"f* {fs}, X-COP's gas"]["xcop"][k]) for fs in (0.034, 0.0615) for k in ("mean", "rms"))
    RES["checks"]["KA_xcop_base_vs_ZN4"] = ka; P(f"KA-X (baseline reproduces ZN4's stored X-COP mean / rms, both f*): max |d| {ka:.1e} -> {'PASS' if ka <= 1e-3 else 'FAIL'}")
    df = max(abs(RES["cells"][f"{m}|alt|{fs}"]["mean"] - RES["cells"][f"{m}|canonical|{fs}"]["mean"]) for m in models for fs in (0.034, 0.0615)); RES["checks"]["footing_maxdiff"] = df
    P(f"footings: alt vs canonical max |d mean| {df:.1e}")
    RES["cs2_block_checks"] = KX
RES["k2stat"] = K.k2_summary()
json.dump(RES, open(os.path.join(ME, "xcop_results" + ("_MUTATE" if MUT else "") + ".json"), "w"), indent=1, default=float)
open(os.path.join(ME, "xcop" + ("_MUTATE" if MUT else "") + ".out"), "w").write("\n".join(OUT) + "\n")
