#!/usr/bin/env python3
"""GPC1 re-grade (FROZEN_CRITERIA.md): ESH1's H-Z combined level L_out with the eRASS1 gas corrected by this lane's measured
deep / eRASS1 offset in the ESH1 regime (gpc1_compare.json), both footings, f* 0.034 / 0.0615, h 0.672 / 0.686.
Reuses ESH1's grader read-only, as CAG1 does: esh1_grade.py is exec'd up to its read-out; nothing is written there.
    python3 -I gpc1_regrade.py      -> gpc1_regrade.json, gpc1_regrade.out
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, sys, json, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ESH = os.path.join(os.path.dirname(HERE), "ESH1_erass1_independent_shear_outer")
SRC = open(os.path.join(ESH, "esh1_grade.py")).read(); SRC = SRC[:SRC.index("RES = dict(tag=TAG")]
_argv = sys.argv; sys.argv = [os.path.join(ESH, "esh1_grade.py")]
E = {"__file__": os.path.join(ESH, "esh1_grade.py"), "__name__": "esh1_ro"}; exec(compile(SRC, "esh1_grade_ro", "exec"), E); sys.argv = _argv
F = E["F"]; LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
C = json.load(open(os.path.join(HERE, "gpc1_compare.json"))); d0, sd = C["correction"]["v"], C["correction"]["s"]
def mstar_k18(M500): return 10 ** (12.71 + 0.59 * (math.log10(M500) - 14.5))   # CAG1's K18 relation
_C = {}
def formb_cl(c, k, fs, h, foot):
    if fs == "k18": fs = mstar_k18(c["M500cat"] * 1e13) / (c["MGAS500"] * 1e11 * k)
    key = (c["name"], k, fs, h, foot)
    if key not in _C:
        z = c["cat_z"]; q = F.qd(z, h); mg = c["MGAS500"] * 1e11 * k * q ** 2.5; R5 = c["R500_kpc"] / 1e3 * q
        Rp, o = E["formb_full"](mg, R5, z, fs, False, foot); _C[key] = (Rp, o, q)
    return _C[key]
def model(k, fs, h, foot):
    def fn(c, r):
        Rp, o, q = formb_cl(c, k, fs, h, foot); ds, sg = o["B"]
        DS = q * E["interp_log"](Rp, ds, q * r); SG = q * E["interp_log"](Rp, sg, q * r); return DS / (1 - c["Lz"] * SG)
    return fn
def hz(fn):
    gs = []
    for b in ("H_z1", "H_z2", "H_z3"):
        R, d, s = E["dset"](b); gs.append(E["grade"](R, d, s, E["stack"](E["ZB"][b], R, fn)))
    L = E["comb"](gs, "L"); return dict(v=L["v"], s=L["s"], Z=L["Z"], word=E["word"](L["v"], L["Z"], L["s"]))
OUT = dict(correction=dict(v=d0, s=sd), runs={})
P(f"GPC1 re-grade: ESH1 H-Z combined L_out (1.9-3.05 h70^-1 Mpc), gas x 1.012 x 10^Delta; Delta = {d0:+.3f} +- {sd:.3f}; kappa = 1/2 and X FITTED; not theory closed")
ST = json.load(open(os.path.join(ESH, "esh1_results.json")))["HZ_combined"]["formB"]
cases = [("ESH1 base (Delta 0)", 0.0), ("Delta central", d0), ("Delta +1 sigma", d0 + sd), ("Delta -1 sigma", d0 - sd), ("Delta +2 sigma (upper)", d0 + 2 * sd)]
for foot in ("canonical", "alt"):
    for fs in (0.034, 0.0615):
        for h in (0.672, 0.686):
            for lab, dd in cases:
                r = hz(model(1.012 * 10 ** dd, fs, h, foot)); OUT["runs"][f"{foot}|{fs}|{h}|{lab}"] = r
                extra = ""
                if dd == 0.0:
                    st = ST.get(f"{foot}|{fs}|{h}", {}).get("L", {}).get("v"); extra = f"  (ESH1 stored {st:+.4f})" if st is not None else ""
                P(f"  {foot:9s} f* {fs:<6} h {h}  {lab:24s} L_out {r['v']:+.4f} +- {r['s']:.4f} (Z {r['Z']:+.1f}) {r['word']}{extra}")
# reported only: CAG1's supported joint set (gas x 1.091, K18 stars) with this lane's Delta on top
for foot in ("canonical", "alt"):
    for lab, dd in (("CAG1 joint (Delta 0)", 0.0), ("CAG1 joint + Delta central", d0)):
        r = hz(model(1.091 * 10 ** dd, "k18", 0.672, foot)); OUT["runs"][f"{foot}|k18|0.672|{lab}"] = r
        P(f"  (reported) {foot:9s} {lab:28s} L_out {r['v']:+.4f} +- {r['s']:.4f} (Z {r['Z']:+.1f}) {r['word']}")
ok = all(abs(OUT["runs"][f"{f}|{fs}|{h}|ESH1 base (Delta 0)"]["v"] - ST[f"{f}|{fs}|{h}"]["L"]["v"]) <= 0.001 for f in ("canonical", "alt") for fs in (0.034, 0.0615) for h in (0.672, 0.686) if f"{f}|{fs}|{h}" in ST)
P(f"KA-R (base reproduces ESH1 stored L_out within 0.001 where stored): {'PASS' if ok else 'FAIL'}"); OUT["KA_R"] = ok
fd = max(abs(OUT["runs"][f"canonical|{fs}|{h}|{lab}"]["v"] - OUT["runs"][f"alt|{fs}|{h}|{lab}"]["v"]) for fs in (0.034, 0.0615) for h in (0.672, 0.686) for lab, _ in cases)
P(f"footings: max |canonical - alt| L_out {fd:.1e}"); OUT["footing_maxdiff"] = fd
json.dump(OUT, open(os.path.join(HERE, "gpc1_regrade.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "gpc1_regrade.out"), "w").write("\n".join(LOG) + "\n")
