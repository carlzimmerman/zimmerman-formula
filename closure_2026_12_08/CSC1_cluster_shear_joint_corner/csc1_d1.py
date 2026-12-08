#!/usr/bin/env python3
"""CSC1 D1 (post-result, DEPARTURES.md D1): K0c failed its frozen 1e-6 line (max |dZ| 1.3e-4; pred differs by <= 1.5e-5
because the gas edge entered as 10^0.005 x 10^0.017 per cluster, not as RTG13's single 10^0.022). This script re-runs the
GENEROUS corner's pred job with the gas edge entered through RTG13's own text route (GAS with 0.022, R1 factors on top),
so the route K0c tested is not used, and prints the corner beside csc1's. Changes no frozen word; writes csc1_d1.out/json.
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing."""
import io, json, os, sys, contextlib
HERE = os.path.dirname(os.path.abspath(__file__))
T = open(os.path.join(HERE, "csc1.py")).read()
cut = T.index("\n# ------------------------------------------------------------------ the corners")
T = T[:cut].replace('if __name__ == "__main__" and sys.argv[1:] != ["report"]:', 'if False:')
G = {"__file__": os.path.join(HERE, "csc1.py"), "__name__": "csc1_d1"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(T, os.path.join(HERE, "csc1.py"), "exec"), G)
GAS22 = G["GAS"].replace("0.111", "0.022"); assert GAS22 != G["GAS"]
def xfile22(dump, lcdm=False):
    x = G["xfile"](dict(fac="C1A", mc=0.0, lcdm=lcdm), dump)
    x = x.replace(G["GAS5"], GAS22, 1)
    old = "repr(10 ** 0.005)"; assert x.count(old) == 2; x = x.replace(old, "repr(10 ** 0.022)")
    return x
import numpy as np
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
CJ = G["CJ"]; FS = G["FS"]; FEET = G["FEET"]; HH2 = G["HH2"]
for name, lc in (("CG22", False), ("LG22", True)):
    for fs in FS:
        f = os.path.join(CJ, f"{name}_{fs}.json"); dump = f[:-5] + "_dump.npz"
        if not os.path.exists(f):
            R = G["run"](fs, "fs", xfile22(dump, lc), G["SH"])
            O = dict(job=name, fs=fs, cells={ft: {h: c[h][G["KEY"]] for h in HH2} for ft, c in ((ft, G["cellsf"](R, ft)) for ft in FEET)})
            json.dump(O, open(f, "w"), default=float)
        G["J"][(name, fs)] = json.load(open(f)); G["DMP"][(name, fs)] = dict(np.load(dump))
# control: the text route with R1 off is RTG13's GASP job exactly when the factor file is all ones is not run here;
# instead the CG22 pred is compared with csc1's CG pred (they differ only by the route)
AP, nred, FU, ZJ = G["AP"], G["nred"], G["FU"], G["ZJ"]; ZT = G["ZT"]
RES = {}
P("CSC1 D1: GENEROUS corner with the gas edge through RTG13's text route (GAS 0.022), R1 factors on top, offsets x 0")
for foot in FEET:
    for lc, nm, nm0 in ((False, "CG22", "CG"), (True, "LG22", "LG")):
        zs = []
        for fs in FS:
            for h in HH2:
                kc = f"{fs}|{h}"; n = nred(h, rand="EXT", leak="T", boost="Bmir", nz=FU, m=0.98); nmlt = nred(h, boost="Bmir", nz=FU, m=0.98)
                A_, p_ = AP(nm, fs, foot, h, n); Am, _ = AP(nm, fs, foot, h, nmlt); c = ZJ(nm, fs, foot, h); s = c["s"] * Am / c["meas"]
                p2 = p_ * 1.11 + (0 if lc else ZT[kc]["slope"] + ZT[kc]["seed"]); z = (A_ - p2) / s
                _, p0 = AP(nm0, fs, foot, h, n); zs.append(z)
                RES[f"{foot}|{nm}|{kc}"] = dict(A=A_, pred=p2, s=s, Z=z, dpred_vs_factor_route=p_ - p0)
                P(f"  {foot} {nm} f* {fs} {h}: Z {z:+.4f} (pred before x1.11 differs from the factor route by {p_ - p0:+.2e})")
        if not lc:
            under = {fs: all(RES[f"{foot}|{nm}|{fs}|{h}"]["Z"] <= 2 for h in HH2) for fs in FS}
            P(f"  {foot}: reading {'REACHES THE LINE' if any(under.values()) else 'STANDS'} (under at f* 0.034 {under['0.034']}, 0.0615 {under['0.0615']})")
json.dump(RES, open(os.path.join(HERE, "csc1_d1.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "csc1_d1.out"), "w").write("\n".join(OUT) + "\n")
