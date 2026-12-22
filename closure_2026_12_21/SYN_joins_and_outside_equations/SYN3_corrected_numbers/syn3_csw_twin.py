#!/usr/bin/env python3
"""SYN3: CSW's control (every system below the switch, a0 times 10; it must cost 10 in chi-square) on the corrected cluster rows. CSW's own functions, read only.
python3 -B syn3_csw_twin.py -> syn3_csw_twin.out"""
import contextlib, io, json, os, sys, warnings
import numpy as np
warnings.filterwarnings("ignore"); sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); D21 = os.path.dirname(os.path.dirname(HERE)); CD = os.path.join(D21, "CLD_ten_cluster_doors"); C = os.path.join(D21, "CSW_which_side_of_the_switch", "csw_grade.py"); OUT = []
def P(s): print(s, flush=True); OUT.append(s)
q = open(C).read(); a = {"__file__": C, "__name__": "ro"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(q[:q.index("RES = {}")], C, "exec"), a)
s = open(os.path.join(CD, "cld_combine.py")).read(); g = {"__file__": os.path.join(CD, "cld_combine.py"), "__name__": "ro"}; exec(compile(s[:s.index("def pulls(")], "cc", "exec"), g); run, CJ = g["run"], g["CJ"]; ok = True
def chi(ft, h, sh, on, fix, drop=True):
    g["L"]["x04"] = {"formb": {k: {str(h): [v, 0.]} for k, v in sh.items()}}; o = run("formb", ft, h, on=on + ("x04",), fixA=fix, gal=False); return CJ.evaluate(o["r"], o["S"], o["T"], np.array([i for i in range(len(o["r"])) if not (drop and o["names"][i] in a["NCLEAN"])]))[0]
for lab, on, fix in (("as CSW ran it (stored +9.0 / +13.8)", (), False), ("JCF1's own errors corrected", (), True), ("every supported correction", ("c03", "c06", "c07", "c09"), True)):
    for ft in a["FEET"]:
        d = []
        for h in a["HS"]:
            b, z = a["levels"](ft, h, 100, "twin")[0], a["levels"](ft, h, 0)[0]; tw = {k: b[k] - z[k] for k in b}; tw.update(a["kids"](ft, h, "twin") or {}); d.append(chi(ft, h, tw, on, fix) - chi(ft, h, {}, on, fix))
        if lab.startswith("as CSW"): ok &= abs(min(d) - {"canonical": 9.0, "alt": 13.8}[ft]) < .06
        P(f"{lab:38s} {ft:9s} control {d[0]:+.1f} / {d[1]:+.1f}; smaller {min(d):+.1f} against 10: {'BITES, a verdict is allowed' if min(d) >= 10 else 'NO VERDICT'}")
P("the 17-row version of CSW (with the pointed clusters): control, and change of chi-square with the switch moved (smaller-h / larger-h)")
Q = json.load(open(os.path.join(D21, "CSW_which_side_of_the_switch", "csw_grade.json")))["footings"]
for lab, on, fix in (("as CSW ran it", (), False), ("JCF1's own errors corrected", (), True), ("every supported correction", ("c03", "c06", "c07", "c09"), True)):
    for ft in a["FEET"]:
        z = {h: chi(ft, h, {}, on, fix, False) for h in a["HS"]}; d = []; e = {}
        for h in a["HS"]:
            b, w = a["levels"](ft, h, 100, "twin")[0], a["levels"](ft, h, 0)[0]; tw = {k: b[k] - w[k] for k in b}; tw.update(a["kids"](ft, h, "twin") or {}); d.append(chi(ft, h, tw, on, fix, False) - z[h])
        for k, v in Q[ft]["scan"].items():
            if "v*" in k and k != "0 v*": e[k] = [chi(ft, h, v["shifts"][str(h)], on, fix, False) - z[h] for h in a["HS"]]
        if lab.startswith("as CSW"): ok &= all(abs(e[k][j] - Q[ft]["scan"][k]["all17"][str(h)][1]) < .01 for k in e for j, h in enumerate(a["HS"]))
        hit = [k for k in e if max(e[k]) >= 4]; c1 = e["1 v*"]; P(f"{lab:30s} {ft:9s} control {min(d):+.1f} | " + "; ".join(f"{k} {x:+.1f}/{y:+.1f}" for k, (x, y) in e.items()) + f" | Part 1 {'HELPS' if max(c1) <= -4 else 'HURTS' if max(c1) >= 4 else 'NO CHANGE'}; Part 2 limit {hit[0] if hit else 'none'}")
P("known answer: " + ("PASS" if ok else "FAIL")); open(os.path.join(HERE, "syn3_csw_twin.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if ok else 1)
