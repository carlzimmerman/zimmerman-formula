"""median lg baryons inside R2 per sample, canonical, h 0.672 (helper of cff1_final.py)"""
import json, os
import numpy as np
def medians(HERE):
    J = lambda *p: json.load(open(os.path.join(HERE, *p))); H, T, S = J("tmp", "tab_HSC.json"), J("tmp", "tab_PTD.json"), J("tmp", "tab_S5.json"); b = J("cache", "L_base.json")["stat"]
    X7 = np.load(os.path.join(HERE, "..", "..", "rebuild_2026_10_22", "X7_cluster_core_significance", "x7_measure_percluster.npz"), allow_pickle=True); mg = np.asarray(X7["Mgas500"], float); z = np.round(np.asarray(X7["z"], float), 5); t = np.digitize(mg, np.quantile(mg, [1 / 3, 2 / 3]))
    k = [(q[2], q[3]) for q in b if q[0] == 0 and q[1] == "canonical" and q[3]]; xs = sorted(k); O = {}
    lab = {}
    for zz, tt in zip(z, t): lab.setdefault(float(zz), []).append(int(tt))
    for tt in range(3): O[f"KiDS G-OUT-M{tt + 1}"] = float(np.median([x for zz, x in k if lab.get(zz) and set(lab[zz]) == {tt}]))
    O["HSC"] = float(np.median([x for n in ("H_z1", "H_z2", "H_z3") for x in H[f"G0|0.672|{n}"]["x"]]))
    for n in ("LoCuSS", "CCCP", "CLASH", "XXL"): O[n] = float(np.median(T[f"{n}|0.672"]["x"]))
    O["SPT"] = float(np.median(S["SPT|0.672"]["x"])); O["eFEDS 2e+14"], O["eFEDS 5e+13"] = S["eFEDS_2e+14|0.672"]["x"], S["eFEDS_5e+13|0.672"]["x"]; O["X-COP"] = float(np.median([q[3] for q in b if q[0] == 1 and q[1] == "canonical"])); return O
