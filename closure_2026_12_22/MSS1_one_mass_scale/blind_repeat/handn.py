"""MSS1 blind: the N handed to LVM1, moved to the corrected masses. usage: handn.py <corrected tag> (cor or f0)
Each frozen N of LVM1's table is multiplied by (corrected / published) of the blind fit on the same hosts; the widths in ln N likewise.
one number slope: ratio of the RBS1 blind program (its single power law); pairs weighted: own ratio; the rest: headline ratio."""
import os, sys, json, ast, re
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(H, "..", "..", "..", "_external_data", "mss1_blind"); t = sys.argv[1]
s = open(os.path.join(H, "..", "..", "LVM1_light_and_motion", "blind_repeat", "lvm1_blind.py")).read()
N = ast.literal_eval(re.search(r"N_HAND = (\{.*?\}\})", s, re.S).group(1))
G = ast.literal_eval(re.search(r"RANGE = (\{.*?\})\n", s, re.S).group(1))
J = lambda p: json.load(open(os.path.join(B, p)))
p, c = J("knd1_pub/nmotion.json"), J("knd1_%s/nmotion.json" % t); rp, rc = J("rbs1_pub/real.json"), J("rbs1_%s/real.json" % t)
out = {"N_HAND": {}, "RANGE": {}}
for k in N:
    out["N_HAND"][k] = {}
    for f in N[k]:
        if k == "one number slope": r = [rc[f]["main"][x]["N"] / rp[f]["main"][x]["N"] for x in ("red", "blue")]
        else:
            q = "pairs weighted" if k == "pairs weighted" else "headline"; r = [a / b for a, b in zip(c[q][f]["N"], p[q][f]["N"])]
        out["N_HAND"][k][f] = [float(a * b) for a, b in zip(N[k][f], r)]; print(k, f, "ratio red, blue", np.round(r, 3), "N", np.round(out["N_HAND"][k][f], 2))
for f in G:
    o = []
    for i in (0, 1):
        w = lambda q: np.log(q["headline"][f]["pc"][i][2] / q["headline"][f]["pc"][i][0])
        g = np.log(np.array(G[f][i]) / N["headline"][f][i]) * w(c) / w(p); o.append((out["N_HAND"]["headline"][f][i] * np.exp(g)).tolist())
    out["RANGE"][f] = o; print("range", f, np.round(o, 2))
json.dump(out, open(os.path.join(B, "handn_%s.json" % t), "w"), indent=1)
