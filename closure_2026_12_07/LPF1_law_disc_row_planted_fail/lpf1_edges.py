"""LPF1 post step (D1): window ends by linear interpolation in log s, as the criteria say (lpf1.py printed the last
passing grid value). Reads lpf1.out only."""
import json, math
d = json.load(open("lpf1.out")); LINE = d["line"]; res = {}
def cross(sc, val, key, i0, step):
    i = i0
    while 0 <= i + step < len(sc):
        a, b = sc[i], sc[i + step]
        if (key(a) - val) * (key(b) - val) <= 0 and key(b) != key(a):
            t = (val - key(a)) / (key(b) - key(a))
            return math.exp(math.log(a["s"]) + t * (math.log(b["s"]) - math.log(a["s"])))
        i += step
    return None
for f in ("canonical", "alt"):
    sc = d[f]["scan"]; i1 = next(i for i, x in enumerate(sc) if abs(x["s"] - 1) < 1e-12)
    lo_r = cross(sc, LINE, lambda x: x["rms"], i1, -1); hi_r = cross(sc, LINE, lambda x: x["rms"], i1, +1)
    hi_u = cross(sc, 0.495, lambda x: x["U"], i1, +1)   # U is on a 0.01 grid; 0.50 passes, 0.49 fails
    lo_u = cross(sc, 0.805, lambda x: x["U"], i1, -1)
    res[f] = dict(rms_window=[lo_r, hi_r], U_window=[lo_u, hi_u],
                  gate_window=[max(lo_r, lo_u or 0), min(hi_r, hi_u or 9)] if d[f]["K2_pass"] else "NOT EVALUABLE (K2)")
    if d[f]["K2_pass"]:
        res[f]["kappa_window"] = [0.5 * x for x in res[f]["gate_window"]]
print(json.dumps(res, indent=1))
