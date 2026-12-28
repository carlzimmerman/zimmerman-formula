"""SLG1, part D: GIC1's own program and starts, only the time step changed; the meetings stay every 4 million years.   python3 -W ignore -B slg1_direct.py WHAT   (a1 a2 a3: alt with the limit, 20,000, mirrored; c: canonical 160,000, GIC1's voting start; k: GIC3's lone 3e10, five rules; v0 v1: GIC3's canonical 1e11 with 80,000, alone and round)"""
import os, sys, json, time; ME = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(ME)); sys.dont_write_bytecode = True; BOX = ROOT + "/_external_data/slg1/direct"; os.makedirs(BOX, exist_ok=True)
def go(what, cut):
    """cut: into how many parts GIC1's step of 0.002 is cut"""
    p = "%s/%s_%d.json" % (BOX, what, cut)
    if os.path.exists(p): return json.load(open(p))
    import numpy as np; t = time.time(); lg = "%s, step cut in %d" % (what, cut)
    if what[0] in "ac":
        sys.path.insert(0, ROOT + "/closure_2026_12_27/GIC1_galaxies_in_clusters_all_rules"); import gic1 as g; g.DT, g.EVERY = .002 / cut, 2 * cut; Ms, Re = g.GAL["1e11"]; g.C.RR = [4 / 3 * Re, 10., 30., 100.]; NS = g.NS
        if what == "c": N, sd = 160000, 1; g.C.NC = N; x, v, m, i = g.C.build("canonical", Ms, Re); o, c = g.move("canonical", x, v, m, None, lam=0., Ms=Ms, log=lg)
        else:
            N, sd = 20000, int(what[1]); g.C.NC = N; x, v, m, i = g.C.build("alt", Ms, Re, seed=sd)
            for a, b in ((0, NS), (NS, NS + N)): h = (b - a) // 2; x[a + h:b] = -x[a:a + h]; v[a + h:b] = -v[a:a + h]
            o, c = g.move("alt", x, v, m, None, lam=.2, Ms=Ms, seed=sd, log=lg)
    else:
        sys.path.insert(0, ROOT + "/closure_2026_12_28/GIC3_galaxies_when_only_calm_breaks_calm"); import gic3 as g; g.ns["DT"], g.ns["EVERY"] = .002 / cut, 2 * cut; g.BOX = BOX; st, gn, orb = {"k": ("alt5", "3e10", "alone"), "v0": ("canonical", "1e11", "alone"), "v1": ("canonical", "1e11", "round500")}[what]; z = g.one(st, gn, orb, 80000, "_cut%d" % cut); o, c = z["out"], z["count"]
    z = dict(what=what, cut=cut, out=o, count=c, sec=time.time() - t); json.dump(z, open(p + ".part", "w")); os.replace(p + ".part", p); return z
if __name__ == "__main__": [go(w.split(":")[0], int(w.split(":")[1])) for w in sys.argv[1:]]
