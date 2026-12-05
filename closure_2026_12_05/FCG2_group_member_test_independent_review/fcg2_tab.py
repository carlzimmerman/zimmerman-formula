#!/usr/bin/env python3
"""FCG2 D1: information-only tabulation of fcg2.json (no new computation of any graded number).
POST HOC, information only. Adopts nothing.   python3 -B fcg2_tab.py -> fcg2_tab.out"""
import os, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(HERE, "fcg2.json"))); L = []
def P(s=""): print(s); L.append(s)
P("FCG2 D1 tabulation of fcg2.json. POST HOC, information only.")
for f in ("canonical", "alt"):
    sd = R["primary"][f]["sd"]; Dm = R["primary"][f]["D"]
    P(f"\n[{f}] measured D {Dm:+.4f} +- {sd:.4f}")
    for rd in ("L-A", "L-B", "L-ACT", "L-PB"):
        cs = {k: v for k, v in R["cells"][f].items() if k.startswith(rd + "|")}
        sep = lambda v: abs(v["D"] - Dm) > 2 * sd
        fa = [v for v in cs.values() if v["g10a"]["fails"]]; pa = [v for v in cs.values() if not v["g10a"]["fails"]]
        P(f"  {rd:6s} G10a FAILS {len(fa):3d} (separated at 2 sd {sum(map(sep, fa)):3d}, not separated {len(fa) - sum(map(sep, fa)):3d}); "
          f"PASSES {len(pa):3d} (separated {sum(map(sep, pa)):3d})")
        reas = [(k, v) for k, v in cs.items() if k.split("|")[4] in ("W1", "W4", "W5")]
        rf = [(k, v) for k, v in reas if v["g10a"]["fails"]]; rm = [(k, v) for k, v in reas if v["nmove"] > 0]
        if rf:
            k, v = min(rf, key=lambda kv: abs(kv[1]["D"]))
            P(f"         smallest |pred D| among reasonable FAILING cells: {k} D {v['D']:+.3f} ({v['nmove']} move: {', '.join(v['movers'])}); separated: {sep(v)}")
        if rm:
            k, v = min(rm, key=lambda kv: abs(kv[1]["D"]))
            P(f"         smallest |pred D| among reasonable cells with a mover: {k} D {v['D']:+.3f} ({v['nmove']} move: {', '.join(v['movers'])}); separated: {sep(v)}")
        mv = [v for v in cs.values() if v["nmove"] > 0 and v["Dmv"] is not None]
        ns = sum(1 for v in mv if abs(v["Dmv"] - v["Dmv0"]) > 2 * sd * math.sqrt(39 / v["nmv_stat"]))
        P(f"         movers-only D, approximate sd (NOT frozen): separated at 2 sd in {ns} of {len(mv)} cells with movers in the data test")
    for rd in ("L-A", "L-ACT"):
        v = R["cells"][f]["|".join([rd, "HP1", "D1", "Mb", "W1", "1"])]
        P(f"  primary cell {rd}: movers-only D measured {v['Dmv0']:+.3f}, predicted {v['Dmv']:+.3f} ({v['nmv_stat']} movers in the data test; approx sd {sd * math.sqrt(39 / v['nmv_stat']):.3f})")
open(os.path.join(HERE, "fcg2_tab.out"), "w").write("\n".join(L) + "\n")
