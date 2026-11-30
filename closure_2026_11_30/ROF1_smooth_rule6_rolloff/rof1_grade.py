#!/usr/bin/env python3
"""ROF1 grader (CRITERIA.md sections 4, 6): reads rof1_ko2_<tags>.json and rof1_light_<tag>.json, prints R_ext per member,
the G1 interpolation for the fitted width w* (linear in ln w, per footing, per key), and the row-12 distances.
  python3 -I -B rof1_grade.py <light tag> <ko2 tag> [<ko2 tag> ...] -> rof1_grade_<first ko2 tag>.json / .out
Adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import os, sys, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
LT, TAGS = sys.argv[1], sys.argv[2:]
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
R = {}; CHK = {}
for t in TAGS:
    d = json.load(open(os.path.join(HERE, f"rof1_ko2_{t}.json"))); CHK[t] = d["checks"]
    for ft in ("canonical", "alt"):
        for kind in ("primary", "secondary", "untied"):
            for key, v in d["foot"][ft][kind].items():
                R.setdefault(ft, {}).setdefault(kind, {})[key] = v
L = json.load(open(os.path.join(HERE, f"rof1_light_{LT}.json")))
P(f"checks: " + "; ".join(f"{t}: {sum(c.values())} of {len(c)} pass" + ("" if all(c.values()) else f" (FAIL: {[k for k, v in c.items() if not v]})") for t, c in CHK.items()))
DATA = {}; RES = dict(lane="ROF1", part="grade", tags=TAGS, light=LT, foot={})
for ft in ("canonical", "alt"):
    F = {}; RES["foot"][ft] = F
    dat = {kind: R[ft][kind]["data (check against ko2.json)"] for kind in R[ft]}
    st = {kind: {ty: math.hypot(dat[kind][ty]["s"], 0.05) for ty in ("late", "early")} for kind in dat}
    mems = sorted({k.split(" | ")[0] for k in R[ft]["primary"] if " | " in k})
    P(f"\n[{ft}] data: " + "; ".join(f"{kind} late {dat[kind]['late']['R']:.3f} +- {st[kind]['late']:.3f}, early {dat[kind]['early']['R']:.3f} +- {st[kind]['early']:.3f}" for kind in dat))
    for m in mems:
        row = {}
        for kind in ("primary", "secondary", "untied"):
            v = R[ft][kind][f"{m} | noiseless"]
            row[kind] = {ty: dict(R=v[ty]["R"], d=(dat[kind][ty]["R"] - v[ty]["R"]) / st[kind][ty], law_flag=bool(abs(v[ty]["R"] - 1) < 2 * st[kind][ty])) for ty in ("late", "early")}
        F[m] = row
        P(f"  {m:8s} " + " | ".join(f"{kind}: late {row[kind]['late']['R']:.4f} (d {row[kind]['late']['d']:+.2f}), early {row[kind]['early']['R']:.4f} (d {row[kind]['early']['d']:+.2f})" for kind in row))
    # G1 interpolation: R_early(primary) against ln w, per key (w -> 0 limit: member A)
    for key in ("K1", "K2", "K3"):
        ws = sorted([(float(m.split(":")[1]), m) for m in mems if m.startswith(key + ":") and m.split(":")[1] != "inf"])
        if not ws: continue
        xs = [math.log(w) for w, _ in ws]; ys = [F[m]["primary"]["early"]["R"] for _, m in ws]
        rng = (min(ys + ([F["A"]["primary"]["early"]["R"]] if "A" in F else [])), max(ys))
        hit = None
        for a in range(len(xs) - 1):
            for tgt in (0.487,):
                if (ys[a] - tgt) * (ys[a + 1] - tgt) <= 0:
                    hit = math.exp(xs[a] + (tgt - ys[a]) * (xs[a + 1] - xs[a]) / (ys[a + 1] - ys[a])); break
            if hit: break
        if hit is None and "A" in F and ys and (F["A"]["primary"]["early"]["R"] - 0.487) * (ys[0] - 0.487) <= 0:
            hit = "below the smallest grid width (interpolate from A)"
        F[f"G1_{key}"] = dict(widths=[w for w, _ in ws], R_early=ys, range=rng, w_star=hit, reach=bool(rng[1] >= 0.416))
        P(f"  G1 {key}: R_early(primary) over w = {[w for w, _ in ws]}: {[round(y, 4) for y in ys]}; w* (R = 0.487, linear in ln w) = {hit}")
RES["checks"] = CHK
json.dump(RES, open(os.path.join(HERE, f"rof1_grade_{TAGS[0]}.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, f"rof1_grade_{TAGS[0]}.out"), "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 and 5.41 FITTED.\n")
