#!/usr/bin/env python3
"""NED2 first audit pass over the frozen run's survivors (AMENDMENT_A2.md; POST HOC, sets no frozen label).
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Usage (from this folder): OMP_NUM_THREADS=1 nice -n 15 python3 ned2_audit.py  -> audit.out, audit.json"""
import sys
import json
import math
import time
from fractions import Fraction

import numpy as np

sys.dont_write_bytecode = True
import ned2_core as nc
from ned2_core import FOOTS, HERE, MSUN, KPC, PC, MSPC3

T0 = time.time()
OUT = []


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


from ned2_audit_lib import parse, probes, SPARC_RHO, SATURN_RHO  # noqa: E402


recs = [json.loads(l) for l in open(HERE / "search_log.jsonl")]
sv = [r for r in recs if "s4" not in r and r["c"]["label"].startswith("SURVIVOR") and r["a"]["label"].startswith("SURVIVOR")]
P(f"NED2 audit pass (AMENDMENT A2, post hoc). Survivors of the frozen run: {len(sv)}. kappa = 1/2 FITTED; not theory closed.")
envs = {f: nc.Env(f) for f in FOOTS}
PR = {f: probes(envs[f]) for f in FOOTS}
res = []
tally = {k: {f: 0 for f in FOOTS} for k in ("frozen", "R", "RA", "RB", "RC", "RAB", "RABC")}
both = {k: 0 for k in tally}
for r in sv:
    key = parse(r["key"])
    row = dict(key=r["key"], form=r["form"], fam=r["fam"], origin=r["origin"])
    for f in FOOTS:
        e = envs[f]
        sp, ss, t02 = PR[f]
        ceil = nc.MU_SPARC[f]
        runs = dict(frozen={}, R=dict(fine=True), RA=dict(fine=True, br_only=3),
                    RB=dict(fine=True, extra_soft=[(sp, ceil)]), RC=dict(fine=True, t02=t02),
                    RAB=dict(fine=True, br_only=3, extra_soft=[(sp, ceil)]),
                    RABC=dict(fine=True, br_only=3, extra_soft=[(sp, ceil)], t02=t02))
        d = {}
        for name, opt in runs.items():
            g = nc.grade(e, dict(key=key, form=r["form"], **opt), want_null=False)
            d[name] = dict(label=g["label"], ff=g["first_fail"], window=(g.get("window") or {}).get("ranges"),
                           mu_fac=(g.get("window") or {}).get("mu_fac"))
            tally[name][f] += g["first_fail"] is None
        gE = nc.grade(e, dict(key=key, form=r["form"], fine=True, br_only=3, extra_soft=[(sp, ceil), (ss, nc.SATURN)], t02=t02),
                      want_null=False)
        d["RABC_E"] = dict(label=gE["label"], ff=gE["first_fail"])
        row[f] = d
    for k in tally:
        both[k] += all(row[f][k]["ff"] is None for f in FOOTS)
    row["passes_audit_both"] = bool(all(row[f]["RABC"]["ff"] is None for f in FOOTS))
    res.append(row)

P("\ncheck | no gated row fails: canonical | alt | both footings   (of the 130)")
names = dict(frozen="frozen gates, recomputed", R="R fine grid", RA="R + A one density field (B2)", RB="R + B inside the galaxy (SPARC)",
             RC="R + C mean background late (T0.2)", RAB="R + A + B", RABC="R + A + B + C (the audit pass)")
for k, nm in names.items():
    P(f"{nm} | {tally[k]['canonical']} | {tally[k]['alt']} | {both[k]}")

P("\n=== by family: survivors -> after R / R+A / R+B / R+C / all four (both footings) ===")
fam = {}
for row in res:
    d = fam.setdefault(row["fam"], dict(n=0, R=0, RA=0, RB=0, RC=0, RABC=0, where={}))
    d["n"] += 1
    for k in ("R", "RA", "RB", "RC", "RABC"):
        d[k] += all(row[f][k]["ff"] is None for f in FOOTS)
    w = row["canonical"]["RABC"]["ff"] or "none"
    d["where"][w] = d["where"].get(w, 0) + 1
for name, d in sorted(fam.items(), key=lambda kv: -kv[1]["n"]):
    P(f"{name}: {d['n']} -> R {d['R']}, R+A {d['RA']}, R+B {d['RB']}, R+C {d['RC']}, all {d['RABC']}; first failing gate under all four (canonical) {d['where']}")

keep = [row for row in res if row["passes_audit_both"]]
P(f"\n=== formulas that pass the audit pass on both footings: {len(keep)} ===")
for row in keep:
    c, a = row["canonical"], row["alt"]
    P(f"  {row['key']} {row['form']} [{row['origin']}]: window log10 X_c c {c['RABC']['window']} (mu x{c['RABC']['mu_fac']}) "
      f"a {a['RABC']['window']} (mu x{a['RABC']['mu_fac']}); Solar System probe with the solar-wind density (reported only): "
      f"c {'soft' if c['RABC_E']['ff'] is None else 'FAILS'} / a {'soft' if a['RABC_E']['ff'] is None else 'FAILS'}")

# the null, regrouped by which two blocks carry SOFT
S = json.load(open(HERE / "search_summary.json"))
blocks = ["early", "seed", "web", "forest", "KiDS", "RC100"]
P("\n=== shuffled-gate null regrouped by the pair of blocks that must be SOFT (largest count over the stiff-line swaps) ===")
nullg = {}
for f in FOOTS:
    cnt = S["null"][f"{f}_open"]["counts"]
    g = {}
    for a_, n in zip(S["assignments"], cnt):
        k = "+".join(b for b, t in zip(blocks, a_) if t == "SOFT")
        g[k] = max(g.get(k, 0), n)
    nullg[f] = g
    oth = [v for k, v in g.items() if k != "KiDS+RC100"]
    P(f"{f}: real pair KiDS+RC100 {g['KiDS+RC100']}; the other 14 pairs: " + ", ".join(f"{k} {v}" for k, v in sorted(g.items(), key=lambda kv: -kv[1]) if k != "KiDS+RC100")
      + f"; mean {np.mean(oth):.1f}, max {max(oth)}")
json.dump(dict(note="POST HOC first audit pass (AMENDMENT_A2.md). Sets no frozen label. kappa = 1/2 FITTED; not theory closed.",
               tally=tally, both=both, families=fam, rows=res, null_by_soft_pair=nullg, wall_s=round(time.time() - T0, 1)),
          open(HERE / "audit.json", "w"), indent=1, default=float)
P(f"\nwall {time.time() - T0:.1f} s. kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
open(HERE / "audit.out", "w").write("\n".join(OUT) + "\n")
