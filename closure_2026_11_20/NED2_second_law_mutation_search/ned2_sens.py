#!/usr/bin/env python3
"""NED2 sensitivity of the audit-pass formulas (AMENDMENT_A2.md; POST HOC, reported only, sets no label).
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Usage (from this folder): OMP_NUM_THREADS=1 nice -n 15 python3 ned2_sens.py  -> sens.out, sens.json"""
import sys, json, math, time
import numpy as np
sys.dont_write_bytecode = True
import ned2_core as nc
import ned2_audit_lib as al
from ned2_core import FOOTS, HERE

T0 = time.time(); OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

aud = json.load(open(HERE / "audit.json"))
keep = [r for r in aud["rows"] if r["passes_audit_both"]]
P(f"NED2 sensitivity (post hoc). Formulas that passed the audit pass on both footings: {len(keep)}. kappa = 1/2 FITTED.")
runs = [("as audited", dict(no_exp=1.5, forest_lm=(10.0,))),
        ("orbit-count profile exponent 1 (frozen 3/2)", dict(no_exp=1.0, forest_lm=(10.0,))),
        ("orbit-count profile exponent 2", dict(no_exp=2.0, forest_lm=(10.0,))),
        ("strict forest masses log M_b 8.0-11.0 (SLR2b's reported set)", dict(no_exp=1.5, forest_lm=tuple(np.round(np.arange(8.0, 11.01, 0.5), 2))))]
res = {}
for name, sens in runs:
    nc.SENS.update(sens)
    envs = {f: nc.Env(f) for f in FOOTS}
    PR = {f: al.probes(envs[f]) for f in FOOTS}
    fam = {}
    rows = []
    for r in keep:
        key = al.parse(r["key"])
        ok = {}
        for f in FOOTS:
            sp, ss, t02 = PR[f]
            g = nc.grade(envs[f], dict(key=key, form=r["form"], fine=True, br_only=3, extra_soft=[(sp, nc.MU_SPARC[f])], t02=t02),
                         want_null=False)
            ok[f] = (g["first_fail"], (g.get("window") or {}).get("ranges"))
        both = all(ok[f][0] is None for f in FOOTS)
        d = fam.setdefault(r["fam"], [0, 0]); d[0] += 1; d[1] += both
        rows.append(dict(key=r["key"], form=r["form"], fam=r["fam"], both=both, c=ok["canonical"], a=ok["alt"]))
    res[name] = dict(n_both=sum(x["both"] for x in rows), families=fam, rows=rows)
    P(f"\n{name}: {res[name]['n_both']} of {len(keep)} still pass on both footings [{time.time() - T0:.0f} s]")
    P("   " + "; ".join(f"{k} {v[1]}/{v[0]}" for k, v in sorted(fam.items(), key=lambda kv: -kv[1][0])))
    if name != "as audited":
        fails = {}
        for x in rows:
            if not x["both"]:
                k = x["c"][0] or x["a"][0]
                fails[k] = fails.get(k, 0) + 1
        P(f"   first failing gate of those that drop: {fails}")
json.dump(res, open(HERE / "sens.json", "w"), indent=1, default=float)
P(f"\nwall {time.time() - T0:.1f} s. kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
open(HERE / "sens.out", "w").write("\n".join(OUT) + "\n")
