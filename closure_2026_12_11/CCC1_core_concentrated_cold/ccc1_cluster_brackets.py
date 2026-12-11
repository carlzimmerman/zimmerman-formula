#!/usr/bin/env python3
"""CCC1 brackets K2 (v_th from the SLACS line + 2 sigma) and GM (gate on M_b,tot) on G13a, additive reading, X-COP-fitted
(eta, s), all four cells. Reuses ccc1_clusters.py's definitions (exec of its text up to its first run line).
    nice -n 15 python3 -I -B ccc1_cluster_brackets.py -> ccc1_cluster_brackets.json / .out
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import os, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); SRC = open(os.path.join(HERE, "ccc1_clusters.py")).read()
NS = {"__file__": os.path.join(HERE, "ccc1_clusters.py"), "__name__": "ccc1c"}
exec(compile(SRC[:SRC.index('P("CCC1 clusters: G13a')], NS["__file__"], "exec"), NS)
P, RES, FIT, MJ, chain, FEET, FS = NS["P"], NS["RES"], NS["FIT"], NS["MJ"], NS["chain"], NS["FEET"], NS["FS"]
RES.clear(); RES.update(lane="CCC1 cluster brackets", criteria="0a4372ee08", chain={})
def save():
    json.dump(RES, open(os.path.join(HERE, "ccc1_cluster_brackets.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "ccc1_cluster_brackets.out"), "w").write("\n".join(NS["OUT"]) + "\n")
eta = {f: FIT["add"][f][0] for f in FEET}; s = {f: FIT["add"][f][1] for f in FEET}
for tag, upd in (("K2", dict(vth=MJ["gate"]["v_th_K2"])), ("GM", dict(mth=MJ["gate"]["M_th"]))):
    NS["VTH"] = upd.get("vth", NS["VTH"])
    orig = NS["xfile"]
    def xf(cfg, orig=orig, upd=upd): cfg = dict(cfg); cfg.update(upd); return orig(cfg)
    NS["xfile"] = xf
    for fs in FS:
        C, _ = chain(f"BRACKET-{tag}", fs, "core_add", eta=eta, s=s, log=True)
        last = {}
        for x in C.pop("log"): last[(x["foot"], x["hk"], x["i"])] = x
        C["n_on"] = {ft: sum(v["g"] for k, v in last.items() if k[0] == ft) for ft in FEET}; P(f"    gated on: {C['n_on']}")
        RES["chain"][f"{tag}|{fs}"] = C; save()
    NS["xfile"] = orig
P("done"); save()
