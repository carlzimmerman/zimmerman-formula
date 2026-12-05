#!/usr/bin/env python3
"""AFS2 candidate list from AFS1's committed fronts (real_read.json: 'front' and 'front_val'), SEARCH and VALIDATION only.
Rule (coordinator's, frozen in FROZEN_CRITERIA.md): per engine group and footing, the lowest-validation-loss entry at
complexity <= 9, <= 15, <= 25, plus the simplest entry within 5 % of the best validation loss; a form enters only if the
same form (numbers abstracted; enum one-float c refitted) appears on both footings' committed fronts; algebraic duplicates
merged; at most 12. One-float enumeration entries absent from 'front' get c by the engine's own rule (class-weighted least
squares on AFS1's evaluation set, idx in AFS1 work/enum/L2_<foot>.npz). Never opens work/heldout.
    python3 afs2_candidates.py   -> candidates.json (and prints)"""
import json, re
import numpy as np
from afs2_common import *
NUM = re.compile(r"(?<![A-Za-z_0-9.])[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?")
def form(e, group): return ("c*" if group == "enum_c" else "") + NUM.sub("#", e)
def refit_c(expr, foot):
    Z = np.load(os.path.join(AFS1, "work", "enum", f"L2_{foot}.npz"), allow_pickle=True); idx = Z["idx"]
    d = load(foot, (0,)); t = target(d, "W3", foot)[idx]; cls = d["cls"][idx]; w = np.zeros(len(cls))
    for c in np.unique(cls): w[cls == c] = 1.0 / ((cls == c).sum() * len(np.unique(cls)))
    E = eval_expr(expr, {k: d[k][idx] for k in LEAVES}); return float((w * t * E).sum() / (w * E * E).sum())
def evalloss(expr, c, foot, split):
    d = load(foot, (split,)); E = c * eval_expr(expr, {k: d[k] for k in LEAVES}); return class_loss(target(d, "W3", foot) - E, d["cls"])
def main():
    R = json.load(open(os.path.join(AFS1, "real_read.json"))); pools = {}
    for f in FEET:
        for g, E in R["feet"][f]["engines"].items():
            P = {}
            for c in E["front"]: P[c["expr"]] = dict(expr=c["expr"], c=c["c"], cx=c["cx"], floats=c["floats"], val=c["loss_val"], search=c["loss"])
            for c in E["front_val"]:
                if c["expr"] in P: continue
                cc = refit_c(c["expr"], f) if g == "enum_c" else 1.0
                P[c["expr"]] = dict(expr=c["expr"], c=cc, cx=c["cx"], floats=1 if g in ("enum_c",) else len(NUM.findall(c["expr"])) if g.startswith("pysr") else 0, val=c["loss_val"], search=evalloss(c["expr"], cc, f, 0))
            pools[(f, g)] = P
    picked = {}
    for (f, g), P in pools.items():
        L = list(P.values())
        if not L: continue
        sel = []
        for cap in (9, 15, 25):
            q = [x for x in L if x["cx"] <= cap]
            if q: sel.append(min(q, key=lambda x: (x["val"], x["cx"])))
        best = min(x["val"] for x in L); sel.append(min([x for x in L if x["val"] <= 1.05 * best], key=lambda x: (x["cx"], x["val"])))
        for x in sel: picked.setdefault((g, form(x["expr"], g)), {})[f] = x
    cands = []
    for (g, fm), byf in picked.items():
        other = {}
        for f in FEET:
            if f in byf: other[f] = byf[f]; continue
            m = [x for x in pools[(f, g)].values() if form(x["expr"], g) == fm]
            if m: other[f] = m[0]
        entry = dict(group=g, form=fm, wrapper="W3", feet=other, both=len(other) == 2)
        cands.append(entry)
    keep = [c for c in cands if c["both"]]
    # algebraic duplicates: identical E on both footings' search rows (own constants)
    out = []
    for c in sorted(keep, key=lambda c: np.mean([c["feet"][f]["val"] for f in FEET])):
        dup = False
        for o in out:
            same = True
            for f in FEET:
                d = load(f, (0,)); L = {k: d[k] for k in LEAVES}
                a = c["feet"][f]["c"] * eval_expr(c["feet"][f]["expr"], L); b = o["feet"][f]["c"] * eval_expr(o["feet"][f]["expr"], L)
                same &= bool(np.allclose(a, b, rtol=1e-10, atol=1e-12))
            dup |= same
        if not dup: out.append(c)
    out = out[:12]
    for i, c in enumerate(out, 1): c["id"] = f"C{i}"
    J = dict(header=HEADER, rule="per group and footing: min validation loss at cx <= 9, 15, 25, plus simplest within 5 % of best; same form on both footings; deduplicated; <= 12",
             considered=[dict(group=c["group"], form=c["form"], feet=list(c["feet"]), both=c["both"]) for c in cands], candidates=out)
    json.dump(J, open(os.path.join(HERE, "candidates.json"), "w"), indent=1, default=float)
    for c in cands: print("considered", c["group"], c["form"], "both footings" if c["both"] else "ONE FOOTING ONLY -> excluded")
    for c in out: print(c["id"], c["group"], {f: (c["feet"][f]["expr"], round(c["feet"][f]["c"], 6), c["feet"][f]["cx"], round(c["feet"][f]["search"], 4), round(c["feet"][f]["val"], 4)) for f in FEET})
if __name__ == "__main__": main()
