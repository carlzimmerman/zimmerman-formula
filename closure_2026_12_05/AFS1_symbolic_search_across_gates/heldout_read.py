#!/usr/bin/env python3
"""AFS1 held-out read, once (FROZEN_CRITERIA.md sections 6, 7, 8). Refuses unless REAL_READ.md is committed. The only
script that opens work/heldout. For the incumbent and every candidate named in real_read.json, on both footings with
the same formula and floats: A1, A2 on each footing, A3 (held-out loss against the incumbent's), A5 (the gate card with
held-out system subsets), A6 (both footings); A4 (RQ3, unedited) for candidates passing A1-A3 and A5 on both footings.
A hit is a description of data, not a theory; a null applies to this grammar, these leaves and this run length only.
G0, G1, G4, G5, G8, G9, G14 are NOT COMPUTABLE FROM A FORMULA; the owner's name for the theory needs every gate to pass
with a certificate, which no regression delivers by itself. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Rule 6 and P9 stay ADOPTED. The registered DR4 wide-binary label is UNDECIDED on both footings. Adopts nothing."""
import json, os, sys
sys.dont_write_bytecode = True
import numpy as np
from afs1_common import *
import afs1_read as R
import gatecard as GC
from real_read import committed
COMP = ("G2", "G3", "G6", "G7", "G10", "G11", "G12")

def main():
    if not committed(os.path.join(HERE, "REAL_READ.md")): sys.exit("REFUSED: REAL_READ.md is not committed")
    if os.path.exists(os.path.join(HERE, "HELDOUT_READ.md")) and committed(os.path.join(HERE, "HELDOUT_READ.md")): sys.exit("REFUSED: the held-out read is done once")
    RR = json.load(open(os.path.join(HERE, "real_read.json"))); CR = json.load(open(os.path.join(HERE, "controls_read.json")))
    H = {f: dict(np.load(os.path.join(HELD, f"heldout_{f}.npz"), allow_pickle=True)) for f in FEET}
    for f in FEET: assert sha(os.path.join(HELD, f"heldout_{f}.npz")) == json.load(open(os.path.join(HERE, "data_manifest.json")))[f"heldout_sha256_{f}"]
    held = {c: set(H["canonical"]["sys"][H["canonical"]["cls"] == i]) for i, c in enumerate(CLASSES)}
    out = dict(header=HEADER, incumbent={}, candidates=[]); md = ["# AFS1 held-out read (once)", "", "> " + HEADER, ""]
    for f in FEET:
        h = H[f]; inc = class_loss(np.log10(h["gobs"] / h["inc"]), h["cls"]); bare = class_loss(np.log10(h["gobs"] / law(h["gN"], A0[f])), h["cls"])
        percls = {CLASSES[i]: float(np.mean(np.log10(h["gobs"] / h["inc"])[h["cls"] == i] ** 2)) for i in np.unique(h["cls"])}
        card = GC.card(GC.INCUMBENT, f, held=held, incumbent=True)
        out["incumbent"][f] = dict(loss_heldout=inc, bare_law_heldout=bare, per_class=percls, card={g: card[g]["word"] for g in COMP}, count=card["_count"], card_full=card)
        md.append(f"- Incumbent, {f}: held-out class-equal loss {inc:.4f} (bare law {bare:.4f}); per class {json.dumps({k: round(v, 4) for k, v in percls.items()})}; gate card {json.dumps(out['incumbent'][f]['card'])}")
    md.append("")
    for c0 in RR["candidates"]:
        cand = dict(name=c0["expr"], expr=c0["expr"], wrapper=c0["wrapper"], c=c0["c"]); res = dict(cand=c0, feet={})
        for f in FEET:
            ds, dv, h = load(f, (0,)), load(f, (1,)), H[f]; wr = cand["wrapper"]
            def loss(d):
                E = cand["c"] * eval_expr(cand["expr"], {k: d[k] for k in LEAVES}); return class_loss(target(d, wr, f) - E, d["cls"]) if np.all(np.isfinite(E)) else np.inf
            key = c0["group"].replace("pysr_", "pysr_") ; nk = f"enum_{c0['kind']}_W3_{f}" if c0["engine"] == "enum" else f"pysr_{wr}_{f}"
            N = {int(k): v for k, v in CR["nulls"][nk].items()}; Ls, Lv, Lh = loss(ds), loss(dv), loss(h)
            incv = class_loss(np.log10(dv["gobs"] / dv["inc"]), dv["cls"]); inch = out["incumbent"][f]["loss_heldout"]
            ef = lambda LL: cand["c"] * eval_expr(cand["expr"], {k: np.atleast_1d(v) for k, v in LL.items()})
            filt = solar_gc_filter(ef, f, wr)
            A1 = bool(filt and Ls <= 0.9 * R.null_at(N, c0["cx"])); A2 = bool(A1 and Lv <= 1.25 * Ls and Lv < incv); A3 = bool(A2 and Lh < inch and c0["floats"] <= 2)
            card = GC.card(cand, f, held=held); words = {g: card[g]["word"] for g in COMP}; iw = out["incumbent"][f]["card"]
            lost = [g for g in COMP if iw[g] == "PASSES" and words[g] == "FAILS"]; won = [g for g in COMP if iw[g] == "FAILS" and words[g] == "PASSES"]
            A5 = not lost
            res["feet"][f] = dict(loss_search=Ls, loss_val=Lv, loss_heldout=Lh, incumbent_val=incv, incumbent_heldout=inch, null=R.null_at(N, c0["cx"]), filter_ok=filt,
                                  A1=A1, A2=A2, A3=A3, A5=A5, card=words, lost=lost, won=won, count=card["_count"], card_full=card, net=len(won) - len(lost))
        F = res["feet"]; a13 = all(F[f]["A1"] and F[f]["A2"] and F[f]["A3"] for f in FEET); a5 = all(F[f]["A5"] for f in FEET)
        if a13 and a5: word = "A4 PENDING: RQ3 to be run (HIT PASSES ACCEPTANCE needs it)"
        elif a13: word = "HOLDS OUT, FAILS ACCEPTANCE (A5: " + "; ".join(f"{f} {F[f]['lost']}" for f in FEET if F[f]["lost"]) + ")"
        elif any(F[f]["A3"] for f in FEET): word = "HOLDS OUT, FAILS ACCEPTANCE (A6: holds out on " + ", ".join(f for f in FEET if F[f]["A3"]) + " only)"
        elif any(F[f]["A1"] for f in FEET): word = "BEATS NULL ONLY"
        else: word = "NO HIT IN THIS GRAMMAR (this entry)"
        res["word"] = word; out["candidates"].append(res)
    def rank(r):
        F = r["feet"]; return (-sum(F[f]["net"] for f in FEET), sum(F[f]["loss_heldout"] for f in FEET), r["cand"]["cx"])
    out["candidates"].sort(key=rank)
    md += ["## Candidates, ranked by gate card (net gates against the incumbent), then held-out loss, then size", ""]
    if not out["candidates"]: md.append("None reached the held-out read.")
    for i, r in enumerate(out["candidates"], 1):
        c = r["cand"]; md.append(f"### {i}. `{c['expr']}` (c = {c['c']:.6g}; {c['wrapper']}; {c['group']}; complexity {c['cx']}; floats {c['floats']}) -- **{r['word']}**")
        for f in FEET:
            x = r["feet"][f]; n = x["count"]; ni = out["incumbent"][f]["count"]
            md.append(f"- {f}: SEARCH {x['loss_search']:.4f}, VALIDATION {x['loss_val']:.4f} (incumbent {x['incumbent_val']:.4f}), HELD-OUT {x['loss_heldout']:.4f} (incumbent {x['incumbent_heldout']:.4f}); A1 {x['A1']}, A2 {x['A2']}, A3 {x['A3']}, A5 {x['A5']}")
            md.append(f"  - gate card: 7 computable gates: {n['PASSES']} PASSES / {n['FAILS']} FAILS / {n['NOT DECIDED']} NOT DECIDED against the incumbent's {ni['PASSES']} / {ni['FAILS']} / {ni['NOT DECIDED']} on the same gates; G0, G1, G4, G5, G8, G9, G14 NOT COMPUTABLE FROM A FORMULA; G13 NOT COMPUTED HERE; G15 NOT DECIDED (the same for every formula). Words {json.dumps(x['card'])}; lost {x['lost']}, won {x['won']}")
        md.append("")
    md += ["kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."]
    json.dump(out, open(os.path.join(HERE, "heldout_read.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "HELDOUT_READ.md"), "w").write("\n".join(md) + "\n"); print("\n".join(md))

if __name__ == "__main__": main()
