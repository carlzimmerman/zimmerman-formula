#!/usr/bin/env python3
"""MUT2 finalize: re-grade the stored candidates with the frozen env-provisional rule (D2)
and pick the best VALID member (NOT GRADED = 0).  Writes mut2_final.json.
The main run's pooled histograms are kept as raw evidence; this file corrects the cards."""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mut2_core as M
P = M.M1.P
SRC = sys.argv[1] if len(sys.argv) > 1 else "mut2_main.json"
R = json.load(open(os.path.join(HERE, SRC)))
seen = {}
def add(g, tag):
    k = M.canon(g)
    if k not in seen:
        seen[k] = dict(member=g, tags=[tag])
    else:
        seen[k]["tags"].append(tag)
for f, d in R["footings"].items():
    add(d["best"]["member"], f"best|{f}")
    for b in d.get("beats", []): add(b["member"], f"beat|{f}")
    for b in d.get("ties_examples", []): add(b["member"], f"tie|{f}")
    for t, b in d.get("best_tol", {}).items(): add(b["member"], f"tol{t}|{f}")
P(f"re-grading {len(seen)} distinct candidates with the frozen env rule ...")
out = []
for k, e in seen.items():
    cards = {}
    for f in M.FOOT:
        r = M.evaluate(e["member"], f)
        cards[f] = dict(stage=r["stage"], tally=(list(r["tally"]) if r["stage"] == "card" else None),
                        row=r.get("row"), why=r.get("why", ""), nfit=M.n_fit(e["member"]),
                        dist={kk: (None if v is None else float(v)) for kk, v in r["dist"].items()})
    valid = all(c["stage"] == "card" and c["tally"][3] == 0 for c in cards.values())
    def _sc(c):
        if c["stage"] != "card":
            return (0, 0, 0, 0, -1.0)
        return tuple(M.score(dict(stage="card", tally=tuple(c["tally"]), dist=c["dist"], num={})))
    score = min(_sc(c) for c in cards.values())
    out.append(dict(member=e["member"], tags=e["tags"], cards=cards, valid=valid, score=list(score),
                    lagrangian=M.lagrangian(e["member"])))
out.sort(key=lambda x: (x["valid"], x["score"]), reverse=True)
best = next((x for x in out if x["valid"]), out[0])
R["final"] = dict(source=SRC, n_candidates=len(out), rule=("G8 is NOT GRADED for an env charge profile "
                  "(an uncompensated charge source is a non-conservation, MUT1's frozen rule); a member "
                  "with NOT GRADED > 0 is not a beat."),
                  best=best, candidates=out[:40])
json.dump(R, open(os.path.join(HERE, "mut2_final.json"), "w"), indent=1,
          default=lambda o: float(o) if hasattr(o, "dtype") else str(o))
P("best VALID member: tally " + str(best["cards"]) + f"; n_fit {best['lagrangian']['n_fit']}")
for k, v in best["lagrangian"].items():
    P(f"  {k}: {v}")
json.dump(best["member"], open(os.path.join(HERE, "member_best_valid.json"), "w"), indent=1)
P("written mut2_final.json, member_best_valid.json")
