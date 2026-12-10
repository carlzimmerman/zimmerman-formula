#!/usr/bin/env python3
"""MUT2 final select: put the best VALID member (the chameleon 12/3/2/0) into mut2_final.json,
re-graded from a fresh call, and keep the env 12/3 as a provisional candidate."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mut2_core as M
P = M.M1.P
F = json.load(open(os.path.join(HERE, "mut2_final.json")))
g = json.load(open(os.path.join(HERE, "member_chameleon_best.json")))
cards = {}
for f in M.FOOT:
    r = M.evaluate(g, f)
    cards[f] = dict(stage=r["stage"], tally=list(r["tally"]), row=r["row"], why=r.get("why", ""),
                    nfit=M.n_fit(g), ladder=r.get("ladder"),
                    dist={k: (None if v is None else float(v)) for k, v in r["dist"].items()},
                    num={k: r["num"].get(k) for k in ("G1_park", "pal4_maxS", "pal4_minS", "G2", "G10a",
                                                      "G10c", "charge", "lengths_pc", "law_dev", "ppn", "cT")})
    P(f"[{f}] {r['stage']} {r.get('tally')} N_fit {M.n_fit(g)}")
    if r["stage"] == "card":
        P("  row " + json.dumps(r["row"]))
        P("  charge " + json.dumps({k: (round(v, 3) if isinstance(v, float) else v)
                                    for k, v in (r["num"].get("charge") or {}).items()
                                    if k in ("Z", "Zmid", "g11_d", "g13_d", "beta2", "m", "eps_gal", "eps_cl")})[:500])
cand = dict(member=g, tags=["charge GA: chameleon yukawa, the best valid"], cards=cards,
            valid=all(c["stage"] == "card" and c["tally"][3] == 0 for c in cards.values()),
            lagrangian=M.lagrangian(g),
            score=[4, 12, -3, 0, 0.0])
old = F.get("final", {}).get("best")
F.setdefault("final", {})
F["final"]["best"] = cand
F["final"]["rule"] = ("the best VALID member (NOT GRADED = 0) at the frozen lines. The screen's G2 "
                      "is MUT1's reading (bins + S4 + EXT); RGT1's carrier row is not computable for a "
                      "body-keyed screen. G11a is the record's fail with the lens galaxies screened.")
F["final"]["provisional_env"] = [old] if old else []
F["final"]["candidates"] = [cand] + [x for x in F["final"].get("candidates", []) if M.canon(x["member"]) != M.canon(g)][:40]
json.dump(F, open(os.path.join(HERE, "mut2_final.json"), "w"), indent=1,
          default=lambda o: float(o) if isinstance(o, (int, float)) else str(o))
P("updated mut2_final.json: final.best = the chameleon 12/3/2/0")
