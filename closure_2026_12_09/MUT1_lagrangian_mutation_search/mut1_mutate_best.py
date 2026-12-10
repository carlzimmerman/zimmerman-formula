"""MUT1 K-MUTATE on the stored best member per footing (D6): the member's a0 x 10 while the graders keep the record's
a0; the card must change.  Same check as the --mutate branch of mut1_search.py, without re-running the search."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mut1_core as M
R = json.load(open(os.path.join(HERE, "mut1_main.json"))); OUT = {}
for f in M.FOOT:
    bg = R["footings"][f]["best"]["member"]; br = R["footings"][f]["best"]["result"]
    r0 = M.evaluate(bg, f); rb = M.evaluate(bg, f, a0m=10 * M.A0[f])
    same0 = r0["stage"] == "card" and tuple(r0["tally"]) == tuple(br["tally"])
    flips = rb["stage"] != "card" or tuple(rb.get("tally", ())) != tuple(br["tally"]) or rb.get("row") != br.get("row")
    OUT[f] = dict(stored=br["tally"], fresh=r0.get("tally"), fresh_matches=same0, a0x10_stage=rb["stage"],
                  a0x10_tally=rb.get("tally"), why=rb.get("why"), word="BITES" if flips else "DOES NOT BITE")
    print(f"K_MUTATE_best_{f}: fresh {r0.get('tally')} (stored {br['tally']}); a0 x 10 -> stage {rb['stage']} "
          f"{rb.get('tally')} ({rb.get('why')}): {OUT[f]['word']}", flush=True)
json.dump(OUT, open(os.path.join(HERE, "mut1_mutate_best.json"), "w"), indent=1)
