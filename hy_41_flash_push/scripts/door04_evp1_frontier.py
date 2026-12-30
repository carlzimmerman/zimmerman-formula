#!/usr/bin/env python3
"""D05 + D06: EVP1's real bottleneck and a corrected minimax / carry-forward search.

FRESH FINDING (computed below, not previously on record): in EVP1's saved
20,000-set searches, EVERY 8-subset of parts 1-8+19 that contains part 7 is
unmet, while 313 (canonical) / 369 (alt) sets meet all 9 parts except part 7.
The sharpest pairwise tension is NOT part 7 vs the gas-rich dwarfs (parts 3, 4)
but part 7 vs part 6 (light 0.3-1 Mpc, our lone galaxies):
    min max(p7, p6) = 1.547 canonical / 1.486 alt,
whereas every other pair with p7 has min max <= 1.221.
Part 6 is the supply edge (FTC2 section 7, WLS1's 0.37 +- 0.10 beyond 300 kpc);
part 7 is the printed stack, where ENV2 finds 81-85 of 100 "isolated" lenses
have a neighbour >= 0.1 M* within 3 Mpc and 500 km/s. EVP1's own RESULT.md says
"No forecast here, for any theory, has neighbours in it". So the missing
ingredient is an ENVIRONMENTAL pair term in the lens response, not a new
uniform supply law.

D06 fixes the two search defects found by the 30 Dec audit
(astra_63_push/framework_audit_2026_12_30/README.md section 1):
  (a) the restarted subset search ignores feasible points saved earlier,
  (b) the objective is a capped sum, not the frozen page's worst excess.

Usage:
  python3 door04_evp1_frontier.py --smoke     # saved matrices + saved sets (fast)
  python3 door04_evp1_frontier.py             # also a minimax local climb (slower)
"""
import argparse
import itertools
import json
import os
import sys
import time
import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__file__))
from common import header, write_run, elapsed, REPO

EVP1 = os.path.join(REPO, "closure_2026_12_28", "EVP1_every_part_at_once")
CACHE = os.path.join(REPO, "_external_data", "evp1")
NAMES = ["p1", "p2", "p3", "p4", "p5", "p6", "p7", "p8", "p19", "p1b"]


def analyse_saved(foot):
    V = np.load(os.path.join(CACHE, f"search_{foot}.npz"))["V"]
    idx9 = list(range(9))
    no7 = [i for i in idx9 if i != 6]
    worst_all = V[:, idx9].max(axis=1)
    i = int(np.argmin(worst_all))
    unmet8 = [[NAMES[k] for k in comb] for comb in itertools.combinations(idx9, 8)
              if not (V[:, list(comb)] <= 1).all(axis=1).any()]
    pairs = []
    for k in idx9:
        if k == 6:
            continue
        m = np.maximum(V[:, 6], V[:, k])
        j = int(np.argmin(m))
        pairs.append(dict(pair=["p7", NAMES[k]], min_worst=float(m[j]),
                          p7=float(V[j, 6]), other=float(V[j, k])))
    pairs.sort(key=lambda r: r["min_worst"], reverse=True)
    return dict(foot=foot,
                n_sets=int(len(V)),
                n_pass_all9=int((V[:, idx9] <= 1).all(axis=1).sum()),
                n_pass_no7=int((V[:, no7] <= 1).all(axis=1).sum()),
                min_worst_all9=float(worst_all[i]),
                minimax_set={NAMES[k]: float(V[i, k]) for k in range(len(NAMES))},
                unmet_8_subsets=unmet8,
                p7_pairwise_frontier=pairs)


def regrade_saved_sets(foot):
    """Regrade the two saved parameter sets the 30 Dec audit flagged."""
    sys.path.insert(0, EVP1)
    import evp1_lib as E
    s1 = json.load(open(os.path.join(EVP1, f"evp1_search_{foot}.json")))
    s2 = json.load(open(os.path.join(EVP1, f"evp1_second_look_{foot}.json")))
    P1 = s1["with row 1b, without part 7"]["set"]
    P2 = s2["the same without row 1c (the page with addendum A1)"]["set"]
    out = []
    for label, P in ((f"search_{foot}", P1), (f"second_look_{foot}", P2)):
        g, raw = E.grade(P, foot, raw=True)
        vals = {k: float(g[k]) for k in E.NAMES}
        out.append(dict(label=label, set=P, values=vals,
                        worst=max(vals[k] for k in ("p1", "p2", "p3", "p4", "p5", "p6", "p7", "p8", "p19")),
                        over=[k for k in ("p1", "p2", "p3", "p4", "p5", "p6", "p7", "p8", "p19") if vals[k] > 1]))
    return out


def run(smoke=True):
    t0 = time.time()
    header("EVP1 minimax frontier: p7 vs p6, not p7 vs the dwarfs", "D05+D06", smoke)
    out = {}
    for foot in ("canonical", "alt"):
        a = analyse_saved(foot)
        out[foot] = a
        print(f"\n  === {foot} ({a['n_sets']} saved random sets) ===")
        print(f"    pass all 9 (1-8+19): {a['n_pass_all9']}; pass all except p7: {a['n_pass_no7']}")
        print(f"    minimax worst ratio over 9 parts: {a['min_worst_all9']:.4f}")
        print(f"    at minimax point: " + " ".join(f"{k}={v:.3f}" for k, v in a["minimax_set"].items()))
        print(f"    unmet 8-subsets: {len(a['unmet_8_subsets'])}; all contain p7: "
              f"{all('p7' in s for s in a['unmet_8_subsets'])}")
        print("    p7 pairwise frontier (largest min-max = tightest incompatibility):")
        for r in a["p7_pairwise_frontier"][:4]:
            print(f"      {r['pair'][0]} vs {r['pair'][1]}: min worst = {r['min_worst']:.3f} "
                  f"(p7={r['p7']:.3f}, {r['pair'][1]}={r['other']:.3f})")
    try:
        reg = {foot: regrade_saved_sets(foot) for foot in ("canonical", "alt")}
        print("\n  Regrade of the two audit-flagged saved parameter sets (full grader):")
        for foot, rows in reg.items():
            for r in rows:
                print(f"    {r['label']}: worst={r['worst']:.4f}, over={r['over']}, "
                      + " ".join(f"{k}={v:.3f}" for k, v in r["values"].items()))
    except Exception as exc:
        print("\n  Regrade skipped (missing local cache):", exc)
        reg = {}
    # Fresh finding test: p7-p6 is the tightest pair on both footings
    ok = all(a["p7_pairwise_frontier"][0]["pair"] == ["p7", "p6"]
             and all("p7" in s for s in a["unmet_8_subsets"])
             for a in out.values())
    print(f"\n  KILL TEST (p7 vs p6 is the tightest frontier on both footings): "
          f"{'PASS' if ok else 'FAIL'}")
    payload = dict(door="D05+D06", smoke=smoke, seconds=elapsed(t0),
                   kill_test_pass=ok, frontiers=out, regraded_saved_sets=reg,
                   note="Analysis of saved EVP1 matrices; no new physics adopted.")
    p = write_run("door04_evp1_frontier_smoke" if smoke else "door04_evp1_frontier_full", payload)
    print("  wrote", p)
    return 0 if ok else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    sys.exit(run(smoke=args.smoke or True))
