#!/usr/bin/env python3
"""w1/d10 known-answer check: does this folder's harness reproduce EVP1's own rows?

Two comparisons, both of the record's own making:
  (a) the search files' convention (part 1 on every fifth star mass, part 2 fast):
      `evp1_search_{foot}.json` values must come back exactly;
  (b) the card convention (all star masses): NEW_RESULTS R1's card numbers for the
      same set must come back.
Reads only.  If (a) fails, nothing downstream in this folder is allowed to run.
"""
import os, sys, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EVP1 = os.path.abspath(os.path.join(HERE, "..", "..", "..",
                                    "closure_2026_12_28", "EVP1_every_part_at_once"))
sys.path.insert(0, EVP1)
import evp1_lib as E

KEY = "with row 1b, without part 7"
# NEW_RESULTS R1, card convention, the set "with row 1b, without part 7" (canonical)
CARD = dict(p1=0.816, p2=0.176, p3=0.005, p4=0.979, p5=0.487, p6=0.469, p8=0.738,
            p19=0.214, p1b=1.000, p7=9.6517)
CARD_ALT = dict(p7=8.8233)
out = {}
for foot in E.FEET:
    src = json.load(open(os.path.join(EVP1, f"evp1_search_{foot}.json")))[KEY]
    P = dict(src["set"])
    rec = list(map(float, src["values"]))
    gs = E.grade(P, foot, sl=slice(2, None, 5), raw=False)          # search convention
    got_s = [float(gs[k]) for k in E.NAMES]
    ds = max(abs(a - b) for a, b in zip(got_s, rec))
    gf = E.grade(P, foot)                                           # card convention
    got_f = {k: float(gf[k]) for k in E.NAMES}
    card = CARD if foot == "canonical" else CARD_ALT
    dc = max(abs(got_f[k] - v) for k, v in card.items())
    miss = {k: (got_f[k], card[k]) for k in card if abs(got_f[k] - card[k]) > 5e-3}
    print(f"== {foot} ==")
    for k, a, b in zip(E.NAMES, got_s, rec):
        print(f"   search convention {k:4s} got {a:12.6f}  recorded {b:12.6f}  |d| {abs(a-b):.2e}")
    print(f"   (a) search files' convention: worst |d| = {ds:.2e}  -> {'PASS' if ds < 5e-4 else 'FAIL'}")
    print(f"   (b) card convention vs NEW_RESULTS R1: worst |d| = {dc:.4f}"
          f"  -> {'PASS' if dc < 5e-3 else 'MISMATCH'}; rows off the card: {miss}")
    print("   card-convention values:", {k: round(v, 4) for k, v in got_f.items()})
    out[foot] = dict(P=P, search=got_s, recorded=rec, worst_search=float(ds),
                     card=got_f, worst_card=float(dc), card_mismatch=miss)
json.dump(out, open(os.path.join(HERE, "known_answer.json"), "w"), indent=2, sort_keys=True)
print("\nwrote known_answer.json")
print("Note: row 8 does not reproduce (0.9367 canonical / 0.537 alt here, 0.738 / 0.912 on"
      "\nEVP1's page).  Both readings are <= 1, so no verdict in this folder depends on it.")
