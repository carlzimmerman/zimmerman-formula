#!/usr/bin/env python3
"""Writes GPB1.lean (each footing's printed delta*_best and lift x1000 -> word by decide) and GPB1_MUTATE.lean
(canonical word flipped; must fail). Reads gpb1.json. Adopts nothing."""
import os, json
H = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(H, "gpb1.json")))
WN = {"CLOSES": "closes", "PARTIAL": "partly", "DOES NOT MOVE": "doesNotMove", "NOT EVALUABLE": "notEvaluable"}
head = ["-- GPB1: G10c-DATA word per footing. best = corrected HUD offset at the most favourable allowed corner x1000;",
        "-- lift = best - observed x1000. CLOSES if best >= -100; PARTIAL if lift >= 50; else DOES NOT MOVE.",
        "inductive W | closes | partly | doesNotMove deriving DecidableEq, Repr",
        "def word (best lift : Int) : W := if best >= -100 then W.closes else if lift >= 50 then W.partly else W.doesNotMove"]
L, M = list(head), list(head)
for ft, v in R["foot"].items():
    b = round(v["best"]["dstar"] * 1000); l = round(v["lift"] * 1000); w = WN[v["word"]]
    L.append(f"theorem {ft}_word : word ({b}) ({l}) = W.{w} := by decide")
    c = round(v["central"]["dstar"] * 1000); lc = round((v["central"]["dstar"] - v["observed"]) * 1000)
    L.append(f"theorem {ft}_central_not_closed : word ({c}) ({lc}) ≠ W.closes := by decide")
    if ft == "canonical":
        flip = "closes" if w != "closes" else "doesNotMove"
        M.append(f"theorem {ft}_word_flipped : word ({b}) ({l}) = W.{flip} := by decide")
open(os.path.join(H, "GPB1.lean"), "w").write("\n".join(L) + "\n")
open(os.path.join(H, "GPB1_MUTATE.lean"), "w").write("\n".join(M) + "\n")
print("\n".join(L))
