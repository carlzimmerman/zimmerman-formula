#!/usr/bin/env python3
"""Writes RAW10.lean (every printed HUD / planted / AGC 114905 upper end x 1000 -> word) and RAW10_MUTATE.lean
(canonical HUD word flipped; must fail). Reads raw10.json only."""
import json, os
H = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(H, "raw10.json")))
L = ["-- RAW10: G10c from raw ALFALFA spectra + DR10 images. Cell = upper 95 % end x 1000 (dex, rounded) vs the -0.10 line.",
     "inductive W | reaches | stands deriving DecidableEq, Repr",
     "def word (u : Int) : W := if u >= -100 then W.reaches else W.stands"]
def th(nm, u, w): L.append(f"theorem {nm} : word ({round(u*1000)}) = W.{w} := by decide")
for f in ("canonical", "alt"):
    h = R["hud"][f]; th(f"{f}_hud_central", h["ci"][1], "stands")
    for k, v in h["sweeps"].items():
        th(f"{f}_hud_{k.replace(' ','_').replace('/','_').replace('.','_')}", v[2], "stands")
    th(f"{f}_planted_law", R["K1"]["rows"][f]["law"][2], "reaches"); th(f"{f}_planted_newton", R["K1"]["rows"][f]["newton"][2], "stands")
    th(f"{f}_agc114905_minus1sigma_q", max(R["agc114905"][f]["by_q0"]["0.3"]["delta"]), "reaches")
open(os.path.join(H, "RAW10.lean"), "w").write("\n".join(L) + "\n")
M = [x.replace("canonical_hud_central : word", "canonical_hud_central_MUTATED : word").replace("= W.stands := by decide", "= W.reaches := by decide")
     if x.startswith("theorem canonical_hud_central") else x for x in L]
open(os.path.join(H, "RAW10_MUTATE.lean"), "w").write("\n".join(M) + "\n")
