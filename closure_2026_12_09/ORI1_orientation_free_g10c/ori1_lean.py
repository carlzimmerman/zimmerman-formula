#!/usr/bin/env python3
"""Writes ORI1.lean (each recipe's HUD central x 1000 on both footings -> class, then the word) and ORI1_MUTATE.lean
(the word flipped to GRAVITY-SIDE; must fail). Reads ori1.json only."""
import json, os
H = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(H, "ori1.json")))
k0 = {f: round(R["K0"]["raw10"][f] * 1000) for f in ("canonical", "alt")}
L = ["-- ORI1: HUD central per recipe x 1000 (dex) vs the -0.10 line and K0 (+100 = moves). Conditions (SPARC line, q trend)",
     "-- enter as Bool read from ori1.json.",
     "inductive Cls | crosses | moves | stays deriving DecidableEq, Repr",
     "def cls (c k : Int) : Cls := if c >= -100 then Cls.crosses else if c - k >= 100 then Cls.moves else Cls.stays",
     "inductive Word | artefact | part | gravity deriving DecidableEq, Repr",
     "def word (anyArt anyMove : Bool) : Word := if anyArt then Word.artefact else if anyMove then Word.part else Word.gravity"]
nm = lambda s: "".join(c if c.isalnum() else "_" for c in s)[:60]
mv = False
for k, v in R["recipes"].items():
    cs = []
    for f in ("canonical", "alt"):
        c = round(v[f] * 1000); x = "crosses" if c >= -100 else ("moves" if c - k0[f] >= 100 else "stays"); cs.append(x)
        L.append(f"theorem {f}_{nm(k)} : cls ({c}) ({k0[f]}) = Cls.{x} := by decide")
    mv = mv or all(x in ("moves", "crosses") for x in cs)
art = bool(R["artefact"])
L.append(f"theorem ori1_word : word {str(art).lower()} {str(mv).lower()} = Word.{'artefact' if art else ('part' if mv else 'gravity')} := by decide")
open(os.path.join(H, "ORI1.lean"), "w").write("\n".join(L) + "\n")
M = [x.replace("= Word.part := by decide", "= Word.gravity := by decide") if x.startswith("theorem ori1_word") else x for x in L]
open(os.path.join(H, "ORI1_MUTATE.lean"), "w").write("\n".join(M) + "\n")
