#!/usr/bin/env python3
"""HCR1 Lean certificate generator: every printed reading (upper 95 % end x 1000, rounded, against -100) and both lane
words, re-derived by `decide` from hcr1.json; the mutant flips the canonical lane word and must fail to compile.
    python3 -I -B hcr1_lean.py   -> HCR1.lean, HCR1_MUTATE.lean (then: lean HCR1.lean; lean HCR1_MUTATE.lean)"""
import os, json, re
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, "hcr1.json")))
def u(x): return int(round(x * 1000))
def W(x): return "W.reaches" if u(x) >= -100 else "W.stands"
def nm(s): return re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")
HEAD = ["-- HCR1: G10c's 105 HUDs, red teams' justified corrections combined per object.",
        "-- Reading of a cell: upper 95 % end of the HUD median, x 1000 (dex, rounded), against the -0.10 line.",
        "-- Lane word per footing = the reading of the J (justified) corner. Information cells carry their own reading.",
        "inductive W | reaches | stands deriving DecidableEq, Repr",
        "def word (u : Int) : W := if u >= -100 then W.reaches else W.stands"]
def body(flip=False):
    L = list(HEAD); n = 0
    for foot in ("canonical", "alt"):
        for k, b in J["singles"][foot].items():
            up = b["ci95"][1]; L.append(f"theorem {foot}_single_{nm(k)} : word ({u(up)}) = {W(up)} := by decide"); n += 1
        upP = J["corner_JP"][foot]["boot"]["ci95"][1]
        L.append(f"theorem {foot}_Jplus_info : word ({u(upP)}) = {W(upP)} := by decide"); n += 1
        fr = J["frida"][foot]["J"]["boot"]["ci95"][1]
        L.append(f"theorem {foot}_frida_J_info : word ({u(fr)}) = {W(fr)} := by decide"); n += 1
        ag = J["agc114905"][foot]["J"]
        L.append(f"theorem {foot}_agc114905_J_info : word ({u(ag)}) = {W(ag)} := by decide"); n += 1
        upJ = J["corner_J"][foot]["boot"]["ci95"][1]
        lw = "W.reaches" if J["words"][foot] == "REACHES THE LINE" else "W.stands"
        assert lw == W(upJ), "recorded word disagrees with the J upper end"
        if flip and foot == "canonical": lw = "W.stands" if lw == "W.reaches" else "W.reaches"
        L.append(f"theorem {foot}_lane_word : word ({u(upJ)}) = {lw} := by decide"); n += 1
    for k, v in J["lcdm"]["J corner (canonical)"].items():
        L.append(f"theorem lcdm_{nm(k)}_J_info : word ({u(v['ci95'][1])}) = {W(v['ci95'][1])} := by decide"); n += 1
    return L, n
L, n = body(); open(os.path.join(HERE, "HCR1.lean"), "w").write("\n".join(L) + "\n")
M, _ = body(flip=True); open(os.path.join(HERE, "HCR1_MUTATE.lean"), "w").write("\n".join(M) + "\n")
print(f"HCR1.lean: {n} theorems; HCR1_MUTATE.lean: canonical lane word flipped")
