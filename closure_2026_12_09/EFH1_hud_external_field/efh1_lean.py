"""Writes EFH1.lean (every step-0 and step-2 number that sets a word, x 1000 as Int, checked by `decide`) and
EFH1_MUTATE.lean (the canonical / A G10c median flipped to reach the line: its word theorem must fail, exit 1).
Reads efh1.json and efh1_grade.json only.  Usage: python3 -I -B efh1_lean.py && lean EFH1.lean; lean EFH1_MUTATE.lean"""
import os, json, math
H = os.path.dirname(os.path.abspath(__file__))
S0 = json.load(open(os.path.join(H, "efh1.json"))); S2 = json.load(open(os.path.join(H, "efh1_grade.json")))
def m(x): return int(round(float(x) * 1000))

def body(mut):
    L = ["-- EFH1: external-field bound and grade on the HUD deficit (G10c). Values x 1000 (dex, a0 units, fractions).",
         "inductive S0W | noBound | room deriving DecidableEq, Repr",
         "inductive W | closes | moves | no deriving DecidableEq, Repr",
         "-- step 0: NO (bound) iff median x_need > 3 x p95(B) AND reachable fraction at max(B) < 0.5",
         "def s0word (xneed p95B fracAtMax : Int) : S0W := if xneed > 3 * p95B && fracAtMax < 500 then S0W.noBound else S0W.room",
         "-- step 2: CLOSES iff HUD median >= -0.10 and G10a passes; MOVES iff shift >= +0.10 and G10a passes; else NO",
         "def word (hud shift : Int) (g10a : Bool) : W :=",
         "  if hud >= -100 && g10a then W.closes else if shift >= 100 && g10a then W.moves else W.no",
         "def g10aPass (rms umed : Int) : Bool := rms <= 66 && 500 <= umed && umed <= 800"]
    for f in ("canonical", "alt"):
        v = S0["results"][f]["S_HUD"]; r = S0["reference"][f]
        want = "S0W.noBound" if S0["word"][f].startswith("NO") else "S0W.room"
        L.append(f"theorem step0_{f} : s0word {m(v['med_xn10'])} {m(r['B_p95'])} {m(v['frac_le_Bmax'])} = {want} := by decide")
    for key, res in S2["results"].items():
        f, rd = key.split("/"); hud = m(res["g10c"]["S_HUD"]["median"]); sh = m(res["shift"])
        a = res["g10ab"]; ok = a["word"] == "PASSES"
        want = {"NO": "W.no"}.get(res["word"], "W.closes" if res["word"].startswith("EFE") else "W.moves")
        if mut and key == "canonical/A": hud = -50
        L.append(f"theorem g10a_{f}_{rd} : g10aPass {m(a['rms'])} {m(a['um'])} = {'true' if ok else 'false'} := by decide")
        L.append(f"theorem word_{f}_{rd} : word ({hud}) ({sh}) {'true' if ok else 'false'} = {want} := by decide")
    return L

open(os.path.join(H, "EFH1.lean"), "w").write("\n".join(body(False)) + "\n")
open(os.path.join(H, "EFH1_MUTATE.lean"), "w").write("\n".join(body(True)) + "\n")
