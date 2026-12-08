"""MWK3 criteria section 6: write MWK3.lean (the four lane words from z, and G12's word at each vertical disc from Delta)
and MWK3_MUTATE.lean (one literal changed; must fail). Units: z x 10000 (departure D1 in RESULT.md: x 100 rounds alt V's
z 3.0011 to 300 and would misstate the word), Delta x 100 (MWH1's encoding). Every word is recomputed from the rounded
integers and must equal mwk3.json. Adopts nothing."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
KEYS = ("canonical|V", "canonical|Li", "alt|V", "alt|Li")
DW = {"SAME DISC": "same", "TENSION": "tension", "DIFFERENT DISC": "different"}
GW = {"PASSES": "passes", "FAILS": "fails", "ON THE KNIFE EDGE": "knife"}


def dword(z):
    a = abs(z)
    return "SAME DISC" if a <= 20000 else ("TENSION" if a <= 30000 else "DIFFERENT DISC")


def gword(ex, d):
    if ex:
        return "FAILS"
    if -1000 < d < -800:
        return "ON THE KNIFE EDGE"
    return "PASSES" if d >= -800 else "FAILS"


def lit(x):
    return f"({x} : Int)" if x >= 0 else f"(-{-x} : Int)"


def main():
    J = json.load(open(os.path.join(HERE, "mwk3.json")))
    rows = []
    for k in KEYS:
        w = J["words"][k]
        z = int(round(10000 * w["z"])); d = int(round(100 * w["delta_at_vert"]))
        f, b = k.split("|")
        x = [round(1.6 + 0.1 * i, 1) for i in range(17)]
        rv = w["vert"][0]; j = min(range(17), key=lambda i: abs(x[i] - rv))
        ex = bool(J["scores"][f"E{b}_{x[j]:.2f}"][f]["excl"])
        dw, gw = dword(z), gword(ex, d)
        assert dw == w["lane"], (k, dw, w["lane"])
        assert gw == w["g12_at_vert"], (k, gw, w["g12_at_vert"])
        rows.append((k.replace("|", "_"), z, d, ex, dw, gw))
        print(f"  {k:13s} z x1e4 {z:6d} -> {dw:15s} | G12 at vertical disc: Delta x100 {d:5d} excl {ex} -> {gw}")

    def body(mutate):
        L = ["/- MWK3 lane words (mwk3.json). z = (R_rot - R_vert) / hypot(sigma_rot, sigma_vert) in units of 1e-4:",
             "   SAME DISC if |z| <= 2, TENSION if 2 < |z| <= 3, DIFFERENT DISC if |z| > 3. G12 at the vertical disc: Delta in units of",
             "   0.01, MWH1's 3.1 rule. Written by mwk3_lean.py after every word from the integers matched the JSON. decide only.",
             "   Adopts nothing. -/",
             "namespace MWK3", "",
             "inductive D where | same | tension | different deriving DecidableEq, Repr",
             "inductive W where | passes | fails | knife deriving DecidableEq, Repr", "",
             "def iabs (x : Int) : Int := if x < 0 then -x else x",
             "def disc (z : Int) : D := if iabs z ≤ 20000 then D.same else if iabs z ≤ 30000 then D.tension else D.different",
             "def word (excl : Bool) (d : Int) : W :=",
             "  if excl then W.fails else if -1000 < d && d < -800 then W.knife else if d >= -800 then W.passes else W.fails", ""]
        for (n, z, d, ex, dw, gw) in rows:
            zv = 29989 if (mutate and n == "alt_V") else z     # MUTATE: alt V z 3.0011 -> 2.9989; the DIFFERENT theorem must fail
            L.append(f"theorem {n}_disc : disc {lit(zv)} = D.{DW[dw]} := by decide")
            L.append(f"theorem {n}_g12_at_vertical_disc : word {str(ex).lower()} {lit(d)} = W.{GW[gw]} := by decide")
        L.append("end MWK3")
        return "\n".join(L) + "\n"

    for fn, m in (("MWK3.lean", False), ("MWK3_MUTATE.lean", True)):
        open(os.path.join(HERE, fn), "w").write(body(m))
        print("wrote", fn)


if __name__ == "__main__":
    main()
