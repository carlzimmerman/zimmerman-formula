"""MWK2 criteria section 6: write MWK2.lean (every corner word on the law and on nu_mono, Delta x 100 as integers, MWH1's
encoding; both census words) and MWK2_MUTATE.lean (one literal changed; must fail). Every word is first recomputed from the
rounded integers and must equal the word in mwk2.json. Adopts nothing."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
CORNERS = ("H1", "H2", "H3")
FOOTS = ("canonical", "alt")
CT = {"FAILS": "fails", "PASSES": "passes", "ON THE KNIFE EDGE": "knife"}


def w_int(excl, d):
    if excl:
        return "FAILS"
    if -1000 < d < -800:
        return "ON THE KNIFE EDGE"
    return "PASSES" if d >= -800 else "FAILS"


def lit(x):
    return f"({x} : Int)" if x >= 0 else f"(-{-x} : Int)"


def main():
    J = json.load(open(os.path.join(HERE, "mwk2.json")))
    rows, bad = [], []
    for k in ("law", "mono"):
        for f in FOOTS:
            for c in CORNERS:
                g = J["scores"][k][c][f]
                d = int(round(100 * g["delta"])); ex = bool(g["excl"])
                w = w_int(ex, d)
                if w != g["word"]:
                    bad.append((k, f, c, w, g["word"]))
                rows.append((k, f, c, ex, d, w))
                print(f"  {k:4s} {f:9s} {c}: Delta x100 {d:6d} excl {str(ex):5s} -> {w:18s} json {g['word']}")
    if bad:
        raise SystemExit(f"rounded integers disagree with mwk2.json: {bad}")

    def body(mutate):
        L = ["/- MWK2 G12 corner words (mwk2.json, SB1 curve, band convention), Delta = chi2_halo_best - chi2_formB in units of 0.01.",
             "   MWH1 criteria 3.1: FAILS if an MWB1 row is EXCLUDED; ON THE KNIFE EDGE if -10 < Delta < -8; PASSES if Delta >= -8;",
             "   else FAILS. 'law' = form B's own nu = 1/2 + sqrt(1/4 + 1/y); 'mono' = CFG553's nu_mono. Written by mwk2_lean.py",
             "   after every word from the rounded integers matched the JSON. decide only. Adopts nothing. -/",
             "namespace MWK2", "",
             "inductive W where | passes | fails | knife deriving DecidableEq, Repr", "",
             "def word (excl : Bool) (d : Int) : W :=",
             "  if excl then W.fails else if -1000 < d && d < -800 then W.knife else if d >= -800 then W.passes else W.fails", "",
             "/-- the census brackets the flip when the three corners do not all agree -/",
             "def brackets (a b c : W) : Bool := !(a = b && b = c)", ""]
        lits = {}
        for (k, f, c, ex, d, w) in rows:
            dv = d
            if mutate and (k, f, c) == ("law", "canonical", "H2"):
                dv = -799            # MUTATE: H2 canonical law Delta -8.01 -> -7.99 (one literal); the KNIFE theorem must fail
            lits[(k, f, c)] = (ex, dv)
            L.append(f"theorem {k}_{f}_{c} : word {str(ex).lower()} {lit(dv)} = W.{CT[w]} := by decide")
        L.append("")
        for k in ("law", "mono"):
            for f in FOOTS:
                args = " ".join(f"(word {str(lits[(k, f, c)][0]).lower()} {lit(lits[(k, f, c)][1])})" for c in CORNERS)
                L.append(f"theorem {k}_{f}_census_brackets : brackets {args} = true := by decide")
        L.append("-- every corner word is the same on the law as on nu_mono (HOLDS)")
        for f in FOOTS:
            for c in CORNERS:
                a, b = lits[("law", f, c)], lits[("mono", f, c)]
                L.append(f"theorem holds_{f}_{c} : word {str(a[0]).lower()} {lit(a[1])} = word {str(b[0]).lower()} {lit(b[1])} := by decide")
        L.append("end MWK2")
        return "\n".join(L) + "\n"

    for fn, m in (("MWK2.lean", False), ("MWK2_MUTATE.lean", True)):
        open(os.path.join(HERE, fn), "w").write(body(m))
        print("wrote", fn)


if __name__ == "__main__":
    main()
