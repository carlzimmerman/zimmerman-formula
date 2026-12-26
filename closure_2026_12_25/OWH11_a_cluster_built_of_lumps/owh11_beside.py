"""OWH11, beside the vote, written after it: what fails, who pays, and a guess at a smaller bill.  python3 -B owh11_beside.py -> owh11_beside.out
The guess lies between two stored runs of each body: nobody pays (SZE1) and everybody in a galaxy's halo pays a full halo's price (this lane), the mass over the law taken along a straight line in its logarithm. It is no run. Not in the frozen page; no word hangs on it. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import json
import os
import numpy as np
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "owh11.py")).read()
g = dict(__file__=os.path.abspath(__file__), __name__="beside")
exec(compile(src[:src.rindex("if __name__")], "owh11.py", "exec"), g)
fits, grp, word, EE, OLD3, KD, GR, ld = (g[k] for k in ("fits", "grp", "word", "EE", "OLD3", "KD", "GR", "ld"))
sz = lambda f, k, e: json.load(open(g["T"].ROOT + "/_external_data/sze1/cl/%s_%s_%g_main.json" % (f, k, e)))
O = []
say = lambda s: (O.append(s), print(s, flush=True))


def fails(s, co):
    """what keeps the clusters from FITTING: over 3 errors, and at the four histories read later also more than 0.5 farther off than ordinary halos"""
    z = []
    for e in EE:
        for R, J in ((100., (0, 1, 2)), (300., (0,))):
            for j in J:
                if abs(s[e, R][j]) >= 3 and (e in OLD3 or abs(s[e, R][j]) > abs(co[e, R][j]) + .5):
                    z.append("history %g at %.0f kpc%s %+.1f (ordinary halos %+.1f)" % (e, R, ("", ", X-COP alone", ", CLASH alone")[j], s[e, R][j], co[e, R][j]))
    return "; ".join(z) or "nothing"


say("OWH11, beside the vote. C in errors, minus: too heavy")
for f in g["FO"]:
    _, co, _ = fits(f, lambda k, e: g["Z1"]["old"](f, k, e, "ordinary"), EE)
    say("\n%s. Ordinary halos at 100 kpc, histories %s: %s" % (f, " ".join("%g" % e for e in EE), " ".join("%+.1f" % co[e, 100.][0] for e in EE)))
    for r in ("middle", "hard"):
        _, s, _ = fits(f, lambda k, e: ld(f, k, e, r), EE, co)
        say("  %s, over the line: %s" % (r.upper(), fails(s, co)))
    for k in KD + GR:
        a, m, h = sz(f, k, .4), ld(f, k, .4, "middle"), ld(f, k, .4, "hard")
        say("  %-6s history 0.4, nobody pays | MIDDLE | HARD: price taken from the motion over the warmth of the free charge %s; free charge inside 100 kpc %s" % (k, " | ".join("%.2f" % (z["paidm"] / z["heat"]) for z in (a, m, h)), " | ".join("%.2f" % z["free"][0] for z in (a, m, h))))
    for r in ("middle", "hard"):
        for t in (.5, .67, .85):
            q = lambda k, e: dict(sz(f, k, e), q=list(np.exp((1 - t) * np.log(np.maximum(sz(f, k, e)["q"], 1e-3)) + t * np.log(np.maximum(ld(f, k, e, r)["q"], 1e-3)))))
            w, s, _ = fits(f, q, EE, co)
            say("  GUESS, %.2f of the way from nobody paying to %s: %s. At 100 kpc: %s. Over the line: %s" % (t, r.upper(), word(w, grp(f, q, EE)), " ".join("%+.1f" % s[e, 100.][0] for e in EE), fails(s, co)))
say("\n" + g["END"])
open(os.path.join(g["MY"], "owh11_beside.out"), "w").write("\n".join(O) + "\n")
