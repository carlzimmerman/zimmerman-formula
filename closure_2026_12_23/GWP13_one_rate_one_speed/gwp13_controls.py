"""GWP13, departure D2: the controls and what is done of the side runs, graded without the rest (the side runs were stopped at 53 of 78, when the next form of the law took their place; every control was done, 6e11 Msun nearly, 1e12 Msun not at all). Same lines as gwp13.py.
python3 -W ignore -B gwp13_controls.py -> gwp13_controls.out. No vote. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import sys, os; sys.argv = ["gwp13.py", "none"]
import gwp13 as g, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); LG = []; F_ = lambda v: " ".join("%+.1f" % x for x in v)
def say(s): print(s, flush=True); LG.append(s)
for f in g.FT:
    say("\n" + f)
    for r, t in (("nobreak", "nothing ever breaks (must not fit)"), ("nochain", "free charge breaks nothing")):
        w = g.G.word(f, lambda k, e: g.ld("c", f, k, e, r)); say("  %s: clusters %s; C at 100 kpc, histories 0.4 0.25 0.6: %s; at 300 kpc: %s" % (t, w[0], F_(w[1]), F_(w[2])))
    y = [g.ld("g", f, 3e11, i, "nomeet") for i in (0, 3, 6)]; say("  nothing ever meets, 3e11 Msun, histories 0, 3, 6: %d of 3 on the law, worst %s dex" % (sum(a["on"] for a in y), " ".join("%+.2f" % a["worst"] for a in y)))
    y = {i: g.ld("g", f, 6e11, i, "main") for i in range(12) if os.path.exists(g.path(("g", f, 6e11, i, "main")))}; at = lambda a, x: a["d"][int(np.argmin([abs(r - x) for r in a["rr"]]))]
    say("  6e11 Msun, %d of the 12 histories done: %d on the law; worst %s; pull over the law's at 20, 50, 100 kpc, middle: %s dex" % (len(y), sum(a["on"] for a in y.values()), " ".join("%+.2f" % a["worst"] for a in y.values()), ", ".join("%+.2f" % np.median([at(a, x) for a in y.values()]) for x in (20., 50., 100.))))
say("\n1e12 Msun: not run.\nGWP13; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/gwp13_controls.out", "w").write("\n".join(LG) + "\n")
