"""OBY1, question 2 (FROZEN_CRITERIA.md section 3): JLY1's question 4 again, its runs, fit and words, when a touch by a stream does not make resting charge forget its shape.
  python3 -W ignore -B oby1_set.py [workers] -> oby1_set.out / .json.   Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json; NW_ = int(sys.argv[1]) if len(sys.argv) > 1 else 6; sys.argv = [sys.argv[0]]; ME = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True; sys.path.insert(0, os.path.join(ME, "..", "JLY1_calm_charge_that_holds_its_shape"))
from jly1_byradius import *; import jly1_byradius as BR; from functools import partial; RANK = ["ONE MILKY WAY DOES IT", "STRAINED", "FAILS"]
if __name__ == "__main__":
    LOG.clear(); OK.clear(); G0 = CK.give_way; J_ = []; S_ = {}
    P("OBY1, question 2: the share of the disc's pull that the cold part has given way to, 4 to 20 kpc")
    for f in FT:
        D = [dict(np.load(os.path.join(CK.OUTC, "%s_%d.npz" % (f, k)))) for k in range(4)]; old = [G0(d)["f"] for d in D]; new = [G0(d, rate=0.)["f"] for d in D]; n15 = [G0(d, rate=0., slow=15.)["f"] for d in D]; st = json.load(open(os.path.join(ME, "..", "JLY1_calm_charge_that_holds_its_shape", "jly1_clock.json")))[f]
        check("%s: with JLY1's rule its own mean share comes back" % f, abs(np.mean(old) - st) < 1e-6, "%.4f against %.4f" % (np.mean(old), st)); P("  %-9s JLY1's rule %.3f; a body keeps its shape %.3f (four runs %s); by 15 km/s %.3f" % (f, np.mean(old), np.mean(new), " ".join("%.2f" % x for x in new), np.mean(n15)))
        CK.give_way = partial(G0, rate=0.); q = np.nanmean(shares(f), 0); CK.give_way = G0; P("            by radius " + " ".join("%.0f kpc %.2f;" % x for x in zip(MIDR, q)))
        J_ += [(("jelly", 1., 0.), f, "nothing given way"), (("jelly", 1., float(np.mean(new))), f, "main"), (("radius", 1., tuple(q)), f, "by radius"), (("jelly", 1., float(np.mean(n15))), f, "15 km/s"), (("jelly", 1., float(np.mean(old))), f, "sabotage: JLY1's rule")] + [(("jelly", 1., float(x)), f, "run %d alone" % k) for k, x in enumerate(new)]
    comps()
    with ProcessPoolExecutor(NW_) as ex: R = list(ex.map(jobr, J_))
    g = {(t, f): o for t, k, f, o in R}; OUT = {}
    for tag, k, f, o in R: P("  %-24s %-9s given way %s  %s" % (tag, f, "%.3f" % k[2] if k[0] == "jelly" else "by radius", line(o)))
    for f in FT:
        b0 = RANK.index(g["nothing given way", f]["word"]); w = lambda t: ["SETS IN TIME", "LATE", "TOO LATE"][min(2, max(0, RANK.index(g[t, f]["word"]) - b0))]; v = w("main"); fr = [t for t in ("by radius", "15 km/s") if w(t) != v]; check("%s: JLY1's rule gives JLY1's LATE back" % f, w("sabotage: JLY1's rule") == "LATE")
        P("  WORD Q2 %-9s %s%s; the four runs alone: %s" % (f, v, ", FRAGILE (%s)" % "; ".join("%s: %s" % (t, w(t)) for t in fr) if fr else "", ", ".join(w("run %d alone" % k) for k in range(4)))); OUT[f] = dict(word=v, fragile=fr, chi2=float(g["main", f]["chi2"]), chi2_radius=float(g["by radius", f]["chi2"]))
    P("\nchecks: %d of %d pass" % (sum(OK), len(OK))); P("OBY1; information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(os.path.join(ME, "oby1_set.out"), "w").write("\n".join(LOG) + "\n"); json.dump(OUT, open(os.path.join(ME, "oby1_set.json"), "w"), indent=0)
