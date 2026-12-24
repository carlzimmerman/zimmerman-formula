"""STO2, beside the vote: the Milky Way's cold part when only streams touch and a touch takes 0.45. The question, words and program of STO1's addendum A with STO2's law.
  python3 -W ignore -B sto2_milky.py run N   -> _external_data/sto2/clock        python3 -W ignore -B sto2_milky.py read N -> sto2_milky.out / .json
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__)); A_ = sys.argv[1:]; MODE, NW_ = (A_[0], int(A_[1])) if len(A_) > 1 else ("run", 1); sys.argv = [sys.argv[0]]; sys.path[:0] = [ME, os.path.join(ME, "..", "STO1_only_streams_touch"), os.path.join(ME, "..", "JLY1_calm_charge_that_holds_its_shape")]
OLD, NEWC = [os.path.abspath(os.path.join(ME, "..", "..", "_external_data", x, "clock")) for x in ("jly1", "sto2")]; os.makedirs(NEWC, exist_ok=True)
def go(a):
    import sto1_lib as L, jly1_clock as CK; W = L.W14; W.NEW = L.NEW
    def gal(foot, M, i, **k): L.put(L.NEW[1], VF2=L.vf2(foot, M)); return L.g14(foot, M, i, **{**k, "k": 225., "graze": .45})
    W.galaxy = gal; CK.OUTC = NEWC; return CK.run(a)
if MODE == "run":
    if __name__ == "__main__":
        from concurrent.futures import ProcessPoolExecutor, as_completed
        with ProcessPoolExecutor(NW_) as ex:
            for r in as_completed([ex.submit(go, (f, k, (6., 10.), "")) for k in range(4) for f in ("canonical", "alt")]): print(r.result(), flush=True)
else:
    from jly1_byradius import *; import jly1_byradius as BR; from functools import partial; RANK = ["ONE MILKY WAY DOES IT", "STRAINED", "FAILS"]
    if __name__ == "__main__":
        LOG.clear(); OK.clear(); G0 = CK.give_way; J_, OUT = [], {}; P("STO2: the share of the disc's pull that the Milky Way's cold part has given way to, 4 to 20 kpc, when only streams touch"); was = dict(canonical=.160, alt=.136)
        for f in FT:
            CK.OUTC = OLD; o = [G0(dict(np.load(os.path.join(OLD, "%s_%d.npz" % (f, k)))), rate=0.)["f"] for k in range(4)]; check("%s: GWP14's stored runs give OBY1's share back" % f, abs(np.mean(o) - was[f]) < 6e-4, "%.4f against %.3f" % (np.mean(o), was[f])); CK.OUTC = NEWC
            D = [dict(np.load(os.path.join(NEWC, "%s_%d.npz" % (f, k)))) for k in range(4)]; A = [G0(d, rate=0.) for d in D]; new = [a["f"] for a in A]; n15 = [G0(d, rate=0., slow=15.)["f"] for d in D]; CK.give_way = partial(G0, rate=0.); q = np.nanmean(shares(f), 0); CK.give_way = G0
            P("  %-9s share given way %.3f (four runs %s); by 15 km/s %.3f; by radius %s" % (f, np.mean(new), " ".join("%.2f" % x for x in new), np.mean(n15), " ".join("%.0f kpc %.2f;" % x for x in zip(MIDR, q)))); P("            half of that charge at rest for good at %s billion years, nine tenths at %s; galaxies on the law: %s, worst %s dex" % (" ".join("%.1f" % a["rest"] for a in A), " ".join("%.1f" % a["rest90"] for a in A), " ".join(str(bool(d["on"])) for d in D), " ".join("%+.3f" % float(d["worst"]) for d in D)))
            J_ += [(("jelly", 1., 0.), f, "nothing given way"), (("jelly", 1., float(np.mean(new))), f, "main"), (("radius", 1., tuple(q)), f, "by radius"), (("jelly", 1., float(np.mean(n15))), f, "15 km/s")] + [(("jelly", 1., float(x)), f, "run %d alone" % k) for k, x in enumerate(new)]
        comps()
        with ProcessPoolExecutor(NW_) as ex: R = list(ex.map(jobr, J_))
        g = {(t, f): o for t, k, f, o in R}
        for tag, k, f, o in R: P("  %-18s %-9s given way %s  %s" % (tag, f, "%.3f" % k[2] if k[0] == "jelly" else "by radius", line(o)))
        for f in FT:
            b0 = RANK.index(g["nothing given way", f]["word"]); w = lambda t: ["SETS IN TIME", "LATE", "TOO LATE"][min(2, max(0, RANK.index(g[t, f]["word"]) - b0))]; v = w("main"); fr = [t for t in ("by radius", "15 km/s") if w(t) != v]
            P("  WORD, the Milky Way, %-9s %s%s; the fit: %s; the four runs alone: %s" % (f, v, ", FRAGILE (%s)" % "; ".join("%s: %s" % (t, w(t)) for t in fr) if fr else "", g["main", f]["word"], ", ".join(w("run %d alone" % k) for k in range(4)))); OUT[f] = dict(word=v, fit=g["main", f]["word"], fragile=fr, chi2=float(g["main", f]["chi2"]))
        P("\nchecks: %d of %d pass" % (sum(OK), len(OK))); P("STO2; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(os.path.join(ME, "sto2_milky.out"), "w").write("\n".join(LOG) + "\n"); json.dump(OUT, open(os.path.join(ME, "sto2_milky.json"), "w"), indent=0)
