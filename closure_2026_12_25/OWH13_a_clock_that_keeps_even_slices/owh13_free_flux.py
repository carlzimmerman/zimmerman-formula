#!/usr/bin/env python3
"""OWH13, beside the vote (DEPARTURES.md D6): STA1's push with a free flux, the action on record, with the new clock. Does matter move as on record (lam 0.001), and is anything left that rings or grows?
  python3 -B owh13_free_flux.py -> owh13_free_flux.out
G8's 36 patches a footing (pulls, angles 0/45/80, waves of 10 and 1 kpc). Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import owh13 as W
if __name__ == "__main__":
    W.algebra(); T, O, say, ok = W.T, W.O, W.say, W.ok; H = (3e6, 1e6, 0); say("OWH13, the free flux of STA1 with the new clock, no vote. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled")
    T.MM["fe"], T.MM["fl"] = W.matrix("even", 2, 0, free=True), W.matrix("lam", 2, 0, free=True); J = [("%s" % ft, x, an, wl) for ft in T.FT for x in T.PULLS for an in (0, 45, 80) for wl in (10, 1)]
    R = {m: T.run([T.job(m, ft, float(O.flux(x)), an, wl, H, 1e-3 if m == "fl" else 0, " pull %g" % x) for ft, x, an, wl in J]) for m in ("fe", "fl")}
    for a, b in zip(R["fe"], R["fl"]): say("  %-58s new clock: extra %d, matter %s | lam 0.001: extra %d, matter %s " % (a["tag"], a["extra"], ", ".join("%.6g" % x for x in a["mat"]), b["extra"], ", ".join("%.6g" % x for x in b["mat"])))
    for ft in T.FT: q = [r for r in R["fe"] if r["tag"].startswith(ft)]; p = [r for r in R["fl"] if r["tag"].startswith(ft)]; say("%s: extra motion on %d of %d patches with the new clock, on %d of %d with lam; matter's frequencies with the two clocks differ by %.1e at most; nothing else grows on %d of %d" % (ft, sum(r["extra"] != 0 for r in q), len(q), sum(r["extra"] != 0 for r in p), len(p), max(abs(x / y - 1) for a, b in zip(q, p) for x, y in zip(a["mat"], b["mat"])), sum(not r["ex"] for r in q), len(q)))
    say("Termination line: OWH13; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(W.os.path.join(W.HERE, "owh13_free_flux.out"), "w").write("\n".join(W.LG) + "\n")
