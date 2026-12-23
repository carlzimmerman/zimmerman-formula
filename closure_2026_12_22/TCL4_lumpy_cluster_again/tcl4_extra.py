"""TCL4: how much room the words have, and the row "stars twice" read more harshly (after the fact, no vote).
The frozen row is TCL1's: stars doubled in the X-COP clusters, all ordinary matter 1.2 times in the CLASH ones. The blind second program doubles the stars in both; that is done here too.
  python3 -W ignore -B tcl4_extra.py   (after tcl4_grid.py grade) -> tcl4_extra.out
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import sys, os, json, math; sys.dont_write_bytecode = True
import numpy as np, tcl4_lib as Q, tcl4_grid as R
if __name__ == "__main__":
    LG = []; P = lambda s="": (print(s, flush=True), LG.append(s)); ob = R.observed(); import tcl1_a1 as A1; T1 = ob["T1"]; C, TC = T1.O.load(), T1.O.clash(); J = json.load(open(Q.HERE + "/tcl4_grade.json"))
    for f in Q.FT:
        ob[f, "both"] = (A1.xcop(C, Q.A0[f], 100., st=2.), A1.clash(TC, Q.A0[f], 100., st=2.)); P(f)
        for t in ("0", "2"): z = R.score(ob, f, *J[f + "|" + t]["k"], key="both"); P("   tau %-4s stars twice in both kinds of cluster: C %.2f (X-COP %.1f, CLASH %.1f): %s" % ("none" if t == "0" else t, z[0], z[2], z[3], z[1]))
        for lab, kw in (("main reading", {}), ("masses 20 per cent lower", dict(key="low")), ("stars twice, frozen row", dict(key="stars")), ("stars twice in both", dict(key="both")), ("common error 0.3", dict(ce=.3)), ("one error for both", dict(sh=True))):
            k = next(k for k in np.arange(0, 2, .005) if R.score(ob, f, k, k, **kw)[1] != "SHUT"); P("   %-26s SHUT ends when both kinds stand at k_run %.3f, %.2f times the law; the kindest here is %.3f with a loss" % (lab, k, math.exp(k), max(J[f + "|2"]["k"])))
    P("alt if the fifth try (D1) is refused: by D1 the word is then NOT EVALUABLE; the numbers alone")
    for t in (0, 2.):
        kc = max(Q.ln(R.get("clash", "alt", t, q)["qd"].mean()) for q in (12, 13)); kx = Q.ln(R.get("xcop", "alt", t, 12)["qd"].mean()); L = ["start 12 alone C %.2f %s" % R.score(ob, "alt", kx, kc)[:2]]
        for w in range(4):
            q = R.nm("xcop", "alt", t, 14, "_w%d" % w if w else "") + ".json"
            if os.path.exists(q): k = Q.ln(Q.read(json.load(open(q)), "alt")["qd"].mean()); L.append("with uncounted try %d (k_run %+.2f) C %.2f %s" % (w + 1, k, *R.score(ob, "alt", max(k, kx), kc)[:2]))
        P("   tau %-4s " % ("%g" % t if t else "none") + "; ".join(L))
    P("\nTCL4; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(Q.HERE + "/tcl4_extra.out", "w").write("\n".join(LG) + "\n")
