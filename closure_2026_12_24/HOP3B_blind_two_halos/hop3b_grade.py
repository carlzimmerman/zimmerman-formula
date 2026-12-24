"""Counts and words for HOP3B and HOP2B from the stored runs (section 3 of each page): python3 -W ignore -B hop3b_grade.py hop3b|hop2b -> <lane>_grade.out in the lane's folder. Information only; adopts nothing."""
import json, os, sys; HERE = os.path.dirname(os.path.abspath(__file__)); W = sys.argv[1]; E = HERE + "/../../_external_data/%s/gal/" % W; DIR = dict(hop3b=HERE, hop2b=HERE + "/../HOP2B_blind_streams_and_own_push")[W]; NAMES = dict(hop3b=("THE TWO BECOME ONE", "ALL BUT ONE", "THEY DO NOT"), hop2b=("GALAXIES HOLD", "ALL BUT ONE", "GALAXIES FAIL"))[W]; L = []
def say(s=""): print(s); L.append(s)
def load(t, f, M):
    g = {}
    for X in (20, 34):
        for i in (1, 2, 4, 5):
            p = E + "%s_%s_%g_%g_%d.json" % (t, f, M, X, i)
            if os.path.exists(p): g[X, i] = json.load(open(p))
    return g
off = lambda k, d: "X%d h%d %s" % (*k, "over 15 minutes, at %.1f Gyr" % d["stopped"] if d.get("late") else "%+.3f at %.0f kpc" % (d["worst"], d["at"]))
for f in ("canonical", "alt"):
    say("== %s ==" % f); bad, part = [], []
    for M in (1e9, 1e10, 1e11, 3e11):
        g = load("vote", f, M); n = sum(d["on"] for d in g.values()); late = sum(d.get("late", False) for d in g.values()); part += ["%g" % M] * (len(g) < 8)
        if not g: say("  %g Msun: not run" % M); continue
        if n < 7: bad.append("%g" % M)
        w = max(g, key=lambda k: 9 if g[k].get("late") else abs(g[k]["worst"])); x = ""
        if W == "hop3b": x = "losing mark at the end: inside R/2 up to %.2f, inside R up to %.2f; settled (losing share inside R/2 below 0.05) at %s Gyr" % (max(min(d["track"][-1][1:3]) for d in g.values()), max(min(d["track"][-1][4:6]) for d in g.values()), " ".join(next(("%.0f" % t[0] for t in d["track"] if t[0] > 7.01 and min(t[1:3]) < .05), "never") for d in g.values()))
        else: x = "strangers left inside R up to %.2f, free up to %.2f" % (max(d["str_in"] for d in g.values()), max(d["free"] for d in g.values()))
        say("  %g Msun: %d of %d on the law, %s; worst %s; off: %s; %d stopped by the 15 minutes; %s" % (M, n, len(g), "HOLDS" if n >= 7 else "does not hold", off(w, g[w]), "; ".join(off(k, d) for k, d in g.items() if not d["on"]) or "none", late, x)); say("      every run, worst miss: " + "  ".join(off(k, d) for k, d in g.items()))
    say("WORD, %s: %s" % (f, "NOT EVALUABLE, not all run: " + ", ".join(part) if part else NAMES[0] if not bad else "%s: %s Msun" % (NAMES[1], bad[0]) if len(bad) == 1 else "%s: %s Msun" % (NAMES[2], ", ".join(bad)))); say()
say("%s; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled" % W.upper()); open(DIR + "/%s_grade.out" % W, "w").write("\n".join(L) + "\n")
