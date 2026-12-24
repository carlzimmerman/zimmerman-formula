"""OWH2B: counts and words from the stored runs. python3 -W ignore -B owh2b_grade.py -> owh2b_grade.out. Information only; adopts nothing."""
import json, os; HERE = os.path.dirname(os.path.abspath(__file__)); E = HERE + "/../../_external_data/owh2b/gal/"; L = []
def say(s=""): print(s); L.append(s)
def load(t, f, M):
    g = {}
    for X in (20, 34):
        for i in (1, 2, 4, 5):
            p = E + "%s_%s_%g_%g_%d.json" % (t, f, M, X, i)
            if os.path.exists(p): g[X, i] = json.load(open(p))
    return g
off = lambda k, d: "X%d h%d %s" % (*k, "over 15 minutes, at %.1f Gyr" % d["stopped"] if d.get("late") else "%+.3f at %.0f" % (d["worst"], d["at"]))
for f in ("canonical", "alt"):
    say("== %s ==" % f); bad, part, fail = [], [], []
    for t, name in (("vote", "vote"), ("one", "control, one mark"), ("seed2", "check, another seed"), ("many", "check, twice the shells"), ("fine", "check, steps half as long")):
        for M in (1e9, 1e10, 1e11, 3e11):
            g = load(t, f, M)
            if t == "vote" and len(g) < 8 or t == "one" and M in (1e10, 1e11) and len(g) < 8: part.append("%s %g" % (t, M))
            if not g: continue
            n = sum(d["on"] for d in g.values()); hold = n >= 7
            if len(g) == 8 and not hold and t in ("vote", "one"): (bad if t == "vote" else fail).append("%g" % M)
            w = max(g, key=lambda k: 9 if g[k].get("late") else abs(g[k]["worst"])); lose = [next((min(z[4:6]) for z in d["track"] if z[0] == 12.), float("nan")) for d in g.values()]; j = max(abs(d["merger"]["got"] / d["merger"]["meant"] - 1) for d in g.values())
            say("%s, %g Msun: %d of %d%s | worst %s kpc | off: %s | free at the end up to %.3f | energy given over meant less one, at most %.0e%s" % (name, M, n, len(g), ", HOLDS" if hold else ", does not hold" if len(g) == 8 else "", off(w, g[w]), "; ".join(off(k, d) for k, d in g.items() if not d["on"]) or "none", max(d["track"][-1][6] for d in g.values()), j, " | losing mark inside R at 12 Gyr %.3f to %.3f; latecomers' marks cost at most %.0e of the binding" % (min(lose), max(lose), max(abs(d["given"] / d["merger"]["binding"]) for d in g.values())) if t != "one" else "")); say("      every run: " + "  ".join(off(k, d) for k, d in g.items()))
    word = "THE TWO BECOME ONE" if not bad else ("ALL BUT ONE: %s Msun" if len(bad) == 1 else "THEY DO NOT: %s Msun") % ", ".join(bad)
    say("WORD, %s: %s" % (f, "NO WORD, the control fails: " + ", ".join(fail) if fail else word if not part else "not all run yet (%s); so far %s" % (", ".join(part), word))); say()
say("OWH2B; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/owh2b_grade.out", "w").write("\n".join(L) + "\n")
