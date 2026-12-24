"""HOP1B: counts, words and rows from the stored runs (HOP1 FROZEN_CRITERIA.md sections 3 to 5). python3 -W ignore -B hop1b_grade.py -> hop1b_grade.out, hop1b_grade.json. Information only; adopts nothing."""
import json, os, glob; HERE = os.path.dirname(os.path.abspath(__file__)); E = HERE + "/../../_external_data/hop1b"; L, OUT = [], {}; MS = (1e9, 1e10, 1e11, 3e11)
def say(s=""): print(s); L.append(s)
def load(t, f, M, X, i):
    p = E + "/gal/%s_%s_%g_%g_%d.json" % (t, f, M, X, i); return json.load(open(p)) if os.path.exists(p) else None
def sats(f, r): return {d["name"]: d for d in (json.load(open(p)) for p in sorted(glob.glob(E + "/sat_runs/%s_%s_*.json" % (f, r))))}
def sword(n, N): return "BREAK" if n >= 5 and n >= N / 4 else "STRAIN" if n >= 2 else "ALLOW"
def word(g, s): return "EACH HALO ITS OWN PUSH REPAIRS THE SATELLITES" if g == "HOLD" and s != "BREAK" else "REPAIRS THEM, BUT GALAXIES PAY" if g.startswith("ALL BUT ONE") and s != "BREAK" else "NO REPAIR"
for f in ("canonical", "alt"):
    say("== %s ==" % f); bad, part = [], []
    say("galaxies, a share 0.5 strangers | on the law of 12, of 6 at X = 20 | worst miss, where, which | off the law | largest share free, strangers left inside R")
    for M in MS:
        v = {(X, i): load("vote", f, M, X, i) for X in (20., 34.) for i in range(6)}; g = {k: d for k, d in v.items() if d}; n, n20 = sum(d["on"] for d in g.values()), sum(d["on"] for k, d in g.items() if k[0] == 20.); w = max(g, key=lambda k: abs(g[k]["worst"])); hold = n >= 10 and n20 >= 5
        if len(g) < 12: part.append(M)
        if not hold: bad.append("%g" % M)
        say("  %g Msun: %d of %d, %d of 6 %s | %+.3f dex at %.0f kpc (X %g, history %d) | %s | %.3f, %.3f" % (M, n, len(g), n20, "HOLDS" if hold else "does not hold", g[w]["worst"], g[w]["at"], *w, "; ".join("X%g h%d %+.3f at %.0f" % (*k, d["worst"], d["at"]) for k, d in g.items() if not d["on"]) or "none", max(d["free"] for d in g.values()), max(d["str_in"] for d in g.values())))
    G = "HOLD" if not bad else "ALL BUT ONE: %s Msun" % bad[0] if len(bad) == 1 else "FAIL: " + ", ".join(bad); say("  GALAXIES %s%s" % (G, " (not all run)" if part else "")); OUT[f] = dict(galaxies=G)
    for t in ("a", "d", "c", "b", "e", "x60", "s0", "half"):
        for M in (1e11, 3e11):
            g = {(X, i): load(t, f, M, X, i) for X in ((60.,) if t == "x60" else (20., 34.)) for i in (1, 2, 4, 5)}; g = {k: d for k, d in g.items() if d}
            if g: say("  row %s, %g Msun: %d of %d on the law; %s" % (t, M, sum(d["on"] for d in g.values()), len(g), "; ".join("X%g h%d %+.3f at %.0f free %.2f" % (*k, d["worst"], d["at"], d["free"]) for k, d in g.items() if not d["on"])))
    e1, e2 = sats(f, "empty1"), sats(f, "empty2"); out = [n for n in e1 if e1[n]["broken"] or e2.get(n, {}).get("broken")]; say("satellites in empty space: %d and %d run; break there with either seed and are left out: %s" % (len(e1), len(e2), ", ".join(out) or "none"))
    for r in ("vote", "fine", "seed2", "f", "g", "h", "i"):
        s = sats(f, r)
        if not s: continue
        k = [n for n in s if n not in out]; b = [n for n in k if s[n]["broken"]]; ba = [n for n in s if s[n]["broken"]]; go = sorted(d["over"] for d in s.values() if "over" in d)
        say("satellites, %s: %d of 26 run; broken %d of %d counted: %s (with those left out: %d of %d, %s); gone over, middle %.2f, from %.2f to %.2f" % (r, len(s), len(b), len(k), sword(len(b), len(k)), len(ba), len(s), sword(len(ba), len(s)), go[len(go) // 2], go[0], go[-1])); say("    broken: " + ", ".join(b))
        if r == "vote":
            OUT[f].update(satellites=sword(len(b), len(k)), broken=b, left_out=out, over={n: d.get("over") for n, d in s.items()})
            for n, d in s.items(): say("    %-17s %s" % (n, "not touched" if "size" not in d else "size %.2f, spread %.2f of the start, charge inside %.2f, own left %.2f, gone over %.3f, %.2f Gyr, met %.1f, stopped at %.2f of the time, %s%s" % (d["size"], d["sig"] / d["s0"], d["Min"], d["own"], d["over"], d["gyr"], d["met"], d["t"] / (d["gyr"] / .977792), "BROKEN" if d["broken"] else "holds", ", left out" if n in out else "")))
    if "satellites" in OUT[f]: OUT[f]["word"] = word(G, OUT[f]["satellites"]); say("WORD, %s: %s (galaxies %s; satellites %s%s)" % (f, OUT[f]["word"], G, OUT[f]["satellites"], ", latest arrivals only" if OUT[f]["satellites"] == "ALLOW" else "")); say()
say("HOP1B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/hop1b_grade.out", "w").write("\n".join(L) + "\n"); json.dump(OUT, open(HERE + "/hop1b_grade.json", "w"), indent=1)
