"""LTS2, part 1: known answers, then the words of the frozen page. Written before any run that votes was read.   python3 -W ignore -B lts2_grade.py test | known | grade"""
import sys, os, json, math; sys.dont_write_bytecode = True; import numpy as np
ME = os.path.dirname(os.path.abspath(__file__)); BOX = os.path.dirname(os.path.dirname(ME)) + "/_external_data/lts2"; OR, GAL, N0 = ("round500", "o1500_300", "o1000_150"), ("1e11", "3e10"), 80000; MID, LINE, M = .005, .07, .03; LOG = []
END = "LTS2; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"; TROUBLE = (("1e11", "o1000_150"), ("3e10", "round500")); KEYS = [(g, o) for g in GAL for o in OR]
def P(s=""): print(s, flush=True); LOG.append(s)
def get(s, g, o, t="", N=N0): p = "%s/%s_%s_%s_%d%s.json" % (BOX, s, g, o, N, t); return json.load(open(p)) if os.path.exists(p) else None
R = lambda z: np.array([math.log10(max(sum(e[k][0] for k in ("stars", "g", "c", "b")), 1.)) for e in z["out"]]); last = lambda z: float(R(z)[-5:].mean()); moved = lambda z: float(np.abs(R(z) - R(z)[0]).max())
def d(s, g, o, t="", a="", N=N0): z, w = get(s, g, o, t, N), get(s, g, "alone", a, N); return None if z is None or w is None else last(z) - last(w)
def slip(z): own = np.array([e["g"][0] for e in z["out"]]); k = np.flatnonzero(own < .5 * own[0]); return z["out"][k[0]]["t"] if len(k) else None
side = lambda q: "in" if abs(q - MID) < LINE - M else "out" if abs(q - MID) > LINE + M else "?"
def W(S): a, b = [side(S[k]) for k in KEYS if k[1] != "o1000_150"], [side(S[k]) for k in KEYS if k[1] == "o1000_150"]; return "HOLDS" if set(a + b) == {"in"} else "DOES NOT" if "out" in a else "STRAINED" if set(a) == {"in"} and "out" in b else "UNDECIDED"
def word(V, one, rows, hard):
    """V: the six entries; one: the twelve single runs; rows: r1 to r3 of the two orbits that gave trouble; hard: {name: {orbit: entry}} for 1e11"""
    w = W(V); r = [side(q) for q in rows.values()]
    if w == "HOLDS" and "out" not in r: f = ["a single run outside"] * any(side(q) == "out" for q in one) + [n for n, S in hard.items() if W({**V, **S}) != "HOLDS"]; return "PASSES" + (", FRAGILE (%s)" % "; ".join(f) if f else "")
    if w == "DOES NOT": out = [k for k in KEYS if k[1] != "o1000_150" and side(V[k]) == "out"]; return "HANGS (outside only where the rows on the program bring it inside)" if set(out) <= set(TROUBLE) and set(r) == {"in"} else "FAILS"
    return "HANGS (vote %s%s)" % (w, "; a row on the program is outside" if "out" in r else "")
def slipword(n36, vote, rows):
    """vote: {(set, orbit): slipped in a run of the vote}; rows: {(set, orbit): how many of r1 to r3 slipped}"""
    if n36 <= 1: return "OUR FINDER"
    k = [q for q in rows if vote[q]]; return "THE RULES" if any(rows[q] >= 2 for q in k) else "THE SET-UP" if k and all(rows[q] == 0 for q in k) else "OPEN"
def known():
    ok = []
    for s in "PJ":
        q = {(g, t or "_d2"): moved(get(s, g, "alone", t)) for g in GAL for t in ("", "_d3")}; ok.append(max(q.values()) < .02); P("%s K1. set %s, galaxies alone for 5 billion years: inner mass moves by at most %s dex, line 0.02" % ("PASS" if ok[-1] else "FAIL", s, ", ".join("%.4f (%s, draw %s)" % (v, g, t[2]) for (g, t), v in q.items())))
    for nm, a, b, l, h in (("K2. LTS1's law, set P, 1e11, round, LTS1 had -0.077", d("P", "1e11", "round500", "_K2a"), -.0771, -.0771 - .03, -.0771 + .03), ("K2. the same, 3e10, round, own halo, LTS1 had -0.010", d("P", "3e10", "round500", "_K2b"), -.0104, -.0104 - .03, -.0104 + .03), ("K3. LTS1's law, set J, 1e11, deepest, where LTS1 lost the middle", d("J", "1e11", "o1000_150", "_K3"), -.3, -.36, -.25)): ok.append(l < a < h); P("%s %s: %+.4f dex, must lie between %+.3f and %+.3f" % ("PASS" if ok[-1] else "FAIL", nm, a, l, h))
    for t, nm in (("_K4a", "half the calm charge"), ("_K4b", "the same, own halo, no loose charge in the push")):
        z = get("J", "3e10", "o1500_300", t); ok.append(z is not None and z["out"][-1]["t"] > 4.99 and z["out"][-1]["guard"] / N0 / 5 < 1e-3); P("%s K4. set J, 3e10, 1500 to 300, %s: %s" % ("PASS" if ok[-1] else "FAIL", nm, "broke off" if z is None else "finishes, %d fresh shapes by M2 (line %d), %+.3f dex" % (z["out"][-1]["guard"], 5 * N0 * 1e-3, d("J", "3e10", "o1500_300", t))))
    f = open(ME + "/lts2_check.out").read(); ok.append("FAIL" not in f and f.count("PASS K5") == 4); P("%s K5, from lts2_check.out" % ("PASS" if ok[-1] else "FAIL")); return all(ok)
def grade(ok):
    T = {}; n36 = 0; vs, rs = {}, {}; E = lambda S: " ".join("  ---  " if q is None else "%+.3f" % q for q in S)
    for s in "PJ":
        P("\nset %s, change 1: joins only if slower than 750 km/s against that halo" % s); A = {k: (d(s, *k, "_c1"), d(s, *k, "_c1d3", "_d3")) for k in KEYS}
        if any(q is None for v in A.values() for q in v): P("  the vote is not all there: " + E(q for v in A.values() for q in v)); continue
        V = {k: float(np.mean(v)) for k, v in A.items()}; rows = {}; hard = {}
        for k in KEYS:
            z = [get(s, *k, t) for t in ("_c1", "_c1d3")]; e = [q["out"][-1] for q in z]; sl = [slip(q) for q in z]; n36 += sum(q is not None for q in sl); vs[s, k] = any(q is not None for q in sl)
            P("  %s %-9s %+.4f %-3s (draws %s) | own charge at the end %.2f %.2f, gone over %.2f %.2f, broken %.2f %.2f | slips: %s | stars kept inside 30 kpc %.2f %.2f" % (*k, V[k], side(V[k]), E(A[k]), *(q["share"][i] for i in range(3) for q in e), " ".join("none" if q is None else "at %.1f" % q for q in sl), *(q["out"][-1]["stars"][2] / q["out"][0]["stars"][2] for q in z)))
        P("  the vote: %s;  mean of the twelve runs %+.4f +- %.4f (DHC1 measured +0.011 +- 0.009 and +0.000 +- 0.012)" % (W(V), np.mean([q for v in A.values() for q in v]), np.std([q for v in A.values() for q in v], ddof=1) / 12 ** .5))
        for t, n, nm in (("_r1", 240000, "240,000 charges"), ("_r2", N0, "shapes up to l = 8"), ("_r3", N0, "half the step")):
            for k in TROUBLE:
                q = d(s, *k, t, t, n)
                if q is None: P("  row %s, %s, %s %s: not there" % (t[1:], nm, *k)); continue
                z = get(s, *k, t, n); rows[t, k] = q; rs[s, k] = rs.get((s, k), 0) + (slip(z) is not None); P("  row %s, %s, %s %s: %+.4f %s, slip: %s; alone moves by %.4f" % (t[1:], nm, *k, q, side(q), "none" if slip(z) is None else "at %.1f" % slip(z), moved(get(s, k[0], "alone", t, n))))
        for t, nm in (("_h1", "breaking speed 900"), ("_h2", "line of rest a third"), ("_h5", "GIC2's shares, all loose"), ("_h6", "the cluster's settled charge stands still"), ("_h7", "resting charge goes over too")):
            S = {("1e11", o): d(s, "1e11", o, t, t if t in ("_h1", "_h2") else "") for o in ("round500", "o1000_150")}
            if None not in S.values(): hard[nm] = S; P("  hard row %s, %s: %s: %s" % (t[1:], nm, E(S.values()), W({**V, **S})))
        C2 = {k: d(s, *k, "_c2") for k in KEYS}; sl = [None if get(s, *k, "_c2") is None else slip(get(s, *k, "_c2")) for k in KEYS]; n36 += sum(q is not None for q in sl); P("  change 2, at rest there, no vote: %s: %s; slips: %s" % (E(C2.values()), W(C2) if None not in C2.values() else "not all there", ", ".join("%s %s at %.1f" % (*k, q) for k, q in zip(KEYS, sl) if q is not None) or "none"))
        w = "NOT EVALUABLE" if not ok else word(V, [q for v in A.values() for q in v], rows, hard) if len(rows) == 6 else "OPEN, rows on the program missing"; P("  WORD, set %s, change 1: %s" % (s, w)); T[s] = dict(word=w, vote=W(V), d={"%s %s" % k: v for k, v in A.items()}, rows={"%s %s %s" % (t[1:], *k): q for (t, k), q in rows.items()}, change2={"%s %s" % k: q for k, q in C2.items()})
    if len(T) == 2 and all(rs.get((s, k)) is not None for s in "PJ" for k in TROUBLE): T["slip"] = slipword(n36, vs, rs); P("\nthe slip: %d of 36 runs of both changes (LTS1: 6 of 29). Word: %s" % (n36, T["slip"]))
    return T
def test():
    z = lambda *q: dict(zip(KEYS, q)); I = {(t, k): 0. for t in "abc" for k in TROUBLE}; O = {**I, ("a", TROUBLE[0]): -.2}; b = [0.] * 12; T = [(word(z(0, 0, 0, 0, 0, 0), b, I, {}), "PASSES"), (word(z(0, 0, 0, 0, 0, 0), b, O, {})[:5], "HANGS"), (word(z(0, 0, 0, 0, 0, 0), [-.2] + b[1:], I, {})[:15], "PASSES, FRAGILE"), (word(z(0, 0, 0, 0, 0, 0), b, I, {"h": {("1e11", "round500"): -.2}})[:15], "PASSES, FRAGILE"), (word(z(-.2, 0, 0, 0, 0, 0), b, I, {}), "FAILS"), (word(z(0, 0, 0, -.2, 0, 0), b, I, {})[:5], "HANGS"), (word(z(0, 0, 0, -.2, 0, 0), b, O, {}), "FAILS"), (word(z(0, 0, -.2, 0, 0, 0), b, I, {})[:5], "HANGS"), (word(z(0, -.05, 0, 0, 0, 0), b, I, {})[:5], "HANGS")]
    a, r = {("P", 1): True, ("J", 1): False}, lambda i, j: {("P", 1): i, ("J", 1): j}; T += [(slipword(1, a, r(3, 3)), "OUR FINDER"), (slipword(5, a, r(2, 0)), "THE RULES"), (slipword(5, a, r(0, 3)), "THE SET-UP"), (slipword(5, a, r(1, 0)), "OPEN"), (slipword(5, {("P", 1): False, ("J", 1): False}, r(0, 0)), "OPEN")]
    print("made-up numbers: %d of %d as meant" % (sum(x == y for x, y in T), len(T)), [t for t in T if t[0] != t[1]])
if __name__ == "__main__":
    if sys.argv[1] == "test": test(); sys.exit()
    P("LTS2, part 1: galaxies inside clusters, the changed joining rule. Mass inside 4/3 of the half-light radius, in the cluster less alone, dex. Inside: -0.035 to +0.045. Outside: below -0.095 or above +0.105. Alt only"); ok = known()
    if sys.argv[1] == "grade": json.dump(grade(ok), open(ME + "/lts2_grade.json", "w"), indent=1)
    P("\n" + END); open(ME + "/lts2_%s.out" % sys.argv[1], "w").write("\n".join(LOG) + "\n")
