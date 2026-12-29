"""LTS3: known answers K1 to K4, then the words of the frozen page. Written before any run was read.   python3 -W ignore -B lts3_grade.py test | known | grade"""
import sys, os, json, math, statistics as st; ME = os.path.dirname(os.path.abspath(__file__)); BOX = os.path.dirname(os.path.dirname(ME)) + "/_external_data/lts3"; LOG = []
OR, GAL, DEEP = ("round500", "o1500_300", "o1000_150"), ("1e11", "3e10"), "o1000_150"; KEYS = [(g, o) for g in GAL for o in OR]; TROUBLE = (("1e11", DEEP), ("3e10", "round500")); END = "LTS3; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
def P(s=""): print(s, flush=True); LOG.append(s)
def get(s, g, o, t="", n=80000): p = "%s/%s_%s_%s_%d%s.json" % (BOX, s, g, o, n, t); return json.load(open(p)) if os.path.exists(p) else None
R = lambda z: [math.log10(sum(e[k][0] for k in ("stars", "g", "c", "b"))) for e in z["out"]]; last = lambda z: sum(R(z)[-5:]) / 5; moved = lambda z: max(abs(q - R(z)[0]) for q in R(z)); AL = lambda q: "" if q == 2 else "_d%d" % q
def d(s, g, o, t, a="", n=80000): z, w = get(s, g, o, t, n), get(s, g, "alone", a, n); return None if z is None or w is None else (last(z) - last(w), z["out"][-1].get("guard", 0) > 400 and s == "J", z)
def side(q): return "?" if q is None or q[1] else "in" if -.035 < q[0] < .045 else "out" if q[0] < -.095 or q[0] > .105 else "?"
def both(a, b): return a if a == b else "?"
def word(orb, rows, slide, hard):
    """sides only. orb: the six orbits; rows: r1 to r3; slide: six draws of the lighter galaxy's round orbit; hard: the hard rows"""
    deep, soft = [orb[k] for k in KEYS if k[1] == DEEP], [orb[k] for k in KEYS if k[1] != DEEP]; n = slide.count("out")
    if "out" in soft or deep == ["out", "out"] or n >= 3: return "FAILS (%s)" % ", ".join(["an orbit that is not the deepest is outside"] * ("out" in soft) + ["both deepest orbits are outside"] * (deep == ["out"] * 2) + ["%d of 6 draws of the slide row outside" % n] * (n >= 3))
    if set(orb.values()) == {"in"} and "out" not in rows and not n: return "PASSES" + (", FRAGILE (%d hard rows outside)" % hard.count("out") if "out" in hard else "")
    return "HANGS (%s)" % ", ".join(["%d of 6 orbits not inside" % sum(q != "in" for q in orb.values())] * (set(orb.values()) != {"in"}) + ["%d rows on the program outside" % rows.count("out")] * ("out" in rows) + ["%d of 6 draws of the slide row outside" % n] * (n > 0))
def known():
    ok = []
    for s in "PJ":
        q = {(g, k): moved(get(s, g, "alone", AL(k))) for g in GAL for k in (2, 3)}; ok.append(max(q.values()) < .02); P("%s K1. set %s, galaxies alone for 5 billion years: inner mass moves by at most %s dex, line 0.02" % ("PASS" if ok[-1] else "FAIL", s, ", ".join("%.4f (%s, draw %d)" % (v, *k) for k, v in q.items())))
    t = open(ME + "/lts3_check.out").read(); ok.append(t.count("PASS") == 4 and "FAIL" not in t); P("%s K2 and K3, from lts3_check.out" % ("PASS" if ok[-1] else "FAIL"))
    h = [json.load(open(BOX + "/" + f))["out"][-1]["let"] for f in os.listdir(BOX) if f.endswith(".json")]; ok.append(max(h) < 1); P("%s K4. greatest height at letting go in %d runs: %r km2/s2, line: below 1. This one cannot fail: the program lets no bit go at 1 or more (F1)" % ("PASS" if ok[-1] else "FAIL", len(h), max(h))); return all(ok)
def grade(ok):
    T = {}; f = lambda q: "  ---  " if q is None else "%+.3f%s" % (q[0], "*" * q[1])
    for s in "PJ":
        P("\nset %s, a bit belongs to the halo that holds it   (* more than 400 fresh shapes: counts as undecided)" % s); A = {k: [d(s, *k, "_v%d" % i, AL(i)) for i in (2, 3)] for k in KEYS}; orb = {k: both(*map(side, v)) for k, v in A.items()}
        for k in KEYS: P("  %s %-9s %-3s %s | %s" % (*k, orb[k], " ".join(map(f, A[k])), "; ".join("own %.2f gone over %.2f broken %.2f, let go %.2f, stars inside 30 kpc %.2f" % (*q[2]["out"][-1]["share"], q[2]["count"][21] / q[2]["N"], q[2]["out"][-1]["stars"][2] / q[2]["out"][0]["stars"][2]) for q in A[k] if q)))
        w12 = [q[0] for v in A.values() for q in v if q]; P("  mean of the %d runs %+.4f +- %.4f (DHC1 measured +0.011 +- 0.009 and +0.000 +- 0.012)" % (len(w12), st.mean(w12), st.stdev(w12) / len(w12) ** .5))
        sl = [d(s, "3e10", "round500", "_v%d" % i, AL(i)) for i in range(2, 8)]; P("  slide row, 3e10 round500, draws 2 to 7: %s" % " ".join(map(f, sl))); rows, hard = [], []
        for t, n, nm in (("_r1", 240000, "240,000 charges"), ("_r2", 80000, "shapes up to l = 8"), ("_r3", 80000, "half the step")): q = [d(s, *k, t, t, n) for k in TROUBLE]; rows += map(side, q); P("  row %s, %s: 1e11 deepest %s, 3e10 round %s" % (t[1:], nm, *map(f, q)))
        for t, nm in (("_h1", "breaking speed 900"), ("_h2", "line of rest a third"), ("_h5", "the cluster's shares of GIC2, all loose"), ("_h6", "the cluster's settled charge stands still")): q = [d(s, "1e11", o, t, t if t in ("_h1", "_h2") else "") for o in ("round500", DEEP)]; hard += map(side, q); P("  hard row %s, %s: round %s, deepest %s" % (t[1:], nm, *map(f, q)))
        miss = sum(q is None for v in A.values() for q in v) + sl.count(None); w = "NOT EVALUABLE" if not ok else "OPEN, %d runs missing" % miss if miss else word(orb, rows, [side(q) for q in sl], hard); T[s] = w; P("  WORD, set %s: %s   (without the known answers: %s)" % (s, w, word(orb, rows, [side(q) for q in sl], hard)))
    return T
def test():
    z = lambda *q: dict(zip(KEYS, q)); I = z(*["in"] * 6); i6 = ["in"] * 6; o1 = ["out"] + ["in"] * 5
    T = [(word(I, i6, i6, i6), "PASSES"), (word(I, i6, i6, o1), "PASSES, FRAGILE"), (word(I, o1, i6, i6), "HANGS"), (word(I, i6, o1, i6), "HANGS"), (word(z("in", "in", "out", "in", "in", "in"), i6, i6, i6), "HANGS"), (word(z("in", "in", "out", "in", "in", "out"), i6, i6, i6), "FAILS"), (word(z("out", "in", "in", "in", "in", "in"), i6, i6, i6), "FAILS"), (word(I, i6, ["out"] * 3 + ["in"] * 3, i6), "FAILS"), (word(z("?", "in", "in", "in", "in", "in"), i6, i6, i6), "HANGS")]
    T += [(side((x, g, 0)), y) for x, g, y in ((0., False, "in"), (-.05, False, "?"), (-.1, False, "out"), (.11, False, "out"), (0., True, "?"))] + [(both("in", "out"), "?")]; print("made-up numbers: %d of %d as meant" % (sum(a.startswith(b) for a, b in T), len(T)))
if __name__ == "__main__":
    if sys.argv[1] == "test": test(); sys.exit()
    P("LTS3, part 1: galaxies inside clusters. Mass inside 4/3 of the half-light radius, in the cluster less alone, dex. Inside: -0.035 to +0.045. Outside: below -0.095 or above +0.105. Alt only"); ok = known()
    if sys.argv[1] == "grade": json.dump(grade(ok), open(ME + "/lts3_grade.json", "w"), indent=1)
    P("\n" + END); open(ME + "/lts3_%s.out" % sys.argv[1], "w").write("\n".join(LOG) + "\n")
