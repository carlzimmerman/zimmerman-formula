"""SLG1, the grade, by section 3 of FROZEN_CRITERIA.md.   python3 -W ignore -B slg1_grade.py   prints and writes slg1.out, slg1.json. Committed before any voting run was read. Without all voting runs and rows of a set there is no word for it"""
import os, json, math, numpy as np; ME = os.path.dirname(os.path.abspath(__file__)); B = os.path.dirname(os.path.dirname(ME)) + "/_external_data/slg1/"; LINE = 20.; O = []; J = {}
def say(s=""): print(s); O.append(s)
def get(p): return json.load(open(B + p)) if os.path.exists(B + p) else None
def far(z, T=5.001):
    """largest distance and that at the end, kpc"""
    d = [(o["t"], float(np.linalg.norm(o["at"]))) for o in z["out"] if o["t"] < T]; return max(q for _, q in d), d[-1][1], next((t for t, q in d if q >= LINE), None)
def tell(z, T=5.001): a, b, t = far(z, T); return "%.1f (end %.1f%s; at rest at the end %.2f)" % (a, b, ", over the line at %.1f" % t if t else "", z["out"][-1]["rest"])
M = lambda st, p, N, z, sd=1, tag="": get("%s_%s_%d_%+d_s%d%s.json" % (st, p, N, z, sd, tag))
chk = open(ME + "/slg1_check.out").read().split("\n"); bad = [l for l in chk if l.startswith("FAIL")]; stop = [l for l in bad if l[5:8] != "(4)" and l[5:11] != "(3) A:"]; dropA = any(l[5:11] == "(3) A:" for l in bad)
say("SLG1. Why does a lone galaxy slide? Largest distance of the stars' middle from the middle of all mass (M) or from the start (D) within 5 billion years, kpc. Line %g. Two sides of one start" % LINE)
say("Known answers failed: %s" % ("; ".join(l[5:60] for l in bad) or "none"))
for st, name, D, need in (("canonical", "canonical (no limit)", (("c", (2,)),), 1), ("alt5", "alt with the limit", (("a1", (2, 4)), ("a2", (2, 4)), ("a3", (2, 4))), 2)):
    say(); say(name); V, miss = {}, []
    for p in "SQ":
        for N in (80000, 320000):
            r = [M(st, p, N, z) for z in (1, -1)]
            if None in r: miss.append("%s %d" % (p, N)); continue
            s = [far(z)[0] >= LINE for z in r]; V[p, N] = "slides" if all(s) else "stays" if not any(s) else "one side"; h = [np.linalg.norm(np.array(a["at"]) - b["at"]) / 2 for a, b in zip(r[0]["out"], r[1]["out"])]
            say("  %s with %6d  %-8s | %s | %s | half the difference of the sides at 0, 1, 2, 3, 4, 5: %s" % (p, N, V[p, N], tell(r[0]), tell(r[1]), " ".join("%.2f" % h[min(range(len(h)), key=lambda i: abs(r[0]["out"][i]["t"] - t))] for t in range(6))))
    fine = []
    for w, cuts in D:
        z = [(c, get("direct/%s_%d.json" % (w, c))) for c in cuts]
        if any(q is None for _, q in z): miss.append("D " + w); continue
        fine.append(far(z[-1][1])[0] >= LINE); say("  D %s, step cut in %s" % (w, "; in ".join("%d: %s" % (c, tell(q)) for c, q in z)))
    R = {}
    for p in "SQ":
        for tag, what, sd, T in (("", "another draw", 2, 5.001), ("_off3", "stars 3 kpc off", 1, 5.001), ("_l8", "shapes to l = 8", 1, 5.001), ("_half", "half the step", 1, 5.001), ("_long", "10 billion years", 1, 10.001)):
            z = M(st, p, 80000, 1, sd, tag)
            if z is None: miss.append("row %s %s" % (p, what)); continue
            R[p, what] = far(z, T)[0] >= LINE; say("  row %s, %s: %s" % (p, what, tell(z, T)))
    if miss: word = None; say("  not in yet: " + "; ".join(miss))
    if not miss:
        v = lambda p, w: all(V[p, N] == w for N in (80000, 320000)); big = V["S", 320000] == V["Q", 320000] == "stays"; n = sum(fine)
        if stop: word = "NOT EVALUABLE"
        elif v("Q", "slides"): word = "THE RULES" if R["Q", "shapes to l = 8"] and R["Q", "half the step"] else "OPEN"
        elif v("S", "slides") and v("Q", "stays"): word = "THE SHORTCUT"
        elif big and n == 0: word = "THE STEP"
        elif big and n >= need: word = "GRAININESS"
        else: word = "OPEN"
        turn = ["%s %s" % k for k, s in R.items() if V[k[0], 80000] != "one side" and s != (V[k[0], 80000] == "slides")]; say("  WORD %s: %s%s" % (name, word, "" if stop else ", FRAGILE by: " + "; ".join(turn) if turn else ", no row goes the other way")); J[st] = dict(word=word, fragile=turn)
    for p, N, zz in (("S", 20000, (1, -1)), ("S", 1280000, (1,)), ("A", 80000, (1, -1))):
        r = [M(st, p, N, z) for z in zz]
        if None not in r and not (p == "A" and dropA): say("  beside, %s with %d: %s" % (p, N, " | ".join(tell(z) for z in r)))
say(); say("Two looks at GIC3, no vote")
tot = lambda o: math.log10(sum(o[w][0] for w in ("stars", "calm", "free"))); last = lambda z: float(np.mean([tot(o) for o in z["out"] if o["t"] > 4.499]))
G = lambda n: json.load(open(B + "../gic3/%s.json" % n)) if os.path.exists(B + "../gic3/%s.json" % n) else None; k, v0, v1 = get("direct/k_2.json"), get("direct/v0_2.json"), get("direct/v1_2.json")
if k: r = [tot(o) for o in k["out"]]; d = max(abs(q - r[0]) for q in r); say("  alt, five rules, 3e10 alone, 80,000, half the step: inner mass moves by at most %.4f dex, line 0.02: known answer 2 %s (with the full step 0.0347)" % (d, "passes" if d < .02 else "still fails")); J["k"] = d
g0, g1 = G("canonical_1e11_alone_80000"), G("canonical_1e11_round500_80000")
if v0 and v1 and g0 and g1: a, b = last(v1) - last(v0), last(g1) - last(g0); say("  canonical, 1e11, round at 500 kpc, 80,000: change of inner mass %+.4f with half the step, %+.4f with the full one: moves by %+.4f, line 0.01" % (a, b, a - b)); J["v"] = [a, b]
say("SLG1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
open(ME + "/slg1.out", "w").write("\n".join(O) + "\n"); json.dump(J, open(ME + "/slg1.json", "w"), indent=1)
