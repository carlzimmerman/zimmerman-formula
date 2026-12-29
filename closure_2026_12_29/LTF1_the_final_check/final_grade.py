"""LTF1: known answers K1 to K3 and the two words of the frozen page. Written before the second program existed.   python3 -W ignore -B final_grade.py test | known | grade
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys, json, math; ME = os.path.dirname(os.path.abspath(__file__)); BOX = os.path.dirname(os.path.dirname(ME)) + "/_external_data/ltf1"
GALS, ORBS = ("1e11", "3e10"), ("round500", "o1500_300", "o1000_150"); ND = dict(round500=4, o1500_300=6, o1000_150=4); KEYS = [(g, o) for g in GALS for o in ORBS]; ROWS = [("1e11", "o1000_150"), ("3e10", "round500")]; e9 = 1e-9
IN, OUT = (-.035, .045), (-.095, .105); inside = lambda v: IN[0] - e9 <= v <= IN[1] + e9; far = lambda v: v < OUT[0] - e9 or v > OUT[1] + e9; mean = lambda L: sum(L) / len(L); L_ = []
def P(t): print(t); L_.append(t)
def load(p): return json.load(open(p)) if os.path.exists(p) else None
def get(s, g, o, n, d, x="", box="runs8"):      # ADDENDUM_A1: runs8, shapes to l = 8; runs, l = 6
    z = load("%s/%s/%s_%s_%s_%d_d%d%s.json" % (BOX, box, s, g, o, n, d, x)); assert z is None or (len(z["out"]) == 51 and abs(z["out"][-1]["t"] - 5) < 1e-6 and z["N"] == n and z["draw"] == d), (s, g, o, n, d, x); return z
lm = lambda z: [math.log10(e["all"][0]) for e in z["out"]]; last = lambda z: mean(lm(z)[-5:])
old = lambda z: mean([math.log10(sum(e[k][0] for k in ("stars", "g", "c", "b"))) for e in z["out"]][-5:])
def word(votes, rows, guard, known):
    """votes: {orbit: values}; rows: values; guard: {orbit: share of the push's energy thrown away, mean of its draws}; known: do the known answers hold"""
    w = [] if known else ["a known answer fails"]; w += ["mean of %s %s is %+.3f" % (*k, mean(v)) for k, v in votes.items() if not inside(mean(v))]; n = sum(far(q) for v in votes.values() for q in v)
    w += ["%d voting runs outside" % n] * (n > 1) + ["%d rows outside" % sum(map(far, rows))] * any(map(far, rows)) + ["guard on %s %s throws away %.3f" % (*k, q) for k, q in guard.items() if q >= .01]; return "CLOSED (%s)" % "; ".join(w) if w else "CLEAN PASS"
def known(sets="PJ", draws=6):
    """True, False or None (runs missing)"""
    ok = []
    for s in sets:
        for g in GALS:
            R = [get(s, g, "alone", 80000, d) for d in range(1, draws + 1)]; M = [[a - lm(z)[0] for a in lm(z)] for z in R if z]
            if len(M) < draws: P("OPEN K1. set %s, %s alone: %d of %d draws" % (s, g, len(M), draws)); ok.append(None)
            if M: a, b = max(abs(mean(c)) for c in zip(*M)), max(abs(q) for m in M for q in m); z = a <= .02 and b <= .04; ok.append(z or False); P("%s K1. set %s, %s alone, %d draws: mean moves by at most %.4f (line 0.02), a single one by %.4f (0.04)" % ("PASS" if z else "FAIL", s, g, len(M), a, b))
    t = open(ME + "/second_check.out").read() if os.path.exists(ME + "/second_check.out") else ""; bad = [q for q in t.split("\n") if q.startswith("FAIL")]; more = [q for q in bad if q.startswith("FAIL C1e")]; z = all("PASS C%d" % i in t for i in range(1, 7)) and "PASS C1b" in t and len(bad) == len(more); ok.append(z if t else None); P("%s K2. the program's own checks C1 to C6, as RULES.md names them%s" % ("PASS" if z else "FAIL" if t else "OPEN", "; the author's extra line C1e FAILS (DEPARTURES.md, H1)" if more else "")); D = []
    for g, o in KEYS:
        n = [(get("P", g, o, 80000, d, "_nomeet"), get("P", g, "alone", 80000, d, "_nomeet")) for d in (1, 2)]; f = [[load("%s/k3/first_%s_%s_d%d_l8.json" % (BOX, g, q, d)) for q in (o, "alone")] for d in (2, 3)]
        if any(q is None for r in n + f for q in r): P("OPEN K3. %s %s" % (g, o)); ok.append(None); continue
        a, b = [last(x) - last(y) for x, y in n], [old(x) - old(y) for x, y in f]; D.append(mean(a) - mean(b)); z = abs(D[-1]) <= .05; ok.append(z); P("%s K3. no meetings, %s %-9s second program %+.3f %+.3f, first %+.3f %+.3f, apart %+.3f (line 0.05)" % ("PASS" if z else "FAIL", g, o, *a, *b, D[-1]))
    if len(D) == 6: z = abs(mean(D)) <= .03; ok.append(z); P("%s K3. mean of the six %+.3f (line 0.03)" % ("PASS" if z else "FAIL", mean(D)))
    return False if False in ok else None if None in ok else True
def grade():
    P("LTF1, the final check of LTS3's rules. Inner mass in the cluster less alone, dex. A clean pass: each orbit's mean from %.3f to +%.3f, at most one of 28 runs and no row outside %.3f to +%.3f. Alt only" % (*IN, *OUT)); T = {}
    for s in "PJ":
        P("\nset %s" % s); k = known(s); V, G, miss = {}, {}, 0
        for g, o in KEYS:
            Z = [(get(s, g, o, 80000, d), get(s, g, "alone", 80000, d)) for d in range(1, ND[o] + 1)]; H = [z for z in Z if None not in z]; miss += len(Z) - len(H)
            if not H: continue
            v = V[g, o] = [last(a) - last(b) for a, b in H]; G[g, o] = mean([a["out"][-1].get("guard_E", 0.) / a["U0"] for a, _ in H]) if s == "J" else 0.; m = mean(v); e = math.sqrt(sum((q - m) ** 2 for q in v) / max(len(v) - 1, 1) / len(v)); h = [mean([a["out"][-1]["share"][i] for a, _ in H]) for i in range(3)]
            P("  %s %-9s mean %+.3f +- %.3f %s | %s | in the galaxy %.2f, gone over %.2f, broken %.2f%s" % (g, o, m, e, "inside" if inside(m) else "NOT INSIDE", " ".join("%+.3f" % q for q in v), *h, ", guard %.0f times, %.4f of the push's energy" % (mean([a["out"][-1].get("guard_n", 0) for a, _ in H]), G[g, o]) if s == "J" else ""))
        six = [(g, o, [last(z) - last(get(s, g, "alone", 80000, 1, box="runs")) for z in (get(s, g, o, 80000, d, box="runs") for d in range(1, 7)) if z]) for g, o in KEYS]; P("  beside, no vote, shapes to l = 6 as first run, less the lone galaxy of draw 1: " + "; ".join("%s %s %s" % (g, o, " ".join("%+.3f" % q for q in v)) for g, o, v in six if v))
        R = [(get(s, g, o, 160000, 1), get(s, g, "alone", 160000, 1)) for g, o in ROWS]; miss += sum(None in r for r in R); W = [last(a) - last(b) for a, b in (r for r in R if None not in r)]; P("  row, 160,000 bits: " + ", ".join("%s %s %+.3f" % (*q, w) for q, w in zip(ROWS, W)))
        if V: q = [x for v in V.values() for x in v]; m = mean(q); P("  mean of all %d runs %+.4f +- %.4f (DHC1 measured +0.011 +- 0.009 and +0.000 +- 0.012)" % (len(q), m, math.sqrt(sum((x - m) ** 2 for x in q) / max(len(q) - 1, 1) / len(q))))
        T[s] = "OPEN, %d runs missing" % miss if miss or k is None else word(V, W, G, k); P("  WORD, set %s: %s" % (s, T[s]))
    P("\nLTF1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(ME + "/final_grade.out", "w").write("\n".join(L_) + "\n"); json.dump(T, open(ME + "/final_grade.json", "w"))
def test():
    z = lambda x=0.: {k: [x] * ND[k[1]] for k in KEYS}; no = {k: 0. for k in KEYS}; A, B = ("1e11", "o1500_300"), ("3e10", "round500"); n = 0
    def put(k, v, b=0.): q = z(b); q[k] = v; return q
    T = [(z(), [0, 0], no, True, 1), (z(-.035), [0, 0], no, True, 1), (z(.045), [0, 0], no, True, 1), (put(B, [-.036] * 4), [0, 0], no, True, 0), (put(A, [.046] * 6), [0, 0], no, True, 0), (put(A, [-.12, 0, 0, 0, 0, 0]), [0, 0], no, True, 1), (put(A, [-.1, .11, 0, 0, 0, 0]), [0, 0], no, True, 0), (put(A, [-.06, .06, -.06, .06, 0, 0]), [0, 0], no, True, 1),
         (z(), [-.096, 0], no, True, 0), (z(), [.104, -.094], no, True, 1), (z(), [0, 0], {**no, A: .011}, True, 0), (z(), [0, 0], {**no, A: .009}, True, 1), (z(), [0, 0], no, False, 0), (put(A, [-.09, -.09, -.09, 0, 0, 0]), [0, 0], no, True, 0)]
    for v, r, g, k, w in T: q = word(v, r, g, k); n += q.startswith("CLEAN PASS") == bool(w)
    print("made-up numbers: %d of %d as meant" % (n, len(T)))
if __name__ == "__main__":
    if sys.argv[1] == "test": test()
    elif sys.argv[1] == "known": k = known(draws=int(sys.argv[2]) if len(sys.argv) > 2 else 6); print("ALL HOLD" if k else "OPEN" if k is None else "ONE FAILS"); open(ME + "/final_known.out", "w").write("\n".join(L_) + "\n")
    else: grade()
