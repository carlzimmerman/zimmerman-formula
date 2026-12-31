"""KHR1 part A grader, written before any voting run. LTF1's reading and lines (final_grade.py), KHR1's runs and known answers.
python3 -W ignore -B khr1_grade.py test | known | grade
KHR1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math
ME = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(ME)); BOX = ROOT + "/_external_data/khr1/runs"
sys.path.insert(0, ROOT + "/closure_2026_12_29/LTF1_the_final_check"); import final_grade as F      # word(), inside(), far(), lines: reused, not changed
GALS, ORBS, ND = F.GALS, F.ORBS, F.ND; KEYS = F.KEYS; ROWS = F.ROWS; NV = 160000; mean = F.mean; L_ = []
def P(t): print(t); L_.append(t)
def get(s, g, o, n, d, x=""):
    p = "%s/%s_%s_%s_%d_d%d%s.json" % (BOX, s, g, o, n, d, x)
    if not os.path.exists(p): return None
    z = json.load(open(p)); assert len(z["out"]) == 51 and abs(z["out"][-1]["t"] - 5) < 1e-6 and z["N"] == n and z["draw"] == d, p; return z
lm = lambda z: [math.log10(e["all"][0]) for e in z["out"]]; last = lambda z: mean(lm(z)[-5:])
def known(sets="PJ", draws=6):
    ok = []
    k0 = os.popen(sys.executable + " -W ignore -B " + ME + "/khr1.py k0").read(); z = k0.strip().endswith("K0 PASS"); ok.append(z); P("%s K0. laid charge and edge as HKR1" % ("PASS" if z else "FAIL"))
    for s in sets:
        for g in GALS:
            R = [get(s, g, "alone", NV, d) for d in range(1, draws + 1)]; M = [[a - lm(z)[0] for a in lm(z)] for z in R if z]
            if len(M) < draws: P("OPEN K1. set %s, %s alone: %d of %d draws" % (s, g, len(M), draws)); ok.append(None)
            if M: a, b = max(abs(mean(c)) for c in zip(*M)), max(abs(q) for m in M for q in m); z = a <= .02 and b <= .04; ok.append(z or False); P("%s K1. set %s, %s alone, %d draws: mean moves by at most %.4f (line 0.02), a single one by %.4f (0.04)" % ("PASS" if z else "FAIL", s, g, len(M), a, b))
    t = open(ROOT + "/closure_2026_12_29/LTF1_the_final_check/second_check.out").read(); bad = [q for q in t.split("\n") if q.startswith("FAIL") and not q.startswith("FAIL C1e")]
    z = all("PASS C%d" % i in t for i in range(1, 7)) and not bad; ok.append(z); P("%s K2. LTF1's program's own checks C1 to C6 as stored (the program is used unchanged but for the middle and the bodies)" % ("PASS" if z else "FAIL"))
    for g in GALS:
        for o in ORBS:
            a, b = get("P", g, o, NV, 1, "_broken_nomeet"), get("P", g, "alone", NV, 1, "_broken_nomeet")
            P("SHOWN K3. ordinary cold matter (no push, no meetings), %s %-9s %s" % (g, o, "%+.3f" % (last(a) - last(b)) if a and b else "open"))
    return False if False in ok else None if None in ok else True
def mutation():
    W = []
    for g in GALS:
        b = get("P", g, "alone", NV, 1, "_broken")
        for o in ("o1000_150", "round500"):
            a = get("P", g, o, NV, 1, "_broken")
            if a and b: W.append(last(a) - last(b)); P("  mutation, all charge broken at the start: %s %-9s %+.3f" % (g, o, W[-1]))
    if len(W) < 4: P("  mutation OPEN"); return None
    n = sum(F.far(q) for q in W); P("  mutation: %d of 4 outside LTF1's outer lines (needs 3): %s" % (n, "TURNS" if n >= 3 else "DOES NOT TURN, part A NOT EVALUABLE")); return n >= 3
def grade():
    P("KHR1 part A: LTF1's rules unchanged, bodies by HKR1, grid on all the mass. Inner mass in the cluster less alone, dex. Lines as LTF1: each orbit's mean %.3f to +%.3f; at most one of 28 runs and no row outside %.3f to +%.3f. Alt only" % (*F.IN, *F.OUT)); T = {}
    mu = mutation()
    for s in "PJ":
        P("\nset %s" % s); k = known(s); V, G, miss = {}, {}, 0
        for g, o in KEYS:
            Z = [(get(s, g, o, NV, d), get(s, g, "alone", NV, d)) for d in range(1, ND[o] + 1)]; H = [z for z in Z if None not in z]; miss += len(Z) - len(H)
            if not H: continue
            v = V[g, o] = [last(a) - last(b) for a, b in H]; G[g, o] = mean([a["out"][-1].get("guard_E", 0.) / a["U0"] for a, _ in H]) if s == "J" else 0.; m = mean(v); h = [mean([a["out"][-1]["share"][i] for a, _ in H]) for i in range(3)]
            P("  %s %-9s mean %+.3f %s | %s | in the galaxy %.2f, gone over %.2f, broken %.2f" % (g, o, m, "inside" if F.inside(m) else "NOT INSIDE", " ".join("%+.3f" % q for q in v), *h))
        R = [(get(s, g, o, 2 * NV, 1), get(s, g, "alone", 2 * NV, 1)) for g, o in ROWS]; miss += sum(None in r for r in R); W = [last(a) - last(b) for a, b in (r for r in R if None not in r)]
        P("  row, %d bits: " % (2 * NV) + ", ".join("%s %s %+.3f" % (*q, w) for q, w in zip(ROWS, W)))
        T[s] = "OPEN, %d runs missing" % miss if miss or k is None or mu is None else ("NOT EVALUABLE (mutation does not turn)" if not mu else F.word(V, W, G, k)); P("  WORD, set %s: %s" % (s, T[s]))
    for tag in ("_zf2", "_rules"):
        r = ["%s %s %+.3f" % (g, "o1000_150", last(a) - last(b)) for g in GALS for a, b in [(get("P", g, "o1000_150", NV, 1, tag), get("P", g, "alone", NV, 1, tag))] if a and b]; P("  row %s, no vote: %s" % (tag, "; ".join(r) or "open"))
    P("\nKHR1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(ME + "/khr1_grade.out", "w").write("\n".join(L_) + "\n"); json.dump(T, open(ME + "/khr1_grade.json", "w"))
if __name__ == "__main__":
    if sys.argv[1] == "test": F.test()
    elif sys.argv[1] == "known": k = known(); print("ALL HOLD" if k else "OPEN" if k is None else "ONE FAILS")
    else: grade()
