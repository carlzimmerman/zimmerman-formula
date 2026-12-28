"""LTS1, part 1: the second reading, addendum A4. Written before any run that votes was read.   python3 -W ignore -B lts1_second.py test | checks | grade"""
import sys; sys.dont_write_bytecode = True
from lts1_grade import *; import lts1_grade as L1
LOG = []; M = .03
def P(s=""): print(s, flush=True); LOG.append(s)
side = lambda q: "in" if abs(q - MID) < LINE - M else "out" if abs(q - MID) > LINE + M else "?"
def W2(S):
    a = [side(q) for k, q in S.items() if k[1] != "o1000_150"]; b = [side(q) for k, q in S.items() if k[1] == "o1000_150"]
    return "HOLDS" if set(a + b) == {"in"} else "DOES NOT" if "out" in a else "STRAINED" if set(a) == {"in"} and "out" in b else "UNDECIDED"
def word(w, K, fr=()):
    if w == "HOLDS": return "PASSES" + (", FRAGILE (%s)" % "; ".join(fr) if fr else "")
    if w == "DOES NOT" and len(K) == 5 and set(K.values()) == {"DOES NOT"}: return "OUT"
    if w == "DOES NOT" and K.get("_k5") == "HOLDS": return "HANGS ON THE JOINING RULE"
    if len(K) < 5: return "OPEN, kind rows missing"
    return "HANGS (vote %s; %s)" % (w, "; ".join("%s: %s" % (KIND[t], u) for t, u in K.items() if u != "DOES NOT") or "no kind row holds")
def checks():
    a, h, e = (d("B", "1e11", "round500", N0, t, t) for t in ("_old", "_old4", "_old3")); lone = [moved(get("B", "1e11", "alone", N0, t)) for t in ("_old4", "_old3")]
    s1, s2 = abs(h - a) < M and lone[0] < .02, abs(e - a) < M and lone[1] < .02
    P("%s S1. GIC3's rules, half the step: %+.4f dex against %+.4f, line %.2f apart; the galaxy alone moves by %.4f, line 0.02" % ("PASS" if s1 else "FAIL", h, a, M, lone[0]))
    P("%s S2. GIC3's rules, another draw of the start and of every meeting: %+.4f dex against %+.4f, line %.2f apart; the galaxy alone moves by %.4f, line 0.02" % ("PASS" if s2 else "FAIL", e, a, M, lone[1])); return s1 and s2
def s3(s, V):
    ok = moved(get(s, "1e11", "alone", N0, "_h4")) < .02; T = []
    for o in BIG: a, b = V["1e11", o], d(s, "1e11", o, N0, "_h4", "_h4"); ok &= abs(a - b) < M or side(a) == side(b); T.append("%+.4f against %+.4f" % (b, a))
    P("  %s S3. half the step under the set's own law, round and deepest: %s; the galaxy alone moves by %.4f" % ("PASS" if ok else "FAIL", ", ".join(T), moved(get(s, "1e11", "alone", N0, "_h4")))); return ok
def grade2(s, ok):
    P("\nset %s" % dict(P="P, slow parts pass", J="J, the cold part remembers its shape")[s]); V = row(s, "", OR); E = lambda S: " ".join("%+.3f" % q for q in S.values())
    for (g, o), q in V.items(): z = get(s, g, o); e = z["out"][-1]; i = sum(e[k][0] for k in ("stars", "g", "c", "b")); P("  %s %-9s %+.4f %-3s | at the end: of its charge %.2f its own, %.2f the cluster's, %.2f broken; inside the line's radius stars %.2f, own %.2f, gone over %.2f, broken %.2f of the mass" % (g, o, q, side(q), *e["share"], *(e[k][0] / i for k in ("stars", "g", "c", "b"))))
    w = W2(V); P("  the vote: %s (without the room of %.2f: %s)" % (w, M, W(V))); K = {}
    for t, nm in KIND.items():
        S = row(s, t, OR)
        if None not in S.values(): K[t] = W2(S); P("  kind row %s, %s: %s: %s" % (t[1:], nm, E(S), K[t]))
        else: P("  kind row %s, %s: not all there: %s" % (t[1:], nm, " ".join("%+.3f" % q for q in S.values() if q is not None)))
    fr = []
    for t, nm in HARD.items():
        S = row(s, t, BIG, ("1e11",))
        if None not in S.values(): u = W2({**V, **S}); fr += [nm] * (u != w); P("  hard row %s, %s: %s: %s" % (t[1:], nm, E(S), u))
    a, b = {(g, o): d(s, g, o, N0, "_S5", "_S") for g in GAL for o in OR}, {(g, o): d(s, g, o, N0, "_Q5") for g in GAL for o in OR}
    if None not in a.values() and None not in b.values(): P("  beside, no vote: form S %s: %s; form Q in the same reading %s: %s" % (E(a), W2(a), E(b), W2(b)))
    r = "NOT EVALUABLE" if not (s3(s, V) and ok) else word(w, K, fr); P("  SECOND READING, set %s: %s" % (s, r)); return dict(word=r, vote=w, kind=K, d={"%s %s" % k: q for k, q in V.items()})
def test():
    k = [(g, o) for g in GAL for o in OR]; f = lambda *q: W2(dict(zip(k, q))); A5 = lambda u: {t: u for t in KIND}
    T = [(f(0, 0, 0, 0, 0, 0), "HOLDS"), (f(0, 0, .06, 0, 0, 0), "UNDECIDED"), (f(0, 0, .2, 0, 0, 0), "STRAINED"), (f(.2, 0, .2, 0, 0, 0), "DOES NOT"), (f(0, .09, .2, 0, 0, 0), "UNDECIDED"), (f(0, 0, 0, 0, -.12, 0), "DOES NOT"), (f(.044, -.034, 0, 0, 0, 0), "HOLDS"), (f(.046, 0, 0, 0, 0, 0), "UNDECIDED"), (f(.104, 0, 0, 0, 0, 0), "UNDECIDED"), (f(.106, 0, 0, 0, 0, 0), "DOES NOT"),
         (word("HOLDS", {}), "PASSES"), (word("DOES NOT", A5("DOES NOT")), "OUT"), (word("DOES NOT", {**A5("DOES NOT"), "_k5": "HOLDS"}), "HANGS ON THE JOINING RULE"), (word("DOES NOT", {**A5("DOES NOT"), "_k6": "UNDECIDED"})[:5], "HANGS"), (word("DOES NOT", {"_k1": "DOES NOT"}), "OPEN, kind rows missing"), (word("UNDECIDED", A5("DOES NOT"))[:5], "HANGS")]
    print("made-up numbers: %d of %d as meant" % (sum(a == b for a, b in T), len(T)), [t for t in T if t[0] != t[1]])
if __name__ == "__main__":
    if sys.argv[1] == "test": test(); sys.exit()
    P("LTS1, part 1, second reading (addendum A4), after known answer 1 failed twice. Mass inside the half-light radius (4/3 Re), in the cluster less alone, dex. Inside: -0.035 to +0.045. Outside: below -0.095 or above +0.105. Alt only"); ok = checks()
    if sys.argv[1] == "grade": J = {s: grade2(s, ok) for s in "PJ"}; json.dump(J, open(ME + "/lts1_second.json", "w"), indent=1)
    P("\n" + END); open(ME + "/lts1_second%s.out" % ("" if sys.argv[1] == "grade" else "_checks"), "w").write("\n".join(LOG) + "\n")
