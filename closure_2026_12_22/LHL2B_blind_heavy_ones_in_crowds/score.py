"""LHL2B, word B: LHL1's scoring of lone pairs in the sky at t, and the closing page's rule.  python3 -B score.py table | words
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); md = sys.argv[1]; sys.argv = ["x"]
sys.path[:0] = [UP + "/LHL1_lost_halos_in_the_pairs", UP + "/CLR1_closing_rule"]; import lhl1_pairs as Q, clr1_rule as CR
AL = (("main", .8821, .1078), ("blindalpha", .861, .095)); K0 = {"canonical": 5.87, "alt": 6.07}; WD = json.load(open(UP + "/CLR1_closing_rule/words.json")); B0 = Q.score("one", 0., AL); LG = []
def P(s): print(s, flush=True); LG.append(s)
def line(q, t):
    r = Q.score(q, min(t, 2.), AL); o = {}
    for f in ("canonical", "alt"): a = Q.least(r, f, "kwh", "T")[0]; c = K0[f] + Q.one(r, f, 2.) - Q.one(B0, f, 2.); w1 = "OPEN AGAIN" if a < 3 else "ONLY STRAINED" if a < 5 else "STAYS SHUT"; w2 = "FLOOR STANDS" if c >= 5 else "FLOOR LOWERED"; o[f] = (a, c, w1, w2, CR.closing(dict(WD[f], KWH1=w1, KTP1=w2))[0])
    return o
if md == "table":
    for q in ("main", "one", "half"):
        for t in (-.25, 0., .25, .5, .75, 1., 1.25, 1.5, 2.):
            o = line(q, t); P(f"q {q:4s} t {t:+.2f}: " + "; ".join(f"{f} W1 {v[0]:.2f}, W2 {v[1]:.2f}, {v[4]}" for f, v in o.items()))
else:
    D = json.load(open(HERE + "/real.json")); main = {}; P("lowest t the program takes is -0.25 and the highest 2; t beyond is set there")
    for n, r in D.items():
        if n.startswith(("beside", "class")): continue
        v = [line(r["q"], r[k]) for k in ("t", "lo", "hi")]; P(f"{n}: A {r['word']}; t {r['t']:+.2f}, {r['lo']:+.2f}, {r['hi']:+.2f}")
        for f in ("canonical", "alt"):
            c = {x[f][4] for x in v}; w = "STILL OPEN" if len(c) > 1 or r["word"] == "CANNOT TELL" else "SETTLED: " + c.pop()
            if n == "main": main[f] = w
            P(f"   {f:9s} W1 " + " ".join(f"{x[f][0]:.2f}" for x in v) + "; W2 " + " ".join(f"{x[f][1]:.2f}" for x in v) + "; page: " + " | ".join(x[f][4] for x in v) + f"; B {w}" + ("" if w == main[f] else "   <- CHANGES"))
P("LHL2 blind; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(f"{HERE}/score_{md}.out", "w").write("\n".join(LG) + "\n")
