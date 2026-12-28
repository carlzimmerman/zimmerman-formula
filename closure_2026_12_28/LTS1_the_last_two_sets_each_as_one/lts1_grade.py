"""LTS1, part 1: known answers that need runs, then the word of a set by the frozen page and addendum A2. Frozen before any run that votes was read.   python3 -W ignore -B lts1_grade.py known | grade [SET ...]"""
import sys; sys.dont_write_bytecode = True
from lts1 import *; import gic1
OR, BIG, GAL = ("round500", "o1500_300", "o1000_150"), ("round500", "o1000_150"), ("1e11", "3e10"); MID, LINE = .005, .07; ins = lambda d: abs(d - MID) < LINE; LG = []; N0 = 80000
def P(s=""): print(s, flush=True); LG.append(s)
def get(s, g, o, N=N0, t=""): p = "%s/%s_%s_%s_%d%s.json" % (BOX, s, g, o, N, t); return json.load(open(p)) if os.path.exists(p) else None
R = lambda z: [math.log10(sum(e[k][0] for k in ("stars", "g", "c", "b"))) for e in z["out"]]
def moved(z): r = R(z); return max(abs(q - r[0]) for q in r)
def d(s, g, o, N=N0, t="", a=""): z, w = get(s, g, o, N, t), get(s, g, "alone", N, a); return None if z is None or w is None else last(z) - last(w)
def W(S): return "HOLDS" if all(map(ins, S.values())) else "STRAINED" if all(ins(q) for k, q in S.items() if k[1] != "o1000_150") else "DOES NOT"
def known():
    ok = {}; G3 = lambda o: gic1.last(json.load(open(ROOT + "/_external_data/gic3/alt4_1e11_%s_80000.json" % o)))
    a = d("B", "1e11", "round500", N0, "_old", "_old"); b = G3("round500") - G3("alone"); ok["1"] = abs(a - b) < .02; P("%s 1. GIC3's rules in this program, 1e11, round orbit: %+.4f dex, stored run of GIC3 %+.4f, line 0.02 apart" % ("PASS" if ok["1"] else "FAIL", a, b))
    a2 = d("B", "1e11", "round500", N0, "_old2", "_old2")      # addendum A3: once more, with GIC3's own step
    if a2 is not None: ok["1"] = abs(a2 - b) < .02; P("%s 1. the same with GIC3's own step of 2 million years, the second and last try (addendum A3): %+.4f dex" % ("PASS" if ok["1"] else "FAIL", a2))
    for s in "PBJ":
        L = {g: get(s, g, "alone") for g in GAL}
        if all(L.values()): q = {g: moved(z) for g, z in L.items()}; ok["2" + s] = max(q.values()) < .02; P("%s 2. set %s, galaxies alone for 5 billion years: inner mass moves by at most %s dex, line 0.02" % ("PASS" if ok["2" + s] else "FAIL", s, ", ".join("%.4f (%s)" % (v, g) for g, v in q.items())))
    a = d("P", "1e11", "round500", N0, "_sab"); ok["6"] = a > .075; P("%s 6. sabotage, all of the cluster's cold charge calm, no healing: %+.3f dex, must be over +0.075; broken at the end %.2f" % ("PASS" if ok["6"] else "FAIL", a, get("P", "1e11", "round500", N0, "_sab")["out"][-1]["share"][2]))
    f = open(ME + "/lts1_check.out").read(); ok["34"] = "FAIL" not in f and f.count("PASS") >= 5; P("%s 3 and 4, from lts1_check.out" % ("PASS" if ok["34"] else "FAIL")); return ok
KIND = dict(_k1="half the calm charge in the cluster", _k2="healing without payment", _k3="both", _k5="the galaxy keeps its own halo", _k6="its own halo, half the calm charge, no loose charge in the push"); HARD = dict(_h1="breaking speed 900", _h2="line of rest a third", _h3="160,000 charges", _h4="half the step", _h5="GIC2's shares, all loose", _h6="the cluster's settled charge stands still", _h7="resting charge goes over too")
def row(s, t, orbs, gals=GAL): N = 160000 if t == "_h3" else N0; a = t if t in ("_h1", "_h2", "_h3", "_h4") else ""; return {(g, o): d(s, g, o, N, t, a) for g in gals for o in orbs}
def grade(s, ok):
    P("\nset %s" % dict(P="P, slow parts pass", J="J, the cold part remembers its shape", B="B, what both share (no vote)")[s]); V = row(s, "", OR)
    if None in V.values(): P("  not all runs of the vote are there"); return None
    for (g, o), q in V.items(): z = get(s, g, o); e = z["out"][-1]; c = z["count"]; i = sum(e[k][0] for k in ("stars", "g", "c", "b")); P("  %s %-9s %+.4f | at the end: of its charge %.2f its own, %.2f the cluster's, %.2f broken; inside the half-light radius stars %.2f, own %.2f, gone over %.2f, broken %.2f of the mass; halo off the stars by %.1f kpc" % (g, o, q, *e["share"], *(e[k][0] / i for k in ("stars", "g", "c", "b")), e["away"]))
    w = W(V); P("  the vote: %s" % w); K = {}
    for t, nm in KIND.items():
        S = row(s, t, OR)
        if None not in S.values(): K[t] = W(S); P("  kind row %s, %s: %s: %s" % (t[1:], nm, " ".join("%+.3f" % q for q in S.values()), K[t]))
    fr = ["%s %s near a line" % k for k, q in V.items() if abs(abs(q - MID) - LINE) < .01]
    for t, nm in HARD.items():
        S = row(s, t, BIG, ("1e11",))
        if None not in S.values(): u = W({**V, **S}); fr += [nm] * (u != w); P("  hard row %s, %s: %s: %s" % (t[1:], nm, " ".join("%+.3f" % q for q in S.values()), u))
        else: P("  hard row %s: not there" % t[1:])
    a, b = {(g, o): d(s, g, o, N0, "_S5", "_S") for g in GAL for o in OR}, {(g, o): d(s, g, o, N0, "_Q5") for g in GAL for o in OR}; form = None
    if None not in a.values() and None not in b.values(): form = W(a) == W(b); P("  form S %s: %s; form Q in the same reading %s: %s" % (" ".join("%+.3f" % q for q in a.values()), W(a), " ".join("%+.3f" % q for q in b.values()), W(b)))
    if not all(v for k, v in ok.items() if k in ("1", "34", "6", "2" + s)): word = "NOT EVALUABLE"
    elif w == "HOLDS": word = "PASSES" + (", FRAGILE (%s)" % "; ".join(fr) if fr else "")
    elif w == "DOES NOT" and len(K) == 5 and set(K.values()) == {"DOES NOT"}: word = "OUT"
    elif w == "DOES NOT" and K.get("_k5") == "HOLDS": word = "HANGS ON THE JOINING RULE"
    elif len(K) < 5: word = "OPEN, kind rows missing"
    else: word = "HANGS (vote %s; kind rows that hold: %s)" % (w, ", ".join(KIND[t] for t, u in K.items() if u == "HOLDS") or "none")
    P("  WORD, set %s: %s%s" % (s, word, "; form S and form Q part: HANGS as frozen unless SLG1 has a word against S" if form is False else "")); return dict(word=word, vote=w, kind=K, fragile=fr, form=form, d={"%s %s" % k: q for k, q in V.items()})
if __name__ == "__main__":
    P("LTS1, part 1: galaxies inside clusters. All mass inside the half-light radius, in the cluster less alone, dex, mean of the last half billion years. Line: -0.065 to +0.075. Alt only"); ok = known()
    if sys.argv[1] == "grade": J = {s: grade(s, ok) for s in (sys.argv[2:] or "PB")}; P("\n" + END); open(ME + "/lts1_grade.out", "w").write("\n".join(LG) + "\n"); json.dump(J, open(ME + "/lts1_grade.json", "w"), indent=1)
    else: P(END); open(ME + "/lts1_known.out", "w").write("\n".join(LG) + "\n")
