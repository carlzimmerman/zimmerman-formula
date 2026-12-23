"""TNG1 word B: the closing page's line 1 in a sky whose lost galaxies move as TNG300 says. LHL1's scoring, KTP1's own grade and the closing rule's program, unchanged. FROZEN_CRITERIA.md section 3.
  WGH1_TREE=... python3 -W ignore -B tng1_words.py ktp     W2 for every row, KTP1's grade (own process)   -> tng1_ktp.json
  python3 -W ignore -B tng1_words.py                       the words                                   -> tng1_words.out, .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); A = sys.argv[1:]; sys.argv = ["x"]; AL = (("main", .8821, .1078), ("blindalpha", .861, .095)); lim = lambda t: min(max(t, -.25), 2.); FT = ("canonical", "alt")
ME = HERE; R = json.load(open(HERE + "/tng1_real.json")); m = R["rows"]["P"]; q_ = {"all lost galaxies kept": "one", "half of the main number": "half"}
PTS = [("TNG300's t", "main", m["t"]), ("less its error", "main", m["t"] - m["err"]), ("and its error", "main", m["t"] + m["err"])] + [(n, q_.get(n, "main"), R["rows"][n]["t"]) for n in ("all lost galaxies kept", "half of the main number", "missing ones put back, slow", "over the halo's own speed", "without the nearest bin", "total star mass", "UM's hosts at TNG's masses", "common factor free to 15 per cent", "TNG300 at z = 0")] + [("stripped ones, directly (t_d)", "main", R["direct"]["P"]["t"]), ("Simba's t", "main", 1.56)]
SIDE = [("beside: the sky as it was", "one", 0.), ("beside: DESI's faint companions", "main", -.11), ("beside: DESI's heavy ones in crowds", "main", .49), ("beside: the same, blind", "main", .19), ("beside: TNG's faint class", "main", R["rows"]["F"]["t"]), ("beside: TNG's class A", "main", R["rows"]["A"]["t"]), ("beside: none of them in the sky", "none", 0.)]
if A == ["ktp"]:
    sys.path.insert(0, UP + "/KTP1_known_truth_pairs"); from ktp1_mended import *; O_ = {}
    for n, q, t in PTS + SIDE:
        t = lim(t); setsky(q, t); a = .8821 / .9909 if q == "none" else .8821
        for f in FT:
            for mu in (0, 2): O_[f"{f}|{n}|{mu}"] = [G.rep(lambda r: G.P(r, f, mu)[0] * (change(f, mu, q, t) if w else 1.), f, a, .1078, rows=RW)["use"] for w in (1, 0)]
    json.dump(O_, open(ME + "/tng1_ktp.json", "w"), indent=0); print("W2 done"); sys.exit()
sys.path[:0] = [UP + "/LHL1_lost_halos_in_the_pairs", UP + "/CLR1_closing_rule"]; import lhl1_pairs as Q, clr1_rule as CR; WD = json.load(open(UP + "/CLR1_closing_rule/words.json")); KT = json.load(open(HERE + "/tng1_ktp.json")); LG = []; P = lambda s="": (print(s, flush=True), LG.append(s)); w1 = lambda x: "OPEN AGAIN" if x < 3 else "ONLY STRAINED" if x < 5 else "STAYS SHUT"; w2 = lambda x: "FLOOR STANDS" if x >= 5 else "FLOOR LOWERED"; OUT = {}; SC = {(q, round(lim(t), 4)): None for _, q, t in PTS + SIDE}
for k in SC: SC[k] = Q.score(*k, AL)
B0 = SC["one", 0.]; K0 = {"canonical": 5.95, "alt": 6.15}; P(f"weight of lone pairs 0.8821 +- 0.1078 (WGH3). W1: light and pairs, the clock that is soft where it is held. W2: one stiffness of 2 per Mpc, KTP1's own grade in that sky (way B; way A and LHL1's indirect way in brackets). Word A: {R['A']}{' [THE REAL SKY IS SLOWER]' if R['mark'] else ''}")
for f in FT:
    ln = {}; P(f"\n{f}")
    for n, q, t in PTS + SIDE:
        s = SC[q, round(lim(t), 4)]; a, mu = Q.least(s, f, "kwh", "T"); b, wa = KT[f"{f}|{n}|2"]; c = K0[f] + Q.one(s, f, 2.) - Q.one(B0, f, 2.); L_ = lambda x: CR.closing(dict(WD[f], KWH1=w1(a), KTP1=w2(x)))[0]; ln[n] = L_(b); ind = L_(c); j = Q.least(s, f, "kwh", "J")[0]; OUT[f"{f}|{n}"] = dict(t=t, q=q, W1=a, mu=mu, W2=b, W2_A=wa, W2_indirect=c, line=ln[n], line_indirect=ind, zero=KT[f"{f}|{n}|0"][0], clusters=j, own08=s["o"][f, ("own", .08)]["T"], own13=s["o"][f, ("own", .13)]["T"], speeds=[float(x) for x in s["speeds"]])
        if n == PTS[0][0]: ln["W2 by LHL1's indirect way"] = ind
        P(f"   {n:38s} t {t:5.2f} q {q:4s}: W1 {a:.2f} {w1(a)} (at {mu:g}), W2 {b:.2f} ({wa:.2f}, {c:.2f}) {w2(b)}; stiffness 0 {KT[f'{f}|{n}|0'][0]:.2f}; W1 with clusters {j:.2f}; threshold clock {s['o'][f, ('own', .08)]['T']:.2f} {s['o'][f, ('own', .13)]['T']:.2f} | {ln[n]}")
    L0 = ln[PTS[0][0]]; near = len({ln[n] for n, _, _ in PTS[:3]}) > 1; bad = [n for n in [p[0] for p in PTS[3:]] + ["W2 by LHL1's indirect way"] if ln[n] != L0]; wB = "CANNOT TELL (word A)" if R["A"] == "CANNOT TELL" else "STILL OPEN" if near else "HANGS ON: " + "; ".join(bad) if bad else "SETTLED"; OUT[f] = dict(B=wB, line=L0, rows=bad); P(f"WORD B {f}: {wB}{' [THE REAL SKY IS SLOWER]' if R['mark'] else ''}. The line at TNG300's t: {L0}. Lines at DESI's values: faint '{ln[SIDE[1][0]]}', heavy '{ln[SIDE[2][0]]}', blind '{ln[SIDE[3][0]]}'")
P("\nspeeds of the simulated pairs by ring, km/s: " + "; ".join(f"{n} {[round(x) for x in OUT['alt|' + n]['speeds']]}" for n, _, _ in PTS[:3] + SIDE[:2])); P("TNG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); json.dump(OUT, open(HERE + "/tng1_words.json", "w"), indent=0, default=float); open(HERE + "/tng1_words.out", "w").write("\n".join(LG) + "\n")
