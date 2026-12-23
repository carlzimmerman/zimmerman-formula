"""TNG1, after the reading, no vote: the closing rule's line 1 over the whole range of t, and at the blind program's reading without any centre (t 0.54 +- 0.18 at output 84, 0.11 and 0.71 at 78 and 99). Two steps as tng1_words.py ('ktp' first, in its own process).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(ME); A = sys.argv[1:]; sys.argv = ["x"]; AL = (("main", .8821, .1078), ("blindalpha", .861, .095)); FT = ("canonical", "alt"); TS = (-.25, -.11, 0., .11, .2, .36, .54, .72, .85, 1., 1.15, 1.32, 1.5)
if A == ["ktp"]:
    sys.path.insert(0, UP + "/KTP1_known_truth_pairs"); from ktp1_mended import *; O_ = {}
    for t in TS:
        setsky("main", t)
        for f in FT: O_[f"{f}|{t:g}"] = G.rep(lambda r: G.P(r, f, 2)[0] * change(f, 2, "main", t), f, .8821, .1078, rows=RW)["use"]
    json.dump(O_, open(ME + "/tng1_free_ktp.json", "w"), indent=0); sys.exit()
sys.path[:0] = [UP + "/LHL1_lost_halos_in_the_pairs", UP + "/CLR1_closing_rule"]; import lhl1_pairs as Q, clr1_rule as CR; WD = json.load(open(UP + "/CLR1_closing_rule/words.json")); KT = json.load(open(ME + "/tng1_free_ktp.json")); LG = []; P = lambda s="": (print(s, flush=True), LG.append(s)); w1 = lambda x: "OPEN AGAIN" if x < 3 else "ONLY STRAINED" if x < 5 else "STAYS SHUT"
for f in FT:
    P(f"{f}: t, soft clock (light and pairs), one stiffness of 2 per Mpc, line 1")
    for t in TS: a, mu = Q.least(Q.score("main", t, AL), f, "kwh", "T"); b = KT[f"{f}|{t:g}"]; P(f"   {t:5.2f}  {a:.2f} (at {mu:g})  {b:.2f}  {CR.closing(dict(WD[f], KWH1=w1(a), KTP1='FLOOR STANDS' if b >= 5 else 'FLOOR LOWERED'))[0]}")
P("TNG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(ME + "/tng1_free_words.out", "w").write("\n".join(LG) + "\n")
