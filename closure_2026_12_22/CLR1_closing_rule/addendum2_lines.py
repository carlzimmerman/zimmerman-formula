"""CLR1 addendum 2: what the page's rule says in the sky that DESI's crowds describe, and if the soft clock's collision (CXC4) is counted against candidate 2. The rule's own program, unchanged.
  python3 -W ignore -B addendum2_lines.py
Scores in each sky from LHL2 (lhl2_words.json) and LHL1 (lhl1_score.json). Counting candidate 2 as shut rests on addendum2_window.py. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, glob, math; sys.dont_write_bytecode = True; H = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(H); sys.argv = ["x"]; sys.path.insert(0, H); import clr1_rule as R
W = json.load(open(H + "/words.json")); S = json.load(open(UP + "/LHL2_heavy_ones_in_crowds/lhl2_words.json")); L1 = json.load(open(UP + "/LHL1_lost_halos_in_the_pairs/lhl1_score.json")); L = []; P = lambda s="": (print(s), L.append(s))
w1 = lambda x: "OPEN AGAIN" if x < 3 else "ONLY STRAINED" if x < 5 else "STAYS SHUT"; w2 = lambda x: "FLOOR STANDS" if x >= 5 else "FLOOR LOWERED"
def lines(d): a, b = R.closing(d)[0], R.closing(d, later=True)[0]; x = dict(d, OPR8="RULED OUT TO 10"); return a, b, R.closing(dict(d, CXC1="SHUT"), later=True)[0], R.closing(x)[0], R.closing(x, later=True)[0]
A2 = {f: R.a2(dict(W[f], OPR8="RULED OUT TO 10")) for f in W}; assert set(A2.values()) == {"SHUT"}
P("columns: 1 only the tests of the rule fixed beforehand; 2 also OFC2 and CXC1; 3 also CXC2 for form B's own clock; 1+ and 2+ the same as 1 and 2, with candidate 2 (the clock that is soft where it is held) counted as shut (addendum2_window.py)")
for f in ("canonical", "alt"):
    P("\n" + f); q = lambda x: R.closing(x)[0]
    z = L1[f + "|as is, the sky of all scores so far"]; rows = [("the sky as it was (LHL1)", z["W1"], z["W2"])]; rows += [(n, S[f + "|" + n]["W1"], S[f + "|" + n]["W2"]) for n in ("DESI's t", "one sigma slower", "one sigma faster", "beside: Simba's t", "beside: none of them in the sky")]
    P("  as printed on the page: " + " | ".join("%s %s" % z for z in zip(("1", "2", "3", "1+", "2+"), lines(W[f]))))
    for n, a, b in rows: P(f"  {n:34s} W1 {a:.2f} {w1(a):13s} W2 {b:.2f} {w2(b):13s} | " + " | ".join("%s %s" % z for z in zip(("1", "2", "3", "1+", "2+"), lines(dict(W[f], KWH1=w1(a), KTP1=w2(b))))))
P("\nCLR1 addendum 2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(H + "/addendum2_lines.out", "w").write("\n".join(L) + "\n")
