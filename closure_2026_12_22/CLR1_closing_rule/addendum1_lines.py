"""CLR1 addendum 1: the closing word in each simulated sky, for each choice of voting tests, by the rule's own program (clr1_rule.py, unchanged). Words of KWH1 and KTP1 in each sky from LHL1 (lhl1_score.json).
  python3 -B addendum1_lines.py
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json; sys.dont_write_bytecode = True; H = os.path.dirname(os.path.abspath(__file__)); sys.argv = ["x"]; sys.path.insert(0, H); import clr1_rule as R
W = json.load(open(H + "/words.json")); S = json.load(open(H + "/../LHL1_lost_halos_in_the_pairs/lhl1_score.json")); L = []; P = lambda s: (print(s), L.append(s))
w1 = lambda x: "OPEN AGAIN" if x < 3 else "ONLY STRAINED" if x < 5 else "STAYS SHUT"; w2 = lambda x: "FLOOR STANDS" if x >= 5 else "FLOOR LOWERED"
for f in ("canonical", "alt"):
    P(f"{f}")
    a, b = R.closing(W[f])[0], R.closing(W[f], later=True)[0]; P(f"  as printed on the page: 1 {a} | 2 {b} | 3 {R.closing(dict(W[f], CXC1='SHUT'), later=True)[0]}")
    for n, r in ((k.split("|", 1)[1], v) for k, v in S.items() if k.startswith(f + "|") and not k.endswith("|word")):
        d = dict(W[f], KWH1=w1(r["W1"]), KTP1=w2(r["W2"])); P(f"  {n:38s} W1 {r['W1']:.2f} {d['KWH1']:13s} W2 {r['W2']:.2f} {d['KTP1']:13s} | 1 {R.closing(d)[0]} | 2 {R.closing(d, later=True)[0]} | 3 {R.closing(dict(d, CXC1='SHUT'), later=True)[0]}")
P("1: only the tests of the rule fixed beforehand vote. 2: OFC2 and CXC1 vote too. 3: CXC2 votes in CXC1's place, for form B's own clock (n = 1).")
P("CLR1 addendum 1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(H + "/addendum1_lines.out", "w").write("\n".join(L) + "\n")
