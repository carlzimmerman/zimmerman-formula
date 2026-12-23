"""Review of CXC3: the unfinished rows, each finished run at its own cluster only. No vote.  python3 -B review_rows.py > review_rows.out"""
import sys; sys.path.insert(0, "..")
import json, cxc3_grid as G
D = json.load(open("../cxc3_data.json"))["count"]
for c, n in (("MACS J0025", "clock_n1_R0.3_b450_v2.2_even"), ("Abell 56", "clock_n1_R0.5_b300_v2.2_even"), ("CIZA J0107", "clock_n1_R0.4_b450_v4.5_even")):
    print(c, "as run %.2f;" % G.fit([o for o in G.load() if o["name"] == n][0], D[c])[0], ", ".join("%s %.2f" % (t, G.fit([o for o in G.load(tags=("_" + t,)) if o["name"].startswith(n)][0], D[c])[0]) for t in ("gal1e12", "gal1e13", "gas12", "gas22")))
print("CXC3 review; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
